"""Bond-resolved interaction channels shared by RPA, FLEX and the Eliashberg
solver.

The bond topology (:func:`resolve_bond_topology`,
:func:`resolve_transverse_topology`: reversal/Hermiticity closure of every
declared off-site shell, declared-topology inclusion -- a channel that appears
in the input is kept even at zero coupling --, shell sorting/cutoff), the
bond-resolved spin/charge vertices (:func:`build_sc_bond_channel`), the RPA
dressing on the bond basis with its conditioning guard (:func:`dress_batch`,
:func:`dress_channel`), the static pair weight and the Hermiticity /
attribution helpers of the static Eliashberg operator.
"""

import contextlib
from dataclasses import dataclass
import logging

import numbers
import numpy as np

from . import backend as _bk
from . import bubble as _bubble
from . import threaded as _threaded

logger = logging.getLogger("qlms.solver.bond_channels")


def _shell_length(irvec, lattice_vectors):
    disp = np.asarray(irvec, dtype=float) @ np.asarray(lattice_vectors, dtype=float)
    return float(np.linalg.norm(disp))


# Conditioning floor of the enlarged RPA denominators, applied by dress_bond to
# BOTH the relative ratio sigma_min/sigma_max and the absolute pole distance
# sigma_min/max(1, sigma_max) of the ACTUAL solve matrices, minimized over q
# (see _check_bond_conditioning). Same value -- and, for the relative half, the
# same criterion -- as the milestone off-instability guard,
# tests/test_bond_onari_milestone.py::SIGMA_FLOOR, which pins BOTH the ratio and
# sigma_min above this floor.
_BOND_COND_FLOOR = 1.0e-3

#: power iterations of the interval guard (issue #197): each step tightens
#: the Rayleigh ends; any count gives valid one-sided bounds
_GUARD_POWER_ITERATIONS = 4
#: pruning margin of the exact set (spec 2.2): a block is decomposed exactly
#: unless its lower end exceeds this multiple of the smallest upper end
_GUARD_PRUNE_MARGIN = 2.0
#: scale guard: blocks whose Frobenius norm (or their inverse's) leaves this
#: range get no interval (products and norms would approach overflow /
#: underflow, where the exact-arithmetic bounds do not describe the floats)
_GUARD_SCALE_MIN = 1.0e-100
_GUARD_SCALE_MAX = 1.0e+100
#: outward-rounding term of the interval ends (spec 2.1): eps = _GUARD_ROUNDING
#: * ND**2 * u (u = 2.0**-53) covers the relative round-off of the norms,
#: products and quotients of an ND x ND block; every lower end is multiplied
#: by (1 - eps) and every upper end by (1 + eps). It does NOT bound the
#: round-off of the computed residual rho = ||I - A B||_F, which grows with
#: the condition number kappa of the block (about ND**2 u kappa), nor the
#: absolute O(ND u sigma_max) error of the reference SVD's sigma_min: for a
#: well-conditioned block the interval contains the floating-point reference
#: score, but for a strongly ill-conditioned (e.g. graded) block it can miss
#: it. The two consumers carry their own pads: the pruning margin
#: (_GUARD_PRUNE_MARGIN) and the skip threshold (interval_skip_threshold),
#: whose absolute term bounds kappa wherever a skip is taken
_GUARD_ROUNDING = 16.0
#: when the exact decomposition of the interval guard runs (issue #276):
#: ``"decide"`` skips it for a stack whose interval already proves that no
#: block can fail (see :func:`interval_decides_pass`); ``"always"`` runs it
#: on every stack, as before
_GUARD_EXACT_MODES = ("decide", "always")
#: safety factor of that skip (issue #276): the smallest lower end of the
#: score must exceed this multiple of ``cond_tol`` PLUS the absolute term
#: ``_GUARD_ROUNDING * ND**2 * u`` (:func:`interval_skip_threshold`) before
#: the exact decomposition is skipped. The absolute term is what makes the
#: skip safe in floating point: a skipped block has score > 16 ND^2 u, i.e.
#: kappa < 1 / (16 ND^2 u) on the pole scale, so the round-off of rho (about
#: ND^2 u kappa) and the reference SVD's error on sigma_min (about
#: ND u sigma_max) are each at most about 1/16 of the score, relative; this
#: factor of 2 covers both with room to spare, so the decision is the exact
#: path's
_GUARD_SKIP_MARGIN = 2.0


def bond_conditioning_score(mat, workers=None):
    """Score the conditioning of the enlarged RPA denominator blocks of
    ``mat`` `(Nx, Ny, Nz, ND, ND)`; pure, never raises.

    Returns ``(worst, iq, ratio_iq, pole_iq, smin_iq, smax_iq)``: the guard
    score ``worst`` (the minimum over q of the smaller of the two criteria
    documented in :func:`_check_bond_conditioning`), the FLATTENED q index
    ``iq`` attaining it, and that q block's relative ratio
    ``sigma_min/sigma_max``, absolute pole distance
    ``sigma_min/max(1, sigma_max)`` and two extreme singular values.

    :func:`_check_bond_conditioning` is the raising wrapper around this
    function, and a warn-and-continue policy (GitHub issue #199) reads the
    same score without one -- so the two can never quote different numbers.
    """
    Nx, Ny, Nz, ND, _ = mat.shape
    sv = _threaded.svdvals(mat.reshape(-1, ND, ND), workers=workers)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = sv[:, -1] / sv[:, 0]
    # A zero (or non-finite) largest singular value means the block is the zero
    # matrix -- as singular as it gets.
    ratio = np.where(np.isfinite(ratio), ratio, 0.0)
    # Absolute pole distance on the natural scale of I -/+ chi_bar V.
    pole = sv[:, -1] / np.maximum(1.0, sv[:, 0])
    pole = np.where(np.isfinite(pole), pole, 0.0)
    score = np.minimum(ratio, pole)
    iq = int(np.argmin(score))
    return (float(score[iq]), iq, float(ratio[iq]), float(pole[iq]),
            float(sv[iq, -1]), float(sv[iq, 0]))


@dataclass(frozen=True)
class GuardInterval:
    """Per-block two-sided bounds of the conditioning quantities of one
    stack (issue #197, spec 2.1), as HOST float64 / bool arrays of length
    ``n``. ``valid`` is False where no bounds could be established (out-of-
    scale block, inverse failed, residual ``rho >= 1`` or non-finite); such
    a block carries ``sigma_min_low = 0``, ``sigma_min_up = inf`` and
    ``rho = nan`` (inverse raised) or its computed value."""
    sigma_max_low: np.ndarray
    sigma_max_up: np.ndarray
    sigma_min_low: np.ndarray
    sigma_min_up: np.ndarray
    rho: np.ndarray
    valid: np.ndarray

    @property
    def score_low(self):
        return self.sigma_min_low / np.maximum(1.0, self.sigma_max_up)

    @property
    def score_up(self):
        return self.sigma_min_up / np.maximum(1.0, self.sigma_max_low)


def _errstate(xp):
    """numpy's floating-point warning suppression for the norm / product /
    quotient arithmetic of the interval guard; cupy has no errstate and its
    device arithmetic raises no such warnings, so the context is a no-op
    there."""
    if xp is np:
        return np.errstate(over="ignore", invalid="ignore", divide="ignore", under="ignore")
    return contextlib.nullcontext()


def _norm_upper(X, xp):
    """min(||X||_F, sqrt(||X||_1 ||X||_inf)) per block: an upper bound of
    the spectral norm. ``X`` can be a raw block or its inverse, either of
    which may sit anywhere in the scale guard's range, so the arithmetic
    runs with floating-point warnings suppressed -- an out-of-range block
    is caught by the (already non-finite or out-of-range) result, exactly
    as an in-range one is."""
    with _errstate(xp):
        ax = xp.abs(X)
        fro = xp.sqrt((ax * ax).sum(axis=(1, 2)))
        one = ax.sum(axis=1).max(axis=1)
        inf = ax.sum(axis=2).max(axis=1)
        del ax
        return xp.minimum(fro, xp.sqrt(one * inf)), fro


def _rayleigh_lower(M, xp, k):
    """sqrt of the Rayleigh quotient of the Hermitian PSD stack ``M`` after
    ``k`` power steps from the all-ones vector: a lower bound of the largest
    singular value of the matrix whose Gram matrix ``M`` is. 0 where the
    iteration is exceptional (zero / non-finite norm or quotient, or ``M``
    itself is not finite or is exactly zero).

    ``M`` is already the square of a spectral-norm-scale quantity (``A^H A``
    or ``B B^H``), so running the power iteration on it directly squares
    that scale again in every reduction (``||M x||``, then the Rayleigh
    quotient itself) -- overflowing long before the outer scale guard
    (:data:`_GUARD_SCALE_MIN` / :data:`_GUARD_SCALE_MAX`) would reject the
    block. Instead the iteration runs on ``M`` divided by its own per-block
    Frobenius norm ``s`` -- computed by factoring out each block's largest-
    magnitude entry before squaring, so forming ``s`` itself cannot overflow
    -- keeping every intermediate quantity ``O(1)``. The Rayleigh quotient
    is homogeneous of degree 1 in ``M``, so multiplying the quotient formed
    from the normalised iteration back by ``s`` before the final square
    root is an exact identity, not an approximation; the caller's outward-
    rounding term (:data:`_GUARD_ROUNDING`) already covers the extra
    rounding this normalisation introduces, so none is added here. Floating-
    point warnings are suppressed throughout; the non-finite or zero values
    they would have flagged are still caught by the validity checks below."""
    n, ND, _ = M.shape
    with _errstate(xp):
        absM = xp.abs(M)
        m = absM.max(axis=(1, 2))
        m_ok = xp.isfinite(m) & (m > 0)
        m_safe = xp.where(m_ok, m, 1.0)
        scaled = absM / m_safe[:, None, None]
        s = m_safe * xp.sqrt((scaled * scaled).sum(axis=(1, 2)))
        del absM, scaled
        s_ok = m_ok & xp.isfinite(s) & (s > 0)
        s_safe = xp.where(s_ok, s, 1.0)
        Mn = M / s_safe[:, None, None]
        dtype = M.dtype
        del M

        x = xp.ones((n, ND, 1), dtype=dtype)
        ok = s_ok.copy()
        for _ in range(k):
            y = Mn @ x
            nrm = xp.sqrt(xp.real((xp.conj(y) * y).sum(axis=(1, 2))))
            ok &= xp.isfinite(nrm) & (nrm > 0)
            x = xp.where(ok[:, None, None], y / xp.where(ok, nrm, 1.0)[:, None, None], x)
        num = xp.real((xp.conj(x) * (Mn @ x)).sum(axis=(1, 2)))
        den = xp.real((xp.conj(x) * x).sum(axis=(1, 2)))
        qn = xp.where(ok & xp.isfinite(num) & (den > 0), num / xp.where(den > 0, den, 1.0), 0.0)
        q = xp.where(s_ok, qn * s_safe, 0.0)          # undo the normalisation: exact identity
        return xp.sqrt(xp.maximum(q, 0.0))


def bond_conditioning_interval(mat_flat, xp, *, k=_GUARD_POWER_ITERATIONS):
    """Two-sided bounds of ``sigma_max`` and ``sigma_min`` of every block of
    ``mat_flat`` `(n, ND, ND)` complex128 on the array module ``xp`` (numpy
    or cupy), from batched operations only (spec 2.1, issue #197):

    * ``sigma_max`` in ``[sqrt(rayleigh(A^H A)), min(||A||_F, sqrt(||A||_1 ||A||_inf))]``,
    * with the computed inverse ``B`` and ``rho = ||I - A B||_F < 1``
      (Neumann series): ``sigma_min`` in
      ``[(1 - rho) / N(B), (1 + rho) / sqrt(rayleigh(B B^H))]``.

    The inequalities hold in exact arithmetic for the computed ``B`` and
    vectors. The floating-point error of the norms, products and inner
    products of a well-scaled block is of order ``ND^2 u`` relative, and
    every end is rounded outward by that margin (:data:`_GUARD_ROUNDING`);
    for a well-conditioned block the interval then contains the
    floating-point reference score. The rounding does NOT cover the
    round-off of the computed residual ``rho``, which grows with the
    condition number ``kappa`` (about ``ND^2 u kappa``), so for a strongly
    ill-conditioned block the interval can miss the reference score; its
    consumers carry their own pads (:data:`_GUARD_PRUNE_MARGIN`,
    :func:`interval_skip_threshold`). Never raises on singular or out-of-scale
    input (those blocks are ``valid = False``); the numpy per-block inverse
    retry catches any exception a single-block decomposition can raise, not
    only ``LinAlgError``, so this contract holds for every host block;
    device out-of-memory errors propagate. Every returned array is a HOST
    array."""
    if xp is not np and not (hasattr(xp, "zeros") and _bk.array_module_of(xp.zeros(1)) is xp):
        raise TypeError("bond_conditioning_interval: xp must be numpy or cupy")
    if getattr(mat_flat, "dtype", None) != np.complex128 or mat_flat.ndim != 3 \
            or mat_flat.shape[-1] != mat_flat.shape[-2]:
        raise TypeError("bond_conditioning_interval: mat_flat must be a (n, ND, ND) complex128 "
                        "stack, got {} {}".format(getattr(mat_flat, "dtype", None),
                                                  getattr(mat_flat, "shape", None)))
    A = mat_flat
    n, ND, _ = A.shape
    eye = xp.eye(ND, dtype=A.dtype)
    N_A, fro_A = _norm_upper(A, xp)
    valid = xp.isfinite(fro_A) & (fro_A >= _GUARD_SCALE_MIN) & (fro_A <= _GUARD_SCALE_MAX)
    smax_low = _rayleigh_lower(xp.conj(A).swapaxes(1, 2) @ A, xp, k)
    # the inverse: a raised stack inverse marks the whole stack (cupy) or the
    # failing members (numpy, block by block) invalid; OOM propagates
    oom = _bk.oom_error_types()
    inv_failed = xp.zeros(n, dtype=bool)
    try:
        B = xp.linalg.inv(A)
    except oom:
        raise
    except Exception:            # noqa: BLE001 - LinAlgError / cuBLAS / cuSOLVER errors
        if xp is np:
            B = np.zeros_like(A)
            for j in range(n):
                try:
                    B[j] = np.linalg.inv(A[j])
                except Exception:  # noqa: BLE001 - never raises on singular input
                    inv_failed[j] = True
        else:
            inv_failed[:] = True
            B = xp.zeros_like(A)
    # the residual and the two norms below can involve either extreme of the
    # scale guard's range (A or its inverse); warnings are suppressed, the
    # resulting non-finite / out-of-range values are caught by validity checks
    with _errstate(xp):
        R = eye - A @ B
        rho = xp.sqrt(xp.real((xp.conj(R) * R).sum(axis=(1, 2))))
        del R
        N_B, fro_B = _norm_upper(B, xp)
        valid &= ~inv_failed & xp.isfinite(rho) & (rho < 1.0) & xp.isfinite(fro_B) \
            & (fro_B >= _GUARD_SCALE_MIN) & (fro_B <= _GUARD_SCALE_MAX)
        b_low = _rayleigh_lower(B @ xp.conj(B).swapaxes(1, 2), xp, k)  # lower bound of ||B||_2
        del B
        smin_low = xp.where(valid, (1.0 - rho) / xp.where(valid, N_B, 1.0), 0.0)
        smin_up = xp.where(valid & (b_low > 0), (1.0 + rho) / xp.where(b_low > 0, b_low, 1.0),
                            xp.inf)
        rho_out = xp.where(inv_failed, xp.nan, rho)
    to = _bk.to_host
    sigma_max_low = np.asarray(to(smax_low), dtype=np.float64)
    sigma_max_up = np.asarray(to(N_A), dtype=np.float64)
    sigma_min_low = np.asarray(to(smin_low), dtype=np.float64)
    sigma_min_up = np.asarray(to(smin_up), dtype=np.float64)
    # outward rounding of every end (spec 2.1, see _GUARD_ROUNDING): keeps
    # the interval rigorous against floating-point reference computations,
    # not only against the exact-arithmetic theorems it is derived from
    eps = _GUARD_ROUNDING * ND * ND * (2.0 ** -53)
    sigma_max_low *= (1.0 - eps)
    sigma_min_low *= (1.0 - eps)
    sigma_max_up *= (1.0 + eps)
    sigma_min_up *= (1.0 + eps)          # inf * (1 + eps) stays inf
    return GuardInterval(sigma_max_low=sigma_max_low,
                         sigma_max_up=sigma_max_up,
                         sigma_min_low=sigma_min_low,
                         sigma_min_up=sigma_min_up,
                         rho=np.asarray(to(rho_out), dtype=np.float64),
                         valid=np.asarray(to(valid), dtype=bool))


def select_exact_blocks(interval, margin=_GUARD_PRUNE_MARGIN):
    """Sorted flattened indices of the blocks that must be decomposed
    exactly (spec 2.2): every invalid block, and every valid block whose
    lower end is at most ``margin`` times the smallest valid upper end
    ``U`` (no valid block: every index). ``margin`` must be ``>= 1``: a
    margin below 1 would prune blocks the interval itself cannot rule
    out."""
    if margin < 1.0:
        raise ValueError("select_exact_blocks: margin must be >= 1 (got {})".format(margin))
    valid = interval.valid
    n = valid.shape[0]
    if not np.any(valid):
        return np.arange(n, dtype=np.int64)
    U = float(np.min(interval.score_up[valid]))
    keep = ~valid | (interval.score_low <= margin * U)
    return np.nonzero(keep)[0].astype(np.int64)


@dataclass(frozen=True)
class GuardBracket:
    """A conditioning guard that PASSED on the strength of the interval
    alone (issue #276): no exact decomposition ran. ``low`` / ``up`` bracket
    the exact minimum score of the stack (``low <= min score <= up``),
    ``index`` is the FLATTENED index of the first block attaining the
    smallest upper end ``up`` and ``n_blocks`` the number of blocks
    guarded."""
    low: float
    up: float
    index: int
    n_blocks: int


def interval_skip_threshold(cond_tol, ND):
    """The value the smallest lower end of the score must EXCEED for the
    exact decomposition to be skipped (issue #276):
    ``_GUARD_SKIP_MARGIN * cond_tol + _GUARD_ROUNDING * ND**2 * u``. The
    absolute second term caps the condition number of every skipped block
    (score > 16 ND^2 u, i.e. kappa < 1 / (16 ND^2 u)), so the round-off of
    the interval's residual ``rho`` (about ``ND^2 u kappa``) and the
    reference SVD's error on ``sigma_min`` (about ``ND u sigma_max``, i.e.
    ``ND u`` on the score scale) are each at most about 1/16 of the score,
    relative; the factor :data:`_GUARD_SKIP_MARGIN` covers both, so a
    skipped stack is one the exact path would also pass (see the comment
    at :data:`_GUARD_SKIP_MARGIN`)."""
    return _GUARD_SKIP_MARGIN * float(cond_tol) + _GUARD_ROUNDING * ND * ND * (2.0 ** -53)


def interval_decides_pass(interval, cond_tol, ND):
    """A :class:`GuardBracket` when the interval alone proves that every
    block of the stack passes the guard at ``cond_tol`` -- EVERY block has a
    valid interval and the smallest lower end of the score exceeds
    :func:`interval_skip_threshold` -- else ``None`` (the exact path must
    decide: the interval straddles the threshold, some block has no valid
    interval, or the stack is empty). The lower end ``score_low =
    sigma_min_low / max(1, sigma_max_up)`` bounds the pole distance from
    below, and the pole distance is never above the ratio
    ``sigma_min / sigma_max`` (``max(1, s) >= s``), so it bounds the guard
    score ``min(ratio, pole)`` from below."""
    valid = interval.valid
    if valid.shape[0] == 0 or not bool(np.all(valid)):
        return None
    low = interval.score_low
    lo = float(np.min(low))
    if not (np.isfinite(lo) and lo > interval_skip_threshold(cond_tol, ND)):
        return None
    up = interval.score_up
    i = int(np.argmin(up))
    return GuardBracket(low=lo, up=float(up[i]), index=i, n_blocks=int(valid.shape[0]))


def resolve_conditioning_guard(mat_flat, xp, cond_tol, *, k=_GUARD_POWER_ITERATIONS,
                               margin=_GUARD_PRUNE_MARGIN, workers=None, exact="always"):
    """The tuple :func:`bond_conditioning_score` returns for the stack
    ``mat_flat`` `(n, ND, ND)` on ``xp`` -- ``(worst, i, ratio_i, pole_i,
    smin_i, smax_i)`` with ``i`` the FLATTENED index of the first minimum --
    plus ``(n_exact, n_blocks)``, obtained by decomposing on the host only
    the blocks of :func:`select_exact_blocks` (spec 2.2).

    ``exact`` (issue #276): ``"always"`` (the default) is the behaviour
    above, and ``cond_tol`` is not used (the decision is the caller's, from
    ``worst``). Under ``"decide"`` the interval is first tested with
    :func:`interval_decides_pass` at ``cond_tol``; when it already proves
    that no block can fail, NOTHING is gathered or decomposed and the
    :class:`GuardBracket` is returned instead of the tuple. Otherwise the
    exact path above runs unchanged on the same interval."""
    if exact not in _GUARD_EXACT_MODES:
        raise ValueError("resolve_conditioning_guard: exact must be one of {}, got {!r}"
                         .format(list(_GUARD_EXACT_MODES), exact))
    interval = bond_conditioning_interval(mat_flat, xp, k=k)
    if exact == "decide":
        bracket = interval_decides_pass(interval, cond_tol, int(mat_flat.shape[-1]))
        if bracket is not None:
            return bracket
    idx = select_exact_blocks(interval, margin=margin)
    gathered = _bk.to_host(mat_flat[idx])
    n_e = int(idx.shape[0])
    worst, local, ratio_i, pole_i, smin_i, smax_i = bond_conditioning_score(
        np.asarray(gathered).reshape(n_e, 1, 1, mat_flat.shape[-1], mat_flat.shape[-1]),
        workers=workers)
    return (worst, int(idx[local]), ratio_i, pole_i, smin_i, smax_i, n_e, int(mat_flat.shape[0]))


class BondConditioningError(ValueError):
    """A refusal of the conditioning guard, with its location and criteria
    as attributes (issue #198) rather than only in the message: ``channel``
    (``"spin"`` / ``"charge"``), ``iq`` (the flattened q index on the grid
    the guard scored), ``q`` (its ``(qx, qy, qz)`` decode), ``l`` (the
    bosonic grid index when the refusal comes from a frequency batch, else
    ``None``), the guard score ``worst`` and the two criteria ``ratio``
    (``sigma_min/sigma_max``) and ``pole`` (``sigma_min/max(1,
    sigma_max)``) of that block, its ``smin`` / ``smax`` and the
    ``cond_tol`` they were held to. A ``ValueError``, so every existing
    handler keeps catching it."""

    def __init__(self, message, *, channel, iq, q, worst, ratio, pole, smin, smax,
                 cond_tol, l=None):
        super().__init__(message)
        self.channel = channel
        self.iq = int(iq)
        self.q = tuple(int(x) for x in q)
        self.l = None if l is None else int(l)
        self.worst = float(worst)
        self.ratio = float(ratio)
        self.pole = float(pole)
        self.smin = float(smin)
        self.smax = float(smax)
        self.cond_tol = float(cond_tol)


def _conditioning_refusal(name, score, cond_tol, Ny, Nz):
    """The :class:`BondConditioningError` for a failing guard ``score`` (the
    tuple :func:`bond_conditioning_score` returns) on a ``(Nx, Ny, Nz)``
    q grid. Building the refusal from an existing score means a caller
    that already scored the block never decomposes it a second time."""
    worst, iq, ratio_iq, pole_iq, smin_iq, smax_iq = score
    qx, rem = divmod(int(iq), Ny * Nz)
    qy, qz = divmod(rem, Nz)
    return BondConditioningError(
        "dress_bond: the {} RPA denominator is singular or nearly singular at "
        "the q-point index ({}, {}, {}): sigma_min/sigma_max = {:.3e}, "
        "sigma_min/max(1, sigma_max) = {:.3e}; the smaller of the two is "
        "<= cond_tol = {:.3e} (sigma_min = {:.3e}, sigma_max = {:.3e}). The "
        "bond path has entered the {} instability region, where the dressed "
        "vertices are enormous and numerically meaningless. Reduce the "
        "interaction strength, raise the temperature, refine/reduce the "
        "q-grid, or -- if you deliberately want to study the stiff regime -- "
        "lower cond_tol.".format(
            name, qx, qy, qz, ratio_iq, pole_iq, cond_tol,
            smin_iq, smax_iq, name),
        channel=name, iq=iq, q=(qx, qy, qz), worst=worst, ratio=ratio_iq,
        pole=pole_iq, smin=smin_iq, smax=smax_iq, cond_tol=cond_tol)


def _check_bond_conditioning(name, mat, cond_tol, score=None):
    """Refuse a singular / nearly singular enlarged RPA denominator.

    Returns the guard score (the minimum over q of the smaller of the two
    criteria below) when the block passes, ``None`` when ``cond_tol`` is
    ``None`` (guard disabled); raises :class:`BondConditioningError` (a
    ``ValueError``) otherwise (#181 Tier 3 Phase A: the score is published
    as ``longitudinal_bond_cond_min_*``). ``score`` is an already computed
    :func:`bond_conditioning_score` of ``mat`` (issue #198: a caller that
    scored the block for another purpose passes it in and no second
    decomposition runs); omitted, the block is scored here.

    ``np.linalg.solve`` raises a bare ``LinAlgError("Singular matrix")`` on an
    exactly singular block -- with no indication of WHICH channel or WHICH
    q-point diverged -- and returns enormous, unreliable numbers just short of
    that, silently. Both are the RPA instability of the bond path, so they get
    one actionable error naming the channel, the q-point and both conditioning
    numbers.

    TWO criteria are applied to each q-block of the ACTUAL solve matrix
    ``I -/+ chi_bar V``; the block is refused when EITHER falls to ``cond_tol``
    or below (the guard score is their minimum, minimized over q):

    1. the RELATIVE ``sigma_min/sigma_max`` ("ratio"), the scale-free
       conditioning number, identical to the milestone off-instability guard
       (``tests/test_bond_onari_milestone.py::SIGMA_FLOOR``);
    2. the ABSOLUTE distance to the pole measured on the natural ``O(1)`` scale
       of ``I -/+ chi_bar V``, ``sigma_min / max(1, sigma_max)`` ("pole
       distance"). Criterion 1 alone is blind whenever the singular values are
       UNIFORMLY small: it is identically 1 for any nonzero ``1x1`` block (the
       reachable ``B = 1, norb = 1`` case of an empty/local interaction set) and
       for any ``eps * I``, so a denominator of ``1e-12`` would pass while the
       dressed vertices came back of order ``1e12``. Normalizing by
       ``max(1, sigma_max)`` rather than by ``sigma_max`` keeps this a genuine
       absolute floor near the identity (where ``sigma_max ~ 1``) without
       double-penalizing a block whose largest singular value is huge --
       criterion 1 already covers that regime.
    """
    if cond_tol is None:
        return None
    Ny, Nz = mat.shape[1], mat.shape[2]
    if score is None:
        score = bond_conditioning_score(mat)
    worst = score[0]
    if worst > cond_tol:
        return worst
    raise _conditioning_refusal(name, score, cond_tol, Ny, Nz)


def dress_bond(chi_bar, S_bond, C_bond, cond_tol=_BOND_COND_FLOOR):
    """Dress the enlarged bond bubble into the RPA spin/charge susceptibilities
    at the enlarged bond-major index (spec S4.4).

    Batched linear solves (not explicit inverses), one system per q-point,
    mirroring the exact orientation of the existing hwave_sc dressing
    (``eliashberg.vertex._compute_vertices_general``) generalized from the
    plain orbital-pair size ``nd`` to the enlarged bond-major size ``ND``::

        chi_s = solve(I_ND - chi_bar @ S_bond, chi_bar)
        chi_c = solve(I_ND + chi_bar @ C_bond, chi_bar)

    The non-bond static Eliashberg path calls this at ``ND = nd`` with
    ``cond_tol = None`` (``eliashberg.vertex._compute_vertices_general``). On the bond basis
    ``chi_bar`` is not block-diagonal in the bond index, so the solve mixes
    bond sectors -- ``chi_s``/``chi_c`` are full ``ND x ND`` matrices.

    Parameters
    ----------
    chi_bar : ndarray, shape (Nx, Ny, Nz, ND, ND), complex
        The (enlarged) bubble.
    S_bond, C_bond : ndarray, shape (Nx, Ny, Nz, ND, ND), complex
        The (enlarged) bare spin/charge vertices.
    cond_tol : float or None, optional
        Conditioning floor of the two solve matrices, applied per q-point to
        BOTH the relative ratio ``sigma_min/sigma_max`` and the absolute pole
        distance ``sigma_min/max(1, sigma_max)`` (default ``1e-3``, the
        milestone off-instability floor). The relative ratio alone cannot see
        a uniformly small denominator -- it is identically 1 for a ``1x1``
        block (``B = 1, norb = 1``) and for any ``eps * I`` -- so the absolute
        criterion, measured on the natural ``O(1)`` scale of
        ``I -/+ chi_bar V``, is applied alongside it; see
        :func:`_check_bond_conditioning`. A denominator at or below the floor
        on EITHER criterion raises with the channel, the q-point and both
        measured quantities named -- an exactly singular block would otherwise
        raise a bare ``LinAlgError`` and a nearly singular one would silently
        return enormous, unreliable vertices. ``None`` disables the check.
        This is a BOND-PATH guard only; the legacy ``sc.py`` dressing is
        untouched.

    Returns
    -------
    chi_s, chi_c : ndarray, shape (Nx, Ny, Nz, ND, ND), complex
        The dressed spin (minus) and charge (plus) susceptibilities at the
        enlarged bond-major index.

    Raises
    ------
    ValueError
        If either RPA denominator fails the ``cond_tol`` conditioning check.
    """
    chi_bar = np.asarray(chi_bar)
    if chi_bar.ndim != 5 or chi_bar.shape[3] != chi_bar.shape[4]:
        raise ValueError(
            "dress_bond: chi_bar must have shape (Nx, Ny, Nz, ND, ND); got {}"
            .format(chi_bar.shape)
        )
    Nx, Ny, Nz, ND, _ = chi_bar.shape

    S_bond = np.asarray(S_bond)
    C_bond = np.asarray(C_bond)
    if S_bond.shape != chi_bar.shape:
        raise ValueError(
            "dress_bond: S_bond shape {} must match chi_bar shape {}".format(
                S_bond.shape, chi_bar.shape))
    if C_bond.shape != chi_bar.shape:
        raise ValueError(
            "dress_bond: C_bond shape {} must match chi_bar shape {}".format(
                C_bond.shape, chi_bar.shape))

    # Batched RPA solve for all q-points simultaneously (same algebra/
    # orientation as eliashberg.vertex._compute_vertices_general, generalized nd -> ND).
    # Kept as the legacy schedule -- BOTH denominators are formed and
    # conditioning-checked before either solve -- so the Eliashberg path
    # is unchanged in numbers, error text and order of diagnostics. The
    # production longitudinal bond gate uses the one-channel-at-a-time
    # ``dress_channel`` below instead (#181 Tier 3 Phase A); the two agree
    # bit-for-bit (tests/test_bond_longitudinal_vertex.py).
    I_mat = np.broadcast_to(np.eye(ND, dtype=complex), (Nx, Ny, Nz, ND, ND)).copy()

    mat_s = I_mat - chi_bar @ S_bond
    mat_c = I_mat + chi_bar @ C_bond

    # Off-instability guard BEFORE the solve, so an unstable point is named
    # rather than crashing (exactly singular) or silently producing garbage
    # (nearly singular).
    _check_bond_conditioning("spin", mat_s, cond_tol)
    _check_bond_conditioning("charge", mat_c, cond_tol)

    chi_s = np.linalg.solve(mat_s, chi_bar)
    chi_c = np.linalg.solve(mat_c, chi_bar)

    return chi_s, chi_c


_DRESS_CHANNELS = {"spin": -1.0, "charge": +1.0, "spinful": +1.0}


# ---------------------------------------------------------------------------
# The static RPA pole of the bond dressing (issue #345)
# ---------------------------------------------------------------------------

#: the indicator at and above which the static RPA denominator of a channel
#: is past its pole (inclusive)
RPA_POLE_THRESHOLD = 1.0

#: the matrix whose spectrum each channel's indicator is, for the messages
_POLE_MATRIX = {"spin": "chibar S", "charge": "-chibar C", "spinful": "-chibar Gamma"}


def _pole_channel(channel):
    if channel not in _DRESS_CHANNELS:
        raise ValueError("RPA pole indicator: channel must be 'spin', 'charge' or 'spinful', "
                         "got {!r}".format(channel))
    return _DRESS_CHANNELS[channel]


#: two q points whose indicators differ by at most this (relative to
#: ``max(1, |lambda|)``) are a tie, resolved to the lower flat q index, so
#: that symmetry-equivalent maxima give one q whatever the round-off
_POLE_Q_TIE = 1.0e-9


def _pole_eigvals(m):
    """The eigenvalues of the pole indicator's matrices (one place, so that a
    failure of this diagnostic can be told from the run's own algebra)."""
    return np.linalg.eigvals(m)


#: the indicator of a channel whose eigenvalues could not be computed (a
#: non-finite input or a failed eigenvalue solve): no value, no q, no real
#: part; :func:`check_rpa_pole` says so and writes no provenance for it
POLE_UNAVAILABLE = (float("nan"), None, float("nan"))


def _pole_spectrum(m):
    """``_pole_eigvals(m)``, or ``None`` when the input is not finite or the
    solve fails (``LinAlgError``): the diagnostic never ends a run."""
    if not np.all(np.isfinite(m)):
        return None
    try:
        return _pole_eigvals(m)
    except np.linalg.LinAlgError as exc:
        logger.debug("RPA pole indicator: eigenvalue solve failed: %s", exc)
        return None


def _pole_reduce(ev, transform, shape):
    """``(lambda, q, max_re)`` from the per-q eigenvalues ``ev`` ``(nvol,
    ndx)``: ``transform`` is applied to the COMPLEX eigenvalues first, and
    the real ones are then selected among the transformed values (the
    ``REAL_TOL`` rule of
    :func:`hwave.solver.flex_diagnostics.static_instability`, with the scale
    ``max|t|`` of the finite transformed values at that q), maximized over q
    with the tie rule of :data:`_POLE_Q_TIE` (the tie never pairs a value
    below the pole with a maximum past it, and the returned value is the
    returned q's own). Selecting after the transform matters for ``mu / (1 +
    mu)``: next to ``mu = -1`` a negligible imaginary part of ``mu`` becomes
    a large one. A transformed value that is not finite (``mu = -1``
    exactly, which only ``lambda -> +inf`` or ``-inf`` maps to, so it lies
    on neither side of the pole) is left out; if one was left out and no
    remaining value is past the pole, the result is
    :data:`POLE_UNAVAILABLE` (undetermined, not below the pole)."""
    from . import flex_diagnostics as _diag
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        t = np.asarray(transform(np.asarray(ev, dtype=np.complex128)))
    finite = np.isfinite(t)
    absf = np.where(finite, np.abs(np.where(finite, t, 0.0)), 0.0)
    scale = absf.max(axis=-1, keepdims=True)
    tf = np.where(finite, t, 0.0)
    real = finite & (np.abs(tf.imag) <= _diag.REAL_TOL * np.maximum(scale, 1e-300))
    max_re = float(tf.real[finite].max()) if np.any(finite) else float("nan")
    dropped = not bool(np.all(finite))
    lam = np.where(real, tf.real, -np.inf).max(axis=-1)
    if not np.any(np.isfinite(lam)):
        return POLE_UNAVAILABLE if dropped else (float("nan"), None, max_re)
    top = float(lam.max())
    cand = lam >= top - _POLE_Q_TIE * max(1.0, abs(top))
    if top >= RPA_POLE_THRESHOLD:
        cand &= lam >= RPA_POLE_THRESHOLD
    iq = int(np.flatnonzero(cand)[0])
    val = float(lam[iq])
    if dropped and val < RPA_POLE_THRESHOLD:
        return POLE_UNAVAILABLE
    idx = np.unravel_index(iq, shape)
    q = tuple(float(i) / float(n) for i, n in zip(idx, shape))
    return val, q, max_re


def static_pole_indicator(chibar, W, channel, spatial_shape):
    """The static RPA pole indicator of one bond channel.

    ``lambda = max_q max { e real : e eigenvalue of -sign chibar(q) W(q) }``
    with the sign of :func:`dress_batch` (``-1`` spin, ``+1`` charge and
    spinful): ``chibar S`` for spin, ``-chibar C`` for charge, ``-chibar
    Gamma`` for the spinful channel. The dressing's denominator ``1 + sign
    chibar W`` has the eigenvalues ``1 - e``, so the pole is at ``lambda = 1``
    and ``lambda >= 1`` (:data:`RPA_POLE_THRESHOLD`) is past it. "Real" is
    the rule of :func:`hwave.solver.flex_diagnostics.static_instability`
    (``|Im e| <= REAL_TOL max|e|``): with ``W = -S`` (spin) and ``+C`` that
    function is the FLEX Stoner factor of the on-site path, and this value
    equals it.

    ``chibar`` and ``W`` are host ``(nvol, ND, ND)`` arrays of the zero
    bosonic frequency; ``spatial_shape`` is ``(Nx, Ny, Nz)`` (the flat q
    index is C-ordered over it). Returns ``(lambda, q, max_re)``: ``q`` in
    units of the reciprocal lattice vectors (of the lowest flat index among
    the maxima, see :data:`_POLE_Q_TIE`) and ``max_re`` the largest real
    part over all eigenvalues; ``(nan, None, max_re)`` when no eigenvalue
    is real; :data:`POLE_UNAVAILABLE` when the input is not finite or the
    eigenvalue solve fails (the diagnostic never ends a run). Read-only."""
    sign = _pole_channel(channel)
    c = np.asarray(_bk.to_host(chibar))
    nvol, ndx = c.shape[0], c.shape[-1]
    w = np.asarray(_bk.to_host(W)).reshape(nvol, ndx, ndx)
    if not (np.all(np.isfinite(c)) and np.all(np.isfinite(w))):
        return POLE_UNAVAILABLE
    ev = _pole_spectrum(-sign * (c @ w))
    if ev is None:
        return POLE_UNAVAILABLE
    return _pole_reduce(ev, lambda e: e, tuple(int(x) for x in spatial_shape))


def stoner_pole_indicator(c, w, spatial_shape):
    """The static RPA pole indicator of an ON-SITE channel (issue #397):
    ``lambda = max_q max { e real : e eigenvalue of -c(q) w(q) }``, where
    ``w`` is the vertex the RPA solve ``chi = [1 + c w]^{-1} c`` takes (the
    rule of :func:`hwave.solver.flex_diagnostics.static_instability`, the
    FLEX Stoner factor: ``w = -S`` for spin, ``+C`` for charge, ``Gamma``
    for the spinful channel), with the realness, tie and failure rules of
    :func:`static_pole_indicator` (which is this function with ``w = sign
    W``).

    ``c`` is a host ``(nvol, ndx, ndx)`` static bubble; ``w`` reshapes to
    ``(nvol, ndx, ndx)`` or, for a q-independent vertex, to ``(1, ndx,
    ndx)``. Returns ``(lambda, q, max_re)``, :data:`POLE_UNAVAILABLE` when
    the input is not finite or the eigenvalue solve fails. Read-only."""
    c = np.asarray(_bk.to_host(c))
    nvol, ndx = c.shape[0], c.shape[-1]
    w = np.asarray(_bk.to_host(w))
    w = w.reshape(-1, ndx, ndx) if w.size != nvol * ndx * ndx else w.reshape(nvol, ndx, ndx)
    if not (np.all(np.isfinite(c)) and np.all(np.isfinite(w))):
        return POLE_UNAVAILABLE
    ev = _pole_spectrum(-(c @ w))
    if ev is None:
        return POLE_UNAVAILABLE
    return _pole_reduce(ev, lambda e: e, tuple(int(x) for x in spatial_shape))


def pole_indicator_from_dressed(chi, W, channel, spatial_shape):
    """:func:`static_pole_indicator` from the DRESSED static susceptibility
    ``chi = [1 + sign chibar W]^{-1} chibar`` (an archive that keeps no
    ``chibar``).

    The eigenvalues ``mu`` of ``-sign chi W`` are ``lambda / (1 - lambda)``
    for the eigenvalues ``lambda`` of ``-sign chibar W`` (same
    eigenvectors), so ``lambda = mu / (1 + mu)``; past the pole is a real
    ``mu < -1``. Each real ``mu`` (the rule of
    :func:`static_pole_indicator`) is inverted and the largest result is
    returned, as ``(lambda, q, max_re)`` (``max_re`` is the largest real
    part of the inverted eigenvalues, complex ones included); the realness
    is judged on the inverted values (:func:`_pole_reduce`).
    :data:`POLE_UNAVAILABLE` as in :func:`static_pole_indicator`."""
    sign = _pole_channel(channel)
    c = np.asarray(_bk.to_host(chi))
    nvol, ndx = c.shape[0], c.shape[-1]
    w = np.asarray(_bk.to_host(W)).reshape(nvol, ndx, ndx)
    if not (np.all(np.isfinite(c)) and np.all(np.isfinite(w))):
        return POLE_UNAVAILABLE
    mu = _pole_spectrum(-sign * (c @ w))
    if mu is None:
        return POLE_UNAVAILABLE
    return _pole_reduce(mu, lambda m: m / (1.0 + m), tuple(int(x) for x in spatial_shape))


def _format_q(q):
    return "({})".format(", ".join("{:.4g}".format(x) for x in q))


class RpaPoleReport:
    """The result of :func:`check_rpa_pole`: ``indicators`` ``{channel:
    (lambda, q, max_re)}`` and whether any channel is past its pole.

    The provenance is written ONLY past the pole, so a stable run's outputs
    are unchanged: :meth:`npz_members` and :meth:`text_members` are empty
    otherwise. Past the pole they give ``rpa_past_pole`` (true) and, for
    every channel with a finite indicator (a channel whose indicator could
    not be computed has no keys), ``rpa_pole_indicator_<channel>``
    and ``rpa_pole_q_<channel>`` (the q of that channel's maximum, in units
    of the reciprocal lattice vectors)."""

    def __init__(self, indicators):
        self.indicators = dict(indicators or {})

    @property
    def past(self):
        return any(entry[0] >= RPA_POLE_THRESHOLD for entry in self.indicators.values()
                   if entry[0] is not None and np.isfinite(entry[0]))

    def _finite(self):
        return [(ch, e) for ch, e in self.indicators.items()
                if e[0] is not None and np.isfinite(e[0]) and e[1] is not None]

    def npz_members(self, prefix=""):
        """``{prefix + key: numpy scalar or array}``; empty below the pole."""
        if not self.past:
            return {}
        out = {prefix + "rpa_past_pole": np.bool_(True)}
        for ch, (lam, q) in ((c, e[:2]) for c, e in self._finite()):
            out[prefix + "rpa_pole_indicator_" + ch] = np.float64(lam)
            out[prefix + "rpa_pole_q_" + ch] = np.asarray(q, dtype=np.float64)
        return out

    def text_members(self):
        """``{key: text}`` for the ``# key = value`` lines of a text output;
        empty below the pole."""
        if not self.past:
            return {}
        out = {"rpa_past_pole": "true"}
        for ch, (lam, q) in ((c, e[:2]) for c, e in self._finite()):
            out["rpa_pole_indicator_" + ch] = repr(float(lam))
            out["rpa_pole_q_" + ch] = _format_q(q)
        return out


#: the sentence of the pole WARNING on the bond paths: why the run continues
BOND_CONTINUES = ("The conditioning guard refuses only within cond_tol of the pole, so the "
                  "run continues, but")
#: the same sentence on the on-site paths (issue #397), which have no
#: conditioning guard
ONSITE_CONTINUES = "Nothing refuses this state, so the run continues, but"


def check_rpa_pole(indicators, *, where, consequence, log=None, info=True,
                   continues=BOND_CONTINUES):
    """Log the static RPA pole indicators of a bond run (issue #345) or an
    on-site run (issue #397) and say so when the run is past the pole.

    ``indicators`` is ``{channel: (lambda, q, max_re)}``
    (:func:`static_pole_indicator` / :func:`pole_indicator_from_dressed`).
    One INFO line gives every channel (``info=False`` leaves it to the
    caller, as FLEX does through its Stoner line). When some channel has
    ``lambda >= 1`` (:data:`RPA_POLE_THRESHOLD`), ONE WARNING names
    ``where``, each such channel, its indicator and q, and ``consequence``
    (what this means for the run's pairing eigenvalue). A channel whose
    indicator is :data:`POLE_UNAVAILABLE` is named in that same WARNING, or,
    below the pole, in one WARNING of its own: one WARNING per call. Nothing is refused
    and no number of the run changes; returns the :class:`RpaPoleReport`
    whose members the caller writes. ``continues`` is the sentence that
    says why the run goes on (:data:`BOND_CONTINUES`, or
    :data:`ONSITE_CONTINUES` on the on-site paths, issue #397)."""
    from . import flex_diagnostics as _diag
    log = logger if log is None else log
    rep = RpaPoleReport(indicators)
    if info and rep.indicators:
        log.info("%s: RPA pole indicator max_q eig[-sign chibar W](q, i nu = 0): %s",
                 where, _diag.format_stoner(rep.indicators))
    missing = [ch for ch, e in rep.indicators.items()
               if e[1] is None and not np.isfinite(e[0]) and not np.isfinite(e[2])]
    unknown = ("the static RPA pole indicator of the {} channel(s) could not be computed "
               "(a non-finite input, a failed eigenvalue solve, or an archived eigenvalue "
               "at the inversion's singular point mu = -1); whether the run is past the RPA "
               "pole there is unknown, and no pole provenance is written for it.".format(
                   ", ".join(missing)) if missing else "")
    if not rep.past:
        if missing:
            log.warning("%s: %s The run and its results are otherwise unaffected.",
                        where, unknown)
        return rep
    parts = []
    for ch, entry in rep.indicators.items():
        lam, q = entry[0], entry[1]
        if lam is not None and np.isfinite(lam) and lam >= RPA_POLE_THRESHOLD:
            parts.append("the {} channel: max_q eig[{}](q, i nu = 0) = {:.6f} >= {:g} at "
                         "q = {}".format(ch, _POLE_MATRIX.get(ch, ch), lam, RPA_POLE_THRESHOLD,
                                         _format_q(q)))
    log.warning(
        "%s: the static RPA denominator is past its pole in %s. %s the dressed "
        "susceptibility of that channel is not positive definite there and describes no "
        "stable state. %s The outputs carry rpa_past_pole = true and the indicator(s). Do "
        "not use this lambda in a T_c or phase-boundary analysis; stay below the pole by "
        "reducing the interaction or raising the temperature.%s", where, "; ".join(parts),
        continues, consequence, (" Also, " + unknown) if unknown else "")
    return rep


#: the tolerance within which an indicator recomputed by hwave_sc and the
#: one the FLEX run recorded in its archive agree (issue #397):
#: ``|recomputed - recorded| <= POLE_ARCHIVE_RTOL * max(1, |recorded|)``
POLE_ARCHIVE_RTOL = 1.0e-8

#: the channels a FLEX chiq archive can record: the spin and charge
#: channels, or the single spinful channel of a spin-orbital run
ONSITE_CHANNELS = ("spin", "charge")
SPINFUL_CHANNELS = ("spinful",)


def archived_pole_indicators(path, channels=ONSITE_CHANNELS, log=None):
    """``{channel: (lambda, q, lambda)}`` of the static RPA pole keys a FLEX
    run wrote into its (unprefixed) chiq archive ``path`` (issue #397), or
    ``{}`` when the archive has none: below the pole, written before the
    check, or by another producer.

    The block must be the writer's: ``rpa_past_pole`` a True scalar, every
    ``rpa_pole_indicator_<ch>`` with ``<ch>`` in ``channels`` (the schema of
    the archive) and the same channel set in ``rpa_pole_q_<ch>``, finite
    values, finite 3-component q, and an indicator ``>= 1``. Otherwise the
    WHOLE block is reported in ONE WARNING and ignored (the caller then
    recomputes); this never ends a run. Reads only the small members."""
    log = logger if log is None else log
    import os
    if path is None or not os.path.exists(str(path)):
        return {}
    try:
        with np.load(str(path), allow_pickle=False) as z:
            names = set(z.files)
            ind = {n[len("rpa_pole_indicator_"):] for n in names
                   if n.startswith("rpa_pole_indicator_")}
            qs = {n[len("rpa_pole_q_"):] for n in names if n.startswith("rpa_pole_q_")}
            if "rpa_past_pole" not in names:
                if ind or qs:
                    raise ValueError("rpa_pole_* members without rpa_past_pole")
                return {}
            flag = np.asarray(z["rpa_past_pole"])
            if flag.shape != () or flag.dtype != np.bool_ or not bool(flag):
                raise ValueError("rpa_past_pole is not the value True")
            unknown = sorted((ind | qs) - set(channels))
            if unknown:
                raise ValueError("channel(s) {} are not in the archive's schema ({})".format(
                    ", ".join(unknown), ", ".join(channels)))
            if ind != qs:
                raise ValueError("the rpa_pole_indicator_* channels ({}) and the "
                                 "rpa_pole_q_* channels ({}) differ".format(
                                     ", ".join(sorted(ind)) or "none",
                                     ", ".join(sorted(qs)) or "none"))
            out = {}
            for ch in sorted(ind):
                lam = np.asarray(z["rpa_pole_indicator_" + ch])
                q = np.asarray(z["rpa_pole_q_" + ch], dtype=np.float64)
                if lam.shape != () or not np.isfinite(float(lam)) or q.shape != (3,) \
                        or not np.all(np.isfinite(q)):
                    raise ValueError("rpa_pole_indicator_{0} / rpa_pole_q_{0} is not a "
                                     "finite value and a finite 3-component q".format(ch))
                out[ch] = (float(lam), tuple(float(x) for x in q), float(lam))
            if not any(e[0] >= RPA_POLE_THRESHOLD for e in out.values()):
                raise ValueError("no indicator is >= {:g}".format(RPA_POLE_THRESHOLD))
            return out
    except Exception as exc:     # a diagnostic must never end a run
        log.warning("%s: the static RPA pole keys of this archive are malformed (%s); "
                    "the whole block is ignored and the indicator is recomputed where "
                    "possible.", path, exc)
        return {}


def _pole_agree(a, b):
    """Two indicator entries agree: the value within
    :data:`POLE_ARCHIVE_RTOL` ``* max(1, |a|)`` and the same q."""
    if a[1] is None or b[1] is None:
        return False
    same_q = np.allclose(np.asarray(a[1], float), np.asarray(b[1], float),
                         rtol=0.0, atol=1e-12)
    return same_q and abs(b[0] - a[0]) <= POLE_ARCHIVE_RTOL * max(1.0, abs(a[0]))


def merge_archived_poles(blocks, recomputed, *, where, log=None):
    """One recorded block from the blocks of several archives of one FLEX
    run (``[(path, block)]``, e.g. ``chiq_s`` and ``chiq_c``). FLEX writes
    the keys into every channel file when it flags, so the blocks of the
    archives that exist should be equal: an archive WITHOUT keys next to
    one with keys is a disagreement too. On any disagreement ONE WARNING
    names it and the non-empty union is used, a channel recorded differently
    taking the value that agrees with ``recomputed`` (else that of the first
    archive). Never raises. Returns ``(block, path)``: ``path`` the archive
    the block is attributed to (the first that has keys)."""
    import os
    log = logger if log is None else log
    read = [p for p, _ in blocks if p is not None and os.path.exists(str(p))]
    blocks = [(p, b) for p, b in blocks if b]
    if not blocks:
        return {}, None
    with_keys = {str(p) for p, _ in blocks}
    diffs = ["no usable pole-key block in {}".format(p) for p in read if str(p) not in with_keys]
    merged = dict(blocks[0][1])
    for path, block in blocks[1:]:
        for ch, entry in sorted(block.items()):
            if ch not in merged:
                merged[ch] = entry
                diffs.append("{} recorded only in {}".format(ch, path))
            elif not _pole_agree(merged[ch], entry):
                diffs.append("{}: {:.10g} at q = {} and {:.10g} at q = {}".format(
                    ch, merged[ch][0], _format_q(merged[ch][1]), entry[0],
                    _format_q(entry[1])))
                r = (recomputed or {}).get(ch)
                if r is not None and not _pole_agree(merged[ch], r) and _pole_agree(entry, r):
                    merged[ch] = entry
        for ch in set(merged) - set(block):
            if ch in blocks[0][1]:
                diffs.append("{} recorded only in {}".format(ch, blocks[0][0]))
    if diffs:
        log.warning(
            "%s: the archives of one FLEX run record different static RPA pole keys (%s: "
            "%s). The union is used; a channel recorded differently takes the value that "
            "agrees with the one recomputed here.", where,
            " and ".join(str(p) for p, _ in blocks), "; ".join(diffs))
    return merged, blocks[0][0]


def resolve_archive_pole(archived, recomputed, *, archive, where, consequence, log=None,
                         continues=ONSITE_CONTINUES):
    """The static RPA pole check of a ``hwave_sc`` run on FLEX archives
    (issue #397). ``archived`` are the indicators the FLEX run recorded
    (:func:`archived_pole_indicators`), ``recomputed`` those this run derives
    (``None`` when it cannot). The archive's keys are PREFERRED. When both
    exist, every channel where either value is positive is compared
    (:func:`_pole_agree`: ``POLE_ARCHIVE_RTOL * max(1, |recorded|)`` on the
    value, the same q); a disagreement is reported in ONE WARNING naming
    both (the usual cause is an interaction other than the FLEX run's), and
    the recorded value is kept. A channel the archive does not record but
    whose recomputed value is ``>= 1`` is added, with a WARNING that the
    archive did not record it. Without archived keys the recomputed
    indicators are used. Then :func:`check_rpa_pole`."""
    log = logger if log is None else log
    if archived:
        diffs, added = [], []
        indicators = dict(archived)
        for ch, r in sorted((recomputed or {}).items()):
            if r is None or r[1] is None or not np.isfinite(r[0]):
                continue
            entry = archived.get(ch)
            if entry is None:
                if r[0] >= RPA_POLE_THRESHOLD:
                    indicators[ch] = r
                    added.append("{} = {:.10g} at q = {}".format(ch, r[0], _format_q(r[1])))
                continue
            if max(entry[0], r[0]) <= 0.0:
                continue
            if not _pole_agree(entry, r):
                diffs.append("{}: recorded {:.10g} at q = {}, recomputed {:.10g} at q = {}"
                             .format(ch, entry[0], _format_q(entry[1]), r[0],
                                     _format_q(r[1])))
        if diffs:
            log.warning(
                "%s: the static RPA pole indicator recomputed here from the susceptibility "
                "and this run's interaction differs from the one the FLEX run recorded in "
                "%s (%s). The usual cause is an interaction other than the FLEX run's; the "
                "recorded value is reported.", where, archive, "; ".join(diffs))
        if added:
            log.warning(
                "%s: the archive %s does not record the channel(s) %s, whose indicator "
                "recomputed here is past the pole; the recomputed value is reported.",
                where, archive, "; ".join(added))
    else:
        indicators = recomputed or {}
    return check_rpa_pole(indicators, where=where, consequence=consequence, log=log,
                          continues=continues)


def dress_channel(chi_bar, W, channel, *, spatial_shape, cond_tol=_BOND_COND_FLOOR):
    """Dress ONE RPA channel on the (bond-enlarged) pair basis::

        chi = [I + sign * chi_bar @ W]^{-1} chi_bar,   sign = -1 ("spin"),
                                                              +1 ("charge",
                                                                 "spinful")

    ``chi_bar``/``W`` are ``(nvol, ND, ND)``; ``spatial_shape`` =
    ``(Nx, Ny, Nz)`` with ``prod == nvol`` (the q-point named in a
    conditioning refusal is decoded from it). ONE denominator is formed,
    conditioning-checked (:func:`_check_bond_conditioning`, criteria
    ``sigma_min/sigma_max`` and ``sigma_min/max(1, sigma_max)``; refused
    at ``<= cond_tol``, disabled by ``cond_tol=None``) and solved with a
    batched ``numpy.linalg.solve`` (no explicit inverse). Returns
    ``(chi, cond_min)``, ``cond_min`` the guard score (``None`` when the
    guard is disabled). Peak transient: the denominator plus the solve's
    LU workspace; the denominator is released before returning.
    """
    if channel not in _DRESS_CHANNELS:
        raise ValueError(
            "dress_channel: channel must be 'spin', 'charge' or 'spinful', got {!r}"
            .format(channel))
    sign = _DRESS_CHANNELS[channel]
    chi_bar = np.asarray(chi_bar)
    W = np.asarray(W)
    if (chi_bar.ndim != 3 or chi_bar.shape[1] != chi_bar.shape[2]
            or W.shape != chi_bar.shape):
        raise ValueError(
            "dress_channel: chi_bar and W must both have shape (nvol, ND, "
            "ND); got {} and {}".format(chi_bar.shape, W.shape))
    try:
        shape = tuple(spatial_shape)
        ok = (len(shape) == 3 and all(
            not isinstance(x, bool) and isinstance(x, (int, np.integer))
            and int(x) > 0 for x in shape))
    except TypeError:
        ok = False
    if not ok:
        raise ValueError(
            "dress_channel: spatial_shape must be three positive integers "
            "(Nx, Ny, Nz), got {!r}".format(spatial_shape))
    Nx, Ny, Nz = (int(x) for x in shape)
    nvol, ND = chi_bar.shape[0], chi_bar.shape[1]
    if Nx * Ny * Nz != nvol:
        raise ValueError(
            "dress_channel: prod(spatial_shape) = {} != nvol = {}".format(
                Nx * Ny * Nz, nvol))
    mat = chi_bar @ W
    if sign < 0:
        np.negative(mat, out=mat)
    idx = np.arange(ND)
    mat[:, idx, idx] += 1.0
    cond_min = _check_bond_conditioning(
        channel, mat.reshape(Nx, Ny, Nz, ND, ND), cond_tol)
    chi = np.linalg.solve(mat, chi_bar)
    del mat
    return chi, cond_min


def _validate_green_beta(green, beta, label):
    """Validate the documented ``green``/``beta`` inputs of the kernel path.

    ``green`` must have the 6-D ``sc.py`` layout ``(norb, norb, Nx, Ny, Nz,
    nmat)`` with equal orbital axes, and ``beta`` must be positive and finite.
    Without this check :func:`pair_weight` would index ``green.shape``
    blind, turning a mis-shaped input into an ``IndexError``, an opaque
    einsum/reshape failure, or (for ``beta = 0``) a silent array of
    ``inf``/``nan`` (review fix R2-4).

    Returns the array form of ``green``.
    """
    green = np.asarray(green)
    if green.ndim != 6:
        raise ValueError(
            "{}: green must have shape (norb, norb, Nx, Ny, Nz, nmat); got "
            "ndim={} shape={}".format(label, green.ndim, green.shape))
    if green.shape[0] != green.shape[1]:
        raise ValueError(
            "{}: green's two orbital axes must both equal norb; got shape "
            "{}".format(label, green.shape))
    try:
        beta_f = float(beta)
    except (TypeError, ValueError):
        raise ValueError(
            "{}: beta must be a positive finite number, got {!r}".format(
                label, beta))
    if not np.isfinite(beta_f) or beta_f <= 0.0:
        raise ValueError(
            "{}: beta must be a positive finite number, got {!r}".format(
                label, beta))
    return green


def g2_tail_coefficient(nmat, beta):
    """The Matsubara tail correction of a static pair bubble on the centered
    fermionic grid ``wn = (2n + 1 - nmat) pi / beta``: the window complement
    ``beta/4 - (1/beta) sum_window 1/wn^2`` of the exact full sum, added to
    ``G2[i, i, l, l]``. Written in the odd integers ``r = 2n + 1 - nmat``,
    ``beta (1/4 - (1/pi^2) sum 1/r^2)``, so every intermediate stays O(1)
    whatever beta (the wn-based form underflows wn^2 to 0 for extreme
    beta). ``nmat`` must be even and positive (the callers check it)."""
    r = 2.0 * np.arange(nmat) + 1.0 - nmat
    return beta * (0.25 - np.sum(1.0 / r**2) / np.pi**2)


def _g2_from_green(green, beta, tail=False):
    """Static two-particle bubble ``G2[i,j,l,m](k) = (T) sum_n
    G_{ij}(k, iw_n) G_{lm}(-k, -iw_n)`` (``T = 1/beta``).

    This is the bond-kernel implementation (roll+flip for ``G(-k, -w_n)``,
    per-site batched GEMM over the Matsubara axis). With ``tail=True`` it adds
    the same analytic ``1/wn**2`` window-complement correction as
    :func:`hwave.solver.eliashberg.kernel._calc_g2`; the default remains the historical raw-window
    behavior for direct callers, while the top-level solver forwards its
    ``[eliashberg] g2_tail`` setting explicitly.
    """
    norb = green.shape[0]
    Nx, Ny, Nz, nmat = green.shape[2], green.shape[3], green.shape[4], green.shape[5]
    nvol = Nx * Ny * Nz
    green_inv = np.roll(
        green[:, :, ::-1, ::-1, ::-1, ::-1], (1, 1, 1), (2, 3, 4))
    A = green.reshape(norb * norb, nvol, nmat)
    Bm = green_inv.reshape(norb * norb, nvol, nmat)
    As = np.moveaxis(A, 1, 0)
    Bs = np.moveaxis(Bm, 1, 0)
    G2 = np.moveaxis(As @ Bs.transpose(0, 2, 1), 0, 2)  # (norb^2, norb^2, nvol)
    G2 = G2.reshape(norb, norb, norb, norb, Nx, Ny, Nz)
    G2 = G2 / beta
    if tail:
        if nmat <= 0 or nmat % 2 != 0:
            raise ValueError(
                "the Matsubara tail correction (g2_tail) requires an even, "
                "positive number of frequencies on the centered fermionic "
                "grid; the Green function has nmat = {}".format(nmat))
        coeff = g2_tail_coefficient(nmat, beta)
        di = np.arange(norb)
        G2[di[:, None], di[:, None], di[None, :], di[None, :]] += coeff
    return G2


# ---------------------------------------------------------------------------
# bond bubble memory contract  --  read together with eliashberg.bond._bond_memory_estimate
# ---------------------------------------------------------------------------
#
# The resource preflight (``eliashberg.bond._bond_resource_preflight``) refuses a run whose
# estimated peak exceeds ``bond_memory_cap_gb``. That guard is only worth
# anything if the estimate is not an UNDERCOUNT, so the shared kernel's
# ``bubble.bond_bubble_static`` (the PRODUCTION streaming assembly, the sole
# implementation since the unified-bubble-kernel series' Task 11 legacy
# deletion) is written to a fixed, documented working set: every temporary is
# released (``del`` / in-place rescaling) as soon as it is consumed, and the
# two counts below are imported FROM ``hwave.solver.bubble`` -- which owns
# the canonical definition -- so the value actually used by
# ``eliashberg.bond._bond_memory_estimate`` always matches what the PRODUCTION path
# allocates. ``tests/test_sc_bond.py`` measures the real
# ``bubble.bond_bubble_static`` peak against the budget.
#
# The per-pair high-water mark is inside ``tau_to_boson(chi0_qt)`` in the
# channel-pair loop:
#
#   ``norb**4``-sized, on the ``(N_q, nmat)`` grid (BOND_BUBBLE_N4_BUFFERS;
#   the shared kernel's per-pair generator, ``bubble._iter_bond_channel_
#   pairs``, matches this same count -- its own risk of an extra buffer
#   (the previous pair's block staying alive across ``yield`` in the
#   generator's suspended frame) is closed by an explicit ``del`` right
#   after the ``yield``, documented beside the constant in
#   ``hwave.solver.bubble``):
#     1. ``chi0_qt``            -- the q,tau bubble being transformed
#     2. ``arr * omg``          -- tau_to_boson's internal phase-multiplied copy
#     3. the ``ifft`` output    -- becomes ``chi0_qw`` (rescaled IN PLACE)
#   (``chi0_rt`` is ``del``-ed right after ``spatial_fftn`` consumes it, and
#   the previous iteration's ``chi0_qw`` right after its block is stored, so
#   neither is alive here. ``spatial_fftn``'s own axis-by-axis pipeline holds
#   at most the same three.)
#
#   ``norb**2``-sized, on the ``(N_q, nmat)`` grid (BOND_BUBBLE_N2_BUFFERS,
#   the input ``green`` NOT included -- the preflight budgets that separately
#   as ``carrier_bytes``):
#     1. ``green_rev``          -- G(-r,-tau) (an np.flip VIEW of one np.roll)
#     2. ``G_fwd_sgn``          -- G(r,tau)*sgn(tau)
#     3. one transient          -- covers ``green_rev_shifted`` in the loop and,
#                                  in the setup phase (where no ``norb**4``
#                                  buffer exists yet), the fft temporaries of
#                                  ``fermion_to_tau``/``spatial_ifftn``
#   (``green_kt`` and ``green_rt`` are ``del``-ed as soon as they are consumed.)
#
# The output ``chi_bar`` is ``(N_q, ND, ND)`` and is already one of the
# ``eliashberg.bond._BOND_N_Q_ARRAYS`` q-resolved arrays, so it is not counted twice here.
BOND_BUBBLE_N4_BUFFERS = _bubble.BOND_BUBBLE_N4_BUFFERS
BOND_BUBBLE_N2_BUFFERS = _bubble.BOND_BUBBLE_N2_BUFFERS


def _sc_to_canonical(green):
    """``(p, p, Nx, Ny, Nz, nmat) -> (1, nmat, Nx*Ny*Nz, p, p)``.

    A PRIVATE, local copy of the same transpose/reshape/block-axis-insert
    ``eliashberg.kernel._green_sc_to_canonical`` uses -- duplicated rather than imported
    because ``sc.py`` already imports this module (importing back would be
    circular); :func:`bond_bubble` (below) is the only caller.
    """
    p, p2, Nx, Ny, Nz, nmat = green.shape
    if p2 != p:
        raise ValueError(
            "bond_bubble: green's two orbital axes must both equal norb; "
            "got shape {}".format(green.shape))
    transposed = green.transpose(5, 2, 3, 4, 0, 1)      # (nmat,Nx,Ny,Nz,p,p)
    canonical = transposed.reshape(nmat, Nx * Ny * Nz, p, p)[np.newaxis, ...]
    return np.ascontiguousarray(canonical)


def bond_bubble(green, bond_set, beta):
    """Compatibility wrapper for the enlarged bond-channel bubble
    ``chi_bar(q; Delta r, Delta r')``.

    SAME signature and return as the original implementation (numerically
    pinned against it while both existed -- see
    ``tests.test_bubble_kernel.TestBubbleOldVsNewBondStatic``, now a
    self-consistency gate against the shared kernel's other independent
    oracles): converts ``green`` to the shared kernel's canonical layout and
    delegates to :func:`hwave.solver.bubble.bond_bubble_static`. TAIL-OFF
    ALWAYS -- this signature carries no tail argument, so it can only
    reproduce the original raw finite-``nmat`` sum; the production
    tail-corrected bond path (``eliashberg.bond._build_bond_operator``) calls
    ``bubble.bond_bubble_static`` directly with the Green carrier's
    ``deflated_kw``/``green0_tail`` instead of going through this function.
    The ``np.asarray`` coercion below is a CPU-compatibility shim kept for
    this established signature; the production path (sc.py's Green
    carrier into ``bubble.bond_bubble_static``) is device-clean and is
    what carries the GPU claims.

    Parameters
    ----------
    green : ndarray, shape (norb, norb, Nx, Ny, Nz, nmat)
        k-space, Matsubara-frequency Green's function in the ``sc.py``
        layout/normalization (see ``hwave.solver.eliashberg.bond._build_bond_green`` /
        ``hwave.solver.eliashberg.io._load_flex_green``): ``iomega_n = (2n+1-nmat)*pi/beta``.
    bond_set : BondSetView or compatible
        Bond-channel topology (``delta_r``, ``n_channels``), e.g. a
        :class:`BondSetView` of :func:`resolve_bond_topology`.
    beta : float
        Inverse temperature.

    Returns
    -------
    chi_bar : ndarray, shape (Nx, Ny, Nz, ND, ND), complex
        Static (zero bosonic frequency) enlarged bubble; ``ND = norb**2 * B``.
    """
    green = np.asarray(green)
    if green.ndim != 6:
        raise ValueError(
            "bond_bubble: green must have shape (norb, norb, Nx, Ny, Nz, "
            "nmat); got ndim={} shape={}".format(green.ndim, green.shape)
        )
    norb, norb2, Nx, Ny, Nz, nmat = green.shape
    if norb2 != norb:
        raise ValueError(
            "bond_bubble: green's two orbital axes must both equal norb; "
            "got shape {}".format(green.shape)
        )

    canonical = _sc_to_canonical(green)
    chi_bar_flat = _bubble.bond_bubble_static(
        canonical, None, beta, bond_set, spatial_shape=(Nx, Ny, Nz))
    nD = chi_bar_flat.shape[-1]
    return chi_bar_flat.reshape(Nx, Ny, Nz, nD, nD)


# ===========================================================================
# lambda attribution on the symmetrized (Hermitian) kernel  --  spec S4.5
# ===========================================================================
#
# The bond kernel factorizes as ``K = -Gamma W`` where ``W`` is the static pair
# weight ``w = GG`` (multiplication by ``G2`` at each k, applied first inside
# every matvec) and ``Gamma`` is the pairing vertex (the (1/N)-normalized
# k,k'-convolution).  The spec's symmetrized kernel is the ``sqrt(w)``
# similarity
#
#     K~ = -sqrt(W) Gamma sqrt(W) = sqrt(W) K sqrt(W)^{-1},
#
# which is Hermitian (hence has a real spectrum) exactly when ``W`` is
# Hermitian positive semi-definite and ``Gamma`` is Hermitian.  Two identities
# make this usable without ever forming ``sqrt(W)``:
#
#   * ``K~`` is Hermitian  <=>  ``M = W K`` is Hermitian
#     (``sqrt(W) K~ sqrt(W) = W K`` and ``sqrt(W) K~^dag sqrt(W) = K^dag W``),
#     so the runtime residual is measured on ``M``.  The equivalence is EXACT
#     ONLY AT ZERO RESIDUAL: writing ``D = K~ - K~^dag``, one has
#     ``M - M^dag = sqrt(W) D sqrt(W)``, hence
#     ``w_min ||D|| <= ||M - M^dag|| <= w_max ||D||``.
#     At a FINITE tolerance the two criteria therefore differ by ``W``'s
#     conditioning, and a plain absolute tolerance on ``||M - M^dag||`` is
#     effectively ``tol / w_min`` on the quantity that matters (a violation
#     living on a small-``w`` index would pass).  :func:`
#     check_hermitian_preconditions` therefore applies the EXACT two-sided
#     rescaling ``K~ = W^-1/2 M W^-1/2`` (:func:`_metric_inverse_sqrt` /
#     :func:`_refer_to_ktilde`) and compares ``||K~ - K~^dag||`` against
#     ``max(atol, rtol ||K~||)`` -- BOTH sides referred to ``K~``.  Referring
#     only the residual (by the loose ``/w_min`` upper bound) while keeping the
#     ``||M||`` scale would make the relative criterion ``w_min`` times
#     stricter than requested, i.e. tighten it with beta and refuse legitimate
#     kernels; both numbers are reported.
#   * the Rayleigh quotient of ``K~`` at ``v~ = sqrt(W) v`` equals the
#     ``W``-weighted Rayleigh quotient of ``K`` at ``v``:
#     ``<v~|K~|v~>/<v~|v~> = <v|W K|v>/<v|W|v>``,
#     which is what :func:`attribute_lambda` evaluates for each part.

def pair_weight(green, beta, *, g2_tail=False):
    """Static pair weight ``w = GG`` as the Hermitian metric of the kernel.

    This is the SAME object the Eliashberg operator applies to the gap before
    the vertex convolution (``X = G2 phi`` in the static bond operator,
    ``eliashberg.bond._build_bond_operator``, and in ``eliashberg.kernel._make_kernel_operator``), written as a matrix in the orbital-pair
    index so it can be used as an inner-product metric:

        ``W[k][(c,d),(e,f)] = G2_{c,e,d,f}(k)``,  ``G2 = T sum_n G(k,w_n)
        G(-k,-w_n)``.

    Parameters
    ----------
    green : ndarray, shape (norb, norb, Nx, Ny, Nz, nmat), complex
    beta : float

    Returns
    -------
    W : ndarray, shape (Nx, Ny, Nz, nd, nd), complex
        ``nd = norb**2``. For a centrosymmetric spin-degenerate input this is
        Hermitian and positive semi-definite (single band: real and ``>= 0``)
        -- the v1 precondition checked by
        :func:`check_hermitian_preconditions`.
    """
    green = _validate_green_beta(green, beta, "pair_weight")
    norb = green.shape[0]
    nd = norb * norb
    Nx, Ny, Nz = green.shape[2], green.shape[3], green.shape[4]
    G2 = _g2_from_green(green, beta, tail=g2_tail)  # (i,j,l,m,Nx,Ny,Nz)
    W = G2.transpose(0, 2, 1, 3, 4, 5, 6).reshape(nd, nd, Nx, Ny, Nz)
    return np.moveaxis(W, (0, 1), (3, 4)).copy()


def _apply_metric(weight, V):
    """Apply the metric ``W`` to a stack of row vectors ``V`` (``(d, n)``).

    ``weight`` may be

    * ``None`` -- identity metric;
    * a callable ``W(V) -> (d, n)``;
    * a 1-D array of length ``n`` -- a diagonal metric;
    * a 5-D array ``(Nx, Ny, Nz, nd, nd)`` -- the per-k orbital-pair blocks
      returned by :func:`pair_weight`, acting on vectors laid out as
      ``(norb, norb, Nx, Ny, Nz)`` raveled (the gap layout).
    """
    V = np.atleast_2d(np.asarray(V))
    if weight is None:
        return V
    if callable(weight):
        return np.atleast_2d(weight(V))
    W = np.asarray(weight)
    if W.ndim == 1:
        return V * W[np.newaxis, :]
    if W.ndim == 5:
        Nx, Ny, Nz, nd, nd2 = W.shape
        if nd != nd2:
            raise ValueError(
                "_apply_metric: the metric's last two axes must be square; "
                "got shape {}".format(W.shape))
        d, n = V.shape
        if n != nd * Nx * Ny * Nz:
            raise ValueError(
                "_apply_metric: vector length {} does not match the metric "
                "shape {} (expected nd*Nx*Ny*Nz = {})".format(
                    n, W.shape, nd * Nx * Ny * Nz))
        Vg = V.reshape(d, nd, Nx, Ny, Nz)
        out = np.einsum('xyzab,dbxyz->daxyz', W, Vg)
        return out.reshape(d, n)
    raise ValueError(
        "_apply_metric: unsupported metric of shape {}; expected None, a "
        "callable, a 1-D diagonal, or a 5-D (Nx, Ny, Nz, nd, nd) array"
        .format(W.shape))


def _metric_inner(weight, A, B):
    """Gram matrix ``G[i,j] = <a_i, b_j>_W = a_i^dag W b_j`` for row stacks."""
    A = np.atleast_2d(np.asarray(A))
    WB = _apply_metric(weight, B)
    return np.conj(A) @ WB.T


def check_hermitian_preconditions(operator, weight, *, atol=1.0e-8,
                                  rtol=1.0e-8, dense_limit=1024, n_probe=16,
                                  seed=20260726, label="bond", parts=None):
    """Check the v1 runtime preconditions of the Hermitian static path (S4.5).

    The static solver reports ``lambda`` as a real eigenvalue/Rayleigh quotient
    of the symmetrized kernel ``K~ = -sqrt(w) Gamma sqrt(w)``. That is only
    legitimate when the supplied Green function has the inversion/time-reversal
    symmetry which makes the pair weight ``w = GG`` **Hermitian and positive
    semi-definite** (single band: real and ``>= 0``) and the vertex ``Gamma``
    Hermitian. Both are verified here; a violation **raises** -- v1 does not
    fall back to a non-Hermitian biorthogonal solve (documented follow-up).

    Parameters
    ----------
    operator : LinearOperator
        The FULL Eliashberg kernel ``K`` (not one of the parts).
    weight : ndarray or None
        The pair weight metric, see :func:`pair_weight` / :func:`_apply_metric`.
    atol, rtol : float, optional
        A residual ``r`` passes when ``r <= max(atol, rtol * scale)`` with
        ``scale`` the corresponding Frobenius/element scale.

        **Tolerance convention for the KERNEL check (both sides referred to
        ``K~``).** The runtime residual is measured on ``M = W K``, but the
        criterion is about ``K~``; since ``M = sqrt(W) K~ sqrt(W)``, the check
        applies the EXACT two-sided rescaling ``K~ = W^-1/2 M W^-1/2`` and
        compares ``||K~ - K~^dag||_F`` against ``max(atol, rtol ||K~||_F)``.
        Both quantities live on the same object, so ``rtol`` means exactly
        what it says -- a relative asymmetry of the symmetrized kernel -- and
        the criterion does NOT tighten as ``min w`` shrinks with beta (review
        fix I1). The ``M``-referred numbers are reported alongside. When the
        metric carries no spectral information (``None``/callable) the check
        stays on ``M``, which is then ``K~`` itself.
    dense_limit : int, optional
        Build ``K`` densely (``vec_size`` matvecs, ``vec_size**2`` complex
        entries) when ``vec_size <= dense_limit``, giving an EXACT Hermiticity
        residual; the default keeps that below ~16 MB / ~1k matvecs.

        **Cost of the dense branch (review fix I-4).** The ``vec_size``
        matvecs above build the FULL kernel only; when ``parts`` is given
        (the normal production call from ``eliashberg.bond._build_bond_operator``, which
        always passes ``{"pp": ..., "fl": ...}``) the part-wise check below
        densely builds EACH part too, for a TOTAL of ``3 * vec_size`` bond
        kernel matvecs before the eigensolve even starts. With the default
        ``dense_limit = 1024``, a 32x32 single-band production grid
        (``vec_size = norb**2 * Nx * Ny * Nz = 1 * 32 * 32 * 1 = 1024``) sits
        EXACTLY at the limit, so this precondition check alone costs ~3072
        bond-kernel matvecs -- each itself an ``O(B)`` FFT-factorized
        operation (``eliashberg_bond.BondPairKernel``), not a cheap dense
        matrix-vector product. This is a one-time up-front cost per
        Eliashberg solve (not per SCF/eigensolver iteration), but it is not
        negligible at this grid size; ``bond_precondition_dense_limit`` is
        the escape hatch (forces the cheaper randomized-probe estimator
        instead, see below).

        Above ``dense_limit``, a randomized (Hutchinson-style) estimate of the same Frobenius norm is
        used: ``E|a^dag M b|^2 = ||M||_F^2`` for unit-variance complex Gaussian
        probes, from ``n_probe`` probe pairs seeded by ``seed``
        (deterministic run to run). The estimator cannot produce a FALSE
        ALARM -- an exactly Hermitian ``M`` gives ``a^dag(M-M^dag)b = 0`` for
        every probe -- it can only be less sensitive to a small violation than
        the dense residual. Each probe pair costs FOUR matvecs: two for the
        ``M``-referred diagnostic and two for the ``K~``-referred criterion
        (the same probes rescaled by ``W^-1/2``).
    n_probe, seed : int, optional
    label : str, optional
        Prefix used in the error messages.
    parts : dict[str, LinearOperator], optional
        Additive pieces of ``operator`` (e.g. ``{"pp": K_pp, "fl": K_fl}``).
        The S4.5 attribution reports a REAL Rayleigh quotient for each part
        separately, which needs each part -- not only their sum -- Hermitian
        in the ``W`` metric; a violation that cancels between the parts is
        invisible in the full-kernel residual. Checked in the DENSE branch
        only (the probe estimator would cost another ``n_probe`` matvecs per
        part for a diagnostic that is not a hard precondition) and reported as
        ``part_hermiticity_residual_<name>`` /
        ``part_hermiticity_residual_ktilde_<name>``. A violation WARNS rather
        than raising: the reported ``lambda`` (the full kernel) is still
        legitimate, only its pp/fl split becomes questionable -- and
        :func:`attribute_lambda` independently reports the imaginary parts.

    Returns
    -------
    diagnostics : dict
        ``weight_hermiticity_residual``, ``weight_min_eigenvalue``,
        ``weight_scale``, ``kernel_hermiticity_residual`` (absolute Frobenius
        norm of ``W K - (W K)^dag``), ``kernel_hermiticity_residual_ktilde``
        (the EXACT ``||K~ - K~^dag||_F``, the quantity compared against the
        tolerance), ``kernel_hermiticity_scale``/``..._scale_ktilde``,
        ``kernel_hermiticity_relative``/``..._relative_ktilde``,
        ``kernel_hermiticity_referral``, ``method`` ("dense" or "probe"),
        and, when ``parts`` is given and the dense branch ran, one
        ``part_hermiticity_residual*_<name>`` entry per part.

    Raises
    ------
    ValueError
        If the pair weight is not Hermitian / not positive semi-definite, or
        the symmetrized kernel is not Hermitian, within tolerance.
    """
    diagnostics = {}

    # --- 1/2: the pair weight w = GG must be Hermitian and >= 0 ------------
    if weight is None or callable(weight):
        diagnostics["weight_hermiticity_residual"] = 0.0
        diagnostics["weight_min_eigenvalue"] = float("nan")
        diagnostics["weight_scale"] = float("nan")
    else:
        W = np.asarray(weight)
        if W.ndim == 1:
            # diagonal metric: "Hermitian" = real, "PSD" = every entry >= 0
            herm_res = float(np.abs(np.imag(W)).max())
            scale = float(np.abs(W).max())
            min_eig = float(np.real(W).min())
        elif W.ndim == 5:
            herm_res = float(np.abs(W - np.conj(np.swapaxes(W, -1, -2))).max())
            scale = float(np.abs(W).max())
            Wh = 0.5 * (W + np.conj(np.swapaxes(W, -1, -2)))
            min_eig = float(np.linalg.eigvalsh(Wh).min())
        else:
            raise ValueError(
                "check_hermitian_preconditions: unsupported metric shape {}"
                .format(W.shape))
        tol = max(atol, rtol * max(scale, 1.0))
        diagnostics["weight_hermiticity_residual"] = herm_res
        diagnostics["weight_min_eigenvalue"] = min_eig
        diagnostics["weight_scale"] = scale
        if herm_res > tol:
            raise ValueError(
                "[{}] the static pair weight w = GG is NOT Hermitian "
                "(max |w - w^dag| = {:.3e} > tol {:.3e}). The v1 Hermitian "
                "path requires a Green function with the inversion/"
                "time-reversal symmetry that makes w real (single band) / "
                "Hermitian (multi-orbital) and >= 0, so that "
                "K~ = -sqrt(w) Gamma sqrt(w) has a real spectrum. v1 does NOT "
                "fall back to a non-Hermitian biorthogonal solve (deferred "
                "follow-up): supply a symmetric green.npz or disable "
                "bond_channels.".format(label, herm_res, tol))
        if min_eig < -tol:
            raise ValueError(
                "[{}] the static pair weight w = GG is NOT positive "
                "semi-definite (min eigenvalue = {:.3e} < -tol {:.3e}). The "
                "sqrt(w) similarity that symmetrizes the Eliashberg kernel "
                "does not exist, so the reported lambda would not be a real "
                "Rayleigh quotient. v1 errors instead of running a "
                "non-Hermitian biorthogonal solve (deferred follow-up)."
                .format(label, min_eig, tol))

    # --- 3: Hermiticity of the symmetrized kernel, via M = W K ------------
    #
    # Tolerance convention (review fix I1): BOTH the residual and the scale it
    # is compared against are referred to K~, by the EXACT two-sided rescaling
    # K~ = W^-1/2 M W^-1/2 (see the module comment above) -- never by the
    # ||M - M^dag||/w_min upper bound. Referring only the residual (as the
    # first version of this check did) makes the relative criterion w_min
    # times stricter than requested, i.e. it tightens with beta and refuses
    # legitimate kernels at large beta; referring neither lets a violation
    # localized on a small-w index pass. When W carries no spectral
    # information (None / callable metric) the check stays on M, which for
    # W = I IS K~, so the two sides are consistent there too.
    Winv_sqrt = _metric_inverse_sqrt(weight)
    n = operator.shape[0]
    if n <= dense_limit:
        K = np.zeros((n, n), dtype=complex)
        for i in range(n):
            e = np.zeros(n, dtype=complex)
            e[i] = 1.0
            K[:, i] = operator.matvec(e)
        # columns of M = W K are W (K e_j)
        M = _apply_metric(weight, K.T).T
        resid = float(np.linalg.norm(M - np.conj(M.T)))
        scale = float(np.linalg.norm(M))
        N = _refer_to_ktilde(M, Winv_sqrt)
        resid_kt = float(np.linalg.norm(N - np.conj(N.T)))
        scale_kt = float(np.linalg.norm(N))
        method = "dense"
    else:
        rng = np.random.default_rng(seed)
        res_acc = 0.0
        scale_acc = 0.0
        res_kt_acc = 0.0
        scale_kt_acc = 0.0
        for _ in range(int(n_probe)):
            a = (rng.normal(size=n) + 1j * rng.normal(size=n)) / np.sqrt(2.0)
            b = (rng.normal(size=n) + 1j * rng.normal(size=n)) / np.sqrt(2.0)
            # <a|M|b> and <b|M|a> with M = W K, then the same probes on
            # K~ = W^-1/2 M W^-1/2 (i.e. the probes rescaled by W^-1/2)
            for tag in ("M", "kt"):
                if tag == "M":
                    u, v = a, b
                else:
                    if Winv_sqrt is None:
                        continue
                    u = _apply_metric(Winv_sqrt, a[np.newaxis, :])[0]
                    v = _apply_metric(Winv_sqrt, b[np.newaxis, :])[0]
                Ku = operator.matvec(u)
                Kv = operator.matvec(v)
                Wu = _apply_metric(weight, u[np.newaxis, :])[0]
                Wv = _apply_metric(weight, v[np.newaxis, :])[0]
                aMb = np.vdot(Wu, Kv)
                bMa = np.vdot(Wv, Ku)
                if tag == "M":
                    res_acc += abs(aMb - np.conj(bMa)) ** 2
                    scale_acc += abs(aMb) ** 2
                else:
                    res_kt_acc += abs(aMb - np.conj(bMa)) ** 2
                    scale_kt_acc += abs(aMb) ** 2
        resid = float(np.sqrt(res_acc / n_probe))
        scale = float(np.sqrt(scale_acc / n_probe))
        if Winv_sqrt is None:
            resid_kt, scale_kt = resid, scale
        else:
            resid_kt = float(np.sqrt(res_kt_acc / n_probe))
            scale_kt = float(np.sqrt(scale_kt_acc / n_probe))
        method = "probe"

    rel = resid / scale if scale > 0.0 else 0.0
    rel_kt = resid_kt / scale_kt if scale_kt > 0.0 else 0.0
    diagnostics["kernel_hermiticity_residual"] = resid
    diagnostics["kernel_hermiticity_scale"] = scale
    diagnostics["kernel_hermiticity_relative"] = rel
    diagnostics["kernel_hermiticity_residual_ktilde"] = resid_kt
    diagnostics["kernel_hermiticity_scale_ktilde"] = scale_kt
    diagnostics["kernel_hermiticity_relative_ktilde"] = rel_kt
    diagnostics["kernel_hermiticity_referral"] = (
        "ktilde" if Winv_sqrt is not None else "M (no spectral metric)")
    diagnostics["method"] = method

    tol_k = max(atol, rtol * scale_kt)
    if resid_kt > tol_k:
        raise ValueError(
            "[{}] the symmetrized Eliashberg kernel K~ = -sqrt(w) Gamma "
            "sqrt(w) is NOT Hermitian: ||K~ - K~^dag||_F = {:.3e} "
            "(K~-scale {:.3e}, relative {:.3e}) exceeds tol {:.3e} "
            "[{} check; the same residual on M = W K is {:.3e} with scale "
            "{:.3e}]. Its spectrum is then not guaranteed real and the "
            "lambda = lambda^pp + lambda^fl attribution as REAL Rayleigh "
            "quotients would be meaningless. v1 errors instead of running a "
            "non-Hermitian biorthogonal solve (documented follow-up)."
            .format(label, resid_kt, scale_kt, rel_kt, tol_k, method,
                    resid, scale))

    # --- 4: part-wise Hermiticity (dense branch only; diagnostic) ---------
    if parts and method == "dense":
        for name in sorted(parts):
            op_part = parts[name]
            Kp = np.zeros((n, n), dtype=complex)
            for i in range(n):
                e = np.zeros(n, dtype=complex)
                e[i] = 1.0
                Kp[:, i] = op_part.matvec(e)
            Mp = _apply_metric(weight, Kp.T).T
            r_p = float(np.linalg.norm(Mp - np.conj(Mp.T)))
            s_p = float(np.linalg.norm(Mp))
            Np = _refer_to_ktilde(Mp, Winv_sqrt)
            r_p_kt = float(np.linalg.norm(Np - np.conj(Np.T)))
            s_p_kt = float(np.linalg.norm(Np))
            diagnostics["part_hermiticity_residual_" + name] = r_p
            diagnostics["part_hermiticity_residual_ktilde_" + name] = r_p_kt
            diagnostics["part_hermiticity_scale_" + name] = s_p
            tol_p = max(atol, rtol * max(s_p_kt, scale_kt))
            if r_p_kt > tol_p:
                logger.warning(
                    "[%s] the '%s' part of the Eliashberg kernel is NOT "
                    "Hermitian in the pair-weight metric "
                    "(||K~_%s - K~_%s^dag||_F = %.3e > tol %.3e) even though "
                    "the FULL kernel passes -- the violation cancels between "
                    "the parts. lambda itself is still a real Rayleigh "
                    "quotient, but its lambda^pp / lambda^fl split (spec "
                    "S4.5) is not trustworthy; check the imaginary parts "
                    "reported by attribute_lambda.",
                    label, name, name, name, r_p_kt, tol_p)

    return diagnostics


def _metric_inverse_sqrt(weight, rcond=None):
    """``W^-1/2`` for the metrics :func:`_apply_metric` understands, or ``None``.

    Returned in the SAME kind/shape as ``weight`` (1-D diagonal or 5-D per-k
    blocks) so it can be fed straight back to :func:`_apply_metric`. It is what
    refers a ``M = W K`` residual EXACTLY to ``K~ = W^-1/2 M W^-1/2`` (review
    fix I1), instead of the conditioning-dependent ``/w_min`` bound.

    Directions whose weight is below ``rcond * w_max`` (default
    ``sqrt(eps) w_max``) carry no pair weight -- the kernel's matching column
    is proportional to it, since ``K = -Gamma W`` -- and are mapped to zero (a
    pseudo-inverse), so a numerically null weight cannot amplify roundoff into
    a false alarm.

    ``None`` is returned for a ``None``/callable metric, whose spectrum is not
    available; the caller then keeps the check on ``M`` (which for ``W = I``
    IS ``K~``).
    """
    if weight is None or callable(weight):
        return None
    W = np.asarray(weight)
    if rcond is None:
        rcond = float(np.sqrt(np.finfo(float).eps))
    if W.ndim == 1:
        w = np.real(np.asarray(W, dtype=complex))
        if w.size == 0:
            return w
        cut = rcond * float(np.abs(w).max())
        out = np.zeros_like(w)
        good = w > cut
        out[good] = 1.0 / np.sqrt(w[good])
        return out
    if W.ndim == 5:
        Wh = 0.5 * (W + np.conj(np.swapaxes(W, -1, -2)))
        evals, evecs = np.linalg.eigh(Wh)
        if evals.size == 0:
            return None
        cut = rcond * float(np.abs(evals).max())
        inv = np.where(evals > cut,
                       1.0 / np.sqrt(np.where(evals > cut, evals, 1.0)), 0.0)
        return (evecs * inv[..., np.newaxis, :]) @ np.conj(
            np.swapaxes(evecs, -1, -2))
    return None


def _refer_to_ktilde(M, Winv_sqrt):
    """``K~ = W^-1/2 M W^-1/2`` for the dense ``M = W K`` (identity if None).

    ``_apply_metric(S, X)`` evaluates ``X S^T``, so ``S M`` is
    ``_apply_metric(S, M.T).T`` and the right multiplication uses
    ``A S = conj(conj(A) S^T)`` (``S`` is Hermitian).
    """
    if Winv_sqrt is None:
        return M
    left = _apply_metric(Winv_sqrt, M.T).T               # S M
    return np.conj(_apply_metric(Winv_sqrt, np.conj(left)))


def attribute_lambda(vec, weight, op_pp, op_fl, op_full=None,
                     atol_imag=1.0e-6):
    """Split ``lambda`` into its bare-pp and fluctuation parts (spec S4.5).

    Evaluates the REAL Rayleigh quotients of the symmetrized kernel,

        ``lambda^X = <v~|K~^X|v~> / <v~|v~> = <v|W K^X|v> / <v|W|v>``
        with ``v~ = sqrt(W) v``,

    for ``X in {pp, fl}``; because ``K = K^pp + K^fl`` the two add up to the
    full quotient exactly. Call
    :func:`check_hermitian_preconditions` first -- the quotients are only real
    (and the split only meaningful) on the Hermitian path.

    Parameters
    ----------
    vec : ndarray
        The converged eigenvector/gap (any shape; raveled internally).
    weight : ndarray or None
        The pair weight metric (:func:`pair_weight`).
    op_pp, op_fl : LinearOperator
        The instantaneous and fluctuation parts of the static bond operator
        (``eliashberg.bond._build_bond_operator``).
    op_full : LinearOperator, optional
        The full kernel. When given, ``lambda`` is its own Rayleigh quotient
        and ``sum_residual`` reports ``|lambda - (lambda^pp + lambda^fl)|``
        (an operator-identity check); otherwise ``lambda`` is the sum.
    atol_imag : float, optional
        Tolerance on the imaginary part of each quotient (a diagnostic; it is
        reported, not enforced -- the enforcement is the precondition check).

    Returns
    -------
    dict with keys ``lambda``, ``lambda_pp``, ``lambda_fl``, ``imag``,
    ``imag_pp``, ``imag_fl``, ``sum_residual``, ``metric_norm``,
    ``imag_within_tol``.
    """
    v = np.asarray(vec).ravel()
    Wv = _apply_metric(weight, v[np.newaxis, :])[0]
    den = np.vdot(v, Wv)
    den_real = float(den.real)
    if den_real <= 0.0:
        raise ValueError(
            "attribute_lambda: the W-norm of the eigenvector is {:.3e} <= 0; "
            "the pair weight is not positive definite on this vector, so the "
            "Rayleigh quotient is not defined. Run "
            "check_hermitian_preconditions first.".format(den_real))

    def _quotient(op):
        q = np.vdot(Wv, op.matvec(v)) / den_real
        return float(q.real), float(q.imag)

    lam_pp, im_pp = _quotient(op_pp)
    lam_fl, im_fl = _quotient(op_fl)
    if op_full is not None:
        lam, im = _quotient(op_full)
    else:
        lam, im = lam_pp + lam_fl, im_pp + im_fl
    return {
        "lambda": lam,
        "lambda_pp": lam_pp,
        "lambda_fl": lam_fl,
        "imag": im,
        "imag_pp": im_pp,
        "imag_fl": im_fl,
        "sum_residual": abs(lam - (lam_pp + lam_fl)),
        "metric_norm": den_real,
        "imag_within_tol": bool(max(abs(im), abs(im_pp), abs(im_fl))
                                <= atol_imag * max(1.0, abs(lam))),
    }


# ===========================================================================
# invariant-subspace tracking across a V sweep  --  spec S7.7
# ===========================================================================

def cluster_eigenvalues(evals, deg_tol=1.0e-3):
    """Group eigenvalues into near-degenerate clusters (spec S7.7 (iii)).

    Sorted by descending real part; consecutive eigenvalues whose COMPLEX
    distance ``|lambda_i - lambda_j|`` is at most ``deg_tol`` join the same
    cluster (single-linkage), so a cluster is the numerically-degenerate
    invariant subspace the tracker follows.

    The distance is the full complex modulus, not ``|Re lambda_i -
    Re lambda_j|``: on the Hermitian static path the spectrum is real and the
    two agree, but a kernel that has drifted off that path (or an ARPACK
    result with a residual imaginary part) can produce eigenvalues sharing a
    real part while being physically distinct, and merging those into one
    "degenerate" subspace would make the tracker follow a span that is not
    invariant.

    Returns
    -------
    list[list[int]]
        Index lists into ``evals``, clusters ordered by descending leading
        real part.
    """
    evals = np.asarray(evals)
    if evals.size == 0:
        return []
    order = list(np.argsort(-evals.real))
    clusters = [[order[0]]]
    for idx in order[1:]:
        if abs(evals[idx] - evals[clusters[-1][-1]]) <= deg_tol:
            clusters[-1].append(idx)
        else:
            clusters.append([idx])
    return [[int(i) for i in c] for c in clusters]


def orthonormalize(vectors, weight=None, rank_tol=1.0e-12):
    """``W``-orthonormal basis of the span of ``vectors`` (rows).

    Uses the eigendecomposition of the Gram matrix ``G_ij = <v_i, v_j>_W``
    (Hermitian positive semi-definite), dropping directions whose Gram
    eigenvalue falls below ``rank_tol`` times the largest -- so a numerically
    rank-deficient set yields a smaller but still orthonormal basis.
    """
    V = np.atleast_2d(np.asarray(vectors, dtype=complex))
    G = _metric_inner(weight, V, V)
    G = 0.5 * (G + np.conj(G.T))
    w, U = np.linalg.eigh(G)
    if w.size == 0 or w.max() <= 0.0:
        return np.zeros((0, V.shape[1]), dtype=complex)
    keep = w > rank_tol * w.max()
    C = U[:, keep] / np.sqrt(w[keep])[np.newaxis, :]
    return C.T @ V


def subspace_similarity(A, B, weight=None):
    """Principal-angle overlap of two subspaces in the ``W`` metric (S7.7 iv).

    Both row stacks are ``W``-orthonormalized; the singular values of the
    overlap matrix ``O_ij = <a_i, b_j>_W`` are the cosines of the principal
    angles. The returned score is the MEAN SQUARED cosine over
    ``min(dim A, dim B)`` -- a basis-invariant subspace similarity in
    ``[0, 1]`` (1 = one subspace contains the other). Comparing whole
    subspaces (rather than one vector) is what makes the tracking survive an
    arbitrary rotation inside a degenerate multiplet.

    Note that the mean (rather than the minimum or the product) makes the
    score comparable between clusters of DIFFERENT dimension, which is what
    :func:`track_subspace` needs -- but it also means EXACT TIES are possible
    (e.g. a seed split evenly over two one-dimensional clusters gives 0.5 for
    both). :func:`track_subspace` resolves such a tie in favour of the FIRST
    cluster in lambda-descending order (it keeps the incumbent best on a
    strict ``>`` comparison, and iterates clusters in the order
    :func:`cluster_eigenvalues` returns them).

    Returns
    -------
    (score, cosines) : (float, ndarray)
    """
    QA = orthonormalize(A, weight)
    QB = orthonormalize(B, weight)
    if QA.shape[0] == 0 or QB.shape[0] == 0:
        return 0.0, np.zeros(0)
    O = _metric_inner(weight, QA, QB)
    s = np.linalg.svd(O, compute_uv=False)
    s = np.clip(s, 0.0, 1.0)
    return float(np.mean(s ** 2)), s


def harmonic_decomposition(vectors, basis, weight=None):
    """Decompose a subspace onto a set of named form factors (spec S7.7).

    For each basis function ``b`` (``W``-normalized) the reported weight is the
    fraction of ``b`` captured by the subspace,
    ``||P_S b||_W^2 = sum_j |<q_j, b>_W|^2`` with ``{q_j}`` a ``W``-orthonormal
    basis of the subspace -- a number in ``[0, 1]``, invariant under any
    rotation inside the subspace.

    Parameters
    ----------
    vectors : ndarray, shape (d, n)
    basis : dict[str, ndarray]
        Named form factors (any shape; raveled). The odd basis of S7.7 is
        ``{sin kx, sin ky, sin kx (cos kx - cos ky),
        sin ky (cos ky - cos kx)}``.
    weight : metric, optional

    Returns
    -------
    dict[str, float]
    """
    Q = orthonormalize(vectors, weight)
    out = {}
    for name, b in basis.items():
        bv = np.asarray(b, dtype=complex).ravel()[np.newaxis, :]
        nb = _metric_inner(weight, bv, bv)[0, 0].real
        if nb <= 0.0:
            out[name] = 0.0
            continue
        bv = bv / np.sqrt(nb)
        if Q.shape[0] == 0:
            out[name] = 0.0
            continue
        ov = _metric_inner(weight, Q, bv)[:, 0]
        out[name] = float(np.sum(np.abs(ov) ** 2))
    return out


def track_subspace(points, *, seed=None, weight=None, deg_tol=1.0e-3,
                   basis=None, capture_tol=0.5, n_ev=None, max_n_ev=None,
                   rank_tol=1.0e-12):
    """Track one invariant subspace across a sequence of solves (spec S7.7).

    **This is the public API for SWEEP DRIVERS, not for a single solve.**
    Tracking is inherently MULTI-POINT: it follows one invariant subspace from
    one ``V`` (or ``T``, or doping) point to the next, so it needs a sequence
    of solves and cannot be evaluated inside a single ``sc.calc_eliashberg``
    run, which has exactly one point. A driver that sweeps ``V`` -- e.g. the
    single-band Onari milestone in ``tests/test_bond_onari_milestone.py``, or
    any user script that loops ``calc_eliashberg`` -- calls this directly with
    the per-point eigenpairs. The SINGLE-POINT pieces of the same analysis (the
    odd-harmonic decomposition of the leading state and the degeneracy
    clustering of its spectrum) are wired into the solver itself behind
    ``[eliashberg] bond_diagnostics = true`` and land in the eigenvalue file's
    provenance block; see ``eliashberg.bond._bond_diagnostics_record``.

    At every point the eigenpairs are clustered into near-degenerate
    invariant subspaces (``deg_tol``); the tracked subspace is the cluster of
    maximum principal-angle overlap (in the ``sqrt(GG)`` metric) with the
    previous point's tracked subspace -- **not** the maximum overlap of a
    single eigenvector, which is ill-defined inside a degenerate multiplet and
    can hop onto a nearby non-degenerate branch. The first point is anchored by
    maximal overlap with ``seed`` (the odd f-seed at ``V = 0``).

    **Tiebreak.** The score is the mean squared principal cosine over
    ``min(dim A, dim B)`` (:func:`subspace_similarity`); clusters are visited
    in the order :func:`cluster_eigenvalues` returns them (descending leading
    real part) and the incumbent best is only replaced on a STRICT
    improvement, so an exact tie is resolved to the first cluster in
    lambda-descending order.

    Parameters
    ----------
    points : sequence
        One entry per sweep point, each either

        * ``(evals, evecs)`` -- ``evecs`` a row stack (or sequence) of
          eigenvectors, ONE PER ROW (``scipy.sparse.linalg.eigs`` returns them
          as COLUMNS: pass ``vecs.T``), each of any shape (raveled here), or
        * a callable ``f(n_ev) -> (evals, evecs)`` -- then ``n_ev`` is
          **adaptive**: if the tracked subspace is not captured
          (best overlap ``< capture_tol``) the point is re-solved with twice as
          many eigenpairs, up to ``max_n_ev``.
    seed : ndarray, optional
        Anchor vector for the first point (e.g. the ``f_x`` gap seed). When
        ``None`` the leading cluster is taken.
    weight : metric, optional
        The ``sqrt(GG)`` metric (:func:`pair_weight`); ``None`` = identity.
    deg_tol : float, optional
        Degeneracy clustering tolerance (spec default ``1e-3``).
    basis : dict[str, ndarray], optional
        Odd harmonics for the per-point decomposition
        (:func:`harmonic_decomposition`).
    capture_tol : float, optional
        Minimum subspace overlap that counts as "captured".
    n_ev : int, optional
        Initial number of eigenpairs requested from callable points
        (default 6, the spec's ``num_eigenvalues`` default).
    max_n_ev : int, optional
        Ceiling for the adaptive escalation (default ``4 * n_ev``).

    Returns
    -------
    list[dict]
        One record per point: ``lambda`` (leading eigenvalue of the tracked
        subspace), ``eigenvalues``, ``dim``, ``cluster`` (indices), ``overlap``
        (subspace similarity with the previous point; with ``seed`` for the
        first), ``principal_cosines``, ``captured``, ``truncated``, ``n_ev``,
        ``harmonics``, and ``vectors`` (the ``W``-orthonormal basis of the
        tracked subspace).

    Notes
    -----
    **Window truncation.** A cluster that reaches the LOW end of the supplied
    eigenvalue window may be INCOMPLETE: the eigensolver was asked for
    ``n_ev`` eigenpairs and a degenerate multiplet can straddle that cut, so
    only part of the invariant subspace is returned. What comes back is then
    an ARBITRARY slice of the true eigenspace -- and with an ARPACK window
    started from an unpinned ``v0`` (``scipy.sparse.linalg.eigs`` reuses a
    process-global saved seed that every earlier call advances) it is a slice
    that depends on how many eigensolves the process happened to run before,
    which makes ``overlap``, ``harmonics`` and ``dim`` non-reproducible. Such
    a cluster is reported with ``truncated = True`` and, for CALLABLE points,
    triggers the same ``n_ev`` escalation as a capture failure -- even when
    the overlap happened to clear ``capture_tol``. Callers that pass fixed
    eigenpairs (a sweep driver holding precomputed spectra) get the flag and
    a warning, and should widen their own window.
    """
    if n_ev is None:
        n_ev = 6
    if max_n_ev is None:
        max_n_ev = 4 * n_ev

    records = []
    prev_basis = None
    if seed is not None:
        prev_basis = np.atleast_2d(np.asarray(seed, dtype=complex).ravel())

    for t, point in enumerate(points):
        n_ev_cur = int(n_ev)
        while True:
            if callable(point):
                evals, evecs = point(n_ev_cur)
            else:
                evals, evecs = point
            evals = np.asarray(evals)
            V = np.atleast_2d(np.asarray(
                [np.asarray(x, dtype=complex).ravel() for x in evecs]))
            n_ev_used = len(evals)

            clusters = cluster_eigenvalues(evals, deg_tol=deg_tol)
            best_score, best_cos, best_cluster = -1.0, np.zeros(0), None
            for cl in clusters:
                if prev_basis is None:
                    # no anchor: take the leading cluster
                    best_score, best_cos, best_cluster = 1.0, np.ones(1), cl
                    break
                score, cos = subspace_similarity(V[cl], prev_basis, weight)
                # strict ">" => an exact tie keeps the incumbent, i.e. the
                # first cluster in lambda-descending order (documented above)
                if score > best_score:
                    best_score, best_cos, best_cluster = score, cos, cl

            captured = bool(best_score >= capture_tol)
            # A cluster that touches the LOW end of the returned window may
            # have been cut in half by the eigensolver's n_ev truncation; see
            # the "Window truncation" note in the docstring. Escalate on that
            # too, not only on a capture failure -- a truncated multiplet can
            # clear capture_tol by luck while its basis (hence overlap,
            # harmonics and dim) is solver-state dependent.
            truncated = bool(
                best_cluster is not None and evals.size > 0
                and int(np.argmin(evals.real)) in best_cluster)
            if ((not captured or truncated) and callable(point)
                    and n_ev_cur < max_n_ev):
                n_ev_cur = min(2 * n_ev_cur, int(max_n_ev))
                continue
            break

        if best_cluster is None:
            raise ValueError(
                "track_subspace: point {} supplied no eigenpairs to track"
                .format(t))

        sub = V[best_cluster]
        Q = orthonormalize(sub, weight, rank_tol=rank_tol)
        lam_cluster = evals[best_cluster]
        record = {
            "lambda": float(np.max(lam_cluster.real)),
            "eigenvalues": lam_cluster,
            "dim": len(best_cluster),
            "cluster": list(best_cluster),
            "overlap": float(best_score),
            "principal_cosines": best_cos,
            "captured": captured,
            "truncated": truncated,
            "n_ev": int(n_ev_used),
            "vectors": Q,
        }
        if basis:
            record["harmonics"] = harmonic_decomposition(sub, basis, weight)
        if not captured:
            logger.warning(
                "track_subspace: point %d -- best subspace overlap %.3f is "
                "below capture_tol %.3f even at n_ev = %d (max_n_ev = %d). "
                "The tracked state may have left the computed eigenvalue "
                "window; increase num_eigenvalues.",
                t, best_score, capture_tol, n_ev_used, max_n_ev)
        if truncated:
            logger.warning(
                "track_subspace: point %d -- the tracked cluster (lambda = "
                "%.6g, dim %d) reaches the low end of the %d returned "
                "eigenpairs, so the degenerate multiplet may be TRUNCATED by "
                "the eigenvalue window. Its basis -- and therefore overlap, "
                "dim and harmonics -- is then an arbitrary slice of the true "
                "invariant subspace and is not reproducible; increase "
                "num_eigenvalues.",
                t, record["lambda"], record["dim"], n_ev_used)
        records.append(record)
        prev_basis = Q if Q.shape[0] > 0 else sub

    return records


# =============================================================================
# Phase W, Task 2 -- the master transverse bond topology
# =============================================================================
#
# Implements the "master transverse topology" of
# docs/superpowers/specs/2026-08-15-bond-transverse-design.md ("The
# enlarged transverse objects (contracts)" -> "The master transverse
# topology", "Canonical orbit rule", "Construction domain (binding for
# steps 2-3)"): `TransverseTopology`, `resolve_transverse_topology`,
# `iter_reversal_orbits`, `validate_topology_against_mesh`,
# `transverse_effective_activity`. This section stays general (topology and
# coefficient bookkeeping only) -- vertex construction (`W_pm_bond`, Phase W
# Task 3) and the bubble (`transverse_bond_bubble_static`, Task 4) are NOT
# built here; they consume this section's objects.

import collections as _collections  # local: keeps the append-only region
                                     # self-contained without touching the
                                     # module's top-of-file import block.

_TRANSVERSE_ACTIVE_TYPES = ("CoulombInter", "Ising", "Exchange")

# Every interaction type the shared resolver can read a bond shell from
# (#181 Tier 3 Phase A). A caller selects a subset as ``active_types``:
# the transverse (spin-flip) channel reads _TRANSVERSE_ACTIVE_TYPES, the
# longitudinal (spin/charge) channel _LONGITUDINAL_BOND_TYPES -- Hund is
# a longitudinal bond source with no transverse content. An off-site
# Exchange has no q-representable longitudinal content (Tier 2), so it
# never enters the channel-0 (Hartree) block, whose types are the density
# types _LONGITUDINAL_ACTIVE_TYPES; its longitudinal content is the
# bond-diagonal Fock crossing alone (``cross`` (+1, +1) of
# vertex_table.ADJUDICATED_SC), adjudicated against exact diagonalization
# (tests/test_bond_longitudinal_ed.py), so it is a bond source of the
# longitudinal channel. Its spin-flip content is the transverse channel's.
# An off-site PairHop (Phase C) is likewise a longitudinal bond source only:
# its S/C entries couple bond m to the reversed bond with the orbitals swapped
# (_add_pairhop_bond_entries). _LONGITUDINAL_BOND_TYPES is the fixed
# Exchange-only selection the existing tests use; production reads
# longitudinal_bond_types(), which adds each declared optional type.
_BOND_RESOLVABLE_TYPES = ("CoulombInter", "Hund", "Ising", "Exchange", "PairHop")
_LONGITUDINAL_ACTIVE_TYPES = ("CoulombInter", "Hund", "Ising")
_LONGITUDINAL_BOND_TYPES = ("CoulombInter", "Hund", "Ising", "Exchange")
#: off-site types that are bond sources of the longitudinal channel only when
#: declared (an input without them keeps its previous topology and metadata)
_LONGITUDINAL_OPTIONAL_TYPES = ("Exchange", "PairHop")


def longitudinal_bond_types(offsite_types):
    """The types the longitudinal bond topology reads for a split whose
    off-site types are ``offsite_types``: the density types, plus each of
    :data:`_LONGITUDINAL_OPTIONAL_TYPES` that is declared off-site."""
    return _LONGITUDINAL_ACTIVE_TYPES + tuple(
        t for t in _LONGITUDINAL_OPTIONAL_TYPES if t in offsite_types)


def _as_readonly_int_array(value, name, *, ndim, last_dim=None):
    """Validate/convert ``value`` into a read-only ``int64`` array for
    :class:`TransverseTopology`'s ``delta_r``/``reverse`` fields.

    Rejects (``ValueError``, never silently clamps/truncates -- the same
    philosophy the resolver's ``max_shells`` validation uses): wrong ``ndim``, a wrong trailing axis length (when ``last_dim``
    is given), a complex dtype, a non-finite value, or a genuinely
    fractional value. A float array whose entries are all exact integers
    (e.g. ``np.array([[0, 0, 0]], dtype=float)``) is accepted and cast.
    """
    arr = np.asarray(value)
    if arr.ndim != ndim:
        raise ValueError(
            "BondTopology: {} must have ndim={}; got shape {}".format(
                name, ndim, arr.shape))
    if last_dim is not None and arr.shape[-1] != last_dim:
        raise ValueError(
            "BondTopology: {} must have last axis of length {}; got "
            "shape {}".format(name, last_dim, arr.shape))
    if np.iscomplexobj(arr):
        raise ValueError(
            "BondTopology: {} must be real/integer-valued; got a "
            "complex dtype ({})".format(name, arr.dtype))
    if arr.size and not np.all(np.isfinite(arr)):
        raise ValueError(
            "BondTopology: {} must be finite; got {}".format(name, arr))
    if not np.issubdtype(arr.dtype, np.integer):
        if arr.size and not np.all(arr == np.round(arr)):
            raise ValueError(
                "BondTopology: {} must be integer-valued (no "
                "fractional part); got {}".format(name, arr))
    out = np.array(arr, dtype=np.int64, copy=True)
    out.flags.writeable = False
    return out


_TransverseTopologyBase = _collections.namedtuple(
    "_TransverseTopologyBase", ["delta_r", "reverse", "coeffs"])


class BondTopology(_TransverseTopologyBase):
    """Alias-safe, closure-validated bond-channel topology for the
    transverse (spin-flip) channel (spec, "The master transverse
    topology").

    Fields
    ------
    delta_r : np.ndarray, shape (B, 3), int64, read-only
        Bravais-cell displacement per channel. ``delta_r[0] == (0, 0, 0)``
        ALWAYS -- the mandatory local channel every topology contains,
        never removed by shell truncation.
    reverse : np.ndarray, shape (B,), int64, read-only
        ``reverse[m]`` is the channel index of ``-delta_r[m]``;
        ``reverse[reverse[m]] == m`` for every ``m`` (an involution) and
        ``reverse[0] == 0``.
    coeffs : dict[str, np.ndarray]
        Per-interaction-type ``(B, norb, norb)`` complex arrays (a plain,
        NEW dict -- mutating the dict passed into the constructor does not
        affect the stored one), all sharing the same ``B``/``norb``. Every
        array's own arrays are read-only, ``coeffs[t][0]`` is EXACTLY zero
        (on-site content is represented exclusively by the caller's
        ``ham_pm_onsite``, never here), and the closure invariant
        ``coeffs[t][reverse[m]] == conj(coeffs[t][m]).T`` holds EXACTLY
        (to the last bit) for every ``m``. The resolvers file the rows
        DECLARED at ``-delta_r[m]`` on channel ``m`` -- the channel whose
        kernels act on the bond of a Transfer row ``(-delta_r[m], a, b)``
        (issue #232).

    ``B = len(delta_r)`` (channel count, including channel 0); the enlarged
    dimension a consumer builds from this topology is ``ND = B * norb**2``.

    "Alias-safe", not "immutable": array VALUES cannot be mutated in place
    (``flags.writeable = False``), but ``coeffs`` is an ordinary dict a
    caller could re-key or replace wholesale on an aliased reference --
    every consumer boundary (:func:`validate_topology_against_mesh`)
    therefore re-validates rather than trusting a previously-constructed
    instance is still well-formed.

    Raises
    ------
    ValueError
        On any invariant violation, at construction time (never
        assert -- this is a public constructor, not an internal
        precondition).
    """

    __slots__ = ()

    def __new__(cls, delta_r, reverse, coeffs):
        delta_r = _as_readonly_int_array(delta_r, "delta_r", ndim=2, last_dim=3)
        B = delta_r.shape[0]
        if B < 1:
            raise ValueError(
                "BondTopology: delta_r must carry at least channel 0 "
                "(the mandatory local R=(0,0,0) channel); got shape {}"
                .format(delta_r.shape))
        if not np.array_equal(delta_r[0], np.zeros(3, dtype=np.int64)):
            raise ValueError(
                "BondTopology: channel 0 must be R=(0,0,0) (the "
                "mandatory local channel every topology contains); got "
                "delta_r[0]={}".format(tuple(int(x) for x in delta_r[0])))

        reverse = _as_readonly_int_array(reverse, "reverse", ndim=1)
        if reverse.shape != (B,):
            raise ValueError(
                "BondTopology: reverse must have shape ({},), "
                "matching delta_r's channel count B={}; got {}".format(
                    B, B, reverse.shape))
        if reverse.size and (np.any(reverse < 0) or np.any(reverse >= B)):
            raise ValueError(
                "BondTopology: reverse entries must all be valid "
                "channel indices in [0, {}); got {}".format(
                    B, reverse.tolist()))
        if not np.array_equal(reverse[reverse], np.arange(B, dtype=np.int64)):
            raise ValueError(
                "BondTopology: reverse must be an involution "
                "(reverse[reverse[m]] == m for every channel m); got "
                "reverse={}".format(reverse.tolist()))
        if int(reverse[0]) != 0:
            raise ValueError(
                "BondTopology: reverse[0] must be 0 -- channel 0 "
                "(R=(0,0,0)) is its own reversal partner; got reverse[0]={}"
                .format(int(reverse[0])))
        # Geometric consistency: reverse[m] must genuinely be the channel of
        # -delta_r[m]. This is not separately listed among the spec's
        # constructor-time checks, but reverse's whole MEANING depends on
        # it, and every downstream consumer (the closure check right below,
        # iter_reversal_orbits, W_pm_bond's orbit iteration) silently
        # produces wrong results if it is violated.
        neg = -delta_r
        if not np.array_equal(delta_r[reverse], neg):
            mism = np.any(delta_r[reverse] != neg, axis=1)
            bad = int(np.argmax(mism))
            raise ValueError(
                "BondTopology: reverse is not geometrically "
                "consistent with delta_r -- delta_r[reverse[{0}]]={1} != "
                "-delta_r[{0}]={2}".format(
                    bad, tuple(int(x) for x in delta_r[reverse[bad]]),
                    tuple(int(x) for x in neg[bad])))

        new_coeffs = {}
        common_norb = None
        for type_name, raw_arr in dict(coeffs).items():
            arr = np.array(raw_arr, dtype=complex, copy=True)
            if arr.ndim != 3 or arr.shape[0] != B or arr.shape[1] != arr.shape[2]:
                raise ValueError(
                    "BondTopology: coeffs[{!r}] must have shape "
                    "(B, norb, norb) with B={} (matching delta_r); got {}"
                    .format(type_name, B, arr.shape))
            if common_norb is None:
                common_norb = arr.shape[1]
            elif arr.shape[1] != common_norb:
                raise ValueError(
                    "BondTopology: coeffs arrays disagree on norb -- "
                    "coeffs[{!r}] has norb={} but an earlier type has "
                    "norb={}".format(type_name, arr.shape[1], common_norb))
            if np.any(arr[0] != 0):
                raise ValueError(
                    "BondTopology: coeffs[{!r}][0] (channel 0, the "
                    "on-site R=(0,0,0) channel) must be EXACTLY zero -- "
                    "on-site content is represented exclusively by the "
                    "caller's ham_pm_onsite, never by a topology coeffs "
                    "array; got coeffs[{!r}][0]={}".format(
                        type_name, type_name, arr[0]))
            mism = arr[reverse] - np.conj(np.swapaxes(arr, 1, 2))
            if np.any(mism != 0):
                m_bad = int(np.argmax(np.any(mism != 0, axis=(1, 2))))
                raise ValueError(
                    "BondTopology: coeffs[{!r}] fails the Hermitian "
                    "closure invariant coeffs[reverse[m]] == "
                    "conj(coeffs[m]).T at channel m={} (reverse[m]={}): "
                    "coeffs[{!r}][{}]={} but conj(coeffs[{!r}][{}]).T={}"
                    .format(type_name, m_bad, int(reverse[m_bad]),
                            type_name, m_bad, arr[reverse[m_bad]],
                            type_name, m_bad, np.conj(arr[m_bad]).T))
            arr.flags.writeable = False
            new_coeffs[type_name] = arr

        return super(BondTopology, cls).__new__(
            cls, delta_r, reverse, new_coeffs)


# Phase W name, kept as an alias: the topology carrier is channel-agnostic
# (the CHANNEL is decided by which types the resolver is asked to read and
# by which vertex builder consumes the result; #181 Tier 3 Phase A).
TransverseTopology = BondTopology


def iter_reversal_orbits(topo):
    """Yield ONE representative ``(m, a, b)`` per reversal orbit
    ``{(m, a, b), (reverse[m], b, a)}`` of ``topo`` (spec, "Canonical orbit
    rule"): the representative is the LEXICOGRAPHIC TUPLE-MINIMUM of the
    orbit's (at most two) elements.

    This is the ONE shared helper both the topology layer (this module)
    and the vertex construction (``W_pm_bond``, Phase W Task 3) use to
    enumerate reversal orbits -- unit-tested standalone here, independent
    of either caller, per the spec's "Canonical orbit rule".

    Ranges over EVERY channel ``topo`` carries (``m`` in ``[0, B)``,
    INCLUDING the mandatory on-site channel 0) and every orbital pair
    ``(a, b)`` in ``[0, norb) x [0, norb)``; ``norb`` is read from
    ``topo.coeffs`` (every array there shares one ``(B, norb, norb)``
    shape by :class:`TransverseTopology`'s own constructor validation).
    Callers that only want the OFF-SITE domain (spec, "Construction domain
    (binding for steps 2-3)": steps 2-3 of ``W_pm_bond`` iterate ``R != 0``
    content exclusively) filter this function's output to ``m != 0``
    themselves -- this helper stays domain-agnostic, matching the general
    "Canonical orbit rule" statement.

    At ``m == reverse[m]`` (only possible at ``m == 0``, since a genuine
    ``m != 0`` channel wrapping onto its own reversal on a finite mesh is
    rejected by :func:`validate_topology_against_mesh`, never silently
    produced here) and ``a == b``, the orbit is a SINGLETON (its own
    partner); every other orbit has exactly two elements.

    Parameters
    ----------
    topo : TransverseTopology

    Returns
    -------
    list of (int, int, int)
        One ``(m, a, b)`` representative per orbit, in the deterministic
        order the ``(m, a, b)`` triple-loop first encounters each orbit
        (which is already ascending in the representative itself, since
        the representative is always whichever element of the pair is
        visited first).

    Raises
    ------
    ValueError
        If ``topo.coeffs`` is empty (``norb`` cannot be inferred -- every
        topology :func:`resolve_transverse_topology` returns carries the
        ``CoulombInter``/``Ising``/``Exchange`` keys always, even when
        zero-filled, so this is only reachable from a hand-built
        ``TransverseTopology`` with an empty ``coeffs`` dict).
    """
    if not topo.coeffs:
        raise ValueError(
            "iter_reversal_orbits: topo.coeffs is empty, so norb cannot be "
            "inferred (every TransverseTopology resolve_transverse_topology "
            "returns carries at least the CoulombInter/Ising/Exchange "
            "zero-filled arrays)")
    norb = None
    for type_name, arr in topo.coeffs.items():
        if norb is None:
            norb = arr.shape[1]
        elif arr.shape[1] != norb:
            raise ValueError(
                "iter_reversal_orbits: topo.coeffs arrays disagree on norb "
                "({} vs coeffs[{!r}]'s {})".format(norb, type_name, arr.shape[1]))

    reverse = topo.reverse
    B = len(reverse)
    seen = set()
    reps = []
    for m in range(B):
        mr = int(reverse[m])
        for a in range(norb):
            for b in range(norb):
                key = (m, a, b)
                if key in seen:
                    continue
                partner = (mr, b, a)
                seen.add(key)
                seen.add(partner)
                reps.append(min(key, partner))
    return reps


def validate_topology_against_mesh(topo, spatial_shape, *, arrays=None):
    """The ONE mesh-dependent validation lifecycle point for a
    :class:`TransverseTopology` (spec, "The master transverse topology"):
    invoked by BOTH ``transverse_bond_bubble_static`` (Phase W Task 4) and
    ``W_pm_bond`` (Task 3) at entry, so the injectivity rule below is
    enforced exactly once per call site.

    Validates, in order:

    1. ``spatial_shape``: a length-3 sequence of strictly positive
       integers (``Nx, Ny, Nz``).
    2. (optional) every array in ``arrays`` (a ``{label: ndarray}``
       mapping) has a leading axis equal to ``nvol = prod(spatial_shape)``
       -- the "any independently shaped numerical input's nvol must equal
       prod(spatial_shape)" check the spec's "master transverse topology"
       section requires this function to apply (e.g. a caller's Green
       function or ``ham_pm_onsite`` tensor built on the wrong mesh).
    3. ``topo``'s own invariants, by round-tripping it back through
       :class:`TransverseTopology`'s validating constructor (alias-safe,
       not immutable: ``coeffs`` -- though its ARRAYS are read-only -- is
       itself a plain, mutable dict a caller could have re-keyed since
       ``topo`` was built).
    4. INJECTIVITY of ``delta_r mod spatial_shape`` over ALL channels: any
       two DISTINCT channels whose displacement coincides after periodic
       wrapping (``R`` vs ``R + k*L`` on any axis, e.g. ``R=1`` vs ``R=6``
       on ``L=5``, INCLUDING the even-mesh self-reversal alias
       ``+L/2 == -L/2``) are REJECTED, naming both channels (index and raw
       ``delta_r``) and the mesh. A topology that passes this check can
       never produce duplicate ED operators under
       ``SectorED.bond_correlator_transverse``'s own post-wrap duplicate
       detection (spec).

    Parameters
    ----------
    topo : TransverseTopology
    spatial_shape : sequence of 3 ints
        ``(Nx, Ny, Nz)``.
    arrays : dict[str, array_like], optional
        Additional numerical inputs whose leading axis must equal
        ``nvol = Nx*Ny*Nz``.

    Returns
    -------
    None

    Raises
    ------
    ValueError
        On any of the above.
    """
    try:
        shape_seq = tuple(spatial_shape)
    except TypeError:
        raise ValueError(
            "validate_topology_against_mesh: spatial_shape must be a "
            "length-3 sequence of strictly positive integers; got {!r}"
            .format(spatial_shape))
    if len(shape_seq) != 3:
        raise ValueError(
            "validate_topology_against_mesh: spatial_shape must have "
            "length 3 (Nx, Ny, Nz); got {!r}".format(spatial_shape))
    shape_i = []
    for x in shape_seq:
        try:
            xf = float(x)
        except (TypeError, ValueError):
            raise ValueError(
                "validate_topology_against_mesh: spatial_shape entries "
                "must be integers; got {!r}".format(spatial_shape))
        if not np.isfinite(xf) or xf != np.floor(xf) or xf <= 0:
            raise ValueError(
                "validate_topology_against_mesh: spatial_shape entries "
                "must be strictly positive integers; got {!r}".format(
                    spatial_shape))
        shape_i.append(int(xf))
    Nx, Ny, Nz = shape_i
    nvol = Nx * Ny * Nz

    if arrays:
        for label, value in dict(arrays).items():
            value = np.asarray(value)
            got = value.shape[0] if value.ndim else None
            if value.ndim < 1 or got != nvol:
                raise ValueError(
                    "validate_topology_against_mesh: {} has leading axis "
                    "{} but the mesh {} implies nvol={}".format(
                        label, got, shape_i, nvol))

    # Re-validate topo (alias-safe, not immutable -- see the class
    # docstring); a hand-built or corrupted topology is caught here rather
    # than silently producing wrong results downstream.
    topo = TransverseTopology(topo.delta_r, topo.reverse, topo.coeffs)

    shape_arr = np.array(shape_i, dtype=np.int64)
    delta_r = np.asarray(topo.delta_r)
    B = delta_r.shape[0]
    wrapped = np.mod(delta_r, shape_arr)
    seen = {}
    for m in range(B):
        key = tuple(int(x) for x in wrapped[m])
        if key in seen:
            other = seen[key]
            raise ValueError(
                "validate_topology_against_mesh: channels {} (delta_r={}) "
                "and {} (delta_r={}) collide on the mesh {} -- both wrap to "
                "the same displacement {} modulo the mesh (an alias such as "
                "R vs R+k*L on some axis, or the even-mesh self-reversal "
                "+L/2 == -L/2); a topology whose channels are not "
                "INJECTIVE modulo the mesh cannot be used at this mesh "
                "resolution.".format(
                    other, tuple(int(v) for v in delta_r[other]),
                    m, tuple(int(v) for v in delta_r[m]), shape_i, key))
        seen[key] = m
    return None


def bond_effective_activity(topo):
    """The shared "is this topology doing anything transverse off-site"
    predicate: EXACT nonzero after summation, Hermitian projection and
    shell truncation -- i.e. after everything
    :func:`resolve_transverse_topology` already did to ``topo.coeffs``.

    A topology built entirely from PASS-ZERO declarations (only
    Hund/PairLift, or no off-site transverse-active interaction at all)
    has every ``coeffs`` array identically zero (channel 0 always is, by
    :class:`TransverseTopology`'s own constructor invariant; channel 0 is
    the ONLY channel when nothing off-site was ever declared) and this
    returns ``False``; any genuinely nonzero off-site CoulombInter/
    Ising/Exchange coefficient makes it ``True``.

    This is the ONE shared place that answers the question -- callers
    (``W_pm_bond``, ``transverse_bond_bubble_static``, and any future
    gate/preflight code, Phase W Tasks 3+) use this rather than
    re-deriving their own "is coeffs all zero" check.

    Parameters
    ----------
    topo : TransverseTopology

    Returns
    -------
    bool
    """
    for arr in topo.coeffs.values():
        if np.any(arr != 0):
            return True
    return False


# Phase W name (see BondTopology): one predicate for both channels.
transverse_effective_activity = bond_effective_activity


class BondSetView:
    """A :class:`BondTopology` presented under the bubble kernel's
    duck-typed bond-set contract (``bubble._validate_bond_set``:
    ``n_channels`` a positive int, ``delta_r`` a sequence of integer
    3-tuples, plus ``reverse``): the longitudinal bond bubble
    (``bubble.bond_bubble_static``), the bond pairing kernel
    (``eliashberg_bond.BondPairKernel``) and the test-side ED map consume a
    topology through this view (#181 Tier 3 Phase A). The topology is re-validated on construction
    (alias-safe, like ``validate_topology_against_mesh``)."""

    def __init__(self, topo):
        topo = BondTopology(delta_r=topo.delta_r, reverse=topo.reverse,
                            coeffs=topo.coeffs)
        self.delta_r = tuple(tuple(int(x) for x in row)
                             for row in np.asarray(topo.delta_r))
        self.reverse = tuple(int(x) for x in np.asarray(topo.reverse))
        self.n_channels = len(self.delta_r)



def _close_offsite_hermitian(by_irvec, norb, reverse_atol, reverse_rtol,
                              type_name, diag="resolve_transverse_topology"):
    """Off-site (``R != 0``) reverse-closure / Hermitian-projection for
    ONE interaction type.

    For a density-density (commuting-operator) type, declaring BOTH ``C``
    at ``R`` and ``conj(C)`` at ``-R`` describes the SAME physical operator
    sum TWICE: substituting ``j' = j + R`` in the partner's sum
    ``sum_j n_{j,b} n_{j-R,a}`` reproduces ``sum_j n_{j,a} n_{j+R,b}``
    verbatim, so the two declarations are two Fourier-index views of one
    term whose Hamiltonian coefficient is their sum ``C + conj(C) =
    2 Re C`` (Finding 1 of the #151 exact-diagonalization campaign) -- so a
    consistent mirrored pair is Hermitian-PROJECTED onto its exact
    conjugate average (``0.5 * (declared + conj(synthesized))``), never
    stored as either raw declared value, and an INCONSISTENT mirrored pair
    (beyond the scale-aware tolerance) raises rather than silently picking
    one side. A single-direction declaration is stored as declared, with
    its reverse partner synthesized as the exact conjugate. Duplicate
    declarations at the identical ``(type, R, a, b)`` key cannot occur
    here (a plain Python dict already deduplicates that; the duplicate check
    lives in the ``wan90.read_w90`` parser); a caller
    that pre-sums two logical contributions into one dict entry gets that
    pre-summed value carried through this same closure unchanged.

    Parameters
    ----------
    by_irvec : dict[tuple, dict[(int, int), complex]]
        ``{irvec: {(a, b): value}}``, OFF-SITE (``irvec != (0, 0, 0)``)
        entries only (the caller filters out the on-site point).
    norb : int
    reverse_atol, reverse_rtol : float
        Scale-aware tolerance of the consistency check of a declared
        mirrored pair: disagreement beyond ``atol + rtol * |value|``
        raises ``ValueError``.
    type_name : str
        Only used to make a ``ValueError`` message actionable.

    Returns
    -------
    dict[tuple, np.ndarray]
        ``{irvec: (norb, norb) complex}``, closed under
        ``irvec -> -irvec`` (every key's negation is also a key).
    """
    declared_irvecs = set(by_irvec.keys())
    all_irvecs = set(declared_irvecs)
    for irvec in declared_irvecs:
        all_irvecs.add(tuple(-x for x in irvec))

    completed = {}
    visited = set()
    for irvec in all_irvecs:
        if irvec in visited:
            continue
        neg = tuple(-x for x in irvec)
        visited.add(irvec)
        visited.add(neg)

        fwd = by_irvec.get(irvec, {})
        bwd = by_irvec.get(neg, {})

        fwd_mat = np.zeros((norb, norb), dtype=complex)
        bwd_mat = np.zeros((norb, norb), dtype=complex)

        synth_fwd_from_bwd = {(a, b): np.conj(v) for (b, a), v in bwd.items()}
        synth_bwd_from_fwd = {(b, a): np.conj(v) for (a, b), v in fwd.items()}

        keys_fwd = set(fwd.keys()) | set(synth_fwd_from_bwd.keys())
        for (a, b) in keys_fwd:
            v_declared = fwd.get((a, b))
            v_synth = synth_fwd_from_bwd.get((a, b))
            if v_declared is not None and v_synth is not None:
                tol = reverse_atol + reverse_rtol * abs(v_declared)
                if abs(v_declared - v_synth) > tol:
                    raise ValueError(
                        diag + ": {}_{}{}({}) = {} "
                        "disagrees with conj({}_{}{}({})) = {} beyond "
                        "tolerance (atol={}, rtol={})".format(
                            type_name, a, b, irvec, v_declared,
                            type_name, b, a, neg, v_synth,
                            reverse_atol, reverse_rtol))
                fwd_mat[a, b] = 0.5 * (v_declared + v_synth)
            elif v_declared is not None:
                fwd_mat[a, b] = v_declared
            else:
                fwd_mat[a, b] = v_synth

        keys_bwd = set(bwd.keys()) | set(synth_bwd_from_fwd.keys())
        for (a, b) in keys_bwd:
            v_declared = bwd.get((a, b))
            v_synth = synth_bwd_from_fwd.get((a, b))
            if v_declared is not None and v_synth is not None:
                tol = reverse_atol + reverse_rtol * abs(v_declared)
                if abs(v_declared - v_synth) > tol:
                    raise ValueError(
                        diag + ": {}_{}{}({}) = {} "
                        "disagrees with conj({}_{}{}({})) = {} beyond "
                        "tolerance (atol={}, rtol={})".format(
                            type_name, a, b, neg, v_declared,
                            type_name, b, a, irvec, v_synth,
                            reverse_atol, reverse_rtol))
                bwd_mat[a, b] = 0.5 * (v_declared + v_synth)
            elif v_declared is not None:
                bwd_mat[a, b] = v_declared
            else:
                bwd_mat[a, b] = v_synth

        completed[irvec] = fwd_mat
        if neg != irvec:
            completed[neg] = bwd_mat
        # neg == irvec is impossible here: irvec != (0, 0, 0) always (the
        # caller filters out the on-site point before calling), and
        # -irvec == irvec only at irvec == (0, 0, 0).

    return completed


def _require_transverse_integral(value, label, diag="resolve_transverse_topology"):
    """Coerce ``value`` to ``int`` iff it is an exact integral scalar;
    otherwise raise a ``resolve_transverse_topology``-prefixed
    ``ValueError`` naming ``label``. ``bool`` is rejected even though
    ``isinstance(True, int)`` in Python, since a stray boolean (e.g. an
    ``irvec``/``orbvec`` component that is accidentally a truthiness
    flag) is never a legitimate integral coordinate here.
    """
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(
            diag + ": {} must be an integer, not a "
            "bool, got {!r}".format(label, value))
    # Exact-integer types pass through unchanged (arbitrary precision:
    # no float round-trip, which would silently round values above
    # 2**53 and overflow on huge ints).
    if isinstance(value, (int, np.integer)):
        return int(value)
    # Float types are accepted iff they carry an exact integral value
    # small enough that the value is unambiguous (|v| <= 2**53, the
    # float64 contiguous-integer bound). Everything else -- strings,
    # arrays, None, complex, non-integral or non-finite floats -- is
    # rejected; numeric strings deliberately do NOT coerce.
    if isinstance(value, (float, np.floating)):
        # Validate at the value's NATIVE precision (no float() narrowing:
        # a fractional np.longdouble could round to an integral float64,
        # and a longdouble just above 2**53 could narrow onto the
        # accepted boundary).
        if (not np.isfinite(value) or value != np.floor(value)
                or abs(value) > 2.0**53):
            raise ValueError(
                diag + ": {} must be an integral "
                "value, got {!r}".format(label, value))
        return int(value)
    raise ValueError(
        diag + ": {} must be an integer, got "
        "{!r}".format(label, value))


def _resolve_bond_topology_impl(interactions, cell, norb, *, max_shells,
                                active_types, diag):
    """Shared body of :func:`resolve_bond_topology` and
    :func:`resolve_transverse_topology`; ``diag`` prefixes every
    diagnostic so each public entry reports under its own name."""
    if (isinstance(active_types, str)
            or not isinstance(active_types, (tuple, list))
            or len(active_types) == 0
            or any(not isinstance(t, str) for t in active_types)
            or len(set(active_types)) != len(active_types)
            or any(t not in _BOND_RESOLVABLE_TYPES for t in active_types)):
        raise ValueError(
            "{}: active_types must be a non-empty, duplicate-free sequence "
            "drawn from {}; got {!r} (an aggregate 'Coulomb' table must be "
            "split by the caller first)".format(
                diag, _BOND_RESOLVABLE_TYPES, active_types))
    active_types = tuple(active_types)

    norb = _require_transverse_integral(norb, "norb", diag)
    if norb < 1:
        raise ValueError(
            diag + ": norb must be a positive integer, "
            "got {!r}".format(norb))
    if not hasattr(interactions, "get"):
        raise ValueError(
            diag + ": interactions must be a "
            "dict-like container (mapping interaction type name -> "
            "{(irvec, orbvec): value} sub-dict), got {!r}".format(
                type(interactions)))

    reverse_atol, reverse_rtol = 1e-10, 1e-8

    per_type_by_irvec = {}
    per_type_completed = {}
    union_irvecs = set()
    for type_name in active_types:
        tbl = interactions.get(type_name, {}) or {}
        by_irvec = {}
        for (irvec, orbvec), value in tbl.items():
            try:
                irvec_len = len(irvec)
            except TypeError:
                raise ValueError(
                    diag + ": {} declares an irvec "
                    "key that is not a 3-component vector, got "
                    "{!r}".format(type_name, irvec))
            if irvec_len != 3:
                raise ValueError(
                    diag + ": {} declares an irvec "
                    "key with {} component(s), expected exactly 3, got "
                    "{!r}".format(type_name, irvec_len, irvec))
            irvec = tuple(
                _require_transverse_integral(x, "{} irvec component".format(type_name), diag)
                for x in irvec)

            try:
                orbvec_len = len(orbvec)
            except TypeError:
                raise ValueError(
                    diag + ": {} declares an orbvec "
                    "key that is not a 2-component (a, b) pair, got "
                    "{!r}".format(type_name, orbvec))
            if orbvec_len != 2:
                raise ValueError(
                    diag + ": {} declares an orbvec "
                    "key with {} component(s), expected exactly 2 (a, "
                    "b), got {!r}".format(type_name, orbvec_len, orbvec))
            a = _require_transverse_integral(orbvec[0], "{} orbvec[0]".format(type_name), diag)
            b = _require_transverse_integral(orbvec[1], "{} orbvec[1]".format(type_name), diag)
            if not (0 <= a < norb and 0 <= b < norb):
                raise ValueError(
                    diag + ": {} declares orbital "
                    "index (a={}, b={}) at irvec={} out of range for "
                    "norb={}; orbital indices must satisfy 0 <= a,b < "
                    "norb".format(type_name, a, b, irvec, norb))

            if irvec == (0, 0, 0):
                continue
            if (isinstance(value, (bool, np.bool_))
                    or not isinstance(value, numbers.Number)
                    or not np.isfinite(value)):
                raise ValueError(
                    diag + ": {} declares a coefficient that is not a "
                    "finite number at irvec {}, orbvec {}: got {!r}".format(
                        type_name, irvec, orbvec, value))
            by_irvec.setdefault(irvec, {})[(a, b)] = complex(value)
        per_type_by_irvec[type_name] = by_irvec
        completed = _close_offsite_hermitian(
            by_irvec, norb, reverse_atol, reverse_rtol, type_name, diag)
        per_type_completed[type_name] = completed
        union_irvecs.update(completed.keys())

    # --- shell sort: m=0 first, then shells by (Euclidean length,
    # lexicographic irvec) ---
    def sort_key(irvec):
        return (_shell_length(irvec, cell), irvec)

    ordered_irvecs_all = sorted(union_irvecs, key=sort_key)
    shells = []  # list of (length, [irvecs...])
    for irvec in ordered_irvecs_all:
        length = _shell_length(irvec, cell)
        if shells and abs(length - shells[-1][0]) <= 1e-6 * max(
                length, shells[-1][0], 1.0):
            shells[-1][1].append(irvec)
        else:
            shells.append((length, [irvec]))

    if max_shells is not None:
        try:
            shells_f = float(max_shells)
        except (TypeError, ValueError):
            raise ValueError(
                diag + ": max_shells must be a "
                "non-negative integer or None, got {!r}".format(max_shells))
        if (not np.isfinite(shells_f) or shells_f < 0
                or shells_f != np.floor(shells_f)):
            raise ValueError(
                diag + ": max_shells must be a "
                "non-negative integral value (shell 0 is the mandatory "
                "on-site R=(0,0,0) channel, always kept regardless; "
                "max_shells counts OFF-SITE shells beyond it) or None, "
                "got {!r}".format(max_shells))
        n_keep = int(shells_f)
        dropped_shells = shells[n_keep:]

        # Ambiguity guard (applies at every truncation depth): dropping a shell that carries any
        # exactly-nonzero DECLARED coefficient (from CoulombInter, Ising
        # or Exchange) is ALWAYS an error, never silent -- the docstring's
        # "max_shells truncates the UNION of off-site shells" promise
        # would otherwise silently discard content the caller explicitly
        # asked for. Checked against per_type_by_irvec (the RAW declared
        # entries, pre-closure) -- a synthesized-but-negligible
        # reverse partner never triggers this on its own (it is not
        # itself a declared entry), but its declared mirror at the SAME
        # shell (same |R|, since |R| == |-R| always) does.
        dropped_irvecs = {irvec for _, irvecs in dropped_shells
                           for irvec in irvecs}
        if dropped_irvecs:
            offending = []
            for type_name in active_types:
                by_irvec = per_type_by_irvec[type_name]
                for irvec in dropped_irvecs:
                    entries = by_irvec.get(irvec)
                    if entries and any(v != 0 for v in entries.values()):
                        offending.append((type_name, irvec))
            if offending:
                offending.sort(key=lambda x: (x[0], x[1]))
                raise ValueError(
                    diag + ": max_shells={} requested "
                    "but this would drop shell(s) carrying declared "
                    "nonzero off-site content: {}; this is ambiguous "
                    "(asks to truncate away declared coefficients rather "
                    "than merely unresolved/zero-valued shells). Use a "
                    "larger max_shells, or omit the offending "
                    "declarations, for the genuinely truncated model "
                    "instead.".format(max_shells, offending))
        shells = shells[:n_keep]

    ordered_irvecs = [irvec for _, irvecs in shells for irvec in irvecs]

    delta_r = [(0, 0, 0)] + ordered_irvecs
    index_of = {dr: i for i, dr in enumerate(delta_r)}
    B = len(delta_r)

    reverse = [0]
    for irvec in ordered_irvecs:
        neg = tuple(-x for x in irvec)
        if neg not in index_of:
            raise ValueError(
                diag + ": internal error -- channel "
                "{} has no reverse partner {} in the resolved union "
                "(reversal closure invariant violated)".format(irvec, neg))
        reverse.append(index_of[neg])

    coeffs = {}
    for type_name in active_types:
        completed = per_type_completed[type_name]
        arr = np.zeros((B, norb, norb), dtype=complex)
        for m, irvec in enumerate(delta_r):
            if m == 0:
                continue
            # channel m carries the rows declared at -delta_r[m]: a row
            # (R, a, b) is the bond of a Transfer row (R, a, b) (issue #232)
            block = completed.get(tuple(-x for x in irvec))
            if block is not None:
                arr[m] = block
        coeffs[type_name] = arr

    return BondTopology(delta_r=delta_r, reverse=reverse, coeffs=coeffs)


def non_su2_bonds(topo, rel_tol=1e-10):
    """Bond entries ``(delta_r[m], (a, b))`` of the resolved topology
    (reversal-closed, after max-shell selection) whose spin part is not
    rotation invariant: a bond is SU(2) symmetric exactly when
    ``J_Exchange = J_Hund - 2 J_Ising`` on it (the file convention, each
    row with its partner; pinned by exact diagonalization in
    ``tests/test_flex_bond_exchange.py``). Shared by every bond-resolved
    path (the FLEX bond gate and the static and dynamic bond pairing)."""
    zero = None
    arrs = {}
    for t in ("Ising", "Hund", "Exchange"):
        if t in topo.coeffs:
            arrs[t] = np.asarray(topo.coeffs[t]).real
            zero = np.zeros_like(arrs[t])
    if zero is None:
        return []
    jI, jH, jE = (arrs.get(t, zero) for t in ("Ising", "Hund", "Exchange"))
    scale = np.maximum(np.maximum(np.abs(jI), np.abs(jH)), np.abs(jE))
    dev = np.abs(jE - (jH - 2.0 * jI))
    bad = np.argwhere((scale > 0) & (dev > rel_tol * scale))
    delta = np.asarray(topo.delta_r)
    return [(tuple(int(c) for c in delta[m]), (int(a), int(b))) for m, a, b in bad]


#: what the bond PAIRING kernels (static and dynamic) do with a bond that
#: breaks spin-rotation symmetry, for :func:`warn_non_su2_bonds`
PAIRING_NON_SU2_CONSEQUENCE = (
    "The fluctuation part of the bond pairing kernel assumes spin-rotation "
    "invariance (it counts the transverse spin fluctuations as copies of the "
    "longitudinal one), so this coupling is treated approximately; the "
    "spin-resolved treatment is tracked in issue #88.")


def warn_non_su2_bonds(topo, where, consequence, *, log=None):
    """Log ONE warning naming the bonds of ``topo`` that break spin-rotation
    symmetry (:func:`non_su2_bonds`), prefixed by ``where`` and followed by
    ``consequence`` (what the calling path does with them). Nothing is
    refused and nothing changes. Returns the list of offending bonds."""
    bad = non_su2_bonds(topo)
    if bad:
        shown = ", ".join("R={} orbitals={}".format(tuple(k[0]), tuple(o + 1 for o in k[1]))
                          for k in bad[:4])
        (log or logger).warning(
            "%s: the off-site spin interaction is not spin-rotation (SU(2)) symmetric "
            "on %d bond row(s) (%s%s): SU(2) needs J_Exchange = J_Hund - 2 J_Ising on "
            "every bond. %s",
            where, len(bad), shown, ", ..." if len(bad) > 4 else "", consequence)
    return bad


def warn_pairing_approximations(topo, where, *, log=None):
    """The notice every bond PAIRING path (the static ``hwave_sc`` bond path,
    the dynamic post-processing entry and the FLEX in-process pairing) logs
    for its topology: :func:`warn_non_su2_bonds` with
    :data:`PAIRING_NON_SU2_CONSEQUENCE`."""
    warn_non_su2_bonds(topo, where, PAIRING_NON_SU2_CONSEQUENCE, log=log)


def gate_bond_topology(split, norb, *, max_shells=None):
    """The bond topology of the FLEX bond gate on a locality ``split``
    (``offsite.split_locality``): :func:`resolve_bond_topology` over the
    longitudinal bond types the split declares, shells measured in integer
    cell coordinates (``np.eye(3)``). With an off-site Exchange or PairHop and
    an off-site PairLift, every PairLift displacement is added as a
    declared-zero CoulombInter shell: the exact second order of those types
    carries the PairLift rows, so their displacements must be channels (the
    zero rows give no vertex content of their own).

    The one producer contract of the bond archive: the FLEX gate builds its
    channels with it, and the dynamic post-processing rebuilds them with it
    to check the interaction files against the archive."""
    from requests.structures import CaseInsensitiveDict
    interactions = CaseInsensitiveDict(split.whole_tbl)
    if (any(t in split.offsite_types for t in ("Exchange", "PairHop"))
            and "PairLift" in split.offsite_types):
        ci = dict(interactions.get("CoulombInter") or {})
        for key in split.offsite_tbl["PairLift"]:
            ci.setdefault(key, 0.0)
        interactions["CoulombInter"] = ci
    return resolve_bond_topology(
        interactions, np.eye(3), norb, max_shells=max_shells,
        active_types=longitudinal_bond_types(split.offsite_types))


def _resolve_displacement_set(interactions, cell, norb, *, max_shells,
                              active_types, displacements):
    """:func:`resolve_bond_topology` with ``displacements=``: the channels
    of an explicit displacement list, ordered and truncated exactly as the
    declared shells of the default path (each displacement is read as a
    zero-valued CoulombInter row, so the declared-content truncation guard
    never fires; a caller that has content on the displacements checks its
    own cutoff). Returns a ``BondTopology`` with ``coeffs == {}``."""
    diag = "resolve_bond_topology"
    if (not hasattr(interactions, "__len__") or len(interactions) != 0
            or isinstance(active_types, str)
            or not isinstance(active_types, (tuple, list)) or len(active_types) != 0):
        types = sorted(interactions) if hasattr(interactions, "keys") else interactions
        raise ValueError(
            "{}: displacements= builds a coefficient-free channel set; it requires "
            "empty interactions and active_types=(), got interaction type(s) {} and "
            "active_types {}".format(diag, types, active_types))
    disp = np.asarray(displacements)
    if disp.ndim != 2 or disp.shape[1] != 3:
        raise ValueError(
            "{}: displacements must be an (n, 3) array of integer displacements, "
            "got shape {}".format(diag, disp.shape))
    if not (np.issubdtype(disp.dtype, np.integer)
            or (np.issubdtype(disp.dtype, np.floating)
                and np.all(np.isfinite(disp)) and np.all(disp == np.floor(disp)))):
        raise ValueError(
            "{}: displacements must be integral, got {}".format(diag, disp.tolist()))
    vecs = {tuple(int(x) for x in row) for row in disp}
    for d in sorted(vecs):
        neg = tuple(-x for x in d)
        if neg not in vecs:
            raise ValueError(
                "{}: displacements must be closed under negation; {} has no partner "
                "{}".format(diag, d, neg))
    rows = {(d, (0, 0)): 0.0 for d in sorted(vecs) if d != (0, 0, 0)}
    shells = _resolve_bond_topology_impl(
        {"CoulombInter": rows}, cell, norb, max_shells=max_shells,
        active_types=("CoulombInter",), diag=diag)
    return BondTopology(delta_r=shells.delta_r, reverse=shells.reverse, coeffs={})


def resolve_bond_topology(interactions, cell, norb, *, max_shells=None,
                          active_types, displacements=None):
    """Resolve the master bond topology over an explicit ``active_types``
    selection (#181 Tier 3 Phase A): the union of every declared off-site
    shell of those types, channel 0 always ``R=(0,0,0)``, shells ordered
    by length then lexicographically, reversal-closed, ``coeffs`` holding
    EXACTLY ``active_types`` (in that order, zero-filled for a type that
    declares nothing off-site), each ``(B, norb, norb)`` complex and
    Hermitian-closed. Same pre-fold-declaration rule, mirrored-pair
    consistency check and ``max_shells`` truncation guard as
    :func:`resolve_transverse_topology` (whose docstring has the details);
    that function is this one at ``active_types=_TRANSVERSE_ACTIVE_TYPES``.
    Diagnostics are prefixed ``resolve_bond_topology:``.

    ``displacements`` (keyword, default ``None``): an ``(n, 3)`` integer
    array of displacements, closed under negation. When given,
    ``interactions`` must be empty and ``active_types=()``; the result holds
    the channels of those displacements (channel 0 on-site, shells ordered
    and ``max_shells``-truncated as above) and ``coeffs == {}``. It serves a
    caller whose coefficients do not fit the ``(B, norb, norb)`` per-type
    form (the spin-orbital vertex). ``None`` is the declared-shell path.
    """
    if displacements is not None:
        return _resolve_displacement_set(
            interactions, cell, norb, max_shells=max_shells,
            active_types=active_types, displacements=displacements)
    return _resolve_bond_topology_impl(
        interactions, cell, norb, max_shells=max_shells,
        active_types=active_types, diag="resolve_bond_topology")


def resolve_transverse_topology(interactions, cell, norb, *, max_shells=None):
    """Resolve the master transverse bond topology (spec, "The master
    transverse topology") from the raw, PRE-FOLD interaction
    declarations -- the pre-fold
    locality rule (judge locality on the ORIGINAL declarations, never a
    folded table; ``rpa.py``'s own ``param_ham_orig``-reading builders,
    e.g. ``_append_inter_cross``/``_append_onsite_direct`` above this
    module in the pipeline, apply the identical rule for the same reason).
    Callers pass ``interactions = self.param_ham_orig`` (or the equivalent
    un-folded dict-of-dicts) -- NEVER the post-sublattice-folding
    ``self.param_ham``.

    Collects the UNION of declared off-site displacement vectors from
    EVERY transverse-active type (``CoulombInter``, ``Ising``,
    ``Exchange``; ``Hund``/``PairLift`` and anything else in
    ``interactions`` contribute NO shells and are simply never read --
    "tolerated" per the spec), closes each type's own declarations under
    ``R -> -R`` with the sum-then-Hermitian-project normalization of
    :func:`_close_offsite_hermitian`, orders channels ``m=0`` first, then
    shells by ``(Euclidean length, lexicographic irvec)``,
    and returns a :class:`TransverseTopology` whose ``coeffs`` are
    zero-filled, per type, at every channel that type does not declare.

    Parameters
    ----------
    interactions : dict
        A dict-of-dicts container in the SAME shape as
        ``self.param_ham_orig``/``self.param_ham``: keys are interaction
        type names; each sub-dict has the ``{(irvec, orbvec): value}``
        shape ``hwave.qlmsio.wan90.read_w90`` returns (``irvec`` a length-3
        int tuple, ``orbvec = (a, b)``
        0-based orbital indices, ``value`` complex). A missing type key is
        treated exactly like an empty sub-dict; on-site (``irvec ==
        (0, 0, 0)``) entries of every type are ignored here -- on-site
        content is represented exclusively through the caller's
        ``ham_pm_onsite`` (Phase W Task 3's ``W_pm_bond``, spec step 1),
        never through a topology ``coeffs`` channel.
    cell : array_like, shape (3, 3)
        Real-space lattice vectors (rows); used only for Euclidean shell
        length / ``max_shells`` ordering.
    norb : int
        Number of orbitals; every ``coeffs`` array is
        ``(B, norb, norb)``.
    max_shells : int or None, optional
        Truncates the UNION of off-site shells by WHOLE ``|R|``-shells
        (shell 1 is the nearest off-site shell); ``None`` (the default) keeps every declared off-site
        shell. A negative, non-integral or non-finite value raises
        ``ValueError`` (never clamped/truncated). Dropping declared
        content is ALWAYS an error, never silent: if the truncation would
        remove a shell that carries any exactly-nonzero DECLARED
        coefficient (from ``CoulombInter``, ``Ising`` or ``Exchange``),
        this raises ``ValueError`` at any truncation depth:
        ``max_shells=0`` with declared off-site content is simply the
        ``n_keep=0`` instance of the rule. A
        truncation that only drops shells with no declared nonzero
        coefficient (e.g. purely synthesized-negligible partners, or
        shells nothing ever declared) remains fine.

    Returns
    -------
    TransverseTopology
        Channel 0 is always ``R=(0,0,0)``; ``coeffs`` holds
        ``"CoulombInter"``, ``"Ising"`` and ``"Exchange"`` keys ALWAYS
        (zero-filled at every channel for a type that declares nothing at
        all off-site), each ``(B, norb, norb)`` complex, Hermitian-closed
        exactly (``coeffs[t][reverse[m]] == conj(coeffs[t][m]).T``).

    Raises
    ------
    ValueError
        If a mirrored declared pair disagrees beyond tolerance, if
        ``max_shells`` is invalid, if ``max_shells`` would drop a shell
        carrying declared nonzero content, or (propagated from
        :class:`TransverseTopology`'s constructor) if the resolved
        topology somehow fails its own invariants.
    """
    return _resolve_bond_topology_impl(
        interactions, cell, norb, max_shells=max_shells,
        active_types=_TRANSVERSE_ACTIVE_TYPES,
        diag="resolve_transverse_topology")


# =============================================================================
# Phase W, Task 3 -- the production bond-resolved transverse vertex W_pm_bond
# =============================================================================
#
# Implements docs/superpowers/specs/2026-08-15-bond-transverse-design.md,
# "The vertex -- element equations" (steps 1-3, the AMENDED 2026-08-16 flip-
# family assignment) -- the ORDERED-RECORD equations Gate W0
# (tests/test_bond_transverse_ed.py, Task 1) numerically validated against
# exact diagonalization BEFORE this function existed. This function is a
# faithful production transcription of that gate's test-local reference,
# `w_expected_from_records`: same representative-orbit iteration (via the
# shared `iter_reversal_orbits`, filtered to the off-site R != 0 domain),
# same coefficient table, same q-phase convention -- cross-pinned against
# that reference at rel=0/abs=1e-13 on all three W0 ED granule fixtures in
# tests/test_bond_transverse_w.py.

def W_pm_bond(topo, ham_pm_onsite, *, spatial_shape):
    """The bond-resolved transverse (spin-flip) vertex ``W_{+-}(q)``, built
    from ``topo`` (a :class:`TransverseTopology`, spec "The master
    transverse topology") and the CALLER-ASSEMBLED on-site vertex
    ``ham_pm_onsite`` (spec "The vertex -- element equations", steps 1-3).

    Construction (spec, verbatim; also see the module-level Task 1 gate
    ``tests/test_bond_transverse_ed.py``'s ``w_expected_from_records``,
    which encodes the IDENTICAL equations independently and is this
    function's ED-validated oracle):

    1. **Channel-0 (on-site) block** = ``ham_pm_onsite`` verbatim, placed
       (never re-assembled -- ``W_pm_bond`` performs NO assembly of its
       own) into ``W[:, 0:nd, 0:nd]``. ``ham_pm_onsite`` already carries
       the mesh's ``nvol`` leading axis (the shape
       ``_assemble_transverse_vertex`` returns): for genuinely on-site-only
       declarations that tensor is q-INDEPENDENT (constant along the
       leading axis) by construction elsewhere
       (``_check_transverse_representable``), so this step is a placement,
       not a broadcast, despite the shared leading axis -- the B=1
       reduction test pins this: with ``B=1`` (on-site-only topology),
       ``W_pm_bond`` IS ``ham_pm_onsite`` reshaped, bit for bit.
    2. **Cross family** (``CoulombInter`` -> ``-Re(.)``, ``Ising`` ->
       ``+Re(.)``), OFF-SITE (``R != 0``) reversal-orbit representatives
       only (``iter_reversal_orbits(topo)``, filtered to ``m != 0`` --
       that helper's own docstring: "the mandatory local channel 0" is
       included in its general enumeration; the off-site filter belongs
       to every CALLER per the spec's "Construction domain"). Each
       representative ``(m, a, b)`` with coefficient
       ``C = topo.coeffs[type][m][a, b]`` emits the SAME real value into
       BOTH mirrored diagonal target cells, DIRECT placement (AMENDED
       2026-08-16, Task-6 granule adjudication -- the channel carrying
       the declared coefficient is the target, matching the longitudinal
       Fock-diagonal rule of :func:`build_sc_bond_channel` exactly; the PREVIOUS
       ``m <-> reverse[m]`` swap FAILED the multi-orbital off-site
       CoulombInter granule at O(1), invisible at ``a == b`` which is why
       Gate W0's norb=1 fixtures never caught it -- see the spec's "Cross
       family" section for the full derivation):
       ``W[q, (m, a, b), (m, a, b)] += s_type * Re(C)``
       and ``W[q, (reverse[m], b, a), (reverse[m], b, a)] += s_type * Re(C)``
       -- bond-diagonal, q-INDEPENDENT. The per-slot ``Re(.)`` placement
       (never the raw complex value) is deliberate: a Hermitian-closed
       ``+-i*eps`` null-direction pair must leave the diagonal exactly
       real (the structural Hermiticity test with a complex
       ``CoulombInter`` coefficient pins this).
    3. **Flip family** (``Exchange``, ``f_J = -1``), the SAME off-site
       representatives. Each representative ``(m, a, b)`` with
       ``J = topo.coeffs["Exchange"][m][a, b]`` at ``R = topo.delta_r[m]``
       emits the AMENDED (2026-08-16, Gate W0 adjudication) two ordered
       records, q-dependent ONLY here:
       ``W[q, (0,a,a), (0,b,b)] += f_J * conj(J) * exp(-i q.R)`` and
       ``W[q, (0,b,b), (0,a,a)] += f_J * J * exp(+i q.R)``. The PRE-
       amendment draft form (``f_J*J*exp(+iqR)`` at ``(aa,bb)``) failed
       Gate W0's multi-orbital off-site Exchange granule systematically
       (residuals 0.18-0.33); this is the swapped, ED-adjudicated
       assignment.

    The q mesh is ``q = 2*pi*(n_x/N_x, n_y/N_y, n_z/N_z)`` (``spatial_shape
    = (N_x, N_y, N_z)``), C-order flattened -- the convention of the
    k-grid of ``hwave.sc``; ``q.R = 2*pi*sum_d
    n_d*R_d/N_d``. The ``(Nx, Ny, Nz, ...)`` frame used to build this mesh
    is private to this function; the returned array is the canonical
    flattened ``(nvol, ND, ND)`` shape every numerical object in the spec
    uses.

    Parameters
    ----------
    topo : TransverseTopology
        The master transverse bond topology (``resolve_transverse_topology``
        or an equivalent hand-built, invariant-satisfying instance).
    ham_pm_onsite : array_like, shape (nvol, norb, norb, norb, norb),
        complex
        The ALREADY-ASSEMBLED on-site transverse vertex (e.g.
        ``RPA._assemble_transverse_vertex`` applied to the on-site-only
        tensor filtered from the ORIGINAL PRE-FOLD declarations at
        ``irvec == (0, 0, 0)``) -- never re-derived here.
    spatial_shape : sequence of 3 ints
        ``(Nx, Ny, Nz)``; ``nvol = Nx*Ny*Nz`` must match both
        ``ham_pm_onsite``'s leading axis and ``topo``'s own mesh-
        injectivity requirement (``validate_topology_against_mesh``,
        invoked here at entry).

    Returns
    -------
    ndarray, complex128, shape (nvol, ND, ND)
        ``ND = B * norb**2``, ``B = len(topo.delta_r)``.

    Raises
    ------
    ValueError
        Propagated from :func:`validate_topology_against_mesh` (mesh-
        injectivity violation, malformed ``spatial_shape``, a
        ``ham_pm_onsite`` whose leading axis disagrees with ``nvol``, or a
        stale/corrupted ``topo``), or raised directly here if
        ``ham_pm_onsite`` has the wrong ndim/shape or its orbital count
        disagrees with ``topo.coeffs``'s.
    """
    try:
        Nx, Ny, Nz = (int(x) for x in spatial_shape)
    except (TypeError, ValueError):
        raise ValueError(
            "W_pm_bond: spatial_shape must be a length-3 sequence of "
            "integers; got {!r}".format(spatial_shape))
    nvol = Nx * Ny * Nz

    # np.asarray, not np.array(..., copy=False): under numpy 2 the latter
    # raises when the conversion to complex needs a copy (a real input).
    ham_pm_onsite = np.asarray(ham_pm_onsite, dtype=complex)
    if ham_pm_onsite.ndim != 5:
        raise ValueError(
            "W_pm_bond: ham_pm_onsite must have ndim=5 (nvol, norb, norb, "
            "norb, norb); got shape {}".format(ham_pm_onsite.shape))
    norb = ham_pm_onsite.shape[1]
    expected_onsite_shape = (nvol, norb, norb, norb, norb)
    if ham_pm_onsite.shape != expected_onsite_shape:
        raise ValueError(
            "W_pm_bond: ham_pm_onsite must have shape (nvol, norb, norb, "
            "norb, norb) = {} (nvol from spatial_shape={}, norb inferred "
            "from ham_pm_onsite.shape[1]); got {}".format(
                expected_onsite_shape, spatial_shape, ham_pm_onsite.shape))

    # The ONE mesh-dependent validation lifecycle point (spec, "The master
    # transverse topology"): mesh-injectivity of topo.delta_r AND that
    # ham_pm_onsite's leading axis matches nvol.
    validate_topology_against_mesh(
        topo, spatial_shape, arrays={"ham_pm_onsite": ham_pm_onsite})
    # Re-fetch a freshly-validated, alias-safe topology for local use (the
    # same defensive re-construction validate_topology_against_mesh applies
    # internally -- topo.coeffs is a plain dict a caller could have re-keyed
    # between that call returning and this line).
    topo = TransverseTopology(topo.delta_r, topo.reverse, topo.coeffs)

    delta_r = np.asarray(topo.delta_r)
    reverse = np.asarray(topo.reverse)
    B = delta_r.shape[0]
    coeffs = topo.coeffs
    for type_name, arr in coeffs.items():
        if arr.shape[1] != norb:
            raise ValueError(
                "W_pm_bond: topo.coeffs[{!r}] has norb={} but "
                "ham_pm_onsite implies norb={}".format(
                    type_name, arr.shape[1], norb))

    nd = norb * norb
    ND = B * nd
    W = np.zeros((nvol, ND, ND), dtype=complex)

    # Step 1: channel-0 block = the received on-site vertex, placed
    # verbatim (no assembly, no broadcast beyond what ham_pm_onsite's own
    # leading axis already carries).
    W[:, 0:nd, 0:nd] = ham_pm_onsite.reshape(nvol, nd, nd)

    # q mesh (private (Nx, Ny, Nz) frame, C-order flattened), spec's fixed
    # convention -- the k-grid of hwave.sc.
    kx = 2.0 * np.pi * np.arange(Nx) / Nx
    ky = 2.0 * np.pi * np.arange(Ny) / Ny
    kz = 2.0 * np.pi * np.arange(Nz) / Nz
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing='ij')
    q_flat = np.stack([KX.ravel(), KY.ravel(), KZ.ravel()], axis=-1)

    # Off-site (R != 0) reversal-orbit representatives -- the shared helper
    # (spec, "Canonical orbit rule") ranges over EVERY channel including 0;
    # steps 2-3 are binding to the off-site construction domain only (spec,
    # "Construction domain (binding for steps 2-3)"), so channel 0 is
    # filtered out here, not inside the shared helper.
    reps = [rep for rep in iter_reversal_orbits(topo) if rep[0] != 0]

    # Step 2: cross family (CoulombInter, Ising) -- bond-diagonal,
    # q-independent, both mirrored diagonal target cells per representative.
    # AMENDED (2026-08-16, Task-6 granule adjudication): DIRECT placement
    # -- content lands at I=(m,a,b), the channel m carrying the coefficient
    # (since issue #232 the resolvers file the row declared at -delta_r[m]
    # on channel m), matching the longitudinal
    # Fock-diagonal rule of build_sc_bond_channel exactly (#151-validated
    # precedent). The mirrored partner emits the same Re value at
    # (reverse[m], b, a). The PREVIOUS m<->reverse[m] swap (target at
    # reverse[m] with (a,b) unchanged, target at m with (b,a) swapped)
    # FAILED the multi-orbital off-site CoulombInter granule (L=3, norb=2,
    # a != b) at O(1) (0.12 vs tol 5.6e-4) -- invisible at a=b, which is
    # why Gate W0's norb=1 cross-family fixtures could not catch it; see
    # docs/superpowers/specs/2026-08-15-bond-transverse-design.md, "Cross
    # family", the 2026-08-16 amendment.
    for type_name, s_type in (("CoulombInter", -1.0), ("Ising", 1.0)):
        block_arr = coeffs.get(type_name)
        if block_arr is None:
            continue
        for (m, a, b) in reps:
            val = s_type * float(np.real(block_arr[m, a, b]))
            if val == 0.0:
                continue
            idx1 = m * nd + a * norb + b
            W[:, idx1, idx1] += val
            target2 = int(reverse[m])
            idx2 = target2 * nd + b * norb + a
            W[:, idx2, idx2] += val

    # Step 3: flip family (Exchange) -- the two AMENDED ordered records,
    # q-dependent ONLY through this local-channel phase.
    exch_arr = coeffs.get("Exchange")
    if exch_arr is not None:
        for (m, a, b) in reps:
            J = complex(exch_arr[m, a, b])
            if J == 0.0:
                continue
            R = delta_r[m].astype(float)
            phase = np.exp(1j * (q_flat @ R))
            idx_aa = a * norb + a
            idx_bb = b * norb + b
            W[:, idx_aa, idx_bb] += -1.0 * np.conj(J) * np.conj(phase)
            W[:, idx_bb, idx_aa] += -1.0 * J * phase

    return W


# =============================================================================
# #181 Tier 3 Phase A -- the bond-resolved LONGITUDINAL (spin/charge) vertex
# =============================================================================
#
# APPEND-ONLY REGION (continued). Spec:
# docs/superpowers/specs/2026-09-05-flex-offsite-bond-longitudinal-181-design.md,
# "The longitudinal bond vertices". The channel-0 block is the Tier-1
# locality-split pair-space matrix (hwave.solver.offsite
# .sc_matrices_from_split: on-site Kanamori slots + the off-site Hartree
# vertex V(q) in the density slots) placed VERBATIM; the off-site Fock
# (exchange) crossing that no q-only matrix can carry lives on the
# bond-DIAGONAL of the enlarged index: CoulombInter's (+Re v, -Re v), and
# every other type through vertex_table's adjudicated ``cross`` row (exact
# diagonalization: tests/test_bond_vs_ed_oracle.py for CoulombInter,
# tests/test_bond_longitudinal_ed.py for Hund/Ising/Exchange/PairHop).
# Each ph slot carries Re v, i.e. HALF of the Hamiltonian coefficient
# v + conj(v) of the operator its two mirrored slots (m, a, b) and
# (reverse[m], b, a) share (see _close_offsite_hermitian); the dressing
# never sums the two slots, so each carries its own half.

def is_real_coefficient(v, imag_tol=1e-12):
    """True when the interaction coefficient ``v`` is real to ``imag_tol``
    (the admissibility rule shared by the RPA and FLEX bond gates and by
    :func:`build_sc_bond_channel`)."""
    return abs(complex(v).imag) <= imag_tol


def build_sc_bond_channel(topo, W0, channel, *, imag_tol=1e-12, types=None,
                          spatial_shape=None):
    """One channel (``"S"`` or ``"C"``) of the bond-resolved longitudinal
    vertex, shape ``(nvol, ND, ND)`` complex128, ``ND = B * norb**2``.

    ``W0`` (``(nvol, nd, nd)``, ``nd = norb**2``) is placed verbatim as
    the channel-0 block. For every type in ``types`` (default: every key
    of ``topo.coeffs``, in order) and every off-site reversal orbit
    ``{(m, a, b), (reverse[m], b, a)}`` (``m != 0``, one representative
    from :func:`iter_reversal_orbits`), the bond-diagonal entries at
    ``I = m*nd + a*norb + b`` and ``I' = reverse[m]*nd + b*norb + a``
    receive ``w_t * Re v_t[m, a, b]`` with ``w_t`` the type's ``cross``
    coefficient (S or C column of ``vertex_table.ADJUDICATED_SC``); both
    members of an orbit carry the same real part by Hermitian closure.
    A coefficient with ``|Im v| > imag_tol`` is refused (real
    coefficients only in this version; the imaginary direction of an
    off-site coefficient is not represented by this bond-diagonal rule).
    Every bond-diagonal entry is q-INDEPENDENT; the q-dependence of the
    vertex sits entirely in ``W0``'s density slots.

    PairHop (issue #181) is not bond-diagonal: an off-site pair hopping
    ``J P+_i P_j`` couples a bond pair to the pair of the SAME orientation
    with the other spin, which in this frame is the REVERSED channel with
    the orbitals swapped. Every filed entry ``(m, a, b)`` adds
    ``J e^{-i q.delta_r[m]}`` at ``(m, a, b) -> (reverse[m], b, a)`` in both
    channels (S and C coefficient +1); the partner row supplies the
    Hermitian-conjugate entry. Read off, entry by entry, from the
    exact-diagonalization first-order response (one- and two-orbital
    rings, ``tests/test_bond_longitudinal_ed.py``). This entry is
    q-dependent, so ``spatial_shape`` ``(nx, ny, nz)`` is required when
    PairHop is among ``types``.

    FRAME. The result lives in the general path's pair frame: the one
    ``bubble.bond_bubble_static`` produces (its channel-0 block equals
    the solver's static ``chi0q`` slice to round-off -- measured
    difference 0.0 on the 2-orbital fixture, pinned at 1e-13), the one
    the Tier-1 ``W0`` is built in, and the one the bond pairing kernel
    (``eliashberg_bond``; the static and the dynamic Eliashberg paths)
    contracts with. Structure: Hermitian at
    every q, and ``W(-q) == W(q)^T`` for real coefficients (NOT
    ``W(q)^dagger == W(-q)``: the density slot (aa,bb) carries
    ``V_ab(q) = V_ab(-q)^*``).
    """
    from hwave.solver.vertex_table import sc_coefficients
    if channel not in ("S", "C"):
        raise ValueError(
            "build_sc_bond_channel: channel must be 'S' or 'C', got {!r}"
            .format(channel))
    # re-validate (alias-safe): coeffs is a plain dict a caller may have
    # re-keyed since the topology was resolved
    topo = BondTopology(delta_r=topo.delta_r, reverse=topo.reverse,
                        coeffs=topo.coeffs)
    keys = list(topo.coeffs)
    if not keys:
        raise ValueError(
            "build_sc_bond_channel: the topology carries no coefficient "
            "arrays, so norb cannot be inferred")
    if types is None:
        types = keys
    else:
        if isinstance(types, str) or not isinstance(types, (list, tuple)):
            raise ValueError(
                "build_sc_bond_channel: types must be a list/tuple of type "
                "names, got {!r}".format(types))
        types = list(types)
    if (any(not isinstance(t, str) for t in types)
            or len(set(types)) != len(types)
            or any(t not in keys for t in types)):
        raise ValueError(
            "build_sc_bond_channel: types must be an ordered, duplicate-"
            "free subset of the topology's coefficient keys {}; got {!r}"
            .format(keys, types))
    try:
        imag_ok = np.isfinite(imag_tol) and imag_tol >= 0
    except TypeError:
        imag_ok = False
    if not imag_ok:
        raise ValueError(
            "build_sc_bond_channel: imag_tol must be a finite number >= 0, "
            "got {!r}".format(imag_tol))
    norb = int(topo.coeffs[keys[0]].shape[1])
    nd = norb * norb
    W0 = np.asarray(W0)
    if W0.dtype.kind not in ("f", "c"):
        raise ValueError(
            "build_sc_bond_channel: W0 must be a real or complex floating "
            "array (it is promoted to complex128); got dtype {}"
            .format(W0.dtype))
    if W0.ndim != 3 or W0.shape[1:] != (nd, nd):
        raise ValueError(
            "build_sc_bond_channel: W0 must have shape (nvol, {0}, {0}) "
            "(nd = norb**2 with norb={1} from the topology); got {2}"
            .format(nd, norb, W0.shape))
    if not np.all(np.isfinite(W0)):
        raise ValueError(
            "build_sc_bond_channel: W0 has non-finite entries")
    nvol = W0.shape[0]
    B = int(np.asarray(topo.delta_r).shape[0])
    ND = B * nd
    W = np.zeros((nvol, ND, ND), dtype=np.complex128)
    W[:, :nd, :nd] = W0
    col = 0 if channel == "S" else 1
    reverse = np.asarray(topo.reverse)
    delta_r = np.asarray(topo.delta_r)
    orbits = [orb for orb in iter_reversal_orbits(topo) if orb[0] != 0]
    for t in types:
        if t == "PairHop":
            _add_pairhop_bond_entries(W, topo.coeffs[t], reverse, delta_r, norb, nvol,
                                      spatial_shape, imag_tol)
            continue
        w_t = sc_coefficients(t, "cross")[col]
        arr = topo.coeffs[t]
        for (m, a, b) in orbits:
            v = complex(arr[m, a, b])
            if not is_real_coefficient(v, imag_tol=imag_tol):
                raise ValueError(
                    "build_sc_bond_channel: the off-site {} coefficient at "
                    "channel {} (delta_r={}), orbitals ({}, {}) is complex "
                    "({}); only real off-site coefficients are supported "
                    "by the bond-resolved longitudinal channel in this "
                    "version".format(
                        t, m, tuple(int(x) for x in delta_r[m]), a, b, v))
            if w_t == 0.0 or v.real == 0.0:
                continue
            for I in (m * nd + a * norb + b,
                      int(reverse[m]) * nd + b * norb + a):
                W[:, I, I] += w_t * v.real
    return W


def _add_pairhop_bond_entries(W, arr, reverse, delta_r, norb, nvol, spatial_shape, imag_tol):
    """The PairHop rule of :func:`build_sc_bond_channel` (same in S and C)."""
    if spatial_shape is None:
        raise ValueError(
            "build_sc_bond_channel: a PairHop bond entry is q-dependent, so "
            "spatial_shape (nx, ny, nz) is required")
    # the shared mesh validation: strictly positive integral extents whose
    # product is nvol, and channels that stay distinct on the mesh
    validate_topology_against_mesh(
        BondTopology(delta_r=delta_r, reverse=reverse, coeffs={"PairHop": arr}),
        spatial_shape, arrays={"W": W})
    nx, ny, nz = (int(x) for x in spatial_shape)
    grid = np.stack(np.meshgrid(2.0 * np.pi * np.arange(nx) / nx,
                                2.0 * np.pi * np.arange(ny) / ny,
                                2.0 * np.pi * np.arange(nz) / nz, indexing="ij"),
                    axis=-1).reshape(nvol, 3)
    nd = norb * norb
    arr = np.asarray(arr)
    for m in range(1, arr.shape[0]):
        for a in range(norb):
            for b in range(norb):
                v = complex(arr[m, a, b])
                if v == 0:
                    continue
                if not is_real_coefficient(v, imag_tol=imag_tol):
                    raise ValueError(
                        "build_sc_bond_channel: the off-site PairHop coefficient at "
                        "channel {} (delta_r={}), orbitals ({}, {}) is complex ({}); "
                        "only real off-site coefficients are supported".format(
                            m, tuple(int(x) for x in delta_r[m]), a, b, v))
                phase = np.exp(-1j * (grid @ np.asarray(delta_r[m], dtype=float)))
                W[:, m * nd + a * norb + b, int(reverse[m]) * nd + b * norb + a] += v.real * phase


def W_sc_bond(topo, S0, C0, *, imag_tol=1e-12, types=None, spatial_shape=None):
    """``(S_bond, C_bond)``: :func:`build_sc_bond_channel` for both
    channels (tests and Gate G1; production builds one channel at a time
    so that only one ``(nvol, ND, ND)`` vertex is alive)."""
    return (build_sc_bond_channel(topo, S0, "S", imag_tol=imag_tol, types=types,
                                  spatial_shape=spatial_shape),
            build_sc_bond_channel(topo, C0, "C", imag_tol=imag_tol, types=types,
                                  spatial_shape=spatial_shape))


_GUARD_FREQS = ("all", "static")
_GUARD_POLICIES = ("refuse", "warn")
_STATIC_RESIDUAL_TOL = 1e-6

_GUARD_METHODS = ("auto", "svd", "interval")
#: what guard_method = "auto" means per array module, for a complex128
#: guarded stack (issue #197). The measurement (spec 6.8) found the device
#: guard faster than the host decomposition at both measured points
#: (identical outputs), so it is the GPU default; the CPU path is unchanged.
_GUARD_AUTO = {"numpy": "svd", "cupy": "interval"}


def _resolve_guard_method(guard_method, xp, dtype):
    """Resolves ``guard_method`` for one guarded stack (issue #197).
    ``"svd"`` and ``"interval"`` resolve to themselves. ``"auto"`` resolves
    through :data:`_GUARD_AUTO` by the array module ``xp`` (``"numpy"`` for
    ``np`` itself, ``"cupy"`` for anything else) -- but ONLY when ``dtype``
    is ``complex128``: the interval guard (:func:`bond_conditioning_interval`)
    refuses any other dtype with ``TypeError``, while the ``"svd"`` path
    accepts it, so ``"auto"`` falls back to ``"svd"`` outside complex128."""
    if guard_method != "auto":
        return guard_method
    if dtype != np.complex128:
        return "svd"
    return _GUARD_AUTO["numpy" if xp is np else "cupy"]


def _at(iteration):
    """`` (SCF iteration N)`` for a warning raised inside a self-consistency,
    the empty string outside one. A refusal gets the same suffix from
    ``flex_bond._dress``, which owns the iteration; a warning does not pass
    through there, so it is appended here."""
    return "" if iteration is None else " (SCF iteration {})".format(iteration)


def solve_residual(mat, chi, cb):
    """Per-(l, q) solve residual ``||mat chi - cb||_F / max(1, ||cb||_F)``
    (Frobenius norms of the ND x ND blocks; zero-safe: the same ``max(1, .)``
    scale as the guard's absolute criterion). Array-module generic; the
    result has the module of the inputs, shape ``(nb, nvol)``."""
    xp = _bk.array_module_of(mat)
    num = xp.sqrt(xp.sum(xp.abs(mat @ chi - cb) ** 2, axis=(-2, -1)))
    den = xp.maximum(1.0, xp.sqrt(xp.sum(xp.abs(cb) ** 2, axis=(-2, -1))))
    return num / den


def _dress_refusal_text(channel, l, nmat, q):
    """The message of :func:`dress_batch`'s conditioning refusal for the
    ``channel`` denominator at grid index ``l`` (of ``nmat``) and q-point
    index ``q = (qx, qy, qz)``."""
    return ("dress_batch: the {} RPA denominator is singular or nearly singular at "
            "bosonic Matsubara index {} (grid index l={}) and q-point index ({}, {}, {}); "
            "the bond path has entered the instability region. Reduce the interaction "
            "strength, raise the temperature, refine or reduce the q grid, or lower "
            "cond_tol deliberately.".format(channel, 2 * l - nmat, l, *q))


def dress_batch(chi_bar_b, W, channel, *, l0, nmat, spatial_shape, cond_tol=_BOND_COND_FLOOR,
                guard_freqs="all", residual_tol=_STATIC_RESIDUAL_TOL,
                guard_policy="refuse", violations=None, iteration=None,
                guard_method="auto", stats=None, workers=1, guard_exact="always", ls=None,
                guard_only=False):
    """One frequency batch of the bond dressing (#181 Phase B, spec 3.2):
    ``chi_bar_b`` `(nb, nvol, ND, ND)`, ``W`` `(nvol, ND, ND)` broadcast
    over the batch; ``mat = 1 -/+ chi_bar_b @ W`` (``-`` for ``"spin"``,
    ``+`` for ``"charge"`` and ``"spinful"``) is conditioning-checked
    with BOTH criteria of :func:`_check_bond_conditioning` on the
    flattened ``(nb * nvol)`` batch and solved with ``numpy.linalg.solve``.
    Returns ``(chi_b, cond_min)``; a refusal names the bosonic Matsubara
    index ``2 (l0 + i // nvol) - nmat``, the q point and the channel.

    Array-module generic (spec 2026-09-17 section 4.1): computes with the
    module of ``chi_bar_b`` and returns ``chi`` in that module; never
    transfers except for the host copy the ``"all"`` guard takes.
    ``guard_freqs``: ``"all"`` (default) checks every (l, q) exactly as
    before; ``"static"`` is a REDUCED diagnostic: only the slice
    ``l = nmat // 2`` is SVD-checked, and every other slice is checked a
    posteriori for FINITENESS and for the CONSISTENCY of its own solve --
    the residual :func:`solve_residual` against ``residual_tol`` -- which
    is a weaker statement than the conditioning guard. An EXACTLY singular
    unchecked slice is refused by the solve itself, with a message naming
    the channel, the batch start and the mode, and a solve whose output
    does not reproduce its right-hand side is refused by the residual;
    but ``xp.linalg.solve`` is backward stable, so a NEARLY singular
    denominator can still return a small residual while its result is
    dominated by amplified round-off. ``"static"`` therefore does not
    detect every near singularity -- use ``"all"`` whenever the run may
    approach the instability.

    ``guard_policy`` (GitHub issue #199): ``"refuse"`` (the default) is the
    behaviour above. Under ``"warn"`` the conditioning guard and the
    ``"static"`` residual guard LOG their finding instead of raising and
    the batch is returned anyway, so that a transient excursion of a
    self-consistency can pass; an EXACTLY singular solve and a non-finite
    residual still raise, because there is nothing finite to continue
    with. When ``violations`` is a list, one dict
    ``{"channel", "l", "q", "kind", "value", "iteration"}`` is appended per
    warned violation (``kind`` is ``"conditioning"`` or ``"residual"``).
    Nothing is logged or recorded before the solve has succeeded: a warning
    states that the dressing continues, and a batch that ends in a refusal
    did not continue. ``iteration``, when given, names the self-consistency
    iteration in the warnings and in the records.

    ``guard_method`` (issue #197): ``"svd"`` decomposes every guarded block
    on the host, as before; ``"interval"`` scores the same blocks through
    :func:`resolve_conditioning_guard` (device bounds plus an exact host
    decomposition of only the blocks that could be the minimum) and
    reproduces the ``"svd"`` path's outputs exactly; ``"auto"`` (the
    default) resolves through :func:`_resolve_guard_method` and
    :data:`_GUARD_AUTO` by the array module of the guarded stack -- on
    cupy, for a complex128 stack, it selects ``"interval"``; on numpy, or
    for any other dtype (the interval guard accepts only complex128), it
    selects ``"svd"``. When ``stats`` is a dict, ``stats["guard_exact_blocks"]``
    and ``stats["guard_blocks"]`` are incremented by the number of blocks
    decomposed exactly and the number of blocks guarded, for every guarded
    slice.

    ``guard_exact`` (issue #276): ``"always"`` (the default) is the
    behaviour above. ``"decide"`` matters only where the guard resolves to
    ``"interval"`` with ``guard_freqs = "all"``: when the interval of the
    whole batch already proves that no block can fail
    (:func:`interval_decides_pass`), the exact host decomposition is
    skipped, ``stats["guard_exact_blocks"]`` is not incremented and the
    returned ``cond_min`` is a :class:`GuardBracket` (its ``index``
    flattened over the FULL ``(nmat, nvol)`` grid, ``l * nvol + q``)
    instead of a float. Every other case -- a straddling interval, a block
    without a valid interval -- runs the exact path unchanged, so a refusal
    or a warn record always rests on exact singular values.

    ``ls`` (issue #223): the grid index ``l`` of every row of the batch,
    for a batch of the half bosonic grid, whose rows are not the contiguous
    ``l0 ... l0 + nb - 1``. When given, every reported location (messages,
    violation records, the bracket index) uses ``ls``, the static slice is
    the row whose ``l`` is ``nmat // 2``, and ``l0`` is only the batch's
    first ``l`` in the messages. ``None`` (the default) is the contiguous
    batch above.

    ``guard_only`` (issue #223, the mirrored slices of the half grid): the
    caller needs only the diagnostics, not ``chi``. With ``guard_freqs =
    "all"``, ``guard_policy = "refuse"`` and a guard (``cond_tol`` not
    None), the guard alone decides every outcome (it refuses any violation,
    an exactly singular block included, before the solve), so the solve is
    skipped and ``(None, cond_min)`` is returned. Every other combination
    runs the whole batch as above (the warn path's exact-singular refusal
    and the "static" residual need the solve) and returns ``chi``."""
    if channel not in _DRESS_CHANNELS:
        raise ValueError("dress_batch: channel must be 'spin', 'charge' or 'spinful', got {!r}"
                         .format(channel))
    if guard_freqs not in _GUARD_FREQS:
        raise ValueError("dress_batch: guard_freqs must be one of {}, got {!r}"
                         .format(list(_GUARD_FREQS), guard_freqs))
    if guard_policy not in _GUARD_POLICIES:
        raise ValueError("dress_batch: guard_policy must be one of {}, got {!r}"
                         .format(list(_GUARD_POLICIES), guard_policy))
    if guard_method not in _GUARD_METHODS:
        raise ValueError("dress_batch: guard_method must be one of {}, got {!r}"
                         .format(list(_GUARD_METHODS), guard_method))
    if guard_exact not in _GUARD_EXACT_MODES:
        raise ValueError("dress_batch: guard_exact must be one of {}, got {!r}"
                         .format(list(_GUARD_EXACT_MODES), guard_exact))
    sign = _DRESS_CHANNELS[channel]
    xp = _bk.array_module_of(chi_bar_b)
    # array-like inputs are coerced once the module is known (the identity for
    # an array of that module, so the device path never takes a copy)
    cb = xp.asarray(chi_bar_b)
    W = xp.asarray(W)
    if cb.ndim != 4 or cb.shape[2] != cb.shape[3] or W.shape != cb.shape[1:]:
        raise ValueError("dress_batch: chi_bar_b must be (nb, nvol, ND, ND) and W (nvol, ND, ND); got {} and {}"
                         .format(cb.shape, W.shape))
    nb, nvol, ND = cb.shape[0], cb.shape[1], cb.shape[2]
    if ls is not None:
        ls = np.asarray(ls, dtype=np.int64).reshape(-1)
        if ls.shape[0] != nb:
            raise ValueError("dress_batch: ls must give the grid index of each of the {} rows "
                             "of the batch, got {}".format(nb, ls.shape[0]))

    def _l_of(row):
        # the grid index of batch row ``row``
        return l0 + row if ls is None else int(ls[row])

    Nx, Ny, Nz = (int(x) for x in spatial_shape)
    if Nx * Ny * Nz != nvol:
        raise ValueError("dress_batch: prod(spatial_shape) != nvol")
    host = xp is np
    mat = _threaded.matmul(cb, W[None], workers=workers) if host else cb @ W[None]
    if sign < 0:
        xp.negative(mat, out=mat)
    idx = xp.arange(ND)
    mat[:, :, idx, idx] += 1.0
    # resolved from the guarded stack's own dtype (issue #197): the interval
    # guard only ever runs on complex128, so "auto" falls back to "svd"
    # outside it, whatever the array module
    guard_method = _resolve_guard_method(guard_method, xp, mat.dtype)

    # warnings held back until there is a result to continue with:
    # (format, args, violation record)
    pending = []

    def _guard(mat_d, i_offset):
        # mat_d: (n, ND, ND) on xp (host under "svd", as before); i_offset:
        # flattened index of its first row
        if cond_tol is None:
            return None
        n = int(mat_d.shape[0])
        if guard_method == "interval":
            out = resolve_conditioning_guard(
                mat_d, xp, cond_tol, workers=workers,
                exact=guard_exact if guard_freqs == "all" else "always")
            if isinstance(out, GuardBracket):
                # the interval alone proved the pass (issue #276): nothing
                # was decomposed, so nothing can be refused or warned about
                if stats is not None:
                    stats["guard_exact_blocks"] = stats.get("guard_exact_blocks", 0)
                    stats["guard_blocks"] = stats.get("guard_blocks", 0) + n
                k = i_offset + out.index
                return GuardBracket(low=out.low, up=out.up,
                                    index=(l0 * nvol + k if ls is None
                                           else _l_of(k // nvol) * nvol + k % nvol),
                                    n_blocks=out.n_blocks)
            worst, i, ratio_i, pole_i, smin_i, smax_i, n_exact, _n = out
        else:
            blocks = _bk.to_host(mat_d).reshape(-1, 1, 1, ND, ND)
            worst, i, ratio_i, pole_i, smin_i, smax_i = bond_conditioning_score(blocks, workers=workers)
            n_exact = n
        if stats is not None:
            stats["guard_exact_blocks"] = stats.get("guard_exact_blocks", 0) + n_exact
            stats["guard_blocks"] = stats.get("guard_blocks", 0) + n
        if worst > cond_tol:
            return worst
        i += i_offset
        l = _l_of(i // nvol)
        q = i % nvol
        qx, rem = divmod(q, Ny * Nz)
        qy, qz = divmod(rem, Nz)
        if guard_policy == "warn":
            # DEFERRED: the solve below can still refuse this batch, and a
            # warning that says the dressing continues must not outlive it
            pending.append((
                "dress_batch: flex_guard_policy = \"warn\": the %s RPA denominator is "
                "singular or nearly singular at bosonic Matsubara index %d (grid index "
                "l=%d) and q-point index (%d, %d, %d): sigma_min/sigma_max = %.3e, "
                "sigma_min/max(1, sigma_max) = %.3e; the smaller of the two is <= "
                "cond_tol = %.3e (sigma_min = %.3e, sigma_max = %.3e). The dressing "
                "continues with an amplified result." + _at(iteration),
                (channel, 2 * l - nmat, l, qx, qy, qz, ratio_i, pole_i, cond_tol,
                 smin_i, smax_i),
                {"channel": channel, "l": int(l), "q": int(q), "kind": "conditioning",
                 "value": float(worst), "iteration": iteration}))
            return worst
        # the guard's own refusal is built from the score computed above
        # (no second decomposition, issue #198); i - i_offset is the
        # position inside the guarded stack of this call
        cause = _conditioning_refusal(
            channel, (worst, i - i_offset, ratio_i, pole_i, smin_i, smax_i), cond_tol, 1, 1)
        raise BondConditioningError(
            _dress_refusal_text(channel, l, nmat, (qx, qy, qz)),
            channel=channel, iq=q, q=(qx, qy, qz), l=l, worst=worst, ratio=ratio_i,
            pole=pole_i, smin=smin_i, smax=smax_i, cond_tol=cond_tol) from cause

    def _solve(a, b):
        return _threaded.solve(a, b, workers=workers) if host else xp.linalg.solve(a, b)

    l_static = nmat // 2
    cond_min = None
    if ls is None:
        i_static = l_static - l0 if l0 <= l_static < l0 + nb else None
    else:
        hit = np.nonzero(ls == l_static)[0]
        i_static = int(hit[0]) if hit.size else None
    if guard_freqs == "all":
        cond_min = _guard(mat.reshape(nb * nvol, ND, ND), 0)
    elif i_static is not None:
        i = i_static
        cond_min = _guard(mat[i].reshape(nvol, ND, ND), i * nvol)
    if (guard_only and guard_freqs == "all" and guard_policy == "refuse"
            and cond_tol is not None):
        del mat
        if cond_min is None or isinstance(cond_min, GuardBracket):
            return None, cond_min
        return None, float(cond_min)
    flat = mat.reshape(nb * nvol, ND, ND)
    if guard_freqs == "static":
        LinAlgError = getattr(xp.linalg, "LinAlgError", np.linalg.LinAlgError)
        try:
            chi = _solve(flat, cb.reshape(nb * nvol, ND, ND)).reshape(nb, nvol, ND, ND)
        except LinAlgError as exc:
            raise ValueError(
                "dress_batch: with longitudinal_bond_guard_freqs = \"static\" the {} solve "
                "failed ({}): an unchecked slice of the frequency batch starting at grid index "
                "l={} is exactly singular. Use guard_freqs = \"all\" to locate it, or reduce the "
                "interaction / raise the temperature.".format(channel, exc, _l_of(0))) from exc
    elif guard_policy == "warn":
        # the conditioning guard no longer stops an amplified solve, so the
        # exactly singular case reaches xp.linalg.solve here; name it
        LinAlgError = getattr(xp.linalg, "LinAlgError", np.linalg.LinAlgError)
        try:
            chi = _solve(flat, cb.reshape(nb * nvol, ND, ND)).reshape(nb, nvol, ND, ND)
        except LinAlgError as exc:
            raise ValueError(
                "dress_batch: the {} solve failed ({}): a slice of the frequency batch "
                "starting at grid index l={} is EXACTLY singular, which flex_guard_policy = "
                "\"warn\" cannot continue from (it tolerates a nearly singular denominator, "
                "not a singular one). Reduce the interaction strength or raise the "
                "temperature.".format(channel, exc, _l_of(0))) from exc
    else:
        chi = _solve(flat, cb.reshape(nb * nvol, ND, ND)).reshape(nb, nvol, ND, ND)
    # the solve returned: the conditioning findings held back above describe a
    # dressing that really did continue, so they are reported now
    for fmt, args, record in pending:
        logger.warning(fmt, *args)
        if violations is not None:
            violations.append(record)
    if guard_freqs == "static":
        r = solve_residual(mat, chi, cb)
        worst = int(xp.argmax(r))
        r_max = float(r.reshape(-1)[worst])
        if not np.isfinite(r_max) or r_max > residual_tol:
            l = _l_of(worst // nvol)
            q = worst % nvol
            qx, rem = divmod(q, Ny * Nz)
            qy, qz = divmod(rem, Nz)
            if guard_policy == "warn" and np.isfinite(r_max):
                logger.warning(
                    "dress_batch: flex_guard_policy = \"warn\": with "
                    "longitudinal_bond_guard_freqs = \"static\" the %s solve residual "
                    "||mat chi - chibar||_F / max(1, ||chibar||_F) = %.3e exceeds %.1e at "
                    "bosonic Matsubara index %d (grid index l=%d) and q-point index "
                    "(%d, %d, %d); the unchecked slice is singular or nearly singular. "
                    "The dressing continues with that result." + _at(iteration),
                    channel, r_max, residual_tol, 2 * l - nmat, l, qx, qy, qz)
                if violations is not None:
                    violations.append({"channel": channel, "l": int(l), "q": int(q),
                                       "kind": "residual", "value": float(r_max),
                                       "iteration": iteration})
            else:
                raise ValueError(
                    "dress_batch: with longitudinal_bond_guard_freqs = \"static\" the {} solve "
                    "residual ||mat chi - chibar||_F / max(1, ||chibar||_F) = {:.3e} exceeds {:.1e} "
                    "at bosonic Matsubara index {} (grid index l={}) and q-point index ({}, {}, {}); "
                    "the unchecked slice is singular or nearly singular. Use guard_freqs = \"all\" to "
                    "locate it, or reduce the interaction / raise the temperature."
                    .format(channel, r_max, residual_tol, 2 * l - nmat, l, qx, qy, qz))
    del mat, flat
    if cond_min is None or isinstance(cond_min, GuardBracket):
        return chi, cond_min
    return chi, float(cond_min)


_LOCATION_RE = None


def relocate_refusal(exc, l_new, q_new, nmat, spatial_shape):
    """The refusal ``exc`` of a dressing batch (a :class:`BondConditioningError`
    or the "static" residual's ``ValueError``) reported at another grid
    location ``(l_new, q_new)`` with the same finding (issue #223: the half
    grid's time-reversal partner of a stored block). Returns ``None`` when
    the message names no location."""
    import re
    global _LOCATION_RE
    if _LOCATION_RE is None:
        _LOCATION_RE = re.compile(r"bosonic Matsubara index (-?\d+) \(grid index l=(\d+)\) "
                                  r"and q-point index \((\d+), (\d+), (\d+)\)")
    msg = str(exc)
    if not _LOCATION_RE.search(msg):
        return None
    Nx, Ny, Nz = (int(x) for x in spatial_shape)
    qx, rem = divmod(int(q_new), Ny * Nz)
    qy, qz = divmod(rem, Nz)
    new = "bosonic Matsubara index {} (grid index l={}) and q-point index ({}, {}, {})".format(
        2 * int(l_new) - int(nmat), int(l_new), qx, qy, qz)
    msg = _LOCATION_RE.sub(new, msg, count=1)
    if isinstance(exc, BondConditioningError):
        return BondConditioningError(msg, channel=exc.channel, iq=int(q_new), q=(qx, qy, qz),
                                     l=int(l_new), worst=exc.worst, ratio=exc.ratio,
                                     pole=exc.pole, smin=exc.smin, smax=exc.smax,
                                     cond_tol=exc.cond_tol)
    return type(exc)(msg)
