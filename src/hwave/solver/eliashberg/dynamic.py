"""Dynamic Eliashberg equation solver (frequency-resolved).

This module implements the full-frequency Eliashberg equation solver for
analyzing superconducting instabilities with frequency-dependent kernels.
"""

import logging
import os

import numpy as np

from hwave.solver import backend
from hwave.solver import matsubara as ms
from hwave.solver.eliashberg.input_keys import read_max_iter
from hwave.solver.kgrid import reverse_fft_axes
# Shared spatial-FFT helpers (scipy-parallel on CPU, cuFFT on GPU) live in
# backend.py so RPA/FLEX use the same implementations; keep the module-local
# names used throughout this file and by the tests.
from hwave.solver.backend import _SFFT  # noqa: F401
from hwave.solver.backend import spatial_fftn as _spatial_fftn
from hwave.solver.backend import spatial_ifftn as _spatial_ifftn

logger = logging.getLogger("qlms").getChild("eliashberg_dynamic")


def _gpu_requested(eli_param):
    """Whether ``[eliashberg] gpu`` requests GPU execution.

    Accepts a real TOML boolean, and (for programmatic dict configs) a truthy
    string such as ``"true"``/``"1"``/``"yes"`` so a stray ``"false"`` string is
    not treated as True by ``bool("false")``. Delegates to the shared
    ``backend.as_bool`` (also used by the RPA/FLEX/UHF gpu-flag reads).
    """
    return backend.as_bool(eli_param.get("gpu", False))


def _gpu_required_requested(eli_param):
    """Whether ``[eliashberg] gpu_required`` requests strict GPU mode: fail
    fast (get_backend raises) instead of falling back to CPU when CuPy/CUDA is
    unusable. Like ``_gpu_requested``, coerced via ``backend.as_bool`` so a
    programmatic string "false"/"0" is not read as True. Default false.
    """
    return backend.as_bool(eli_param.get("gpu_required", False))


def _ir_keep_static_requested(eli_param):
    """Whether ``[eliashberg] ir_keep_static_chi`` requests retaining the
    IR-compression static (frequency-independent) susceptibility component.

    It changes the numerical path, so an unrecognized value is refused
    (``backend.strict_bool``) instead of being read as False. An empty string
    is the default.
    """
    value = eli_param.get("ir_keep_static_chi", False)
    return value != "" and backend.strict_bool(
        value, "[eliashberg] ir_keep_static_chi")


# ---------------------------------------------------------------------------
# Channel sectors of the frequency-resolved gap
#
# The static path filters eigenpairs by the (k, orbital) parity operator
# Delta_{ab}(k) -> Delta_{ba}(-k) (eliashberg.eigen._reverse_k_and_orbital), so a singlet
# request never reports an odd-parity (triplet-sector) mode. The dynamic gap
# carries an extra fermionic Matsubara axis, and fermion antisymmetry makes the
# COMBINED operator
#     P: Delta_{ab}(k, iw_n) -> Delta_{ba}(-k, -iw_n)
# the antisymmetry CONSTRAINT: even (+) for singlet, odd (-) for triplet.
# That constraint alone is not a channel, because each of its eigenspaces
# still contains two frequency parities:
#     singlet (P = +1): (even k, even w) OR (odd k, odd w)
#     triplet (P = -1): (odd k, even w)  OR (even k, odd w)
# The conventional channels reported in the literature are the EVEN-FREQUENCY
# sectors, so the projectors below select
#     singlet -> (even k, even w),   triplet -> (odd k, even w).
#
# P factorises into two commuting involutions,
#     Pk: Delta_{ab}(k, iw_n) -> Delta_{ba}(-k, iw_n)   (momentum parity,
#                                                        carrying the orbital
#                                                        transpose, as on the
#                                                        static path)
#     Pw: Delta_{ab}(k, iw_n) -> Delta_{ab}(k, -iw_n)   (frequency parity)
# with P = Pk Pw. EVEN FREQUENCY is invariance under Pw alone: an even-frequency
# singlet obeys Delta_{ab}(k, iw) = Delta_{ab}(k, -iw), and together with the
# antisymmetry constraint that gives Delta_{ba}(-k, iw) = Delta_{ab}(k, iw),
# i.e. even momentum parity as well.
#
# Odd-frequency pairing (the other two sectors) is NOT solved for by this
# module; a returned gap's weight in each of the four sectors is recorded by
# ``gap_sector_weights`` so an impure result is visible in the outputs
# (issue #209).
#
# Neither half is by itself a symmetry of a general multi-orbital pairing
# kernel -- only the product P is (measured: a two-orbital FLEX solve leaks
# 0.46 under Pk and 0.54 under Pw while P is conserved to 3e-16). The channel
# projection is therefore applied to the power iteration only where
# ``_channel_leakage`` says the kernel preserves the channel sector; otherwise
# the iteration falls back to the combined-parity sector, so the reported
# eigenvalue is always an eigenvalue of the kernel and never of a restriction
# of it. Which sector a run selected in is recorded as ``sector_selection``.
# ---------------------------------------------------------------------------

def _reverse_kw_and_orbital(gap_w):
    """Return Delta_{ba}(-k, -iw_n) for a dynamic gap.

    Parameters
    ----------
    gap_w : ndarray
        Gap, shape ``(norb, norb, Nx, Ny, Nz, nmat)``.

    Returns
    -------
    ndarray
        ``Delta_{ba}(-k, -iw_n)``, same shape. Spatial ``k -> -k`` is the
        shared FFT-grid reversal ``i -> (N - i) % N``
        (``kgrid.reverse_fft_axes``, matching
        ``eliashberg.eigen._reverse_k_and_orbital``); the centered fermionic Matsubara
        partner of index ``n`` is ``nmat - 1 - n`` (a plain reversal, no roll);
        the two orbital indices are swapped.
    """
    rev = reverse_fft_axes(gap_w, (2, 3, 4))  # k -> -k on the FFT grid
    rev = rev[..., ::-1]                     # iw_n -> -iw_n (centered fermionic)
    rev = np.swapaxes(rev, 0, 1)             # orbital transpose a <-> b
    return rev


def _reverse_k_and_orbital_dynamic(gap_w):
    """Return ``Delta_{ba}(-k, iw_n)``: the momentum half ``Pk`` of the
    combined parity operator, frequency untouched.

    The same ``k -> -k`` FFT-grid reversal ``i -> (N - i) % N`` and orbital
    transpose as ``eliashberg.eigen._reverse_k_and_orbital`` on the static path: the momentum
    parity of a pair amplitude carries the exchange of the two orbitals.
    """
    return np.swapaxes(reverse_fft_axes(gap_w, (2, 3, 4)), 0, 1)


def _reverse_w_dynamic(gap_w):
    """Return ``Delta_{ab}(k, -iw_n)``: the frequency half ``Pw`` of the
    combined parity operator, momentum and orbitals untouched.

    A plain reversal of the last axis -- correct both on the centered fermionic
    uniform grid (the partner of index ``n`` is ``nmat - 1 - n``) and on the
    symmetric IR fermionic nodes. Invariance under it is what "even frequency"
    means.
    """
    return gap_w[..., ::-1]


def _project_parity_dynamic(gap_w, pairing_type):
    """Project a dynamic gap onto the channel's EVEN-FREQUENCY sector.

    The combined parity ``P = Pk Pw`` is the fermion-antisymmetry constraint
    (``+`` singlet, ``-`` triplet), but each of its eigenspaces still holds an
    even-frequency and an odd-frequency sector. The conventional channels are
    the even-frequency ones, so this is the product of the momentum-parity
    projector and the even-frequency projector,

        ``0.25 * (g + s Pk g + Pw g + s Pk Pw g)``,  ``s = +1`` singlet,
        ``s = -1`` triplet,

    i.e. (even k, even w) for singlet and (odd k, even w) for triplet. It is
    idempotent, and the singlet and triplet projectors are orthogonal. The two
    odd-frequency sectors are annihilated by both: odd-frequency pairing is not
    solved for here (issue #209).
    """
    if pairing_type == "singlet":
        sign = 1.0
    elif pairing_type == "triplet":
        sign = -1.0
    else:
        raise ValueError(
            "Unknown pairing_type: '{}'. Use 'singlet' or 'triplet'.".format(
                pairing_type))
    # Written as the composition (1 + Pw)/2 . (1 + s Pk)/2 rather than the
    # expanded four-term sum: Pk and Pw commute, so the two are the same
    # projector, but on a grid where Pk is the identity (every k its own
    # inverse and a single orbital, e.g. a 2-point axis) the SINGLET
    # composition reduces BIT-identically to the historical (1 + P)/2, so such
    # runs are unchanged to the last digit. For the triplet on such a grid the
    # two do NOT agree and cannot: the odd-k sector is empty there, so this
    # projector is identically zero while the historical (1 - P)/2 was not.
    half = 0.5 * (gap_w + sign * _reverse_k_and_orbital_dynamic(gap_w))
    return 0.5 * (half + _reverse_w_dynamic(half))


# labels and (Pk, Pw) signs of the four sectors, in the order they are written
# to the outputs
_SECTOR_LABELS = ("even_k_even_w", "odd_k_even_w", "even_k_odd_w",
                  "odd_k_odd_w")
_SECTOR_SIGNS = ((1.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0))


def gap_sector_weights(gap_w):
    """Squared-norm fraction of ``gap_w`` in each of the four (momentum,
    frequency) parity sectors of ``Pk`` and ``Pw``.

    Returns a dict keyed by ``even_k_even_w`` (the conventional singlet),
    ``odd_k_even_w`` (the conventional triplet), ``even_k_odd_w`` and
    ``odd_k_odd_w`` (the two odd-frequency sectors this module does not solve
    for). ``even_w`` / ``odd_w`` is the parity under the plain frequency
    reversal ``Pw``; ``even_k`` / ``odd_k`` that under ``Pk``, which carries
    the orbital transpose. The four projectors resolve the identity, so the
    weights sum to 1; a zero gap reports all zeros instead of dividing by zero.
    """
    gap_w = np.asarray(gap_w)
    denom = float(np.linalg.norm(gap_w)) ** 2
    if denom <= 0.0 or not np.isfinite(denom):
        return {label: 0.0 for label in _SECTOR_LABELS}
    gw = _reverse_w_dynamic(gap_w)
    pk = _reverse_k_and_orbital_dynamic(gap_w)
    pkw = _reverse_k_and_orbital_dynamic(gw)
    out = {}
    for label, (sk, sw) in zip(_SECTOR_LABELS, _SECTOR_SIGNS):
        comp = 0.25 * (gap_w + sk * pk + sw * gw + sk * sw * pkw)
        out[label] = float(np.linalg.norm(comp) ** 2 / denom)
    return out


def _is_parity_dynamic(gap_w, pairing_type):
    """Require a strict majority of the squared norm in the channel (#404).

    Compare to the entire gap, including the opposite combined parity.
    Neither parity_leakage_tol nor the other eigenpairs enter this test.
    """
    proj = _project_parity_dynamic(gap_w, pairing_type)
    # A mathematically tied eigenvector can land a few ulps above half
    # after diagonalization. Do not certify a majority within roundoff.
    total = np.vdot(gap_w, gap_w).real
    return np.vdot(proj, proj).real > (0.5 + 8 * np.finfo(float).eps) * total


def _foreign_channel_weight(vec, gap_shape, pairing_type, ir_axis=None,
                            nmat=None):
    """Weight of ``vec`` in the channel's even-frequency sector when ``vec``
    does not belong to the channel (`_is_parity_dynamic`), otherwise None.

    An IR vector (``ir_axis``) is judged on the uniform ``nmat`` grid of the
    archived gap. That dense copy is local here, so that it is gone before
    the output stage allocates its own.
    """
    gap = np.asarray(vec).reshape(gap_shape)
    if ir_axis is not None:
        gap = ir_axis.nodes_to_uniform_with_constant(gap, nmat)
    if _is_parity_dynamic(gap, pairing_type):
        return None
    return gap_sector_weights(gap)["even_k_even_w" if pairing_type == "singlet"
                                   else "odd_k_even_w"]


#: the combined-parity sign of each channel (the antisymmetry constraint)
_CHANNEL_PARITY_SIGN = {"singlet": 1.0, "triplet": -1.0}


def _project_combined_parity_dynamic(gap_w, pairing_type_or_sign):
    """``(1 + s P)/2`` with the COMBINED parity
    ``P: Delta_ab(k, iw) -> Delta_ba(-k, -iw)``, ``s = +1`` singlet /
    ``-1`` triplet (a channel name or the sign itself is accepted).

    The fermion-antisymmetry constraint itself, which is what the pairing
    kernel actually commutes with (exactly, for every model tested: it is a
    property of the pair bubble, not of the lattice). ``_parity_leakage``
    measures against THIS operator, and the power iteration falls back to it
    when the narrower channel sector is not preserved.
    """
    if isinstance(pairing_type_or_sign, str):
        try:
            sign = _CHANNEL_PARITY_SIGN[pairing_type_or_sign]
        except KeyError:
            raise ValueError(
                "Unknown pairing_type: '{}'. Use 'singlet' or 'triplet'."
                .format(pairing_type_or_sign))
    else:
        sign = float(pairing_type_or_sign)
    return 0.5 * (gap_w + sign * _reverse_kw_and_orbital(gap_w))


def _parity_leakage(A, gap_shape, pairing_type, n_probe=None, seed=0):
    """Max fraction of ``A x`` that lands in the OPPOSITE combined-parity
    sector.

    Zero (to numerical precision) iff the kernel commutes with the combined
    parity ``P``, i.e. iff the direct-term pairing kernel is the physical
    kernel. Mirrors ``eliashberg.eigen._solve_iteration``'s centrosymmetry guard verbatim:
    for each of ``n_probe`` random vectors and each parity sign, project the
    probe into that sector, apply ``A``, and measure the norm fraction of the
    image that lands in the opposite sector (denominator
    ``||A xp|| + 1e-300``). Uses the same probe count as the static path
    (``eliashberg.eigen._PARITY_GUARD_PROBES``).

    It is deliberately measured against the COMBINED parity and not against
    the narrower even-frequency channel sector: this number answers "is the
    direct-term kernel the physical kernel?", which is a statement about
    ``P``, and ``P`` is the one thing every kernel conserves. Whether the
    channel sector itself is preserved -- the condition for projecting the
    power iteration onto it -- is a separate question, measured by
    ``_channel_leakage``.
    """
    # pairing_type is unused by design: the guard probes BOTH parity sectors
    # (even and odd), exactly as eliashberg.eigen._solve_iteration does, so the leakage
    # measure is independent of the requested channel.
    from hwave.solver.eliashberg.eigen import _PARITY_GUARD_PROBES
    if n_probe is None:
        n_probe = _PARITY_GUARD_PROBES
    rng = np.random.default_rng(seed)
    leakage = 0.0
    for _ in range(n_probe):
        x = (rng.standard_normal(gap_shape)
             + 1j * rng.standard_normal(gap_shape))
        for sign in (1.0, -1.0):
            xp = _project_combined_parity_dynamic(x, sign)   # even (+)/odd (-)
            axp = A.matvec(xp.ravel()).reshape(gap_shape)
            denom = np.linalg.norm(axp) + 1.0e-300
            leakage = max(
                leakage,
                np.linalg.norm(_project_combined_parity_dynamic(axp, -sign))
                / denom)
    return leakage


def _channel_leakage(A, gap_shape, pairing_type, n_probe=None, seed=0):
    """Max fraction of ``A x`` that leaves the CHANNEL sector ``x`` lies in.

    Same probe construction as ``_parity_leakage``, but the probe is projected
    onto the requested channel's even-frequency sector and the measured
    quantity is the norm fraction of the image that is NOT in that sector --
    the other channel and both odd-frequency sectors alike, since all of them
    spoil the projection in the same way.

    Zero (to numerical precision) iff the channel sector is an invariant
    subspace of ``A``, which is exactly the condition under which projecting
    every power iterate onto it still yields an eigenpair of ``A``. It is a
    strictly stronger requirement than ``_parity_leakage``: a kernel can
    commute with the combined parity and still mix the two frequency parities
    inside each of its eigenspaces (a general multi-orbital kernel does).

    Returns ``None`` -- not ``0.0`` -- when the channel sector is EMPTY on this
    grid, so that "nothing to probe" cannot be read as "perfectly preserved".
    That happens for the triplet whenever every k is its own inverse (two
    points or fewer per periodic axis) and there is a single orbital: no
    odd-k function exists at all.
    """
    from hwave.solver.eliashberg.eigen import _PARITY_GUARD_PROBES
    if n_probe is None:
        n_probe = _PARITY_GUARD_PROBES
    rng = np.random.default_rng(seed)
    leakage = None
    for _ in range(n_probe):
        x = (rng.standard_normal(gap_shape)
             + 1j * rng.standard_normal(gap_shape))
        xp = _project_parity_dynamic(x, pairing_type)
        if np.linalg.norm(xp) == 0.0:
            continue                     # empty sector: nothing to probe
        axp = A.matvec(xp.ravel()).reshape(gap_shape)
        denom = np.linalg.norm(axp) + 1.0e-300
        out_of_sector = axp - _project_parity_dynamic(axp, pairing_type)
        this = np.linalg.norm(out_of_sector) / denom
        leakage = this if leakage is None else max(leakage, this)
    return leakage


def _project_seed_dynamic(phi0, pairing_type):
    """Project the seed gap onto the channel sector (no renormalization).

    Mirrors the static guard in ``eliashberg.eigen._solve_iteration``: if the seed has no
    component in the requested parity sector, raise instead of silently
    iterating from a (near-)zero vector (which would return a bogus
    ``lambda~0`` non-converged result). Like the static path, the projected
    seed is returned as-is (the power iteration normalizes each iterate, so the
    initial scale does not affect the converged eigenpair).
    """
    proj = _project_parity_dynamic(phi0, pairing_type)
    if np.linalg.norm(proj) < 1.0e-12 * (np.linalg.norm(phi0) + 1.0e-300):
        raise ValueError(
            "Initial gap has no component in the '{}' channel sector (even k "
            "and even frequency for singlet, odd k and even frequency for "
            "triplet); choose an init_gap of the matching k parity, and note "
            "that a purely odd-frequency seed belongs to neither channel."
            .format(pairing_type))
    return proj


def _project_seed_combined_dynamic(phi0, pairing_type):
    """``_project_seed_dynamic`` for the combined-parity fallback sector."""
    proj = _project_combined_parity_dynamic(phi0, pairing_type)
    if np.linalg.norm(proj) < 1.0e-12 * (np.linalg.norm(phi0) + 1.0e-300):
        raise ValueError(
            "Initial gap has no component in the '{}' combined-parity sector "
            "(Delta_ab(k, iw) = {} Delta_ba(-k, -iw)); choose an init_gap of "
            "the matching parity.".format(
                pairing_type,
                "+" if _CHANNEL_PARITY_SIGN[pairing_type] > 0 else "-"))
    return proj


def _reorder_eigenpairs_by_parity_dynamic(vals, vecs, gap_shape, pairing_type,
                                           *, ir_axis=None, nmat=None,
                                           null_operator=False):
    """Put channel-dominated eigenpairs first, preserving solver order.

    The first match in a largest-real listing is the channel leader. A
    short listing with no match cannot certify one, even if some states
    have the right combined parity (issue #404). ``null_operator``: the
    kernel is exactly zero, so more eigenvalues would not help and the
    caller reports the missing match itself.
    """
    def matches(i):
        gap = vecs[:, i].reshape(gap_shape)
        if ir_axis is not None:
            # The sampled IR nodes are nonuniform. Classify on the same
            # grid as the archived gap_sector_weights, one state at a time.
            gap = ir_axis.nodes_to_uniform_with_constant(gap, nmat)
        return _is_parity_dynamic(gap, pairing_type)

    match = np.array([matches(i) for i in range(len(vals))], dtype=bool)
    if not np.any(match):
        if not null_operator:
            logger.warning(
                "No dynamic eigenpair passed the requested '%s' channel "
                "match. Increase num_eigenvalues or check pairing_type.",
                pairing_type)
        return vals, vecs, match, "none"
    idx = np.concatenate([np.flatnonzero(match), np.flatnonzero(~match)])
    return vals[idx], vecs[:, idx], match[idx], "channel"


#: relative tolerance at which two eigenvalues are one conjugate pair: the
#: round-off of an exact solve
_CONJUGATE_PAIR_RTOL = 1e-12
#: looser level, a few times the residual of an iterative solve (tol = 1e-9):
#: a pair that matches only here is reported but not reordered
_CONJUGATE_PAIR_LOOSE_RTOL = 1e-8


def _leading_conjugate_pair(vals, match, rtol=_CONJUGATE_PAIR_RTOL):
    """Are the first two channel matches an isolated conjugate pair (#293)?

    The matches come first, ordered by decreasing real part. The tolerance
    is relative to the modulus of the pair, the scale of its round-off, and
    does not depend on the rest of the spectrum. Leave nearly real modes and
    ties involving a third channel state in solver order.
    """
    if match is None or len(match) < 2 or not (match[0] and match[1]):
        return False
    a, b = vals[:2]
    scale = max(abs(a), abs(b))
    if not np.isfinite(scale) or min(abs(a.imag), abs(b.imag)) <= 1e-8 * scale:
        return False
    return (abs(a.real - b.real) <= rtol * scale
            and abs(a.imag + b.imag) <= rtol * scale
            and (len(match) == 2 or not match[2] or b.real - vals[2].real > rtol * scale))


def _channel_projection_is_valid(channel_leakage, parity_leakage_tol):
    """Whether the channel's even-frequency sector may be projected onto.

    The same gate the projected power iteration uses: the sector must exist on
    this grid (``channel_leakage`` is not ``None``) and the kernel must commute
    with the channel projector within tolerance, so that restricting the
    eigenproblem to the sector still yields eigenpairs of the kernel.
    """
    return channel_leakage is not None and channel_leakage <= parity_leakage_tol


def _channel_sector_basis(gap_shape, pairing_type):
    """Orthonormal coordinates of the channel's even-frequency sector.

    The momentum/orbital flip ``Pk`` (``_reverse_k_and_orbital_dynamic``)
    and the frequency flip ``Pw`` (``_reverse_w_dynamic``) are commuting
    involutions of the flat gap index, so the index set splits into orbits
    ``{i, Pk i, Pw i, Pk Pw i}`` of one, two or four elements. On each orbit
    the channel projector ``P`` (``_project_parity_dynamic``) has rank at most
    one: ``P e_g`` is ``+-P e_r`` for every ``g`` of the orbit of ``r``. One
    coordinate per orbit, ``q_r = P e_r / ||P e_r||`` with ``r`` the smallest
    index of the orbit, therefore gives an orthonormal basis of the sector
    (distinct orbits have disjoint supports); orbits that ``P`` annihilates
    (a self-paired index of the wrong sign, e.g. ``k = -k`` for the triplet)
    carry no coordinate. With ``Q = [q_r]``: ``Q^H Q = I`` and ``Q Q^H = P``.

    The sector has about a quarter of the full dimension; the static analogue
    is ``eliashberg.eigen._parity_sector_basis``.

    Returns
    -------
    to_full, to_reduced, dim
        ``to_full(c) = Q c`` (flat, full size), ``to_reduced(v) = Q^H v``,
        and the sector dimension (0 when the sector is empty on this grid).
        Q is real and stored as one signed coefficient and one column index
        per flat entry, so both maps are a single gather or scatter (no
        projector application per call).
    """
    n = int(np.prod(gap_shape))
    flat = np.arange(n)
    idx = flat.reshape(gap_shape)
    pk = np.ascontiguousarray(_reverse_k_and_orbital_dynamic(idx)).ravel()
    pw = np.ascontiguousarray(_reverse_w_dynamic(idx)).ravel()
    rep_of = np.minimum(np.minimum(flat, pk), np.minimum(pw, pk[pw]))
    reps = np.unique(rep_of)

    # P applied to the sum of the representatives' unit vectors: the orbits
    # are disjoint, so entry j of the result is entry j of P e_r for the
    # representative r of j's orbit, and the squared norm of each P e_r is
    # the sum over its own orbit
    e = np.zeros(n)
    e[reps] = 1.0
    pe = np.asarray(_project_parity_dynamic(e.reshape(gap_shape),
                                            pairing_type)).ravel()
    norm2 = np.zeros(n)
    np.add.at(norm2, rep_of, pe ** 2)
    weight = np.sqrt(norm2[reps])
    keep = weight > 1.0e-12          # the weights are 0 or >= 1/2 exactly
    reps, weight = reps[keep], weight[keep]
    dim = int(reps.size)

    # Q as a signed gather/scatter: entry j of the column of j's orbit is
    # coef[j] = (P e_r)[j] / ||P e_r||, and slot[j] is that column's index.
    # Entries of dropped orbits get coef 0 (P e_r vanishes there exactly).
    col_of_rep = np.full(n, -1, dtype=np.intp)
    col_of_rep[reps] = np.arange(dim, dtype=np.intp)
    slot = col_of_rep[rep_of]
    inside = slot >= 0
    coef = np.zeros(n)
    coef[inside] = pe[inside] / weight[slot[inside]]
    slot[~inside] = 0
    if dim == 0:
        coef[:] = 0.0

    def to_full(c):
        c = np.asarray(c).ravel()
        if dim == 0:
            return np.zeros(n, dtype=complex)
        return coef * c[slot]

    def to_reduced(v):
        v = np.asarray(v).ravel()
        if dim == 0:
            return np.zeros(0, dtype=complex)
        return (np.bincount(slot, weights=coef * v.real, minlength=dim)
                + 1j * np.bincount(slot, weights=coef * v.imag,
                                   minlength=dim))

    return to_full, to_reduced, dim


def _solve_channel_projected(matvec, vec_size, gap_shape, pairing_type,
                             num_eigenvalues, spectral_shift=None,
                             start_vec=None):
    """Largest-real eigenpair of the kernel restricted to the channel sector.

    Issue #202: a plain ``which='LM'`` ARPACK set asks for the eigenvalues of
    largest MAGNITUDE, so on a kernel that CONSERVES the channel's
    even-frequency sector the channel's (small, positive) Tc eigenvalue can be
    masked by larger-real opposite-sector modes and fall beyond the requested
    ``num_eigenvalues`` -- making the reported value depend on that count. When
    the sector is a valid invariant subspace (see
    ``_channel_projection_is_valid``) the kernel is instead solved on that
    sector alone, whose spectrum is exactly the channel's, and the largest
    real part is selected -- which is ``num_eigenvalues``-independent.

    The solve runs in the sector's own orthonormal coordinates
    (``_channel_sector_basis``, issue #318): the reduced operator
    ``Q^H K Q`` has about a quarter of the full dimension and no complement,
    so nothing outside the channel can win the selection and a repulsive
    channel reports its least repulsive eigenvalue. It goes through the shared
    driver ``eliashberg.eigen._solve_leading`` (plain Arnoldi; the user's
    ``spectral_shift`` when one is set), so the reporting contract is the one
    of every other Eliashberg solve: a which='LM' set that cannot contain the
    largest real part is re-solved for it, a failed ARPACK solve falls back to
    a dense diagonalization of the reduced operator up to
    ``eliashberg.eigen._DENSE_FALLBACK_MAX``, and otherwise reports NaN with the selection
    ``"not-converged"``.

    The listing (``info["eigenvalues"]``) is therefore the
    ``num_eigenvalues`` largest-MAGNITUDE eigenvalues of the sector, ordered
    by real part, as on the static sector solve -- or its largest-real set
    when a ``spectral_shift`` is given or the driver re-solved for the largest
    real part. Before issue #318 it was always the largest-real set.

    ``matvec`` applies the kernel to a flat full-size vector of length
    ``vec_size``.

    ``start_vec`` (flat, full size, optional) is an eigenvector-continuation
    seed (issue #392): its part in the sector is the ARPACK start vector of
    the sector solve, and nothing else -- it does not change which
    eigenvalue is selected. A seed with no sector part (below ``1e-8`` of its
    norm) starts the solve from the generic vector, as an unseeded one.

    Returns the same ``(eigenvalue, eigenvector, info)`` triple as
    ``eliashberg.eigen._solve_leading``, with the eigenvectors (``info["eigenvectors"]``,
    columns) lifted back to the full flat gap space, so the caller reorders and
    gauge-fixes it exactly as the unprojected result.
    """
    from hwave.solver.eliashberg.eigen import _solve_leading
    from scipy.sparse.linalg import LinearOperator

    to_full, to_reduced, dim = _channel_sector_basis(gap_shape, pairing_type)
    if dim == 0:
        # unreachable behind _channel_projection_is_valid, which requires a
        # nonempty sector
        raise ValueError(
            "the '{}' channel sector is empty on this grid".format(
                pairing_type))

    def reduced_matvec(c):
        return to_reduced(np.asarray(matvec(to_full(c))).ravel())

    def make_reduced():
        return (LinearOperator((dim, dim), matvec=reduced_matvec,
                               dtype=complex), dim)

    logger.info("projected channel solve on the '%s' sector coordinates "
                "(dimension %d of %d)", pairing_type, dim, vec_size)
    start_red = None
    if start_vec is not None:
        s_full = np.asarray(start_vec).ravel()
        s_norm = float(np.linalg.norm(s_full))
        if s_norm > 0.0 and np.isfinite(s_norm):
            c = to_reduced(s_full)
            if float(np.linalg.norm(c)) > 1.0e-8 * s_norm:
                start_red = c
            else:
                logger.info("the continuation seed has no part in the '%s' "
                            "channel sector; the sector solve starts "
                            "unseeded", pairing_type)
    # warn_negative_leading=False: the shared driver certifies the largest
    # real part itself (the LM bound and its re-solve), and in a sector a
    # negative leader is the channel's own (repulsive) answer
    eigenvalue, cvec, info = _solve_leading(
        make_reduced, dim, "arnoldi", num_eigenvalues=num_eigenvalues,
        spectral_shift=spectral_shift, seed_vec=None,
        warn_negative_leading=False, start_vec=start_red)
    cvecs = info.get("eigenvectors")
    if cvecs is not None:
        cvecs = np.asarray(cvecs)
        if cvecs.ndim == 1:
            cvecs = cvecs[:, None]
        info["eigenvectors"] = np.column_stack(
            [to_full(cvecs[:, j]) for j in range(cvecs.shape[1])])
    return eigenvalue, to_full(cvec), info


def _projected_listing_note(info, n_rows, pairing_type, spectral_shift):
    """The ``eigenvalue.dat`` comment line naming the eigenvalue set the
    projected channel solve listed (``info`` from
    ``_solve_channel_projected``), or None when there is no listing.

    The plain solve lists the sector's largest-MAGNITUDE set (which='LM');
    with a user ``spectral_shift``, after the shared driver's re-solve, or
    from a dense diagonalization, the rows are the sector's largest REAL
    parts instead. The reported leader is the largest real part either
    way."""
    if not n_rows:
        return None
    selection = info.get("selection")
    head = "eigenvalue listing: the {} ".format(n_rows)
    sector = "eigenvalues of the '{}' channel sector".format(pairing_type)
    if selection == "LM":
        return (head + "largest-magnitude " + sector + " (which='LM'), "
                "ordered by real part; their largest real part is at least "
                "their smallest magnitude, so it is the sector's largest real "
                "part")
    if selection == "LR":
        return (head + "largest-real-part " + sector + " (spectral_shift = "
                "{} applied)".format(spectral_shift))
    if selection == "LR_retry":
        return (head + "largest-real-part " + sector + ", re-solved with "
                "spectral_shift='auto': the which='LM' set could not contain "
                "the largest real part (largest Re(lambda) found = {:.4g} < "
                "smallest |lambda| found = {:.4g})".format(
                    info.get("lm_max_real", float("nan")),
                    info.get("lm_min_abs", float("nan"))))
    if selection == "dense-LR":
        return (head + "largest-real-part " + sector + " (dense "
                "diagonalization of the sector)")
    if selection == "null-operator":
        return ("eigenvalue listing: the kernel is exactly zero on the '{}' "
                "channel sector: every eigenvalue is 0; the {} rows are 0 with "
                "orthonormal placeholder vectors".format(pairing_type, n_rows))
    return None


#: Host workspace of one application of the dynamic kernel, in gap vectors
#: (``eliashberg_kernel_dynamic``): F, its (r, tau) form, the product, the
#: product's spatial FFT and the two buffers of the tau -> fermion transform.
_KERNEL_WORK_VECS = 6
#: The probe of the channel's frequency parity (``_channel_leakage``): the
#: random complex vector and its two real parts, its projection, the kernel
#: image and its out-of-sector part, on top of the kernel workspace.
_PROBE_EXTRA_VECS = 5
#: The power iteration (``solver_mode = "iteration"``): iterate, image,
#: previous iterate, the shifted image and the projected copies, on top of
#: the kernel workspace.
_ITERATION_EXTRA_VECS = 7
#: Workspace of the inner linear solver of the shift-invert methods, in
#: vectors of the operator, including the solver's own operator output (scipy
#: defaults: GMRES restart = 20 keeps 21 Krylov vectors; LGMRES inner_m = 30
#: plus outer_k = 3 augmentation pairs; BiCGSTAB a fixed set of 8; the same
#: on scipy 1.15.3 and 1.17.1).
_LINEAR_SOLVER_VECS = {"gmres": 26, "lgmres": 80, "bicgstab": 8}
#: ``_ir_compress`` fits at most this many bytes of the uniform input at once.
_IR_COMPRESS_CHUNK = 1 << 28
#: Allowance of every stage for the k grids, the interaction tables and
#: interpreter objects.
_SMALL_ALLOWANCE = 1 << 20


def _arpack_extraction_copies_basis():
    """Whether ``scipy.sparse.linalg.eigs`` holds a second Krylov basis while
    it extracts the Ritz vectors: scipy releases before 1.17 (the Fortran
    ARPACK wrapper; measured on 1.15.3 and 1.16.3, ``2 ncv + 5`` vectors) do,
    1.17 and later (measured on 1.17.1, ``ncv + m + 5``) do not. An
    unreadable version counts as the larger."""
    import scipy
    try:
        major, minor = (int(x) for x in str(scipy.__version__).split(".")[:2])
    except ValueError:
        return True
    return (major, minor) < (1, 17)


def _arpack_vecs(m, n, work):
    """Vectors ARPACK (``scipy.sparse.linalg.eigs``) holds for ``k = m`` on an
    operator of dimension ``n`` whose application needs ``work`` vectors:
    the Krylov basis ``ncv = min(n, max(2m + 1, 20))`` (scipy's default),
    ``workd`` (3), the residual (1) and the operator's input (1) while the
    operator runs; during the extraction the basis, the ``m`` Ritz vectors
    and 5 work vectors (``ncv + m + 5``), or with a scipy before 1.17 a
    second basis (``2 ncv + 5``, :func:`_arpack_extraction_copies_basis`)."""
    ncv = min(n, max(2 * m + 1, 20))
    extract = 2 * ncv + 5 if _arpack_extraction_copies_basis() else ncv + m + 5
    return max(ncv + 5 + work, extract)


def _sector_dimension_bounds(norb, Nk, m):
    """``(lowest, highest)`` dimension of the channel's even-frequency sector
    (``_channel_sector_basis``) over the k grids with ``Nk`` points, for
    ``m`` symmetric fermionic frequencies (none of them zero).

    The dimension is the trace of the projector, ``(n +- f) / 4`` for the
    singlet / triplet, with ``f = norb N_0 m`` the entries the momentum and
    orbital flip leaves in place and ``N_0 <= min(Nk, 8)`` the number of
    ``k = -k`` points. The guard knows ``Nk`` but not the grid."""
    n = norb ** 2 * Nk * m
    f = norb * min(Nk, 8) * m
    return (n - f) // 4, (n + f + 3) // 4


def eigen_work_vectors(n, eli_param=None, ir_work=None, sector_dims=None):
    """Gap vectors the eigen solve of the dynamic driver
    (``run_leading_eigenproblem``) holds besides the vertex and the pair
    bubble, as an upper bound over the paths the settings allow (which path
    runs -- the channel-projected solve, the largest-real-part re-solve, the
    dense fallback -- is decided inside the solve). With ``W`` the kernel
    workspace, ``k = min(num_eigenvalues, n - 2)``, ``kp = min(6, n - 2)``
    (the spectral-radius probe of ``spectral_shift = "auto"``) and
    ``A(m) = _arpack_vecs(m, n, W)``:

    * ``"iteration"``: ``W + max(probe 5, iteration 7)``;
    * arnoldi (``"eigenvalue"`` / ``"both"``): ``max(W + 5, 1 + A(k),
      k + 1 + A(kp), k + 1 + A(k), 2k + 2)`` -- the parity probe, the
      ``which='LM'`` solve with its start vector, the re-solve for the
      largest real part (which keeps the first ``k`` vectors and runs the
      probe, then the ``which='LR'`` solve), and the parity reordering;
    * shift-invert (seeded, or a conservative bound on the unseeded
      Arnoldi LR solve without a retained target listing):
      ``max(1 + A(kp), 1 + A'(k))`` with ``A'`` the ARPACK term
      of the inverted operator, whose application holds ``S - 1 + W + 2``
      vectors (``S`` the inner solver's workspace, ``_LINEAR_SOLVER_VECS``,
      and the two vectors of the shifted operator);

    plus the dense fallback of a failed ARPACK solve, ``4 n`` vectors, for
    ``n <= _DENSE_FALLBACK_MAX``. The channel-projected solve falls back at
    its own, about four times smaller dimension ``dim``: with ``sector_dims``
    (:func:`_sector_dimension_bounds`) ``4 dim**2 / n`` vectors are counted
    as well when ``dim`` can be ``<= _DENSE_FALLBACK_MAX``. A seeded
    shift-invert solve is never projected. The start gap (and the seed, when
    set) is counted by the caller.
    """
    from hwave.solver.eliashberg.static import DEFAULT_SOLVER_MODE
    from hwave.solver.eliashberg.eigen import _DENSE_FALLBACK_MAX
    eli_param = eli_param or {}
    W = _KERNEL_WORK_VECS if ir_work is None else ir_work
    n = max(int(n), 3)
    if eli_param.get("solver_mode", DEFAULT_SOLVER_MODE) == "iteration":
        return W + max(_PROBE_EXTRA_VECS, _ITERATION_EXTRA_VECS)
    k = max(1, min(int(eli_param.get("num_eigenvalues", 10)), n - 2))
    kp = max(1, min(6, n - 2))
    method = str(eli_param.get("eigenvalue_method", "arnoldi"))
    if method.startswith("shift-invert"):
        solver = _LINEAR_SOLVER_VECS.get(method.replace("shift-invert-", ""),
                                         max(_LINEAR_SOLVER_VECS.values()))
        # the ARPACK solve of the inverted operator: its basis while the
        # inner solver runs, or its extraction (the operator is not running)
        vecs = max(1 + _arpack_vecs(kp, n, W),
                   1 + _arpack_vecs(k, n, (solver - 1) + W + 2))
    else:
        vecs = max(W + _PROBE_EXTRA_VECS, 1 + _arpack_vecs(k, n, W),
                   k + 1 + _arpack_vecs(kp, n, W), k + 1 + _arpack_vecs(k, n, W),
                   2 * k + 2)
    if n <= _DENSE_FALLBACK_MAX:
        vecs = max(vecs, 4 * n)
    projected = not (method.startswith("shift-invert")
                     and eli_param.get("seed_eigenvector"))
    if projected and sector_dims is not None:
        lowest, highest = sector_dims
        if lowest <= _DENSE_FALLBACK_MAX:
            dim = min(highest, _DENSE_FALLBACK_MAX)
            vecs = max(vecs, -(-4 * dim ** 2 // n))
    return vecs


def _listed_eigenvectors(n, eli_param):
    """Eigenvectors an eigenvalue solve on dimension ``n`` returns (0 for the
    power iteration)."""
    from hwave.solver.eliashberg.static import DEFAULT_SOLVER_MODE
    if eli_param.get("solver_mode", DEFAULT_SOLVER_MODE) == "iteration":
        return 0
    return max(1, min(int(eli_param.get("num_eigenvalues", 10)), max(n, 3) - 2))


def dynamic_memory_stages(norb, Nk, nmat, eli_param=None, raw_nd=None,
                          ir_nodes=None, config_nmat=None, ir_file_nodes=None,
                          compact=False, keep_compact=False):
    """Host bytes resident at the peak of each stage of the on-site dynamic
    solve (:func:`solve_dynamic`). With ``T(m) = 16 norb^4 Nk m`` (one complex
    four-leg tensor on ``m`` frequencies) and ``g(m) = 16 norb^2 Nk m`` (one
    gap vector or one Green function), ``nmat`` the frequency count stored in
    the archives:

    * ``load``: ``2 T + g + 2 R`` -- the expanded chi_s and chi_c, G, and the
      two raw archives as read, ``R = 16 raw_nd^2 Nk nmat`` with ``raw_nd``
      the last axis of the stored chi (``2 norb`` for a reduced-FLEX archive;
      ``norb`` for the six-axis layout of a general archive, whose expansion
      is a view, so ``2 R = 2 g`` over-counts it slightly). A ``compact``
      pair-space archive (``raw_nd = |P|``) is embedded one channel after the
      other, and one orbital-pair axis after the other: ``2 T + M + R`` with
      ``M = 16 norb^2 |P| Nk nmat`` -- the embedded chi_s, and for chi_c the
      block as read, its half-embedded form ``M`` and the embedded target. G
      is read after that, when only ``2 T`` is left, and its two copies are
      not larger than ``M + R`` (for one spin block);
    * uniform grid (``m = nmat``): ``vertex`` ``3 T + g`` (chi_s, chi_c, the
      vertex, G), ``pair bubble`` ``2 T + 2 g`` (the vertex, G, its
      reversal, G2), ``transform`` ``5 T + g`` (the vertex, G2, three
      transform buffers, the start gap), ``eigen solve``
      ``2 T + g (1 + s + E)`` (the transformed vertex, G2, the start gap,
      the seed ``s`` (1 with ``seed_eigenvector``), and
      :func:`eigen_work_vectors` ``E``);
    * IR basis (``ir_nodes = (n_B, n_F, n_tau)`` of the run's axes, ``c =
      config_nmat``, the uniform output grid, default ``nmat``):

      - uniform archives: ``compress`` ``3 T + g + 1.25 min(T, chunk) +
        T(n_B)`` (the uniform chi_s, chi_c and G, the contiguous copy of the
        channel being fitted, the fit's chunk buffers and the nodes);
      - IR-native archives (``ir_file_nodes = (f_B, f_F)``, the stored node
        counts, ``nmat = max(f_B, f_F)``): ``refit`` ``5 T(f_B) + g(f_F) +
        2 T(n_B)`` (the three loaded archives, the evaluation on the file
        nodes, its residual and absolute value, the coefficients and the run
        nodes);
      - then ``vertex`` ``3 T(n_B) + g(n_F)``, ``pair bubble`` ``T(n_B) +
        T(n_F) + 2 g(n_F)``, ``transform`` ``2 T(n_B) + T(n_F) + 3 T(n_tau)
        + g(n_F)``, ``eigen solve`` ``T(n_tau) + T(n_F) + g(n_F) (1 + s +
        E)`` with the IR kernel's workspace;
      - ``seed`` (with ``seed_eigenvector``): the uniform seed and its fit,
        ``2.25 g(c)``, next to the vertex, G2 and the start gap;
      - ``output``: the gap densified to the ``c`` uniform frequencies, its
        gauge-fixed copy and the four sector reflections of
        :func:`gap_sector_weights`, ``6 g(c)``, next to the vertex in
        (r, tau), G2 and two node gaps, plus the ``2 k`` node vectors
        (``k = num_eigenvalues``) of an eigenvalue solve, as returned and
        reordered. The same formula covers the reordering, which densifies
        one eigenvector at a time while only the ``k`` returned ones exist;
      - the uniform-grid matrices the axes cache (``ir_nodes`` may carry the
        basis sizes ``L_B, L_F`` as its 4th and 5th entries): bosonic
        ``16 c (4 L_B + 1)`` and fermionic ``32 c L_F``, plus ``4.5 x 16 c
        L_B`` (bosonic) or ``3 x 16 c L_F`` (fermionic) while a pair is built.
        With uniform archives the fit builds both, so the compress stage
        carries both and the larger build, and every later stage both; with
        IR-native archives the seed builds the fermionic pair (after the pair
        bubble, so the transform, eigen-solve and output stages of a seeded
        run carry it), or the output does before its densified gap exists.

    Every stage adds ``4 T(1)`` (the S and C matrices and the two static
    slices) and 1 MiB (k grids, tables, interpreter objects).

    With both ``compact`` and ``keep_compact`` (#424), only the initial
    ``interaction`` stage builds full S/C matrices. It counts their support
    check and restriction before the archive load. Thereafter
    ``T(m) = 16 |P|^2 Nk m`` for chi and V, including static slices, IR
    fits and transforms. The load is two such archives and two copies of G.
    The vertex stage allows four additional single-frequency slices for
    the per-frequency products. Keeping static chi in an IR fit adds two
    constant slices and space for the instantaneous vertex.
    The pair bubble stays factorised as G and its reversal, ``2 g(n_F)``,
    replacing the four-leg G2 in every later stage. The eigen solve allows
    another tile of V for the contraction. The gap, seeds, Krylov
    vectors and output still span all ``norb^2`` pairs. Without
    ``keep_compact`` a compact archive is embedded as described above.

    ``raw_nd`` ``None`` (not known) assumes the reduced-FLEX layout ``2 norb``,
    and every pair, ``norb^2``, for a ``compact`` archive.
    Returns a dict of stage name -> bytes."""
    eli_param = eli_param or {}
    nd2 = norb ** 2
    if raw_nd is None:
        raw = nd2 if compact else 2 * norb
    else:
        raw = int(raw_nd)
    retained = compact and keep_compact
    pairs = raw if retained else nd2

    def T(m):
        return 16 * pairs * pairs * Nk * m

    def g(m):
        return 16 * nd2 * Nk * m

    def bubble(m):
        return 2 * g(m) if retained else T(m)

    def kernel_vertex(m):
        # The gather used by _contract_pair_vertex takes one tile, at
        # least one row. The diagonal-only path needs no gather.
        if not retained or pairs == norb:
            return T(m)
        return T(m) + min(T(m), 16 * max(_PAIR_VERTEX_TILE, nd2))

    R = 16 * raw * raw * Nk * nmat
    seed = 1 if eli_param.get("seed_eigenvector") else 0
    if retained:
        # The two chi arrays need only axis views; G is copied into the
        # kernel's layout while the original single spin block is live.
        fB, fF = ir_file_nodes if ir_file_nodes is not None else (nmat, nmat)
        stages = {"load": 2 * T(fB) + 2 * g(fF)}
    elif compact:
        stages = {"load": 2 * T(nmat) + 16 * nd2 * raw * Nk * nmat + R}
    else:
        stages = {"load": 2 * T(nmat) + g(nmat) + 2 * R}
    # The dense bubble is built alongside both Green functions. In the
    # factorised path the Green functions themselves are the bubble.
    green_copies = 0 if retained else 2
    start_vectors = 1 + seed if retained else 1
    if ir_nodes is None:
        m = nmat
        E = eigen_work_vectors(nd2 * Nk * m, eli_param,
                               sector_dims=_sector_dimension_bounds(norb, Nk, m))
        stages.update({
            "vertex": 3 * T(m) + g(m),
            "pair bubble": T(m) + bubble(m) + green_copies * g(m),
            "transform": 4 * T(m) + bubble(m) + start_vectors * g(m),
            "eigen solve": kernel_vertex(m) + bubble(m) + g(m) * (1 + seed + E),
        })
    else:
        nB, nF, nt = (int(x) for x in ir_nodes[:3])
        # the basis sizes (default: the node counts, which are L or L + 1)
        LB, LF = ((int(ir_nodes[3]), int(ir_nodes[4])) if len(ir_nodes) >= 5
                  else (nB, nF))
        c = int(config_nmat) if config_nmat is not None else nmat
        # Uniform-grid matrices the IR axes cache (IRAxis.uniform_matrices,
        # complex, kept with the axes for the rest of the solve): the bosonic
        # fit with the constant column and its evaluation, 16 c (2 L_B + 1),
        # and the plain bosonic pair of the fit's residual check, 32 c L_B
        # (both built by the fit of uniform archives); the fermionic pair,
        # 32 c L_F, built by the fit of G, of a seed or by the densified
        # output. Building a pair holds more for its guarded pseudo-inverse:
        # up to 4.5 x 16 c L_B for the bosonic fit with the constant column,
        # 3 x 16 c L_F for a fermionic pair (measured, tracemalloc).
        mat_B = 16 * c * (4 * LB + 1)
        mat_F = 32 * c * LF
        # the densified gap's own matrix (nodes_to_uniform_with_constant)
        mat_gap = 16 * c * nF
        build_F = 3 * 16 * c * LF
        build = max(int(4.5 * 16 * c * LB), build_F)
        if ir_file_nodes is None:       # uniform archives are fitted first
            stages["compress"] = (3 * T(nmat) + g(nmat)
                                  + int(1.25 * min(T(nmat), _IR_COMPRESS_CHUNK))
                                  + T(nB) + mat_B + mat_F + build)
            resident = mat_B + mat_F    # from the fit on, to the end
            seed_mats = 0
            out_extra = 6 * g(c) + mat_gap
            late = 0
        else:                           # stored nodes refit onto the run's
            fB, fF = (int(x) for x in ir_file_nodes)
            stages["refit"] = 5 * T(fB) + g(fF) + 2 * T(nB)
            if retained:
                # With only the diagonal pairs, one chi slice is as
                # small as one G slice. The larger axis may now be G's,
                # or the first channel already refitted to more nodes.
                stages["refit"] = max(
                    stages["refit"] + max(0, T(nB) - T(fB)),
                    2 * T(nB) + 4 * g(fF) + 2 * g(nF))
            resident = 0
            # the seed's fit (after the pair bubble) or the output builds the
            # fermionic pair; the output builds it before the densified gap
            # exists, and a seeded run holds it from the seed on
            seed_mats = mat_F + build_F
            out_extra = 6 * g(c) + mat_gap
            if not seed:
                out_extra = max(out_extra, build_F)
            out_extra += mat_F
            late = mat_F if seed else 0
        # the IR kernel runs on n_tau points: its workspace in n_F vectors
        W = int(np.ceil(_KERNEL_WORK_VECS * nt / max(nF, 1))) + 2
        n_ir = nd2 * Nk * nF
        E = eigen_work_vectors(n_ir, eli_param, ir_work=W,
                               sector_dims=_sector_dimension_bounds(norb, Nk, nF))
        listed = 2 * _listed_eigenvectors(n_ir, eli_param)
        stages.update({
            "vertex": 3 * T(nB) + g(nF) + resident,
            "pair bubble": T(nB) + bubble(nF) + green_copies * g(nF) + resident,
            "transform": (2 * T(nB) + bubble(nF) + 3 * T(nt)
                          + start_vectors * g(nF) + resident + late),
            "eigen solve": (kernel_vertex(nt) + bubble(nF)
                            + g(nF) * (1 + seed + E) + resident + late),
            "output": (T(nt) + bubble(nF) + g(nF) * (2 + listed) + out_extra
                       + resident),
        })
        if seed:
            stages["seed"] = (T(nB) + bubble(nF) + g(nF) + int(2.25 * g(c))
                              + resident + seed_mats)
    # Every stage also holds small arrays: the S and C matrices and the two
    # static slices of the pole check (4 T(1)), plus 1 MiB for the k grids,
    # the interaction tables and interpreter objects
    small = 4 * T(1) + _SMALL_ALLOWANCE
    peaks = {}
    if retained:
        # The pole slices have been released. Besides S/C, allow six
        # slices for v0, S.chi.S, C.chi.C and the linear combination.
        # They can set the peak on very short Matsubara grids.
        stages["vertex"] += 4 * T(1)
        if (ir_nodes is not None and ir_file_nodes is None
                and _ir_keep_static_requested(eli_param)):
            for stage in ("compress", "vertex", "transform", "eigen solve", "output"):
                # Two retained constants, then also the zero buffer and
                # the flat vertex alongside V_inst and its transform.
                stages[stage] += (2 if stage in ("compress", "vertex") else 4) * T(1)

        # Only one frequency-independent pair of full S/C matrices is
        # live. The build, the support check and the two successive
        # gathers of pair_space.restrict do not overlap one another.
        full = 16 * nd2 ** 2 * Nk
        half = 16 * nd2 * pairs * Nk
        indices = 64 * nd2 ** 2  # orbital index grids, flat indices, masks
        outside = (full - half) * 17 // 16  # complex slice and boolean mask
        gather = half + 2 * T(1)  # S restricted, C halfway and restricted
        interaction = 2 * full + max(indices, outside, gather)
        peaks["interaction"] = int(interaction + _SMALL_ALLOWANCE)
    peaks.update({k: int(v + small) for k, v in stages.items()})
    return peaks


def estimate_memory_bytes(norb, Nk, nmat, eli_param=None, raw_nd=None,
                          ir_nodes=None, config_nmat=None, ir_file_nodes=None,
                          compact=False, keep_compact=False):
    """Estimated host peak of the on-site dynamic solve: the largest stage of
    :func:`dynamic_memory_stages` (the arguments are documented there)."""
    return max(dynamic_memory_stages(
        norb, Nk, nmat, eli_param=eli_param, raw_nd=raw_nd, ir_nodes=ir_nodes,
        config_nmat=config_nmat, ir_file_nodes=ir_file_nodes,
        compact=compact, keep_compact=keep_compact).values())


#: where the process's cgroup tree is mounted and where the kernel lists the
#: process's cgroups; module attributes so that tests can point them at a
#: fake tree
_CGROUP_ROOT = "/sys/fs/cgroup"
_PROC_SELF_CGROUP = "/proc/self/cgroup"
#: a cgroup limit at or above this many bytes means "no limit" (cgroup v1
#: writes 2**63 rounded down to the page size)
_CGROUP_UNLIMITED = 2 ** 60


def _node_available_bytes():
    """Memory available on the node now: ``psutil``, else ``MemAvailable``
    of ``/proc/meminfo``, else 8 GiB."""
    try:
        import psutil
        return int(psutil.virtual_memory().available)
    except Exception:
        try:
            with open("/proc/meminfo") as fh:
                for line in fh:
                    if line.startswith("MemAvailable:"):
                        return int(line.split()[1]) * 1024
        except Exception:
            pass
    return 8 * 2**30  # fallback: 8 GiB


def _read_cgroup_value(path):
    """The first token of a cgroup file: an int, ``None`` for "max" or a value
    that means no limit, and ``False`` when the file cannot be read."""
    try:
        with open(path) as fh:
            token = fh.read().split()[0]
    except (OSError, IndexError):
        return False
    if token == "max":
        return None
    try:
        value = int(token)
    except ValueError:
        return False
    return None if value >= _CGROUP_UNLIMITED else value


def _read_cgroup_stat(path, key):
    """One counter of a cgroup ``memory.stat`` file (0 when absent)."""
    try:
        with open(path) as fh:
            for line in fh:
                parts = line.split()
                if len(parts) == 2 and parts[0] == key:
                    return int(parts[1])
    except (OSError, ValueError):
        pass
    return 0


def _cgroup_available_bytes(root=None, proc_cgroup=None):
    """Memory this process may still allocate under its cgroup limit, or
    ``None`` when no limit applies or nothing can be read (e.g. macOS).

    A batch job (PBS, Slurm, ...) that confines memory with cgroups sets the
    limit on the job's cgroup, often an ancestor of the cgroup the process
    sits in, so every level from the process's cgroup up to the mount root is
    read and the tightest one wins. At each limited level the figure is the
    limit minus the usage, where the inactive page cache (reclaimable file
    data, e.g. the archives the FLEX step just wrote) is not counted as used:
    cgroup v2 ``memory.max - (memory.current - inactive_file)``, cgroup v1
    ``memory.limit_in_bytes - (memory.usage_in_bytes - total_inactive_file)``.
    When the path listed in ``/proc/self/cgroup`` does not exist under the
    mount (a container that sees only its own subtree), the mount root is the
    process's cgroup.

    Returns
    -------
    (int, str) or None
        The available bytes and the limit file that set them.
    """
    root = _CGROUP_ROOT if root is None else root
    proc_cgroup = _PROC_SELF_CGROUP if proc_cgroup is None else proc_cgroup
    try:
        with open(proc_cgroup) as fh:
            entries = [line.rstrip("\n").split(":", 2) for line in fh]
    except OSError:
        return None
    entries = [e for e in entries if len(e) == 3]
    v1 = [e[2] for e in entries if "memory" in e[1].split(",")]
    v2 = [e[2] for e in entries if e[0] == "0" and e[1] == ""]
    if v1:
        base, rel = os.path.join(root, "memory"), v1[0]
        files = ("memory.limit_in_bytes", "memory.usage_in_bytes", "total_inactive_file")
    elif v2:
        base, rel = root, v2[0]
        files = ("memory.max", "memory.current", "inactive_file")
    else:
        return None
    base = os.path.normpath(base)
    here = os.path.normpath(os.path.join(base, rel.lstrip("/")))
    if not os.path.isdir(here) or os.path.commonpath([base, here]) != base:
        here = base
    best = None
    while True:
        limit = _read_cgroup_value(os.path.join(here, files[0]))
        if limit is not None and limit is not False:
            usage = _read_cgroup_value(os.path.join(here, files[1]))
            if usage is not False and usage is not None:
                inactive = _read_cgroup_stat(os.path.join(here, "memory.stat"), files[2])
                avail = max(0, limit - max(0, usage - inactive))
                if best is None or avail < best[0]:
                    best = (avail, os.path.join(here, files[0]))
        if here == base:
            break
        here = os.path.dirname(here)
    return best


#: the bound of the last available-memory line logged at INFO; repeated
#: queries with the same bound (the bond path asks per channel) log at DEBUG
_LAST_BOUND_LOGGED = [None]


def _available_memory():
    """The memory the guards may plan with now, and where that figure came
    from: the smaller of the node's available memory and the room left under
    the process's cgroup limit (:func:`_cgroup_available_bytes`). Logged at
    INFO with the bound that was used the first time that bound is used in
    the process, at DEBUG afterwards."""
    node = int(_node_available_bytes())
    cgroup = _cgroup_available_bytes()
    if cgroup is not None and cgroup[0] < node:
        source = "the cgroup limit {} minus its usage".format(cgroup[1])
        avail = int(cgroup[0])
        detail = "node available {:.2f} GiB".format(node / 2**30)
    else:
        source = "the node's available memory"
        avail = node
        detail = ("no cgroup memory limit found" if cgroup is None else
                  "cgroup room {:.2f} GiB under {}".format(cgroup[0] / 2**30, cgroup[1]))
    level = logging.DEBUG if _LAST_BOUND_LOGGED[0] == source else logging.INFO
    _LAST_BOUND_LOGGED[0] = source
    logger.log(level, "available memory %.2f GiB, bounded by %s (%s)",
               avail / 2**30, source, detail)
    return avail, source


def _available_ram_bytes():
    """Bytes of :func:`_available_memory` (the figure every host memory
    guard of the Eliashberg solvers multiplies by 0.8)."""
    return _available_memory()[0]


def _resident_flex_bytes():
    """Host bytes still held by FLEX solvers of this process (0 when the FLEX
    module was never imported)."""
    import sys
    flex = sys.modules.get("hwave.solver.flex")
    if flex is None:
        return 0
    return int(flex.resident_solver_bytes())


def log_per_case_memory(need, label):
    """One INFO line before a pairing step: the FLEX arrays still resident in
    this process, the step's estimated peak and their sum -- the figure to
    budget per run when several runs share a node (issue #393)."""
    resident = _resident_flex_bytes()
    logger.info("%s per-case memory: FLEX arrays still resident %.2f GiB + "
                "estimated Eliashberg peak %.2f GiB = sum %.2f GiB (the figure to "
                "budget per concurrent run; while FLEX itself runs, its own peak "
                "applies instead)", label, resident / 2**30, need / 2**30,
                (resident + need) / 2**30)
    return resident


def guard_limit(mem_limit_gb):
    """``(limit bytes, description)`` of a memory guard: the explicit
    ``[eliashberg] mem_limit_gb`` when set, else 80 % of
    :func:`_available_memory`."""
    if mem_limit_gb is not None:
        return float(mem_limit_gb) * 2**30, "[eliashberg] mem_limit_gb"
    avail, source = _available_memory()
    return 0.8 * avail, "80% of the memory available now ({})".format(source)


#: what to do when a memory guard refuses a run
GUARD_REMEDY = (
    "Reduce Nmat or the k grid; when several runs share one node or one job, "
    "run fewer of them at the same time (the guard sees only the memory free "
    "at this moment, not what the other runs will allocate later), or give "
    "each run its share with [eliashberg] mem_limit_gb (in GiB; 0 disables "
    "the guard).")


def check_memory(norb, Nk, nmat, mem_limit_gb=None, eli_param=None, raw_nd=None,
                 ir_nodes=None, config_nmat=None, ir_file_nodes=None,
                 compact=False, keep_compact=False):
    """Refuse a dynamic on-site run whose estimated host peak
    (:func:`estimate_memory_bytes`) exceeds ``[eliashberg] mem_limit_gb``
    (default: 80 % of :func:`_available_memory`; 0 disables the guard)."""
    stages = dynamic_memory_stages(norb, Nk, nmat, eli_param=eli_param,
                                   raw_nd=raw_nd, ir_nodes=ir_nodes,
                                   config_nmat=config_nmat,
                                   ir_file_nodes=ir_file_nodes,
                                   compact=compact, keep_compact=keep_compact)
    need = max(stages.values())
    logger.info("dynamic Eliashberg memory by stage (GiB): %s", ", ".join(
        "{} {:.2f}".format(k, v / 2**30) for k, v in stages.items()))
    log_per_case_memory(need, "dynamic Eliashberg")
    if mem_limit_gb == 0:
        logger.info("dynamic Eliashberg est. peak %.2f GiB (guard disabled)",
                    need / 2**30)
        return
    limit, where = guard_limit(mem_limit_gb)
    logger.info("dynamic Eliashberg est. peak %.2f GiB (limit %.2f GiB)",
                need / 2**30, limit / 2**30)
    if need > limit:
        raise MemoryError(
            "dynamic Eliashberg estimated peak {:.1f} GiB exceeds the limit "
            "{:.1f} GiB, {}. {}".format(need / 2**30, limit / 2**30, where,
                                        GUARD_REMEDY))


# NOTE: do NOT write a private chi loader here — path/name/convention/
# spin-orbital-expansion logic lives ONLY in eliashberg.io._load_flex_susceptibilities_full
# (Task 1c). load_flex_chi_dynamic delegates to it to avoid contract drift.
# The module also needs the FFT alias for the Task-6 kernel:
#   from hwave.solver.perf import FFT

def _npz_freq_size(path, keys, axis):
    """Frequency-axis length of an array in an ``.npz`` read from its header
    only (no data load).

    Parameters
    ----------
    path : str
        Path to the ``.npz`` file.
    keys : tuple of str
        Candidate array names to try, in order (e.g. ``("chiq_s", "chiq")``).
    axis : int
        Axis holding the Matsubara frequency in the H-wave layout (chi: 0;
        green: 1).

    Returns
    -------
    int or None
        The size of ``axis`` for the first present key, or ``None`` if the file
        is absent/unreadable or none of the keys is in the archive (the caller
        then falls back to the config grid and lets the loader raise the proper
        missing-file error).
    """
    import zipfile

    from hwave.solver import npy_header as _npy_header

    # Best-effort header probe. This is a pure optimization/safety pre-check --
    # the loader below is the authoritative path -- so ANY failure returns None
    # and lets the loader raise the existing, clearer error. The broad catch is
    # deliberate: besides unreadable/malformed/truncated files and a missing
    # axis, it also covers a future NPY header version the shared reader in
    # hwave.solver.npy_header does not know, which must degrade gracefully
    # rather than crash.
    try:
        with zipfile.ZipFile(path) as z:
            names = set(z.namelist())
            for key in keys:
                member = key + ".npy"
                if member in names:
                    with z.open(member) as f:
                        shape = _npy_header.read_npy_header_shape(f)
                    return int(shape[axis])
    except Exception:
        return None
    return None


def _ir_validate_native_nodes(arr, meta, ax, label, beta):
    """Validate native-node metadata without fitting an unused channel."""
    statistics = str(meta["statistics"])
    if statistics != ax.statistics:
        raise ValueError(
            "IR-native {}: ir_statistics={!r} does not match the run's "
            "{} axis ({!r}).".format(
                label,
                statistics,
                "fermionic" if ax.statistics == "F" else "bosonic",
                ax.statistics,
            )
        )
    file_beta = float(meta["beta"])
    if not np.isclose(file_beta, beta, rtol=1e-9, atol=1e-9 * beta):
        raise ValueError(
            "IR-native {}: ir_beta {:.12g} differs from this run's beta "
            "{:.12g} (rel {:.3e}); the susceptibilities/Green function are "
            "physics input and must match. Re-run FLEX at this temperature."
            .format(label, file_beta, beta,
                    abs(file_beta - beta) / abs(beta)))
    freq_n = np.asarray(meta["freq_n"], dtype=np.int64)
    if arr.shape[-1] != freq_n.size:
        raise ValueError(
            "IR-native {}: stored frequency-axis length {} differs from "
            "len(ir_freq_n)={}.".format(label, arr.shape[-1], freq_n.size)
        )
    return freq_n


def _ir_refit_nodes(arr, meta, ax, label, beta):
    """Bring IR-native node values (..., n_file_nodes) onto the RUN's axis
    nodes (design ir-matsubara-stage3.md Sec. 4.1). Returns NODE VALUES.

    Exact node-set equality is a pure pass-through (the common case: same
    beta, auto wmax, same sparse-ir version) -- a fit/eval round trip would
    not be zero-cost and could perturb the values.
    """
    freq_n = _ir_validate_native_nodes(arr, meta, ax, label, beta)
    if np.array_equal(freq_n, ax.freq_n):
        logger.info("IR-native %s: file node set equals the run basis "
                    "(%d nodes); stored values used directly.", label,
                    freq_n.size)
        return arr
    if ax.wmax < meta["wmax"] or ax.eps > meta["tol"]:
        logger.warning(
            "IR-native %s: the run basis is weaker than the writer's "
            "(wmax %.4g vs %.4g, eps %.1e vs %.1e); refit quality is "
            "empirical -- consider matching [eliashberg] ir_wmax/ir_tol to "
            "the FLEX run.", label, ax.wmax, meta["wmax"], ax.eps,
            meta["tol"])
    coeffs = ax.fit_from_freq_points(arr, freq_n)
    resid = float(np.abs(
        ax.eval_to_freq_points(coeffs, freq_n) - arr).max())
    scale = float(np.abs(arr).max()) or 1.0
    logger.info("IR-native %s: refit %d file nodes -> %d run nodes (L=%d), "
                "max residual at file nodes %.3e (rel %.3e)", label,
                freq_n.size, ax.n_freq, ax.L, resid, resid / scale)
    if resid > 0.05 * scale:
        logger.warning(
            "IR-native %s: refit residual is large (>5%% of the data "
            "scale); the run basis cannot represent the file's content -- "
            "raise [eliashberg] ir_wmax or tighten [eliashberg] ir_tol.",
            label)
    return ax.eval_to_freq(coeffs)


def _npz_is_ir_native(path):
    """Header-level D-1 discriminator (design ir-matsubara-stage3.md): a
    lazily-opened npz reads only the two small metadata keys, so this stays
    a preflight (no large-array load). Missing/unreadable files return
    False -- the authoritative loader raises the clearer error."""
    from hwave.solver.ir_axis import is_ir_native
    try:
        with np.load(path) as data:
            return is_ir_native(data)
    except Exception:
        return False


def _npz_is_compact(path):
    """True for a compact pair-space chi archive (#394), read from its
    layout marker only. Missing/unreadable files return False -- the
    authoritative loader raises the clearer error."""
    try:
        with np.load(path) as data:
            return ("chi_orbital_layout" in data
                    and str(data["chi_orbital_layout"]) == "pairs")
    except Exception:
        return False


def load_flex_chi_dynamic(input_dict, norb, Nx, Ny, Nz, allow_ir=False,
                          interactions=None, ir_axes=None):
    """Read the full pair layout, including for a compact archive (#421)."""
    _check_dynamic_archives(input_dict, norb, Nx, Ny, Nz, allow_ir, ir_axes)
    return _read_dynamic_archives(input_dict, norb, Nx, Ny, Nz, allow_ir, interactions)


def _check_dynamic_archives(input_dict, norb, Nx, Ny, Nz, allow_ir, ir_axes,
                            pair_space=None):
    """Check the memory limit before building even the static S/C matrices."""
    from hwave.solver.eliashberg.io import _resolve_flex_paths
    cfg_nmat = int(input_dict["mode"]["param"].get("Nmat", 1024))
    if cfg_nmat % 2 != 0:
        raise ValueError("dynamic Eliashberg requires even Nmat; got {}".format(cfg_nmat))

    # Fail BEFORE allocating: read the STORED frequency-axis sizes from the NPZ
    # headers (no data load), validate them against the config Nmat, and size
    # the memory guard on the actual files. Using only the config Nmat would let
    # a larger on-disk grid slip past the guard and OOM inside the loader before
    # the post-load grid check could fire.
    chi_s_path, chi_c_path, green_path = _resolve_flex_paths(input_dict)
    # Stage 3, D-1 FIRST (design Sec. 4.1): for IR-native files the stored
    # frequency-axis length is the sparse node count, not Nmat, so the
    # uniform-grid equality check below must not see them.
    native = {"chis": _npz_is_ir_native(chi_s_path),
              "chic": _npz_is_ir_native(chi_c_path)}
    if os.path.exists(green_path):
        native["green"] = _npz_is_ir_native(green_path)
    any_native = any(native.values())
    if any_native and not allow_ir:
        first = next(k for k, v in native.items() if v)
        paths = {"chis": chi_s_path, "chic": chi_c_path, "green": green_path}
        raise ValueError(
            "file '{}' holds sparse-IR node data "
            "(frequency_grid=sparse_ir_nodes); set [eliashberg] "
            "matsubara_basis = \"ir\" to consume it, or re-run FLEX with "
            "[mode.param] write_densified = true.".format(paths[first]))
    stored = {"chis": _npz_freq_size(chi_s_path, ("chiq_s", "chiq"), axis=0),
              "chic": _npz_freq_size(chi_c_path, ("chiq_c", "chiq"), axis=0)}
    if os.path.exists(green_path):
        stored["green"] = _npz_freq_size(green_path, ("green",), axis=1)
    if not any_native:
        for name, n in stored.items():
            if n is not None and n != cfg_nmat:
                raise ValueError(
                    "dynamic Eliashberg grid mismatch: {} nmat={} differs "
                    "from config Nmat={}".format(name, n, cfg_nmat))
        # sizes agree with the config here, but guard on the stored value so
        # the estimate always reflects what is on disk.
        file_nmat = max([n for n in stored.values() if n is not None]
                        + [cfg_nmat])
    else:
        # IR-native: every large tensor downstream lives on the node axis
        # (design Sec. 4.1) -- size the guard from the node counts. Read
        # them from the tiny ir_freq_n member itself rather than the
        # best-effort header probe above: on numpy >= 2.4 the probe's
        # private-API path degrades to None (by design), which would
        # silently undersize the guard here. Unreadable files fall back to
        # the conservative config Nmat.
        counts = []
        per_file = {}
        for key, path, is_native in (("chis", chi_s_path, native.get("chis")),
                                     ("chic", chi_c_path, native.get("chic")),
                                     ("green", green_path, native.get("green"))):
            if is_native:
                try:
                    with np.load(path) as d:
                        counts.append(int(np.asarray(d["ir_freq_n"]).size))
                        per_file[key] = counts[-1]
                except Exception:
                    pass
        file_nmat = max(counts) if counts else cfg_nmat
        # the stored node counts of the bosonic (chi) and fermionic (G)
        # archives, for the refit stage of the memory estimate
        ir_file_nodes = (max([per_file.get("chis", 0), per_file.get("chic", 0)])
                         or file_nmat, per_file.get("green", file_nmat))
    # the estimate follows the stages of solve_dynamic: the raw archive layout
    # sets the load, the run's IR nodes (``ir_axes = (axF, axB)``) the stages
    # after the fit
    if not any_native:
        ir_file_nodes = None
    ir_nodes = None
    if allow_ir and ir_axes is not None:
        axF_, axB_ = ir_axes
        ir_nodes = (axB_.n_freq, axF_.n_freq, axF_.n_tau, axB_.L, axF_.L)
    check_memory(norb, Nx * Ny * Nz, file_nmat,
                 input_dict["eliashberg"].get("mem_limit_gb"),
                 eli_param=input_dict["eliashberg"],
                 raw_nd=(pair_space.n if pair_space is not None else
                         _npz_freq_size(chi_s_path, ("chiq_s", "chiq"), axis=-1)),
                 ir_nodes=ir_nodes, config_nmat=cfg_nmat,
                 ir_file_nodes=ir_file_nodes,
                 compact=pair_space is not None or _npz_is_compact(chi_s_path),
                 keep_compact=pair_space is not None)


def _read_dynamic_archives(input_dict, norb, Nx, Ny, Nz, allow_ir, interactions,
                           pair_space=None):
    from hwave.solver.eliashberg.io import _load_flex_susceptibilities_full
    cfg_nmat = int(input_dict["mode"]["param"].get("Nmat", 1024))
    # reuse the exact static path/name/convention/spin-orbital-expansion logic
    if allow_ir:
        chis_w, chic_w, green_w, chi_convention, ir_meta = \
            _load_flex_susceptibilities_full(input_dict, norb, Nx, Ny, Nz,
                                             allow_ir=True,
                                             interactions=interactions,
                                             pair_space=pair_space)
    else:
        chis_w, chic_w, green_w, chi_convention = \
            _load_flex_susceptibilities_full(input_dict, norb, Nx, Ny, Nz,
                                             interactions=interactions,
                                             pair_space=pair_space)
        ir_meta = None
    # Belt-and-suspenders: the header check above already rejected a mismatch,
    # but keep a post-load assertion in case the loader reshapes unexpectedly.
    if ir_meta is None:
        green_nmat = green_w.shape[-1] if green_w is not None else cfg_nmat
        if not (chis_w.shape[-1] == chic_w.shape[-1] == green_nmat
                == cfg_nmat):
            raise ValueError(
                "dynamic Eliashberg grid mismatch: nmat differs — chis={}, "
                "chic={}, green={}, config Nmat={}".format(
                    chis_w.shape[-1], chic_w.shape[-1], green_nmat, cfg_nmat))
    else:
        for label, arr, key in (("chiq_s", chis_w, "chis"),
                                ("chiq_c", chic_w, "chic"),
                                ("green", green_w, "green")):
            if arr is not None and arr.shape[-1] != ir_meta[key][
                    "freq_n"].size:
                raise ValueError(
                    "IR-native {}: stored axis length {} does not match its "
                    "own ir_freq_n count {} -- the file is inconsistent."
                    .format(label, arr.shape[-1],
                            ir_meta[key]["freq_n"].size))
    if not allow_ir:
        return chis_w, chic_w, green_w, chi_convention
    return chis_w, chic_w, green_w, chi_convention, ir_meta


#: what a dynamic on-site solve on FLEX archives past the static RPA pole
#: means (issue #397)
ARCHIVE_POLE_CONSEQUENCE = (
    "The archive's FLEX state and the pairing vertex built from it here rest on that "
    "susceptibility, so the pairing eigenvalue lambda of this run describes no physical "
    "state; it is still reported (eigen_converged keeps its meaning of eigen-solver "
    "convergence).")


def _static_index(nmat, ir_entry=None):
    """The index of the bosonic i nu = 0 slice of an archived susceptibility:
    ``nmat // 2`` on the centered uniform grid, the node with ``freq_n == 0``
    of an IR-native file (``ir_entry``, its ``load_flex_chi_dynamic`` meta),
    or ``None`` when that file has no such node."""
    if ir_entry is None:
        return int(nmat) // 2
    zero = np.flatnonzero(np.asarray(ir_entry["freq_n"]) == 0)
    return int(zero[0]) if zero.size else None


def archive_static_slices(chis_w, chic_w, ir_meta=None):
    """``{"spin": chi_s(q, 0), "charge": chi_c(q, 0)}``: host copies of the
    zero-frequency slices of the archived dressed susceptibilities
    ``(Nx, Ny, Nz, nd, nd, nfreq)`` (``None`` for a slice an IR-native file
    lacks), taken before anything zeroes or compresses them (issue #397)."""
    out = {}
    for ch, arr, key in (("spin", chis_w, "chis"), ("charge", chic_w, "chic")):
        il = _static_index(arr.shape[-1], None if ir_meta is None else ir_meta.get(key))
        out[ch] = None if il is None else np.array(backend.to_host(arr[..., il]))
    return out


def check_archive_pole(static, sc_matrices, spatial_shape, where, archive_paths=(),
                       pair_space=None):
    """The static RPA pole check of the dressed susceptibilities an on-site
    hwave_sc solve reads from FLEX archives (issue #397).

    The keys the FLEX run recorded in its chiq archives (``archive_paths``,
    ``chiq_s`` and ``chiq_c``; when they differ, their union checked channel
    by channel, :func:`~hwave.solver.bond_channels.merge_archived_poles`) are
    PREFERRED. The indicator is also recovered
    here from the dressed ``chi = [1 + s chi0 W]^{-1} chi0`` (the archive
    keeps no ``chi0``) by
    :func:`~hwave.solver.bond_channels.pole_indicator_from_dressed` with this
    run's vertex (``S`` spin, ``C`` charge): it stands in for older archives
    without keys and is compared with the recorded value otherwise
    (:func:`~hwave.solver.bond_channels.resolve_archive_pole`). A
    recomputed value from a REDUCED multi-orbital archive can misstate the
    charge indicator and its q (the archive has no off-density block, whose
    slots then give 0); it cannot create a false flag. One INFO line and
    ONE WARNING past the pole; returns the
    :class:`~hwave.solver.bond_channels.RpaPoleReport` whose members the
    outputs carry. Changes no number."""
    from hwave.solver import bond_channels as _bc
    shape = tuple(int(x) for x in spatial_shape)
    nvol = int(np.prod(shape))
    blocks = []
    for path in dict.fromkeys(archive_paths):     # chiq_s and chiq_c may be one file
        blocks.append((path, _bc.archived_pole_indicators(path, _bc.ONSITE_CHANNELS,
                                                          log=logger)))
    indicators = {}
    for ch, W in (("spin", sc_matrices[0]), ("charge", sc_matrices[1])):
        chi = static.get(ch)
        if chi is None:
            indicators[ch] = _bc.POLE_UNAVAILABLE
            continue
        nd = chi.shape[-1]
        try:
            indicators[ch] = _bc.pole_indicator_from_dressed(
                chi.reshape(nvol, nd, nd),
                np.asarray(backend.to_host(W)).reshape(nvol, nd, nd), ch, shape,
                implicit_zeros=pair_space is not None and not pair_space.is_full)
        except Exception as exc:     # a diagnostic must never end a run
            logger.debug("RPA pole indicator not computed: %s", exc)
            indicators[ch] = _bc.POLE_UNAVAILABLE
    archived, archive = _bc.merge_archived_poles(blocks, indicators, where=where, log=logger)
    return _bc.resolve_archive_pole(archived, indicators, archive=archive, where=where,
                                    consequence=ARCHIVE_POLE_CONSEQUENCE, log=logger)


def compute_vertices_flex_dynamic(chis_w, chic_w, inter_k, norb,
                                  Nx, Ny, Nz, pairing_type, convention,
                                  sc_matrices=None, pair_space=None):
    """Full-frequency pairing vertex: apply _compute_vertices_flex per
    bosonic Matsubara frequency and stack along the trailing axis.

    Parameters
    ----------
    chis_w, chic_w : ndarray
        Spin/charge susceptibilities, shape (Nx, Ny, Nz, nd, nd, nmat)
        with nd = norb**2, or nd = |P| when ``pair_space`` and the
        corresponding restricted ``sc_matrices`` are supplied.
    inter_k : dict
        Interactions in k-space from eliashberg.vertex._build_interaction_k.
    norb, Nx, Ny, Nz : int
        Orbital count and grid dimensions.
    pairing_type : str
        "singlet" or "triplet".
    convention : str
        "kuroki" or "myo" — MUST match the orbital convention chis_w/chic_w
        were produced in (chi_convention from the FLEX loader); forwarded
        unchanged to _compute_vertices_flex so the matching S/C matrices
        are used at every frequency.

    Returns
    -------
    Vs_q_w : ndarray
        Pairing vertex, shape (norb, norb, norb, norb, Nx, Ny, Nz, nmat)
        or (|P|, |P|, Nx, Ny, Nz, nmat) for the compact path.
    """
    from hwave.solver.eliashberg.vertex import (
        _build_vertex_sc_matrices,
        _compute_vertices_flex,
        _reject_reduced_flex_unsupported,
        _warn_reduced_flex_missing_components)
    nmat = chis_w.shape[-1]

    # Reject BEFORE the S/C build: the pair is O(Nq * norb^4) and an
    # unsupported calculation must not allocate heavily on its way to the
    # validation error (round-10 review).
    _reject_reduced_flex_unsupported(inter_k, convention)

    # The S/C matrices are frequency-independent: build ONE pair for the
    # whole run (or take the caller's) and hand it to the diagnostic and to
    # every per-frequency contraction. Previously each of the ~nmat calls
    # rebuilt an identical full-grid pair (round-9 review).
    if sc_matrices is None:
        if pair_space is not None:
            raise ValueError("A compact FLEX vertex requires projected S/C matrices.")
        sc_matrices = _build_vertex_sc_matrices(convention, inter_k,
                                                norb, Nx, Ny, Nz)

    # Once for the whole run: _compute_vertices_flex below is called per
    # frequency, so warning inside it would repeat nmat (~1000) times.
    _warn_reduced_flex_missing_components(
        inter_k, norb, Nx, Ny, Nz, convention,
        sc_matrices=(sc_matrices if str(convention).lower() == "kuroki"
                     else None))

    def _one(l):
        return _compute_vertices_flex(
            chis_w[..., l], chic_w[..., l], inter_k, norb, Nx, Ny, Nz,
            pairing_type=pairing_type, convention=convention,
            sc_matrices=sc_matrices, pair_space=pair_space)

    v0 = _one(0)
    out = np.empty(v0.shape + (nmat,), dtype=v0.dtype)
    out[..., 0] = v0
    for l in range(1, nmat):
        out[..., l] = _one(l)
    return out


def calc_g2_dynamic(green_kw, beta):
    """Frequency-resolved pair bubble: identical to eliashberg.kernel._calc_g2 except the
    fermionic Matsubara sum is NOT taken (the frequency axis is kept).

    eliashberg.kernel._calc_g2 computes G2[i,j,l,m,x,y,z] = (1/beta) * sum_n
    green_kw[i,j,x,y,z,n] * green_kw_inv[l,m,x,y,z,n], where green_kw_inv is
    G(-k,-wn) built via the shared FFT-grid reversal (kgrid.reverse_fft_axes,
    i -> (N - i) % N). This function drops the sum over n and
    returns the per-frequency summand, so calc_g2_dynamic(...).sum(axis=-1)
    reproduces eliashberg.kernel._calc_g2(..., tail=False) to machine precision (see
    tests/test_eliashberg_dynamic.py::test_g2_dynamic_sums_to_static).
    The static path's Matsubara tail correction (issue #86) is a property of
    taking the frequency sum, so it has no per-frequency counterpart here;
    the dynamic kernel keeps the bare summand.

    Parameters
    ----------
    green_kw : ndarray
        Green's function, shape (norb, norb, Nx, Ny, Nz, nmat).
    beta : float
        Inverse temperature.

    Returns
    -------
    G2_w : ndarray
        Shape (norb, norb, norb, norb, Nx, Ny, Nz, nmat).
    """
    norb = green_kw.shape[0]
    Nx, Ny, Nz, nmat = green_kw.shape[2], green_kw.shape[3], green_kw.shape[4], green_kw.shape[5]
    nvol = Nx * Ny * Nz

    # G(-k, -wn) via the shared FFT-grid reversal -- SAME construction
    # as eliashberg.kernel._calc_g2.
    green_kw_inv = reverse_fft_axes(green_kw[..., ::-1], (2, 3, 4))
    # Same reshape/index layout as eliashberg.kernel._calc_g2's A/B (ij, site, n) and
    # (lm, site, n), but keep the per-frequency product instead of summing
    # (matmul-)contracting over n.
    A = green_kw.reshape(norb * norb, nvol, nmat)      # (ij, site, n)
    B = green_kw_inv.reshape(norb * norb, nvol, nmat)  # (lm, site, n)
    # G2[ij, lm, site, n] = A[ij, site, n] * B[lm, site, n]  (no sum over n)
    G2 = A[:, np.newaxis, :, :] * B[np.newaxis, :, :, :]
    G2 = G2.reshape(norb, norb, norb, norb, Nx, Ny, Nz, nmat)
    return _divide_by_beta(G2, beta)


def _divide_by_beta(G2, beta):
    # in place when that keeps the dtype ``G2 / beta`` would have (the same
    # values without a second four-leg-sized buffer, the spin-orbital
    # solver's memory peak, #284); otherwise (e.g. complex64 G and a float64
    # beta, or an integer G) out of place, exactly as ``G2 / beta``
    if (np.issubdtype(G2.dtype, np.inexact)
            and G2.dtype == np.result_type(G2, beta)):
        G2 /= beta
        return G2
    return G2 / beta


def vertex_qw_to_rt(Vs_q_w, workers=1):
    r"""Transform the pairing vertex from (q, i nu_l) to (r, tau).

    This is the vertex leg of ``eliashberg_kernel_dynamic``: spatial q->r via
    ifftn (which carries the single spatial fold's 1/N), frequency boson->tau.
    It does not depend on the trial gap, so callers that apply the kernel
    repeatedly (power iteration / Arnoldi) should compute it once and pass the
    result via the kernel's ``Vs_rt`` argument.

    Parameters
    ----------
    Vs_q_w : ndarray
        Pairing vertex, shape (norb, norb, norb, norb, Nx, Ny, Nz, nmat)
        or (|P|, |P|, Nx, Ny, Nz, nmat) on the bosonic Matsubara axis.
        A cupy array is transformed on the device.
    workers : int, optional
        FFT worker threads for the spatial transform on the numpy backend
        (see :func:`_spatial_ifftn`); ignored on the cupy backend.

    Returns
    -------
    V_rt : ndarray
        Same shape, in (r, tau), on the same backend as the input.
    """
    return _spatial_ifftn(ms.boson_to_tau(Vs_q_w, axis=-1),
                          axes=(-4, -3, -2), workers=workers)


def _pair_vertex_blocks(pair_space, xp):
    """Indices for V[(a,b),(c,d)] F[b,c] -> gap[a,d], cached per solve.

    FLEX's self-energy blocks use (b,a) on the first pair. Reverse that
    index once here. The row and column orbital lists of each block are
    identical, including pairs of orbitals on *different* sites.
    """
    from hwave.solver.pair_space import pair_transpose_index, self_energy_blocks

    n, p = pair_space.norb, pair_space.n
    if p == n:  # one orbital per site: V[(a,a),(d,d)] multiplies F[a,d]
        return n, p, ()
    transposed = pair_transpose_index(pair_space)
    blocks = []
    for orb, elem in self_energy_blocks(pair_space):
        # Batch the site pairs of the same dimensions.
        m = orb.shape[-1]
        a, d = np.divmod(orb.reshape(-1, m), n)
        i, j = np.divmod(elem.reshape(-1, m, m), p)
        blocks.append(tuple(xp.asarray(x) for x in (a, d, transposed[i], j)))
    return n, p, blocks


# Bound the gathered vertex to 16 MiB for complex128, or one row if larger.
_PAIR_VERTEX_TILE = 1 << 20


def _pair_vertex_tiles(shape, columns):
    """Slice the grid, site-pair batch and output rows, keeping columns whole."""
    import itertools
    budget = _PAIR_VERTEX_TILE // columns
    steps = []
    for length in reversed(shape):
        step = min(length, max(1, budget))
        steps.append(step)
        budget //= step
    steps.reverse()
    starts = (range(0, n, step) for n, step in zip(shape, steps))
    for origin in itertools.product(*starts):
        yield tuple(slice(i, i + step) for i, step in zip(origin, steps))


def _contract_pair_vertex(vertex, field, pair_blocks, xp):
    """Return -V F on the full gap space for either F(r,tau) or F(r,0)."""
    n, p, blocks = pair_blocks
    if field.shape[:2] != (n, n) or vertex.shape != (p, p) + field.shape[2:]:
        raise ValueError("pair-space vertex and field have incompatible shapes: "
                         "{} and {}".format(vertex.shape, field.shape))
    if not blocks:
        return -(vertex * field)

    out = xp.empty(field.shape, dtype=xp.result_type(vertex.dtype, field.dtype))
    for a, d, i, j in blocks:
        # Gather from the two pair axes directly: flattening a strided
        # spatial FFT result can copy the entire vertex on every matvec.
        for tile in _pair_vertex_tiles(field.shape[2:] + a.shape, a.shape[1]):
            grid, (batch, rows) = tile[:-2], tile[-2:]
            v = vertex[(i[batch, rows], j[batch, rows]) + grid]
            f = field[(a[batch], d[batch]) + grid]
            out[(a[batch, rows], d[batch, rows]) + grid] = -xp.einsum(
                'sij...,sj...->si...', v, f)
            del v, f
    return out


def _pair_amplitude(G2, phi, pair_blocks):
    """F = G phi G(-k,-w)^T / beta, keeping both orbital axes of phi."""
    if pair_blocks is None:
        xp = backend.array_module_of(G2)
        return xp, xp.einsum('iljmxyzn,lmxyzn->ijxyzn', G2, xp.asarray(phi))
    # Contract one leg at a time. Neither intermediate has four orbital axes.
    if not isinstance(G2, tuple) or len(G2) != 2:
        raise ValueError("pair-space G2 must be a tuple of two Green functions")
    green, partner = G2
    xp = backend.array_module_of(green)
    phi = xp.asarray(phi)
    if green.shape != phi.shape or partner.shape != phi.shape:
        raise ValueError("pair-space Green functions must have the full gap shape")
    tmp = xp.einsum('il...,lm...->im...', green, phi)
    return xp, xp.einsum('im...,jm...->ij...', tmp, partner)


def eliashberg_kernel_dynamic(Vs_q_w, G2_w, phi_w, norb, beta, Vs_rt=None,
                              workers=1, pair_blocks=None):
    r"""Apply the frequency-resolved (tau-product) Eliashberg kernel.

    Implements one action of the linearized Eliashberg operator on a trial
    gap ``phi``, keeping the full fermionic Matsubara axis. The structure
    mirrors the static kernel (``eliashberg.kernel._make_kernel_operator``) and the FLEX
    self-energy (``flex._calc_self_energy``): an orbital contraction with the
    pair bubble G2, then an imaginary-time PRODUCT with the pairing vertex
    (NOT a circular frequency convolution) done via matsubara transforms.

    Orbital contraction (matches the static kernel):
        F_{l2,l3}(k,m)     = sum_{l5,l6} G2_{l2,l5,l3,l6}(k,m) phi_{l5,l6}(k,m)
        phi_out_{l1,l4}    = - sum_{l2,l3} V_{l1,l2,l3,l4}(r,tau) F_{l2,l3}(r,tau)

    The temperature factor 1/beta lives inside G2 (``calc_g2_dynamic``); the
    kernel carries only the spatial -(1/N) via the ifftn (numpy) convention.
    ``beta`` is accepted for signature symmetry with the static path but is
    not applied here.

    Parameters
    ----------
    Vs_q_w : ndarray or None
        Pairing vertex, shape (norb, norb, norb, norb, Nx, Ny, Nz, nmat)
        on the bosonic Matsubara axis. May be None when ``Vs_rt`` is given.
    G2_w : ndarray or tuple
        Pair bubble, shape (norb, norb, norb, norb, Nx, Ny, Nz, nmat)
        on the fermionic Matsubara axis (already divided by beta), or
        its two factors with ``pair_blocks``.
    phi_w : ndarray
        Trial gap, shape (norb, norb, Nx, Ny, Nz, nmat).
    norb : int
        Number of orbitals (for signature symmetry; inferred from shapes).
    beta : float
        Inverse temperature (unused here; T is inside G2).
    Vs_rt : ndarray, optional
        Precomputed ``vertex_qw_to_rt(Vs_q_w)``. The vertex transform does not
        depend on ``phi_w``, so iterative solvers pass it once instead of
        paying the (norb^4 x Nvol x nmat)-sized transform on every matvec.
    workers : int, optional
        FFT worker threads for the spatial transforms on the numpy backend
        (see :func:`_spatial_ifftn`); ignored on the cupy backend.
    pair_blocks : optional
        With :func:`_pair_vertex_blocks`, the first two vertex axes index
        same-site orbital pairs and ``G2_w`` is the tuple of gap-shaped
        factors ``(G(k,w), G(-k,-w)/beta)``. The gap stays unrestricted.

    Returns
    -------
    phi_out_w : ndarray
        Same shape as ``phi_w``, on the same backend as ``G2_w``.

    Notes
    -----
    The array backend follows ``G2_w``: when ``G2_w`` (and ``Vs_rt``) are cupy
    arrays the whole kernel runs on the GPU, and a numpy ``phi_w`` (as handed
    over by the host-side iterative solvers) is transferred to the device
    here.
    """
    xp, F = _pair_amplitude(G2_w, phi_w, pair_blocks)
    # spatial k->r on F (per orbital pair, per fermionic freq); freq fermion->tau
    F_rt = _spatial_ifftn(ms.fermion_to_tau(F, axis=-1),
                          axes=(2, 3, 4), workers=workers)
    del F
    # V(q, iv_l) -> (r, tau): spatial q->r, freq boson->tau. Normalize the
    # vertex to G2's backend: a caller may pass a host (numpy) Vs_rt/Vs_q_w with
    # a device (cupy) G2_w, and the einsum below must not mix host/device arrays.
    V_rt = vertex_qw_to_rt(Vs_q_w, workers=workers) if Vs_rt is None else Vs_rt
    V_rt = xp.asarray(V_rt)
    # phi_out_{l1,l4}(r,tau) = - sum_{l2,l3} V_{l1,l2,l3,l4}(r,tau) F_{l2,l3}(r,tau)
    if pair_blocks is None:
        prod = -xp.einsum('abcdxyzt,bcxyzt->adxyzt', V_rt, F_rt)
    else:
        prod = _contract_pair_vertex(V_rt, F_rt, pair_blocks, xp)
    # back: spatial r->k (fftn), freq tau->fermion. The single spatial fold's
    # -(1/N) is already carried by the ifftn above (numpy divides by N on the
    # inverse transform; the r->k fftn does not re-multiply the pair bubble).
    phi_out = ms.tau_to_fermion(_spatial_fftn(prod, axes=(2, 3, 4),
                                              workers=workers), axis=-1)
    return phi_out


def frequency_inner(a, b):
    """Inner product over ALL components (orbital, k, and frequency axes)."""
    return np.vdot(a, b)


def _fix_gauge(phi_w):
    r"""Fix the eigenvector gauge deterministically.

    An eigenvector of the (complex, non-Hermitian) Eliashberg kernel is only
    defined up to an overall complex scale. To make the reported gap
    reproducible across runs / linear-algebra backends we pin two freedoms:

    1. **Magnitude** — L2-normalize over *all* components (orbital, k, and the
       full Matsubara axis) so ``||phi|| = 1``.
    2. **Global phase** — multiply by the single phase that makes the
       largest-``|magnitude|`` component real and positive. Ties in the
       magnitude are broken by the first component in lexicographic
       ``(orb1, orb2, kx, ky, kz, iomega)`` order, which is exactly C-order of
       the ``(norb, norb, Nx, Ny, Nz, nmat)`` array (so ``np.argmax`` on the
       raveled magnitudes -- which returns the first maximizing index -- gives
       the tie-break for free).

    The magnitudes are invariant under a global phase, so applying an arbitrary
    phase before ``_fix_gauge`` reproduces the identical array (see
    ``tests/test_eliashberg_dynamic.py::test_gauge_deterministic``).

    Parameters
    ----------
    phi_w : ndarray
        Gap / eigenvector, shape (norb, norb, Nx, Ny, Nz, nmat).

    Returns
    -------
    ndarray
        Same shape as ``phi_w``, L2-normalized and phase-fixed.
    """
    phi = np.asarray(phi_w).astype(complex, copy=True)
    nrm = np.linalg.norm(phi)
    if nrm > 0:
        phi /= nrm
    flat = phi.ravel()  # C-order == lexicographic (orb1,orb2,kx,ky,kz,iomega)
    pivot = flat[int(np.argmax(np.abs(flat)))]
    if pivot != 0:
        phi /= (pivot / abs(pivot))  # rotate so the pivot becomes real-positive
    return phi


def write_dynamic_outputs(output_dir, gap_w, eigenvalue, T, pairing_type,
                          kx_array, ky_array, kz_array, beta,
                          gap_file="gap.dat", npz_file="gap_dynamic.npz",
                          extra_meta=None, sector_weights=None,
                          selection=None, eigenvalue_selection=None,
                          eigen_converged=None):
    r"""Write the dynamic-Eliashberg gap outputs.

    Produces two files under ``output_dir``:

    * ``gap_dynamic.npz`` -- the full frequency-resolved gap plus metadata.
      Keys: ``gap`` (norb, norb, Nx, Ny, Nz, nmat), ``iomega`` (the centered
      fermionic Matsubara frequencies :math:`\omega_n=(2n+1-N_{mat})\pi T`),
      ``T``, ``pairing_type``, ``frequency`` (== "dynamic"), ``eigenvalue``,
      ``axis_order``, and ``normalization`` (documenting the ``_fix_gauge``
      convention).
    * ``gap.dat`` -- a plain-text slice at a single Matsubara frequency (the
      smallest positive :math:`\omega_n`, index ``nmat//2``), mirroring the
      static ``eliashberg.output._save_results`` column layout (kx ky kz then Re/Im per orbital
      pair). Its FIRST line is a ``#``-prefixed header that carries
      ``frequency=dynamic`` together with the slice index and its
      :math:`\omega_n` value.

    Parameters
    ----------
    output_dir : str
        Destination directory (created if absent).
    gap_w : ndarray
        Gauge-fixed gap, shape (norb, norb, Nx, Ny, Nz, nmat).
    eigenvalue : float
        Leading eigenvalue lambda.
    T : float
        Temperature.
    pairing_type : str
        "singlet" or "triplet".
    kx_array, ky_array, kz_array : ndarray
        k-point arrays.
    beta : float
        Inverse temperature (accepted for signature symmetry; iomega uses T).
    gap_file, npz_file : str
        Output filenames.
    sector_weights : dict, optional
        ``gap_sector_weights(gap_w)``. When given, the npz also carries
        ``gap_sector_weights`` (the four fractions, in the order of
        ``gap_sector_labels``) and ``gap_sector_labels``. A caller that already
        put those two keys into ``extra_meta`` (the in-process bond writer)
        must not pass this as well; ``extra_meta`` wins.
    selection : str, optional
        ``run_leading_eigenproblem``'s ``sector_selection``, written under that
        name. As with ``sector_weights``, ``extra_meta`` wins when it already
        carries the key.
    eigenvalue_selection : str, optional
        ``run_leading_eigenproblem``'s ``eigenvalue_selection`` (issue #202),
        written under that name when not ``None``. As with ``selection``,
        ``extra_meta`` wins when it already carries the key.
    eigen_converged : bool, optional
        Written as the npz key ``eigen_converged`` and as
        ``eigen_converged=<true|false>`` in the ``gap.dat`` header when not
        ``None`` (``extra_meta`` wins when it already carries the key).
        ``False`` in three cases: a power iteration that did not converge (the gap is its
        last iterate); a failed eigenvalue solve (the gap is a placeholder
        vector); and an eigenvalue run in which no computed eigenpair passed
        the requested channel's match (the gap is a computed eigenvector not
        certified for the channel). ``eigenvalue`` is then NaN and the gap is
        NOT the channel's eigenvector.
    """
    os.makedirs(output_dir, exist_ok=True)
    norb = gap_w.shape[0]
    Nx, Ny, Nz, nmat = gap_w.shape[2:6]

    # centered fermionic Matsubara frequencies: iw_n = (2n + 1 - Nmat) pi T
    n_idx = np.arange(nmat)
    iomega = (2.0 * n_idx + 1.0 - nmat) * np.pi * T

    axis_order = "(orb1, orb2, kx, ky, kz, iomega)"
    normalization = ("L2-normalized over all (orb,k,iomega) components; global "
                     "phase fixes the largest-|magnitude| component real-"
                     "positive (lexicographic (orb1,orb2,kx,ky,kz,iomega) "
                     "tie-break)")

    meta = dict(extra_meta or {})
    if sector_weights is not None:
        meta.setdefault("gap_sector_weights",
                        np.array([float(sector_weights[label])
                                  for label in _SECTOR_LABELS]))
        meta.setdefault("gap_sector_labels", np.array(_SECTOR_LABELS))
    if selection is not None:
        meta.setdefault("sector_selection", str(selection))
    if eigenvalue_selection is not None:
        meta.setdefault("eigenvalue_selection", str(eigenvalue_selection))
    if eigen_converged is not None:
        meta.setdefault("eigen_converged", bool(eigen_converged))

    np.savez(
        os.path.join(output_dir, npz_file),
        gap=gap_w,
        iomega=iomega,
        T=T,
        pairing_type=pairing_type,
        frequency="dynamic",
        eigenvalue=eigenvalue,
        axis_order=axis_order,
        normalization=normalization,
        # Fourier-sign provenance (issue #133): the gap is k-resolved
        momentum_convention="e_plus_ikR",  # = rpa.MOMENTUM_CONVENTION
        **meta,
    )

    # gap.dat: the fermionic slice nearest omega = 0^+ (smallest positive w_n).
    n0 = nmat // 2
    logger.info("Saving dynamic gap slice (index %d, iw_n=%.6e) to %s",
                n0, iomega[n0], os.path.join(output_dir, gap_file))
    with open(os.path.join(output_dir, gap_file), "w") as fw:
        header = ["# frequency=dynamic",
                  "index={}".format(n0),
                  "iomega_n={:.8e}".format(iomega[n0]),
                  "pairing_type={}".format(pairing_type),
                  "eigenvalue={:.8e}".format(eigenvalue),
                  "T={:.8e}".format(T)]
        if "eigen_converged" in meta:
            header.append("eigen_converged={}".format(
                str(bool(meta["eigen_converged"])).lower()))
        if extra_meta and (
            extra_meta.get("zero_chi_s") or extra_meta.get("zero_chi_c")
        ):
            header.extend(
                [
                    "zero_chi_s={}".format(
                        str(bool(extra_meta.get("zero_chi_s", False))).lower()
                    ),
                    "zero_chi_c={}".format(
                        str(bool(extra_meta.get("zero_chi_c", False))).lower()
                    ),
                ]
            )
        fw.write("  ".join(header) + "\n")
        cols = ["# kx", "ky", "kz"]
        for i in range(norb):
            for j in range(norb):
                cols.append("Re(sigma_{}{})".format(i, j))
                cols.append("Im(sigma_{}{})".format(i, j))
        fw.write(" ".join(cols) + "\n")
        for ix in range(Nx):
            kx = kx_array[ix]
            if kx > np.pi:
                kx -= 2.0 * np.pi
            for iy in range(Ny):
                ky = ky_array[iy]
                if ky > np.pi:
                    ky -= 2.0 * np.pi
                for iz in range(Nz):
                    kz = kz_array[iz]
                    if kz > np.pi:
                        kz -= 2.0 * np.pi
                    parts = ["{:.8f}".format(kx), "{:.8f}".format(ky),
                             "{:.8f}".format(kz)]
                    for i in range(norb):
                        for j in range(norb):
                            val = gap_w[i, j, ix, iy, iz, n0]
                            parts.append("{:.8e}".format(val.real))
                            parts.append("{:.8e}".format(val.imag))
                    fw.write(" ".join(parts) + "\n")


def _ir_auto_wmax(hr, inter_k, norb, beta, mu=None, filling=None):
    """Heuristic default for ir_wmax (design Sec. 4): 3x the sum of the
    single-particle spectral half-range and the largest interaction scale.
    Aborts (ValueError) when the estimate cannot be formed, rather than
    silently defaulting.

    The spectral half-range is ``max|eps_k - mu|`` from the actual dispersion
    eps(k), diagonalized on a coarse k-mesh built from the real-space transfer
    integrals; this is the real-frequency extent the IR basis must cover. The
    chemical potential ``mu`` is used directly when given, else solved from
    ``filling`` via ``eliashberg.band._determine_mu`` (mu is what sets where the spectral
    weight sits relative to zero -- ignoring it and using max|eps_k| would
    re-introduce any on-site energy offset). ``hr`` is the flat wan90 layout
    ``{((Rx,Ry,Rz),(orb1,orb2)): scalar}`` (see ``eliashberg.band._build_hamiltonian_k``);
    it must NOT be summed as if each value were a per-R matrix -- doing so
    returns the grand total of |t| over every (R, orbital-pair), a large
    overestimate on realistic multi-hopping models (issue #57)."""
    try:
        from hwave.solver.eliashberg.band import _build_hamiltonian_k, _determine_mu

        # Even nk includes the zone boundary (k = pi); a coarse but tight
        # bound on the spectral range for the heuristic. The interaction adds
        # an extra spectral scale on top of the band.
        nk = 16
        kaxis = np.linspace(0.0, 2.0 * np.pi, nk, endpoint=False)
        eps_k = _build_hamiltonian_k(kaxis, kaxis, kaxis, hr, norb)
        # (norb, norb, Nx, Ny, Nz) -> (Nx, Ny, Nz, norb, norb); Hermitize
        # (guards against tiny asymmetry in the input) and diagonalize.
        hk = np.moveaxis(eps_k, (0, 1), (-2, -1))
        hk = 0.5 * (hk + np.conjugate(np.swapaxes(hk, -1, -2)))
        evals = np.linalg.eigvalsh(hk)
        if mu is None:
            mu = (_determine_mu(evals, beta, float(filling), norb)
                  if filling is not None else 0.0)
        u = 0.0
        for arr in inter_k.values():
            u = max(u, float(np.abs(np.asarray(arr)).max()))
    except Exception as exc:
        raise ValueError(
            "ir_wmax auto-estimate failed ({}); set [eliashberg] ir_wmax "
            "explicitly (a real-frequency bandwidth in the same energy "
            "units as the Hamiltonian).".format(exc))
    # The band-plus-interaction formula and its positivity check are the one
    # shared estimator (issue #184): ir_axis.auto_wmax, mu-aware, identical to
    # the FLEX side. Its ValueError already names [eliashberg] ir_wmax.
    from hwave.solver.ir_axis import auto_wmax
    return auto_wmax(evals, mu, u, param_hint="[eliashberg] ir_wmax")


def _ir_axes_for_run(eli_param, beta, hr, inter_k, norb, mu=None, filling=None):
    """Build the fermionic/bosonic IR axes for a dynamic-Eliashberg run."""
    from hwave.solver.ir_axis import IRAxis, positive_number
    eps = positive_number(eli_param.get("ir_tol", 1.0e-8),
                          "[eliashberg] ir_tol", below=1.0)
    wmax = eli_param.get("ir_wmax")
    if wmax is None:
        wmax = _ir_auto_wmax(hr, inter_k, norb, beta, mu=mu, filling=filling)
        logger.info("IR: auto ir_wmax = %.6g (override with [eliashberg] "
                    "ir_wmax)", wmax)
    wmax = positive_number(wmax, "[eliashberg] ir_wmax")
    axF = IRAxis(beta=beta, wmax=wmax, eps=eps, statistics="F")
    axB = IRAxis(beta=beta, wmax=wmax, eps=eps, statistics="B")
    logger.info("IR: Lambda=%.3g eps=%.1e -> L_F=%d (nodes %d), L_B=%d "
                "(nodes %d)", beta * wmax, eps, axF.L, axF.n_freq,
                axB.L, axB.n_freq)
    return axF, axB


def _ir_compress(arr, ax, nmat, label, drop_constant=False,
                 keep_constant=False, error_on_large_constant=True,
                 return_constant=False, max_chunk_bytes=1 << 28,
                 reversal_symmetric=False):
    """Fit a centered-uniform-grid array (..., nmat) to IR and return its
    values on the sparse frequency nodes (..., n_freq).

    The least-squares fit runs over ALL uniform frequencies (the uniform grid
    doubles as an oversampled residual check, design Sec. 3.2/5) and is
    applied in chunks so transient buffers stay bounded. The max residual
    over the full grid is logged; a residual large relative to the data
    scale warns with the remedy.

    ``drop_constant=True`` (used for the uniform-FFT susceptibilities)
    augments the fit with a frequency-independent constant. When it is the
    O(beta/Nmat) discretization artifact of the discrete tau -> i nu transform
    (a delta(tau) component the smooth IR basis cannot represent) it is small
    and DISCARDING it makes the IR representation closer to the continuum
    object than the raw uniform data.

    But when the susceptibility is *static-dominated* (large and nearly flat in
    nu within the sampled window -- the near-critical regime that matters for
    superconductivity), the constant column absorbs physical static weight, and
    dropping it silently corrupts the result (issue #57). A fitted constant
    that EXCEEDS the data scale cannot be the (small) O(beta/Nmat) artifact --
    it is the signature of an ill-conditioned fit on static-dominated data --
    so this raises ValueError unless ``keep_constant=True`` (retain the constant
    by adding it back onto every frequency node) or ``error_on_large_constant=
    False`` (drop it anyway -- for the kernel-algebra gate, which feeds both
    kernels the same densified data and asserts operator equivalence, not data
    fidelity). A constant above 5% of the data scale (but below it) still warns.
    The largest constant is logged.

    ``return_constant=True`` (requires ``drop_constant=True``, issue #203) is
    the CORRECT handling of a static-dominated susceptibility: the frequency-
    independent component is NOT added back onto the smooth frequency nodes
    (where it would be a delta(tau) aliased into the bosonic basis) but is
    returned SEPARATELY, so the caller can retain it as a flat operator
    contracted through ``u_matsubara_sum`` -- exactly the bond path's mechanism.
    In that mode the large-constant refusal is suppressed (the constant is
    being kept, not discarded) and the returned nodes are the pure dynamic
    part; the return value is the tuple ``(nodes, constant)`` where ``constant``
    has shape ``arr.shape[:-1]``.

    ``reversal_symmetric=True`` (bosonic axes) makes the fit commute with
    ``nu -> -nu``. The uniform bosonic grid holds ``-Nmat/2`` without its
    partner, so the plain fit breaks that symmetry by the size of the residual
    there. The basis functions have the parity ``(-1)^l``, a constant is even,
    and ``-Nmat/2`` is its own image on the periodic grid.
    """
    if return_constant and not drop_constant:
        raise ValueError("_ir_compress: return_constant requires drop_constant")
    lead = arr.reshape(-1, nmat)
    rows = max(1, int(max_chunk_bytes // max(1, arr.itemsize * nmat)))
    out = np.empty((lead.shape[0], ax.n_freq), dtype=np.complex128)
    const_out = (np.empty((lead.shape[0], 1), dtype=np.complex128)
                 if return_constant else None)
    fit_m, _ = ax.uniform_matrices(nmat, with_constant=drop_constant)
    if reversal_symmetric:
        parity = np.ones(fit_m.shape[1])
        parity[1:ax.L:2] = -1.0
        fit_m = 0.5 * (fit_m + fit_m[-np.arange(nmat) % nmat] * parity)
    resid = 0.0
    const_max = 0.0
    scale = 0.0
    for s in range(0, lead.shape[0], rows):
        chunk = lead[s:s + rows]
        scale = float(np.maximum(scale, np.abs(chunk).max()))
        sol = chunk @ fit_m
        if drop_constant:
            coeffs = sol[..., :ax.L]
            const = sol[..., ax.L:ax.L + 1]
            const_max = max(const_max, float(np.abs(const).max()))
            resid = max(resid, float(np.abs(
                ax.eval_to_uniform(coeffs, nmat) + const - chunk).max()))
            node = ax.eval_to_freq(coeffs)
            if keep_constant:
                node = node + const
            out[s:s + rows] = node
            if return_constant:
                const_out[s:s + rows] = const
        else:
            coeffs = sol
            resid = max(resid, float(
                np.abs(ax.eval_to_uniform(coeffs, nmat) - chunk).max()))
            out[s:s + rows] = ax.eval_to_freq(coeffs)
    scale = scale or 1.0
    logger.info("IR compress %-8s: nmat=%d -> nodes=%d (L=%d), max uniform "
                "residual %.3e (rel %.3e)%s", label, nmat, ax.n_freq, ax.L,
                resid, resid / scale,
                ((", retained" if (keep_constant or return_constant)
                  else ", discarded")
                 + " frequency-independent constant %.3e" % const_max)
                if drop_constant else "")
    if drop_constant:
        if (not keep_constant and not return_constant
                and error_on_large_constant and const_max > scale):
            raise ValueError(
                "IR compress {}: the discarded frequency-independent component "
                "({:.3e}) exceeds the data scale ({:.3e}). It cannot be the "
                "small O(beta/Nmat) delta(tau) discretization artifact; this is "
                "an ill-conditioned fit on a static-dominated susceptibility, "
                "and dropping the constant gives an unusable result (issue "
                "#57). Lower [eliashberg] ir_wmax (Lambda = beta*wmax may be "
                "far too large), increase the [mode.param] Nmat of the input, or "
                "set [eliashberg] ir_keep_static_chi = true to retain the "
                "static component.".format(label, const_max, scale))
        # Warn regardless of keep_constant/escape-hatch: a large constant is a
        # diagnostic signal (e.g. over-large ir_wmax) that must not be silenced
        # just because the caller opted to retain or tolerate it.
        if const_max > 0.05 * scale:
            logger.warning(
                "IR compress %s: the frequency-independent component "
                "(%.3e) is unusually large (>5%% of the data scale %.3e). The "
                "O(beta/Nmat) discretization constant should be small; a large "
                "value may indicate an unexpected constant in the input data -- "
                "check the input / increase the [mode.param] Nmat it was "
                "computed with.%s", label, const_max, scale,
                " (retained via ir_keep_static_chi)"
                if (keep_constant or return_constant) else "")
    if resid > 1.0e3 * ax.eps * scale:
        logger.warning(
            "IR fit residual for %s is large (rel %.3e > 1e3*ir_tol): the "
            "input on the uniform grid carries the error of its finite Nmat "
            "(increase [mode.param] Nmat), or it exceeds the basis bandwidth "
            "(raise ir_wmax).", label, resid / scale)
    nodes = out.reshape(arr.shape[:-1] + (ax.n_freq,))
    if return_constant:
        return nodes, const_out.reshape(arr.shape[:-1])
    return nodes


def _ir_vertex_to_rtau(V_nodes, axB, axF, workers=1):
    """Pairing vertex on bosonic frequency nodes -> (r, fermionic tau nodes).

    The kernel's tau product lives on the FERMIONIC tau nodes (the result
    V*F is anti-periodic, so the fermionic fit applies); the bosonic
    coefficients are evaluated there exactly (design Sec. 3.2). This is the
    IR analogue of the hoisted ``Vs_rt`` invariant.
    """
    coeffs = axB.fit_from_freq(V_nodes)
    V_tau = axB.eval_to_tau_points(coeffs, axF.tau)
    return _spatial_ifftn(V_tau, axes=(-4, -3, -2), workers=workers)


def _instantaneous_vertex(inter_k, norb, Nx, Ny, Nz, pairing_type,
                          convention, sc_matrices=None, pair_space=None):
    """The frequency-INDEPENDENT part of the pairing vertex: the bare
    ``0.5*(S+C)``-type term of ``_compute_vertices_flex``, obtained by
    evaluating the vertex formula at chi_s = chi_c = 0. For a pure-Hubbard
    (CoulombIntra-only) model the Kuroki matrices have S = C = U on the
    intra-orbital element, so the SINGLET bare term ``0.5 (S + C)`` is the
    familiar +U while the TRIPLET one ``0.5 (C - S)`` (without its cross
    elements ``(ab, ab)``, ``a != b``: ``eliashberg.vertex._triplet_bare_vertex``, issue
    #262) vanishes; the triplet term is nonzero wherever the density or
    diagonal elements have C != S, which is the generic outcome of an
    inter-orbital U', a Hund / Ising term or an off-site density
    interaction. On a frequency-EVEN pair amplitude the flat term is
    insensitive to the tau = 0 jump of F (its even-l IR coefficients vanish),
    which is why the issue-#57 defect stayed invisible on the shipped
    fixtures, whose gaps are flat in frequency.

    The Kuroki Exchange/PairHop rejection is enforced by the delegate
    itself (``vertex._reject_reduced_flex_unsupported``), so this route is
    guarded even when called directly. ``sc_matrices`` forwards a
    precomputed (S, C) pair so the run's single build is reused."""
    from hwave.solver.eliashberg.vertex import _compute_vertices_flex
    nd = norb ** 2 if pair_space is None else pair_space.n
    zero = np.zeros((Nx, Ny, Nz, nd, nd), dtype=complex)
    return _compute_vertices_flex(zero, zero, inter_k, norb, Nx, Ny, Nz,
                                  pairing_type=pairing_type,
                                  convention=convention,
                                  sc_matrices=sc_matrices, pair_space=pair_space)


def eliashberg_kernel_ir(V_rt_tau, G2_nodes, phi_nodes, axF, beta,
                         V_inst_rt=None, workers=1, pair_blocks=None):
    """Apply the dynamic Eliashberg kernel on sparse IR nodes.

    Mirrors ``eliashberg_kernel_dynamic`` with the phase-twisted FFT
    frequency transforms replaced by the IR node transforms (fused
    fit+evaluate matmuls). The IR transforms are PHYSICAL (G(tau) carries
    its 1/beta, the tau->freq step is the integral over tau), while the
    uniform-grid FFT chain carries one net factor beta; the explicit
    ``beta`` factor here restores the identical operator normalization
    (pinned by test_ir_matvec_matches_uniform_kernel).

    ``V_inst_rt`` (issue #57): the frequency-INDEPENDENT part of the
    pairing vertex (:func:`_instantaneous_vertex`), spatially transformed
    to r, shape (norb, norb, norb, norb, Nx, Ny, Nz). In imaginary time it
    is ``V_inst * delta(tau)`` -- OUT OF the bosonic IR basis, so it must
    never be fitted (``_ir_vertex_to_rtau`` would alias it into an
    uncontrolled smooth function); its tau integral is analytic instead:
    ``integral dtau e^{i w tau} V_inst delta(tau) F(tau) = V_inst F(0)``
    with ``F(0) = (1/beta) sum_nu F(i nu)`` -- the UNREGULARIZED Matsubara
    sum, i.e. the MIDPOINT ``0.5 * (F(0^+) + F(0^-))`` of the tau = 0 jump,
    evaluated exactly through the fermionic basis
    (``axF.u_matsubara_sum``).

    It must NOT be ``u_zero_plus``: that is the one-sided ``F(0^+)``, the
    midpoint PLUS half of the tau-jump. The jump half ANTI-commutes with
    the frequency reversal ``i w -> -i w`` (on IR coefficients the node
    reversal acts as ``c_l -> (-1)^(l+1) c_l``, and ``u_l(0^+)`` mixes both
    parities), so with ``u_zero_plus`` the kernel stops commuting with the
    combined parity operator as soon as the instantaneous vertex is nonzero
    -- i.e. for any model with a CoulombInter term -- and its flat term does
    not converge to the uniform-grid one at any Nmat. The earlier claim that
    "F ~ 1/nu^2, so the equal-time value is continuous" holds only for the
    particular smooth probes the shipped gates drive the kernel with; the
    kernel is a linear operator and must be right on every input.

    The uniform-grid kernel needs no such split: its dense tau grid
    represents the delta as a single bin, which IS the Matsubara sum
    truncated at Nmat.

    With ``pair_blocks`` the retarded and instantaneous vertices share
    the same pair axes and ``G2_nodes`` holds the two Green factors as in
    :func:`eliashberg_kernel_dynamic`.
    """
    xp, F = _pair_amplitude(G2_nodes, phi_nodes, pair_blocks)
    F_coeff = axF.fit_from_freq(F)
    del F
    F_rt = _spatial_ifftn(axF.eval_to_tau(F_coeff), axes=(2, 3, 4),
                          workers=workers)
    if pair_blocks is None:
        prod = -xp.einsum('abcdxyzt,bcxyzt->adxyzt', V_rt_tau, F_rt)
    else:
        prod = _contract_pair_vertex(xp.asarray(V_rt_tau), F_rt, pair_blocks, xp)
    out = axF.tau_to_freq(_spatial_fftn(prod, axes=(2, 3, 4),
                                        workers=workers))
    if V_inst_rt is not None:
        u0 = axF.u_matsubara_sum
        if xp is not np:
            u0 = xp.asarray(u0)
        F0_r = _spatial_ifftn(F_coeff @ u0, axes=(2, 3, 4), workers=workers)
        if pair_blocks is None:
            inst_r = -xp.einsum('abcdxyz,bcxyz->adxyz',
                                xp.asarray(V_inst_rt), F0_r)
        else:
            inst_r = _contract_pair_vertex(xp.asarray(V_inst_rt), F0_r, pair_blocks, xp)
        inst_k = _spatial_fftn(inst_r, axes=(2, 3, 4), workers=workers)
        out = out + inst_k[..., np.newaxis]
    return beta * out


def _load_seed_gap(eli_param, gap_shape, use_ir, axF, nmat):
    """Load an eigenvector-continuation seed from ``[eliashberg]
    seed_eigenvector`` (a ``gap_dynamic.npz`` written by a neighbouring run).

    Returns a flat complex vector matching ``gap_shape`` (C-order, the space
    the kernel operator acts on), or ``None`` when no seed is configured. The
    seed must be on the same uniform Matsubara grid and CellShape as this run
    (fail-fast otherwise); on the IR path the uniform-grid seed gap is refit
    onto the IR fermionic nodes so it lands in the same eigenvector space.
    """
    path = eli_param.get("seed_eigenvector")
    if not path:
        return None
    data = np.load(path)
    gap = np.asarray(data["gap"])   # (norb,norb,Nx,Ny,Nz,Nmat)
    # Fourier-sign provenance gate (issue #133): the seed's k labels must
    # match this run's convention; spatial axes are (2, 3, 4) BEFORE any
    # IR compression. Legacy unmarked seeds pass only if k-even.
    from hwave.solver.rpa import (validate_momentum_convention,
                                  check_momentum_marker)
    check_momentum_marker(data, path)   # unconditional (round-10)
    if "spin_orbital" in data and bool(np.asarray(data["spin_orbital"]).any()):
        # a spin-orbital gap over N orbitals has the shape of a gap over 2N
        # orbitals; it is not a seed of a non-spin-orbital run (issue #284)
        raise ValueError(
            "seed_eigenvector '{}' is a spin-orbital gap (spin_orbital = True); "
            "it cannot seed a run without [mode] enable_spin_orbital.".format(path))
    if gap.ndim != 6:
        raise ValueError(
            "seed_eigenvector '{}' has ndim = {} but a gap file is always "
            "(norb, norb, Nx, Ny, Nz, Nmat); the file is malformed or not "
            "a gap file.".format(path, gap.ndim))
    validate_momentum_convention(data, path, gap, (2, 3, 4),
                                 tuple(gap.shape[2:5]))
    if gap.shape[-1] != nmat:
        raise ValueError(
            "seed_eigenvector has Nmat={} but this run uses Nmat={}; "
            "eigenvector continuation requires the same uniform Matsubara grid "
            "and CellShape.".format(gap.shape[-1], nmat))
    if use_ir:
        gap = _ir_compress(gap, axF, nmat, "seed_gap", drop_constant=False)
    if gap.shape != gap_shape:
        raise ValueError(
            "seed_eigenvector shape {} does not match this run's {}."
            .format(gap.shape, gap_shape))
    return np.ascontiguousarray(gap).astype(complex).ravel()


# The eigenvalue.dat note (and the gap_dynamic.npz ``eigenvalue_seed_branch``
# member) of a seeded shift-invert run, where the seed selects the reported
# eigenpair by its overlap (issue #392 review).
SEED_BRANCH_NOTE = (
    "eigenvalue selection: seed_eigenvector with a shift-invert method -- the "
    "reported eigenpair is the returned channel-matched eigenpair that "
    "overlaps the seed most (the seed-tracked branch), NOT necessarily the "
    "largest real part")


def seed_branch_meta(info):
    """The gap_dynamic.npz member recording a seed-tracked eigenvalue:
    ``{"eigenvalue_seed_branch": SEED_BRANCH_NOTE}`` when
    ``run_leading_eigenproblem``'s ``info_out`` says the seed selected the
    reported eigenpair, else ``{}``."""
    if info and info.get("seed_tracked_branch"):
        return {"eigenvalue_seed_branch": SEED_BRANCH_NOTE}
    return {}


def build_seed(eli_param, pairing_type, norb, kx, ky, kz, gap_shape, use_ir, axF, nmat):
    """The static init_gap form factor broadcast flat over the frequency
    axis (normalized), and the optional eigenvector-continuation seed.

    ``seed_vec`` is an optional eigenvector-continuation seed: a
    ``gap_dynamic.npz`` from a neighbouring run (e.g. the next
    temperature). With ``eigenvalue_method = "arnoldi"`` it is ONLY the
    ARPACK start vector (issue #392): the reported eigenvalue is the largest
    real part, as in an unseeded run. With a shift-invert method it is the
    start vector AND picks the eigenpair that overlaps it (tracking one
    branch of the non-Hermitian kernel). On the IR path the (uniform-grid)
    seed gap is refit onto the IR fermionic nodes so it lives in the same eigenvector
    space.
    """
    from hwave.solver.eliashberg.config import _resolve_init_gap
    from hwave.solver.eliashberg.eigen import _initialize_gap
    init_gap_mode = _resolve_init_gap(eli_param.get("init_gap"), pairing_type)
    sigma_static = _initialize_gap(init_gap_mode, norb, kx, ky, kz)
    phi0 = np.broadcast_to(sigma_static[..., np.newaxis], gap_shape).copy().astype(complex)
    n0 = np.linalg.norm(phi0)
    if n0 > 0:
        phi0 /= n0
    seed_vec = _load_seed_gap(eli_param, gap_shape, use_ir, axF, nmat)
    return phi0, seed_vec


def run_leading_eigenproblem(matvec, gap_shape, eli_param, pairing_type, *, phi0, seed_vec,
                             use_ir, axF, nmat, logger_label="dynamic kernel",
                             parity_leakage_policy="warn", parity_leakage_tol=1.0e-8,
                             info_out=None):
    """Solve for the leading Eliashberg eigenpair of ``matvec`` and gauge-fix
    (and, on the IR path, densify) the resulting gap onto the uniform grid.

    Shared eigen-driver behind the on-site and bond-resolved dynamic
    solvers: the same ``scipy.sparse.linalg.LinearOperator`` +
    ``eliashberg.eigen._solve_leading`` machinery, parity leakage probe / iterate
    projection / ARPACK eigenpair reordering, and gauge fix.

    ``parity_leakage_policy``: ``"warn"`` (default) reproduces the historical
    behaviour -- the cross-sector leakage probe runs only on the
    ``solver_mode="iteration"`` path, and a leaky kernel there falls back to
    an un-projected iteration with a logged warning. ``"refuse"`` runs the
    probe up front, before any solve, on every solver mode, and raises
    ``ValueError`` if the kernel does not commute with the channel's parity
    within tolerance.

    ``parity_leakage_tol`` (float >= 0) is that tolerance, the
    ``[eliashberg] parity_leakage_tol`` key of the bond entries. Its default
    ``1e-8`` is the historical hard-coded threshold, which is what the uniform
    grid reaches; the bond entries raise it to ``2e-2`` under
    ``matsubara_basis = "ir"``, where the IR representation of a uniform-FFT
    archive carries a parity asymmetry of its own decaying as ``Nmat^-2``.
    Under ``"refuse"`` a leakage in the band ``[0.1 * tol, tol)`` is accepted
    with a WARNING.

    Returns ``(lam, gap_w, eigenvalues_all, eigenvalue_match, eigenvalue_note,
    leakage, sector_weights, sector_selection, eigenvalue_selection)``, where
    ``eigenvalue_selection`` names the criterion that produced the reported
    leading eigenvalue (issue #202) -- ``"LR_projected"`` (a symmetry-valid
    projected solve on a conserved channel sector, the num_eigenvalues-
    independent Tc criterion), ``"LM"`` (plain arnoldi, largest magnitude),
    ``"LR"`` (shifted Arnoldi, largest real part), ``"LR_retry"`` (the
    automatic largest-real re-solve when an unprojected ``"LM"`` set held no
    positive channel eigenvalue or could not certify the channel's largest
    real part), ``"dense-LR"`` (the tiny-operator dense largest-real path),
    ``"shift-invert"`` (the seed-tracked branch; without a seed the
    listing and leader come from Arnoldi), ``"iteration"``,
    or ``"not-converged"`` (no certified leader: a failed solve or no
    computed channel eigenpair; ``lam`` is NaN) -- and
    ``leakage`` is the measured
    combined-parity cross-sector leakage as a float, or ``None`` when no probe
    ran (the ``"warn"`` policy on the non-iteration solver modes),
    ``sector_weights`` is ``gap_sector_weights`` of the returned uniform-grid
    ``gap_w``, and ``sector_selection`` is the sector this run selected in --
    ``"channel"`` (the channel's even-frequency sector),
    ``"combined_parity"`` (the wider antisymmetry sector, used when the kernel
    does not conserve the frequency parity) or ``"none"``. On the iteration
    path it is the sector the iterates were projected onto; on the eigenvalue
    solver family it is the class ``_reorder_eigenpairs_by_parity_dynamic``
    matched with (the channel by construction for ``"LR_projected"``) -- and
    therefore what the ``match`` column of ``eigenvalue.dat`` means.

    ``info_out`` (a dict, optional) is updated with ``eigen_converged``
    (bool), ``seed_tracked_branch`` (bool: a seeded shift-invert run whose
    seed selected the reported eigenpair, see ``SEED_BRANCH_NOTE``),
    ``n_iter``, ``two_cycle`` and the resolved ``spectral_shift`` of
    the power iteration (``None`` for the eigenvalue solver family), and
    ``no_channel_state`` (bool: the solve worked, but no state it computed
    belongs to the channel, unlike a failed solve). The
    return arity is unchanged on purpose. ``eigen_converged`` is False in
    four cases, all with ``lam`` = NaN: a power iteration
    (``solver_mode = "iteration"``) that did not converge -- by the
    iteration cap, a detected sign-alternating two-cycle (a negative
    dominant eigenvalue) or a failed Rayleigh check -- with ``gap_w`` its
    last iterate; a power iteration that converged to a state without more
    than half of its weight in the channel (``eigenvalue_selection =
    "not-converged"``), which says nothing about the channel's leader; a
    failed eigenvalue solve (``eigenvalue_selection =
    "not-converged"``), with a placeholder ``gap_w``; and an eigenvalue
    run (any method, seeded or not) in which no computed eigenpair passed
    the requested even-frequency channel match
    (``sector_selection = "none"``, ``eigenvalue_selection =
    "not-converged"``), with ``gap_w`` a computed eigenvector not certified
    for the channel; this includes an exactly zero kernel whose channel has
    no states or whose run tracks a seed. None of these ``gap_w`` is the
    channel's eigenvector.
    A converged iteration reports the SIGNED Rayleigh eigenvalue of its
    iterate. Without an ``[eliashberg] spectral_shift`` the iteration runs
    with ``spectral_shift = "auto"`` (``"none"`` keeps it unshifted).
    """
    from scipy.sparse.linalg import LinearOperator
    from hwave.solver.eliashberg.static import DEFAULT_SOLVER_MODE
    from hwave.solver.eliashberg.output import (
        _last_iterate_text, _no_step_ran, _seed_mode_text, _shifted_eigenvalue_note,
        _unconverged_iteration_cause, _unconverged_iteration_remedy)
    from hwave.solver.eliashberg.eigen import _resolve_spectral_shift, _solve_leading

    if parity_leakage_policy not in ("warn", "refuse"):
        raise ValueError("parity_leakage_policy must be 'warn' or 'refuse', got {!r}"
                         .format(parity_leakage_policy))
    try:
        tol_ok = parity_leakage_tol is not None \
            and np.isfinite(float(parity_leakage_tol)) and float(parity_leakage_tol) >= 0.0
    except (TypeError, ValueError):
        tol_ok = False
    if not tol_ok:
        raise ValueError("parity_leakage_tol must be a finite number >= 0, got {!r}"
                         .format(parity_leakage_tol))
    parity_leakage_tol = float(parity_leakage_tol)
    # the measured probe value, reported to the caller so the outputs can
    # record it; stays None when no probe runs on this path
    leakage = None

    vec_size = int(np.prod(gap_shape))
    solver_mode = eli_param.get("solver_mode", DEFAULT_SOLVER_MODE)
    eigenvalue_method = eli_param.get("eigenvalue_method", "arnoldi")
    num_eigenvalues = eli_param.get("num_eigenvalues", 10)
    max_iter = read_max_iter(eli_param)
    # whether the seed orders the eigenpairs by its overlap (shift-invert
    # only; on the arnoldi path it is the start vector alone, issue #392)
    seed_orders = seed_vec is not None and eigenvalue_method != "arnoldi"
    alpha = eli_param.get("alpha", 0.5)
    tol = eli_param.get("convergence_tol", 1.0e-5)

    def make_operator():
        return LinearOperator((vec_size, vec_size), matvec=matvec, dtype=complex), vec_size

    if parity_leakage_policy == "refuse":
        A_probe, _ = make_operator()
        leakage = _parity_leakage(A_probe, gap_shape, pairing_type)
        if leakage > parity_leakage_tol:
            raise ValueError(
                "the {} does not commute with the combined parity (cross-sector leakage "
                "{:.2e} > parity_leakage_tol = {:.2e}); the direct-term pairing kernel is the "
                "physical kernel only on a definite-parity subspace, so this run is refused. "
                "Likely causes: an asymmetric susceptibility archive, an IR fit error, or an "
                "inconsistent S/C and chi pair. Remedies: use matsubara_basis = 'uniform', "
                "tighten ir_tol / raise ir_wmax, regenerate the archive at a larger Nmat, or "
                "raise [eliashberg] parity_leakage_tol if this leakage is acceptable."
                .format(logger_label, leakage, parity_leakage_tol))
        if parity_leakage_tol > 0.0 and leakage >= 0.1 * parity_leakage_tol:
            logger.warning(
                "The %s commutes with the combined parity only to %.2e, within a decade of "
                "parity_leakage_tol = %.2e; the '%s' eigenvalue carries that much "
                "cross-sector contamination.",
                logger_label, leakage, parity_leakage_tol, pairing_type)

    # Map [eliashberg] controls to the _solve_leading solver_mode string,
    # exactly as calc_eliashberg does for the static path.
    eigenvalue_match = None
    # Mirrors sc.calc_eliashberg's eigenvalue_note (review fix I-2): when
    # spectral_shift is active on this power-iteration path, the value
    # written below is the SIGNED eigenvalue of the shifted-and-subtracted-
    # back kernel rather than the unshifted UNSIGNED iterate norm, and that
    # meaning change must be labelled in the output, not just logged.
    eigenvalue_note = None
    # The sector this run selected in: the one the power iteration projected
    # its iterates onto, or -- on the eigenvalue solver family -- "channel"
    # when a computed eigenpair belongs to the channel.
    sector_selection = "none"
    # Which selection criterion produced the reported leading eigenvalue, for
    # the outputs (issue #202): "LR_projected" (projected solve on a conserved
    # channel sector), "LM" (plain arnoldi, largest magnitude), "LR" (shifted
    # Arnoldi, largest real part), "LR_retry" (the automatic largest-real
    # re-solve when an unprojected LM set held no positive channel eigenvalue),
    # "dense-LR" (the tiny-operator dense path), "shift-invert", or "iteration".
    eigenvalue_selection = None
    # the eigenvalue solver family either returns eigenpairs or raises, so
    # only the power iteration can end without one (see info_out)
    eigen_converged = True
    iter_record = {}
    # weight of a converged iterate that does not belong to the channel
    iter_foreign_weight = None
    # True when the seed selected the reported eigenpair (shift-invert only)
    seed_tracked_branch = False
    if seed_vec is not None and solver_mode == "iteration":
        logger.info(
            "%s: solver_mode = \"iteration\" ignores seed_eigenvector (the "
            "iteration starts from init_gap).", logger_label)
    if solver_mode == "iteration":
        # Mirror the static _solve_iteration: project every iterate onto the
        # requested sector so numerical noise cannot let the power iteration
        # drift into another one. A projection only yields an eigenpair of the
        # kernel when the sector it projects onto is an invariant subspace, so
        # probe before projecting, and use the widest sector that qualifies:
        #   channel (even-frequency) -> combined parity -> none.
        if leakage is None:              # not already measured by "refuse"
            A_probe, _ = make_operator()
            leakage = _parity_leakage(A_probe, gap_shape, pairing_type)
        A_probe, _ = make_operator()
        channel_leakage = _channel_leakage(A_probe, gap_shape, pairing_type)
        if channel_leakage is None:
            # the sector does not exist on this grid, so there is no gap to
            # iterate for; say why instead of failing later on an empty seed
            raise ValueError(
                "the '{}' even-frequency sector is empty on this k grid "
                "(every k is its own inverse); use a grid with at least one "
                "momentum axis of 3 or more points, or the singlet channel"
                .format(pairing_type))
        if _channel_projection_is_valid(channel_leakage, parity_leakage_tol):
            sector_selection = "channel"

            def project_fn(flat):
                return _project_parity_dynamic(
                    flat.reshape(gap_shape), pairing_type).ravel()
            # Project + normalize the seed, raising if it has no in-sector
            # component (matches eliashberg.eigen._solve_iteration's guard).
            phi0 = _project_seed_dynamic(phi0, pairing_type)
        elif leakage <= parity_leakage_tol:
            sector_selection = "combined_parity"
            logger.warning(
                "frequency parity is not a symmetry of the kernel (channel "
                "leakage %.2e); the power iteration for the '%s' channel runs "
                "in the combined-parity sector, and its result is reported "
                "only if more than half of its weight is in the channel; see "
                "gap_sector_weights",
                channel_leakage, pairing_type)

            def project_fn(flat):
                return _project_combined_parity_dynamic(
                    flat.reshape(gap_shape), pairing_type).ravel()
            phi0 = _project_seed_combined_dynamic(phi0, pairing_type)
        else:
            sector_selection = "none"
            logger.warning(
                "Dynamic Eliashberg kernel does not commute with parity "
                "(cross-sector leakage %.2e); parity projection for the '%s' "
                "channel is disabled and the un-projected iteration is used.",
                leakage, pairing_type)
            project_fn = None
        # spectral_shift is honoured on the power-iteration path too: with a
        # repulsive-dominant kernel (negative dominant eigenvalue) the iterate
        # flips sign every step and the loop can never converge; iterating on
        # K + sigma*I fixes that and eliashberg.eigen._solve_leading subtracts sigma back, so
        # the eigenvalue below is still the signed eigenvalue of K.
        # An absent spectral_shift means "auto" here (eliashberg.eigen._resolve_spectral_shift);
        # "none" keeps the historical unshifted iteration.
        iteration_spectral_shift = _resolve_spectral_shift(
            eli_param.get("spectral_shift"), "iteration")
        eigenvalue, sigma_flat, info = _solve_leading(
            make_operator, vec_size, "iteration",
            max_iter=max_iter, convergence_tol=tol, alpha=alpha,
            init_vec=phi0.ravel(), project_fn=project_fn,
            spectral_shift=iteration_spectral_shift)
        eigenvalues_all = None
        eigenvalue_selection = "iteration"
        eigen_converged = bool(info.get("converged"))
        iter_record = {"n_iter": info.get("n_iter"),
                       "two_cycle": bool(info.get("two_cycle", False)),
                       "seed_is_eigenvector": bool(
                           info.get("seed_is_eigenvector", False)),
                       "eigenvalue_kind": info.get("eigenvalue_kind"),
                       "seed_eigenvalue": info.get("seed_eigenvalue"),
                       "spectral_shift": iteration_spectral_shift}
        # The value is the SIGNED Rayleigh eigenvalue of the original dynamic
        # kernel when the run converged, and NaN otherwise; the shared note
        # says which, so eigenvalue.dat cannot be misread. An unshifted
        # converged run (spectral_shift = "none") keeps the historical
        # note-free file.
        if iteration_spectral_shift is not None or not eigen_converged:
            eigenvalue_note = _shifted_eigenvalue_note(
                "iteration", iteration_spectral_shift,
                eigen_converged, info.get("n_iter"), info,
                kernel_label="dynamic kernel")
        if eigen_converged:
            # The iteration converges to the leading state of the sector it
            # iterates in. That state is the channel's leader only if it
            # belongs to the channel (always so in the channel's own sector);
            # otherwise the leader is a smaller eigenvalue the iteration
            # cannot see (issue #404).
            iter_foreign_weight = _foreign_channel_weight(
                sigma_flat, gap_shape, pairing_type,
                ir_axis=axF if use_ir else None, nmat=nmat)
            if iter_foreign_weight is not None:
                eigen_converged = False
                eigenvalue_selection = "not-converged"
                eigenvalue_note = (
                    "eigenvalue: the power iteration converged to Re(lambda) "
                    "= {:.6g}, a state with weight {:.4g} in the '{}' "
                    "channel's even-frequency sector (a state of the channel "
                    "has more than 1/2); the channel's eigenvalue was not "
                    "determined (NaN below); use solver_mode='eigenvalue'"
                    .format(float(np.real(eigenvalue)), iter_foreign_weight,
                            pairing_type))
    else:
        # "eigenvalue" / "both": use the ARPACK/shift-invert eigen family.
        # Note: "both" degrades to eigenvalue-only here (the static path also
        # runs a power-iteration leg); the ARPACK leading pair is returned.
        if solver_mode == "both":
            logger.warning(
                "Dynamic solver_mode='both' runs the eigenvalue leg only; "
                "the power-iteration cross-check is skipped.")
        eigen_shift = _resolve_spectral_shift(
            eli_param.get("spectral_shift"), "eigenvalue")

        # A target-nearest set gives no bound on the real parts it omits.
        # Without a continuation seed the contract is the channel leader,
        # so go directly to Arnoldi LR instead of computing and discarding
        # a shifted listing (#439). Keep the original input validation.
        sigma_shift = eli_param.get("sigma_shift")
        if seed_vec is None and eigenvalue_method.startswith("shift-invert-"):
            from hwave.solver.eliashberg.config import _validate_spectral_shift
            _validate_spectral_shift(eigen_shift, eigenvalue_method)
            solver = eigenvalue_method.removeprefix("shift-invert-")
            if solver not in _LINEAR_SOLVER_VECS:
                raise ValueError("Unknown linear solver: {}".format(solver))
            eigenvalue_note = (
                "eigenvalue selection: {} without a seed cannot certify the "
                "channel leader from a target-nearest listing. Using Arnoldi "
                "for the largest real parts instead (sigma_shift ignored)."
                .format(eigenvalue_method))
            logger.warning("%s: %s", logger_label, eigenvalue_note)
            eigenvalue_method = "arnoldi"
            eigen_shift = "auto"
            sigma_shift = None

        # Issue #202: when the kernel CONSERVES the channel's even-frequency
        # sector, ARPACK's plain which='LM' (largest MAGNITUDE) set can miss the
        # channel's small positive Tc eigenvalue behind larger-real opposite-
        # sector modes, and the reported value would then depend on
        # num_eigenvalues. The fix is a symmetry-valid PROJECTED solve on that
        # sector (its largest-real eigenpair is num_eigenvalues-independent),
        # mirroring what the power iteration does with project_fn. Seeded
        # shift-invert still tracks a branch of the full kernel.
        #
        # Issue #392: on the arnoldi path an eigenvector-continuation seed
        # (seed_eigenvector, hwave_tsweep's seed_gap) is ONLY the ARPACK
        # start vector. It must not change which eigenvalue is reported (the
        # largest real part, #316), so a seeded arnoldi run takes exactly the
        # unseeded path -- projected solve, the shared driver's LM -> LR
        # re-solve, and the "no positive channel eigenvalue" re-solve. Only
        # shift-invert keeps the seed's historical role of ordering the
        # eigenpairs by their overlap with it (seed_orders).
        arnoldi_start = (seed_vec if seed_vec is not None
                         and eigenvalue_method == "arnoldi" else None)
        if arnoldi_start is not None:
            logger.info(
                "%s: seed_eigenvector is used only as the ARPACK start vector; "
                "the reported eigenvalue is the largest real part, as in an "
                "unseeded run.", logger_label)
        elif seed_orders:
            logger.info(
                "%s: seed_eigenvector with eigenvalue_method = %r: the "
                "reported eigenpair is the returned one that overlaps the "
                "seed most (the seed-tracked branch), not necessarily the "
                "largest real part.", logger_label, eigenvalue_method)
        # The probe decides whether a projected solve is valid. The
        # weight threshold on unprojected eigenpairs is independent.
        channel_valid = False
        if eigenvalue_method == "arnoldi":
            A_probe, _ = make_operator()
            channel_valid = _channel_projection_is_valid(
                _channel_leakage(A_probe, gap_shape, pairing_type), parity_leakage_tol)

        if channel_valid:
            # Projected solve: the kernel on the channel sector's own
            # coordinates, largest real part (certified by the shared driver);
            # the listing is the sector's which='LM' set (or its which='LR'
            # set with a user spectral_shift or after the driver's re-solve).
            # sector_selection is the channel by construction.
            eigenvalue, sigma_flat, info = _solve_channel_projected(
                matvec, vec_size, gap_shape, pairing_type, num_eigenvalues,
                spectral_shift=eigen_shift, start_vec=arnoldi_start)
            eigenvalues_all = info.get("eigenvalues")
            vecs_all = info.get("eigenvectors")
            if eigenvalues_all is not None and vecs_all is not None:
                eigenvalues_all, vecs_all, eigenvalue_match, sector_selection = \
                    _reorder_eigenpairs_by_parity_dynamic(
                        eigenvalues_all, vecs_all, gap_shape, pairing_type)
                eigenvalue = eigenvalues_all[0]
                sigma_flat = vecs_all[:, 0]
            # a failed projected solve keeps its "not-converged" label
            eigenvalue_selection = (
                "not-converged"
                if info.get("selection") == "not-converged"
                or not np.isfinite(float(np.real(eigenvalue)))
                else "LR_projected")
            # what the rows of the listing are: the label stays
            # "LR_projected" whichever set the sector solve returned
            if eigenvalue_selection == "LR_projected":
                listing_note = _projected_listing_note(
                    info, 0 if eigenvalues_all is None
                    else len(eigenvalues_all), pairing_type,
                    eigen_shift)
                if listing_note:
                    eigenvalue_note = (
                        listing_note if not eigenvalue_note
                        else eigenvalue_note + "\n" + listing_note)
        else:
            # Unprojected solve: the general multi-orbital case (the kernel does
            # not conserve the channel) or a seeded shift-invert run. The channel
            # leader is the first parity match of the returned set. A plain
            # which='LM' set is re-solved ONCE with spectral_shift="auto"
            # (which='LR') when the shared driver's global bound fails, when
            # it holds no positive channel eigenvalue, or when its channel
            # leader fails the per-channel bound (Re < the set's smallest
            # |lambda|; review I1, below). A spectral shift already
            # used which='LR', and seeded shift-invert is not
            # an LM solve, so neither is re-solved. A seeded arnoldi run is
            # re-solved like an unseeded one (issue #392), the seed staying
            # its start vector.
            retry_eligible = (eigen_shift is None
                              and eigenvalue_method == "arnoldi")
            eigenvalue, sigma_flat, info = _solve_leading(
                make_operator, vec_size, eigenvalue_method,
                num_eigenvalues=num_eigenvalues,
                sigma_shift=sigma_shift,
                spectral_shift=eigen_shift,
                seed_vec=seed_vec if seed_orders else None,
                warn_negative_leading=not retry_eligible,
                start_vec=arnoldi_start)
            eigenvalues_all = info.get("eigenvalues")
            vecs_all = info.get("eigenvectors")
            # Promote the eigenpair in the channel's sector so the reported
            # leading lambda is the physical singlet/triplet solution, not
            # ARPACK's raw largest-|lambda|. The leader's class labels the
            # match column of eigenvalue.dat, so it travels with the outputs.
            if eigenvalues_all is not None and vecs_all is not None:
                eigenvalues_all, vecs_all, eigenvalue_match, sector_selection = \
                    _reorder_eigenpairs_by_parity_dynamic(
                        eigenvalues_all, vecs_all, gap_shape, pairing_type,
                        ir_axis=axF if use_ir else None, nmat=nmat,
                        null_operator=info.get("null_operator", False))
                eigenvalue = eigenvalues_all[0]
                sigma_flat = vecs_all[:, 0]
            # The criterion _solve_leading actually used (issue #202 review:
            # read it, do not infer -- the tiny-operator dense path is a
            # largest-real solve, not "LM").
            eigenvalue_selection = info.get("selection")
            if eigenvalue_selection == "LR_retry":
                # the shared driver's LM set could not contain the largest
                # real part and it re-solved for it; say so in the file
                retry_note = (
                    "eigenvalue selection: which='LM' with num_eigenvalues={} "
                    "could not contain the largest real part (largest "
                    "Re(lambda) found = {:.4g} < smallest |lambda| found = "
                    "{:.4g}); the values below come from a second solve with "
                    "spectral_shift='auto' (largest real part)".format(
                        num_eigenvalues, info.get("lm_max_real", float("nan")),
                        info.get("lm_min_abs", float("nan"))))
                eigenvalue_note = (retry_note if not eigenvalue_note
                                   else eigenvalue_note + "\n" + retry_note)

            if (eigenvalue_selection == "LM" and not seed_orders
                    and eigenvalues_all is not None):
                vals_arr = np.asarray(eigenvalues_all)
                scale = float(np.max(np.abs(vals_arr))) if vals_arr.size else 0.0
                neg_tol = 1.0e-8 * max(1.0, scale)
                no_match = (sector_selection == "none"
                            or eigenvalue_match is None
                            or not bool(np.any(eigenvalue_match)))
                leading_re = float(np.real(eigenvalue))
                # The per-channel form of the LM bound (review I1): every
                # eigenvalue outside the LM set has |lambda| <= m_min, hence
                # Re(lambda) <= m_min, so the channel-matched leader is the
                # channel's largest real part only when its own real part is
                # >= m_min. The shared driver's bound certifies the largest
                # real part of the WHOLE operator, which on this unprojected
                # path can belong to another sector.
                m_min = (float(np.min(np.abs(vals_arr))) if vals_arr.size
                         else 0.0)
                tol_c = 1.0e-10 * max(1.0, scale)
                negative = leading_re < -neg_tol
                uncertified = (not no_match and not negative
                               and leading_re < m_min - tol_c)
                if no_match or negative or uncertified:
                    if uncertified:
                        logger.warning(
                            "%s: arnoldi (which='LM', num_eigenvalues=%d): the "
                            "'%s' channel leader Re(lambda) = %.4g is below the "
                            "smallest magnitude found, %.4g, so a channel "
                            "eigenvalue with a larger real part may lie outside "
                            "the computed set; re-solving with spectral_shift = "
                            "\"auto\" (largest real part) -- set [eliashberg] "
                            "spectral_shift = \"auto\" or raise num_eigenvalues "
                            "to avoid the extra solve",
                            logger_label, num_eigenvalues, pairing_type,
                            leading_re, m_min)
                    elif no_match:
                        logger.warning(
                            "%s: arnoldi (which='LM', num_eigenvalues=%d) "
                            "returned no eigenpair that belongs to the '%s' "
                            "channel; re-solving with spectral_shift = "
                            "\"auto\" (largest real part) -- set [eliashberg] "
                            "spectral_shift = \"auto\" or raise "
                            "num_eigenvalues to avoid the extra solve",
                            logger_label, num_eigenvalues, pairing_type)
                    else:
                        logger.warning(
                            "%s: arnoldi (which='LM', num_eigenvalues=%d) "
                            "returned no positive '%s' eigenvalue (leading "
                            "Re(lambda) = %.4g); re-solving with spectral_shift "
                            "= \"auto\" (largest real part) -- set [eliashberg] "
                            "spectral_shift = \"auto\" to avoid the extra "
                            "solve",
                            logger_label, num_eigenvalues, pairing_type,
                            leading_re)
                    # the first solve's eigenvectors (ARPACK's and their
                    # reordered copy) are replaced by the re-solve's: drop
                    # them so they are not held through it (issue #393)
                    vecs_all = sigma_flat = info = vals_arr = None
                    eigenvalue, sigma_flat, info = _solve_leading(
                        make_operator, vec_size, eigenvalue_method,
                        num_eigenvalues=num_eigenvalues,
                        sigma_shift=eli_param.get("sigma_shift"),
                        spectral_shift="auto",
                        start_vec=arnoldi_start)
                    eigenvalues_all = info.get("eigenvalues")
                    vecs_all = info.get("eigenvectors")
                    if eigenvalues_all is not None and vecs_all is not None:
                        eigenvalues_all, vecs_all, eigenvalue_match, \
                            sector_selection = \
                            _reorder_eigenpairs_by_parity_dynamic(
                                eigenvalues_all, vecs_all, gap_shape, pairing_type,
                                ir_axis=axF if use_ir else None, nmat=nmat)
                        eigenvalue = eigenvalues_all[0]
                        sigma_flat = vecs_all[:, 0]
                    # No further bound is needed: the re-solve returns the
                    # largest REAL parts of the operator, so every eigenvalue
                    # outside the set has Re <= the set's smallest real part
                    # <= the channel leader's; a set without a channel match
                    # is the no-channel NaN below.
                    # the selection the second solve actually used: "LR" (or
                    # the dense fallback) is a successful re-solve; a failed
                    # one is the "not-converged" NaN sentinel and keeps that
                    # label, with no note claiming the values come from it
                    retry_selection = info.get("selection")
                    retry_failed = (retry_selection == "not-converged"
                                    or not np.isfinite(
                                        float(np.real(eigenvalue))))
                    if retry_failed:
                        eigenvalue_selection = "not-converged"
                    else:
                        eigenvalue_selection = (
                            "LR_retry" if retry_selection == "LR"
                            else retry_selection)
                        if uncertified:
                            retry_note = (
                                "eigenvalue selection: which='LM' with "
                                "num_eigenvalues={} could not certify the '{}' "
                                "channel's largest real part (channel leader "
                                "Re(lambda) = {:.4g} < smallest |lambda| found "
                                "= {:.4g}); the values below come from a second "
                                "solve with spectral_shift='auto' (largest real "
                                "part)".format(num_eigenvalues, pairing_type,
                                               leading_re, m_min))
                        elif no_match:
                            retry_note = (
                                "eigenvalue selection: which='LM' with "
                                "num_eigenvalues={} returned no eigenpair that "
                                "belongs to the '{}' channel; the values below "
                                "come from a second solve with "
                                "spectral_shift='auto' (largest real "
                                "part)".format(num_eigenvalues, pairing_type))
                        else:
                            retry_note = (
                                "eigenvalue selection: which='LM' with "
                                "num_eigenvalues={} returned no positive '{}' "
                                "eigenvalue (Re(lambda) = {:.4g}); the values "
                                "below come from a second solve with "
                                "spectral_shift='auto' (largest real "
                                "part)".format(num_eigenvalues, pairing_type,
                                               leading_re))
                        eigenvalue_note = (
                            retry_note if not eigenvalue_note
                            else eigenvalue_note + "\n" + retry_note)

    # The full-space null-operator vectors are random placeholders. One
    # can have majority channel weight by chance, but cannot identify a
    # branch by its overlap with the seed. A projected zero is different:
    # its entire space belongs to the requested channel.
    if seed_orders and eigenvalue_selection == "null-operator":
        eigenvalue_match = np.zeros(len(eigenvalues_all), dtype=bool)
        sector_selection = "none"

    no_channel_pair = False
    if (solver_mode != "iteration" and sector_selection == "none"
            and np.isfinite(float(np.real(eigenvalue)))):
        # This includes a listing with only an odd-frequency partner of
        # the requested combined sign. It cannot certify a leader, even
        # for seeded shift-invert (#392, #404).
        no_channel_pair = True
        eigenvalue = complex(np.nan, np.nan)
        eigen_converged = False
        if eigenvalue_selection == "null-operator":
            logger.warning(
                "%s: the kernel is exactly zero, so its eigenvectors are "
                "arbitrary placeholders: %s (NaN, eigen_converged = false).",
                logger_label,
                "the seed eigenvector has no branch to track" if seed_orders
                else "none of them belongs to the '{}' channel, which may "
                     "have no states on this k mesh and orbital set".format(
                         pairing_type))
        else:
            logger.warning(
                "%s: no computed eigenpair passed the '%s' channel match "
                "(more than half the weight in the channel). No "
                "channel-certified leading eigenvalue is reported "
                "(NaN, eigen_converged = false). Increase num_eigenvalues%s "
                "or check the kernel's symmetries.",
                logger_label, pairing_type,
                " or move sigma_shift near the channel's eigenvalue"
                if str(eigenvalue_method).startswith("shift-invert") else "")
    if (seed_orders and solver_mode != "iteration" and not no_channel_pair
            and np.isfinite(float(np.real(eigenvalue)))):
        # a seeded shift-invert run: the seed picked the reported eigenpair,
        # so the outputs say it is the seed-tracked branch
        seed_tracked_branch = True
        eigenvalue_note = (SEED_BRANCH_NOTE if not eigenvalue_note
                           else eigenvalue_note + "\n" + SEED_BRANCH_NOTE)
    if no_channel_pair:
        # nothing certified for the channel is reported: label the run as the
        # failed case whatever criterion the solve used ("LM", "LR_retry",
        # "shift-invert", "null-operator", ...), never a solve label next to
        # a NaN
        eigenvalue_selection = "not-converged"
    # The reported value is the largest real part, whichever member of a
    # conjugate pair is listed first below.
    lam = float(np.real(eigenvalue))
    # Break the tie only in the final listing, after any retry. Seeded
    # shift-invert selects by overlap and may deliberately track either gap.
    pair_note = None
    if (solver_mode != "iteration" and eigen_converged and np.isfinite(lam)
            and not seed_orders):
        if _leading_conjugate_pair(eigenvalues_all, eigenvalue_match):
            if eigenvalue.imag < 0:
                # Both match flags are true. Only the selected vector is kept.
                eigenvalues_all[[0, 1]] = eigenvalues_all[[1, 0]]
                sigma_flat = vecs_all[:, 1]
            pair_note = ("The leading channel eigenvalues form a complex-conjugate "
                         "pair to numerical precision. The gap corresponds to the "
                         "member with positive imaginary part, listed first.")
        elif _leading_conjugate_pair(eigenvalues_all, eigenvalue_match,
                                     rtol=_CONJUGATE_PAIR_LOOSE_RTOL):
            pair_note = ("The leading channel eigenvalues look like a complex-"
                         "conjugate pair. They agree within {:g} (relative) "
                         "but not within {:g}. Their order is kept, so round-off may "
                         "decide which member's gap is written.".format(
                             _CONJUGATE_PAIR_LOOSE_RTOL, _CONJUGATE_PAIR_RTOL))
    if pair_note is not None:
        logger.warning("%s: %s", logger_label, pair_note)
        eigenvalue_note = (pair_note if not eigenvalue_note
                           else eigenvalue_note + "\n" + pair_note)
    if solver_mode != "iteration" and not np.isfinite(lam):
        # the eigenvalue solver's largest-real-part solve failed on an
        # operator too large for the dense fallback (eliashberg.eigen._solve_leading)
        eigen_converged = False
    if not eigen_converged and solver_mode != "iteration" and no_channel_pair:
        lam = float("nan")
    elif not eigen_converged and solver_mode != "iteration":
        lam = float("nan")
        logger.warning(
            "%s: the eigenvalue solver could not determine the largest real "
            "part; the leading eigenvalue is reported as NaN with "
            "eigen_converged = false and the gap is NOT its eigenvector.",
            logger_label)
    elif iter_foreign_weight is not None:
        logger.warning(
            "%s: the power iteration converged to Re(lambda) = %.6g, whose gap "
            "has weight %.4g in the '%s' channel's even-frequency sector (a "
            "state of the channel has more than 1/2), so it is not the "
            "channel's eigenvalue; NaN is reported with eigen_converged = "
            "false. Use solver_mode = \"eigenvalue\".",
            logger_label, lam, iter_foreign_weight, pairing_type)
        lam = float("nan")
    elif not eigen_converged and iter_record.get("seed_is_eigenvector"):
        lam = float("nan")
        logger.warning(
            "%s: no power iteration ran: %s. The leading eigenvalue is reported "
            "as NaN with eigen_converged = false and the returned gap is the "
            "initial one. Use solver_mode = \"eigenvalue\" or another init_gap.",
            logger_label, _seed_mode_text(iter_record))
    elif not eigen_converged and _no_step_ran(iter_record):
        lam = float("nan")
        logger.warning(
            "%s: no power iteration ran (max_iter = %d). The leading eigenvalue "
            "is reported as NaN with eigen_converged = false and the returned "
            "gap is the initial one. Raise max_iter or use solver_mode = "
            "\"eigenvalue\".", logger_label, iter_record["n_iter"])
    elif not eigen_converged:
        lam = float("nan")
        logger.warning(
            "%s: the power iteration %s; the leading "
            "eigenvalue is reported as NaN with eigen_converged = false and "
            "the returned gap is %s. Use %s.",
            logger_label,
            _unconverged_iteration_cause(iter_record, iter_record.get("n_iter")),
            _last_iterate_text(iter_record),
            _unconverged_iteration_remedy(iter_record))
    else:
        logger.info("%s leading eigenvalue lambda = %.6f", logger_label, lam)
    if info_out is not None:
        info_out.update({"eigen_converged": bool(eigen_converged),
                         "seed_tracked_branch": bool(seed_tracked_branch),
                         "no_channel_state": bool(
                             no_channel_pair or iter_foreign_weight is not None),
                         "n_iter": iter_record.get("n_iter"),
                         "two_cycle": bool(iter_record.get("two_cycle", False)),
                         "spectral_shift": iter_record.get("spectral_shift")})

    # --- Outputs ---
    # Gauge-fix the eigenvector (deterministic phase/normalization) so the
    # written gap is reproducible across runs and linear-algebra backends.
    gap_w = _fix_gauge(np.asarray(sigma_flat).reshape(gap_shape))
    if use_ir:
        # Densify the node-resolved gap back to the run's uniform grid so
        # the output format/metadata is IDENTICAL to the uniform path (the
        # gauge was fixed on nodes; re-fix after densification so the pivot
        # convention refers to the written array). The bare vertex gives the
        # gap a frequency-independent part, which needs its own term. The npz
        # records the IR provenance (design Sec. 3.2).
        gap_w = _fix_gauge(axF.nodes_to_uniform_with_constant(
            gap_w, nmat, label="gap on the uniform grid"))
    sector_weights = gap_sector_weights(gap_w)
    channel_label = ("even_k_even_w" if pairing_type == "singlet"
                     else "odd_k_even_w")
    channel_weight = sector_weights[channel_label]
    logger.info("leading '%s' gap: %s weight %.6g",
                pairing_type, channel_label, channel_weight)
    if channel_weight < 0.999:
        logger.warning(
            "the returned gap is not a pure %s even-frequency state: %s weight "
            "%.6g (sector weights %s)", pairing_type, channel_label,
            channel_weight,
            "  ".join("{}={:.6g}".format(k, sector_weights[k])
                      for k in _SECTOR_LABELS))
    return (lam, gap_w, eigenvalues_all, eigenvalue_match, eigenvalue_note,
            None if leakage is None else float(leakage), sector_weights,
            sector_selection, eigenvalue_selection)


#: name of the per-eigenvalue match column, by the sector the run selected in.
#: ``None`` is the historical, unqualified label kept for callers that do not
#: say which sector they matched -- a ``1`` under it is ambiguous, which is
#: exactly what issue #209 removed from the solver.
_MATCH_COLUMN = {
    "channel": "match(1=channel even-frequency sector)",
    "combined_parity": "match(1=combined-parity sector; "
                       "no even-frequency eigenpair)",
    None: "match(1=channel-parity)",
}


def write_eigenvalue_file(path, lam, eigenvalues_all, eigenvalue_match, note,
                          header_lines=(), sector_weights=None,
                          selection=None, eigenvalue_selection=None,
                          eigen_converged=None):
    """Write the ``eigenvalue.dat`` leading-eigenvalue-and-spectrum file.

    ``header_lines`` are written as additional ``# ...`` lines right after
    the fixed first header line and before ``note`` -- e.g. the dynamic
    solver's ``zero_chi_s``/``zero_chi_c`` diagnostic-flag line.

    ``sector_weights`` (a ``gap_sector_weights`` dict) adds one more header
    line, ``# gap_sector_weights even_k_even_w=... ...``, right after them, and
    ``selection`` (``run_leading_eigenproblem``'s ``sector_selection``) adds
    ``# sector_selection=<channel|combined_parity|none>`` after that.
    ``eigenvalue_selection`` (issue #202), when not ``None``, adds
    ``# eigenvalue_selection: <LR_projected|LM|LR|LR_retry|dense-LR|shift-invert|iteration|not-converged>``
    after that.

    The match column indicates channel weight above one half. The writer
    also accepts historical combined-parity listings.

    ``eigen_converged`` (bool), when not ``None``, adds
    ``# eigen_converged=<true|false>`` right after the fixed first header
    line. ``false``: the leading value below is NaN (no eigenvalue) and the
    matching gap is not the channel's eigenvector -- the last iterate of a
    power iteration that did not converge, a placeholder of a failed
    eigenvalue solve, or a computed eigenvector not certified for the
    channel when no computed eigenpair passed the channel's match.
    """
    with open(path, "w") as fw:
        fw.write("# Dynamic Eliashberg leading eigenvalue\n")
        if eigen_converged is not None:
            fw.write("# eigen_converged={}\n".format(
                str(bool(eigen_converged)).lower()))
        for line in header_lines:
            fw.write("# {}\n".format(line))
        if sector_weights is not None:
            fw.write("# gap_sector_weights {}\n".format(
                " ".join("{}={:.6f}".format(label,
                                            float(sector_weights[label]))
                         for label in _SECTOR_LABELS)))
        if selection is not None:
            fw.write("# sector_selection={}\n".format(selection))
        if eigenvalue_selection is not None:
            fw.write("# eigenvalue_selection: {}\n".format(eigenvalue_selection))
        if note:
            for line in str(note).splitlines():
                fw.write("# {}\n".format(line))
        fw.write("{:.8e}\n".format(lam))
        if eigenvalues_all is not None:
            if eigenvalue_match is not None:
                fw.write("# index  Re(eigenvalue)  Im(eigenvalue)  "
                         "|eigenvalue|  {}\n".format(_MATCH_COLUMN[selection]
                                                     if selection in _MATCH_COLUMN
                                                     else _MATCH_COLUMN[None]))
                for i, ev in enumerate(eigenvalues_all):
                    fw.write("{:4d} {:15.8e} {:15.8e} {:15.8e} {:d}\n".format(
                        i, ev.real, ev.imag, abs(ev),
                        int(bool(eigenvalue_match[i]))))
            else:
                fw.write("# index  Re(eigenvalue)  Im(eigenvalue)  "
                         "|eigenvalue|\n")
                for i, ev in enumerate(eigenvalues_all):
                    fw.write("{:4d} {:15.8e} {:15.8e} {:15.8e}\n".format(
                        i, ev.real, ev.imag, abs(ev)))


def solve_dynamic(input_dict):
    """Solve the dynamic (frequency-resolved) Eliashberg equation.

    Reads the FLEX outputs (full-frequency chi_s/chi_c and the dressed
    Green's function), builds the frequency-resolved pairing vertex and pair
    bubble, and finds the leading eigenpair of the tau-product Eliashberg
    kernel via the shared driver ``eliashberg.eigen._solve_leading`` (the same eigenvalue
    ordering / shift-invert / iteration machinery as the static path).

    Parameters
    ----------
    input_dict : dict
        Parsed TOML configuration dictionary.

    Returns
    -------
    float
        The leading (largest real part) Eliashberg eigenvalue lambda; NaN
        (``eigen_converged = false`` in the outputs) when a power iteration
        did not converge, when the eigenvalue solve failed, or when no
        computed eigenpair passed the requested channel's match in an
        eigenvalue run (any method, seeded or not). A seeded shift-invert
        run reports the seed-tracked branch instead of the largest real
        part (see ``SEED_BRANCH_NOTE``).
    """
    from hwave.solver.eliashberg.config import (
        _bond_bool_option,
        _check_nonbond_offsite,
        _coerce_run_beta,
        _resolve_spin_orbital_flag)
    from hwave.solver.eliashberg.vertex import (
        _build_interaction_k_for_sites,
        _build_vertex_sc_matrices,
        _compute_vertices_flex,
        _nonbond_site,
        _reject_reduced_flex_unsupported)
    from hwave.solver.eliashberg.io import (_read_interaction_files,
                                            _preflight_refuse_so_archives,
                                            _archive_pair_space,
                                            _require_vertex_in_pair_space)

    from hwave.solver.eliashberg.config import canonicalize_shape_keys
    # CellShape / SubShape are case-insensitive keys (#306)
    input_dict = canonicalize_shape_keys(input_dict)

    # spin-orbital mode has its own solver (issue #284); solve_dynamic is
    # publicly callable, so route a direct call there too (its configuration
    # checks run first, before any file is read)
    if _resolve_spin_orbital_flag(input_dict):
        from hwave.solver.eliashberg import dynamic_so as eliashberg_dynamic_so
        return eliashberg_dynamic_so.solve_dynamic_so(input_dict)
    from hwave.solver.eliashberg.input_keys import canonicalize_eliashberg_keys
    input_dict = canonicalize_eliashberg_keys(input_dict)   # any case (#345)
    read_max_iter(input_dict.get("eliashberg"))
    # checked before anything is read (issue #391): 0 is serial like 1, -k
    # follows scipy.fft, a value below -cpu_count is refused here
    from hwave.solver.threaded import validate_fft_workers
    fft_workers = validate_fft_workers(
        (input_dict.get("eliashberg", {}) or {}).get("fft_workers", 1),
        "[eliashberg] fft_workers")
    mode_param = input_dict["mode"]["param"]
    T = mode_param["T"]
    # shared validated conversion (round-7 review): an unchecked 1/T here
    # let a subnormal T reach the dynamic solver as beta = inf
    beta = _coerce_run_beta(T)
    cell_shape = mode_param["CellShape"]
    # Resolve SubShape by the PACKAGE convention (documented default:
    # CellShape, i.e. the whole cell as one supercell) and guard the
    # RESOLVED value: a guard keyed on the explicit key alone let an
    # omitted SubShape default to a fully folded configuration and reach
    # the file reader with the very mismatch the guard exists to stop
    # (round-7 review).
    if isinstance(cell_shape, (list, tuple)):
        _cs = list(cell_shape)
    else:
        _cs = [cell_shape]
    while len(_cs) < 3:
        _cs.append(1)
    _ss = list(mode_param.get("SubShape", _cs))
    while len(_ss) < 3:
        _ss.append(1)
    if _ss != [1, 1, 1]:
        # supported nowhere in this module: the geometry and
        # interactions are consumed UNFOLDED here, so a folded
        # susceptibility mismatches the expected orbital count and an
        # off-site bond would fold onto an on-site supercell entry
        # (round-4 review); failing late produced an unhelpful shape
        # error instead of this actionable one
        raise ValueError(
            "SubShape (sublattice folding) is not supported by the "
            "Eliashberg module: fold the model into the unit cell "
            "yourself, or set SubShape = [1, 1, 1] explicitly. (Note: "
            "omitting SubShape defaults it to CellShape -- the whole "
            "cell as one supercell -- per the package convention, so it "
            "must be set explicitly here.)")
    sub_shape = _ss
    if isinstance(cell_shape, list):
        cell_shape = list(cell_shape)
        while len(cell_shape) < 3:
            cell_shape.append(1)
    Lx, Ly, Lz = cell_shape
    if isinstance(sub_shape, list):
        sub_shape = list(sub_shape)
        while len(sub_shape) < 3:
            sub_shape.append(1)
    Bx, By, Bz = sub_shape
    Nx, Ny, Nz = Lx // Bx, Ly // By, Lz // Bz
    Nk = Nx * Ny * Nz

    eli_param = input_dict.get("eliashberg", {})
    # bond_channels = true selects the bond-resolved pairing kernel, which is a
    # different vertex entirely (spec 6). sc.calc_eliashberg dispatches to it
    # FIRST, so that _validate_dynamic_prereqs runs before anything is read;
    # this second, equivalent route only covers a DIRECT solve_dynamic() call,
    # which must not be able to fall through to the scalar on-site vertex with
    # the flag silently ignored. The flag goes through the same strict reader as
    # every other bond option, so a typo is refused rather than read as false.
    if _bond_bool_option(eli_param, "bond_channels", False):
        from hwave.solver.eliashberg import bond_io as eliashberg_bond_io
        return eliashberg_bond_io.solve_dynamic_bond(input_dict)
    pairing_type = eli_param.get("pairing_type", "singlet")
    use_gpu = _gpu_requested(eli_param)
    xp, gpu_active = backend.get_backend(
        use_gpu, logger=logger, required=_gpu_required_requested(eli_param))
    matsubara_basis = str(
        eli_param.get("matsubara_basis", "uniform")).lower()
    if matsubara_basis not in ("uniform", "ir"):
        raise ValueError(
            "matsubara_basis must be 'uniform' or 'ir', got '{}'."
            .format(matsubara_basis))
    use_ir = (matsubara_basis == "ir")
    zero_chi_c = backend.as_bool(eli_param.get("zero_chi_c", False))
    zero_chi_s = backend.as_bool(eli_param.get("zero_chi_s", False))

    # --- Geometry / interactions (norb from the geometry file) ---
    geom_info, hr, interactions = _read_interaction_files(input_dict)
    norb = geom_info["norb"]

    kx_array = np.linspace(0, 2.0 * np.pi, Nx, endpoint=False)
    ky_array = np.linspace(0, 2.0 * np.pi, Ny, endpoint=False)
    kz_array = np.linspace(0, 2.0 * np.pi, Nz, endpoint=False)
    # a spin-orbital archive is refused before the k-space table is built (#271)
    _preflight_refuse_so_archives(input_dict, "flex")
    # a compact pair-space archive (#394) brings the site labels that split
    # the locality of the interaction
    input_dict, pair_space = _archive_pair_space(input_dict, "flex", norb)
    _check_nonbond_offsite(interactions, "hwave_sc dynamic (bond_channels = false)",
                           _nonbond_site(input_dict, norb))
    inter_k = _build_interaction_k_for_sites(kx_array, ky_array, kz_array,
                                             interactions, norb, input_dict)

    # --- IR frequency axes: built before the archives are read, so that the
    #     memory guard can size the stages after the fit on the run's nodes
    axF = axB = None
    if use_ir:
        axF, axB = _ir_axes_for_run(eli_param, beta, hr, inter_k, norb,
                                    mu=mode_param.get("mu"),
                                    filling=mode_param.get("filling"))

    # --- FLEX inputs (full frequency) ---
    sc_mats = None
    if pair_space is None:
        loaded = load_flex_chi_dynamic(
            input_dict, norb, Nx, Ny, Nz, allow_ir=use_ir,
            interactions=interactions, ir_axes=(axF, axB))
    else:
        # Compact archives are always general FLEX (myo). Guard the full
        # static S/C build too, check support BEFORE reading a payload, then
        # keep just the two P x P blocks throughout the solve (#424).
        from hwave.solver.pair_space import restrict
        _check_dynamic_archives(input_dict, norb, Nx, Ny, Nz, use_ir,
                                (axF, axB), pair_space)
        sc_mats = _build_vertex_sc_matrices("myo", inter_k, norb, Nx, Ny, Nz)
        _require_vertex_in_pair_space(sc_mats, pair_space,
                                      "hwave_sc dynamic (chi0q_mode = flex)")
        sc_mats = tuple(restrict(mat, pair_space) for mat in sc_mats)
        loaded = _read_dynamic_archives(input_dict, norb, Nx, Ny, Nz, use_ir,
                                        interactions, pair_space)
    if use_ir:
        chis_w, chic_w, green_w, chi_convention, ir_file_meta = loaded
    else:
        chis_w, chic_w, green_w, chi_convention = loaded
        ir_file_meta = None
    del loaded
    if green_w is None:
        raise ValueError(
            "dynamic Eliashberg requires the dressed green.npz from the FLEX "
            "run (the pair bubble G2 is built from it); none was found. Check "
            "[file.input] path_to_flex_output / [eliashberg] flex_green.")
    nmat = chis_w.shape[-1]
    # the zero-frequency slices for the static RPA pole check (issue #397),
    # before the diagnostic zeroing or the IR compression below
    pole_static = archive_static_slices(chis_w, chic_w, ir_file_meta)

    # --- IR frequency axis (design Sec. 3.2 / Stage-3 Sec. 4.1):
    # everything downstream (vertex assembly, pair bubble, kernel, parity
    # machinery) is per-frequency or reversal-based, so it operates on the
    # sparse symmetric node axis unchanged. The full uniform tensors of the
    # VERTEX and G2 are never built on the IR path.
    # Retained static (frequency-flat) components of the on-site
    # susceptibilities (issue #203): filled only on the IR path with
    # ir_keep_static_chi, and carried to the vertex assembly as a flat
    # operator rather than aliased into the bosonic IR fit.
    chi_static_s = chi_static_c = None
    if use_ir:
        if ir_file_meta is not None:
            # IR-native inputs (Stage 3): the files already hold node
            # values; refit each onto the run axes (pass-through when the
            # node sets coincide). No drop_constant -- node values carry no
            # uniform-FFT delta(tau) artifact.
            if zero_chi_s:
                _ir_validate_native_nodes(
                    chis_w, ir_file_meta["chis"], axB, "chiq_s", beta
                )
                chis_w = np.zeros(chis_w.shape[:-1] + (axB.n_freq,), dtype=chis_w.dtype)
            else:
                chis_w = _ir_refit_nodes(
                    chis_w, ir_file_meta["chis"], axB, "chiq_s", beta
                )
            if zero_chi_c:
                _ir_validate_native_nodes(
                    chic_w, ir_file_meta["chic"], axB, "chiq_c", beta
                )
                chic_w = np.zeros(chic_w.shape[:-1] + (axB.n_freq,), dtype=chic_w.dtype)
            else:
                chic_w = _ir_refit_nodes(
                    chic_w, ir_file_meta["chic"], axB, "chiq_c", beta
                )
            green_w = _ir_refit_nodes(green_w, ir_file_meta["green"], axF,
                                      "green", beta)
            # the uniform grid exists only as the OUTPUT grid here
            nmat = int(input_dict["mode"]["param"].get("Nmat", 1024))
        else:
            keep_static = _ir_keep_static_requested(eli_param)
            # issue #203: with ir_keep_static_chi, the frequency-flat component
            # of the susceptibility is EXTRACTED (return_constant) and kept as a
            # separate flat operator below, NOT added back onto the smooth
            # frequency nodes (where a delta(tau) constant would be aliased into
            # the bosonic IR basis, the very failure the #57 fix was for). The
            # nodes carry the pure dynamic part; the constant becomes part of
            # the instantaneous vertex, contracted through u_matsubara_sum --
            # the same mechanism the bond path uses for its retained constant.
            if zero_chi_s:
                chis_w = np.zeros(chis_w.shape[:-1] + (axB.n_freq,), dtype=chis_w.dtype)
            elif keep_static:
                chis_w, chi_static_s = _ir_compress(
                    chis_w, axB, nmat, "chiq_s",
                    drop_constant=True, return_constant=True)
            else:
                chis_w = _ir_compress(
                    chis_w, axB, nmat, "chiq_s", drop_constant=True)
            if zero_chi_c:
                chic_w = np.zeros(chic_w.shape[:-1] + (axB.n_freq,), dtype=chic_w.dtype)
            elif keep_static:
                chic_w, chi_static_c = _ir_compress(
                    chic_w, axB, nmat, "chiq_c",
                    drop_constant=True, return_constant=True)
            else:
                chic_w = _ir_compress(
                    chic_w, axB, nmat, "chiq_c", drop_constant=True)
            green_w = _ir_compress(green_w, axF, nmat, "green")
    nfreq_axis = axF.n_freq if use_ir else nmat

    # --- Diagnostic: optionally zero one fluctuation channel to decompose the
    #     pairing vertex into its spin (chi_s) and charge (chi_c) contributions.
    #     Both the singlet V = 1.5 S.chi_s.S - 0.5 C.chi_c.C + 0.5(S+C) and the
    #     triplet V = -0.5 S.chi_s.S - 0.5 C.chi_c.C + 0.5(C-S) vertices are
    #     linear in chi_s, chi_c, so this works for either pairing_type. Both
    #     flags default off, so the production vertex is unchanged. NOTE: the
    #     instantaneous bare term is retained in every case, and the linearized-gap
    #     eigenvalue problem is nonlinear in the vertex, so eigenvalues from
    #     separately zeroed runs are NOT additive
    #     (lambda_spin + lambda_charge != lambda_full in general).
    #     Booleans coerced via backend.as_bool (as for the gpu/ir flags) so a
    #     programmatic string "false" does not silently enable the diagnostic.
    if zero_chi_c and zero_chi_s:
        logger.warning(
            "zero_chi_c=zero_chi_s=True: both susceptibilities "
            "zeroed; bare (instantaneous) vertex only (diagnostic)."
        )
        chic_w[...] = 0
        chis_w[...] = 0
    else:
        if zero_chi_c:
            logger.warning(
                "zero_chi_c=True: charge susceptibility zeroed in "
                "the pairing vertex (spin+bare channel; diagnostic)."
            )
            chic_w[...] = 0
        if zero_chi_s:
            logger.warning(
                "zero_chi_s=True: spin susceptibility zeroed in the "
                "pairing vertex (charge+bare channel; diagnostic)."
            )
            chis_w[...] = 0

    # --- Vertex and pair bubble on the frequency axis ---
    logger.info("Computing dynamic FLEX pairing vertex (pairing_type=%s, "
                "convention=%s)...", pairing_type, chi_convention)
    # Reject before allocating the O(Nq * norb^4) pair (round-10 review).
    _reject_reduced_flex_unsupported(inter_k, chi_convention)
    # One S/C build for the whole solve: reused by every per-frequency
    # contraction and by the IR instantaneous vertex below (round-9 review).
    if sc_mats is None:
        sc_mats = _build_vertex_sc_matrices(chi_convention, inter_k,
                                            norb, Nx, Ny, Nz)
    from hwave.solver.eliashberg.io import _resolve_flex_paths
    pole = check_archive_pole(pole_static, sc_mats, (Nx, Ny, Nz),
                              "hwave_sc dynamic (chi0q_mode = flex, FLEX archives)",
                              archive_paths=_resolve_flex_paths(input_dict)[:2],
                              pair_space=pair_space)
    del pole_static
    Vs_q_w = compute_vertices_flex_dynamic(
        chis_w, chic_w, inter_k, norb, Nx, Ny, Nz,
        pairing_type=pairing_type, convention=chi_convention,
        sc_matrices=sc_mats, pair_space=pair_space)
    # The archived susceptibilities and Green function are read only to build
    # the vertex and the pair bubble: drop them as soon as each is used, so
    # that they are not held through the transform and the eigen solve (two
    # four-leg tensors and one gap-sized one; issue #393).
    del chis_w, chic_w
    logger.info("Computing frequency-resolved pair bubble G2...")
    if pair_space is None:
        G2_w = calc_g2_dynamic(green_w, beta)
    else:
        # The gap runs over ALL orbital pairs. Keep the two factors of
        # G2 separately so the full four-leg tensor is never materialised.
        partner = reverse_fft_axes(green_w[..., ::-1], (2, 3, 4))
        G2_w = (green_w, _divide_by_beta(partner, beta))
        del partner
    del green_w

    # --- Seed: static init_gap form factor, broadcast flat across omega ---
    gap_shape = (norb, norb, Nx, Ny, Nz, nfreq_axis)
    phi0, seed_vec = build_seed(eli_param, pairing_type, norb, kx_array, ky_array,
                                kz_array, gap_shape, use_ir, axF, nmat)

    vec_size = norb * norb * Nk * nfreq_axis
    assert phi0.size == vec_size

    # GPU path: park the two large invariants (pair bubble and vertex) on the
    # device once; every matvec then only moves the gap vector across PCIe.
    if gpu_active:
        if pair_space is None:
            need = 3 * G2_w.nbytes
        else:
            # Two Green functions plus the larger of the vertex transform
            # and the kernel (vertex, gathered blocks and gap workspace).
            g = G2_w[0].nbytes
            v = Vs_q_w.nbytes
            if use_ir:
                v0 = v // axB.n_freq
                vt = v0 * axF.n_tau
                gt = g // axF.n_freq * axF.n_tau
                need = 2 * g + v0 + max(2 * v + 3 * vt, 2 * vt + 3 * g + 6 * gt)
            else:
                need = 2 * g + max(4 * v, 2 * v + 7 * g)
        logger.info("GPU backend active (CuPy): moving the pair bubble and "
                    "the pairing vertex to the device.")
        backend.warn_if_device_memory_short(
            need, logger, label="the dynamic Eliashberg kernel")
        G2_w = (xp.asarray(G2_w) if pair_space is None else
                tuple(xp.asarray(x) for x in G2_w))
        Vs_q_w = xp.asarray(Vs_q_w)

    pair_blocks = None if pair_space is None else _pair_vertex_blocks(pair_space, xp)

    # Spatial-FFT parallelism for the CPU kernel (scipy.fft workers): the
    # default 1 keeps the serial numpy path (bit-compatible with previous
    # releases); -1 uses all cores. Opt-in so existing runs are unchanged and
    # concurrent solves do not oversubscribe against OMP/MKL threads. Ignored
    # on the GPU backend (cuFFT already runs on the device).

    # The vertex's (q, i nu) -> (r, tau) transform is phi-independent and
    # dominates the matvec cost, so do it once here; drop the (q, i nu) form
    # to keep the resident vertex memory unchanged. On the IR path the tau
    # grid is the fermionic node set (the product V*F is anti-periodic).
    V_inst_rt = None
    if use_ir:
        # Issue #57: split off the frequency-INDEPENDENT (bare 0.5*(S+C))
        # part of the vertex BEFORE the bosonic-basis fit -- in tau it is a
        # delta(tau), out of any IR basis, and fitting it aliases it into
        # an uncontrolled smooth function. The kernel handles it
        # analytically (see eliashberg_kernel_ir).
        V_inst = _instantaneous_vertex(inter_k, norb, Nx, Ny, Nz,
                                       pairing_type=pairing_type,
                                       convention=chi_convention,
                                       sc_matrices=sc_mats, pair_space=pair_space)
        # Issue #203: the retained static (frequency-flat) susceptibility feeds
        # a frequency-flat vertex contribution that belongs with the
        # instantaneous delta(tau) operator, NOT the bosonic IR fit. The vertex
        # is linear in chi, so the TOTAL flat operator is the full vertex
        # evaluated at the static constant, full_vertex(chi_static) = V_inst +
        # (chi-dependent flat part); every dynamic node still carries the bare
        # V_inst, so only V_inst is removed from the nodes while the kernel
        # contracts this full flat operator through u_matsubara_sum (the same
        # mechanism the bond path uses for its retained constant).
        V_flat = V_inst
        if chi_static_s is not None or chi_static_c is not None:
            zero_c = np.zeros_like(sc_mats[0], dtype=np.complex128)
            cs = chi_static_s if chi_static_s is not None else zero_c
            cc = chi_static_c if chi_static_c is not None else zero_c
            V_flat = _compute_vertices_flex(
                cs, cc, inter_k, norb, Nx, Ny, Nz,
                pairing_type=pairing_type, convention=chi_convention,
                sc_matrices=sc_mats, pair_space=pair_space)
            logger.info("IR: retained static susceptibility folded into the "
                        "instantaneous vertex operator (max |V_static_chi| = "
                        "%.6g).", float(np.abs(V_flat - V_inst).max()))
        inst_bare_scale = float(np.abs(V_inst).max())
        if inst_bare_scale > 0.0:
            logger.info("IR: instantaneous vertex part split off "
                        "analytically (max |V_inst| = %.6g).", inst_bare_scale)
            # xp.asarray: on the GPU path Vs_q_w is already a device array
            # (moved above), while V_inst is host-built -- the subtraction
            # must not mix backends. Plain no-op cast on numpy.
            Vs_q_w = Vs_q_w - xp.asarray(V_inst)[..., np.newaxis]
        if float(np.abs(V_flat).max()) > 0.0:
            V_inst_rt = _spatial_ifftn(V_flat.astype(complex),
                                       axes=(-3, -2, -1), workers=fft_workers)
            if gpu_active:
                V_inst_rt = xp.asarray(V_inst_rt)
        Vs_rt = _ir_vertex_to_rtau(Vs_q_w, axB, axF, workers=fft_workers)
    else:
        Vs_rt = vertex_qw_to_rt(Vs_q_w, workers=fft_workers)
    del Vs_q_w

    def _matvec(x):
        if use_ir:
            out = eliashberg_kernel_ir(
                Vs_rt, G2_w, x.reshape(gap_shape), axF, beta,
                V_inst_rt=V_inst_rt, workers=fft_workers, pair_blocks=pair_blocks)
        else:
            out = eliashberg_kernel_dynamic(
                None, G2_w, x.reshape(gap_shape), norb, beta, Vs_rt=Vs_rt,
                workers=fft_workers, pair_blocks=pair_blocks)
        return backend.to_host(out).ravel()

    # the on-site path keeps the historical "warn" policy and its default
    # tolerance; the measured leakage is not part of its output format
    eig_info = {}
    lam, gap_w, eigenvalues_all, eigenvalue_match, dynamic_eigenvalue_note, \
        _leakage, sector_weights, sector_selection, eigenvalue_selection = \
        run_leading_eigenproblem(
            _matvec, gap_shape, eli_param, pairing_type, phi0=phi0,
            seed_vec=seed_vec, use_ir=use_ir, axF=axF, nmat=nmat,
            logger_label="Dynamic Eliashberg", info_out=eig_info)
    eigen_converged = bool(eig_info["eigen_converged"])

    # --- Outputs ---
    output_dir = input_dict["file"]["output"]["path_to_output"]
    os.makedirs(output_dir, exist_ok=True)
    eigenvalue_file = eli_param.get("output_eigenvalue", "eigenvalue.dat")
    write_eigenvalue_file(
        os.path.join(output_dir, eigenvalue_file), lam, eigenvalues_all,
        eigenvalue_match, dynamic_eigenvalue_note,
        header_lines=(
            (["zero_chi_s={}  zero_chi_c={}".format(
                str(zero_chi_s).lower(), str(zero_chi_c).lower())]
             if (zero_chi_s or zero_chi_c) else [])
            # issue #397: only past the static RPA pole
            + ["{}={}".format(k, v) for k, v in pole.text_members().items()]),
        sector_weights=sector_weights, selection=sector_selection,
        eigenvalue_selection=eigenvalue_selection,
        eigen_converged=eigen_converged)

    gap_file = eli_param.get("output_gap", "gap.dat")
    # Provenance metadata is added ONLY on the opt-in IR path: the default
    # uniform output keeps its exact historical key set.
    extra_meta = {}
    if use_ir:
        extra_meta.update(
            {
                "matsubara_basis": "ir",
                "ir_tol": axF.eps,
                "ir_wmax": axF.wmax,
                "ir_L": axF.L,
            }
        )
    if zero_chi_s or zero_chi_c:
        extra_meta.update({"zero_chi_s": zero_chi_s, "zero_chi_c": zero_chi_c})
    extra_meta.update(seed_branch_meta(eig_info))
    extra_meta.update(pole.npz_members())        # issue #397: only past the pole
    write_dynamic_outputs(
        output_dir,
        gap_w,
        lam,
        T,
        pairing_type,
        kx_array,
        ky_array,
        kz_array,
        beta,
        gap_file=gap_file,
        extra_meta=extra_meta or None,
        sector_weights=sector_weights,
        selection=sector_selection,
        eigenvalue_selection=eigenvalue_selection,
        eigen_converged=eigen_converged,
    )

    return lam
