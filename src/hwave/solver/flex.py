"""FLEX (Fluctuation Exchange Approximation) solver.

This module implements the FLEX approximation for itinerant electron systems.
FLEX extends RPA by using dressed (self-consistent) Green's functions instead
of bare ones, iterating G -> chi0 -> chi -> Sigma -> G until convergence.

The solver inherits from the RPA class to reuse infrastructure for:
- Lattice and interaction setup
- Diagonalization and chemical potential search
- Bare susceptibility calculation
- RPA equation solving
- Block-diagonal structure detection
"""

from __future__ import annotations
from typing import Optional

import contextlib
import os
import weakref
import numpy as np
from requests.structures import CaseInsensitiveDict
from hwave import input_spec
from .base import (ParamDict, check_distinct_outputs, check_output_names,
                   check_scf_status_path, npz_path, scf_status_file_name,
                   write_scf_status)

try:
    from .perf import do_profile
except ImportError:
    from functools import wraps
    def do_profile(func):
        @wraps(func)
        def wrapper(*args, **kwargs):
            return func(*args, **kwargs)
        return wrapper

import logging
logger = logging.getLogger(__name__)

from .rpa import (RPA, rpa_solve_workers, Lattice, Interaction, MOMENTUM_CONVENTION,
                  _case_insensitive_file_input, PAIRLIFT_INERT_WARNING, canonical_scheme_name)
from .density_projection import project_density_pairs
from .hartree_fock import masked_fermi as _masked_fermi
from . import backend as _bk
from . import bubble
from . import spin_orbital
from . import fingerprint
from . import matsubara as _ms
from . import half_grid as _half_grid

from .spin_orbital import spinful_label as _spinful_label
from .spin_orbital import spinful_one_body as _spinful_one_body
from .spin_orbital import spinful_term as _spinful_term
from . import flex_diagnostics as _diag
from . import threaded as _threaded


#: every FLEX solver that is still referenced somewhere in this process (a
#: weak set: it never keeps one alive). ``resident_solver_bytes`` reads it to
#: report how much host memory FLEX still holds when a pairing step starts
#: (issue #393).
_LIVE_SOLVERS = weakref.WeakSet()


def _host_array_bytes(obj, seen, depth):
    """Host bytes of the numpy arrays reachable from ``obj`` through plain
    containers and hwave objects, each buffer counted once (``seen`` holds
    the ids of the owning arrays already counted)."""
    if isinstance(obj, np.ndarray):
        owner = obj
        while isinstance(owner.base, np.ndarray):
            owner = owner.base
        if id(owner) in seen:
            return 0
        seen.add(id(owner))
        return int(owner.nbytes)
    if depth <= 0:
        return 0
    if isinstance(obj, dict):
        items = list(obj.values())
    elif isinstance(obj, (list, tuple, set, frozenset)):
        items = list(obj)
    elif type(obj).__module__.startswith("hwave.") and hasattr(obj, "__dict__"):
        if id(obj) in seen:
            return 0
        seen.add(id(obj))
        items = list(vars(obj).values())
    else:
        return 0
    return sum(_host_array_bytes(x, seen, depth - 1) for x in items)


def resident_solver_bytes():
    """Host bytes of the numpy arrays held by the FLEX solvers that are still
    referenced in this process (0 when none is). A measurement of what is
    alive now, not an estimate: ``hwave_tsweep`` drops its solver before the
    Eliashberg step of a rung, so this is 0 there (issue #393)."""
    seen = set()
    total = 0
    for solver in list(_LIVE_SOLVERS):
        seen.add(id(solver))
        total += sum(_host_array_bytes(v, seen, 4) for v in list(vars(solver).values()))
    return total


def _all_finite(arr):
    """Whether every entry of ``arr`` is finite, evaluated on the array's own
    module with ONE explicit device -> host copy of the flag (on numpy this
    is ``np.all(np.isfinite(arr))``)."""
    xp = _bk.array_module_of(arr)
    return bool(_bk.to_host(xp.all(xp.isfinite(arr))))


def _mu_closure_error(n_target, n_density, search_delta, what, label):
    """The density-closure check of the Hartree-Fock FLEX: ``None`` when the
    equal-time density ``n_density`` closes on ``n_target``, otherwise the
    refusal message (``what`` names the search, ``label`` the count).

    ``search_delta`` is N(mu) - n_target of the chemical-potential search's
    own particle number at the mu it returned. The density and that number
    are one evaluator, so the density must reproduce the search's signed
    residual to ``1e-10 * max(1, |n_target|)``; a search residual that is
    not finite or above ``1e-6 * max(1, |n_target|)`` is a search that did
    not close and is refused. The residual itself is what the mu resolution
    leaves: an intermediate iterate with a near-pole of G at a Matsubara
    frequency (issue #400) had dN/dmu ~ 3e6 at the root, where a one-ulp
    step of mu moves N by ~3e-9 and the search left 7.0e-9."""
    scale = max(1.0, abs(n_target))
    if not (np.isfinite(search_delta) and abs(search_delta) <= 1e-6 * scale):
        return ("flex_hartree_fock: the {} did not close on {} = {:.12g} (its "
                "particle number misses it by {:.3e} > {:.3e})".format(
                    what, label, n_target, search_delta, 1e-6 * scale))
    mismatch = abs((n_density - n_target) - search_delta)
    if mismatch > 1e-10 * scale:
        return ("flex_hartree_fock: the {} closed on {} = {:.12g} but the equal-time "
                "density gives {:.12g} (residual {:.3e} > tolerance {:.3e}; the "
                "search's own particle number misses it by {:.3e})".format(
                    what, label, n_target, n_density, mismatch, 1e-10 * scale,
                    search_delta))
    return None


def _small_matrix_blas(xp):
    """The BLAS region of a stack of tiny matrices on the host: one BLAS
    thread (``threaded.single_blas_thread``), since a multithreaded OpenBLAS
    makes the per-matrix LAPACK calls several times slower (issue #391); a
    no-op on the device path."""
    if xp is np:
        return _threaded.single_blas_thread()
    return contextlib.nullcontext()


def _eigvals_small(M):
    """Eigenvalues of a batched ``(..., nd, nd)`` matrix for the mu search.

    For ``nd <= 2`` the eigenvalues are evaluated in closed form ON THE
    INPUT'S ARRAY BACKEND -- the trace/determinant formula for 2x2 blocks and
    the diagonal element itself for 1x1 -- which both avoids the batched
    LAPACK geev cost and, on the GPU, avoids the device-to-host round trip
    (CuPy has no general eigensolver). For ``nd >= 3`` this falls back to
    host ``numpy.linalg.eigvals``, split over the ``HWAVE_RPA_THREADS``
    worker threads (issue #391).

    The mu search consumes the eigenvalues only as an unordered set
    (``N(mu) = sum_j 1/(lam_j + mu)``), so no eigenvalue ordering is
    guaranteed.

    Parameters
    ----------
    M : ndarray
        Batched square matrices, shape ``(..., nd, nd)`` (numpy or cupy).

    Returns
    -------
    lam : ndarray
        Eigenvalues, shape ``(..., nd)``; same backend as ``M`` for
        ``nd <= 2``, host numpy otherwise.
    """
    nd = M.shape[-1]
    if nd == 1:
        return M[..., 0]
    if nd == 2:
        xp = _bk.array_module_of(M)
        a = M[..., 0, 0]
        b = M[..., 0, 1]
        c = M[..., 1, 0]
        d = M[..., 1, 1]
        tr = a + d
        # Discriminant in the SHIFT-INVARIANT form (a-d)^2 + 4bc, not
        # tr^2 - 4*det: the mu-search operator is M = i*w*I - H0 - Sigma with
        # |w| up to (Nmat-1)*pi*T, and tr^2 - 4*det subtracts two nearly equal
        # O(w^2) terms, losing the O(1) remainder to cancellation (found by
        # review; pinned by test_closed_form_2x2_stable_under_matsubara_shift).
        dm = a - d
        disc = xp.sqrt(dm * dm + 4.0 * (b * c))
        return xp.stack([0.5 * (tr + disc), 0.5 * (tr - disc)], axis=-1)
    return _threaded.eigvals(_bk.to_host(M), workers=rpa_solve_workers())


class _AndersonMixer:
    r"""Anderson (Pulay/DIIS-type) acceleration of the FLEX SCF update.

    The SCF loop is a fixed-point iteration ``sigma -> F(sigma)``. Linear
    mixing takes ``x_{k+1} = x_k + beta r_k`` with the residual
    ``r_k = F(x_k) - x_k``. Anderson acceleration extrapolates over a short
    history of ``(x, r)`` pairs: with difference columns
    ``dR = [r_k - r_{k-1}, ...]`` and ``dX = [x_k - x_{k-1}, ...]`` it solves
    the (regularized) least-squares problem ``min_gamma |r_k - dR gamma|``
    via the normal equations and updates

        x_{k+1} = x_k + beta r_k - (dX + beta dR) gamma.

    With no usable history (first step, or ``depth=1``) this reduces exactly
    to the linear-mixing step. The histories live on the iterate's array
    backend (device arrays under GPU execution; only the tiny Gram system is
    solved on the host), so acceleration adds ``2*depth`` sigma-sized arrays
    of memory but no host round trips. If the extrapolated iterate is not
    finite (near-singular history), the mixer falls back to the plain linear
    step and restarts its history.
    """

    def __init__(self, mix, depth):
        self.mix = float(mix)
        self.depth = max(1, int(depth))
        self._xs = []   # iterate history (flattened, backend arrays)
        self._rs = []   # residual history

    def step(self, sigma, sigma_new):
        """Return the next iterate from ``sigma`` and ``F(sigma)=sigma_new``."""
        xp = _bk.array_module_of(sigma)
        shape = sigma.shape
        x = sigma.reshape(-1)
        r = sigma_new.reshape(-1) - x

        self._xs.append(x)
        self._rs.append(r)
        if len(self._xs) > self.depth:
            self._xs.pop(0)
            self._rs.pop(0)

        m = len(self._xs)
        if m == 1:
            return (x + self.mix * r).reshape(shape)

        # difference columns as (m-1, N) stacks
        dR = xp.stack([self._rs[i + 1] - self._rs[i] for i in range(m - 1)])
        dX = xp.stack([self._xs[i + 1] - self._xs[i] for i in range(m - 1)])

        # normal equations on the host (the system is (m-1) x (m-1))
        G = _bk.to_host(dR.conj() @ dR.T)
        b = _bk.to_host(dR.conj() @ r)
        # Tikhonov guard against a (near-)degenerate history
        lam = 1.0e-10 * max(float(np.trace(G).real) / (m - 1), 1.0e-300)
        try:
            gamma = np.linalg.solve(G + lam * np.eye(m - 1), b)
        except np.linalg.LinAlgError:
            gamma = None

        if gamma is not None:
            x_next = (x + self.mix * r
                      - (dX + self.mix * dR).T @ xp.asarray(gamma))
            if bool(xp.isfinite(x_next).all()):
                return x_next.reshape(shape)

        # fallback: plain linear step, restart the history from this point
        self._xs = [x]
        self._rs = [r]
        return (x + self.mix * r).reshape(shape)


def _auto_general_remediation(solver):
    """#167: the 2.0 default calc_scheme='auto' promotes every declared
    cross-carrying interaction to 'general', so a general-ONLY rejection can
    now stop a configuration that H-wave 1.0.x (== explicit 'reduced') ran
    without complaint. When that is how the run got here, name the
    resolution that chose 'general' and the one-line way back; an explicit
    'general' request was the user's own choice, so it gets no such hint.
    Mirrors the 4-axis chi0q remediation hint in rpa.py.
    """
    token = getattr(solver, "_scheme_resolution", None)
    if not str(token).startswith("auto:"):
        return ""
    return (" calc_scheme='auto' resolved to 'general' ({}) because a "
            "cross-carrying interaction is declared; to run this "
            "configuration as in H-wave 1.0.x request [mode] calc_scheme = "
            "'reduced' explicitly (a documented approximation)."
            .format(token))


def _scheme_stamp(solver):
    # #167: describes THIS run (never inside _freq_meta, which passes
    # through the INPUT file's provenance). Plain str -> <U. FLEX's
    # save_results is a distinct function from RPA's; this module-level
    # helper mirrors RPA's closure semantics without importing it.
    # getattr: tests drive save_results on __new__-built stubs (mirrors
    # rpa.py's fallback -- a stub without calc_scheme stamps "unknown"
    # rather than raising AttributeError).
    scheme = getattr(solver, "calc_scheme", "unknown")
    # _scheme_resolution is None exactly in the AUTO-UNRESOLVED state, which
    # is NOT an explicit request: a completed pipeline run never persists
    # "unresolved" (resolution precedes solve); it appears only for
    # direct-API saves before resolution -- deliberately NOT in
    # RESOLUTION_TOKENS. A stub missing the attribute entirely keeps the
    # "explicit" default. (FLEX resolves auto in its constructor, so the None
    # branch is unreachable through the FLEX pipeline; the two stamps are kept
    # identical so neither can drift into the mislabel.)
    res = getattr(solver, "_scheme_resolution", "explicit")
    res = "unresolved" if res is None else res
    stamp = {
        "calc_scheme": str(scheme),
        "calc_scheme_requested": str(getattr(solver, "calc_scheme_requested",
                                             scheme)),
        "scheme_resolution": str(res),
    }
    # #181 follow-up: which second-order kernel this general-scheme run
    # used (always "local" since issue #253). Reduced-scheme and RPA/UHF
    # archives never carry this -- the kernel choice is meaningless outside
    # FLEX general.
    so = getattr(solver, "flex_second_order", None)
    if str(scheme).lower() == "general" and so is not None:
        stamp["flex_second_order"] = np.array(str(so), dtype="<U8")
        stamp["flex_second_order_schema"] = np.int64(1)
    return stamp


#: the version of the compact pair-space layout of the chi archives (#394)
PAIR_SPACE_VERSION = 1


def _pair_space_members(ps):
    """The members that mark a chi archive as the pair-space block (#394):
    the array of such an archive is ``(nmat, nvol, |P|, |P|)``, row ``i``
    and column ``j`` being the orbital pairs ``pair_index[i]`` and
    ``pair_index[j]`` of the ``acbd`` layout (the row pair is the first two
    orbital legs, the column pair the last two). ``pair_site_labels`` are the
    site labels of the (folded) orbitals that define the pair space. The
    four-axis shape makes a reader of the six-axis ``acbd`` layout fail on
    the shape instead of misreading the block."""
    return {"chi_orbital_layout": "pairs",
            "pair_index": np.asarray(ps.pairs, dtype=np.int64),
            "pair_site_labels": np.asarray(ps.site_labels, dtype=np.int64),
            "norb": np.int64(ps.norb),
            "pair_space_version": np.int64(PAIR_SPACE_VERSION)}


def _chi_full_flag(info_outputfile):
    """``[file.output] chi_full`` (case-insensitive key; default false): write
    the full ``acbd`` chi layout of a run on the same-site pair space
    (#394). Two spellings of the key, or a value that is not a boolean, are
    refused."""
    if not info_outputfile:
        return False
    hits = [k for k in info_outputfile if str(k).lower() == "chi_full"]
    if len(hits) > 1:
        raise ValueError("[file.output] chi_full is given more than once ({})"
                         .format(", ".join(map(str, hits))))
    if not hits:
        return False
    return _bk.strict_bool(info_outputfile[hits[0]], "[file.output] chi_full")


#: host batch of FLEX._calc_veff_general, per scratch array
_VEFF_BATCH_BYTES = 4 * 2 ** 20


def _pair_transpose_into(out, v, no):
    """``out[..., (m mu), (n nu)] = v[..., (mu m), (nu n)]``: ``v`` ``(...,
    no^2, no^2)`` with the orbitals of BOTH pairs swapped, written into the
    preallocated ``out`` (same shape, not aliasing ``v``; issue #251).

    The general self-energy kernel contracts ``Sigma_mn = sum V_{(mu m),
    (nu n)} G_{mu nu}`` (:meth:`FLEX._sigma_orbital_contract`). A ring term
    ``U chi U`` built from the bubble and the vertex in their own pair
    layout is the functional derivative of ``Tr (chi0 U)^n`` -- i.e. a
    conserving (Phi-derivable) self-energy -- only after this transpose,
    and the exact second order (:func:`hwave.solver.second_order.
    accumulate_batch`) is already in this orientation; pinned by
    tests/test_flex_ring_orientation.py."""
    lead = v.shape[:-2]
    nl = len(lead)
    xp = _bk.array_module_of(v)
    xp.copyto(out.reshape(*lead, no, no, no, no),
              v.reshape(*lead, no, no, no, no).transpose(
                  *range(nl), nl + 1, nl, nl + 3, nl + 2))


class FLEX(RPA):
    """FLEX solver that extends RPA with self-consistent Green's functions.

    The FLEX approximation computes the self-energy from spin and charge
    fluctuations, then updates the Green's function self-consistently.

    The SCF loop is:
        1. Compute G(k, iwn) from H0 and Sigma
        2. Compute chi0(q, ivn) = -T/Nk sum_k G(k+q) G(k)
        3. Inflate chi0 and ham to common spin-orbital space
        4. Decompose ham into spin/charge channels
        5. Compute chi_s, chi_c via RPA equations
        6. Construct V_eff from chi_s, chi_c, chi0
        7. Compute Sigma(k, iwn) = T/Nk sum_q V_eff(q) G(k-q)
        8. Check convergence; if not, go to 1

    Parameters
    ----------
    param_ham : dict
        Hamiltonian parameters.
    info_log : dict
        Logging configuration.
    info_mode : dict
        Calculation mode parameters. FLEX-specific parameters include:
        - IterationMax: Maximum SCF iterations, an integer >= 0 (default: 100)
        - Mix: Mixing parameter for self-energy update (default: 0.2)
        - EPS: Convergence criterion exponent (default: 6, i.e., 1e-6)
    """

    @do_profile
    def __init__(self, param_ham, info_log, info_mode, eliashberg_param=None):
        logger.debug(">>> FLEX.__init__")
        _LIVE_SOLVERS.add(self)

        # Phase B (#181): the raw Phase B keys are parsed BEFORE the RPA
        # base runs (refusal precedence steps 1-3 of the spec), because the
        # base parser would turn a true gate flag into False under
        # calc_type='ring+ladder' and exits on an odd Nmat.
        self._phase_b_raw = self._parse_flex_keys(info_mode)

        # Initialize RPA infrastructure (lattice, interaction, params)
        super().__init__(param_ham, info_log, info_mode)

        # FLEX-specific parameters
        self._init_flex_param()
        self._install_phase_b_keys()
        self._init_pair_space()
        self._install_pairing_controls(eliashberg_param)

    # ------------------------------------------------------------------
    # Phase B (#181): configuration surface -- spec 2026-09-06 section 4.1
    # ------------------------------------------------------------------
    _accepts_flex_keys = True
    #: the spin-orbital off-site INFO line of RPA is not logged by FLEX (its
    #: spin-orbital vertex refuses off-site rows); a separate marker from
    #: _accepts_flex_keys, which gates the FLEX-only [mode.param] keys
    _SO_OFFSITE_INFO = False
    #: a spin-resolved (9-column) Transfer without spin dependence takes
    #: the 7-column path (the gates below follow the one-body form, so the
    #: spin structure must be judged from the matrix first, #323)
    _COLLAPSE_SPIN_FREE_TRANSFER = True
    _default_freq_range = "all"
    # replaced by the configured values in __init__
    max_iter = 0
    longitudinal_bond_channels = False
    #: the spin-orbital (spinful) Hartree-Fock FLEX of #83; set by _init_spin_orbital
    _so_spinful = False
    _keep_spinful = False
    _so_vertex = None
    #: the spin-orbital bond-resolved FLEX (#270); set by _init_spin_orbital
    _so_bond = False
    #: the admission of the spin-orbital bond FLEX (flex_so_bond.SOBondFlexAdmission);
    #: set by _phase_b_preflight
    _so_admission = None
    #: gpu = true (#270): the prepared admission (flex_so_bond.SOBondFlexSetup),
    #: the authoritative admission once the backend is known
    #: (flex_so_bond.SOBondBackendAdmission) and the run members of a run
    #: that computes on the device (empty otherwise); set by the solve
    _so_setup = None
    _so_backend = None
    _so_run_members = None
    #: the diagnostics of the last device map (flex_so_bond.SOBondMapDiagnostics;
    #: None on the host); reset per solve
    _so_map_diag = None
    #: the longitudinal_bond_output_layout request of the spin-orbital bond
    #: archive (None: unset); set by _install_phase_b_keys
    _so_output_layout = None
    #: the Green-function digest and the state point (mu, density) of the
    #: last spin-orbital map (the provenance of its chi0q / chiq, which are
    #: built from that map's Green function, not the final state's) and the
    #: SCF position named by the per-sector Dyson step's internal-consistency
    #: refusal
    _so_fp_green_map = None
    _so_state_map = None
    _so_dyson_where = None
    #: True only after a solve of THIS object completed: cleared at solve()
    #: entry and set at its successful ends. The class default keeps objects
    #: built with __new__ (no solve) and failed solves from writing the
    #: convergence status file
    _scf_record_valid = False
    #: plain FLEX: |dSigma|/|Sigma| of the last step (NaN before any step)
    scf_residual = float("nan")
    #: the subject of every refusal / notice of the spin-orbital bond FLEX
    _SO_BOND_HEAD = ("[mode] enable_spin_orbital = true with [mode.param] "
                     "longitudinal_bond_channels = true (FLEX)")
    #: the INFO of longitudinal_bond_guard_exact on a spin-orbital bond run
    #: that computes on the host (the key acts on the device dressing only)
    _SO_GUARD_EXACT_INFO = _SO_BOND_HEAD + (
        ": longitudinal_bond_guard_exact has no effect (the spin-orbital dressing decomposes "
        "every block exactly).")
    _SO_BOND_LAYOUT_IGNORED = (
        "[mode.param] so_bond_layout is used only with enable_spin_orbital = true and "
        "longitudinal_bond_channels = true; ignored.")
    _PHASE_B_SWITCHES = ("flex_hartree_fock", "longitudinal_bond_channels")
    _PHASE_B_BOND_KEYS = ("longitudinal_bond_output_full",
                          "longitudinal_bond_output_layout",
                          "longitudinal_bond_freq_batch",
                          "longitudinal_bond_max_shells",
                          "longitudinal_bond_memory_cap_gb",
                          "longitudinal_bond_guard_freqs",
                          "longitudinal_bond_guard_exact",
                          "longitudinal_bond_pairing",
                          "longitudinal_bond_cond_tol",
                          "longitudinal_bond_half_grid",
                          "longitudinal_bond_store")

    #: where the bond block store lives (issue #275): "auto" (the device
    #: when the device admission says it fits, else the host), "host" or
    #: "device" (refused when it does not fit)
    _BOND_STORE_VALUES = ("auto", "host", "device")

    #: the on-disk layouts of the bond archive (spec 4.2, issue #205):
    #: ``"npz"`` (the default single-file archive) and ``"sidecar"``
    #: (an index npz plus the two big channel members as memory-mappable
    #: ``.npy`` files next to it).
    _BOND_OUTPUT_LAYOUTS = ("npz", "sidecar")

    #: defaults of the guard keys of GitHub issue #199 -- the tolerance of the
    #: Hermitian symmetry of the equal-time density, the conditioning floor of
    #: the bond RPA denominator (the historical ``bond_channels._BOND_COND_FLOOR``)
    #: and the policy a violation DURING the self-consistency is treated with.
    _GUARD_DENSITY_TOL = 1.0e-8
    _GUARD_BOND_COND_TOL = 1.0e-3
    _GUARD_POLICIES = ("refuse", "warn")

    #: the accepted ``flex_second_order`` values. ``"takimoto"`` (the
    #: Takimoto-Hotta-Ueda effective interaction) was retired by issue #253
    #: and is refused with :attr:`_RETIRED_SECOND_ORDER_MESSAGE`.
    _SECOND_ORDER_VALUES = ("local",)
    _RETIRED_SECOND_ORDER = "takimoto"
    _RETIRED_SECOND_ORDER_MESSAGE = (
        '[mode.param] flex_second_order = "takimoto" was retired (issue #253): the '
        'Takimoto-Hotta-Ueda effective interaction 3/2 Us chi_s Us + 1/2 Uc chi_c Uc '
        '- 1/4 (Us+Uc) chi0 (Us+Uc) is not exact at second order for multi-orbital '
        'and off-site interactions, and its ring was contracted in a non-conserving '
        'pair orientation. Use '
        'flex_second_order = "local" (the default; the exact local second-order '
        'kernel) or drop the key. Results of H-wave 2.0.0 and earlier, which used '
        'this kernel, can be reproduced only with an earlier release.')
    #: the accepted ``longitudinal_bond_pairing`` values and the channel tuple
    #: each of them selects ("none" stays the string, so the absence of the
    #: step is not an empty tuple that reads as "every channel")
    _PAIRING_VALUES = {"none": "none", "singlet": ("singlet",), "triplet": ("triplet",),
                       "both": ("singlet", "triplet")}
    #: the ``[eliashberg]`` keys that describe WHERE the data comes from or
    #: WHICH backend runs the kernel: in-process both are the FLEX solve's own,
    #: so these are ignored (with one INFO line) rather than refused -- the same
    #: file is a normal hwave_sc input.
    _PAIRING_IGNORED_KEYS = ("gpu", "gpu_required", "bond_channels", "chi0q_mode", "frequency",
                             "flex_bond_archive", "bond_green", "bond_max_shells")

    @staticmethod
    def _parse_flex_keys(info_mode):
        """Every FLEX-only raw key, parsed BEFORE the base constructor
        (spec 2026-09-08 section 3): flex_second_order first (type/value,
        step 1), then the Phase B keys."""
        param = ParamDict(info_mode.get("param", {}) or {})
        out = {"flex_second_order": "local", "flex_second_order_explicit": False}
        if "flex_second_order" in param:
            v = param["flex_second_order"]
            if isinstance(v, str) and v.strip().lower() == FLEX._RETIRED_SECOND_ORDER:
                raise ValueError(FLEX._RETIRED_SECOND_ORDER_MESSAGE)
            if not isinstance(v, str) or v.strip().lower() not in FLEX._SECOND_ORDER_VALUES:
                raise ValueError(
                    "[mode.param] flex_second_order must be one of {} (case-insensitive), "
                    "got {!r}".format(list(FLEX._SECOND_ORDER_VALUES), v))
            out["flex_second_order"] = v.strip().lower()
            out["flex_second_order_explicit"] = True
        out.update(FLEX._parse_phase_b_keys(info_mode))
        return out

    @staticmethod
    def _parse_guard_density_tol(param, hf_on):
        """``flex_hf_density_tol`` (issue #199): the relative Frobenius
        tolerance of the Hermitian symmetry ``rho_ab(r) = conj(rho_ba(-r))``
        of the equal-time density. Meaningful only with the Hartree-Fock
        term, so with ``flex_hartree_fock`` off a set key is warned about
        once and ignored (the stale-key pattern)."""
        import numbers
        default = FLEX._GUARD_DENSITY_TOL
        if "flex_hf_density_tol" not in param:
            return default
        if not hf_on:
            logger.warning(
                "[mode.param] flex_hf_density_tol set but flex_hartree_fock is not true; "
                "the equal-time density is not evaluated, so the key is ignored (the "
                "default %.1e is kept).", default)
            return default
        v = param["flex_hf_density_tol"]
        if (isinstance(v, bool) or not isinstance(v, numbers.Real)
                or not np.isfinite(float(v)) or float(v) <= 0.0):
            raise ValueError(
                "[mode.param] flex_hf_density_tol must be a finite number > 0 (the relative "
                "Frobenius tolerance of the Hermitian symmetry rho_ab(r) = conj(rho_ba(-r)) "
                "of the equal-time density), got {!r}".format(v))
        return float(v)

    @staticmethod
    def _parse_hf_double_counting(param, hf_on):
        """``flex_hf_double_counting``: the double-counting scheme of the
        Hartree-Fock term. A real scheme subtracts a reference that the
        Hartree-Fock term alone defines, so it needs ``flex_hartree_fock``;
        ``"none"`` (the default) is accepted either way."""
        from hwave.solver import hf_double_counting as dcmod
        if "flex_hf_double_counting" not in param:
            return "none"
        v = param["flex_hf_double_counting"]
        if not isinstance(v, str) or v.strip().lower() not in dcmod.SCHEMES:
            raise ValueError(
                "[mode.param] flex_hf_double_counting must be one of {} "
                "(case-insensitive), got {!r}".format(", ".join(dcmod.SCHEMES), v))
        v = v.strip().lower()
        if v != "none" and not hf_on:
            raise ValueError(
                "[mode.param] flex_hf_double_counting = {!r} corrects the "
                "Hartree-Fock term: set flex_hartree_fock = true, or "
                "flex_hf_double_counting = \"none\"".format(v))
        return v

    @staticmethod
    def _parse_guard_policy(param, active):
        """``flex_guard_policy`` (issue #199): ``"refuse"`` (the default) or
        ``"warn"``. Meaningful only while Phase B is active; otherwise a set
        key is warned about once and ignored."""
        if "flex_guard_policy" not in param:
            return "refuse"
        if not active:
            logger.warning(
                "[mode.param] flex_guard_policy set but neither flex_hartree_fock nor "
                "longitudinal_bond_channels is true; no Phase B guard runs, so the key is "
                "ignored (the default \"refuse\" is kept).")
            return "refuse"
        v = param["flex_guard_policy"]
        if not isinstance(v, str) or v.strip().lower() not in FLEX._GUARD_POLICIES:
            raise ValueError(
                "[mode.param] flex_guard_policy must be \"refuse\" (a guard violation ends "
                "the run; the default) or \"warn\" (a violation DURING the self-consistency "
                "is logged with the iteration and the location and the iteration continues; "
                "the checks of the final state still refuse), got {!r}".format(v))
        return v.strip().lower()

    @staticmethod
    def _parse_phase_b_keys(info_mode):
        """Refusal precedence steps 1-3 on the RAW ``[mode.param]`` (before
        any numerical state exists). Returns the parsed values as a dict;
        stale bond-only keys (gate off) are NOT parsed and are listed in
        one warning."""
        import numbers
        param = ParamDict(info_mode.get("param", {}) or {})
        out = {"phase_b_ir": False}
        # step 1: types of the switches
        for key in FLEX._PHASE_B_SWITCHES:
            v = param.get(key, False)
            if not isinstance(v, (bool, np.bool_)):
                raise ValueError("[mode.param] {} must be a boolean, got {!r}".format(key, v))
            out[key] = bool(v)
        hf_on, gate_on = out["flex_hartree_fock"], out["longitudinal_bond_channels"]
        active = hf_on or gate_on
        out["active"] = active
        stale = [k for k in FLEX._PHASE_B_BOND_KEYS if k in param]
        # the guard keys of issue #199: the two that are not bond-only are
        # parsed (or warned about and ignored) on EVERY path, so that the
        # three attributes always exist with the documented defaults
        out["flex_hf_density_tol"] = FLEX._parse_guard_density_tol(param, hf_on)
        out["flex_guard_policy"] = FLEX._parse_guard_policy(param, active)
        out["flex_hf_double_counting"] = FLEX._parse_hf_double_counting(param, hf_on)
        out["longitudinal_bond_cond_tol"] = FLEX._GUARD_BOND_COND_TOL
        # the in-process pairing selector is validated on EVERY path (the value
        # domain first, then the gate coupling), so that a stale or misspelled
        # key is never silently ignored -- the gate-off branches below return
        # before the other bond keys are parsed (spec 7).
        pv = param.get("longitudinal_bond_pairing", "none")
        if not isinstance(pv, str) or pv.strip().lower() not in FLEX._PAIRING_VALUES:
            raise ValueError(
                "[mode.param] longitudinal_bond_pairing must be one of 'none', 'singlet', "
                "'triplet', 'both' (case-insensitive), got {!r}".format(pv))
        out["longitudinal_bond_pairing"] = FLEX._PAIRING_VALUES[pv.strip().lower()]
        if out["longitudinal_bond_pairing"] != "none" and not gate_on:
            raise ValueError(
                "[mode.param] longitudinal_bond_pairing needs the bond gate "
                "(longitudinal_bond_channels = true)")
        # the spin-orbital bond FLEX (#270): so_bond_layout is read on every
        # path (a stale key is warned about once); its value is validated
        # below, after the other bond keys, on the spin-orbital gate only
        so_gate = gate_on and FLEX._so_flag(info_mode)
        out["so_bond_gate"] = so_gate
        out["so_bond_layout"] = None
        out["so_output_layout"] = None
        if "so_bond_layout" in param and not so_gate:
            logger.warning(FLEX._SO_BOND_LAYOUT_IGNORED)
        # validated on EVERY path (#381)
        itmax = param.get("IterationMax", 100)
        if isinstance(itmax, bool) or not isinstance(itmax, numbers.Integral) or int(itmax) < 0:
            raise ValueError(
                "[mode.param] IterationMax must be an integer >= 0, got {!r}".format(itmax))
        if not active:
            if stale:
                logger.warning(
                    "[mode.param] %s set but longitudinal_bond_channels is not "
                    "true; these bond-only options are ignored (not parsed).",
                    ", ".join(stale))
            out.update(longitudinal_bond_output_full=False,
                       longitudinal_bond_output_layout="npz",
                       longitudinal_bond_freq_batch=None,
                       longitudinal_bond_max_shells=None, longitudinal_bond_memory_cap_gb=8.0,
                       longitudinal_bond_guard_freqs="all",
                       longitudinal_bond_guard_exact="decide",
                       longitudinal_bond_half_grid=False,
                       longitudinal_bond_store="auto")
            return out
        # step 2: domain keys that need no assembly
        nmat = param.get("Nmat", 1024)          # the solver's default grid
        if (isinstance(nmat, bool) or not isinstance(nmat, numbers.Integral) or int(nmat) <= 0
                or int(nmat) % 2 != 0):
            raise ValueError(
                "[mode.param] Nmat must be a positive even integer when flex_hartree_fock or "
                "longitudinal_bond_channels is true (the static Matsubara slice is read at "
                "Nmat//2), got {!r}".format(nmat))
        if out["longitudinal_bond_pairing"] != "none" and int(itmax) < 1:
            # the pairing kernel is built from the LAST map's chibar; with no
            # map there is none (spec 7)
            raise ValueError(
                "[mode.param] longitudinal_bond_pairing needs at least one FLEX map "
                "(IterationMax >= 1), got IterationMax = {}".format(int(itmax)))
        # the SAME canonicalisation the solver itself applies later
        # (hwave.solver.rpa.canonical_scheme_name): this pre-parser runs
        # before any solver exists, so it cannot read the resolved state,
        # and a second spelling rule here is a second accepted input domain
        scheme = canonical_scheme_name(info_mode.get("calc_scheme", "auto"))
        if scheme not in ("general", "auto"):
            raise ValueError(
                "flex_hartree_fock / longitudinal_bond_channels require calc_scheme='general' "
                "(or 'auto' resolving to it), got {!r}".format(scheme))
        basis = str(param.get("matsubara_basis", "uniform")).lower()
        if basis not in ("uniform", "ir"):
            raise ValueError(
                "[mode.param] matsubara_basis must be 'uniform' or 'ir', got '{}'".format(basis))
        sub = FLEX._folding_subshape(param)
        if basis == "ir":
            FLEX._check_phase_b_ir_scope(info_mode, param, gate_on, sub)
        out["phase_b_ir"] = basis == "ir"
        if sub is not None:
            raise ValueError(
                "[mode.param] a sublattice (SubShape={}) is not supported with flex_hartree_fock / "
                "longitudinal_bond_channels; run with SubShape = [1, 1, 1] (as many entries "
                "as CellShape)".format(sub))
        # step 3: gate-HF coupling
        if gate_on and not hf_on:
            raise ValueError(
                "[mode.param] longitudinal_bond_channels=true in FLEX requires "
                "flex_hartree_fock=true (the bond-resolved channel renormalises the band with "
                "the self-consistent Hartree-Fock term; set both keys)")
        if not gate_on and stale:
            logger.warning(
                "[mode.param] %s set but longitudinal_bond_channels is not true; these "
                "bond-only options are ignored (not parsed).", ", ".join(stale))
            out.update(longitudinal_bond_output_full=False,
                       longitudinal_bond_output_layout="npz",
                       longitudinal_bond_freq_batch=None,
                       longitudinal_bond_max_shells=None, longitudinal_bond_memory_cap_gb=8.0,
                       longitudinal_bond_guard_freqs="all",
                       longitudinal_bond_guard_exact="decide",
                       longitudinal_bond_half_grid=False,
                       longitudinal_bond_store="auto")
            return out
        v = param.get("longitudinal_bond_output_full", False)
        if not isinstance(v, (bool, np.bool_)):
            raise ValueError("[mode.param] longitudinal_bond_output_full must be a boolean, got {!r}".format(v))
        out["longitudinal_bond_output_full"] = bool(v)
        # the spin-orbital bond archive (#270): whether the layout was SET is
        # read before its value check (unset lets the archive choose: the
        # single-file npz unless a member is above the small-array bound)
        so_layout_set = so_gate and "longitudinal_bond_output_layout" in param
        # the on-disk layout of the bond archive (issue #205)
        layout = param.get("longitudinal_bond_output_layout", "npz")
        if not isinstance(layout, str) or layout.strip().lower() not in FLEX._BOND_OUTPUT_LAYOUTS:
            raise ValueError(
                "[mode.param] longitudinal_bond_output_layout must be \"npz\" or \"sidecar\" "
                "(\"npz\" writes the single-file archive, the default; \"sidecar\" writes "
                "an index npz plus the two big channel members as memory-mappable .npy files next "
                "to it), got {!r}".format(layout))
        out["longitudinal_bond_output_layout"] = layout.strip().lower()
        out["so_output_layout"] = out["longitudinal_bond_output_layout"] if so_layout_set \
            else None
        # the archive is only written with longitudinal_bond_output_full = true;
        # a sidecar request without it changes nothing, so warn once
        if out["longitudinal_bond_output_layout"] == "sidecar" and not out["longitudinal_bond_output_full"]:
            logger.warning(
                "[mode.param] longitudinal_bond_output_layout = \"sidecar\" needs "
                "longitudinal_bond_output_full = true (no bond archive is written otherwise); "
                "the layout is ignored.")
        fb = param.get("longitudinal_bond_freq_batch", None)
        if fb is not None:
            if isinstance(fb, bool) or not isinstance(fb, numbers.Integral) or not (1 <= int(fb) <= int(nmat)):
                raise ValueError(
                    "[mode.param] longitudinal_bond_freq_batch must be an integer in [1, Nmat={}], "
                    "got {!r}".format(int(nmat), fb))
            fb = int(fb)
        out["longitudinal_bond_freq_batch"] = fb
        ms = param.get("longitudinal_bond_max_shells", None)
        if ms is not None:
            if isinstance(ms, bool) or not isinstance(ms, numbers.Integral) or int(ms) < 1:
                raise ValueError("[mode.param] longitudinal_bond_max_shells must be an integer >= 1, got {!r}".format(ms))
            ms = int(ms)
        out["longitudinal_bond_max_shells"] = ms
        if so_gate:
            # spin-orbital: None (unset) is 0.8 x the available memory and 0
            # disables the check; the raw value is validated by the
            # preflight (so_bond.resolve_host_cap)
            out["longitudinal_bond_memory_cap_gb"] = param.get(
                "longitudinal_bond_memory_cap_gb", None)
        else:
            cap = param.get("longitudinal_bond_memory_cap_gb", 8.0)
            if isinstance(cap, bool) or not isinstance(cap, numbers.Real) or not np.isfinite(float(cap)) or cap <= 0:
                raise ValueError("[mode.param] longitudinal_bond_memory_cap_gb must be a finite number > 0 (binary GiB), got {!r}".format(cap))
            out["longitudinal_bond_memory_cap_gb"] = float(cap)
        gf = param.get("longitudinal_bond_guard_freqs", "all")
        if not isinstance(gf, str) or gf.strip().lower() not in ("all", "static"):
            raise ValueError(
                "[mode.param] longitudinal_bond_guard_freqs must be \"all\" (every bosonic frequency "
                "is conditioning-checked; the default) or \"static\" (a REDUCED diagnostic: only the "
                "zero frequency is conditioning-checked, and every other slice is checked only for "
                "finiteness and for the consistency of its own solve -- a backward-stable solver "
                "can return a tiny residual for a nearly singular denominator, so \"static\" does "
                "NOT detect every near singularity), got {!r}".format(gf))
        out["longitudinal_bond_guard_freqs"] = gf.strip().lower()
        ge = param.get("longitudinal_bond_guard_exact", "decide")
        if not isinstance(ge, str) or ge.strip().lower() not in ("decide", "always"):
            raise ValueError(
                "[mode.param] longitudinal_bond_guard_exact must be \"decide\" (the default: "
                "on the GPU path, a frequency batch whose device-side interval already proves "
                "that no block can fail the conditioning guard is passed without the exact "
                "host SVD, and the bracket of its minimum is logged) or \"always\" (every "
                "guarded block that could be the minimum is decomposed exactly in every "
                "iteration), got {!r}".format(ge))
        out["longitudinal_bond_guard_exact"] = ge.strip().lower()
        # issue #223: store only the non-negative half of the bosonic grid
        hg = param.get("longitudinal_bond_half_grid", False)
        if not isinstance(hg, (bool, np.bool_)):
            raise ValueError(
                "[mode.param] longitudinal_bond_half_grid must be a boolean, got {!r}".format(hg))
        out["longitudinal_bond_half_grid"] = bool(hg)
        if out["longitudinal_bond_half_grid"]:
            from hwave.solver.spin_orbital import resolve_flag
            if resolve_flag(info_mode):
                raise ValueError(
                    "[mode.param] longitudinal_bond_half_grid = true does not support "
                    "[mode] enable_spin_orbital = true (the half grid rests on the symmetry "
                    "X(q, l) = X(q, Nmat - l)^dagger, which is verified for the spin-free "
                    "bond channels only).")
        # issue #275: where the bond block store lives
        bs = param.get("longitudinal_bond_store", "auto")
        if not isinstance(bs, str) or bs.strip().lower() not in FLEX._BOND_STORE_VALUES:
            raise ValueError(
                "[mode.param] longitudinal_bond_store must be \"auto\" (the default: on the "
                "GPU backend the bond block store is kept in device memory when the device "
                "admission says it fits, otherwise in host memory), \"host\" (always in host "
                "memory) or \"device\" (always in device memory; refused when it does not fit "
                "or when the GPU backend is not active), got {!r}".format(bs))
        out["longitudinal_bond_store"] = bs.strip().lower()
        if (out["longitudinal_bond_store"] == "device"
                and not _bk.as_bool(param.get("gpu", False))):
            raise ValueError(
                "[mode.param] longitudinal_bond_store = \"device\" needs gpu = true (the bond "
                "block store can only be kept in device memory on the GPU backend); use "
                "\"auto\" or \"host\".")
        ct = param.get("longitudinal_bond_cond_tol", FLEX._GUARD_BOND_COND_TOL)
        if (isinstance(ct, bool) or not isinstance(ct, numbers.Real)
                or not np.isfinite(float(ct)) or not (0.0 < float(ct) < 1.0)):
            raise ValueError(
                "[mode.param] longitudinal_bond_cond_tol must be a finite number in (0, 1) "
                "(the conditioning floor of the enlarged bond RPA denominator, applied to "
                "both the relative sigma_min/sigma_max and the absolute "
                "sigma_min/max(1, sigma_max); default {:.1e}), got {!r}".format(
                    FLEX._GUARD_BOND_COND_TOL, ct))
        out["longitudinal_bond_cond_tol"] = float(ct)
        if so_gate:
            FLEX._parse_so_bond_keys(param, out)
        return out

    #: the head of every refusal of the Hartree-Fock FLEX on the IR basis
    _PHASE_B_IR_HEAD = ("[mode.param] matsubara_basis = 'ir' with flex_hartree_fock = true "
                        "runs the spin-free general FLEX without the bond "
                        "channels only")

    @staticmethod
    def _folding_subshape(param):
        """The sublattice of the raw ``[mode.param]`` table as a string for
        the refusals, or None when the lattice is not folded. An omitted
        ``SubShape`` is resolved as ``Lattice`` resolves it, to ``CellShape``
        (issue #427). It only tells a folded shape from an unfolded one;
        whether the shape is valid is checked by ``Lattice``."""
        written = "SubShape" in param
        sub = param.get("SubShape" if written else "CellShape", None)
        sub = list(sub) if isinstance(sub, (list, tuple)) else [sub]
        if all(n is None or n == 1 for n in sub):
            return None
        return str(sub) if written else "{}, the default CellShape: the key is omitted".format(sub)

    @staticmethod
    def _check_phase_b_ir_scope(info_mode, param, gate_on, sub):
        """The scope of the Hartree-Fock FLEX on the IR basis (issue #400),
        on the raw ``[mode]`` table: the bond gate, spin-orbital mode, a
        sublattice and the GPU backend are refused, each by name. A
        spin-resolved Transfer is refused in :meth:`_install_phase_b_keys`
        and a spin-free Extern in :meth:`_phase_b_preflight` (both need the
        interaction input)."""
        H = FLEX._PHASE_B_IR_HEAD
        if gate_on:
            raise ValueError(
                H + "; it does not support longitudinal_bond_channels = true (the IR fit of "
                "the bond susceptibilities is ill-conditioned). Use matsubara_basis = "
                "'uniform' for the bond-resolved FLEX.")
        if FLEX._so_flag(info_mode):
            raise ValueError(
                H + "; it does not support [mode] enable_spin_orbital = true. Use "
                "matsubara_basis = 'uniform' for the spin-orbital FLEX.")
        if sub is not None:
            raise ValueError(
                H + "; it does not support a sublattice (SubShape={}). Run with "
                "SubShape = [1, 1, 1] (as many entries as CellShape).".format(sub))
        if _bk.as_bool(param.get("gpu", False)):
            raise ValueError(
                H + "; it does not run on the GPU backend in this version (gpu = true). "
                "Remove gpu or set it to false.")

    def _bond_memory_cap_parsed_elsewhere(self):
        """The spin-orbital bond FLEX keeps the raw memory cap (validated by
        its admission, :func:`hwave.solver.so_bond.resolve_host_cap`); the
        RPA base parser does not check it then."""
        return bool(self._phase_b_raw.get("so_bond_gate", False))

    def _offsite_pairhop_in_bond_vertex(self):
        """Both spin-free and spin-orbital FLEX carry off-site PairHop in
        the bond vertex. RPA builds the interaction before FLEX installs
        the parsed switches, so use the FLEX setting directly."""
        return self._phase_b_raw["longitudinal_bond_channels"]

    @staticmethod
    def _so_flag(info_mode):
        """``[mode] enable_spin_orbital`` for the pre-parser, without its
        notices (the solver resolves and reports the flag itself; a value it
        refuses reads as false here)."""
        value = CaseInsensitiveDict(info_mode or {}).get("enable_spin_orbital", False)
        try:
            return _bk.strict_bool(value, "[mode] enable_spin_orbital")
        except ValueError:
            return False

    @staticmethod
    def _parse_so_bond_keys(param, out):
        """The bond keys of the spin-orbital bond FLEX (#270), after the
        value checks of every bond key: the options it does not provide in
        this version are refused (in this order), and ``so_bond_layout`` is
        validated (``None`` when unset, meaning ``"auto"``)."""
        from hwave.solver import so_bond
        H = FLEX._SO_BOND_HEAD
        if out["longitudinal_bond_pairing"] != "none":
            raise ValueError(
                H + " does not run the in-process pairing in this version (it arrives in a "
                "later version); remove longitudinal_bond_pairing.")
        if out["longitudinal_bond_guard_freqs"] == "static":
            raise ValueError(
                H + " guards every bosonic frequency (exactly on the host, with the "
                "conditioning interval on the device); remove longitudinal_bond_guard_freqs or "
                "set it to \"all\".")
        # longitudinal_bond_guard_exact acts on the device only: said here
        # without gpu = true; with it, at the solve entry when the run
        # computes on the host (FLEX._so_bond_backend_admission)
        out["so_guard_exact_set"] = "longitudinal_bond_guard_exact" in param
        if out["so_guard_exact_set"] and not _bk.as_bool(param.get("gpu", False)):
            logger.info(FLEX._SO_GUARD_EXACT_INFO)
        if "so_bond_layout" in param:
            v = param["so_bond_layout"]
            if isinstance(v, str) and v.strip().lower() in so_bond.LAYOUT_KEY_VALUES:
                v = v.strip()
            out["so_bond_layout"] = so_bond.parse_layout_key(
                v, key="[mode.param] so_bond_layout")

    def _install_phase_b_keys(self):
        raw = self._phase_b_raw
        self.flex_hartree_fock = raw["flex_hartree_fock"]
        # the FLEX meaning of the gate key (the RPA base parser's value is
        # replaced: it is calc_type-scoped and RPA-owned)
        self.longitudinal_bond_channels = raw["longitudinal_bond_channels"]
        self.longitudinal_bond_output_full = raw["longitudinal_bond_output_full"]
        self.longitudinal_bond_output_layout = raw["longitudinal_bond_output_layout"]
        self.longitudinal_bond_freq_batch = raw["longitudinal_bond_freq_batch"]
        self.longitudinal_bond_max_shells = raw["longitudinal_bond_max_shells"]
        self.longitudinal_bond_memory_cap_gb = raw["longitudinal_bond_memory_cap_gb"]
        self.longitudinal_bond_guard_freqs = raw["longitudinal_bond_guard_freqs"]
        self.longitudinal_bond_guard_exact = raw["longitudinal_bond_guard_exact"]
        self.longitudinal_bond_pairing = raw["longitudinal_bond_pairing"]
        self.longitudinal_bond_half_grid = raw["longitudinal_bond_half_grid"]
        self.longitudinal_bond_store = raw["longitudinal_bond_store"]
        #: the so_bond_layout request of the spin-orbital bond FLEX (None: "auto")
        self.so_bond_layout = raw["so_bond_layout"]
        #: the longitudinal_bond_output_layout request of the spin-orbital bond
        #: archive (None: unset, the archive chooses; "npz" or "sidecar")
        self._so_output_layout = raw.get("so_output_layout")
        # the guard surface of issue #199
        self.flex_hf_density_tol = raw["flex_hf_density_tol"]
        self.longitudinal_bond_cond_tol = raw["longitudinal_bond_cond_tol"]
        self.flex_guard_policy = raw["flex_guard_policy"]
        #: the Hartree-Fock double-counting scheme ("none" or a scheme of
        #: hf_double_counting.SCHEMES), set on every FLEX instance
        self.flex_hf_double_counting = raw["flex_hf_double_counting"]
        #: transient guard violations tolerated under flex_guard_policy =
        #: "warn" in THIS run (reset at solve entry)
        self.flex_guard_violations = 0
        self._phase_b_active = raw["active"]
        if self._phase_b_active and str(self.calc_scheme).lower() != "general":
            raise ValueError(
                "[mode.param] flex_hartree_fock / longitudinal_bond_channels require "
                "calc_scheme='general'; calc_scheme='auto' resolved to {!r} for this "
                "interaction set -- set calc_scheme = \"general\" explicitly".format(
                    self.calc_scheme))
        #: True when the Phase B loop runs on the IR basis (issue #400)
        self._phase_b_ir = bool(self._phase_b_active and raw.get("phase_b_ir", False))
        if self._phase_b_ir and self._so_spinful:
            # a spin-resolved (9-column) Transfer takes the spinful route
            # without enable_spin_orbital (#323); the pre-parser cannot see it
            raise ValueError(
                FLEX._PHASE_B_IR_HEAD + "; it does not support {}. Use matsubara_basis = "
                "'uniform' for the spinful FLEX.".format(_spinful_term(self.ham_info)))
        if self._phase_b_active:
            logger.info("    flex_hartree_fock = {}".format(self.flex_hartree_fock))
            logger.info("    longitudinal_bond_channels (FLEX) = {}".format(
                self.longitudinal_bond_channels))
            logger.info("    longitudinal_bond_pairing = {}".format(
                self.longitudinal_bond_pairing))

    def _install_pairing_controls(self, eliashberg_param):
        """The ``[eliashberg]`` table of the FLEX input, evaluated once at
        construction (spec 7). ``self._pairing_controls`` is a
        :class:`~hwave.solver.eliashberg.bond_io.PairingControls` when the
        in-process pairing step is requested and ``None`` otherwise."""
        from hwave.solver.eliashberg.bond_io import PairingControls
        from hwave.solver.eliashberg.static import IN_PROCESS_DEFAULT_SOLVER_MODE
        self._pairing_controls = None
        types = self.longitudinal_bond_pairing
        if types == "none":
            if eliashberg_param:
                # one input file serving hwave and then hwave_sc is a normal
                # workflow, not a mistake
                logger.info("[eliashberg] table present but longitudinal_bond_pairing is "
                            "'none': ignored (it configures hwave_sc, not this run)")
            return
        # qlms.run has done this; FLEX can also be constructed directly
        table = input_spec.checked({"eliashberg": eliashberg_param or {}}, "hwave_sc",
                                   logger.name)["eliashberg"]
        if "pairing_type" in table:
            raise ValueError(
                "in-process pairing selects its channels with [mode.param] "
                "longitudinal_bond_pairing; remove [eliashberg] pairing_type")
        ignored = [k for k in FLEX._PAIRING_IGNORED_KEYS if k in table]
        if ignored:
            logger.info("[eliashberg] keys ignored in-process (the FLEX solve's backend and "
                        "data are used): %s", ", ".join(ignored))
            for k in ignored:
                table.pop(k)
        # the in-process step defaults to the ARPACK eigenvalue solver: the
        # repulsive-dominant singlet kernel defeats an unshifted power
        # iteration, and this is how hwave_sc is used on the same archive
        self._pairing_controls = PairingControls.from_param(
            table, pairing_types=types,
            default_solver_mode=IN_PROCESS_DEFAULT_SOLVER_MODE)

    def _spin_orbital_seed(self, green_info, expected_shape):
        """The zero seed of the spin-orbital Hartree-Fock FLEX (#83).

        A seed (sigma_init) and a user mean field (trans_mod / green_init)
        are spin-free objects in the Hartree-Fock FLEX seed semantics; their
        spin-orbital counterparts are not defined in this version, so they
        are refused rather than reinterpreted."""
        for key in ("sigma_init_envelope", "sigma_init", "trans_mod", "green_init"):
            if green_info.get(key) is not None:
                name = "sigma_init" if key == "sigma_init_envelope" else key
                raise ValueError(
                    "[mode] enable_spin_orbital = true (FLEX) does not accept {} in this "
                    "version: the spin-orbital run starts from the bare Hartree-Fock "
                    "state.".format(name))
        nb, nmat, nvol, no, _ = (int(x) for x in expected_shape)
        return (np.zeros((nb, 1, nvol, no, no), dtype=np.complex128),
                np.zeros(tuple(expected_shape), dtype=np.complex128))

    def _assemble_static_seed(self, green_info, expected_shape):
        """Refusal precedence steps 4-5 and the seed matrix (spec 2.3, D7,
        D10, D15) under flex_hartree_fock=true. Returns
        ``(sigma_static (nb, 1, nvol, norb, norb), sigma_fluct
        (expected_shape))`` as fresh arrays; ``green_info`` is not
        modified (inputs are preserved)."""
        from hwave.solver import flex_hf, hartree_fock as _hf
        nb, nmat, nvol, norb, _ = (int(x) for x in expected_shape)
        env = green_info.get("sigma_init_envelope")
        has_tm = "trans_mod" in green_info
        has_gi = "green_init" in green_info
        # step 4: copied mean-field assembly and spin classification
        delta_h = None
        if has_tm or has_gi:
            if has_tm and has_gi:
                logger.info("flex_hartree_fock: both trans_mod and green_init "
                            "are given; trans_mod takes precedence (as in the "
                            "legacy H0 path) and green_init is ignored")
            if has_tm:
                h_mod = np.array(green_info["trans_mod"], dtype=np.complex128, copy=True)
            else:
                h_mod = self._calc_trans_mod_copy(green_info["green_init"])
            h_mod = h_mod.reshape(nvol, 2, norb, 2, norb)
            off = max(float(np.max(np.abs(h_mod[:, 0, :, 1, :]))),
                      float(np.max(np.abs(h_mod[:, 1, :, 0, :]))))
            diff = float(np.max(np.abs(h_mod[:, 0, :, 0, :] - h_mod[:, 1, :, 1, :])))
            scale = max(1.0, float(np.max(np.abs(h_mod))))
            if off > 1e-12 * scale or diff > 1e-12 * scale:
                raise ValueError(
                    "flex_hartree_fock=true requires a spin-free mean field: the supplied "
                    "trans_mod/green_init is spin-mixing ({:.3e}) or spin-diagonal with unequal "
                    "blocks ({:.3e}); Phase B is spin-free only".format(off, diff))
            if self.ham_info.ham_extern_q is not None:
                raise ValueError("flex_hartree_fock=true does not support an external field "
                                 "(spin-diagonal H0)")
            h0_bare = np.array(self.ham_info.ham_trans_q, dtype=np.complex128,
                               copy=True).reshape(nvol, norb, norb)
            delta_h = h_mod[:, 0, :, 0, :] - h0_bare
        # step 5: seed file semantics
        static = np.zeros((nb, 1, nvol, norb, norb), dtype=np.complex128)
        # the fluctuation seed of a split archive, else zero: on the IR basis
        # (#400) the zero is allocated on the nodes by _phase_b_ir_fluct_seed,
        # never on the uniform (nb, Nmat, nvol, n, n) grid
        fluct = None
        if env is not None:
            if env.marker == "split":
                if delta_h is not None:
                    raise ValueError(
                        "sigma_init '{}' is a split self-energy archive and a mean field "
                        "(trans_mod/green_init) is also given; remove trans_mod/green_init "
                        "when resuming from a Phase B sigma archive, or fold the mean field "
                        "into the archive's sigma_static with hwave_sigma_split".format(env.file_name))
                ir_meta = getattr(env, "ir_meta", None)
                seed_shape = tuple(expected_shape)
                if ir_meta is not None:
                    # an IR-native split archive (#400): sigma_fluct on the
                    # writer's fermionic nodes; read_init admitted it only on
                    # an IR run, which regrids it onto its own nodes
                    # (_phase_b_ir_fluct_seed)
                    seed_shape = (nb, int(np.asarray(ir_meta["freq_n"]).size), nvol,
                                  norb, norb)
                static, fluct = flex_hf.validate_split_seed(env, seed_shape)
                self._phase_b_seed_source = ("ir_native", ir_meta) if ir_meta is not None \
                    else ("uniform", None)
                if getattr(self, "longitudinal_bond_half_grid", False):
                    # issue #223: the half grid rebuilds nu < 0 from
                    # chibar(-i nu) = chibar(i nu)^dagger, which needs
                    # G(k, -i w) = G(k, i w)^dagger, i.e. a seed with
                    # Sigma(k, -i w) = Sigma(k, i w)^dagger
                    dev = _half_grid.seed_mirror_deviation(fluct)
                    if dev > FLEX._HALF_GRID_SEED_TOL:
                        raise ValueError(
                            "sigma_init '{}': longitudinal_bond_half_grid = true needs a seed "
                            "with sigma_fluct(k, -i w) = sigma_fluct(k, i w)^dagger, but the "
                            "relative deviation is {:.3e} (tolerance {:.0e}); use a seed from a "
                            "converged run or set longitudinal_bond_half_grid = false.".format(
                                env.file_name, dev, FLEX._HALF_GRID_SEED_TOL))
                # (the outer-window diagnostic reads a uniform grid)
                diag = (flex_hf.split_tail_diagnostic(fluct, nmat) if ir_meta is None
                        else None)
                if diag is not None and diag[0] > 0.1 and diag[1] > 1e-8:
                    logger.warning(
                        "sigma_init '{}': sigma_fluct carries a frequency-independent "
                        "remainder on the outer Matsubara window (pair-even/pair-odd ratio "
                        "{:.3e}, max |even| {:.3e}); a constant part in sigma_fluct degrades "
                        "the density truncation from O(Nmat^-3) towards O(Nmat^-1). Move the "
                        "static part into sigma_static (e.g. with hwave_sigma_split "
                        "--static).".format(env.file_name, diag[0], diag[1]))
            else:
                raise ValueError(
                    "sigma_init '{}' carries sigma_convention={!r}; a run with "
                    "flex_hartree_fock=true accepts only a \"split\" archive. Convert it "
                    "with: hwave_sigma_split {} out.npz --static static.npz (or --zero-static, "
                    "or --uhfk-trans-mod ...)".format(env.file_name, env.marker, env.file_name))
        elif delta_h is not None:
            static[:, 0] = delta_h[None]
        if fluct is None and not getattr(self, "_phase_b_ir", False):
            fluct = np.zeros(tuple(expected_shape), dtype=np.complex128)
        # checkpoint 4b: the assembled static seed
        if not np.all(np.isfinite(static)):
            raise _hf.NonFiniteError("the assembled static self-energy seed is not finite")
        ok, err = _hf.is_hermitian_batch(static[:, 0], 1e-10)
        if not ok:
            raise ValueError("the assembled static self-energy seed is not Hermitian "
                             "(relative deviation {:.3e})".format(err))
        return static, fluct

    def _init_spin_orbital(self):
        """Admit a one-body term that carries a spin index -- ``[mode]
        enable_spin_orbital = true`` (#83) or a spin-resolved (9-column)
        Transfer (#323) -- the spinful general FLEX of Hartree-Fock FLEX.

        H0 is kept in its full ``nd x nd`` form (``nd = 2 norb``, spin-block
        order of :mod:`hwave.solver.spin_orbital`; the spin-orbital file is
        reordered from its interleaved index, the spin-resolved one arrives
        in that order) even when it is spin-diagonal, and
        the fluctuation part is built from the antisymmetrized spinful
        vertex (see :meth:`_flex_compute_veff_spinful`). This version takes
        the Hartree-Fock FLEX route only (``flex_hartree_fock = true``,
        whose first order is the self-consistent Hartree-Fock of every
        term), with the exact second order (``flex_second_order =
        "local"``). Without the bond channels it takes on-site interactions
        only (checked in :meth:`_validate_phase_b_interactions`); with
        ``longitudinal_bond_channels = true`` it is the spin-orbital
        bond-resolved FLEX of #270 (``self._so_bond``), admitted by
        :meth:`_phase_b_preflight` (with ``gpu = true``: once the backend is
        known, :meth:`_so_bond_backend_admission`). The bond-resolved FLEX is
        built from the spin-orbital entry context, so a spin-resolved
        Transfer is refused with the bond channels."""
        g = "{} (FLEX)".format(_spinful_label(self.ham_info))
        raw = self._phase_b_raw     # installed as attributes only after this init
        if not raw["flex_hartree_fock"]:
            raise ValueError(
                g + " requires [mode.param] flex_hartree_fock = true: the spin-orbital "
                "FLEX takes its first order from the self-consistent Hartree-Fock of "
                "every interaction term.")
        if not self.spinful_vertex_exchange:
            raise ValueError(
                g + " requires spinful_vertex_exchange = true (the antisymmetrized "
                "vertex is what makes the second order exact).")
        if raw["longitudinal_bond_channels"]:
            if not getattr(self.ham_info, "enable_spin_orbital", False):
                # a spin-resolved (9-column) Transfer (#323): the bond FLEX
                # below reads ham_info.so_context, which only spin-orbital
                # mode builds
                raise ValueError(
                    g + " does not support longitudinal_bond_channels (the bond-resolved "
                    "spinful FLEX is available with [mode] enable_spin_orbital = true "
                    "only).")
            # the spin-orbital bond FLEX (#270)
            H = FLEX._SO_BOND_HEAD
            if raw["flex_guard_policy"] == "warn":
                logger.warning(
                    H + ": flex_guard_policy = \"warn\" relaxes the density guard only; the "
                    "bond dressing guard refuses a near-singular block (lower "
                    "longitudinal_bond_cond_tol to admit it).")
            self._so_bond = True
        self._so_spinful = True
        self._keep_spinful = True

    #: the same-site pair space of the general scheme (#394); None means all
    #: norb**2 pairs. Final after :meth:`_resolve_pair_space`.
    _pair_space = None
    #: the second-order factor pack restricted to the pair space (#394)
    _pair_factors = None
    #: the pair transpose of the pair space as a flat (n*n,) permutation
    _pair_tperm = None
    #: the index arrays of :meth:`_sigma_contract_pairs`, on the array module
    #: of the solve; see :meth:`_pair_sigma_blocks`. Solve-scoped.
    _pair_sigma_index = None
    #: ``[file.output] chi_full`` (#394): rebuild and write the full chi
    #: layout after a restricted solve. Read from the ``[file.output]``
    #: mapping by :meth:`check_output_paths`, which ``hwave.qlms.run`` calls
    #: before the solve.
    chi_full = False
    #: the in-memory contract of the chi results (#394). None: the chi
    #: results (``green_info["chi0q"]``, ``["chiq_s"]``, ``["chiq_c"]``, and
    #: ``self.chi_s`` / ``self.chi_c``) have the full orbital-pair layout.
    #: A :class:`~hwave.solver.pair_space.PairSpace`: they are the compact
    #: ``(nmat, nvol, |P|, |P|)`` blocks on its pairs (a restricted solve
    #: without ``chi_full``); nothing outside ``P x P`` is held, and nothing
    #: is zero-padded. Set by every solve.
    chi_pair_space = None

    def _init_pair_space(self):
        """``self._pair_space`` from ``flex_pair_space``: the same-site pairs
        of the general scheme, or None (spin-orbital, bond gate, reduced
        scheme, ``"full"``, or when every pair is on one site). Runs after
        the Phase B keys are installed because the bond gate is read there.
        Each solve settles it in :meth:`_resolve_pair_space`."""
        self._pair_space = None
        if (self.flex_pair_space == "full" or self._so_spinful
                or getattr(self, "enable_spin_orbital", False)
                or getattr(self, "longitudinal_bond_channels", False)
                or self.calc_scheme == "reduced"):
            return
        from hwave.solver.pair_space import build_pair_space
        ps = build_pair_space(self.ham_info, self.lattice, self.norb)
        if not ps.is_full:
            self._pair_space = ps

    def _resolve_pair_space(self):
        """Settle the pair space of this solve (#394): build the full S/C
        matrices, check that they and the second-order factors live in
        ``P x P`` and cache their restrictions. When some entry reaches a
        pair outside ``P`` the solve falls back to all ``norb**2`` pairs with
        a WARNING; nothing is ever truncated. A no-op when no restriction
        applies, so that path is exactly the full one."""
        ps = self._pair_space
        if ps is None:
            return
        from hwave.solver import pair_space as _psm
        from hwave.solver import second_order as _so
        cache = self._myo_sc_cache
        if cache is not None and cache[0].shape[-1] == ps.n:
            return                      # already resolved in this solve
        Us, Uc = cache if cache is not None else self._build_myo_sc_cache()
        factors = self._second_order_factors
        fp = None
        ok = bool(_psm.support_within(Us, ps)) and bool(_psm.support_within(Uc, ps))
        if ok and factors is not None:
            fp = _so.restrict_factors(factors, ps)
            ok = fp is not None
        if not ok:
            logger.warning(
                "general FLEX: the interaction reaches pairs outside the same-site set; "
                "solving on all {} orbital pairs instead of {}".format(ps.norb ** 2, ps.n))
            self._pair_space = None
            self._pair_factors = None
            self._pair_tperm = None
            return
        self._myo_sc_cache = (np.ascontiguousarray(_psm.restrict(Us, ps)),
                              np.ascontiguousarray(_psm.restrict(Uc, ps)))
        self._pair_factors = fp
        t = _psm.pair_transpose_index(ps)
        self._pair_tperm = (t[:, None] * ps.n + t[None, :]).reshape(-1)
        logger.info("general FLEX: pair space restricted to {} of {} pairs (same-site)"
                    .format(ps.n, ps.norb ** 2))

    def _chi0_pairs(self):
        """The ``pairs=`` argument of the general bubble: the pair rows of
        the pair space, or None (all pairs)."""
        if self._pair_space is None or not self._flex_general:
            return None
        return self._pair_space.pairs

    def _active_second_order_factors(self):
        """The host factor pack the general solve uses: the restricted one
        on the pair space, the full one otherwise."""
        if self._pair_space is not None and self._pair_factors is not None:
            return self._pair_factors
        return self._second_order_factors

    def _rebuild_full_chi(self, green_scf, green0_tail, beta, chi0_p, chi_s_p, chi_c_p):
        """The full-layout ``(chi0q, chi_s, chi_c)`` of a restricted solve
        (#394), from the full bubble of the Green function the last
        restricted bubble was built from and the channel solutions on ``P``
        (:func:`hwave.solver.pair_space.rebuild_full_chi`; spin ``H = -Us``,
        charge ``H = +Uc``, as in :meth:`_solve_channels_general`). The
        ``P x P`` blocks are those of the restricted solve. Runs only under
        ``[file.output] chi_full``; otherwise the full bubble is never
        computed."""
        from hwave.solver import pair_space as _psm
        ps = self._pair_space
        if self.use_ir:
            chi0 = self._calc_chi0q_general_ir(green_scf, beta)
        else:
            chi0 = self._calc_chi0q(green_scf, green0_tail, beta)
        assert chi0.shape[0] == 1
        chi0 = chi0[0]
        xp = _bk.array_module_of(chi0)
        Us, Uc = self._myo_sc_cache
        chi_s = _psm.rebuild_full_chi(chi0, chi_s_p, xp.asarray(Us), ps, -1.0)
        chi_c = _psm.rebuild_full_chi(chi0, chi_c_p, xp.asarray(Uc), ps, +1.0)
        n2 = ps.norb * ps.norb
        flat = xp.asarray(ps.flat)
        c0 = chi0.reshape(chi0.shape[0], chi0.shape[1], n2, n2)
        c0[:, :, flat[:, None], flat[None, :]] = chi0_p
        return c0.reshape(chi0.shape), chi_s, chi_c

    def _init_flex_param(self):
        """Initialize FLEX-specific parameters."""
        logger.debug(">>> FLEX._init_flex_param")

        from hwave.solver.pair_space import resolve_mode as _pair_space_mode
        self.flex_pair_space = _pair_space_mode(
            self.param_mod.get("flex_pair_space", "auto"))

        # #167: FLEX has no transverse channel, so ring+ladder is invalid
        # for every scheme that reaches FLEX's own logic -- rejected here as
        # step 0, before any scheme logic runs.
        #
        # Note this guard is not the only stop, and deliberately not the
        # first one: an EXPLICIT non-general scheme with
        # calc_type='ring+ladder' is already rejected upstream by the
        # inherited RPA _set_scheme ("calc_type='ring+ladder' requires
        # calc_scheme='general' or 'auto'", logger.error + sys.exit(1)), so
        # explicit reduced never gets here. That precedence is 1.0.x
        # behaviour and is preserved on purpose (pinned by
        # tests/test_auto_scheme_exactness.py::TestFLEXAutoResolution::
        # test_explicit_reduced_ring_ladder_is_stopped_by_the_inherited_gate).
        # What this step-0 guard covers is the rest: 'auto' (which 1.0.x
        # resolved to general and which would otherwise reach the ring-only
        # general path) and an explicit 'general'.
        if getattr(self, "calc_type", "ring") == "ring+ladder":
            msg = ("FLEX does not support calc_type='ring+ladder' (the "
                   "transverse ladder channel); FLEX general is ring-only. "
                   "Use the default calc_type='ring' with "
                   "calc_scheme='general'.")
            logger.error(msg)
            raise ValueError(msg)

        # #167: 'auto' is resolved HERE, at construction -- FLEX's rule reads
        # only the declared interaction types, never H0(k), so there are no
        # late-arriving inputs to wait for (contrast RPA, whose predicate
        # depends on trans_mod / green_init and so resolves at
        # read_init/solve).
        if self.calc_scheme_requested == "auto":
            self._resolve_flex_auto_scheme()
        else:
            self._emit_flex_reduced_diagnostic()

        # flex_second_order applicability (spec 2026-09-08 D2): after the
        # scheme is known, still at construction. RPA canonicalises the scheme
        # name to lower case once at construction; the local below re-applies
        # the same normalisation defensively so every site that keys off the
        # general scheme reads one canonical name.
        scheme = str(self.calc_scheme).lower()
        self.flex_second_order = self._phase_b_raw["flex_second_order"]
        if self._phase_b_raw["flex_second_order_explicit"] and scheme != "general":
            if self.calc_scheme_requested == "auto":
                raise ValueError(
                    '[mode.param] flex_second_order: calc_scheme = "auto" resolved to '
                    '"reduced" for this interaction set; flex_second_order applies to the '
                    'general scheme -- set calc_scheme = "general" explicitly or drop the key')
            raise ValueError(
                '[mode.param] flex_second_order applies to calc_scheme = "general" only '
                '(got calc_scheme = {!r})'.format(self.calc_scheme))
        if scheme == "general":
            logger.info("    flex_second_order = {}".format(self.flex_second_order))

        # FLEX consumes the reduced-shape (4-dim) chi0q and reduces the
        # interaction via the density-density diagonal ('kaabb->kab') on the
        # reduced path.  The 'general' scheme selects the paramagnetic
        # full-vertex multi-orbital path (v1: spin-free only; the spin_mode
        # guard is enforced in solve(), where spin_mode is determined).
        if scheme == "general":
            # FLEX general is the paramagnetic full-vertex path: it sums the
            # RPA *ring* (bubble) series with the full rank-4 vertex. A
            # one-body term that carries a spin index (spin-orbital mode or
            # a spin-resolved Transfer, #323) takes the spinful route.
            if _spinful_one_body(self.ham_info):
                self._init_spin_orbital()
            self._flex_general = True
        elif scheme == "reduced":
            if _spinful_one_body(self.ham_info):
                raise ValueError(
                    "calc_scheme='reduced' FLEX does not support "
                    "{}; use calc_scheme='general' with "
                    "[mode.param] flex_hartree_fock = true.".format(
                        _spinful_term(self.ham_info)))
            self._flex_general = False
        else:
            # ring+ladder was already rejected as step 0 above, and 'auto'
            # was resolved there too: only a genuinely unsupported scheme
            # name can reach here. The assertion is on the REQUESTED string
            # (the one FLEX's resolver keys off), which the inherited
            # _set_scheme canonicalises, so a mis-cased 'AUTO' has taken the
            # auto path above and an unsupported name reaches the actionable
            # ValueError below instead of an AssertionError.
            assert self.calc_scheme_requested != "auto", \
                "auto must be resolved above"
            msg = ("FLEX requires calc_scheme='reduced' or 'general', "
                   "got '{}'.".format(self.calc_scheme))
            logger.error(msg)
            raise ValueError(msg)
        # Exchange/PairHop under reduced are rejected by the
        # consistency check inherited from RPA (one policy for both
        # solvers, #107): their vertex has no density-diagonal content, so
        # the schemes would drop them entirely -- the former warning here
        # called that an 'approximation', which for those types it is not.

        # Second-order kernel factors (spec 2026-09-08 section 2.5). Built
        # once, at CONSTRUCTION, and only for the general scheme under
        # flex_second_order = "local": the compiler's refusals (the D7
        # degenerate-row ValueError and the Hermiticity ValueError) must
        # reach the user before any solve work is done. Deliberately placed
        # AFTER the scheme block above so the enable_spin_orbital refusal --
        # which the compiler does not implement and would otherwise hit as
        # an obscure shape error -- keeps its precedence (#83).
        self._second_order_factors = None
        self._second_order_device = None
        # the spin-orbital path builds its exact second order from the
        # antisymmetrized spinful vertex instead (#83)
        if (scheme == "general" and self.flex_second_order == "local"
                and not self._so_spinful):
            from hwave.solver.offsite import split_locality
            from hwave.solver.second_order import build_factors
            # the q-only second order follows orbital_site (#234); under the
            # bond gate every bond's exchange is resolved, in-cell ones too
            split = split_locality(
                self.ham_info, self.lattice,
                site=(None if getattr(self, "longitudinal_bond_channels", False)
                      else getattr(self.ham_info, "orbital_site", None)))
            # with the bond channels and an off-site Exchange the second order
            # comes from the bond-enlarged factors (built after the memory
            # admission); the q-only off-site factors would be dead weight
            offsite = not (getattr(self, "longitudinal_bond_channels", False)
                           and any(t in split.offsite_types for t in ("Exchange", "PairHop")))
            self._second_order_factors = build_factors(split, self.lattice, self.norb,
                                                       offsite=offsite)
            logger.info("    second-order factors: {} on-site pairs, off-site {}, {:.3f} MiB".format(
                len(self._second_order_factors.triples),
("general" if self._second_order_factors.A_off is not None else
                 "density" if self._second_order_factors.vpair is not None else "no"),
                self._second_order_factors.nbytes / 2 ** 20))

        self.max_iter = int(self.param_mod.get("IterationMax", 100))
        self.mix = float(self.param_mod.get("Mix", 0.2))

        # SCF update scheme: plain linear mixing (default, unchanged), or
        # Anderson acceleration over a short iterate/residual history.
        self.mixing_scheme = str(
            self.param_mod.get("mixing_scheme", "linear")).lower()
        if self.mixing_scheme not in ("linear", "anderson"):
            raise ValueError(
                "mixing_scheme must be 'linear' or 'anderson', got '{}'."
                .format(self.mixing_scheme))
        self.anderson_depth = int(self.param_mod.get("anderson_depth", 5))
        # issue #281: project the self-energy onto the subspace with
        # Sigma(k, i w) = Sigma(k, -i w)^dag after every update (see
        # flex_mixing for the derivation of where the relation is exact).
        self.flex_sigma_hermitian_projection = _bk.strict_bool(
            self.param_mod.get("flex_sigma_hermitian_projection", True),
            "[mode.param] flex_sigma_hermitian_projection")
        # issue #428: the Stoner factor imposed on the ladders of a map whose
        # own factor is >= 1 (None: off)
        self.flex_stoner_cap = self._parse_stoner_cap(
            self.param_mod.get("flex_stoner_cap"))

        # Matsubara-axis representation (design: docs/design/ir-matsubara.md,
        # Stage 2): the default uniform grid, or the sparse-ir intermediate
        # representation. IR computes chi0/Sigma natively on sparse nodes (no
        # uniform-FFT tau products), so the coeff_tail machinery is bypassed.
        self.matsubara_basis = str(
            self.param_mod.get("matsubara_basis", "uniform")).lower()
        if self.matsubara_basis not in ("uniform", "ir"):
            raise ValueError(
                "[mode.param] matsubara_basis must be 'uniform' or 'ir', "
                "got '{}'.".format(self.matsubara_basis))
        self.use_ir = (self.matsubara_basis == "ir")
        self.ir_tol = self.param_mod.get("ir_tol", 1.0e-8)
        self.ir_wmax = self.param_mod.get("ir_wmax")
        if self.use_ir:
            from hwave.solver.ir_axis import positive_number
            self.ir_tol = positive_number(
                self.ir_tol, "[mode.param] ir_tol", below=1.0)
            if self.ir_wmax is not None:
                self.ir_wmax = positive_number(
                    self.ir_wmax, "[mode.param] ir_wmax")
        self.sigma_init_on_error = str(
            self.param_mod.get("sigma_init_on_error", "warn")).lower()
        if self.sigma_init_on_error not in ("warn", "abort", "zero"):
            raise ValueError(
                "[mode.param] sigma_init_on_error must be 'warn', 'abort' "
                "or 'zero', got '{}'.".format(self.sigma_init_on_error))
        # Stage 3 (design: docs/design/ir-matsubara-stage3.md): keep outputs
        # on the sparse nodes instead of densifying onto the Nmat grid.
        self.write_densified = _bk.as_bool(
            self.param_mod.get("write_densified", True))
        if not self.write_densified and not self.use_ir:
            raise ValueError(
                "[mode.param] write_densified = false requires "
                "[mode.param] matsubara_basis = 'ir'.")
        self._ir_axF = None
        self._ir_axB = None

        eps_exp = self.param_mod.get("EPS", 6)
        if isinstance(eps_exp, float) and eps_exp < 1.0:
            self.eps = eps_exp
        else:
            self.eps = 10.0 ** (-int(eps_exp))

        # Lazy cache for the q-independent MYO S/C matrices (general path only);
        # built once on first use in _inflate_chi0q_and_ham_general and reused
        # across SCF iterations. None until then.
        self._myo_sc_cache = None

        logger.info("FLEX parameters:")
        logger.info("    max_iter        = {}".format(self.max_iter))
        logger.info("    mix             = {}".format(self.mix))
        logger.info("    eps             = {:e}".format(self.eps))
        if self.flex_sigma_hermitian_projection:
            # logged when on (the default) only: a run with the projection
            # switched off logs exactly what it did before issue #281
            logger.info("    sigma Hermitian projection = on")
        if self.flex_stoner_cap is not None:
            logger.info("    flex_stoner_cap = {}".format(self.flex_stoner_cap))
        # The inherited _show_params ran before FLEX resolved 'auto', so it
        # printed the deferred marker; restate the settled value and the
        # token that produced it (#167).
        logger.info("    calc_scheme     = {} ({})".format(
            self.calc_scheme, self._scheme_resolution))

    def _parse_stoner_cap(self, value):
        """``[mode.param] flex_stoner_cap`` (issue #428): None (off, the
        default) or a number strictly between 0 and 1. Refused with the bond
        channels, whose ladders the scaling does not reach."""
        if value is None:
            return None
        if (isinstance(value, (bool, np.bool_))
                or not isinstance(value, (int, float, np.integer, np.floating))
                or not 0.0 < float(value) < 1.0):
            raise ValueError("[mode.param] flex_stoner_cap must be a number strictly "
                             "between 0 and 1, got {!r}".format(value))
        if getattr(self, "longitudinal_bond_channels", False):
            raise ValueError("[mode.param] flex_stoner_cap is not supported with "
                             "longitudinal_bond_channels = true")
        return float(value)

    def _fft_workers_text(self):
        """``fft_workers`` for the log, resolved by the rule the solver uses
        (:func:`hwave.solver.threaded.resolve_scipy_workers`, SciPy's: ``-k``
        is ``cpu_count + 1 - k``); ``0`` is shown as serial."""
        from hwave.solver.threaded import resolve_scipy_workers
        fw = int(self.fft_workers)          # validated when the config was read
        if fw >= 1:
            return str(fw)
        if fw == 0:
            return "0 (serial)"
        return "{} (from {})".format(resolve_scipy_workers(fw), fw)

    def _log_cpu_threads(self, gpu_active):
        """One INFO line with the CPU thread settings of the run, which are
        easy to miss on a large job (issue #391): ``fft_workers`` resolved as
        scipy.fft resolves it and the configured upper bound of the worker
        pool (``HWAVE_RPA_THREADS``). On the GPU the pool serves only the
        eigenvalues of the chemical-potential search (blocks of dimension 3
        or more), which are computed on the host; the bond channels still run
        their exact conditioning decompositions on the host with
        ``fft_workers`` threads."""
        if gpu_active:
            pool = ("HWAVE_RPA_THREADS gives up to {} workers for the host-side eigenvalues "
                    "of the chemical-potential search only (blocks of dimension 3 or more)"
                    .format(rpa_solve_workers()))
            if getattr(self, "longitudinal_bond_channels", False):
                logger.info("    CPU threads (the solve runs on the GPU): fft_workers = {} "
                            "sets the threads of the host-side bond conditioning guard; {}"
                            .format(self._fft_workers_text(), pool))
            else:
                logger.info("    CPU threads (the solve runs on the GPU): fft_workers is "
                            "unused; {}".format(pool))
            return
        logger.info("    CPU threads: fft_workers = {}, RPA solve pool: up to {} workers "
                    "(used for large arrays)".format(
                        self._fft_workers_text(), rpa_solve_workers()))

    def _resolve_flex_auto_scheme(self):
        """Constructor-time FLEX auto resolution (#167): general iff any
        declared type has flex_forcing.

        FLEX's rule is H0-INDEPENDENT -- the dressed Green function can
        hybridise during the SCF iteration however diagonal H0(k) starts
        out -- so the decision reads only the declared interaction types and
        can be taken here, at construction. Atomic; no fingerprint is
        recorded (there are no late-arriving inputs to re-check), which also
        makes the inherited RPA resolver a no-op at read_init/solve.
        """
        from hwave.solver import scheme as _scheme
        types = _scheme.declared_types(self._scheme_source_tables())
        # a one-body term that carries a spin index (spin-orbital mode, or a
        # spin-resolved Transfer that depends on spin) is only supported on
        # the general scheme, so auto resolves there
        spinful = _spinful_one_body(self.ham_info)
        chosen, token = _scheme.resolve_flex(types, spinful_one_body=spinful)
        assert token in _scheme.RESOLUTION_TOKENS
        # commit
        self.calc_scheme = chosen
        self.enable_reduced = (chosen == "reduced")
        self._scheme_resolution = token
        self._scheme_fingerprint = None
        # side effects (best-effort: a logging failure must never sink a
        # committed, valid resolution)
        try:
            if chosen == "reduced" and "PairLift" in types:
                logger.warning(PAIRLIFT_INERT_WARNING)
            legacy = _scheme.legacy_1_0_resolution(types, self.calc_type)
            est = self._log_scheme_memory_estimate(
                "auto-resolved calc_scheme (FLEX)")
            if spinful and token != "auto:flex_forcing":
                logger.info(
                    "auto mode for calc_scheme: set to {} ({}): {} is supported "
                    "on the general scheme only".format(
                        chosen, token, _spinful_label(self.ham_info)))
            elif chosen != legacy:
                logger.warning(
                    "FLEX calc_scheme='auto' resolved to '{}' ({}); H-wave 1.0.x "
                    "resolved this input to '{}'. Reason: {} carry cross-family "
                    "vertex content and the dressed Green function can hybridise "
                    "during iteration. chiq output becomes rank-6; memory/solve "
                    "cost grow from O(nd^2)/O(nd^3) to O(nd^4)/O(nd^6) per "
                    "(q, freq) (estimated principal array {:.3f} GB). To keep the "
                    "1.0.x behaviour request [mode] calc_scheme = 'reduced' explicitly "
                    "(a documented approximation).".format(
                        chosen, token, legacy,
                        ", ".join(sorted(t for t in types
                                         if _scheme.CAPABILITIES[t].flex_forcing)),
                        est / 1e9))
            else:
                logger.info("auto mode for calc_scheme: set to {} ({})".format(
                    chosen, token))
        except Exception as exc:
            logger.error("scheme resolution logging failed: {!r}".format(exc))

    def _emit_flex_reduced_diagnostic(self):
        """Explicit reduced + a flex_forcing type: an approximation
        UNCONDITIONAL of H0 (#167 §5). Emitted once, at construction.

        ADVISORY ONLY (as RPA's counterpart): fail-closed discovery belongs
        to the AUTO path, which decides on its verdict. Here the user named
        the scheme, so an input the registry cannot judge skips the
        diagnostic at debug level rather than failing a construction that
        1.0.x completed.
        """
        from hwave.solver import scheme as _scheme
        if self.calc_scheme_requested != "reduced":
            return
        try:
            types = _scheme.declared_types(self._scheme_source_tables())
        except ValueError as exc:
            logger.debug("reduced-exactness diagnostic skipped: %s", exc)
            return
        forcing = sorted(t for t in types
                         if _scheme.CAPABILITIES[t].flex_forcing)
        if forcing:
            logger.warning(
                "calc_scheme='reduced' with {} is an approximation in FLEX "
                "regardless of the transfer structure (the dressed Green "
                "function can hybridise during iteration). calc_scheme="
                "'general' or 'auto' carries the full vertex.".format(
                    ", ".join(forcing)))

    def _emit_reduced_exactness_diagnostic(self, *, trans_mod_present,
                                           green_init_present):
        # RPA's explicit-reduced diagnostic is H0-CONDITIONAL and its text
        # cites RPA instabilities and RPA fixture figures; neither applies
        # to FLEX, which warns at construction, unconditionally of H0
        # (_emit_flex_reduced_diagnostic).
        return

    def _check_reduced_rejects_spinful(self):
        """Reject ``self.spin_mode == 'spinful'`` under
        ``calc_scheme='reduced'`` (``self._flex_general`` False) at SOLVE
        time.

        Split out as its own method (rather than inlined in
        ``_solve_impl``) so a unit test can pin this exact check by
        constructing the semantic state directly (setting
        ``_flex_general``/``spin_mode`` on a bare instance) instead of
        driving a full solve.

        This complements the CONSTRUCTOR-time
        ``enable_spin_orbital=True`` guard in ``_init_flex_param``, but is
        NOT merely defense-in-depth for an otherwise-unreachable state:
        ``self.spin_mode`` is determined here from H0(k)'s block
        structure by ``_calc_epsilon_k``, which is driven not only by
        ``enable_spin_orbital`` but also by the PUBLIC ``trans_mod`` /
        ``green_init`` inputs (``RPA.read_init``) -- a spin-mixing
        ``trans_mod`` reaches ``spin_mode == 'spinful'`` here even with
        ``enable_spin_orbital=False`` (see
        ``tests/test_rpa_flex_equivalence_table.py``'s
        ``TestReducedSpinfulGuard.test_public_trans_mod_route_reaches_spinful_and_is_rejected``).
        The reduced scheme projects the interaction onto its
        density-diagonal part (``_inflate_chi0q_and_ham``); that
        projection has never been validated against a genuinely
        spin-mixing H0, so this rejects rather than silently computing
        unvalidated physics. spin-free and spin-diag are unaffected.
        """
        if (not self._flex_general) and self.spin_mode == "spinful":
            raise ValueError(
                "calc_scheme='reduced' FLEX does not support "
                "spin_mode='spinful'; spin-free and spin-diag are "
                "supported. Deferred to the generalized FLEX solver.")

    def read_init(self, info_inputfile):
        """Read initial configs, plus the FLEX-specific ``sigma_init``.

        In addition to the inherited RPA inputs (``green_init`` / ``trans_mod``,
        used to build H0(k)), FLEX can warm-start its SCF loop from a previously
        saved self-energy: pass ``[file.input] sigma_init = "sigma.npz"`` (a
        ``sigma.npz`` written by an earlier FLEX run). Starting from a converged
        neighbouring solution (e.g. the next-higher temperature) instead of
        ``Sigma = 0`` is often decisive for convergence near a magnetic
        instability, where the zero-start transient makes the SCF oscillate.
        """
        info_inputfile = _case_insensitive_file_input(
            info_inputfile,
            ("sigma_init", "trans_mod", "green_init", "chi0q_init"))
        info = super().read_init(info_inputfile)
        if "sigma_init" in info_inputfile:
            path_to_input = info_inputfile.get("path_to_input", "")
            file_name = os.path.join(path_to_input,
                                     info_inputfile["sigma_init"])
            env = self._read_sigma(file_name)
            self._check_seed_placement(file_name)
            if env.marker not in (None, "split", "total"):
                raise ValueError(
                    "sigma_init file '{}' carries an unknown sigma_convention {!r} "
                    "(accepted: \"split\", \"total\", or no marker)".format(file_name, env.marker))
            if env.marker == "split" and not getattr(self, "_phase_b_active", False):
                if getattr(self, "use_ir", False):
                    logger.info("sigma_init '{}' is a split archive; without flex_hartree_fock "
                                "its total sigma seeds the run: on the IR basis sigma_static "
                                "is carried as is and only sigma_fluct is refitted onto the "
                                "nodes".format(file_name))
                else:
                    logger.info("sigma_init '{}' is a split archive; without flex_hartree_fock "
                                "its total sigma is used as the one seed".format(file_name))
            if str(getattr(self, "calc_scheme", "")).lower() == "general":
                # The provenance pair is refused when this version cannot
                # interpret it: a member that is not ONE canonical value (the
                # kernel name exactly as written by the stamp, the schema an
                # integer this version reads), or a schema from a later
                # version whose members may mean something else. Nothing is
                # coerced -- 1.5, True, "1" and a two-element member are all
                # unreadable, not "schema 1". A seed of the retired
                # "takimoto" kernel (issue #253) is a warning (below), not a
                # refusal: a seed only starts the iteration, so it is still
                # usable.
                seed_so = None
                raw = env.second_order
                if raw is not None:
                    value = raw.item() if raw.size == 1 else raw
                    unreadable = raw.size != 1 or raw.dtype.kind != "U"
                    if not unreadable:
                        seed_so = str(value)
                        unreadable = seed_so not in (self._SECOND_ORDER_VALUES
                                                     + (self._RETIRED_SECOND_ORDER,))
                    if unreadable:
                        raise ValueError(
                            "sigma_init '{}': unknown flex_second_order {!r} (accepted: "
                            "\"local\", or the retired \"{}\")".format(
                                file_name, value, self._RETIRED_SECOND_ORDER))
                raw = env.second_order_schema
                if raw is not None:
                    value = raw.item() if raw.size == 1 else raw
                    if (raw.size != 1 or raw.dtype == np.bool_
                            or not np.issubdtype(raw.dtype, np.integer)
                            or int(value) != 1):
                        raise ValueError(
                            "sigma_init '{}': unsupported flex_second_order_schema {!r} (this "
                            "version reads schema 1)".format(file_name, value))
                if seed_so is None:
                    logger.info("sigma_init '{}': flex_second_order not recorded in the seed "
                                "(a reduced-scheme archive, or one written before this key "
                                "was introduced -- H-wave 2.0.0 and earlier)".format(file_name))
                elif seed_so == self._RETIRED_SECOND_ORDER:
                    logger.warning("sigma_init '{}': seed computed with the retired flex_second_order "
                                   "= {} kernel; if it passes the remaining checks it serves only as "
                                   "the initial value, and every iteration uses flex_second_order = {} "
                                   "(an unconverged run can still depend on the seed) -- if the SCF "
                                   "stalls, restart from Sigma = 0".format(
                                       file_name, seed_so, self.flex_second_order))
            sigma, ir_meta = env.sigma, env.ir_meta
            if ir_meta is not None and not self.use_ir:
                raise ValueError(
                    "sigma_init file '{}' holds sparse-IR node data "
                    "(frequency_grid=sparse_ir_nodes); an IR-native seed "
                    "requires [mode.param] matsubara_basis = 'ir' in this "
                    "run, or re-run the seeding FLEX with [mode.param] "
                    "write_densified = true.".format(file_name))
            info["sigma_init"] = sigma
            info["sigma_init_envelope"] = env
            if ir_meta is not None:
                info["sigma_init_ir"] = ir_meta
        return info

    def _check_seed_placement(self, file_name):
        """Refuse a ``sigma_init`` written before the bond-placement
        correction of issue #232 when this run's declaration is
        placement-sensitive (judged on the PRE-fold declaration and the
        CellShape grid): such a seed belongs to a different Hamiltonian."""
        from hwave.solver.eliashberg.vertex import check_placement_stamp
        hi = getattr(self, "ham_info", None)
        decl = (getattr(hi, "param_ham_orig", None) or getattr(hi, "param_ham", None)
                if hi is not None else None)
        grid = getattr(getattr(self, "lattice", None), "cellshape", None)
        with np.load(file_name) as data:
            check_placement_stamp(data, file_name, decl, grid=grid, what="sigma_init")

    def _read_sigma(self, file_name):
        """Load a saved self-energy array from a FLEX ``sigma.npz``.

        Returns a :class:`hwave.solver.flex_hf.SigmaSeedEnvelope` (the
        arrays, the ``sigma_convention`` marker, and ``ir_meta``: ``None``
        for uniform (densified) files, or the node metadata of an IR-native
        file -- Stage 3; ``read_init`` decides whether this run can consume it).

        Validates the recorded ``cell_shape`` against this run's lattice:
        ``Nvol = Lx*Ly*Lz`` is a single dimension of the sigma array, so an
        aspect-ratio change (e.g. ``[2,8,1]`` vs ``[4,4,1]``) would pass the
        plain shape check in ``solve()`` while silently mapping the seed onto
        the wrong k-points. Files written before the key existed load with a
        warning instead (the grid cannot be verified).
        """
        from hwave.solver.ir_axis import is_ir_native, ir_native_meta
        logger.info("FLEX: read initial self-energy from {}".format(file_name))
        data = np.load(file_name)
        if "cell_shape" in data:
            saved = tuple(int(x) for x in data["cell_shape"])
            if saved != tuple(self.lattice.shape):
                raise ValueError(
                    "sigma_init was written on CellShape {} but this run uses "
                    "{}; the k-point layout differs even if the total volume "
                    "matches. Regenerate sigma_init at this CellShape.".format(
                        list(saved), list(self.lattice.shape)))
        else:
            logger.warning(
                "sigma_init file '{}' carries no cell_shape metadata (written "
                "by an older H-wave); make sure its CellShape matches this "
                "run's {} -- a mismatched k-point layout cannot be detected "
                "from the array shape alone.".format(
                    file_name, list(self.lattice.shape)))
        meta = ir_native_meta(data) if is_ir_native(data) else None
        # Fourier-sign provenance gate (issue #133): sigma is a k-labeled
        # quantity; a pre-#133 file carries flipped labels. Legacy files
        # are accepted only when the payload is q-even (see the validator).
        from hwave.solver.rpa import validate_momentum_convention
        sig = data["sigma"]
        # layout (nblock, nmat_or_nodes, nvol, nd, nd): nvol is axis 2 --
        # do NOT search by size, nmat == nvol collisions are realistic
        validate_momentum_convention(data, file_name, sig, 2,
                                     self.lattice.shape)
        from hwave.solver.flex_hf import make_seed_envelope
        return make_seed_envelope(data, file_name, sig, meta)

    @do_profile
    def solve(self, green_info, path_to_output):
        """Solve the FLEX equations, restoring host-backed public state.

        Thin wrapper around :meth:`_solve_restoring_host_attrs` that
        guarantees the solver's
        public array attributes (``H0_eigenvalue``/``H0_eigenvector``, and the
        stored ``green0``/``green0_tail``) are NumPy-backed after the call --
        on normal completion AND after a GPU-path exception. Under GPU
        execution ``_solve_impl`` converts these to CuPy in place; without the
        ``finally`` a mid-solve error would leave a reused or inspected solver
        object holding device arrays (issue #63).
        """
        # The S/C matrices are cached across the SCF iterations of ONE
        # solve; a reused solver rebuilds them (cheap: a few small
        # matrices per q) so the off-site Hartree-only notice in
        # _inflate_chi0q_and_ham_general is emitted once per solve, not
        # once per object.
        self._myo_sc_cache = None
        # the layout of this solve's chi results (#394), set at its end
        self.chi_pair_space = None
        # The device mirror of the second-order factors is solve-scoped too:
        # _solve_impl builds it on the GPU path only, and it is dropped here
        # on normal completion AND after an exception, so a reused or
        # inspected solver never holds another solve's device arrays (the
        # same discipline as the public array attributes of issue #63). The
        # reset lives HERE rather than in _solve_restoring_host_attrs because
        # that helper is single-sourced with RPA on purpose
        # (tests/test_flex_analytical.py::TestSolveHostRestoreIsSingleSourced)
        # and _second_order_device is FLEX-only state. The host pack
        # (_second_order_factors) is untouched and stays authoritative.
        # The convergence record is solve-scoped: set again only when this
        # solve completes, so a failed solve writes no status file
        self._scf_record_valid = False
        self._onsite_pole = None
        try:
            if getattr(self, "_phase_b_active", False):
                self._path_to_output = path_to_output
                try:
                    if getattr(self, "_info_outputfile", None) is not None:
                        self.validate_output_paths(path_to_output=path_to_output)
                    return self._solve_restoring_host_attrs(green_info, path_to_output)
                except BaseException:
                    # spec 3.5: after a failed solve nothing is produced -- every
                    # solve-produced member and solver-owned cache is dropped
                    self._phase_b_reset(green_info)
                    raise
            return self._solve_restoring_host_attrs(green_info, path_to_output)
        finally:
            self._second_order_device = None
            self._pair_sigma_index = None
            # the log-only iteration record is solve-scoped (issue #282)
            self._scf_monitor = None
            self._stoner_last = None
            self._stoner_inputs = None
            # the spin-orbital vertex is solve-scoped too (it may be a device
            # array of Nvol (2 norb)^4 entries)
            self._so_vertex = None

    def _solve_impl(self, green_info, path_to_output):
        """Solve the FLEX equations self-consistently.

        Parameters
        ----------
        green_info : dict
            Dictionary containing Green's function information.
        path_to_output : str
            Path to output directory.

        Notes
        -----
        FLEX starts the SCF loop from zero self-energy and recomputes chi0q from
        the dressed Green's function every iteration, so a `chi0q_init` entry
        loaded by the inherited RPA `read_init` is NOT consumed.  `green_init`
        and `trans_mod`, however, ARE consumed: the inherited `_calc_epsilon_k`
        uses them to build the (mean-field-shifted) transfer H0(k), exactly as
        in RPA.
        """
        logger.info("Start FLEX calculations")
        # spin-orbital archive provenance (#88): the realized final state of
        # THIS solve (set by the spin-orbital final-state block only)
        self._so_state = None
        self._so_fp_green = None
        # per-solve diagnostics of the Hermitian projection (issue #281)
        self.sigma_hermitian_removed_max = 0.0
        self.sigma_seed_hermitian_deviation = None
        self.sigma_final_hermitian_deviation = None
        # the causality check of the final self-energy (issue #433); None
        # until a map has run
        self.sigma_max_im_eigenvalue = None

        beta = 1.0 / self.T
        nvol = self.lattice.nvol
        nmat = self.nmat
        norb = self.norb
        ns = self.ns
        nd = self.nd

        # Step 1: Compute band structure and chemical potential.
        # _calc_epsilon_k determines self.spin_mode from H0(k); the general
        # full-vertex path (v1) is paramagnetic only, so guard here once
        # spin_mode is known.
        if self._phase_b_active:
            # Phase B (#181): the band stays BARE -- a user mean field is an
            # initial self-energy (spec 2.3, D7), so trans_mod/green_init are
            # withheld from the H0 path (the inputs themselves are preserved).
            self._phase_b_reset(green_info)
            self._phase_b_preflight(green_info)
            _gi_h0 = {k: v for k, v in green_info.items()
                      if k not in ("trans_mod", "green_init")}
            self._calc_epsilon_k(_gi_h0)
            if getattr(self, "_pairing_controls", None) is not None:
                # spec 7: a long FLEX run must not be lost to a post-hoc
                # allocation, so the pairing step is admitted here -- after
                # H0 is diagonalised (the IR auto-wmax reads its bands) and
                # before the first map.
                from hwave.solver.eliashberg import bond_io as eliashberg_bond_io
                eliashberg_bond_io.pairing_preflight(self)
        else:
            self._calc_epsilon_k(green_info)

        if self._so_spinful:
            assert self.spin_mode == "spinful", self.spin_mode   # _keep_spinful
        elif self._flex_general and self.spin_mode != "spin-free":
            raise ValueError(
                "calc_scheme='general' FLEX (v1) supports spin_mode='spin-free' "
                "only, got '{}'. spin-diag/spinful are deferred to the "
                "generalized FLEX solver.{}".format(
                    self.spin_mode, _auto_general_remediation(self)))

        self._check_reduced_rejects_spinful()

        if self.use_ir:
            self._ir_setup(beta)

        if self.calc_mu:
            # spin-free counts one spin, so the target is halved (as in
            # RPA._find_mu / RPA.solve).  Ncond_target is reused every SCF
            # iteration to re-solve mu from the DRESSED Green's function.
            if self.spin_mode == "spin-free":
                Ncond_target = self.Ncond / 2
            else:
                Ncond_target = self.Ncond
            # initial mu from the non-interacting bands (Sigma = 0)
            dist, mu = self._find_mu(Ncond_target, self.T)
        else:
            Ncond_target = None
            mu = self.mu_value

        self.mu = mu

        # the pair space of the general scheme (#394): settled before any
        # array moves to the device and before the first bubble
        self._resolve_pair_space()

        # GPU (CuPy) execution: resolve the backend once, then move the SCF
        # loop's working arrays to the device. The eigendecomposition of H0 and
        # the initial mu search above stay on the host; from here on every
        # array-producing method dispatches on its inputs' array module, so the
        # loop below runs end-to-end on the GPU. The chemical-potential search
        # (_find_mu_dressed) is the one exception: it needs a general
        # (non-Hermitian) eigensolver, which CuPy does not provide, so it
        # brings its operator to the host internally.
        xp, gpu_active = _bk.get_backend(self.use_gpu, logger=logger,
                                         required=self.gpu_required)
        # the backend this solve actually runs on, for the bond provenance
        # members (the output block has no gpu_active of its own)
        self._bond_xp_name = "cupy" if gpu_active else "numpy"
        if self._so_bond and self.use_gpu:
            # the spin-orbital bond FLEX (#270): the one authoritative
            # admission, before any array of the solve moves to the device;
            # it may choose the host (then the solve runs on numpy)
            xp = self._so_bond_backend_admission(xp)
            if xp is np:
                gpu_active = False
                self._bond_xp_name = "numpy"
        self._log_cpu_threads(gpu_active)
        if gpu_active:
            logger.info("FLEX: GPU backend active (CuPy); moving H0 "
                        "eigenpairs and interaction to the device.")
            # VRAM preflight: estimate the larger of a dressed-G/sigma tensor
            # and a chi/vertex tensor, then allow for several live arrays.
            # The reduced chi/vertex is inflated to spin-orbital space, while
            # the general path carries a rank-4 orbital block. The 5x factor is
            # a rough advisory estimate; transient FFT/einsum/solve workspace
            # is not included, so actual peak usage may be higher.
            nblk0, _, _, nd0 = self.H0_eigenvector.shape
            nfreq_f = self._ir_axF.n_freq if self.use_ir else nmat
            nfreq_b = self._ir_axB.n_freq if self.use_ir else nmat
            green_elems = nblk0 * nfreq_f * nvol * nd0**2
            if self._flex_general and self._pair_space is not None:
                # the same-site pair space (#394): (n x n) per (freq, q)
                vertex_elems = nfreq_b * nvol * self._pair_space.n**2
            elif self._flex_general:
                vertex_elems = nfreq_b * nvol * nd0**4
            else:
                inflated_nd = (
                    nd0 if self.spin_mode == "spinful" else self.ns * self.norb
                )
                vertex_elems = nfreq_b * nvol * inflated_nd**2
            resident_bytes = max(green_elems, vertex_elems) * 16
            if not self._so_bond:
                # the spin-orbital bond FLEX admitted its own device rows
                # against the device reading (_so_bond_backend_admission)
                _bk.warn_if_device_memory_short(
                    5 * resident_bytes, logger, label="the FLEX SCF loop")
            self.H0_eigenvalue = xp.asarray(self.H0_eigenvalue)
            self.H0_eigenvector = xp.asarray(self.H0_eigenvector)
            # Per-solve device mirror of the second-order factors (spec
            # 2.5): the host pack stays intact and authoritative, so a
            # reused solver never depends on a previous solve's backend.
            # Dropped in the finally of FLEX.solve (see the comment there
            # for why it is not in the shared _solve_restoring_host_attrs).
            if self._second_order_factors is not None:
                from hwave.solver.second_order import SecondOrderFactors
                # the pack of this solve: restricted on the pair space (#394)
                f = self._active_second_order_factors()
                self._second_order_device = SecondOrderFactors(
                    norb=f.norb, nd=f.nd, nvol=f.nvol, triples=f.triples,
                    A_on=tuple(xp.asarray(a) for a in f.A_on),
                    B_on=tuple(xp.asarray(b) for b in f.B_on),
                    vpair=None if f.vpair is None else xp.asarray(f.vpair),
                    nbytes=f.nbytes, off_triples=f.off_triples,
                    A_off=None if f.A_off is None else tuple(xp.asarray(a) for a in f.A_off),
                    B_off=None if f.B_off is None else tuple(xp.asarray(b) for b in f.B_off),
                    pair_flat=f.pair_flat)

        # Step 2: Compute bare Green's function G0(k, iwn)
        if self.use_ir:
            green0, green0_tail = self._calc_green_ir(beta, mu)
        else:
            green0, green0_tail = self._calc_green(beta, mu)

        # Store for reference (as host arrays; the loop below keeps using the
        # backend-local green0_tail)
        self.green0 = _bk.to_host(green0)
        self.green0_tail = (None if green0_tail is None
                            else _bk.to_host(green0_tail))

        # High-frequency tail contract (coeff_tail): RPA's tail acceleration
        # is a two-step pair -- _calc_green subtracts aa/(i w_n) in FREQUENCY
        # space, and _calc_chi0q subtracts the analytic tau-space constant
        # green0_tail (= VV† aa beta/2) after the Matsubara FFT.  The dressed
        # Green's function below comes from _calc_dressed_green, which returns
        # the FULL physical G, so the frequency-space term must be subtracted
        # here before handing G to _calc_chi0q; otherwise G(tau) is uniformly
        # shifted by -aa/2 and chi0q is O(1) wrong.
        #
        # The tail subtraction is applied ONLY to the chi0q transform (the one
        # paired with green0_tail).  The self-energy convolution keeps the
        # full physical G: its FFT pipeline is an exact cyclic frequency
        # convolution and needs no tau-space tail reconstruction -- measured
        # on the 8x8 Hubbard fixture, reconstructing the "true" G(tau) there
        # does not improve the Nmat convergence of Sigma.
        aa = 0.0 if self.use_ir else self.coeff_tail
        if aa != 0.0:
            iomega = (xp.arange(nmat) * 2 + 1 - nmat) * np.pi / beta
            ev = self.H0_eigenvector
            VVt = ev @ xp.conj(ev).swapaxes(-2, -1)  # (nblock, nvol, nd, nd)
            green_tail_w = ((aa / (1j * iomega))[np.newaxis, :, np.newaxis,
                                                 np.newaxis, np.newaxis]
                            * VVt[:, np.newaxis])
        else:
            green_tail_w = None

        # Initialize the self-energy: zero by default, or warm-start from a
        # provided ``sigma_init`` (see read_init). Shape must match this run's
        # (nblock, nmat, nvol, nd_block, nd_block) -- warm-start needs the same
        # k-mesh and Matsubara grid.
        nblock = green0.shape[0]
        nd_block = green0.shape[-1]
        nfreq_axis = self._ir_axF.n_freq if self.use_ir else nmat
        expected_uniform = (nblock, nmat, nvol, nd_block, nd_block)
        expected = (nblock, nfreq_axis, nvol, nd_block, nd_block)
        if self._phase_b_active:
            return self._solve_phase_b(green_info, beta, mu, Ncond_target, xp,
                                       green0_tail, green_tail_w,
                                       self.ham_info.ham_inter_q)
        sigma_init = green_info.get("sigma_init")
        seed_ir_meta = green_info.get("sigma_init_ir")
        if sigma_init is not None:
            if seed_ir_meta is not None:
                # IR-native seed (Stage 3): the file holds node values;
                # read_init already guaranteed this run is IR.
                expected_native = (nblock, seed_ir_meta["freq_n"].size,
                                   nvol, nd_block, nd_block)
                if sigma_init.shape != expected_native:
                    raise ValueError(
                        "IR-native sigma_init shape {} does not match its "
                        "own metadata {} (nblock, n_nodes, Nvol, nd, nd); "
                        "the file is inconsistent or from a different "
                        "k-mesh. Regenerate sigma_init at this CellShape."
                        .format(sigma_init.shape, expected_native))
                seed = self._ir_native_total_seed(
                    sigma_init, green_info.get("sigma_init_envelope"), seed_ir_meta, beta)
            else:
                if sigma_init.shape != expected_uniform:
                    raise ValueError(
                        "sigma_init shape {} does not match this run's {} "
                        "(nblock, Nmat, Nvol, nd, nd); warm-start requires "
                        "the same k-mesh and Matsubara grid. Regenerate "
                        "sigma_init at this Nmat/CellShape.".format(
                            sigma_init.shape, expected_uniform))
                if self.use_ir:
                    seed = self._ir_uniform_total_seed(
                        sigma_init, green_info.get("sigma_init_envelope"))
                else:
                    seed = np.array(sigma_init, dtype=np.complex128, copy=True)
            # xp.asarray moves the (host-loaded) seed to the device under GPU
            # execution; on numpy it is a plain cast.
            if seed is None:
                sigma = xp.zeros(expected, dtype=np.complex128)
            else:
                sigma = xp.asarray(seed)
                logger.info("FLEX: warm-starting the SCF loop from sigma_init")
                sigma = self._project_sigma_seed(sigma)
        else:
            sigma = xp.zeros(expected, dtype=np.complex128)

        # Prepare interaction Hamiltonian (full spin-orbital space) as a
        # LOCAL backend copy: ham_info is shared state handed in by the
        # caller, so it must not be mutated to a device array.
        ham_orig = self.ham_info.ham_inter_q
        if gpu_active:
            ham_orig = xp.asarray(ham_orig)

        # Main SCF loop
        diff = float("inf")
        converged = False
        n_iter_done = 0
        # the convergence record of this solve (the status file)
        self.scf_converged = False
        self.scf_iterations = 0
        self.scf_residual = float("nan")
        mixer = (_AndersonMixer(self.mix, self.anderson_depth)
                 if self.mixing_scheme == "anderson" else None)
        # log-only record of the iteration (issue #282): Stoner factor lines
        # and the context of a failed chemical-potential search
        self._scf_monitor = _diag.ScfMonitor(logger)
        self._stoner_scale, self.scf_capped_iterations = 1.0, 0
        self._stoner_cap_settled, self._maps_since_scaled = False, None
        for iteration in range(self.max_iter):
            logger.info("FLEX iteration {}/{}".format(iteration + 1, self.max_iter))
            # set again by this iteration's Stoner factors: a stale bubble
            # must not stand for the final iterate (issue #397)
            self._stoner_inputs = None

            # Re-solve mu so the DRESSED G reproduces the target particle
            # number: as Sigma grows the frozen non-interacting mu no longer
            # yields Ncond electrons, so the run would otherwise converge to a
            # different filling than requested.  mu is solved for the current
            # sigma BEFORE building green_kw so the stored (mu, green_kw) pair
            # is self-consistent (N(green_kw) == Ncond).  A fixed mu
            # (calc_mu=False) is left untouched.
            if self.calc_mu:
                mu = self._find_mu_dressed(sigma, beta, Ncond_target)
                self.mu = mu

            # Step 3: Compute dressed Green's function G(k, iwn)
            green_kw = self._calc_dressed_green(beta, mu, sigma)

            # Tail-subtracted G for the Matsubara-FFT transforms (see the
            # coeff_tail contract above); identical to green_kw when aa == 0.
            if green_tail_w is not None:
                green_scf = green_kw - green_tail_w
            else:
                green_scf = green_kw

            # Step 4: Compute chi0(q, ivn) from dressed G. Four-way dispatch:
            # (general/reduced) x (uniform/ir). The reduced IR chi0 is a
            # density-density shortcut; general needs the full rank-6 bubble.
            if self.use_ir:
                if self._flex_general:
                    chi0q_raw = self._calc_chi0q_general_ir(
                        green_scf, beta, pairs=self._chi0_pairs())
                else:
                    chi0q_raw = self._calc_chi0q_ir(green_scf, beta)
            else:
                chi0q_raw = self._calc_chi0q(green_scf, green0_tail, beta,
                                             pairs=self._chi0_pairs())

            # Remove spin block dimension
            if self.spin_mode in ["spin-free", "spinful"]:
                assert chi0q_raw.shape[0] == 1
                chi0q_raw = chi0q_raw[0]
            else:
                assert chi0q_raw.shape[0] == 2

            # Step 5: Inflate chi0q and ham, then compute spin/charge
            # susceptibilities and V_eff.  The general (paramagnetic full-vertex)
            # path keeps the full rank-4 orbital vertex; the reduced
            # path uses the density-density reduction.
            # Step 6: Compute self-energy Sigma(k, iwn).
            if self._flex_general:
                chi0q_out, v_eff, chi_s, chi_c = \
                    self._flex_compute_veff_general(chi0q_raw, ham_orig)
                if self.use_ir:
                    sigma_new = self._calc_self_energy_general_ir(
                        green_kw, v_eff, beta)
                else:
                    sigma_new = self._calc_self_energy_general(
                        green_kw, v_eff, beta)
            else:
                chi0q_out, v_eff, chi_s, chi_c = self._flex_compute_veff(
                    chi0q_raw, ham_orig)
                if self.use_ir:
                    sigma_new = self._calc_self_energy_ir(green_kw, v_eff,
                                                          beta)
                else:
                    sigma_new = self._calc_self_energy(green_kw, v_eff, beta)

            if self.use_ir:
                self._ir_coeff_decay_check(sigma_new)

            # Step 7: Mix and check convergence
            diff = self._calc_convergence(sigma, sigma_new)
            logger.info("  convergence: |dSigma|/|Sigma| = {:.3e}".format(diff))
            self._scf_monitor.record(
                iteration + 1, diff, self._stoner_last,
                last=diff < self.eps or iteration + 1 == self.max_iter)

            n_iter_done = iteration + 1
            self.scf_residual = float(diff)
            if mixer is not None:
                sigma = mixer.step(sigma, sigma_new)
            else:
                sigma = (1.0 - self.mix) * sigma + self.mix * sigma_new
            if self.flex_sigma_hermitian_projection:
                sigma = self._project_sigma_update(sigma, iteration + 1)

            if diff < self.eps:
                if self._stoner_scale != 1.0:
                    # a fixed point of the scaled interaction, not of the model
                    self._warn_stoner_cap_settled(iteration + 1)
                    break
                logger.info("FLEX converged after {} iterations".format(
                    iteration + 1))
                converged = True
                break

        if not converged:
            logger.warning("FLEX did not converge after {} iterations "
                           "(diff={:.3e}, eps={:.3e})".format(
                               n_iter_done, diff, self.eps))

        if self.max_iter > 0:
            self._log_sigma_projection_summary(sigma)
            # before the IR densification: on the sampling nodes
            self._check_final_causality(sigma)
            # the static RPA pole of the final iterate (issue #397)
            self._check_final_onsite_pole()
            self._log_stoner_cap_summary(n_iter_done, converged)
            if self._stoner_scale != 1.0:
                chi_s = chi_c = None
                chi_s, chi_c = self._full_interaction_chi(chi0q_out)

        # SCF outcome, for programmatic consumers (sweeps, tests, mixer
        # comparisons)
        self.scf_converged = converged
        self.scf_iterations = n_iter_done

        if self.max_iter == 0:
            # No SCF iteration ran: green_kw / chi_s / chi_c / chi0q_out were
            # never computed.  Warn-and-return instead of dereferencing them.
            if gpu_active:
                self.H0_eigenvalue = _bk.to_host(self.H0_eigenvalue)
                self.H0_eigenvector = _bk.to_host(self.H0_eigenvector)
            logger.warning("FLEX IterationMax=0: no SCF step performed; "
                           "no result other than the convergence status is written.")
            self._scf_record_valid = True
            return

        # Final-output consistency: during the loop green_kw was built from the
        # PRE-mix sigma, while `sigma` below is the POST-mix estimate, so the
        # stored (mu, green, sigma) triple would not satisfy the Dyson equation
        # green = [G0^{-1} - sigma]^{-1} (noticeable for non-converged or
        # IterationMax=1 runs; negligible once converged).  Rebuild the dressed
        # G from the final stored sigma -- and, for calc_mu, re-solve mu for it
        # -- so the stored triple is mutually consistent and N(green) == Ncond.
        if self.calc_mu:
            mu = self._find_mu_dressed(sigma, beta, Ncond_target)
            self.mu = mu
        green_kw = self._calc_dressed_green(beta, mu, sigma)

        # Physical observables from the final (consistent) dressed G: particle
        # number N and spin Sz.  In fixed-mu mode this N is the mu-N single
        # point; in calc_mu mode it equals the target Ncond.
        physics = self._calc_physics_dressed(green_kw, mu, beta)
        self.physics = physics
        logger.info("FLEX: NCond = {}, Sz = {}, ChemicalPotential = {}".format(
            physics["NCond"], physics["Sz"], physics["mu"]))

        # Restore the solver's public attributes to host arrays so the
        # post-solve object state is backend-independent.
        if gpu_active:
            self.H0_eigenvalue = _bk.to_host(self.H0_eigenvalue)
            self.H0_eigenvector = _bk.to_host(self.H0_eigenvector)

        # Store results (as host arrays: everything downstream -- writers,
        # green_info consumers -- is numpy). On the IR path every stored
        # frequency axis is densified back onto the run's uniform Nmat grid
        # so the output files keep their exact format (design OQ-1) and the
        # Stage-1 dynamic Eliashberg loader works unchanged.
        compact = self._chi0_pairs() is not None and not self.chi_full
        if self._chi0_pairs() is not None and self.chi_full:
            # the restricted solve (#394) under chi_full: the P blocks are
            # kept (on the output frequency axis) and the full layout is
            # rebuilt exactly from the full bubble of the last iterate's
            # Green function. Without chi_full the results stay the P blocks
            # (chi_pair_space below) and no full bubble is computed.
            chi0q_p, chi_s_p, chi_c_p = chi0q_out, chi_s, chi_c
            chi0q_out, chi_s, chi_c = self._rebuild_full_chi(
                green_scf, green0_tail, beta, chi0q_p, chi_s_p, chi_c_p)
            if self.use_ir and self.write_densified:
                chi0q_p, chi_s_p, chi_c_p = (self._ir_densify_chi(x, self._ir_axB)
                                             for x in (chi0q_p, chi_s_p, chi_c_p))
            self._chi0q_p = _bk.to_host(chi0q_p)
            self._chi_s = _bk.to_host(chi_s_p)
            self._chi_c = _bk.to_host(chi_c_p)
            del chi0q_p, chi_s_p, chi_c_p
        if self.use_ir and self.write_densified:
            axF, axB = self._ir_axF, self._ir_axB
            sigma = self._ir_densify(sigma, axF, 1)
            green_kw = self._ir_densify(green_kw, axF, 1)
            chi_s = self._ir_densify_chi(chi_s, axB)
            chi_c = self._ir_densify_chi(chi_c, axB)
            chi0q_out = self._ir_densify_chi(chi0q_out, axB)
        else:
            # uniform run, or IR-native (write_densified=false): the arrays
            # stay on their working frequency axis (sparse nodes for IR),
            # host-copied for the numpy-only writers/consumers.
            sigma = _bk.to_host(sigma)
            green_kw = _bk.to_host(green_kw)
            chi_s = _bk.to_host(chi_s)
            chi_c = _bk.to_host(chi_c)
            chi0q_out = _bk.to_host(chi0q_out)
        self.sigma = sigma
        self.green_kw = green_kw
        self.chi_s = chi_s
        self.chi_c = chi_c
        if compact:
            self.chi_pair_space = self._pair_space
            self._chi0q_p, self._chi_s, self._chi_c = chi0q_out, chi_s, chi_c

        # Store in green_info for output
        green_info["chi0q"] = chi0q_out
        green_info["chiq_s"] = chi_s
        green_info["chiq_c"] = chi_c
        green_info["sigma"] = sigma
        green_info["green"] = green_kw
        green_info["physics"] = physics

        self._scf_record_valid = True
        logger.info("End FLEX calculations")

    # ------------------------------------------------------------------
    # IR-basis Matsubara axis (Stage 2, docs/design/ir-matsubara.md 3.3/3.4)
    # ------------------------------------------------------------------

    # ------------------------------------------------------------------
    # Phase B (#181): the self-consistent loop with the Hartree-Fock term
    # (spec 2026-09-06 sections 1, 2, 5.6). Entered only when
    # flex_hartree_fock or longitudinal_bond_channels is true; the legacy
    # loop in _solve_impl is untouched.
    # ------------------------------------------------------------------
    _iteration_hook = None      # test-only callback (spec G0)
    _phase_tracer = None        # test-only per-phase context factory (spec 3.6)
    _hf_dc = None               # hf_double_counting.DoubleCounting of the solve, or None
    _phase_b_seed_given = False  # a split sigma_init or a mean field seeds the solve
    _phase_b_seed_dc = None     # the double-counting record of that sigma_init, or None
    _info_outputfile = None     # [file.output] mapping stored by validate_output_paths
    _path_to_output = None

    def _traced(self, name):
        tracer = getattr(self, "_phase_tracer", None)
        return contextlib.nullcontext() if tracer is None else tracer(name)

    def _phase_b_reset(self, green_info):
        """Solve-entry reset by ownership (spec 3.5): every solve-produced
        member and solver result attribute is dropped; the inputs
        (sigma_init, trans_mod, green_init, chi0q_init, reader entries)
        are preserved.

        The ``pairing_`` prefix is a RESERVED namespace of ``green_info``,
        like ``longitudinal_bond_`` and ``scf_``: it belongs entirely to the
        in-process pairing results, so dropping the whole prefix here cannot
        discard anything a reader owns."""
        produced = ("sigma", "sigma_static", "sigma_fluct", "green", "physics",
                    "chi0q", "chiq_s", "chiq_c", "chiq", "so_bond_archive")
        prov = ("map_iteration", "state_iteration", "payload_kind", "hf_density_error",
                "hf_density_source", "density_target_enforced")
        for k in list(green_info):
            ks = str(k)
            if (k in produced or ks.startswith("longitudinal_bond_")
                    or ks.startswith("scf_") or ks.startswith("pairing_")
                    or ks in prov):
                green_info.pop(k, None)
        for attr in ("sigma", "green_kw", "chi_s", "chi_c", "physics", "sigma_static",
                     "sigma_fluct", "_bond_detached", "_bond_static_keys", "_bond_topo",
                     "_bond_split", "_bond_view", "_bond_S", "_bond_C",
                     "_bond_types", "_bond_w2", "_bond_w2_xp", "_bond_w2_entries",
                     "_bond_last", "_bond_est", "_bond_est_kwargs", "_bond_nb",
                     "_bond_xp_name", "_bond_mirror_guarded", "_bond_store_resident",
                     "_bond_est_host_store", "_bond_transfer_estimate",
                     "_bond_guard_exact_total", "_bond_guard_exact_max", "_bond_guard_blocks",
                     "_bond_pole", "_bond_pole_final", "_phase_b_seed", "_phase_b_seed_source",
                     "_hf_tables"):
            if hasattr(self, attr):
                delattr(self, attr)
        # the on-site pole check of the final iterate (issue #397; class
        # defaults None)
        self._onsite_pole = None
        self._stoner_inputs = None
        # the double-counting reference of the last solve and of its seed
        # (class defaults)
        self._hf_dc = None
        self._phase_b_seed_given = False
        self._phase_b_seed_dc = None
        # the spin-orbital bond admission and its per-solve state (class
        # defaults None)
        self._so_admission = None
        self._so_setup = None
        self._so_backend = None
        self._so_run_members = {}
        self._so_fp_green_map = None
        self._so_state_map = None
        self._so_dyson_where = None
        self._so_map_diag = None
        self.scf_converged = False
        self.scf_iterations = 0
        self.scf_sigma_residual = float("nan")
        self.scf_green_residual = float("nan")
        self.scf_component_residual = float("nan")
        self.map_iteration = 0
        self.state_iteration = 0
        self.hf_density_error_map = float("nan")
        self.hf_density_error_state = float("nan")
        # the guard violations counted under flex_guard_policy = "warn" are
        # per RUN, like every other provenance member reset here
        self.flex_guard_violations = 0

    def _provenance_block(self, payload_kind):
        """The provenance block of every archive of an active Phase B run
        (spec 4.3)."""
        return {
            "scf_converged": bool(self.scf_converged),
            "scf_iterations": int(self.scf_iterations),
            "map_iteration": int(self.map_iteration),
            "state_iteration": int(self.state_iteration),
            "scf_sigma_residual": float(self.scf_sigma_residual),
            "scf_green_residual": float(self.scf_green_residual),
            "scf_component_residual": float(self.scf_component_residual),
            "payload_kind": payload_kind,
            "hf_density_error": float(self.hf_density_error_map if payload_kind == "last_map"
                                      else self.hf_density_error_state),
            "hf_density_source": payload_kind,
            "density_target_enforced": bool(self.calc_mu),
            "flex_guard_policy": self.flex_guard_policy,
            "flex_guard_violations": int(self.flex_guard_violations),
        }

    def _second_order_members(self):
        """The flex_second_order / flex_second_order_schema provenance pair
        (#181 follow-up), for the archive blocks that do NOT already go
        through :func:`_scheme_stamp` (sigma, green, and the dedicated bond
        archive). General scheme only; empty on reduced (and for any
        __new__-built stub missing the attributes)."""
        if (str(getattr(self, "calc_scheme", "")).lower() != "general"
                or getattr(self, "flex_second_order", None) is None):
            return {}
        return {"flex_second_order": np.array(self.flex_second_order, dtype="<U8"),
                "flex_second_order_schema": np.int64(1)}

    def _phase_b_equal_time_density(self, green_kw, heff, mu, beta, shape, *, sym_tol):
        """The equal-time density of the Hartree-Fock FLEX: on the uniform
        grid :func:`~hwave.solver.hartree_fock.equal_time_density`, on the
        IR nodes (#400) :func:`~hwave.solver.hartree_fock.equal_time_density_ir`
        (whose particle number the IR chemical-potential search uses, see
        :meth:`_number_from_eigs_ir_ref`)."""
        from hwave.solver import hartree_fock as _hf
        if getattr(self, "_phase_b_ir", False):
            return _hf.equal_time_density_ir(_bk.to_host(green_kw), self._ir_axF, heff, mu,
                                             beta, shape, sym_tol=sym_tol)
        return _hf.equal_time_density(_bk.to_host(green_kw), heff, mu, beta, shape,
                                      sym_tol=sym_tol)

    def _phase_b_density_and_hf(self, green_kw, static, mu, beta, Ncond_target, iteration=None):
        """rho, the density-closure check and Sigma_HF for one map; with
        ``flex_hf_double_counting`` on, Sigma_HF is returned with the
        reference Sigma_HF[rho0] already subtracted.

        The Hermitian symmetry of the equal-time density is refused at
        ``flex_hf_density_tol`` under ``flex_guard_policy = "refuse"``; under
        ``"warn"`` the deviation is only measured, and one warning naming
        ``iteration`` (the SCF iteration this map belongs to) is logged
        before the projected density is used anyway (GitHub issue #199).
        The density-closure check against the target is NOT part of the
        policy: an unclosed chemical-potential search still ends the run."""
        from hwave.solver import hartree_fock as _hf
        shape = tuple(int(x) for x in self.lattice.shape)
        heff = _hf.heff_eigenpairs(np.asarray(self.H0_k)[0], np.asarray(static)[0, 0])
        warn = self.flex_guard_policy == "warn"
        dens = self._phase_b_equal_time_density(
            green_kw, heff, mu, beta, shape, sym_tol=None if warn else self.flex_hf_density_tol)
        if warn and dens.hermitian_deviation > self.flex_hf_density_tol:
            logger.warning(
                "FLEX iteration %s: the equal-time density violates rho_ab(r) = "
                "conj(rho_ba(-r)) (relative deviation %.3e > flex_hf_density_tol %.1e); "
                "flex_guard_policy = \"warn\": the density is projected and the iteration "
                "continues", iteration, dens.hermitian_deviation, self.flex_hf_density_tol)
            self.flex_guard_violations += 1
        if self.calc_mu:
            # spin-free: one spin's count against N/2; spin-orbital: the trace
            # runs over both spins, so the total against N
            err = _mu_closure_error(Ncond_target, dens.n_per_spin, self._mu_search_delta,
                                    "chemical potential search",
                                    "N" if self._so_spinful else "N/2")
            if err is not None:
                raise ValueError(err)
        sigma_hf = self._phase_b_hf_map(dens.rho_r, shape)[None, None]
        if self._hf_dc is not None:
            sigma_hf = sigma_hf - self._hf_dc.sigma
        return dens, sigma_hf, heff

    def _phase_b_rereference_seed(self, static):
        """The static part of the seed measured from this run's
        double-counting reference: ``static + old - new``, with ``old`` the
        reference recorded in the ``sigma_init`` file and ``new`` this run's
        (zero where there is none; a mean field has no record). A run without
        a seed keeps its zero. ``static`` is not modified; it is returned as
        it is when the two references are equal."""
        old, new = self._phase_b_seed_dc, self._hf_dc
        if not self._phase_b_seed_given or (old is None and new is None):
            return static
        shift = (0.0 if old is None else old.sigma) - (0.0 if new is None else new.sigma)
        if not np.any(shift):
            return static
        logger.info("seed: static part re-referenced from double counting '%s' to '%s'",
                    "none" if old is None else old.scheme,
                    "none" if new is None else new.scheme)
        return static + shift

    def _phase_b_hf_map(self, rho_r, shape):
        """``Sigma_HF(k)`` ``(nvol, n, n)`` of the real-space density
        ``rho_r`` (one spin, or the full spin-orbital density)."""
        from hwave.solver import flex_hf
        if self._so_spinful:
            return flex_hf.hf_map_spin_orbital(rho_r, self._hf_tables, shape, self.norb)
        return flex_hf.hf_map(rho_r, self._hf_tables, shape, self.norb)

    def _phase_b_double_counting(self, Ncond_target, shape):
        """The double-counting reference of this solve
        (``flex_hf_double_counting``), ``None`` for ``"none"``:
        ``Sigma_HF[rho0]`` of the T = 0 density of the bare band ``H0_k``, at
        the run's own electron count, or at the configured chemical potential
        when ``calc_mu`` is false."""
        from hwave.solver import hf_double_counting
        dc = hf_double_counting.build(
            self.flex_hf_double_counting, np.asarray(self.H0_k)[0], shape,
            lambda rho_r: self._phase_b_hf_map(rho_r, shape),
            n_target=Ncond_target if self.calc_mu else None,
            mu=None if self.calc_mu else self.mu_value)
        if dc is not None:
            logger.info("flex_hf_double_counting = %s: T = 0 reference mu0 = %.10g, "
                        "N0 = %.10g, max|Sigma_HF[rho0]| = %.6g",
                        dc.scheme, dc.mu0, dc.n0, float(np.max(np.abs(dc.sigma))))
        return dc

    def _phase_b_preflight(self, green_info):
        """Refusal precedence steps 4-7 (spec 4.1): the copied mean-field
        assembly and the seed (4-5), the HF tables and the interaction
        admissibility (6), the topology and the memory preflight (7) --
        all BEFORE H0 is diagonalised, before the backend is resolved and
        before any expensive work."""
        from hwave.solver import flex_hf, bond_channels
        nvol, nmat, norb = self.lattice.nvol, self.nmat, self.norb
        shape = tuple(int(x) for x in self.lattice.shape)
        no = 2 * norb if self._so_spinful else norb      # Green-function dimension
        expected = (1, nmat, nvol, no, no)
        # the spin-orbital band adds Extern itself (_calc_epsilon_k,
        # sigma^z H_ab(k), issue #88); only the spin-free Phase B refuses it
        if self.ham_info.ham_extern_q is not None and not self._so_spinful:
            if getattr(self, "_phase_b_ir", False):
                raise ValueError(
                    FLEX._PHASE_B_IR_HEAD + "; it does not support an external field "
                    "(Extern, a spin-diagonal H0), as flex_hartree_fock = true does not on "
                    "any Matsubara basis.")
            raise ValueError("flex_hartree_fock=true does not support an external field "
                             "(spin-diagonal H0)")
        if self._so_spinful:
            self._phase_b_seed = self._spin_orbital_seed(green_info, expected)
        else:
            self._phase_b_seed = self._assemble_static_seed(green_info, expected)
            env = green_info.get("sigma_init_envelope")
            self._phase_b_seed_given = (env is not None or "trans_mod" in green_info
                                        or "green_init" in green_info)
            self._phase_b_seed_dc = None if env is None else env.hf_dc
        split = self._validate_phase_b_interactions()
        self._refuse_complex_hf_coefficients("flex_hartree_fock = true")
        self._hf_tables = flex_hf.build_flex_hf_tables(self.ham_info.param_ham, norb, shape)
        if self._so_bond:
            self._so_admission = self._so_bond_preflight(split)
        elif self.longitudinal_bond_channels:
            self._bond_topo, self._bond_split = self._validate_bond_gate_prereqs(split)
            self._bond_view = bond_channels.BondSetView(self._bond_topo)
            # issue #181: with an off-site Exchange the second order of every
            # block comes from the exact bond-enlarged factors; their entries
            # (cheap) are collected here so that the memory preflight counts
            # the arrays, which are allocated only once it has admitted them
            self._bond_w2 = None
            self._bond_w2_xp = None
            self._bond_w2_entries = None
            if any(t in self._bond_split.offsite_types for t in ("Exchange", "PairHop")):
                from hwave.solver.second_order import bond_w2_entries
                self._bond_w2_entries = bond_w2_entries(
                    self._bond_split, norb, self._bond_topo.delta_r)
            env = green_info.get("sigma_init_envelope")
            split_seed = env is not None and getattr(env, "marker", None) == "split"
            self._bond_est = self._bond_memory_preflight(self._bond_topo, split_seed)
            if self._bond_w2_entries is not None:
                from hwave.solver.second_order import build_bond_w2_factors
                self._bond_w2 = build_bond_w2_factors(
                    self._bond_split, norb, self._bond_topo.delta_r,
                    tuple(int(x) for x in self.lattice.shape), entries=self._bond_w2_entries)
            self._bond_nb = int(self._bond_est["nb"])

    def _so_bond_preflight(self, split):
        """The admission of the spin-orbital bond FLEX (#270): its notices
        and :func:`hwave.solver.flex_so_bond.admit_so_bond_flex` (the one
        memory authority of the run; the non-spin-orbital estimate is not
        made). Returns the :class:`~hwave.solver.flex_so_bond.SOBondFlexAdmission`.

        With ``gpu = true`` the admission waits for the backend: only
        :func:`hwave.solver.flex_so_bond.prepare_so_bond_flex` runs here (kept
        as ``self._so_setup``; nothing is refused on the plan rows) and
        ``None`` is returned; :meth:`_so_bond_backend_admission` makes the
        admission once the backend is known."""
        from hwave.solver import flex_so_bond
        logger.info("longitudinal_bond_channels with enable_spin_orbital: bond channels of "
                    "the single spinful channel; 'longitudinal' is historical")
        if any(complex(v) != 0 for v in
               (split.offsite_prefold_tbl.get("PairLift", {}) or {}).values()):
            logger.info("off-site PairLift is included in the spin-orbital bond vertex (the "
                        "non-spin-orbital bond paths omit it: it has no spin/charge content)")
        transfer, extern = self._so_band_tables()[:2]
        n_types = sum(1 for t in (getattr(self._hf_tables, "inter_table", {}) or {}).values()
                      if t is not None)
        kw = dict(
            compiled=self.ham_info.so_context.compiled, transfer=transfer, extern=extern,
            cell=np.asarray(self.ham_info.param_ham["Geometry"]["rvec"]),
            shape=tuple(int(x) for x in self.lattice.shape), nmat=self.nmat,
            max_shells=self.longitudinal_bond_max_shells, layout_request=self.so_bond_layout,
            cap_raw=self.longitudinal_bond_memory_cap_gb,
            freq_batch=self.longitudinal_bond_freq_batch, depth=self.anderson_depth,
            mixing=self.mixing_scheme, n_types=n_types, log=logger,
            output_full=self.longitudinal_bond_output_full,
            output_layout=self._so_output_layout, max_iter=self.max_iter)
        if self.use_gpu:
            self._so_setup = flex_so_bond.prepare_so_bond_flex(**kw)
            logger.info(flex_so_bond.T_PROVISIONAL)
            adm = None
        else:
            adm = flex_so_bond.admit_so_bond_flex(**kw)
        logger.info("bond store: W is written over chibar in place (no later reader of "
                    "chibar; chibar_w archive: none)")
        return adm

    def _so_bond_backend_admission(self, xp):
        """The authoritative admission of a spin-orbital bond FLEX run with
        ``gpu = true`` (#270), right after the backend is resolved and before
        any array of the solve moves to the device:
        :func:`hwave.solver.flex_so_bond.admit_so_bond_flex_backend` on the
        prepared setup. ``xp`` is the backend's module.

        * numpy (the GPU request fell back): today's host admission;
          ``longitudinal_bond_store = "device"`` is refused first;
        * CuPy: the cupy pool's free blocks are handed back to the driver,
          the device memory is read once (kept as the admission's snapshot)
          and the placement and batch are chosen against it.

        Sets ``self._so_backend`` and ``self._so_admission``. Returns the
        module the solve computes on: numpy when the admission chose the
        host (the caller then switches the backend before any transfer).
        A run that computes on the host says that
        ``longitudinal_bond_guard_exact`` has no effect when it was set."""
        from hwave.solver import flex_so_bond
        setup = self._so_setup
        request = self.longitudinal_bond_store
        # the guard always runs on the device here; device_guard=False (the
        # exact gather of every guarded block on the host, guard_method
        # "svd") is an internal option of admit_so_bond_flex_backend and the
        # map, kept for tests and not reachable from an input
        kw = dict(store_request=request, freq_batch=self.longitudinal_bond_freq_batch,
                  device_guard=True, log=logger, gpu_required=bool(self.gpu_required))
        if xp is np:
            if request == "device":
                raise ValueError(flex_so_bond.T_STORE_DEVICE_NUMPY)
            backend = flex_so_bond.admit_so_bond_flex_backend(
                setup, compute="host", device_available=None, **kw)
        else:
            _bk.free_device_pool()
            backend = flex_so_bond.admit_so_bond_flex_backend(
                setup, compute="device", device_available=_bk.device_available_bytes(), **kw)
        self._so_backend = backend
        self._so_admission = backend.admission
        if backend.compute == "host":
            if self._phase_b_raw.get("so_guard_exact_set", False):
                logger.info(FLEX._SO_GUARD_EXACT_INFO)
            return np
        return xp

    def _so_bond_open_store(self, xp):
        """The bond store of a spin-orbital bond run that computes on the
        device (#270): ``so_bond.open_store`` of the admitting plan on the
        compute module ``xp`` (its staged host copies threaded).

        An out-of-memory error while a DEVICE store is allocated happens
        before any arithmetic. Under ``longitudinal_bond_store = "device"``
        it is logged and re-raised. Under ``"auto"``, in this order: (1) the
        store has rolled back its partial slots; (2) the cupy pool's free
        blocks go back to the driver; (3)
        :func:`hwave.solver.flex_so_bond.readmit_host_store_after_oom`
        rebuilds the host-store plan against the admission's device snapshot
        and checks that the device has room now (refusing otherwise); (4)
        the host store is allocated; (5) a WARNING says so. The run then
        uses the new admission (its plan and batch)."""
        from hwave.solver import flex_so_bond, so_bond
        backend = self._so_backend
        adm = backend.admission
        try:
            return so_bond.open_store(adm.plan, adm.sector_map, xp=xp, copy_workers=None)
        except _bk.oom_error_types() as exc:
            if backend.placement != "device":
                raise
            if self.longitudinal_bond_store == "device":
                logger.error("longitudinal_bond_store = \"device\": allocating the "
                             "spin-orbital bond store on the device failed (device pool used "
                             "%.3f GiB): %s; use longitudinal_bond_store = \"auto\" (the host "
                             "store when the device store cannot be allocated) or \"host\".",
                             _bk.device_pool_used_bytes() / 2.0 ** 30, exc)
                raise
            _bk.free_device_pool()
            new = flex_so_bond.readmit_host_store_after_oom(backend, self._so_setup, log=logger,
                                                            exc=exc)
            store = so_bond.open_store(new.admission.plan, new.admission.sector_map, xp=np,
                                       copy_workers=None)
            self._so_backend = new
            self._so_admission = new.admission
            logger.warning(flex_so_bond.T_OOM_FALLBACK.format(exc=exc))
            return store

    def _validate_phase_b_interactions(self):
        """Interaction admissibility shared by flex_hartree_fock and the
        bond gate (spec 2.2 / 4.1 step 6). Off-site Exchange and PairHop
        require the bond channels. In spin-free FLEX every off-site
        coefficient must be real. Returns the pre-fold locality split."""
        from hwave.solver import bond_channels
        from hwave.solver.offsite import split_locality
        g = ("[mode.param] longitudinal_bond_channels=true (FLEX)"
             if self.longitudinal_bond_channels else "[mode.param] flex_hartree_fock=true")
        if _spinful_one_body(self.ham_info) and not self._so_spinful:
            raise ValueError(g + " does not support {}.".format(
                _spinful_term(self.ham_info)))
        split = split_locality(self.ham_info, self.lattice)
        if self._so_bond:
            # the spin-orbital bond FLEX (#270): every off-site row is in the
            # bond vertex, and the complex contract is the SO entry context's
            # (enforced at construction); the notices are the preflight's
            return split
        if self._so_spinful and split.offsite_types:
            itype = sorted(split.offsite_types)[0]
            (irvec, orbvec) = next(iter(split.offsite_prefold_tbl[itype]))
            if getattr(self.ham_info, "enable_spin_orbital", False):
                scope = "only without the bond channels"
                hint = ("; set [mode.param] longitudinal_bond_channels = true to resolve "
                        "their exchange exactly.")
            else:
                # a spin-resolved Transfer has no bond channels to point to
                # (refused in _init_spin_orbital)
                scope = "only"
                hint = "."
            raise ValueError(
                "{} (FLEX) supports on-site and in-cell interactions {} (the "
                "antisymmetrized spinful vertex carries the on-site exchange crossing "
                "only); the off-site '{}' declaration at irvec={}, orbvec={} is refused{}"
                .format(_spinful_label(self.ham_info), scope, itype, tuple(irvec),
                        tuple(orbvec), hint))
        refused = () if self.longitudinal_bond_channels else ("PairHop", "Exchange")
        for itype in refused:
            if itype in split.offsite_types:
                (irvec, orbvec) = next(iter(split.offsite_prefold_tbl[itype]))
                reason = ("an off-site {} has no Hartree content, only bond-resolved "
                          "content, so without the bond channels its first order would "
                          "enter alone while every higher order is missing; set "
                          "longitudinal_bond_channels = true".format(itype))
                raise ValueError(
                    g + " does not support an off-site '{}' declaration (irvec={}, "
                    "orbvec={} -- the declared displacement and the zero-based orbital "
                    "pair): {}. Remove those entries from the interaction input."
                    .format(itype, tuple(irvec), tuple(orbvec), reason))
        if "PairLift" in split.offsite_types and self.longitudinal_bond_channels:
            logger.info(g + ": off-site PairLift declarations carry no longitudinal "
                        "(spin/charge) content and are ignored by the bond channels "
                        "(they reach the Hartree-Fock kernel, where they vanish on the "
                        "paramagnetic density).")
        for itype, tbl in split.offsite_prefold_tbl.items():
            for (irvec, orbvec), v in tbl.items():
                if not bond_channels.is_real_coefficient(v):
                    raise ValueError(
                        g + ": off-site {} coefficients must be real in this version "
                        "(irvec={}, orbvec={} carries {}); the imaginary direction is not "
                        "represented by the Hartree-Fock term or the bond-diagonal Fock rule."
                        .format(itype, tuple(irvec), tuple(orbvec), complex(v)))
        return split

    def _validate_bond_gate_prereqs(self, split):
        """Topology of the FLEX bond gate (spec 4.1 step 7) on the validated
        split. Returns ``(topo, split)``."""
        from hwave.solver import bond_channels
        g = "[mode.param] longitudinal_bond_channels=true (FLEX)"
        # the exact second order built with an off-site Exchange or PairHop
        # carries the off-site PairLift rows too, so gate_bond_topology makes
        # their displacements channels (declared-zero CoulombInter shells)
        topo = bond_channels.gate_bond_topology(
            split, self.norb, max_shells=self.longitudinal_bond_max_shells)
        if int(np.asarray(topo.delta_r).shape[0]) <= 1:
            raise ValueError(
                g + " requires at least one declared off-site CoulombInter, Hund, Ising, "
                "Exchange or PairHop "
                "shell (a declared-but-zero coefficient counts; the aggregate Coulomb "
                "table's off-site part counts); none is present after "
                "longitudinal_bond_max_shells truncation, so the bond channels have "
                "nothing to represent.")
        for t, arr in topo.coeffs.items():
            if np.any(np.abs(np.asarray(arr).imag) > 1e-12):
                raise ValueError(
                    g + ": off-site {} coefficients must be real in this version (a "
                    "complex coefficient was declared).".format(t))
        if (any(t in split.offsite_types for t in ("Exchange", "PairHop"))
                and "PairLift" in split.offsite_types):
            have = {tuple(int(c) for c in d) for d in np.asarray(topo.delta_r)}
            for (irvec, orbvec), v in split.offsite_tbl["PairLift"].items():
                R = tuple(int(c) for c in irvec)
                if v != 0 and (R not in have or tuple(-c for c in R) not in have):
                    raise ValueError(
                        g + ": the off-site PairLift row at irvec={} (orbitals {}) is outside "
                        "the bond shells kept by longitudinal_bond_max_shells; with an "
                        "off-site Exchange or PairHop its second order needs that displacement. Raise "
                        "longitudinal_bond_max_shells or remove the row."
                        .format(R, tuple(int(o) + 1 for o in orbvec)))
        self._warn_non_su2_bonds(topo)
        return topo, split

    @staticmethod
    def _non_su2_bonds(topo, rel_tol=1e-10):
        """See :func:`hwave.solver.bond_channels.non_su2_bonds` (the shared
        check of every bond-resolved path)."""
        from hwave.solver import bond_channels
        return bond_channels.non_su2_bonds(topo, rel_tol=rel_tol)

    def _warn_non_su2_bonds(self, topo):
        """One warning when a declared bond's spin part breaks spin-rotation
        symmetry. FLEX counts the transverse spin fluctuations as two copies
        of the longitudinal one (the 3/2 of the spin channel), which is exact
        only for an SU(2)-symmetric interaction; the second order stays exact
        (it is built from every term explicitly), the resummation beyond it
        does not."""
        from hwave.solver import bond_channels
        bond_channels.warn_non_su2_bonds(
            topo, "[mode.param] longitudinal_bond_channels=true (FLEX)",
            "The self-energy is exact to second order, but beyond it FLEX counts the "
            "transverse spin fluctuations as copies of the longitudinal one, which "
            "this interaction does not satisfy.", log=logger)

    def _bond_memory_preflight(self, topo, split_seed):
        """The spec 3.6 admission estimate (absolute, ordinary FLEX arrays
        included), the batch selection and the operation warnings.

        HOST ONLY. The device half of the admission runs at the entry of
        :meth:`_solve_phase_b` (:meth:`_bond_device_admission`, spec 4.6):
        this preflight is deliberately placed before the backend is
        resolved, so a free-memory reading taken here would be measured
        against a device the solve has not yet filled with the H0
        eigenpairs, the interaction and the second-order mirror. The
        arguments are kept so the device half can recompute the same table
        with the reading it takes at the right moment."""
        from hwave.solver import flex_bond
        B = int(np.asarray(topo.delta_r).shape[0])
        n_types = sum(1 for t in (getattr(self._hf_tables, "inter_table", {}) or {}).values()
                      if t is not None)
        self._bond_est_kwargs = dict(
            nmat=self.nmat, nvol=self.lattice.nvol, norb=self.norb, B=B,
            depth=self.anderson_depth, output_full=self.longitudinal_bond_output_full,
            split_seed=split_seed, n_types=n_types,
            freq_batch=self.longitudinal_bond_freq_batch,
            cap_gb=self.longitudinal_bond_memory_cap_gb, mixing=self.mixing_scheme,
            factor_bytes=((0 if self._second_order_factors is None
                           else int(self._second_order_factors.nbytes))
                          + self._bond_w2_bytes()),
            w2_triples=self._bond_w2_ntriples(),
            guard_freqs=self.longitudinal_bond_guard_freqs,
            guard_enabled=self.longitudinal_bond_cond_tol is not None,
            w_in_place=self._bond_w_in_place(),
            half_grid=self.longitudinal_bond_half_grid,
            pairing=self.longitudinal_bond_pairing != "none")
        est = flex_bond.estimate_bond_memory(**self._bond_est_kwargs)
        gib = flex_bond._GIB
        logger.info(
            "Bond-resolved FLEX preflight (ESTIMATE): B = %d channels %s, ND = %d, nvol = %d, "
            "Nmat = %d, frequency batch %d; persistent %.4f GiB, peak %.4f GiB = 1.25 * "
            "(persistent + max phase row) against the cap %.4f GiB\n%s",
            B, [tuple(int(x) for x in r) for r in np.asarray(topo.delta_r)], est["ND"],
            est["nvol"], est["nmat"], est["nb"], est["persistent"] / gib, est["peak"] / gib,
            est["cap_bytes"] / gib, est["table"])
        if self.longitudinal_bond_half_grid:
            logger.info(
                "longitudinal_bond_half_grid = true: the bond block store keeps the %d "
                "non-negative bosonic frequencies of Nmat = %d (the others are rebuilt from "
                "X(q, l) = X(q, Nmat - l)^dagger). The guard's refusals, warnings and cond_min "
                "cover the whole grid (the nu < 0 denominators are guarded on their own unless "
                "time reversal makes their scores those of nu > 0 ones); the guard statistics "
                "count the stored frequencies.",
                est["nslices"], est["nmat"])
        if self.longitudinal_bond_guard_freqs == "static":
            logger.warning(
                "longitudinal_bond_guard_freqs = \"static\": the conditioning guard inspects "
                "only the zero bosonic frequency; the other slices are validated for finiteness "
                "and for the consistency of their own solve (residual <= 1e-6) only, so a "
                "nearly singular denominator at nu != 0 is not refused; "
                "longitudinal_bond_cond_min_s/c report the zero-frequency minimum.")
        if est["dressing_ops"] > flex_bond._DRESSING_OPS_WARN:
            logger.warning(
                "longitudinal_bond_channels (FLEX): about %.2e operations per SCF iteration "
                "for the two dense ND x ND solves over (Nmat, nvol) (ND = %d, nvol = %d, "
                "Nmat = %d); this run fits the memory cap but may take very long.",
                est["dressing_ops"], est["ND"], est["nvol"], est["nmat"])
        if est["transport_ops"] > flex_bond._TRANSPORT_OPS_WARN:
            logger.warning(
                "longitudinal_bond_channels (FLEX): about %.2e operations per SCF iteration "
                "for the bond self-energy transport (B = %d, Nmat = %d, nvol = %d, norb = %d); "
                "expect long iterations.", est["transport_ops"], B, est["nmat"], est["nvol"],
                self.norb)
        return est

    def _bond_device_admission(self, xp):
        """Device half of the bond-gate admission (spec 4.6), run at the entry
        of :meth:`_solve_phase_b`.

        This is the only point where the device table is meaningful. The host
        preflight runs before :func:`backend.get_backend`, so at that moment
        the device holds none of the solve's own arrays; here the H0
        eigenpairs, the interaction and the second-order mirror are already
        resident and the bond block store and the vertex context are not yet
        allocated -- exactly the baseline the incremental device table is
        written against. The estimate is recomputed with the reading taken
        here, the frequency batch is re-published (the device may admit less
        than the host cap did) and the device table and the host <-> device
        transfer volume are logged.

        It also decides where the bond block store lives (issue #275,
        ``longitudinal_bond_store``): ``self._bond_store_resident`` becomes
        ``"device"`` when the device-store table admits it (under ``"auto"``
        or ``"device"``) and stays ``"host"`` otherwise; the decision and
        its reason are logged. The host-store estimate is kept in
        ``self._bond_est_host_store`` for the out-of-memory fallback of
        :meth:`_solve_phase_b`. The cupy pool's free blocks are handed back
        to the driver before the reading, so the measurement is not
        inflated by cached blocks a store-sized request could not use.

        On the numpy backend this is a no-op (the store is on the host),
        except that ``longitudinal_bond_store = "device"`` is refused."""
        self._bond_store_resident = "host"
        self._bond_est_host_store = None
        request = getattr(self, "longitudinal_bond_store", "auto")
        if xp is np:
            if request == "device":
                raise ValueError(
                    "[mode.param] longitudinal_bond_store = \"device\" needs the GPU backend "
                    "(gpu = true with a usable CuPy / CUDA device); this run uses numpy. Use "
                    "\"auto\" or \"host\".")
            return
        from hwave.solver import flex_bond
        _bk.free_device_pool()
        available = _bk.device_available_bytes()
        if available is None:
            if request == "device":
                raise ValueError(
                    "[mode.param] longitudinal_bond_store = \"device\": the device memory "
                    "could not be queried, so the device store cannot be admitted. Use "
                    "\"auto\" or \"host\".")
            logger.warning(
                "the GPU backend is active but the device memory could not be queried; "
                "the bond gate keeps the frequency batch %d chosen by the host table "
                "alone and may run out of device memory. The bond block store stays in host "
                "memory.", self._bond_nb)
            return
        est_host = flex_bond.estimate_bond_memory(device_available=int(available),
                                                  **self._bond_est_kwargs)
        est = est_host
        if request != "host":
            est = flex_bond.estimate_bond_memory(device_available=int(available),
                                                 store=request, **self._bond_est_kwargs)
        nb_host = int(self._bond_nb)
        self._bond_est_host_store = est_host
        self._bond_est = est
        self._bond_nb = int(est["nb"])
        self._bond_store_resident = est["store_resident"]
        gib = flex_bond._GIB
        # every figure below is at the SELECTED batch est["nb"] (the minimum
        # of what the host cap and the device admit); the two per-table
        # maxima are named separately so they are not read as one number
        logger.info(
            "Bond-resolved FLEX device table (ESTIMATE): need %.4f GiB against 0.9 * "
            "available %.4f GiB at frequency batch %d (the host table alone admitted %d, "
            "the device alone %d)\n%s",
            est["device_need"] / gib, est["device_cap"] / gib, est["nb"], nb_host,
            est["device_nb"], est["device_table"])
        self._log_bond_store_decision(est, request)
        self._log_bond_transfer_volume(est)

    def _log_bond_store_decision(self, est, request):
        """One INFO line: where the bond block store lives and why (issue
        #275)."""
        from hwave.solver import flex_bond
        gib = flex_bond._GIB
        if est.get("store_resident", "host") == "device":
            logger.info(
                "longitudinal_bond_store = %r: the bond block store is kept in DEVICE memory "
                "(%.4f GiB); %s. Its host <-> device copies disappear; frequency batch %d.",
                request, est["store_bytes"] / gib, est["store_reason"], est["nb"])
        else:
            logger.info(
                "longitudinal_bond_store = %r: the bond block store is kept in HOST memory "
                "(%.4f GiB): %s; frequency batch %d.", request,
                est.get("store_bytes", 0) / gib, est.get("store_reason", "no device reading"),
                est["nb"])

    def _log_bond_transfer_volume(self, est):
        """Host <-> device traffic of one SCF iteration at the selected
        frequency batch (spec 4.6), logged once per solve.

        The bubble is assembled on the device from the Green function the
        SCF loop already holds there (issue #196), so no Green function
        and no tail cross per iteration -- the tail is a one-off transfer
        of the solve's device context. What the bubble does move is its
        RESULT: the B^2 channel-pair blocks, one at a time, into the
        host block store, i.e. one full (Nmat, nvol, ND, ND) buffer per
        map. Per batch the dressing then moves one chibar batch back in
        and one W batch out -- again one full buffer each way over a
        whole iteration, since the batches tile the frequency axis --
        plus two batch-sized reads for the conditioning guard under
        ``guard_freqs = "all"`` and two more for the full dynamic
        susceptibilities under ``longitudinal_bond_output_full``; the
        transport moves the B^2 blocks of W in and the collapses out.

        With ``U = Nmat nvol ND^2 16``, ``S = nvol ND^2 16``,
        ``C = Nmat nvol norb^4 16`` and ``G = Nmat nvol norb^2 16`` the
        two directions of one iteration are

            H2D = U + B^2 C
            D2H = U + U (1 + 2 [guard = all] + 2 [output_full])
                  + 3 S + 2 S [guard = static] + 3 C + G

        where the leading ``U`` is the bubble's ``B^2`` blocks (``B^2 C``
        written in the ND symbols); the ``3 S`` terms are the three static
        ND x ND slices the dressing always brings back (chi_s, chi_c and
        the bare chibar of the RPA pole indicator, issue #345) and, under
        ``"static"``, the two guard copies of that same slice (the
        ``"all"`` guard instead copies the whole batch, which is the
        ``2 U`` term); ``3 C`` are the three channel-0 collapses and
        ``G`` the self-energy the transport returns.

        With the block store in DEVICE memory (issue #275) the store's own
        traffic is gone: H2D = 0 and D2H = 2 U [guard = all] + 3 S
        + 2 S [guard = static] + 3 C + G (the full dynamic channels of
        ``output_full`` come to the host once, at publication)."""
        from hwave.solver import flex_bond
        gib = flex_bond._GIB
        nb, nmat = int(est["nb"]), int(est["nmat"])
        # the stored frequency slices: nmat, or nmat // 2 + 1 under the half
        # grid (issue #223), where the bubble, the dressing and the guard move
        # only the stored slices; the transport still moves full-grid blocks
        nslices = int(est.get("nslices", nmat))
        n_batches = -(-nslices // nb)          # ceil; the last one may be short
        # the batches tile the frequency axis exactly, so one pass over them
        # moves the whole (nslices, nvol, ND, ND) buffer once, whatever nb is
        u_total = nslices * int(est["nvol"]) * int(est["ND"]) ** 2 * 16
        guard_all = self.longitudinal_bond_guard_freqs == "all"
        device_store = est.get("store_resident", "host") == "device"
        # the small terms every residency has: the three static slices
        # (chi_s, chi_c and the bare chibar of the pole indicator, issue
        # #345), plus the "static" guard's two copies of that slice ("all"
        # copies the whole batch, counted with the guard below), the three
        # collapses and the self-energy the transport returns
        small = (int(est["S_bytes"]) * (3 if guard_all else 5)
                 + 3 * int(est["C_bytes"]) + int(est["G_bytes"]))
        if device_store:
            # issue #275: the bubble blocks, the chibar and W batches, the
            # transport's W blocks and the output_full channels never leave
            # the device; only the guard's copies and the small terms do
            h2d = 0
            d2h = u_total * 2 * int(guard_all) + small
        else:
            h2d = u_total + int(est["B"]) ** 2 * int(est["C_bytes"])
            d2h = (# the bubble's B^2 channel-pair blocks, one per put_pair
                   u_total
                   + u_total * (1 + 2 * int(guard_all)
                                + 2 * int(self.longitudinal_bond_output_full))
                   + small)
        #: the last estimate in bytes, (host to device, device to host)
        self._bond_transfer_estimate = (int(h2d), int(d2h))
        logger.info(
            "longitudinal_bond_channels (FLEX): bond-gate transfer volume per iteration "
            "(ESTIMATE) at frequency batch %d (%d batches): host to device %.4f GiB, "
            "device to host %.4f GiB (guard_freqs = %r, longitudinal_bond_output_full = %s, "
            "block store on the %s)",
            nb, n_batches, h2d / gib, d2h / gib, self.longitudinal_bond_guard_freqs,
            self.longitudinal_bond_output_full, "device" if device_store else "host")

    def _phase_b_active_outputs(self, info_outputfile):
        active = [k for k in ("energy", "sigma", "green") if k in info_outputfile]
        if self.max_iter > 0:
            # the spin-orbital run publishes the single spinful channel chiq
            # only (#83); the spin/charge archives exist only without it
            if not self._so_spinful:
                active += ["chiq_s", "chiq_c"]
            active += [k for k in ("chi0q", "chiq") if k in info_outputfile]
            if self.longitudinal_bond_channels and self.longitudinal_bond_output_full:
                active.append("longitudinal_bond")
            ctl = getattr(self, "_pairing_controls", None)
            if ctl is not None:
                # the three files of every requested pairing channel (spec 7);
                # they are written after every FLEX artifact, but a collision
                # with one of them is refused before the solve like any other
                for eta in ctl.pairing_types:
                    active += ["eliashberg_bond_{}".format(eta),
                               "eigenvalue_bond_{}".format(eta),
                               "gap_bond_{}".format(eta)]
        return tuple(active)

    def validate_output_paths(self, info_outputfile=None, path_to_output=None):
        """Refuse two output artifacts resolving to one file (spec 4.2).
        Stores the ``[file.output]`` mapping for the solve-entry re-check;
        a no-op for runs without flex_hartree_fock / the bond gate."""
        from hwave.solver import flex_bond
        if not getattr(self, "_phase_b_active", False):
            return {}
        if info_outputfile is None:
            info_outputfile = getattr(self, "_info_outputfile", None)
        if info_outputfile is None:
            raise ValueError("validate_output_paths: no [file.output] mapping is stored on the "
                             "solver; pass info_outputfile explicitly")
        if path_to_output is None:
            path_to_output = info_outputfile.get("path_to_output",
                                                 getattr(self, "_path_to_output", None))
        if path_to_output is None:
            raise ValueError("validate_output_paths: path_to_output is not known; pass it "
                             "explicitly (or a mapping carrying 'path_to_output')")
        self._info_outputfile = info_outputfile
        self._path_to_output = path_to_output
        paths = flex_bond.resolve_output_paths(info_outputfile, path_to_output,
                                               self._phase_b_active_outputs(info_outputfile))
        if self._so_archive_requested():
            # the spin-orbital bond archive names its companion green file by
            # a relative path below the archive's directory (#270)
            from hwave.solver import so_bond_archive
            if "green" not in info_outputfile:
                raise ValueError(so_bond_archive.T_NEED_GREEN)
            green, archive = paths["green"], paths["longitudinal_bond"]
            archive_dir = os.path.dirname(os.path.abspath(archive))
            try:
                rel = os.path.relpath(os.path.abspath(green), archive_dir)
            except ValueError:
                # another drive: no relative path exists
                rel = None
            if rel is None or not so_bond_archive.green_file_ok(rel, archive_dir):
                raise ValueError(so_bond_archive.T_GREEN_DIR.format(archive=archive, green=green))
        return paths

    def _so_archive_requested(self):
        """Whether this run writes the spin-orbital bond archive: the
        spin-orbital bond gate with longitudinal_bond_output_full = true and
        at least one map (IterationMax > 0)."""
        return (bool(getattr(self, "_so_bond", False))
                and bool(getattr(self, "longitudinal_bond_output_full", False))
                and self.max_iter > 0)

    def _bond_w2_ntriples(self):
        entries = getattr(self, "_bond_w2_entries", None)
        if entries is None:
            return 0
        from hwave.solver.second_order import bond_w2_triples
        return len(bond_w2_triples(entries))

    def _bond_w2_bytes(self):
        """Bytes of the bond-enlarged second-order factors this solve will
        allocate (zero without an off-site Exchange)."""
        entries = getattr(self, "_bond_w2_entries", None)
        if entries is None:
            return 0
        from hwave.solver.second_order import bond_w2_bytes, bond_w2_triples
        ND = int(np.asarray(self._bond_topo.delta_r).shape[0]) * self.norb ** 2
        return bond_w2_bytes(len(bond_w2_triples(entries)), self.lattice.nvol, ND)

    def _bond_w2_on(self, xp):
        """The bond-enlarged second-order factors on ``xp`` (moved once per
        array module), or None."""
        w2 = getattr(self, "_bond_w2", None)
        if w2 is None:
            return None
        cached = getattr(self, "_bond_w2_xp", None)
        if cached is None or cached[0] is not xp:
            cached = (xp, [(t, _bk.to_device(A, xp), _bk.to_device(B, xp)) for t, A, B in w2])
            self._bond_w2_xp = cached
        return cached[1]

    def _phase_b_prepare_vertices(self):
        """S, C on the bond basis, cached once per solve (spec 3.5)."""
        from hwave.solver import bond_channels, hartree_fock as _hf
        from hwave.solver.offsite import sc_matrices_from_split
        nx, ny, nz = (int(x) for x in self.lattice.shape)
        nvol, nd = self.lattice.nvol, self.norb ** 2
        S0, C0 = sc_matrices_from_split(self._bond_split, bond_channels._LONGITUDINAL_ACTIVE_TYPES,
                                        self.norb, nx, ny, nz)
        S0 = S0.reshape(nvol, nd, nd)
        C0 = C0.reshape(nvol, nd, nd)
        types = tuple(self._bond_topo.coeffs)
        self._bond_types = types
        self._bond_S = bond_channels.build_sc_bond_channel(self._bond_topo, S0, "S", types=types,
                                                           spatial_shape=(nx, ny, nz))
        self._bond_C = bond_channels.build_sc_bond_channel(self._bond_topo, C0, "C", types=types,
                                                           spatial_shape=(nx, ny, nz))
        del S0, C0
        if not (np.all(np.isfinite(self._bond_S)) and np.all(np.isfinite(self._bond_C))):
            raise _hf.NonFiniteError("non-finite bond vertices S/C")
        if self.longitudinal_bond_half_grid:
            self._check_bond_vertices_hermitian(self._bond_S, self._bond_C)

    #: the Hermiticity tolerance of the bond vertices under the half grid
    #: (issue #223), relative to max(1, max |V|); the vertices are exactly
    #: Hermitian for every input the gate admits
    _HALF_GRID_HERMITIAN_TOL = 1.0e-14
    #: the tolerance of Sigma(k, -i w) = Sigma(k, i w)^dagger of a sigma_init
    #: seed under the half grid (issue #223), relative to max(1, max |Sigma|)
    _HALF_GRID_SEED_TOL = 1.0e-10

    @staticmethod
    def _check_bond_vertices_hermitian(S, C):
        """Refuse ``longitudinal_bond_half_grid`` when a bond vertex is not
        Hermitian at some q: the half grid rebuilds the negative bosonic
        frequencies from ``X(q, l) = X(q, Nmat - l)^dagger``, which needs
        ``S(q)`` and ``C(q)`` Hermitian (issue #223)."""
        for label, V in (("S", S), ("C", C)):
            V = np.asarray(V)
            dev = float(np.abs(V - np.conj(V).swapaxes(-1, -2)).max()) if V.size else 0.0
            scale = max(1.0, float(np.abs(V).max()) if V.size else 0.0)
            if not dev <= FLEX._HALF_GRID_HERMITIAN_TOL * scale:
                raise ValueError(
                    "[mode.param] longitudinal_bond_half_grid = true needs Hermitian bond "
                    "vertices, but max_q |{0}(q) - {0}(q)^dagger| = {1:.3e} (relative to "
                    "max(1, max|{0}|) = {2:.3e}, tolerance {3:.0e}); the symmetry "
                    "X(q, l) = X(q, Nmat - l)^dagger the half grid rests on does not hold. "
                    "Set longitudinal_bond_half_grid = false.".format(
                        label, dev, scale, FLEX._HALF_GRID_HERMITIAN_TOL))

    def _solve_phase_b(self, green_info, beta, mu, Ncond_target, xp,
                       green0_tail, green_tail_w, ham_orig):
        from hwave.solver import flex_bond, hartree_fock as _hf
        from hwave.solver.flex_mixing import (SplitState, StackedAndersonMixer,
                                              linear_mix_pair, residuals, PassCounter)
        # the loop on the fermionic IR nodes (#400): the fluctuation part
        # and the Green function live on the nodes, the static part is
        # frequency-independent
        ir = bool(getattr(self, "_phase_b_ir", False))
        nvol, nmat, norb = self.lattice.nvol, self.nmat, self.norb
        nd = norb * norb
        shape = tuple(int(x) for x in self.lattice.shape)
        # the density trace counts one spin (spin-free) or both (spin-orbital)
        nspin_count = 1.0 if self._so_spinful else 2.0
        self._hf_dc = self._phase_b_double_counting(Ncond_target, shape)
        static0, fluct0 = self._phase_b_seed
        static0 = self._phase_b_rereference_seed(static0)
        if ir:
            # the fluctuation seed moves onto this run's nodes; the static
            # seed is frequency independent and is carried as is
            fluct0 = self._phase_b_ir_fluct_seed(fluct0, beta)
        state = SplitState(static=np.array(static0, copy=True), fluct=np.array(fluct0, copy=True))
        del static0, fluct0
        del self._phase_b_seed            # the working state owns the seed from here on (spec 3.6)
        self._phase_b_seed_given, self._phase_b_seed_dc = False, None
        if np.any(state.static != 0) or np.any(state.fluct != 0):
            logger.info("FLEX: warm-starting the Phase B loop from the seed")
            state = self._project_sigma_seed(state)
        mixer = (StackedAndersonMixer(self.mix, self.anderson_depth)
                 if self.mixing_scheme == "anderson" else None)
        gate = bool(self.longitudinal_bond_channels)
        # the spin-orbital bond FLEX (#270): the host map of flex_so_bond
        so_gate = gate and self._so_bond
        if self.mixing_scheme == "linear" and gate:
            logger.warning("longitudinal_bond_channels with mixing_scheme='linear': "
                           "linear mixing is known to mis-converge near the charge "
                           "instability; consider mixing_scheme='anderson'.")
        counter = PassCounter(self.eps, needed=3)
        self._scf_monitor = _diag.ScfMonitor(logger)   # log-only (issue #282)
        if so_gate:
            # every spin-orbital bond map reports its static RPA pole
            # indicator; the final map's is checked after the loop
            self._scf_monitor.stoner_label = (
                "RPA pole indicator max_q eig[-chibar_B Gamma_B] (spinful) (q, i nu = 0)")
            self._scf_monitor.context_label = "RPA pole indicator (final map)"
        elif gate:
            # the bond path reports the final map's static RPA pole indicators
            # (issue #345) on this line, labelled as in its WARNING
            self._scf_monitor.stoner_label = (
                "RPA pole indicator (final map) max_q eig[chibar S] (spin) / "
                "eig[-chibar C] (charge) (q, i nu = 0)")
            self._scf_monitor.context_label = "RPA pole indicator (final map)"
        self._stoner_scale, self.scf_capped_iterations = 1.0, 0
        self._stoner_cap_settled, self._maps_since_scaled = False, None
        converged = False
        n_iter_done = 0
        chi0q_out = chi_s = chi_c = None
        last_green_scf = None        # the restricted bubble's G of the last map (#394)
        # the conditioning guard's exact-decomposition counts (issue #197):
        # summed and maxed over every map of the whole run
        self._bond_guard_exact_total = 0
        self._bond_guard_exact_max = 0
        self._bond_guard_blocks = 0
        # the static RPA pole check of the final map (issue #345): the raw
        # indicators of the final map, then the report (or None) made of them
        self._bond_pole_final = {}
        self._bond_pole = None
        if gate and not so_gate:
            # Device admission at its true baseline (spec 4.6): the backend is
            # resolved and the general path's device arrays are resident, while
            # the block store and the vertex context below are not yet
            # allocated. A no-op on the numpy backend.
            self._bond_device_admission(xp)
        # the spin-orbital bond FLEX on the device (#270): the device context
        # of Gamma_B and the tail (None on the host)
        so_ctx = None
        with contextlib.ExitStack() as stack:
            store = dev = None
            gamma_b = chi_bufs = None
            if so_gate and xp is not np:
                # the store of the admitting plan (its out-of-memory fallback
                # may rebuild the admission), then the device context of
                # Gamma_B and the tail; the context is released AFTER the
                # store (its release drops the device index arrays the store
                # shares), so its release is registered first
                from hwave.solver import flex_so_bond, so_bond
                ctx_box = []
                stack.callback(lambda: ctx_box and ctx_box[0].release())
                store = stack.enter_context(self._so_bond_open_store(xp))
                adm = self._so_admission
                so_ctx = flex_so_bond.SOBondDeviceContext(
                    xp, so_bond.so_bond_vertex(self.ham_info.so_context.compiled, adm.topo,
                                               shape, plan=adm.plan),
                    green0_tail=self.green0_tail)
                ctx_box.append(so_ctx)
                P = adm.plan.nd * adm.plan.nd
                chi_bufs = (np.empty((nmat, nvol, P, P), dtype=np.complex128),
                            np.empty((nmat, nvol, P, P), dtype=np.complex128))
                self._so_device_run_start(xp)
            elif so_gate:
                # the store of the admitting plan (released with this scope),
                # the vertex Gamma_B (a local of this method, not an
                # attribute: dropped when the method returns) and the two
                # resident channel-0 buffers of chi0q / chiq (the plan's
                # "collapses" row), allocated once
                from hwave.solver import so_bond
                adm = self._so_admission
                store = stack.enter_context(so_bond.open_store(adm.plan, adm.sector_map))
                gamma_b = so_bond.so_bond_vertex(self.ham_info.so_context.compiled, adm.topo,
                                                 shape, plan=adm.plan)
                P = adm.plan.nd * adm.plan.nd
                chi_bufs = (np.empty((nmat, nvol, P, P), dtype=np.complex128),
                            np.empty((nmat, nvol, P, P), dtype=np.complex128))
            elif gate:
                store = stack.enter_context(self._bond_allocate_store(xp))
                self._phase_b_prepare_vertices()
                # The immutable bond inputs are transferred once per solve,
                # after the memory preflight measured the device (spec 4.2);
                # every iteration's dressing reuses them. On numpy the
                # context holds the host arrays themselves.
                # The pair permutation and the block-weight mask of the
                # second-order term are derived from the bond view inside
                # the factory (issue #198).
                try:
                    dev = stack.enter_context(flex_bond.BondDeviceContext.for_view(
                        xp, self._bond_S, self._bond_C, self._bond_view, norb,
                        # the bubble's tail joins the solve-scoped device set
                        # (issue #196): the bubble computes on the module of the
                        # Green function, which the loop already keeps on the
                        # device, so the tail is transferred once instead of
                        # every map. self.green0_tail is the host copy.
                        green0_tail=self.green0_tail))
                except _bk.oom_error_types() as exc:
                    # the vertex transfer is the first bond allocation on the
                    # device; the same diagnostic as the per-iteration handler
                    # in _phase_b_bond_map, naming the phase that failed
                    logger.error("bond-gate device allocation failed in the \"device "
                                 "context\" phase (the one-off vertex transfer; device pool "
                                 "used %.3f GiB): %s",
                                 _bk.device_pool_used_bytes() / flex_bond._GIB, exc)
                    raise
            heff = _hf.heff_eigenpairs(np.asarray(self.H0_k)[0], state.static[0, 0])
            capped_prev = False
            for iteration in range(self.max_iter):
                logger.info("FLEX iteration {}/{}".format(iteration + 1, self.max_iter))
                # the previous map's collapses and static slices are released
                # before the next map allocates theirs (spec 3.6: one set)
                chi0q_out = chi_s = chi_c = None
                self._bond_last = None
                self._stoner_last = None
                self._stoner_inputs = None
                if so_gate:
                    self._so_dyson_where = "iteration {}".format(iteration + 1)
                with self._traced("green_mu"):
                    sigma = xp.asarray(state.total())
                    if self.calc_mu:
                        mu = self._find_mu_dressed(sigma, beta, Ncond_target, ew_ref=heff[0][None])
                        self.mu = mu
                    if not np.isfinite(mu):
                        raise _hf.NonFiniteError("non-finite chemical potential at iteration {}"
                                                 .format(iteration + 1))
                    green_kw = self._calc_dressed_green(beta, mu, sigma)
                    del sigma
                    if not _all_finite(green_kw):
                        raise _hf.NonFiniteError("non-finite Green function at iteration {}"
                                                 .format(iteration + 1))
                with self._traced("density_hf"):
                    dens, sigma_hf, _ = self._phase_b_density_and_hf(
                        green_kw, state.static, mu, beta, Ncond_target, iteration=iteration + 1)
                    self.hf_density_error_map = abs(
                        nspin_count * dens.n_per_spin - getattr(self, "Ncond", float("nan"))) / nvol
                    # kept for the per-iteration guard line below (the arrays
                    # of the density result are released with it)
                    dens_hermitian = float(dens.hermitian_deviation)
                    # the map's density (the state point of its chi0q / chiq)
                    map_density = float(dens.n_per_spin)
                    del dens
                green_scf = green_kw - green_tail_w if green_tail_w is not None else green_kw
                if so_gate and so_ctx is not None:
                    chi0q_out, chi_s, sigma_fluct = self._phase_b_so_bond_map(
                        store, so_ctx, green_kw, green_scf, beta,
                        chi0_out=chi_bufs[0], chi_out=chi_bufs[1],
                        guard_exact=self._bond_guard_exact_for_map(
                            iteration + 1, counter.count, counter.needed))
                    chi_c = None
                elif so_gate:
                    chi0q_out, chi_s, sigma_fluct = self._phase_b_so_bond_map(
                        store, gamma_b, green_kw, green_scf, beta,
                        chi0_out=chi_bufs[0], chi_out=chi_bufs[1])
                    chi_c = None
                elif gate:
                    chi0q_out, chi_s, chi_c, sigma_fluct = self._phase_b_bond_map(
                        store, dev, green_kw, green_scf, beta, iteration + 1,
                        guard_exact=self._bond_guard_exact_for_map(
                            iteration + 1, counter.count, counter.needed))
                else:
                    if ir:
                        chi0q_raw = self._calc_chi0q_general_ir(green_scf, beta,
                                                                pairs=self._chi0_pairs())
                    else:
                        chi0q_raw = self._calc_chi0q(green_scf, green0_tail, beta,
                                                     pairs=self._chi0_pairs())
                    if self._chi0_pairs() is not None and self.chi_full:
                        # the full chi of the last map is rebuilt from it
                        # under chi_full (#394)
                        last_green_scf = green_scf
                    assert chi0q_raw.shape[0] == 1
                    chi0q_raw = chi0q_raw[0]
                    if self._so_spinful:
                        chi0q_out, v_eff, chi_s = self._flex_compute_veff_spinful(chi0q_raw)
                        chi_c = None
                    else:
                        chi0q_out, v_eff, chi_s, chi_c = \
                            self._flex_compute_veff_general(chi0q_raw, ham_orig)
                    if ir:
                        sigma_fluct = self._calc_self_energy_general_ir(green_kw, v_eff, beta)
                        self._ir_coeff_decay_check(sigma_fluct, label="sigma_fluct")
                    else:
                        sigma_fluct = self._calc_self_energy_general(green_kw, v_eff, beta)
                    del v_eff
                del green_scf
                new_state = SplitState(static=_bk.to_host(sigma_hf),
                                       fluct=_bk.to_host(sigma_fluct))
                del sigma_hf, sigma_fluct
                for name, arr in (("Sigma_HF", new_state.static), ("Sigma_fluct", new_state.fluct)):
                    if not np.all(np.isfinite(arr)):
                        raise _hf.NonFiniteError("non-finite {} at iteration {}".format(
                            name, iteration + 1))
                with self._traced("convergence"):
                    g_new = self._calc_dressed_green(beta, mu, xp.asarray(new_state.total()))
                    if not _all_finite(g_new):
                        raise _hf.NonFiniteError("non-finite Green function of the new "
                                                 "self-energy at iteration {}".format(iteration + 1))
                    # on the IR basis the nodes are weighted evenly, so EPS
                    # does not mean what it means on the uniform grid
                    res_sigma, res_g, res_comp = residuals(state, new_state, _bk.to_host(green_kw),
                                                           _bk.to_host(g_new))
                    del g_new
                self.map_iteration = iteration + 1
                n_iter_done = iteration + 1
                self.scf_sigma_residual, self.scf_green_residual, self.scf_component_residual = \
                    res_sigma, res_g, res_comp
                capped = self._stoner_scale != 1.0
                if capped != capped_prev:
                    # the passes must all belong to the same interaction
                    # (issue #428)
                    counter.count = 0
                capped_prev = capped
                done, count = counter.update(res_sigma, res_g, res_comp)
                logger.info("  residuals: sigma {:.3e}  green {:.3e}  component {:.3e}  [pass {}/3]"
                            .format(res_sigma, res_g, res_comp, count))
                last = done or iteration + 1 == self.max_iter
                if last and self._so_spinful and self.ham_info.enable_spin_orbital:
                    # (not a spin-resolved Transfer, #323: its archives carry
                    # no spin-orbital provenance)
                    # chi0q / chiq of the last map carry the digest of the
                    # Green function the map was built from, and the state
                    # point (mu, density) of that Green function (a device
                    # Green function is streamed block by block, never copied
                    # whole to the host)
                    self._so_fp_green_map = fingerprint.green_digest(
                        green_kw, fingerprint.GREEN_LAYOUT)
                    _nv = self.lattice.cellvol    # ORIGINAL cells
                    self._so_state_map = fingerprint.so_state(
                        beta=beta, nmat=self.nmat, mu=mu,
                        density=map_density / _nv, calc_mu=self.calc_mu,
                        target=(self.Ncond / _nv if self.calc_mu else mu))
                del green_kw
                if so_gate and last:
                    # the final map's static RPA pole indicator (checked
                    # after the loop; _stoner_last is set on every map)
                    self._bond_pole_final = dict(self._stoner_last)
                elif gate and last:
                    # the final map's static RPA pole indicators (issue #345):
                    # its Stoner line, then the check after the loop
                    indicators = self._bond_pole_indicators()
                    self._bond_pole_final = indicators
                    self._stoner_last = indicators or None
                self._scf_monitor.record(iteration + 1, res_sigma, self._stoner_last,
                                         last=last)
                # the guard diagnostics of this map (issue #199): the values the
                # tolerances are compared against, iteration by iteration, so that
                # an approach to an instability is visible before it refuses
                guards = "  guards: density hermitian {:.3e} (tol {:.1e})".format(
                    dens_hermitian, self.flex_hf_density_tol)
                if so_gate and so_ctx is not None:
                    res = self._bond_last
                    guards += "  bond cond_min spinful {} (tol {:.1e})".format(
                        self._format_bond_cond(res.cond_min, self._so_map_diag.cond_bracket),
                        self.longitudinal_bond_cond_tol)
                    if self._so_admission.layout == "sz_packed":
                        guards += " (S_z sector of sigma_min: {}; of sigma_max: {})".format(
                            res.sigma_min_sector, res.sigma_max_sector)
                elif so_gate:
                    res = self._bond_last
                    guards += "  bond cond_min spinful {:.3e} (tol {:.1e})".format(
                        res.cond_min, self.longitudinal_bond_cond_tol)
                    if self._so_admission.layout == "sz_packed":
                        guards += " (S_z sector of sigma_min: {}; of sigma_max: {})".format(
                            res.sigma_min_sector, res.sigma_max_sector)
                elif gate:
                    guards += "  bond cond_min spin {} charge {} (tol {:.1e})".format(
                        self._format_bond_cond(self._bond_last.cond_min_s,
                                               self._bond_last.cond_bracket_s),
                        self._format_bond_cond(self._bond_last.cond_min_c,
                                               self._bond_last.cond_bracket_c),
                        self.longitudinal_bond_cond_tol)
                logger.info(guards)
                if self._iteration_hook is not None:
                    payload = dict(
                        iteration=iteration + 1, mu=float(mu),
                        static_new=np.array(new_state.static, copy=True),
                        fluct_new=np.array(new_state.fluct, copy=True),
                        chi0q=np.array(_bk.to_host(chi0q_out), copy=True),
                        chiq_s=np.array(_bk.to_host(chi_s), copy=True),
                        chiq_c=(None if chi_c is None
                                else np.array(_bk.to_host(chi_c), copy=True)))
                    if gate and not so_gate:
                        payload["bond_static_s"] = np.array(self._bond_last.static_s, copy=True)
                        payload["bond_static_c"] = np.array(self._bond_last.static_c, copy=True)
                    self._iteration_hook(payload)
                with self._traced("mixing"):
                    if mixer is not None:
                        state = mixer.step(state, new_state)
                    else:
                        state = linear_mix_pair(state, new_state, self.mix)
                    del new_state
                self.state_iteration = iteration + 1
                if not (np.all(np.isfinite(state.static)) and np.all(np.isfinite(state.fluct))):
                    raise _hf.NonFiniteError("non-finite mixed self-energy at iteration {}"
                                             .format(iteration + 1))
                ok, err = _hf.is_hermitian_batch(state.static[:, 0], 1e-10)
                if not ok:
                    raise ValueError("the mixed static self-energy is not Hermitian "
                                     "(relative deviation {:.3e})".format(err))
                if self.flex_sigma_hermitian_projection:
                    # after the Hermiticity guard, so that a defective static
                    # map is still refused rather than silently repaired
                    state = self._project_sigma_update(state, iteration + 1)
                heff = _hf.heff_eigenpairs(np.asarray(self.H0_k)[0], state.static[0, 0])
                if done and capped:
                    # a fixed point of the scaled interaction, not of the model
                    self._warn_stoner_cap_settled(iteration + 1)
                    break
                if done:
                    logger.info("FLEX converged after {} iterations".format(iteration + 1))
                    converged = True
                    break
            if not converged:
                logger.warning("FLEX did not converge after {} iterations (residuals sigma={:.3e}, "
                               "green={:.3e}, component={:.3e}, eps={:.3e})".format(
                                   n_iter_done, self.scf_sigma_residual, self.scf_green_residual,
                                   self.scf_component_residual, self.eps))
            self._log_sigma_projection_summary(state)
            if self.max_iter > 0:
                # the static part is Hermitian and drops out
                self._check_final_causality(state.fluct)
            self.scf_converged = converged
            self.scf_iterations = n_iter_done
            with self._traced("post_scf"):
                # final state: mu, G, density, physics from the (post-mix) state
                if so_gate:
                    self._so_dyson_where = "the final state"
                sigma = xp.asarray(state.total())
                if self.calc_mu:
                    mu = self._find_mu_dressed(sigma, beta, Ncond_target, ew_ref=heff[0][None])
                    self.mu = mu
                if not np.isfinite(mu):
                    raise _hf.NonFiniteError("non-finite final-state chemical potential")
                green_kw = self._calc_dressed_green(beta, mu, sigma)
                if not _all_finite(green_kw):
                    raise _hf.NonFiniteError("non-finite final-state Green function")
                # the FINAL state is refused at flex_hf_density_tol whatever the
                # policy is: flex_guard_policy tolerates a transient excursion of
                # the self-consistency, not a result that violates the symmetry
                dens = self._phase_b_equal_time_density(green_kw, heff, mu, beta, shape,
                                                        sym_tol=self.flex_hf_density_tol)
                if so_gate:
                    # the spin-orbital dressing guard refused inside the map
                    self._check_final_bond_pole(
                        where="FLEX longitudinal_bond_channels (spin-orbital, final map)",
                        consequence=FLEX._SO_BOND_POLE_CONSEQUENCE)
                elif gate:
                    self._refuse_final_bond_guard()
                    self._check_final_bond_pole()
                elif self.max_iter > 0:
                    # the on-site maps: the final iterate's static RPA pole
                    # (issue #397)
                    self._check_final_onsite_pole()
                    self._log_stoner_cap_summary(n_iter_done, converged)
                    if self._stoner_scale != 1.0:
                        chi_s = chi_c = None
                        chis = self._full_interaction_chi(chi0q_out)
                        chi_s, chi_c = chis if len(chis) == 2 else (chis[0], None)
                        del chis
                if self.calc_mu:
                    # NOT named `dev`: that name holds the solve-scoped bond
                    # device context here, which the pairing hook below needs
                    dens_label = "N" if self._so_spinful else "N/2"
                    dens_err = _mu_closure_error(Ncond_target, dens.n_per_spin,
                                                 self._mu_search_delta,
                                                 "final-state chemical potential search",
                                                 dens_label)
                    if dens_err is not None:
                        raise ValueError(dens_err)
                    dens_dev = abs(dens.n_per_spin - Ncond_target)
                    if dens_dev > 1e-10 * max(1.0, abs(Ncond_target)):
                        logger.warning(
                            "flex_hartree_fock: the final-state density misses %s = %.12g by "
                            "%.3e, above 1e-10 relative: N(mu) is steep at the root (the "
                            "chemical potential search itself left %.3e)",
                            dens_label, Ncond_target, dens_dev, self._mu_search_delta)
                self.hf_density_error_state = abs(
                    nspin_count * dens.n_per_spin - getattr(self, "Ncond", float("nan"))) / nvol
                physics = {"NCond": float(nspin_count * dens.n_per_spin), "Sz": 0.0,
                           "mu": float(mu)}
                if self._so_spinful:
                    physics.update(self._spin_vector(dens.rho_r))
                if self.ham_info.enable_spin_orbital:
                    # (not a spin-resolved Transfer, #323: its archives carry
                    # no spin-orbital provenance, as in RPA)
                    # #88: the closure density of the final state, electrons
                    # per cell over all spin-orbitals (the trace runs over
                    # both spins), at the final dressed mu
                    _nv = self.lattice.cellvol    # ORIGINAL cells (no sublattice here)
                    self._so_state = fingerprint.so_state(
                        beta=beta, nmat=self.nmat, mu=mu,
                        density=dens.n_per_spin / _nv, calc_mu=self.calc_mu,
                        target=(self.Ncond / _nv if self.calc_mu else mu))
                self.physics = physics
                logger.info("FLEX: NCond = {}, Sz = {}, ChemicalPotential = {}".format(
                    physics["NCond"], physics["Sz"], physics["mu"]))
                self.sigma = _bk.to_host(sigma)
                self.sigma_static = np.array(state.static, copy=True)
                self.sigma_fluct = np.array(state.fluct, copy=True)
                self.green_kw = _bk.to_host(green_kw)
                green_info["sigma"] = self.sigma
                green_info["sigma_static"] = self.sigma_static
                green_info["sigma_fluct"] = self.sigma_fluct
                green_info["green"] = self.green_kw
                green_info["physics"] = physics
                if self.max_iter > 0 and self._so_spinful:
                    # one antisymmetrized spinful channel: there is no spin /
                    # charge split, so the susceptibility is published as chiq
                    self.chi_s = self.chi_c = None
                    green_info["chi0q"] = _bk.to_host(chi0q_out)
                    green_info["chiq"] = _bk.to_host(chi_s)
                elif self.max_iter > 0:
                    if self._chi0_pairs() is not None:
                        # the restricted solve (#394): keep the P blocks;
                        # under chi_full publish the full layout, rebuilt
                        # exactly, otherwise publish the P blocks
                        self._chi0q_p = _bk.to_host(chi0q_out)
                        self._chi_s = _bk.to_host(chi_s)
                        self._chi_c = _bk.to_host(chi_c)
                        if self.chi_full:
                            chi0q_out, chi_s, chi_c = self._rebuild_full_chi(
                                last_green_scf, green0_tail, beta, chi0q_out, chi_s, chi_c)
                            last_green_scf = None
                        else:
                            chi0q_out, chi_s, chi_c = self._chi0q_p, self._chi_s, self._chi_c
                            self.chi_pair_space = self._pair_space
                    self.chi_s = _bk.to_host(chi_s)
                    self.chi_c = _bk.to_host(chi_c)
                    green_info["chi0q"] = _bk.to_host(chi0q_out)
                    green_info["chiq_s"] = self.chi_s
                    green_info["chiq_c"] = self.chi_c
                    if gate:
                        self._phase_b_publish_bond(green_info, store, dev.xp)
                        if getattr(self, "_pairing_controls", None) is not None:
                            # spec 7: NON-THROWING. The store (chibar of the
                            # last map), the bond device context and the
                            # final-state green_kw on xp are all alive here.
                            from hwave.solver.eliashberg import bond_io as eliashberg_bond_io
                            eliashberg_bond_io.run_inprocess_pairing(
                                self, store, dev, green_kw, beta, green_info)
                else:
                    logger.info("FLEX IterationMax=0: no map executed; only the final-state "
                                "outputs (sigma, green, physics) of the seed state are stored.")
            if so_gate and self._so_admission.archive is not None:
                # the bond archive's chi_w is chi_B of the FINAL Green
                # function: one more bubble and dressing after the
                # self-consistency, over the store's chibar slot (store and
                # vertex are alive in this scope); no W, no self-energy
                green_scf = green_kw - green_tail_w if green_tail_w is not None else green_kw
                green_info["so_bond_archive"] = self._so_bond_archive_pass(
                    store, gamma_b if so_ctx is None else so_ctx, green_scf, beta)
                del green_scf
        if ir and self.write_densified:
            self._phase_b_ir_densify_outputs(green_info)
        self._scf_record_valid = True
        logger.info("End FLEX calculations")

    def _phase_b_ir_densify_outputs(self, green_info):
        """The uniform-grid outputs of the Hartree-Fock FLEX on the IR basis
        (#400, ``write_densified = true``), as the plain IR path writes
        them: ``sigma_fluct``, the Green function and the susceptibilities
        are evaluated on the run's uniform Nmat grid; ``sigma_static`` is
        frequency independent and is written as it is, and ``sigma`` is
        ``sigma_static + sigma_fluct`` on that grid (densifying the total
        would fit the constant into the IR basis, which does not contain
        it). Only ``green_info`` changes: the solver keeps the
        node-resolved state (``sigma_static``, ``sigma_fluct``, ``sigma``,
        ``green_kw``, ``chi_s``, ``chi_c``, and on the same-site pair space
        -- with or without ``[file.output] chi_full`` -- the restricted
        ``_chi0q_p``, ``_chi_s``, ``_chi_c``).

        This differs from the plain IR FLEX, which replaces ``self.sigma``,
        ``self.green_kw`` and ``self.chi_*`` by their densified values: on
        the Hartree-Fock run the node values stay on the solver, as the
        equal-time density and a restart from the solved state need them."""
        axF, axB = self._ir_axF, self._ir_axB
        static = np.array(self.sigma_static, copy=True)
        fluct = self._ir_densify(self.sigma_fluct, axF, 1)
        green_info["sigma_static"] = static
        green_info["sigma_fluct"] = fluct
        green_info["sigma"] = static + fluct
        green_info["green"] = self._ir_densify(self.green_kw, axF, 1)
        for key in ("chi0q", "chiq_s", "chiq_c"):
            if green_info.get(key) is not None:
                green_info[key] = self._ir_densify_chi(green_info[key], axB)

    def _phase_b_ir_fluct_seed(self, fluct, beta):
        """The fluctuation seed of the Hartree-Fock FLEX on this run's
        fermionic IR nodes (#400). Only ``sigma_fluct`` is regridded; the
        caller carries ``sigma_static`` unchanged, so a frequency-independent
        part is never fitted into the IR basis (which does not contain it).

        * an IR-native split seed: its nodes are used as they are when they
          are this run's nodes; otherwise ``sigma_fluct`` is fitted in the
          writer's basis and evaluated at this run's nodes
          (:meth:`_ir_sigma_init_native`);
        * a uniform split seed: ``sigma_fluct`` is fitted from the uniform
          grid (:meth:`_ir_sigma_init`);
        * no split seed (no seed, or a mean field; ``fluct`` is None):
          zero on the nodes.

        A fit beyond the residual tolerance follows ``sigma_init_on_error``;
        under ``"zero"`` the fluctuation part starts from zero while the
        static part of the seed is kept."""
        source = getattr(self, "_phase_b_seed_source", None)
        if source is None:
            if fluct is not None and np.any(fluct):
                raise RuntimeError("IR Hartree-Fock FLEX: a fluctuation seed without a "
                                   "split sigma_init")
            n = self.norb
            return self._ir_node_zeros((1, self.lattice.nvol, n, n))
        kind, meta = source
        if kind == "ir_native":
            out = self._ir_sigma_init_native(np.array(fluct, dtype=np.complex128, copy=True),
                                             meta, beta)
        else:
            out = self._ir_sigma_init(np.array(fluct, dtype=np.complex128, copy=True))
        if out is None:
            return self._ir_node_zeros(fluct.shape[:1] + fluct.shape[2:], zero_policy=True)
        return np.array(out, dtype=np.complex128, copy=True)

    def _bond_allocate_store(self, xp):
        """The bond block store of this solve, on the residency the device
        admission chose (issue #275): ``xp`` for ``"device"``, numpy
        otherwise.

        An out-of-memory error while a DEVICE store is allocated (the
        admission's reading can be beaten by fragmentation or by another
        process) happens before any arithmetic, so under
        ``longitudinal_bond_store = "auto"`` it falls back to the host store
        with the host-store estimate and its frequency batch, and a warning
        says so; under ``"device"`` it is logged and re-raised. An
        out-of-memory error later, inside an iteration, is never retried
        (:meth:`_phase_b_bond_map`)."""
        from hwave.solver import flex_bond
        nvol, nmat, nd = self.lattice.nvol, self.nmat, self.norb * self.norb
        names, aliases = self._bond_store_layout()
        ND = self._bond_view.n_channels * nd

        # the threaded host copies of the store (issue #275, part 2) are for the
        # GPU path, where a host store's pair-strided copies are on the critical
        # path of every iteration; a CPU solve copies in its own thread, as before
        # (decided by the BACKEND: a GPU run with a host store also holds numpy
        # slots)
        copy_workers = 1 if xp is np else None

        def build(module):
            return flex_bond.BondBlockStore(nmat, nvol, ND, nd, names, aliases,
                                            half_grid=self.longitudinal_bond_half_grid,
                                            xp=module, copy_workers=copy_workers)
        if getattr(self, "_bond_store_resident", "host") != "device":
            return build(np)
        try:
            return build(xp)
        except _bk.oom_error_types() as exc:
            gib = flex_bond._GIB
            if self.longitudinal_bond_store == "device":
                logger.error("longitudinal_bond_store = \"device\": allocating the bond block "
                             "store on the device failed (device pool used %.3f GiB): %s",
                             _bk.device_pool_used_bytes() / gib, exc)
                raise
            _bk.free_device_pool()
            est = self._bond_est_host_store
            self._bond_store_resident = "host"
            if est is not None:
                self._bond_est = est
                self._bond_nb = int(est["nb"])
            logger.warning(
                "longitudinal_bond_store = \"auto\": allocating the bond block store on the "
                "device failed (%s); it is kept in HOST memory instead, with the host-store "
                "frequency batch %d. Nothing was computed yet, so the run is otherwise "
                "unchanged.", exc, self._bond_nb)
            if est is not None:
                self._log_bond_transfer_volume(est)
            return build(np)

    #: what a final bond map past the static RPA pole means (issue #345)
    _BOND_POLE_CONSEQUENCE = (
        "The final FLEX state (its effective interaction W and self-energy) is built on that "
        "susceptibility, and so is every pairing eigenvalue computed from it -- the "
        "in-process longitudinal_bond_pairing result and a hwave_sc run on this bond "
        "archive; they describe no physical state and are still reported (eigen_converged "
        "keeps its meaning of eigen-solver convergence; flex_guard_policy is not involved).")

    def _bond_pole_indicators(self):
        """``{channel: (lambda, q, max_re)}``: the static RPA pole indicators
        of the last bond map (issue #345), computed by the dressing from its
        bare static bubble and the host vertices; empty when it has none."""
        res = getattr(self, "_bond_last", None)
        if res is None or getattr(res, "pole", None) is None:
            return {}
        return dict(res.pole)

    #: what a final spin-orbital bond map past the static RPA pole means (#270)
    _SO_BOND_POLE_CONSEQUENCE = (
        "The final FLEX state (its effective interaction W and self-energy) is built on that "
        "susceptibility; it describes no physical state and is still reported.")

    def _check_final_bond_pole(self, where=None, consequence=None):
        """WARN when the final bond map is past its static RPA pole (issue
        #345) and keep the report for the outputs (``_bond_pole``, always
        an :class:`~hwave.solver.bond_channels.RpaPoleReport` or ``None``;
        the raw indicators of the final map are ``_bond_pole_final``). The
        indicators were logged on the final iteration's Stoner line. Never
        refuses. ``where`` / ``consequence`` name the run and the meaning of
        the WARNING (``None``: the non-spin-orbital bond FLEX's texts)."""
        from hwave.solver import bond_channels as _bc
        indicators = getattr(self, "_bond_pole_final", None)
        if not indicators:
            self._bond_pole = None
            return
        self._bond_pole = _bc.check_rpa_pole(
            indicators,
            where="FLEX longitudinal_bond_channels (final map)" if where is None else where,
            consequence=self._BOND_POLE_CONSEQUENCE if consequence is None else consequence,
            log=logger, info=False)

    def _refuse_final_bond_guard(self):
        """Refuse a FINAL state that sits inside the instability region of
        the bond gate (GitHub issue #199).

        ``flex_guard_policy = "warn"`` tolerates a violation DURING the
        self-consistency; here the last map is the answer, so a violation of
        ITS dressing ends the run. The message separates the two guards that
        can speak -- the conditioning guard and, under
        ``longitudinal_bond_guard_freqs = "static"``, the solve residual of an
        unchecked slice. ``cond_min_s``/``cond_min_c`` are the conditioning
        scores of that map; under ``"static"`` they are the minima over the
        zero-frequency slice alone, not over the whole grid.

        A no-op when no map ran (IterationMax = 0) or when nothing was
        warned about, which is always the case under ``"refuse"``: that
        policy has already raised."""
        res = getattr(self, "_bond_last", None)
        if res is None or int(res.guard_violations) <= 0:
            return
        n = int(res.guard_violations)
        m = int(res.guard_residual_violations)
        raise ValueError(
            "longitudinal_bond_channels: the LAST FLEX map violated the bond guard "
            "{} time(s) ({} conditioning, {} residual; longitudinal_bond_cond_tol = {:.1e}, "
            "cond_min spin {:.3e} / charge {:.3e}); flex_guard_policy = \"warn\" tolerates "
            "transient violations only. The final state is inside the instability region: "
            "reduce the interaction, raise the temperature, or lower "
            "longitudinal_bond_cond_tol deliberately.".format(
                n, n - m, m, self.longitudinal_bond_cond_tol,
                res.cond_min_s, res.cond_min_c))

    def _bond_guard_exact_for_map(self, iteration, passes, needed):
        """The ``guard_exact`` mode of the bond map of SCF ``iteration``
        (1-based; issue #276). ``longitudinal_bond_guard_exact = "always"``
        always gives ``"always"``. Under ``"decide"`` the exact path is still
        forced on every map that can be the LAST one -- the map of
        ``IterationMax``, and any map that starts with ``passes`` (the
        convergence counter's consecutive passes so far) one short of
        ``needed``, since its residuals can complete the convergence -- so
        that the published ``longitudinal_bond_cond_min_s/c`` of the last
        map are always exact. Every other map gets ``"decide"``."""
        if self.longitudinal_bond_guard_exact == "always":
            return "always"
        if iteration >= self.max_iter or passes >= needed - 1:
            return "always"
        return "decide"

    @staticmethod
    def _format_bond_cond(cond_min, bracket):
        """The per-iteration log text of one channel's guard minimum: the
        exact value, or -- when the interval alone passed some frequency
        batches (issue #276) -- the bracket of the exact minimum and the
        grid position of its smallest upper end."""
        if bracket is None:
            return "{:.3e}".format(cond_min)
        low, up, index = bracket
        where = "n/a" if index is None else "flat index {}".format(index)
        return "in bracket [{:.3e}, {:.3e}] (interval bound, no exact SVD; smallest upper " \
               "end at {})".format(low, up, where)

    def _bond_w_in_place(self):
        """Whether ``W`` shares the ``chibar`` slot of the block store (issue
        #222): every map rebuilds ``chibar`` before it reads it, and the
        dressing consumes each ``chibar`` batch before it writes the ``W``
        batch over it. The in-process pairing reads the LAST map's
        ``chibar`` after the solve, so it keeps the two slots."""
        return self.longitudinal_bond_pairing == "none"

    def _bond_store_layout(self):
        """``(names, aliases)`` of the bond block store."""
        names = ["chibar"]
        aliases = {}
        if self._bond_w_in_place():
            aliases["W"] = "chibar"
        else:
            names.append("W")
        if self.longitudinal_bond_output_full:
            names += ["chi_s_w", "chi_c_w"]
        return tuple(names), aliases

    def _phase_b_bond_map(self, store, dev, green_kw, green_scf, beta, iteration,
                          guard_exact="always"):
        """One bond-resolved map (spec 1, gate on): bubble -> batched
        dressing / W / collapses -> Sigma_fluct. Returns the three rank-6
        collapses (``acbd`` layout) and Sigma_fluct.

        ``dev`` is the solve-scoped :class:`~hwave.solver.flex_bond.BondDeviceContext`
        owning the vertices and the bubble's tail; its array module drives
        every phase of the map. ``green_scf`` is used where it already
        lives -- on the GPU backend the bubble too runs on the device
        (issue #196), so nothing of the Green function crosses to the host
        here. With a host block store the bubble brings back one
        channel-pair block at a time and the kernels move one frequency
        batch (and one W block pair) at a time; with a device store (issue
        #275, ``longitudinal_bond_store``) none of these crosses.

        ``guard_exact`` is handed to the dressing unchanged (issue #276;
        :meth:`_bond_guard_exact_for_map` chooses it per map)."""
        from hwave.solver import flex_bond
        nvol, nmat, norb = self.lattice.nvol, self.nmat, self.norb
        nd = norb * norb
        shape = tuple(int(x) for x in self.lattice.shape)
        workers = getattr(self, "fft_workers", 1)
        xp = dev.xp
        # the phase the one out-of-memory handler below names; every block
        # that allocates on the device sets it before entering
        phase = "bubble"
        try:
            with self._traced("bubble"):
                if iteration == 1:
                    # provenance next to the other per-solve backend lines: the
                    # bubble follows the Green function's module (issue #196)
                    logger.info("longitudinal_bond_channels (FLEX): bond bubble on %s",
                                _bk.array_module_of(green_scf).__name__)
                # green_scf arrives in the module the SCF loop runs on and stays
                # there; dev.green0_tail was transferred to that same module once
                # per solve. Both are the identity on the numpy backend.
                flex_bond.assemble_bubble(
                    store, green_scf, dev.green0_tail,
                    beta, self._bond_view, shape, workers)
            phase = "dressing"
            with self._traced("dressing"):
                res = flex_bond.dress_and_build_w(
                    store, dev, nb=self._bond_nb,
                    output_full=self.longitudinal_bond_output_full, nmat=nmat, nvol=nvol, nd=nd,
                    spatial_shape=shape, iteration=iteration,
                    # the second-order kernel computes in the module of its
                    # input, so on the device it needs the device mirror of
                    # the factor pack; the host pack stays authoritative.
                    factors=((self._second_order_device or self._second_order_factors)
                             if xp is not np else self._second_order_factors),
                    guard_freqs=self.longitudinal_bond_guard_freqs,
                    cond_tol=self.longitudinal_bond_cond_tol,
                    guard_policy=self.flex_guard_policy,
                    guard_method="auto", workers=workers,
                    bond_w2=self._bond_w2_on(xp), guard_exact=guard_exact,
                    pole_vertices=(self._bond_S, self._bond_C))
            phase = "transport"
            with self._traced("transport"):
                sigma_fluct = flex_bond.calc_self_energy_bond(
                    store, green_kw, beta, self._bond_view, shape, norb, workers, xp=xp)
        except _bk.oom_error_types() as exc:
            # no retry: a smaller batch mid-SCF would change the arithmetic
            # of this solve. The phase, the iteration, the batch size and the
            # pool occupancy are logged, then the error propagates -- solve()
            # drops every partial result on the way out (spec 3.5).
            hint = ""
            if getattr(store, "resident", "host") == "device":
                hint = ("; the bond block store is in device memory -- "
                        "longitudinal_bond_store = \"host\" keeps it in host memory")
            logger.error("bond-gate device allocation failed during the %s at iteration %d "
                         "with frequency batch %d (device pool used %.3f GiB)%s: %s",
                         phase, iteration, self._bond_nb,
                         _bk.device_pool_used_bytes() / flex_bond._GIB, hint, exc)
            raise
        self._bond_last = res
        if res.mirror_guarded is not None:
            # issue #223: one line on the first map and whenever the decision
            # changes (the relation is re-checked on every map's chibar)
            prev = getattr(self, "_bond_mirror_guarded", None)
            if prev is None or prev != res.mirror_guarded:
                if res.mirror_guarded and \
                        res.time_reversal_deviation <= _half_grid.TIME_REVERSAL_RTOL:
                    logger.info(
                        "longitudinal_bond_half_grid (map %d): the mirrored frequencies nu < 0 "
                        "are guarded on their own (guard_freqs = %r, flex_guard_policy = %r; "
                        "only \"all\" with \"refuse\" can rely on time reversal).", iteration,
                        self.longitudinal_bond_guard_freqs, self.flex_guard_policy)
                elif res.mirror_guarded:
                    logger.info(
                        "longitudinal_bond_half_grid (map %d): chibar(q)^T = chibar(-q) does "
                        "not hold (relative deviation %.3e > %.0e; time reversal is broken), so "
                        "the mirrored frequencies nu < 0 are guarded on their own.", iteration,
                        res.time_reversal_deviation, _half_grid.TIME_REVERSAL_RTOL)
                else:
                    logger.info(
                        "longitudinal_bond_half_grid (map %d): chibar(q)^T = chibar(-q) and "
                        "V(q)^T = V(-q) hold (relative deviation %.3e <= %.0e), so every "
                        "conditioning score at nu < 0 equals one at nu > 0 and the mirrored "
                        "frequencies are not guarded separately.", iteration,
                        res.time_reversal_deviation, _half_grid.TIME_REVERSAL_RTOL)
            self._bond_mirror_guarded = res.mirror_guarded
        # the transient violations this map was allowed to pass (issue #199)
        self.flex_guard_violations += int(res.guard_violations)
        # the conditioning guard's exact-decomposition counts (issue #197):
        # a running total and maximum over the whole run, plus THIS map's
        # guarded-block count (constant over the run at fixed guard_freqs)
        self._bond_guard_exact_total += int(res.guard_exact_blocks)
        self._bond_guard_exact_max = max(self._bond_guard_exact_max, int(res.guard_exact_blocks))
        self._bond_guard_blocks = int(res.guard_blocks)
        logger.debug("  guards: exact decomposition of %d of %d guarded blocks (%.1f %%)",
                     res.guard_exact_blocks, res.guard_blocks,
                     100.0 * res.guard_exact_blocks / max(1, res.guard_blocks))
        r6 = (nmat, nvol, norb, norb, norb, norb)
        return (res.collapse0.reshape(r6), res.collapse_s.reshape(r6),
                res.collapse_c.reshape(r6), sigma_fluct)

    #: appended to a refusal of the spin-orbital bond dressing guard
    _SO_BOND_COND_REMEDY = (
        " (remedy: lower [mode.param] longitudinal_bond_cond_tol, a finite number in (0, 1), "
        "default 1.0e-3; the dressing guard is not relaxed by flex_guard_policy)")

    def _so_device_run_start(self, xp):
        """The run members of a spin-orbital bond run that computes on the
        device (#270), and their INFO line (:data:`flex_so_bond.T_RUN`):
        ``longitudinal_bond_device`` (``"cupy"``),
        ``longitudinal_bond_guard_method`` (the method the dressing resolves
        on ``xp`` for complex128, ``"svd"`` when the guard runs on the host),
        ``longitudinal_bond_guard_exact`` (the setting),
        ``longitudinal_bond_nb`` and ``longitudinal_bond_store_resident``
        (``"device"`` or ``"host"``), as 0-d arrays. Called once the store
        is open (an out-of-memory fallback may have changed the batch and
        the placement)."""
        from hwave.solver import bond_channels, flex_so_bond, so_bond_archive
        backend = self._so_backend
        method = (bond_channels._resolve_guard_method("auto", xp, np.complex128)
                  if backend.device_guard else "svd")
        nb = int(backend.admission.plan.nb)
        # in the order of so_bond_archive.RUN_MEMBERS (the writer's key set)
        self._so_run_members = dict(zip(so_bond_archive.RUN_MEMBERS, (
            np.str_("cupy"), np.str_(method), np.str_(self.longitudinal_bond_guard_exact),
            np.int64(nb), np.str_(backend.placement))))
        logger.info(flex_so_bond.T_RUN.format(method=method,
                                              exact=self.longitudinal_bond_guard_exact,
                                              nb=nb, store=backend.placement))

    def _phase_b_so_bond_map(self, store, gamma_b, green_kw, green_scf, beta, *,
                             chi0_out=None, chi_out=None, guard_exact="always"):
        """One spin-orbital bond map (#270):
        :func:`hwave.solver.flex_so_bond.so_bond_flex_map` on the admitting
        plan. Returns ``(chi0q, chiq, sigma_fluct)``: the channel-0 blocks of
        ``chibar_B`` and ``chi_B`` as rank-6 VIEWS ``[l, q, a, c, b, d] =
        chi4[l, q, a nd + c, b nd + d]`` of the map's ``chi0_c0`` /
        ``chi_c0`` (the caller's resident buffers ``chi0_out`` / ``chi_out``)
        and the fluctuation self-energy.

        The map's static RPA pole indicator is this map's Stoner entry
        (``_stoner_last``); the map itself is ``_bond_last``. A refusal of
        the dressing guard keeps its type and attributes and gains the
        ``longitudinal_bond_cond_tol`` remedy.

        On the device ``gamma_b`` is the solve's
        :class:`~hwave.solver.flex_so_bond.SOBondDeviceContext` (Gamma_B
        and the tail on the device, the host vertex for the pole
        indicator): the map runs on its module with ``guard_exact`` (the
        mode of :meth:`_bond_guard_exact_for_map`) and the admission's
        guard method; its diagnostics are ``_so_map_diag``."""
        from hwave.solver import bond_channels, flex_so_bond
        adm = self._so_admission
        nd = adm.plan.nd
        try:
            if isinstance(gamma_b, flex_so_bond.SOBondDeviceContext):
                ctx = gamma_b
                diag = flex_so_bond.SOBondMapDiagnostics()
                res = flex_so_bond.so_bond_flex_map(
                    store, ctx.gamma_b, green_kw, green_scf, ctx.green0_tail, beta, adm.geom,
                    plan=adm.plan, cond_tol=self.longitudinal_bond_cond_tol,
                    workers=getattr(self, "fft_workers", 1), trace=self._traced,
                    chi0_out=chi0_out, chi_out=chi_out, xp=ctx.xp,
                    gamma_b_host=ctx.gamma_b_host, guard_exact=guard_exact,
                    diagnostics=diag,
                    guard_method="auto" if self._so_backend.device_guard else "svd")
                self._so_map_diag = diag
            else:
                res = flex_so_bond.so_bond_flex_map(
                    store, gamma_b, green_kw, green_scf, self.green0_tail, beta, adm.geom,
                    plan=adm.plan, cond_tol=self.longitudinal_bond_cond_tol,
                    workers=getattr(self, "fft_workers", 1), trace=self._traced,
                    chi0_out=chi0_out, chi_out=chi_out)
        except bond_channels.BondConditioningError as exc:
            exc.args = (str(exc) + FLEX._SO_BOND_COND_REMEDY,) + exc.args[1:]
            raise
        self._bond_last = res
        self._stoner_last = {"spinful": res.pole[0]}
        r6 = (self.nmat, self.lattice.nvol, nd, nd, nd, nd)
        return res.chi0_c0.reshape(r6), res.chi_c0.reshape(r6), res.sigma_fluct

    #: what a final susceptibility of the bond archive past the static RPA
    #: pole means (#270)
    _SO_ARCHIVE_POLE_CONSEQUENCE = (
        "The bond archive's chi_w is built on that susceptibility; it describes no physical "
        "state and is still written.")
    _SO_ARCHIVE_POLE_WHERE = ("FLEX longitudinal_bond_channels (spin-orbital, bond archive of "
                              "the final Green function)")

    def _so_bond_archive_pass(self, store, gamma_b, green_scf, beta):
        """The final susceptibility pass of the spin-orbital bond archive
        (#270): :func:`hwave.solver.flex_so_bond.so_bond_archive_pass` on
        the final Green function ``green_scf`` (its tail subtracted) with
        the admitting plan, then the static RPA pole check of its ``nu = 0``
        bubble (a WARNING past the pole, never a refusal). A refusal of the
        dressing guard gains the ``longitudinal_bond_cond_tol`` remedy and
        the note that the archive's pass refused. Returns the
        :class:`~hwave.solver.so_bond_archive.SOBondArchivePayload` (the
        detached slot, the vertex and the pole members).

        On the device ``gamma_b`` is the solve's
        :class:`~hwave.solver.flex_so_bond.SOBondDeviceContext`: the pass
        runs on its module and the payload comes to the host through
        :func:`hwave.solver.flex_so_bond.host_archive_payload` (phase
        ``archive_transfer``), which checks that every block the writer gets
        is a host complex128 C-contiguous array."""
        from hwave.solver import bond_channels, flex_so_bond, so_bond_archive
        adm = self._so_admission
        logger.info(so_bond_archive.T_PASS)
        ctx = gamma_b if isinstance(gamma_b, flex_so_bond.SOBondDeviceContext) else None
        try:
            if ctx is not None:
                res = flex_so_bond.so_bond_archive_pass(
                    store, ctx.gamma_b, green_scf, ctx.green0_tail, beta, adm.geom,
                    plan=adm.plan, cond_tol=self.longitudinal_bond_cond_tol, trace=self._traced,
                    xp=ctx.xp, gamma_b_host=ctx.gamma_b_host,
                    guard_method="auto" if self._so_backend.device_guard else "svd")
            else:
                res = flex_so_bond.so_bond_archive_pass(
                    store, gamma_b, green_scf, self.green0_tail, beta, adm.geom, plan=adm.plan,
                    cond_tol=self.longitudinal_bond_cond_tol, trace=self._traced)
        except bond_channels.BondConditioningError as exc:
            exc.args = ((str(exc) + FLEX._SO_BOND_COND_REMEDY
                         + so_bond_archive.T_PASS_REFUSAL_NOTE),) + exc.args[1:]
            raise
        if self.longitudinal_bond_cond_tol is not None:
            logger.info(so_bond_archive.T_PASS_GUARDS.format(
                cond=res.cond_min, tol=self.longitudinal_bond_cond_tol))
        report = bond_channels.check_rpa_pole(
            {"spinful": res.pole[0]}, where=FLEX._SO_ARCHIVE_POLE_WHERE,
            consequence=FLEX._SO_ARCHIVE_POLE_CONSEQUENCE, log=logger, info=True)
        if ctx is not None:
            with self._traced("archive_transfer"):
                return flex_so_bond.host_archive_payload(store.detach("chibar"),
                                                         ctx.gamma_b_host,
                                                         report.npz_members(), store=store)
        return so_bond_archive.SOBondArchivePayload(store.detach("chibar"), gamma_b,
                                                    report.npz_members())

    def _phase_b_publish_bond(self, green_info, store, xp):
        """The sixteen static ``longitudinal_bond_*`` keys of the LAST map
        (Phase A schema), ``longitudinal_bond_source`` and, with
        ``longitudinal_bond_output_full``, the detached dynamic channels.
        ``xp`` is the array module the bond map dressed on (``dev.xp`` of
        the caller, the same module :func:`bond_channels.dress_batch`
        resolved ``"auto"`` against for this map, issue #197)."""
        from hwave.solver import bond_channels as _bc
        res = self._bond_last
        if res.cond_bracket_s is not None or res.cond_bracket_c is not None:
            # _bond_guard_exact_for_map forces the exact guard on every map
            # that can be the last one (issue #276)
            raise RuntimeError("internal error: the last bond map's conditioning minimum "
                               "was not computed exactly")
        topo = self._bond_topo
        nvol, norb = self.lattice.nvol, self.norb
        nd = norb * norb
        delta_r = np.asarray(topo.delta_r, dtype=np.int64)
        xp_name = getattr(self, "_bond_xp_name", "numpy")
        # the recorded guard method must come from the same resolver
        # dress_batch used, dtype and all (issue #197 review): the store's
        # chibar slot is always allocated complex128 (BondBlockStore.__init__),
        # so a zero-copy one-row peek is enough to name that dtype without a
        # device transfer
        guard_method = _bc._resolve_guard_method(
            "auto", xp, store.get_freq_batch("chibar", 0, 1).dtype)
        out = {
            "longitudinal_bond_chi_s": res.static_s,
            "longitudinal_bond_chi_c": res.static_c,
            "longitudinal_bond_chiq_s_static": np.ascontiguousarray(
                res.static_s[:, :nd, :nd]).reshape(nvol, norb, norb, norb, norb),
            "longitudinal_bond_chiq_c_static": np.ascontiguousarray(
                res.static_c[:, :nd, :nd]).reshape(nvol, norb, norb, norb, norb),
            "longitudinal_bond_delta_r": delta_r,
            "longitudinal_bond_reverse": np.asarray(topo.reverse, dtype=np.int64),
            "longitudinal_bond_index_order": np.str_("I = m*norb**2 + l1*norb + l2"),
            "longitudinal_bond_spatial_shape": np.array(self.lattice.shape, dtype=np.int64),
            "longitudinal_bond_q_convention":
                np.str_("q = 2*pi*(n_x/N_x, n_y/N_y, n_z/N_z), C-order flattened"),
            "longitudinal_bond_spin_mode": np.str_(self.spin_mode),
            "longitudinal_bond_normalization": np.str_("chi_bar = -(T/N) sum_k G G, per site"),
            "longitudinal_bond_types": np.asarray(self._bond_types),
            "longitudinal_bond_max_shells": np.int64(
                -1 if self.longitudinal_bond_max_shells is None
                else int(self.longitudinal_bond_max_shells)),
            "longitudinal_bond_cond_min_s": np.float64(res.cond_min_s),
            "longitudinal_bond_cond_min_c": np.float64(res.cond_min_c),
            # 2: channel m carries the rows declared at -delta_r[m], the bond
            # of their Transfer rows (issue #232)
            "longitudinal_bond_schema": np.int64(2),
            "longitudinal_bond_source": np.str_("last_map"),
            "longitudinal_bond_guard_freqs": np.str_(self.longitudinal_bond_guard_freqs),
            "longitudinal_bond_cond_tol": np.float64(self.longitudinal_bond_cond_tol),
            "longitudinal_bond_device": np.str_(xp_name),
            "longitudinal_bond_nb": np.int64(self._bond_nb),
            "longitudinal_bond_guard_method": np.str_(guard_method),
            "longitudinal_bond_guard_exact_blocks_total": np.int64(self._bond_guard_exact_total),
            "longitudinal_bond_guard_exact_blocks_max": np.int64(self._bond_guard_exact_max),
            "longitudinal_bond_guard_blocks_per_iteration": np.int64(self._bond_guard_blocks),
        }
        pole = getattr(self, "_bond_pole", None)
        if pole is not None:
            # issue #345: only past the static RPA pole, so a stable run's
            # outputs are unchanged
            out.update(pole.npz_members("longitudinal_bond_"))
        if self.longitudinal_bond_half_grid:
            # provenance (issue #223): cond_min and the guard statistics above
            # cover the solved non-negative frequencies only. Added only on a
            # half-grid run, so a full-grid run's outputs are unchanged.
            out["longitudinal_bond_half_grid"] = np.bool_(True)
        if self.longitudinal_bond_output_full:
            # a device store's members come to the host here, once (issue
            # #275; the identity for a host store)
            if getattr(store, "half_grid", False):
                # the archive keeps the full grid: each dynamic channel is
                # expanded on its own and its half-grid slot released before
                # the next one is expanded, so at most one half and two full
                # members are resident at a time
                from hwave.solver import half_grid as _hg
                for name in ("chi_s_w", "chi_c_w"):
                    half = _bk.to_host(store.detach(name))
                    out["longitudinal_bond_" + name] = _hg.expand(half, self.nmat)
                    del half
            else:
                out["longitudinal_bond_chi_s_w"] = _bk.to_host(store.detach("chi_s_w"))
                out["longitudinal_bond_chi_c_w"] = _bk.to_host(store.detach("chi_c_w"))
            out["longitudinal_bond_S"] = np.array(self._bond_S, copy=True)
            out["longitudinal_bond_C"] = np.array(self._bond_C, copy=True)
        green_info.update(out)
        logger.info(
            "longitudinal_bond_channels (FLEX): chi0q/chiq_s/chiq_c are the channel-0 "
            "collapses of the last map; the bond-resolved static objects are the "
            "longitudinal_bond_* keys (B = %d channels %s, ND = %d; cond_min spin %.3e, "
            "charge %.3e).", int(delta_r.shape[0]),
            [tuple(int(x) for x in r) for r in delta_r], int(res.static_s.shape[1]),
            res.cond_min_s, res.cond_min_c)

    def _ir_setup(self, beta):
        """Build the fermionic/bosonic IR axes once per solve."""
        if self._ir_axF is not None:
            return
        from hwave.solver.ir_axis import IRAxis, auto_wmax
        from hwave.solver.eliashberg.band import _determine_mu
        wmax = self.ir_wmax
        if wmax is None:
            ew = _bk.to_host(self.H0_eigenvalue)
            u = float(np.abs(_bk.to_host(
                self.ham_info.ham_inter_q)).max())
            # mu-aware spectral half-range (issue #184): the SAME estimator the
            # dynamic Eliashberg solver uses, so a FLEX -> Eliashberg pair lands
            # on a matching basis. mu is not yet resolved at _ir_setup (solve()
            # sets self.mu later), so resolve it here exactly as FLEX's own mu
            # search does: a fixed configured mu when calc_mu is off, else the
            # mu that reproduces FLEX's target electron count on H0. The counter
            # is the plain sum over ALL H0 eigenvalues equal to Ncond_target
            # (Ncond halved for spin-free, as _find_mu does) -- reproduced by
            # _determine_mu on the flattened spectrum with a per-entry target.
            if self.calc_mu:
                Ncond_target = (self.Ncond / 2 if self.spin_mode == "spin-free"
                                else self.Ncond)
                filling = float(Ncond_target) / float(ew.size)
                mu = _determine_mu(
                    np.asarray(ew).reshape(-1, 1, 1, 1), beta, filling, 1)
            else:
                mu = float(self.mu_value)
            wmax = auto_wmax(ew, mu, u, param_hint="[mode.param] ir_wmax")
            logger.info("IR: auto ir_wmax = %.6g (override with "
                        "[mode.param] ir_wmax)", wmax)
        wmax = float(wmax)
        self._ir_axF = IRAxis(beta=beta, wmax=wmax, eps=self.ir_tol,
                              statistics="F")
        self._ir_axB = IRAxis(beta=beta, wmax=wmax, eps=self.ir_tol,
                              statistics="B")
        logger.info("IR: Lambda=%.3g eps=%.1e -> L_F=%d (nodes %d), "
                    "L_B=%d (nodes %d)", beta * wmax, self.ir_tol,
                    self._ir_axF.L, self._ir_axF.n_freq,
                    self._ir_axB.L, self._ir_axB.n_freq)
        if self.write_densified:
            # the outputs go to the Nmat grid after the loop: a grid that is
            # refused must be refused now (the matrices are cached)
            self._ir_axF.uniform_matrices(self.nmat)
            self._ir_axB.uniform_matrices(self.nmat)
        if self.coeff_tail != 0.0:
            logger.info("IR: coeff_tail is not used on the IR path (the "
                        "fermionic basis carries the 1/(i w) tail exactly); "
                        "the option is ignored.")

    def _freq_omegas(self, beta, xp):
        """Matsubara frequencies of the working axis (uniform or IR nodes)."""
        if self._ir_axF is not None:
            return xp.asarray(self._ir_axF.freq_n) * (np.pi / beta)
        nmat = self.nmat
        return (xp.arange(nmat) * 2 + 1 - nmat) * np.pi / beta

    @do_profile
    def _calc_green_ir(self, beta, mu):
        """Bare Green's function on the fermionic IR nodes (no tail terms:
        the basis represents the 1/(i w) asymptotics within ir_tol)."""
        ew = self.H0_eigenvalue
        ev = self.H0_eigenvector
        xp = _bk.array_module_of(ew)
        iomega = xp.asarray(self._ir_axF.freq_n) * (np.pi / beta)
        wn = 1j * iomega[np.newaxis, :, np.newaxis, np.newaxis]
        ek = (ew - mu)[:, np.newaxis, :, :]
        g = 1.0 / (wn - ek)
        ev_conj_t = xp.conj(ev).swapaxes(-2, -1)
        Vg = ev[:, np.newaxis, :, :, :] * g[:, :, :, np.newaxis, :]
        green = Vg @ ev_conj_t[:, np.newaxis, :, :, :]
        return green, None

    @do_profile
    def _calc_chi0q_ir(self, green_kw, beta):
        r"""chi0 on the bosonic IR nodes, computed natively from G on the
        fermionic nodes (reduced scheme).

        Validates the ``enable_reduced`` requirement (the user-facing
        diagnostic below is kept even though the kernel has no reduced-only
        restriction of its own), then delegates to ``bubble.ir_bubble``.
        """
        if not self.enable_reduced:
            raise ValueError(
                "matsubara_basis='ir' chi0 supports the reduced scheme only")
        nx, ny, nz = self.lattice.shape
        workers = getattr(self, "fft_workers", 1)
        return bubble.ir_bubble(
            green_kw, self._ir_axF, self._ir_axB,
            spatial_shape=(nx, ny, nz), scheme="reduced", workers=workers)

    @do_profile
    def _calc_chi0q_general_ir(self, green_kw, beta, pairs=None):
        # General (full-vertex/MYO) counterpart of `_calc_chi0q_ir`; called
        # only on the general path (mirrors that method's `enable_reduced`
        # guard, which is why this one has no analogous check).
        r"""chi0 (full rank-6 orbital bubble) on the bosonic IR nodes, general
        (MYO) scheme.

        Delegates to ``bubble.ir_bubble`` (no ``enable_reduced`` guard, as
        with the legacy body -- this method is only called on the general
        path).
        """
        nx, ny, nz = self.lattice.shape
        workers = getattr(self, "fft_workers", 1)
        if pairs is not None:
            # the pairs x pairs block only (the same-site pair space, #394)
            return bubble.ir_bubble(
                green_kw, self._ir_axF, self._ir_axB,
                spatial_shape=(nx, ny, nz), scheme="general", workers=workers,
                pairs=pairs)
        return bubble.ir_bubble(
            green_kw, self._ir_axF, self._ir_axB,
            spatial_shape=(nx, ny, nz), scheme="general", workers=workers)

    @do_profile
    def _calc_self_energy_ir(self, green_kw, v_eff, beta):
        """Sigma on the fermionic IR nodes: V (bosonic nodes) and G
        (fermionic nodes) are both evaluated on the FERMIONIC tau nodes
        (the product V*G is anti-periodic), multiplied there, and fitted
        back. Physical transforms -> no explicit 1/beta (pinned by
        test_sigma_gate_one_iteration)."""
        axF, axB = self._ir_axF, self._ir_axB
        nx, ny, nz = self.lattice.shape
        nvol = self.lattice.nvol
        nblock = green_kw.shape[0]
        nd_block = green_kw.shape[-1]
        nd_v = v_eff.shape[-1]
        xp = _bk.array_module_of(green_kw)
        workers = getattr(self, "fft_workers", 1)
        ntF = axF.n_tau

        # G -> (r, tau_F)
        g = xp.moveaxis(
            green_kw.reshape(nblock, axF.n_freq, nvol * nd_block ** 2),
            1, -1)
        g_tau = xp.moveaxis(axF.freq_to_tau(g), -1, 1).reshape(
            nblock, ntF, nx, ny, nz, nd_block ** 2)
        green_rt = _bk.spatial_ifftn(g_tau, axes=(2, 3, 4), workers=workers
                                     ).reshape(nblock, ntF, nvol,
                                               nd_block, nd_block)

        # V_eff -> (r, tau_F) via the bosonic basis evaluated on tau_F
        v = xp.moveaxis(
            v_eff.reshape(axB.n_freq, nvol * nd_v * nd_v), 0, -1)
        v_tau = xp.moveaxis(
            axB.freq_to_tau_points(v, axF.tau), -1, 0).reshape(
            ntF, nx, ny, nz, nd_v * nd_v)
        v_rt = _bk.spatial_ifftn(v_tau, axes=(1, 2, 3), workers=workers
                                 ).reshape(ntF, nvol, nd_v, nd_v)

        # Sigma(r,tau) = V(r,tau) * G(r,tau), spin-slot sliced as uniform
        if nd_block != nd_v:
            norb = self.norb
            sigma_rt = xp.zeros((nblock, ntF, nvol, nd_block, nd_block),
                                dtype=np.complex128)
            for gblk in range(nblock):
                s = gblk if nblock == self.ns else 0
                sl = slice(s * norb, (s + 1) * norb)
                sigma_rt[gblk] = v_rt[:, :, sl, sl] * green_rt[gblk]
        else:
            sigma_rt = v_rt[np.newaxis] * green_rt

        nd_sig = sigma_rt.shape[-1]
        sigma_kt = _bk.spatial_fftn(
            sigma_rt.reshape(nblock, ntF, nx, ny, nz, nd_sig ** 2),
            axes=(2, 3, 4), workers=workers)
        sigma_kw = axF.tau_to_freq(xp.moveaxis(
            sigma_kt.reshape(nblock, ntF, nvol * nd_sig ** 2), 1, -1))
        return xp.moveaxis(sigma_kw, -1, 1).reshape(
            nblock, axF.n_freq, nvol, nd_sig, nd_sig)

    @do_profile
    def _calc_self_energy_general_ir(self, green_kw, v_eff, beta):
        r"""Sigma on the fermionic IR nodes, general (MYO) scheme: the IR-node
        transport of `_calc_self_energy_ir` with the rank-4 orbital contraction
        `_sigma_orbital_contract` of `_calc_self_energy_general` (Hadamard ->
        orbital sum). Pure-orbital (nd_block == nd_v == norb), no spin slice.
        Physical transforms -> no explicit 1/beta.
        """
        axF, axB = self._ir_axF, self._ir_axB
        nx, ny, nz = self.lattice.shape
        nvol = self.lattice.nvol
        nblock = green_kw.shape[0]
        norb = green_kw.shape[-1]
        ndx = v_eff.shape[-1]           # norb ** 2
        xp = _bk.array_module_of(green_kw)
        workers = getattr(self, "fft_workers", 1)
        ntF = axF.n_tau

        # G -> (r, tau_F)
        g = xp.moveaxis(
            green_kw.reshape(nblock, axF.n_freq, nvol * norb * norb), 1, -1)
        g_tau = xp.moveaxis(axF.freq_to_tau(g), -1, 1).reshape(
            nblock, ntF, nx, ny, nz, norb * norb)
        green_rt = _bk.spatial_ifftn(g_tau, axes=(2, 3, 4), workers=workers
                                     ).reshape(nblock, ntF, nvol, norb, norb)

        # V_eff -> (r, tau_F) via the bosonic basis evaluated on tau_F
        v = xp.moveaxis(v_eff.reshape(axB.n_freq, nvol * ndx * ndx), 0, -1)
        v_tau = xp.moveaxis(
            axB.freq_to_tau_points(v, axF.tau), -1, 0).reshape(
            ntF, nx, ny, nz, ndx * ndx)
        v_rt = _bk.spatial_ifftn(v_tau, axes=(1, 2, 3), workers=workers
                                 ).reshape(ntF, nvol, ndx, ndx)

        # Sigma(r,tau) = rank-4 orbital contraction (general)
        sigma_rt = self._sigma_orbital_contract(v_rt, green_rt)

        sigma_kt = _bk.spatial_fftn(
            sigma_rt.reshape(nblock, ntF, nx, ny, nz, norb * norb),
            axes=(2, 3, 4), workers=workers)
        sigma_kw = axF.tau_to_freq(xp.moveaxis(
            sigma_kt.reshape(nblock, ntF, nvol * norb * norb), 1, -1))
        return xp.moveaxis(sigma_kw, -1, 1).reshape(
            nblock, axF.n_freq, nvol, norb, norb)

    def _number_from_eigs_ir(self, lam, mu):
        """N(mu) (and dN/dmu) on the IR path: the k-summed trace of G at the
        fermionic nodes has closed form through the eigenvalues lam of M,
        and the particle number is the beta^- evaluation of its fermionic
        fit (n_total = -Re Tr G(beta^-)); the derivative passes through the
        same LINEAR fit (d/dmu of 1/(lam+mu) per node)."""
        axF = self._ir_axF
        denom = lam + mu
        g = _bk.to_host((1.0 / denom).sum(axis=(0, 2, 3)))
        dg = _bk.to_host((-1.0 / denom ** 2).sum(axis=(0, 2, 3)))
        n = -float(np.real(axF.fit_from_freq(g) @ axF.u_beta_minus))
        dn = -float(np.real(axF.fit_from_freq(dg) @ axF.u_beta_minus))
        return n, dn

    def _number_from_eigs_ir_ref(self, lam, ew, mu, beta):
        """N(mu) and dN/dmu on the IR path with the analytic reference
        ``ew`` (the Hartree-Fock FLEX: the eigenvalues of Heff = H0 +
        sigma_static), the particle number of
        :func:`hwave.solver.hartree_fock.equal_time_density_ir`::

            N(mu) = sum_j f(e_j - mu)
                    - [ sum_k Tr G(k, tau) - Tr G_ref(k, tau) ]_{tau = beta^-}
            Tr G = sum_j 1/(lam_j + mu),  Tr G_ref = sum_j 1/(i w + mu - e_j)

        with the difference fitted on the fermionic nodes. The density
        routine fits the same difference element by element; the fit is
        linear, so its traced density and this number are one evaluator
        (equal to round-off), which the fixed-filling check of the loop
        relies on. The derivative passes through the same fit."""
        axF = self._ir_axF
        T = 1.0 / beta
        xp = _bk.array_module_of(lam)
        iomega = xp.asarray(axF.freq_n) * (np.pi / beta)
        f = _masked_fermi(T, mu, ew)
        denomG = lam + mu                                        # (nb, nw, nvol, nd)
        denomR = ((1j * iomega)[np.newaxis, :, np.newaxis, np.newaxis]
                  + (mu - ew)[:, np.newaxis, :, :])
        d = _bk.to_host((1.0 / denomG - 1.0 / denomR).sum(axis=(0, 2, 3)))
        dd = _bk.to_host((-1.0 / denomG ** 2 + 1.0 / denomR ** 2).sum(axis=(0, 2, 3)))
        n = float(_bk.to_host(f.sum())) - float(np.real(axF.fit_from_freq(d) @ axF.u_beta_minus))
        dref = float(_bk.to_host(((1.0 / T) * f * (1.0 - f)).sum()))
        dn = dref - float(np.real(axF.fit_from_freq(dd) @ axF.u_beta_minus))
        return n, dn

    @do_profile
    def _ir_densify(self, arr, ax, freq_axis):
        """Evaluate a node-resolved array back onto the run's uniform grid
        (output compatibility; the frequency axis is ``freq_axis``).

        The uniform-grid OUTPUT is Nmat/L times larger than the node array
        (GB-scale at production sizes), so only the small coefficient array
        crosses the device boundary; the expansion runs as one host GEMM per
        leading index, written straight into the preallocated output buffer,
        so peak extra memory beyond that buffer is the coefficient array
        (design R-4: memory-aware densification)."""
        xp = _bk.array_module_of(arr)
        a = xp.ascontiguousarray(xp.moveaxis(arr, freq_axis, -1))
        coeffs = _bk.to_host(ax.fit_from_freq(a))       # (..., L): small
        _, ev = ax.uniform_matrices(self.nmat)          # (L, nmat)
        evT = np.ascontiguousarray(ev.T)                # (nmat, L)
        out = np.empty(arr.shape[:freq_axis] + (self.nmat,)
                       + arr.shape[freq_axis + 1:], dtype=np.complex128)
        # Write DIRECTLY in the output layout: for each leading index before
        # the frequency axis, out[idx] viewed as (nmat, trailing) is a
        # contiguous matrix filled by one GEMM (the transposed coefficient
        # operand is handled natively by BLAS) -- no GB-scale axis-move copy.
        lead_shape = arr.shape[:freq_axis]
        c = coeffs.reshape(lead_shape + (-1, ax.L))     # (lead..., trail, L)
        for idx in np.ndindex(lead_shape):
            np.matmul(evT, c[idx].T, out=out[idx].reshape(self.nmat, -1))
        return out

    def _ir_densify_chi(self, chi_nodes, ax):
        """:meth:`_ir_densify` for a ``(n_freq_B, nvol, nd, nd)``
        susceptibility, keeping an exactly spin-redundant input exactly
        spin-redundant.

        On the reduced path of a spin-free run the ``(nd, nd)`` matrices
        carry one ``(norb, norb)`` block on both spin diagonals and exact
        zeros off them: the inflation writes the same array into both
        blocks (:meth:`_inflate_chi0q_and_ham`) and the spin-block-diagonal
        channel vertices keep it so through the RPA solve. The consumers
        rely on that -- ``hwave_sc`` embeds the up block alone and checks
        that what it discards is redundant to the bit
        (``eliashberg.config._check_spin_block_discarded``).

        The densifying GEMM does not promise it: the two blocks are
        different columns of one ``(nmat, L) @ (L, nvol*nd*nd)`` product,
        and a BLAS may round different columns differently (measured:
        numpy 2.2.6 + OpenBLAS on the Linux CI runners left the blocks
        1.7e-18 apart; numpy 1.26 + OpenBLAS and numpy 2 + Accelerate kept
        them identical). So, when the NODE values are exactly redundant,
        the densified down block is set to the densified up block and the
        cross blocks to zero. The up block is untouched (byte-identical to
        a plain :meth:`_ir_densify`), the down block moves by at most the
        BLAS's last-bit disagreement, and an input that is not redundant at
        the nodes -- spin-diag, spinful, the general scheme, or any genuine
        asymmetry -- is densified exactly as before.
        """
        dense = self._ir_densify(chi_nodes, ax, 0)
        if self.spin_mode != "spin-free" or self._flex_general:
            return dense
        norb, nd = self.norb, self.nd
        if (chi_nodes.ndim != 4 or chi_nodes.shape[-1] != nd
                or chi_nodes.shape[-2] != nd or nd != self.ns * norb):
            return dense
        xp = _bk.array_module_of(chi_nodes)
        up = chi_nodes[..., :norb, :norb]
        down = chi_nodes[..., norb:, norb:]
        if not bool(xp.array_equal(up, down)):
            return dense
        if bool(xp.any(chi_nodes[..., :norb, norb:])) or \
                bool(xp.any(chi_nodes[..., norb:, :norb])):
            return dense
        dense[..., norb:, norb:] = dense[..., :norb, :norb]
        dense[..., :norb, norb:] = 0.0
        dense[..., norb:, :norb] = 0.0
        return dense

    def _ir_coeff_decay_check(self, sigma, label="sigma"):
        """Always-on layer-1 diagnostic (design Sec. 5): warn when the tail
        of the fitted coefficients stops decaying (out-of-basis content)."""
        axF = self._ir_axF
        c = _bk.to_host(axF.fit_from_freq(
            np.moveaxis(_bk.to_host(sigma), 1, -1)))
        mag = np.abs(c).max(axis=tuple(range(c.ndim - 1)))
        tail = float(mag[-max(1, axF.L // 10):].max())
        peak = float(mag.max()) or 1.0
        if tail > 10.0 * axF.eps * peak:
            logger.warning(
                "IR coefficient tail of %s is not decaying (ratio %.2e > "
                "10*ir_tol): the object exceeds the basis bandwidth -- "
                "raise [mode.param] ir_wmax or tighten [mode.param] ir_tol.",
                label, tail / peak)

    def _ir_sigma_init(self, seed):
        """Uniform-grid sigma_init -> fermionic nodes (uniform -> IR
        migration). The fit residual over the full uniform grid is checked
        against 100*ir_tol (relative); above it, behavior follows
        [mode.param] sigma_init_on_error ('warn' default / 'abort' /
        'zero'). Returns None to request the zero start."""
        axF = self._ir_axF
        a = np.moveaxis(seed, 1, -1)
        coeffs = axF.fit_from_uniform(a, self.nmat)
        resid = float(np.abs(axF.eval_to_uniform(coeffs, self.nmat)
                             - a).max())
        scale = float(np.abs(a).max()) or 1.0
        rel = resid / scale
        logger.info("IR sigma_init fit: max uniform residual %.3e (rel "
                    "%.3e)", resid, rel)
        if not self._sigma_seed_residual_ok(rel):
            return None
        return np.ascontiguousarray(
            np.moveaxis(axF.eval_to_freq(coeffs), -1, 1))

    def _sigma_seed_residual_ok(self, rel):
        """Shared sigma_init residual policy: True = use the fitted seed,
        False = fall back to the zero start; 'abort' raises."""
        if rel <= 100.0 * self._ir_axF.eps:
            return True
        msg = ("sigma_init IR fit residual (rel {:.3e}) exceeds "
               "100*ir_tol; the seed may exceed the basis "
               "bandwidth.".format(rel))
        if self.sigma_init_on_error == "abort":
            raise ValueError(
                msg + " Raise [mode.param] ir_wmax, or set [mode.param] "
                "sigma_init_on_error='warn'/'zero'.")
        if self.sigma_init_on_error == "zero":
            logger.warning(
                "%s Falling back to the zero start "
                "(sigma_init_on_error='zero').", msg)
            return False
        logger.warning(
            "%s Using the fitted seed anyway "
            "(sigma_init_on_error='warn').", msg)
        return True

    def _ir_sigma_init_native(self, seed, meta, beta):
        """IR-native sigma_init -> this run's fermionic nodes (Stage 3,
        design Sec. 4.2). Cross-temperature seeding is DELIBERATE (sweep
        chains): the file's integer node indices are interpreted on the
        run's beta (index-matched rescaling, mirroring the uniform warm
        start), logged when the betas differ. Returns None to request the
        zero start (residual policy)."""
        axF = self._ir_axF
        file_beta = float(meta["beta"])
        if not np.isclose(file_beta, beta, rtol=1e-9, atol=1e-9 * beta):
            logger.info(
                "sigma_init: seed ir_beta %.12g differs from this run's "
                "beta %.12g (temperature-sweep warm start); node values "
                "are consumed index-matched on the run's frequencies.",
                file_beta, beta)
        freq_n = np.asarray(meta["freq_n"], dtype=np.int64)
        if np.array_equal(freq_n, axF.freq_n):
            return np.ascontiguousarray(seed)      # already run-node values
        # Fit in the WRITER's basis (reconstructed from the stored params)
        # at its own nodes, then evaluate at THIS run's node indices. A fit
        # onto the run basis would be underdetermined for every
        # high-T -> low-T sweep step (the run L grows with beta while the
        # file only carries its own ~L_file nodes); the writer-basis fit is
        # determined by construction and realizes the index-matched
        # semantics literally (the seed as a function of n, evaluated at
        # the new n's).
        from hwave.solver.ir_axis import IRAxis
        ax_file = IRAxis(beta=file_beta, wmax=meta["wmax"], eps=meta["tol"],
                         statistics="F")
        a = np.moveaxis(seed, 1, -1)
        coeffs = ax_file.fit_from_freq_points(a, freq_n)
        resid = float(np.abs(
            ax_file.eval_to_freq_points(coeffs, freq_n) - a).max())
        scale = float(np.abs(a).max()) or 1.0
        rel = resid / scale
        logger.info("IR-native sigma_init fit (writer basis): max residual "
                    "at file nodes %.3e (rel %.3e)", resid, rel)
        if not self._sigma_seed_residual_ok(rel):
            return None
        out = ax_file.eval_to_freq_points(coeffs, axF.freq_n)
        return np.ascontiguousarray(np.moveaxis(out, -1, 1))

    def _ir_native_total_seed(self, sigma_init, env, meta, beta):
        """The seed of a FLEX run without ``flex_hartree_fock`` from an
        IR-native ``sigma_init`` (its total self-energy). On the writer's
        nodes the total passes through. On other nodes, a split archive (a
        Hartree-Fock FLEX run, #400) has only its ``sigma_fluct`` refitted
        and its frequency-independent ``sigma_static`` added back, as the
        Hartree-Fock FLEX restart does: the IR basis does not contain a
        constant, and a fit of the total would interpolate it exactly on the
        writer's nodes and miss it on the new ones. Returns None to request
        the zero start (residual policy)."""
        if (env is None or getattr(env, "marker", None) != "split"
                or np.array_equal(np.asarray(meta["freq_n"], dtype=np.int64),
                                  self._ir_axF.freq_n)):
            return self._ir_sigma_init_native(
                np.array(sigma_init, dtype=np.complex128, copy=True), meta, beta)
        from hwave.solver import flex_hf
        static, fluct = flex_hf.validate_split_seed(env, tuple(np.shape(sigma_init)))
        return self._ir_split_total(static, self._ir_sigma_init_native(fluct, meta, beta))

    def _ir_uniform_total_seed(self, sigma_init, env):
        """The seed of a FLEX run without ``flex_hartree_fock`` on the IR
        basis from a uniform-grid ``sigma_init``. A total archive is fitted
        from the uniform grid (:meth:`_ir_sigma_init`); a split archive has
        only its ``sigma_fluct`` fitted and its frequency-independent
        ``sigma_static`` added back (#400): the IR basis does not contain a
        constant. Returns None to request the zero start (residual policy)."""
        if env is None or getattr(env, "marker", None) != "split":
            return self._ir_sigma_init(np.array(sigma_init, dtype=np.complex128, copy=True))
        from hwave.solver import flex_hf
        static, fluct = flex_hf.validate_split_seed(env, tuple(np.shape(sigma_init)))
        return self._ir_split_total(static, self._ir_sigma_init(fluct))

    #: the warning of a split seed whose fluctuation fit is refused under
    #: sigma_init_on_error = "zero"
    _SPLIT_SEED_ZERO_FLUCT = ("sigma_init: the fluctuation part starts from zero on the IR "
                              "nodes; the static part (sigma_static) of the split seed is kept")

    def _ir_split_total(self, static, fluct):
        """``sigma_static + sigma_fluct`` on this run's nodes; ``fluct`` None
        (its fit refused under ``sigma_init_on_error = "zero"``) keeps
        ``sigma_static`` on every node, as the Hartree-Fock FLEX does."""
        if fluct is None:
            fluct = self._ir_node_zeros(static.shape[:1] + static.shape[2:], zero_policy=True)
        return np.ascontiguousarray(static + fluct)

    def _ir_node_zeros(self, shape, zero_policy=False):
        """A zero self-energy ``(nb, n_nodes, nvol, n, n)`` on this run's
        fermionic IR nodes, from ``shape = (nb, nvol, n, n)``. With
        ``zero_policy`` it is the fallback of a split seed whose fluctuation
        fit was refused under ``sigma_init_on_error = "zero"``, which is
        logged (the static part of the seed is kept by the caller)."""
        if zero_policy:
            logger.warning(self._SPLIT_SEED_ZERO_FLUCT)
        nb, rest = int(shape[0]), tuple(int(x) for x in shape[1:])
        return np.zeros((nb, self._ir_axF.n_freq) + rest, dtype=np.complex128)

    @do_profile
    def _calc_dressed_green(self, beta, mu, sigma):
        """Compute dressed Green's function G(k, iwn) = [G0^{-1} - Sigma]^{-1}.

        Parameters
        ----------
        beta : float
            Inverse temperature.
        mu : float
            Chemical potential.
        sigma : ndarray
            Self-energy, shape (nblock, nmat, nvol, nd, nd).

        Returns
        -------
        ndarray
            Dressed Green's function, shape (nblock, nmat, nvol, nd, nd).
        """
        logger.debug(">>> FLEX._calc_dressed_green")

        ew = self.H0_eigenvalue
        ev = self.H0_eigenvector
        xp = _bk.array_module_of(sigma)

        nblock, nvol, nd = ew.shape

        # Matsubara frequencies of the working axis (uniform or IR nodes)
        iomega = self._freq_omegas(beta, xp)

        # the stacked (nd x nd) products and inversions below run with one
        # BLAS thread on the host (about 3x faster than a 10-thread OpenBLAS
        # at nvol 1024, Nmat 256, nd 4; issue #391)
        with _small_matrix_blas(xp):
            # Reconstruct H0 in orbital basis from eigendecomposition
            # H0 = ev @ diag(ew) @ ev†, using matmul for BLAS efficiency
            H0_k = xp.matmul(ev * ew[:, :, np.newaxis, :], xp.conj(ev).swapaxes(-2, -1))

            # G^{-1}(k, iwn) = (iwn + mu) * I - H0(k) - Sigma(k, iwn)
            eye = xp.eye(nd, dtype=np.complex128)

            # Vectorized construction of G^{-1} for all frequencies
            # iomega shape: (nmat,) -> broadcast to (1, nmat, 1, 1, 1)
            iw = 1j * iomega[np.newaxis, :, np.newaxis, np.newaxis, np.newaxis]
            # H0_k shape: (nblock, nvol, nd, nd) -> (nblock, 1, nvol, nd, nd)
            H0_exp = H0_k[:, np.newaxis, :, :, :]

            green_inv = (iw + mu) * eye - H0_exp - sigma

            # G(k, iwn) = [G^{-1}]^{-1}
            adm = self._so_admission
            if adm is not None and adm.sector_dyson:
                # the spin-orbital bond FLEX on an S_z-conserving input (#270):
                # the two S_z sectors are inverted separately, so G has exact
                # zeros between them (the S_z-packed store refuses anything else)
                green = self._so_sector_inverse(green_inv)
            else:
                green = xp.linalg.inv(green_inv)

        return green

    def _so_sector_inverse(self, green_inv):
        """:func:`hwave.solver.so_bond.inverse_per_sector` of ``green_inv``
        (spin-block modes, ``norb`` physical orbitals), on the array module
        of ``green_inv``. An S_z-off-sector entry is an internal
        inconsistency on an admitted S_z-conserving run (``ValueError``
        naming ``_so_dyson_where`` and the leak)."""
        from hwave.solver import so_bond
        n = self.norb
        xp = _bk.array_module_of(green_inv)
        A = np.asarray(green_inv) if xp is np else green_inv
        # explicit device -> host scalar copies (identity on numpy)
        off = max(float(_bk.to_host(xp.max(xp.abs(A[..., :n, n:])))),
                  float(_bk.to_host(xp.max(xp.abs(A[..., n:, :n])))))
        if off != 0.0:
            raise ValueError(
                "spin-orbital bond FLEX: the Green function inverse has an S_z-off-sector entry "
                "at {} (leak {:.3e}) although the input conserves S_z; this is an internal "
                "inconsistency, please report it".format(
                    self._so_dyson_where, off / float(_bk.to_host(xp.max(xp.abs(A))))))
        return so_bond.inverse_per_sector(A, n)

    @do_profile
    def _calc_number_dressed(self, sigma, mu, beta):
        """Particle number carried by the dressed Green's function at ``mu``.

        The self-energy shifts and renormalizes the dressed G, so the actual
        electron count differs from the non-interacting Fermi count.  The count
        is evaluated with the standard tail-subtracted Matsubara sum: the
        non-interacting reference is summed analytically (Fermi function) and
        only the small, absolutely-convergent difference ``G - G0`` is summed
        over the finite Matsubara grid::

            N(mu) = sum_{block,k,a} f(eps_a(k) - mu)
                    + (1/beta) sum_{k,n} Tr[ G(k,iwn) - G0(k,iwn) ]

        Here ``G0(k,iwn) = [(iwn+mu)I - H0(k)]^{-1}`` (same mu), whose analytic
        occupation is exactly the Fermi term, and ``G - G0 = G0 Sigma G`` decays
        as ``1/(iwn)^2`` so the residual sum needs no e^{iwn 0+} convergence
        factor and is real.  At ``Sigma = 0`` the residual vanishes and ``N``
        reduces exactly to the ``_find_mu`` Fermi count.

        The total is compared against the SAME target convention as
        :meth:`RPA._find_mu`: the sum runs over all spin blocks, so for
        spin-free (one block) it is the one-spin count (target ``Ncond/2``).

        Parameters
        ----------
        sigma : ndarray
            Self-energy, shape (nblock, nmat, nvol, nd_block, nd_block).
        mu : float
            Trial chemical potential.
        beta : float
            Inverse temperature.

        Returns
        -------
        float
            Particle number N(mu).
        """
        nmat = self.nmat
        ew = self.H0_eigenvalue                       # (nblock, nvol, nd_block)
        xp = _bk.array_module_of(sigma)

        # analytic non-interacting reference (Fermi function)
        n_ref = _masked_fermi(1.0 / beta, mu, ew).sum()

        # dressed correction Tr[G - G0], summed over the finite Matsubara grid
        green = self._calc_dressed_green(beta, mu, sigma)
        iomega = (xp.arange(nmat) * 2 + 1 - nmat) * np.pi / beta
        trG = xp.einsum('bnkaa->bnk', green)          # (nblock, nmat, nvol)
        trG0 = (1.0 / ((1j * iomega)[np.newaxis, :, np.newaxis, np.newaxis]
                       + (mu - ew)[:, np.newaxis, :, :])).sum(axis=-1)
        corr = (trG - trG0).sum() / beta

        return float(n_ref + corr.real)

    @do_profile
    def _calc_occupation_dressed(self, green_kw, mu, beta):
        r"""k-summed occupation per (spin block, orbital) from the dressed G.

        The per-orbital analogue of :meth:`_calc_number_dressed`: the same
        tail-subtracted Matsubara sum, resolved on each orbital ``a`` instead of
        traced.  The non-interacting reference is projected onto the orbital
        basis with the H0 eigenvectors ``V``::

            n_a(k) = sum_j |V_aj|^2 f(eps_j(k) - mu)
                     + (1/beta) sum_n [ G_aa(k,iwn) - G0_aa(k,iwn) ]
            G0_aa(k,iwn) = sum_j |V_aj|^2 / (iwn + mu - eps_j(k))

        Summing the result over orbitals recovers ``_calc_number_dressed`` (by
        unitarity ``sum_a |V_aj|^2 = 1``); it is split per orbital here so N and
        Sz can be assembled from spin-resolved partial sums.

        Parameters
        ----------
        green_kw : ndarray
            Dressed Green's function, shape (nblock, nmat, nvol, nd_block, nd_block).
        mu : float
            Chemical potential.
        beta : float
            Inverse temperature.

        Returns
        -------
        ndarray
            Occupation summed over k, shape (nblock, nd_block).
        """
        xp = _bk.array_module_of(green_kw)
        if self._ir_axF is not None:
            # IR path: n_a = -Re G_aa(tau = beta^-) directly through the
            # fermionic basis (tail-free by construction).
            axF = self._ir_axF
            g_aa = xp.einsum('bnkaa->bnka', green_kw)   # (nb, nw, nvol, a)
            g_aa = _bk.to_host(xp.moveaxis(g_aa, 1, -1))  # (nb, nvol, a, nw)
            n_k = -np.real(axF.fit_from_freq(g_aa) @ axF.u_beta_minus)
            return n_k.sum(axis=1)                       # (nblock, nd_block)

        nmat = self.nmat
        ew = self.H0_eigenvalue                       # (nblock, nvol, nd_block)
        ev = self.H0_eigenvector                      # (nblock, nvol, a, j)
        vsq = xp.abs(ev) ** 2                          # |V_aj|^2

        # bare per-orbital reference: n0_a = sum_j |V_aj|^2 f(eps_j - mu)
        f = _masked_fermi(1.0 / beta, mu, ew)     # (nblock, nvol, j)
        n0 = xp.einsum('bkaj,bkj->bka', vsq, f)            # (nblock, nvol, a)

        # dressed correction (1/beta) sum_n [G_aa - G0_aa]
        iomega = (xp.arange(nmat) * 2 + 1 - nmat) * np.pi / beta
        g_aa = xp.einsum('bnkaa->bnka', green_kw)          # (nblock, nmat, nvol, a)
        denom = ((1j * iomega)[np.newaxis, :, np.newaxis, np.newaxis]
                 + (mu - ew)[:, np.newaxis, :, :])         # (nblock, nmat, nvol, j)
        g0_aa = xp.einsum('bkaj,bnkj->bnka', vsq, 1.0 / denom)
        corr = (g_aa - g0_aa).sum(axis=1) / beta           # sum over n -> (nblock, nvol, a)

        nocc = n0 + corr.real
        return nocc.sum(axis=1)                            # sum over k -> (nblock, nd_block)

    @do_profile
    def _calc_physics_dressed(self, green_kw, mu, beta):
        """Assemble the particle number N and spin Sz from the dressed G.

        Uses :meth:`_calc_occupation_dressed` and the FLEX spin-block orbital
        ordering (``s*norb + a``).  Conventions per spin mode:

        - spin-free (one block computed): ``N = 2 * sum(nocc)``, ``Sz = 0``.
        - spin-diag (block 0 = up, block 1 = down):
          ``N = N_up + N_down``, ``Sz = (N_up - N_down)/2``.
        - spinful (single block, ``nd = 2*norb``, up = orbitals ``[0, norb)``,
          down = ``[norb, 2*norb)``): ``N = sum(nocc)``,
          ``Sz = (N_up - N_down)/2``.

        Parameters
        ----------
        green_kw : ndarray
            Dressed Green's function (nblock, nmat, nvol, nd_block, nd_block).
        mu : float
            Chemical potential.
        beta : float
            Inverse temperature.

        Returns
        -------
        dict
            ``{"NCond": N_total, "Sz": Sz, "mu": mu}`` (plain floats).
        """
        nocc = self._calc_occupation_dressed(green_kw, mu, beta)
        norb = self.norb

        if self.spin_mode == "spin-free":
            n_total = 2.0 * nocc.sum()
            sz = 0.0
        elif self.spin_mode == "spin-diag":
            n_up = nocc[0].sum()
            n_down = nocc[1].sum()
            n_total = n_up + n_down
            sz = 0.5 * (n_up - n_down)
        else:  # spinful: spin folded into the orbital index (spin-block order)
            n_up = nocc[0, :norb].sum()
            n_down = nocc[0, norb:].sum()
            n_total = nocc.sum()
            sz = 0.5 * (n_up - n_down)

        return {"NCond": float(n_total.real if np.iscomplexobj(n_total)
                               else n_total),
                "Sz": float(sz.real if np.iscomplexobj(sz) else sz),
                "mu": float(mu)}

    @do_profile
    def _matsubara_number_operator(self, sigma, beta):
        r"""Eigenvalues of the mu-independent part of ``G^{-1}``, for the mu
        search.

        During the chemical-potential search ``sigma`` is held FIXED, so

            G^{-1}(k, iwn; mu) = (iwn + mu) I - H0(k) - Sigma(k, iwn)
                               = M(k, iwn) + mu I,
            M(k, iwn) = iwn I - H0(k) - Sigma(k, iwn)   (mu-independent).

        Diagonalizing ``M`` ONCE then gives ``Tr[G(mu)] = sum_j 1/(lam_j + mu)``
        for ANY trial ``mu`` -- one eigenvalue decomposition per iteration
        instead of one full matrix inversion per bisection step (the mu search
        was ~50% of solve()).  ``M`` is non-Hermitian, but its eigenvalues sit
        at ``lam_j ~ iwn - (real band+Sigma)``, i.e. ``|Im(lam_j)| ~ |wn| >=
        pi/beta > 0``, so ``lam_j + mu`` (mu real) never touches zero: the
        1/(lam+mu) sum is well conditioned.

        Parameters
        ----------
        sigma : ndarray
            Self-energy, shape (nblock, nmat, nvol, nd_block, nd_block).
        beta : float
            Inverse temperature.

        Returns
        -------
        lam : ndarray
            Eigenvalues of ``M``, shape (nblock, nmat, nvol, nd_block).
        ew : ndarray
            H0 band energies ``self.H0_eigenvalue`` (returned for convenience,
            used by :meth:`_number_from_eigs` for the analytic reference).
        """
        ew = self.H0_eigenvalue
        ev = self.H0_eigenvector
        xp = _bk.array_module_of(sigma)
        nblock, nvol, nd = ew.shape

        iomega = self._freq_omegas(beta, xp)
        # stacked tiny matrices: one BLAS thread on the host (issue #391)
        with _small_matrix_blas(xp):
            H0_k = xp.matmul(ev * ew[:, :, np.newaxis, :],
                             xp.conj(ev).swapaxes(-2, -1))   # (nb, nvol, nd, nd)
            eye = xp.eye(nd, dtype=np.complex128)
            iw = 1j * iomega[np.newaxis, :, np.newaxis, np.newaxis, np.newaxis]
            M = iw * eye - H0_k[:, np.newaxis, :, :, :] - sigma  # (nb,nmat,nvol,nd,nd)

            # M is non-Hermitian, but for nd <= 2 the eigenvalues have a closed
            # form evaluated on M's own backend (_eigvals_small), so the mu search
            # stays on the GPU end-to-end. Only nd >= 3 needs LAPACK geev, which
            # CuPy does not provide -- that case runs on the host, and ew is
            # returned on the matching backend so _number_from_eigs never mixes
            # host and device arrays.
            lam = _eigvals_small(M)                           # (nb,nmat,nvol,nd)
        if _bk.array_module_of(lam) is np:
            return lam, _bk.to_host(ew)
        return lam, ew

    def _number_from_eigs(self, lam, ew, mu, beta, with_deriv=False):
        """Particle number N(mu) (and optionally dN/dmu) from precomputed
        ``M`` eigenvalues.

        Cheap closure evaluated for every trial ``mu`` in the mu search:
        identical formula and result as :meth:`_calc_number_dressed` (verified
        to machine precision in the tests), but reusing the eigenvalues from
        :meth:`_matsubara_number_operator` instead of re-inverting G::

            N(mu) = sum_{block,k,a} f(eps_a - mu)
                    + (1/beta) sum_{k,n} [ sum_j 1/(lam_j + mu)
                                           - sum_a 1/(iwn + mu - eps_a) ]

        Because ``sigma`` (hence ``lam``) is FIXED during the search, the
        derivative is analytic and cheap to evaluate from the same
        eigenvalues, which lets the search use Newton's method::

            dN/dmu = sum_a (1/T) f_a (1 - f_a)
                     + (1/beta) sum_{k,n} [ -sum_j 1/(lam_j + mu)^2
                                            + sum_a 1/(iwn + mu - eps_a)^2 ]

        Parameters
        ----------
        lam : ndarray
            ``M`` eigenvalues from :meth:`_matsubara_number_operator`,
            shape (nblock, nmat, nvol, nd_block).
        ew : ndarray
            H0 band energies, shape (nblock, nvol, nd_block).
        mu : float
            Trial chemical potential.
        beta : float
            Inverse temperature.
        with_deriv : bool, optional
            If True, return the tuple ``(N, dN/dmu)`` instead of ``N``.

        Returns
        -------
        float or tuple of float
            ``N(mu)``, or ``(N(mu), dN/dmu)`` when ``with_deriv`` is True.
        """
        nmat = self.nmat
        T = 1.0 / beta
        xp = _bk.array_module_of(lam)
        iomega = (xp.arange(nmat) * 2 + 1 - nmat) * np.pi / beta

        f = _masked_fermi(T, mu, ew)
        n_ref = f.sum()

        denomG = lam + mu                                    # (nb, nmat, nvol, nd)
        denomG0 = ((1j * iomega)[np.newaxis, :, np.newaxis, np.newaxis]
                   + (mu - ew)[:, np.newaxis, :, :])
        trG = (1.0 / denomG).sum(axis=-1)                    # (nb, nmat, nvol)
        trG0 = (1.0 / denomG0).sum(axis=-1)
        # plain Python floats: the safeguarded-Newton loop does host-side
        # comparisons on every trial mu, so device scalars would sync anyway.
        n = float(n_ref + ((trG - trG0).sum() / beta).real)

        if not with_deriv:
            return n

        # dN/dmu: the Fermi part is +f(1-f)/T; each 1/(x+mu) term contributes
        # -1/(x+mu)^2 (same trG - trG0 combination, both differentiated).
        dref = ((1.0 / T) * f * (1.0 - f)).sum()
        dtrG = (-1.0 / denomG ** 2).sum(axis=-1)
        dtrG0 = (-1.0 / denomG0 ** 2).sum(axis=-1)
        dn = float(dref + ((dtrG - dtrG0).sum() / beta).real)
        return n, dn

    @do_profile
    def _find_mu_dressed(self, sigma, beta, Ncond, ew_ref=None):
        """Re-solve mu so the dressed Green's function carries ``Ncond``.

        Holds ``sigma`` fixed and solves ``N(mu) = Ncond``.  The ``M``
        eigenvalues are computed ONCE via :meth:`_matsubara_number_operator``,
        so both ``N(mu)`` and its analytic derivative ``dN/dmu`` are cheap sums
        over those eigenvalues (:meth:`_number_from_eigs`) -- no per-step matrix
        inversion.  ``N(mu)`` is smooth and monotonically increasing, so the
        root is found with a **safeguarded Newton** iteration (Numerical
        Recipes ``rtsafe``): a Newton step when it stays inside the current
        bracket and makes progress, otherwise a bisection step.  This gets
        Newton's quadratic convergence (a handful of evaluations from the
        previous iteration's mu) while the maintained bracket guarantees
        convergence even if a Newton step misbehaves.

        The initial bracket is the bare eigenvalue range widened by the
        self-energy scale, because Sigma can push spectral weight outside the
        bare band edges.

        Parameters
        ----------
        sigma : ndarray
            Current self-energy (fixed during the mu search).
        beta : float
            Inverse temperature.
        Ncond : float
            Target particle number (already halved for spin-free, matching
            :meth:`RPA._find_mu`).

        Returns
        -------
        float
            Chemical potential mu such that N(mu) = Ncond.
        """
        # Diagonalize the mu-independent part of G^{-1} once; each trial mu is
        # then a cheap sum over eigenvalues (see _matsubara_number_operator).
        # lam/ew come back on a consistent backend (device for nd<=2 under
        # GPU execution, host otherwise); _number_from_eigs dispatches on it
        # and returns plain floats, so the Newton/bisection logic below is
        # backend-independent.
        # Issue #282: refuse what no eigendecomposition can fix BEFORE doing
        # one -- a non-finite sigma (geev raises LinAlgError on it for
        # nd >= 3) and a target no filling can reach -- with the classified
        # RuntimeError. Both checks only read; they change no number.
        # N(mu) - Ncond at the returned mu, for the closure checks of the
        # Hartree-Fock FLEX (_mu_closure_error); an exact endpoint root
        # (f == 0.0) keeps 0
        self._mu_search_delta = 0.0
        nstate = int(np.size(ew_ref if ew_ref is not None else self.H0_eigenvalue))
        sigma_finite = bool(_bk.array_module_of(sigma).isfinite(sigma).all())
        if not sigma_finite or Ncond < 0.0 or Ncond > nstate:
            raise RuntimeError(_diag.mu_failure_message(
                "FLEX._find_mu_dressed", None, None, None, None, Ncond,
                nstate, sigma_finite, None, None,
                getattr(self, "_scf_monitor", None), is_ir=self.use_ir))
        lam, ew = self._matsubara_number_operator(sigma, beta)
        if ew_ref is not None:
            # Phase B (#181): the analytic reference is Heff = H0 + sigma_static
            # (exact Fermi count when the fluctuation part vanishes). It is
            # built on the host from H0_k and the static self-energy, so it
            # has to be put on LAM's backend here: _number_from_eigs adds
            # the two together (1j omega + (mu - ew), with omega taken from
            # lam's module), and mixing a host array into a device
            # expression raises rather than transferring. Identity on the
            # numpy path.
            ew = _bk.to_device(np.asarray(ew_ref), _bk.array_module_of(lam))
        w = ew

        def _delta_n(mu, with_deriv=False):
            if self._ir_axF is not None:
                if ew_ref is not None:
                    # the Hartree-Fock FLEX on the IR nodes (#400): the
                    # number of its equal-time density, with Heff's Fermi
                    # count as the analytic reference
                    n, dn = self._number_from_eigs_ir_ref(lam, ew, mu, beta)
                else:
                    n, dn = self._number_from_eigs_ir(lam, mu)
                if with_deriv:
                    return n - Ncond, dn
                return n - Ncond
            r = self._number_from_eigs(lam, ew, mu, beta, with_deriv=with_deriv)
            if with_deriv:
                return r[0] - Ncond, r[1]
            return r - Ncond

        # Initial bracket: the bare band range widened by the self-energy scale.
        # This is only a starting guess -- a general (multi-orbital, off-diagonal
        # or non-Hermitian) Sigma can shift the dressed spectral weight, and
        # hence the root, by more than max|Re Sigma|.  So EXPAND the bracket
        # (doubling the pad) until N(mu) changes sign, instead of failing on the
        # first guess.  N(mu) -> 0 as mu -> -inf and -> Nstate as mu -> +inf, so
        # a finite root is always bracketed after enough expansion.
        #
        # NOTE: do NOT warm-start this search from the previous iteration's mu
        # with a narrow bracket. With a large (not-yet-converged) Sigma the
        # truncated-Matsubara N(mu) is not strictly monotone, so a narrow
        # bracket can select a DIFFERENT root than the wide band-range bracket
        # and silently change the SCF trajectory (observed at 64^2, Nmat=1024:
        # the warm-started run diverged while the cold-bracket run was stable).
        pad = float(_bk.array_module_of(sigma).abs(sigma.real).max()) + 1.0
        lo = float(w.min()) - pad
        hi = float(w.max()) + pad
        f_lo = _delta_n(lo)
        f_hi = _delta_n(hi)
        fallback = None             # the band-window sub-interval, if used
        for _ in range(60):
            if f_lo == 0.0:
                return lo
            if f_hi == 0.0:
                return hi
            if f_lo * f_hi < 0.0:
                break
            span = hi - lo
            lo -= span
            hi += span
            f_lo = _delta_n(lo)
            f_hi = _delta_n(hi)
        else:
            # 60 doublings span ~1e18 * initial width: a real root cannot be
            # this far out. Before failing, look on the physical band window
            # (independent of Sigma): on the IR path N(mu) is a basis fit that
            # falls back towards 0 once |mu| leaves ir_wmax, so the doubling
            # can jump over a root that the window brackets (issue #282). Such
            # a root is solved below; this only changes cases that used to
            # raise. The probe is optional -- any error in it falls back to
            # the unprobed message.
            window = _diag.band_window(w, beta)
            try:
                mus = [float(m) for m in np.linspace(window[0], window[1], 9)]
                f_window = [_delta_n(m) for m in mus]
            except Exception:
                f_window = None
            # A window bracket is trusted only when the window itself is a
            # healthy N(mu) (finite, inside [0, Nstate], monotonic): on an IR
            # basis that does not cover the spectrum N(mu) is distorted and a
            # crossing found there gives a biased mu.
            sub = (None if f_window is None
                   or not _diag.window_healthy(f_window, Ncond, nstate)
                   else _diag.window_bracket(mus, f_window))
            if sub is None:
                # Fail loudly rather than return garbage, with a catchable
                # exception classified by flex_diagnostics.mu_failure_message
                # (the type is unchanged).
                raise RuntimeError(_diag.mu_failure_message(
                    "FLEX._find_mu_dressed", lo, hi, f_lo, f_hi, Ncond,
                    nstate, sigma_finite, window, f_window,
                    getattr(self, "_scf_monitor", None), is_ir=self.use_ir))
            # keep what the classified error needs, should the fallback fail
            expanded = (lo, hi, f_lo, f_hi, window, f_window)
            lo, f_lo, hi, f_hi = sub
            fallback = (min(lo, hi), max(lo, hi))
            if f_lo == 0.0:
                return lo
            if f_hi == 0.0:
                return hi
            logger.warning(
                "FLEX._find_mu_dressed: the expanded bracket found no root; "
                "solving on the band-window sub-interval [%.6g, %.6g] instead%s.",
                lo, hi, " (on the IR path check that ir_wmax covers the "
                "spectrum)" if self.use_ir else "")

        def _fallback_fail(mu_end, why):
            # every failure of the band-window fallback is classified like a
            # failure of the expanded search, with the fallback as a note
            e_lo, e_hi, e_flo, e_fhi, e_win, e_fwin = expanded
            raise RuntimeError(_diag.mu_failure_message(
                "FLEX._find_mu_dressed", e_lo, e_hi, e_flo, e_fhi, Ncond,
                nstate, sigma_finite, e_win, e_fwin,
                getattr(self, "_scf_monitor", None), is_ir=self.use_ir,
                note=" The band-window fallback on [{}, {}] ended at mu = "
                     "{} with {}, which is not a reliable root.".format(
                         fallback[0], fallback[1], mu_end, why)))

        def _eval(mu_t):
            # the normal bracket path calls _delta_n unwrapped; only the
            # fallback turns an evaluation error into the classified error
            if fallback is None:
                return _delta_n(mu_t, with_deriv=True)
            try:
                return _delta_n(mu_t, with_deriv=True)
            except Exception as exc:
                _fallback_fail(mu_t, "N(mu) could not be evaluated: {}".format(exc))

        # orient the bracket so f(lo) < 0 < f(hi) (N increases with mu)
        if f_lo > 0.0:
            lo, hi = hi, lo

        mu = 0.5 * (lo + hi)
        dmu_old = abs(hi - lo)
        dmu = dmu_old
        f, df = _eval(mu)

        xtol = 1.0e-12
        for _ in range(100):
            # take bisection when the Newton step leaves the bracket, is not
            # shrinking the interval fast enough, or the derivative is flat;
            # otherwise take Newton.  df -> 0 is the CHARGE-GAP regime: N(mu) is
            # flat across the gap, so a Newton step is unreliable (and f/df ill
            # defined).  The rtsafe product test below already routes tiny df to
            # bisection, but guard df == 0 explicitly so f/df is never formed.
            newton_out = ((mu - hi) * df - f) * ((mu - lo) * df - f) > 0.0
            slow = abs(2.0 * f) > abs(dmu_old * df)
            if newton_out or slow or df == 0.0:
                dmu_old = dmu
                dmu = 0.5 * (hi - lo)
                mu = lo + dmu
            else:
                dmu_old = dmu
                dmu = f / df
                mu = mu - dmu

            if abs(dmu) < xtol:
                break

            f, df = _eval(mu)
            # keep the sign-change bracket [lo, hi] around the root
            if f < 0.0:
                lo = mu
            else:
                hi = mu

        # the loop stops before evaluating the returned mu: the closure
        # checks compare the density with this signed residual (issue #400)
        f_root, _ = _eval(mu)
        self._mu_search_delta = float(f_root)

        if fallback is not None:
            # the fallback root must be a real root inside its sub-interval
            # (classified like any other failure of the search; an error
            # while evaluating the residual counts as a failed validation)
            try:
                f_mu = float(_delta_n(mu))
            except Exception as exc:
                f_mu, why = None, "N(mu) could not be evaluated: {}".format(exc)
            else:
                why = "N-Ncond = {}".format(f_mu)
            if not (f_mu is not None and np.isfinite(f_mu)
                    and fallback[0] <= mu <= fallback[1]
                    and abs(f_mu) <= 1.0e-8 * max(1.0, float(nstate))):
                _fallback_fail(mu, why)
        logger.info("FLEX._find_mu_dressed: mu = {}".format(mu))
        return mu

    _scf_monitor = None      # per-solve ScfMonitor (issue #282)
    _mu_search_delta = 0.0   # N(mu) - Ncond of the last mu search's root (#400)
    _stoner_last = None      # Stoner factors of the latest bubble (issue #282)
    _stoner_inputs = None    # (static bubble, channels, shape) of that bubble
    _onsite_pole = None      # RpaPoleReport of the final on-site iterate (#397)

    #: what a final on-site FLEX state past the static RPA pole means (#397)
    _ONSITE_POLE_CONSEQUENCE = (
        "The final FLEX state (its effective interaction and self-energy) is built on that "
        "susceptibility, and so is every pairing eigenvalue a hwave_sc run computes from "
        "these outputs; they describe no physical state and are still reported (the "
        "convergence status keeps its meaning of numerical self-consistency).")
    #: the same for a run that ends on a scaled interaction (#428)
    _SCALED_POLE_CONSEQUENCE = (
        "The final self-energy was computed on the interaction scaled by flex_stoner_cap, not "
        "on that susceptibility; neither it nor a pairing eigenvalue computed from these "
        "outputs describes a physical state. All outputs are still written.")

    def _check_final_onsite_pole(self):
        """WARN when the FINAL iterate of an on-site FLEX run is past the
        static RPA pole of a channel (issue #397) and keep the report for
        the chiq archives (``_onsite_pole``, an
        :class:`~hwave.solver.bond_channels.RpaPoleReport` or ``None``).

        The indicator is that of the last bubble (the one the archived chiq
        is dressed from), with the rules of
        :func:`~hwave.solver.bond_channels.stoner_pole_indicator`; an
        earlier iteration past the pole that recovers is not reported. Its
        value was logged on the final iteration's Stoner line. Never refuses
        and changes no number."""
        from hwave.solver import bond_channels as _bc
        self._onsite_pole = None
        inputs = self._stoner_inputs
        if inputs is None:
            # the Stoner factors of the final iterate could not be computed
            # (logged at DEBUG): say so instead of staying silent
            names = ("spinful",) if getattr(self, "_so_spinful", False) else ("spin", "charge")
            self._onsite_pole = _bc.check_rpa_pole(
                {ch: _bc.POLE_UNAVAILABLE for ch in names}, where="FLEX (final iterate)",
                consequence=self._ONSITE_POLE_CONSEQUENCE, log=logger, info=False,
                continues=_bc.ONSITE_CONTINUES)
            return
        c, channels, shape, exact = inputs
        if not exact:
            # an IR boson axis without the i nu = 0 node: the value at the
            # nearest node is not the static indicator (it can only be lower)
            logger.warning("FLEX (final iterate): the IR bosonic axis has no i nu = 0 node, "
                           "so the static RPA pole is not checked and no pole provenance is "
                           "written; the Stoner line shows the value at the nearest node.")
            return
        indicators = {}
        for name, w in channels:
            try:
                indicators[name] = self._pad_pole_entry(_bc.stoner_pole_indicator(c, w, shape))
            except Exception as exc:     # a diagnostic must never end a run
                logger.debug("RPA pole indicator not computed: %s", exc)
                indicators[name] = _bc.POLE_UNAVAILABLE
        self._onsite_pole = _bc.check_rpa_pole(
            indicators, where="FLEX (final iterate)",
            consequence=(self._ONSITE_POLE_CONSEQUENCE if self._stoner_scale == 1.0
                         else self._SCALED_POLE_CONSEQUENCE), log=logger, info=False,
            continues=_bc.ONSITE_CONTINUES)

    @property
    def rpa_past_pole(self):
        """Whether the final state of the last solve is past the static RPA
        pole of a channel: the final on-site iterate (issue #397) or the
        final bond map (issue #345)."""
        for pole in (self._onsite_pole, getattr(self, "_bond_pole", None)):
            if pole is not None and pole.past:
                return True
        return False

    @property
    def rpa_pole_status(self):
        """The static RPA pole check of the final state of the last solve:
        ``True`` past the pole (:attr:`rpa_past_pole`), ``False`` when the
        check ran and every channel it covers has a finite indicator below
        the pole, ``None`` when it did not run (``IterationMax = 0``, an IR
        bosonic axis without the ``i nu = 0`` node, a final bond map
        without indicators) or some channel's indicator could not be
        computed (that channel could be past the pole)."""
        if self.rpa_past_pole:
            return True
        reports = [pole for pole in (self._onsite_pole, getattr(self, "_bond_pole", None))
                   if pole is not None]
        if not reports:
            return None
        for pole in reports:
            if not pole.indicators:
                return None
            for entry in pole.indicators.values():
                lam = entry[0]
                if lam is None or not np.isfinite(lam):
                    return None
        return False

    def _pad_pole_entry(self, entry):
        """``(lambda, q, max_re)`` of the full pair space from the one of
        the same-site pair space P (issue #394). The vertex vanishes outside
        P x P, so the spectrum of ``-chi0 W`` on the full space is the P
        block's plus exact zeros: both values are raised to 0.0 when
        negative (q stays that of the P-block maximum, which is the full
        one whenever the value is above 0). Not finite entries and the full
        space itself are returned unchanged."""
        ps = getattr(self, "_pair_space", None)
        if ps is None or ps.is_full:
            return entry
        lam, q, max_re = entry
        if q is None or not np.isfinite(lam):
            return entry
        return (max(lam, 0.0), q, max(max_re, 0.0) if np.isfinite(max_re) else max_re)

    _stoner_scale = 1.0        # the ladder scaling of the last map (#428)
    #: how many maps of the last solve ran on a scaled interaction (#428)
    scf_capped_iterations = 0
    _stoner_cap_settled = False  # the last run stopped on a scaled map
    _maps_since_scaled = None    # maps after the last scaled one; None: none was scaled

    def _update_stoner_scale(self):
        """The factor that multiplies the interaction in the RPA ladders of
        this map (issue #428), from its Stoner factors ``_stoner_last``.

        1.0 unless ``flex_stoner_cap`` is set and the largest Stoner factor
        of the channels is >= 1. Then it is ``flex_stoner_cap / factor``,
        which brings that factor to the cap: the eigenvalues of ``chi0 W``
        are linear in ``W``. All channels share it, so their ladders remain
        those of one interaction."""
        self._stoner_scale = 1.0
        if self.flex_stoner_cap is None:
            return 1.0
        if self._maps_since_scaled is not None:
            self._maps_since_scaled += 1
        lams = [e[0] for e in (self._stoner_last or {}).values() if np.isfinite(e[0])]
        if not lams:
            logger.warning("flex_stoner_cap: the Stoner factor of this iteration could not "
                           "be computed; its interaction is not scaled.")
            return 1.0
        lam = max(lams)
        if lam >= 1.0:
            self._stoner_scale = self.flex_stoner_cap / lam
            self.scf_capped_iterations += 1
            self._maps_since_scaled = 0
            logger.info("  flex_stoner_cap: Stoner factor {:.4g} >= 1, interaction of the "
                        "ladders scaled by {:.4g}".format(lam, self._stoner_scale))
        return self._stoner_scale

    #: a run that ends within this many maps of a scaled one still crosses the pole
    _STONER_CAP_RECENT = 10

    def _warn_stoner_cap_settled(self, iteration):
        self._stoner_cap_settled = True
        logger.warning(
            "FLEX iteration %d: the self-energy settled while flex_stoner_cap was still "
            "scaling the interaction (multiplied by %.4g). This is not a solution of the "
            "model; the run stops and is reported as not converged. "
            "Either flex_stoner_cap = %g is too low (the Stoner factor of the solution lies "
            "above it or close to it), and a value closer to 1 may reach the solution, or "
            "there is no solution below the RPA pole at these parameters.",
            iteration, self._stoner_scale, self.flex_stoner_cap)

    def _log_stoner_cap_summary(self, n_iter, converged):
        if self.flex_stoner_cap is None:
            return
        logger.info("flex_stoner_cap: the interaction was scaled in {} of {} iterations".format(
            self.scf_capped_iterations, n_iter))
        recent = (self._maps_since_scaled is not None
                  and self._maps_since_scaled < self._STONER_CAP_RECENT)
        if recent and not (converged or self._stoner_cap_settled):
            logger.warning(
                "flex_stoner_cap: the run did not converge, and its iterates were still "
                "crossing the RPA pole near the end (interaction scaled in %d of %d "
                "iterations). A larger IterationMax, a smaller Mix, mixing_scheme = "
                "\"anderson\" or a flex_stoner_cap closer to 1 than %g may reach the solution; "
                "there may also be no solution below the pole at these parameters.",
                self.scf_capped_iterations, n_iter, self.flex_stoner_cap)
        if self._stoner_scale != 1.0:
            logger.warning(
                "flex_stoner_cap: the last iteration still ran on a scaled interaction "
                "(multiplied by %.4g); the self-energy and the Green function are not those of "
                "the model. The susceptibilities are written for the full interaction.",
                self._stoner_scale)

    def _full_interaction_chi(self, chi0q):
        """The RPA susceptibilities of the last bubble with the unscaled
        vertices, one per channel: a run that ends on a scaled map still
        writes chi = [1 + chi0 W]^-1 chi0 of the declared interaction, the
        one the pole check of the archive refers to."""
        xp = _bk.array_module_of(chi0q)
        return [self._solve_rpa(chi0q, xp.asarray(w)) for _, w in self._stoner_inputs[1]]

    def _stoner_factors(self, chi0q, channels):
        """``{name: (lambda, q, max_re)}`` with ``lambda = max_q`` of the
        largest REAL eigenvalue of ``-chi0(q, i nu = 0) W(q)`` (``max_re``:
        over all eigenvalues) for each ``(name, W)`` in
        ``channels``, ``W`` being the vertex handed to ``_solve_rpa``
        (see :mod:`hwave.solver.flex_diagnostics`). Read-only: a log value,
        one small eigenvalue problem per q on the static slice."""
        try:
            il, exact = _diag.static_boson_index(self)
            tag = "" if exact else " (i nu nearest 0)"
            shape = tuple(int(x) for x in self.lattice.shape)
            c = _diag.static_slice(chi0q, il)       # one host copy per call
            # the inputs of the latest bubble, for the static RPA pole check
            # of the final iterate (issue #397; replaced on every iteration)
            self._stoner_inputs = (c, tuple(channels), shape, exact)
            return {name + tag: self._pad_pole_entry(_diag.static_instability(c, w, shape))
                    for name, w in channels}
        except Exception as exc:     # a log value must never end a run
            logger.debug("Stoner factor not computed: %s", exc)
            return None

    @do_profile
    def _flex_compute_veff(self, chi0q_raw, ham_orig):
        """Inflate chi0q, decompose into spin/charge channels, and compute V_eff.

        This method handles the spin inflation (same as RPA.solve()) and then
        decomposes the interaction into spin and charge channels for FLEX.

        Parameters
        ----------
        chi0q_raw : ndarray
            Raw chi0q from _calc_chi0q (before spin inflation).
        ham_orig : ndarray
            Original interaction Hamiltonian in full spin-orbital space.

        Returns
        -------
        chi0q_inflated : ndarray
            Chi0q after spin inflation (for output).
        v_eff : ndarray
            Effective FLEX interaction V_eff(q, ivn).
        chi_s : ndarray
            Spin susceptibility.
        chi_c : ndarray
            Charge susceptibility.
        """
        nvol = self.lattice.nvol
        norb = self.norb
        ns = self.ns
        nd = self.nd

        # Inflate chi0q to reduced spin-orbital space (same logic as RPA.solve())
        chi0q, ham = self._inflate_chi0q_and_ham(chi0q_raw, ham_orig)

        # Decompose ham into spin and charge channels
        ham_s, ham_c = self._build_spin_charge_vertices(ham)

        self._stoner_last = self._stoner_factors(
            chi0q, (("spin", ham_s), ("charge", ham_c)))
        chi0_sub = chi0q
        scale = self._update_stoner_scale()
        if scale != 1.0:
            ham, ham_s, ham_c = ham * scale, ham_s * scale, ham_c * scale
            # keep the second order W chi0 W of the full interaction, as the
            # general scheme does
            chi0_sub = chi0q * (2.0 - 1.0 / scale ** 2)

        # Solve RPA for spin channel: chi_s = [1 - chi0*V_s]^{-1} chi0
        chi_s = self._solve_rpa(chi0q, ham_s)

        # Solve RPA for charge channel: chi_c = [1 + chi0*V_c]^{-1} chi0
        chi_c = self._solve_rpa(chi0q, ham_c)

        # Compute V_eff
        v_eff = self._calc_veff(chi0_sub, chi_s, chi_c, ham)

        return chi0q, v_eff, chi_s, chi_c

    @do_profile
    def _flex_compute_veff_general(self, chi0q_raw, ham_orig):
        """General (paramagnetic full-vertex) counterpart of _flex_compute_veff.

        Mirrors the return signature ``(chi0q_out, v_eff, chi_s, chi_c)`` of
        :meth:`_flex_compute_veff`, but uses the general-path methods that keep
        the full rank-4 orbital vertex (MYO-convention S/C matrices) instead of
        the density-density reduction.

        Parameters
        ----------
        chi0q_raw : ndarray
            Raw rank-6 chi0q ``(nmat, nvol, norb, norb, norb, norb)`` from
            :meth:`_calc_chi0q` after the spin block dimension has been stripped.
        ham_orig : ndarray
            Original interaction Hamiltonian in full spin-orbital space.

        Returns
        -------
        chi0q_out : ndarray
            chi0q for public output, in the RPA ``[a,c,b,d]`` orbital convention
            (rank-6), consistent with the reduced path; this is also the layout
            used internally for the S/C math.
        v_eff : ndarray
            Effective FLEX interaction ``(nmat, nvol, norb^2, norb^2)``.
        chi_s : ndarray
            Spin susceptibility for public output, in the RPA ``[a,c,b,d]``
            orbital convention (rank-6), consistent with chi0q_out and the
            reduced path; this is also the layout used internally for the S/C
            math.
        chi_c : ndarray
            Charge susceptibility for public output, in the RPA ``[a,c,b,d]``
            orbital convention (rank-6), consistent with chi0q_out and the
            reduced path; this is also the layout used internally for the S/C
            math.
        """
        # On the same-site pair space (#394) chi0q_raw is the (nmat, nvol, n, n)
        # P block and Us / Uc / the factors are restricted to it: chi_s,
        # chi_c and V_eff are then P blocks too (exact, as every vertex
        # vanishes outside P x P; see _resolve_pair_space).
        chi0q, Us, Uc = self._inflate_chi0q_and_ham_general(chi0q_raw, ham_orig)
        # the vertices _solve_channels_general hands to _solve_rpa
        self._stoner_last = self._stoner_factors(
            chi0q, (("spin", -Us), ("charge", Uc)))
        scale = self._update_stoner_scale()
        if scale != 1.0:
            # the ring starts at third order; W2 below keeps the full
            # interaction
            Us, Uc = Us * scale, Uc * scale
        chi_s, chi_c = self._solve_channels_general(chi0q, Us, Uc)
        factors = self._second_order_device or self._active_second_order_factors()
        v_eff = self._calc_veff_general(chi0q, chi_s, chi_c, Us, Uc, factors=factors)
        # chi0q / chi_s / chi_c are already in the native RPA [a,c,b,d]
        # orbital-pair convention (see _inflate_chi0q_and_ham_general), which is
        # what the public output and the Eliashberg loader expect: the loader
        # (_compute_vertices_flex) builds S @ chi @ S with S/C matrices in that
        # native layout (the two builders are one implementation since the #113
        # adjudication), so a transposed chi here would build a transposed
        # pairing vertex and a wrong static lambda (issue #78).  The "myo"
        # chi_convention tag marks these as general-path (orbital-pair shape).
        #
        # This used to transpose the pair axes on the way IN, which is what
        # issue #91 was: the transpose reached V_eff, so Sigma was built from
        # the transposed bubble -- Sigma_mn came out as chi0_nm G_mn instead of
        # chi0_mn G_mn, i.e. right on the orbital diagonal and wrong off it.
        # (Sigma itself is NOT simply transposed: G stays in its own slots.)  It is gone, so there is nothing left
        # to undo here either.
        #
        # Effect on the SAVED output, relative to the previous behaviour:
        #   chi0q  unchanged -- it was already transposed back at this boundary.
        #   chi_s / chi_c  unchanged.  Issue #78 had been fixed at this same
        #     boundary, by solving from the transposed chi0 and transposing the
        #     channels back: transpose(solve(transpose(chi0), U)).  Removing the
        #     transpose at its source gives solve(chi0, U) with no compensation,
        #     and the push-through identity makes the two equal -- so this
        #     retires the compensation rather than changing its result.  The
        #     identity needs S/C symmetric under the orbital-pair transpose,
        #     which holds whenever the on-site interaction parameters are
        #     symmetric in their orbital indices (U'_ab = U'_ba, J_ab = J_ba,
        #     ...): the physical case, and the only one the S/C construction is
        #     meant for.
        #   Sigma  changed off the orbital diagonal.  This is issue #91, and the
        #     part the output-boundary fix could not reach: V_eff is built from
        #     chi0 INSIDE this function, so a transposed chi0 reaches Sigma no
        #     matter what the boundary does.
        #
        # Note that since issue #93 the READERS reject non-Hermitian-closed
        # files; an asymmetric TABLE reaches here only via internal
        # construction. For such a table the
        # two forms differ, and solve(chi0, U) is the consistent value because
        # it applies the S/C matrices in the same index order that RPA and the
        # Eliashberg loader's S @ chi @ S use.
        return chi0q, v_eff, chi_s, chi_c

    def _spinful_vertex(self, xp):
        """The antisymmetrized spinful vertex ``Gamma`` of the spin-orbital
        FLEX (#83), ``(nvol, nd^2, nd^2)`` in the bubble's pair convention:
        the direct (ring) tensor plus the on-site exchange crossing, the
        vertex the spinful RPA resums (issue #137; validated against exact
        diagonalization there). Cached per solve."""
        from hwave.solver.rpa import spinful_bubble_vertex
        cached = getattr(self, "_so_vertex", None)
        if cached is not None and _bk.array_module_of(cached) is xp:
            return cached
        nvol, nd = self.lattice.nvol, 2 * self.norb
        ham = np.asarray(_bk.to_host(self.ham_info.ham_inter_q)).reshape(nvol, nd, nd, nd, nd)
        gam = spinful_bubble_vertex(ham, self.ham_info.spinful_exchange())
        self._so_vertex = xp.asarray(gam)
        return self._so_vertex

    def _flex_compute_veff_spinful(self, chi0q_raw):
        r"""The fluctuation interaction of the spin-orbital FLEX (#83).

        One particle-hole channel with the antisymmetrized spinful vertex
        ``Gamma`` (:meth:`_spinful_vertex`) carries every spin structure
        (charge, longitudinal and transverse spin, and their mixing under
        spin-orbit coupling)::

            chi = [1 + chi0 Gamma]^-1 chi0
            V   = P[ Gamma (chi - chi0) Gamma + 1/2 Gamma chi0 Gamma ]

        The first term is the ring from third order on; the second is the
        exact second order (the antisymmetrized vertex generates the direct
        and the exchange second-order diagram alike, hence the 1/2). ``P``
        swaps the two orbitals of both pairs: the orientation in which every
        order is the functional derivative of ``Tr (chi0 Gamma)^n`` under
        the general self-energy kernel's contraction (issue #251). The
        first order is the self-consistent Hartree-Fock term of the
        Hartree-Fock FLEX and is not part of ``V``.

        Returns ``(chi0q, V, chi)``: chi0q and chi rank-6 in the bubble's
        ``[a, c, b, d]`` pair layout over spin-orbital indices (spin-block
        order), V ``(nmat, nvol, nd^2, nd^2)``.
        """
        xp = _bk.array_module_of(chi0q_raw)
        gam = self._spinful_vertex(xp)
        self._stoner_last = self._stoner_factors(chi0q_raw, (("spinful", gam),))
        half = 0.5
        scale = self._update_stoner_scale()
        if scale != 1.0:
            gam = gam * scale
            # Gamma (chi - half chi0) Gamma keeps the exact second order
            # 1/2 Gamma chi0 Gamma of the full interaction
            half = 1.0 - 0.5 / scale ** 2
        chi = self._solve_rpa(chi0q_raw, gam)
        nmat, nvol = chi0q_raw.shape[0], chi0q_raw.shape[1]
        ndx = gam.shape[-1]
        chi0_2d = chi0q_raw.reshape(nmat, nvol, ndx, ndx)
        chi_2d = chi.reshape(nmat, nvol, ndx, ndx)
        gB = gam[None]
        # with numpy < 2 the bubble's FFT leaves the frequency axis with unit
        # stride, and chi inherits that layout; the stacked products on it
        # are about 10x slower with OpenBLAS, so form chi - chi0/2 in one
        # C-ordered buffer
        delta = xp.empty(chi_2d.shape, dtype=chi_2d.dtype)
        xp.multiply(chi0_2d, half, out=delta)
        xp.subtract(chi_2d, delta, out=delta)
        ring = gB @ delta @ gB
        del delta
        # into the self-energy kernel's pair orientation, the conserving one
        # (issue #251): both pairs of every product transposed
        v_eff = xp.empty_like(ring)
        _pair_transpose_into(v_eff, ring, 2 * self.norb)
        return chi0q_raw, v_eff, chi

    def _spin_vector(self, rho_r):
        """Sx, Sy, Sz per cell sum from the spin-block equal-time density
        ``rho_r[r, a, b] = <c^dag_a(r) c_b(0)>`` (#83), as UHFk reports
        them: ``S_alpha = 1/2 sum_a Tr[sigma_alpha rho_a]``."""
        nvol = rho_r.shape[0]
        no = self.norb
        m = np.asarray(rho_r)[0].reshape(2, no, 2, no)
        uu = np.trace(m[0, :, 0, :])
        dd = np.trace(m[1, :, 1, :])
        sp = np.trace(m[0, :, 1, :])      # <c^dag_up c_down> = <S^+>
        sm = np.trace(m[1, :, 0, :])      # <S^->
        return {"Sz": float(0.5 * (uu - dd).real * nvol),
                "Sx": float(0.5 * (sp + sm).real * nvol),
                "Sy": float((-0.5j * (sp - sm)).real * nvol)}

    @do_profile
    def _inflate_chi0q_and_ham(self, chi0q_raw, ham_orig):
        """Apply spin inflation to chi0q and ham, matching RPA.solve() logic.

        Takes raw chi0q (orbital-only for spin-free, spin-block for spin-diag,
        or spin-orbital for spinful) and inflates to the reduced space used
        for FLEX calculations.

        Parameters
        ----------
        chi0q_raw : ndarray
            Raw chi0q before spin inflation.
        ham_orig : ndarray
            Full interaction Hamiltonian.

        Returns
        -------
        chi0q : ndarray
            Inflated chi0q in reduced spin-orbital space.
        ham : ndarray
            Interaction Hamiltonian in matching reduced space.
        """
        nvol = self.lattice.nvol
        norb = self.norb
        ns = self.ns
        nd = self.nd
        xp = _bk.array_module_of(chi0q_raw)

        if self.spin_mode == "spin-free":
            # chi0q_raw shape: (nmat, nvol, norb, norb) for reduced
            nfreq = chi0q_raw.shape[0]

            # Inflate to spin-orbital reduced space.
            # Equivalent to a Kronecker product with I_ns: scatter chi0q onto
            # the spin-block diagonal (same spin block for row and col),
            # leaving off-diagonal spin blocks exactly zero. Bit-identical to
            # np.einsum('lkab,st->lksatb', chi0q, I_ns), but faster.
            chi0q_src = chi0q_raw.reshape(nfreq, nvol, norb, norb)
            chi0q = xp.zeros((nfreq, nvol, nd, nd), dtype=chi0q_src.dtype)
            for s in range(ns):
                sl = slice(s * norb, (s + 1) * norb)
                chi0q[..., sl, sl] = chi0q_src

            # 'ksasatbtb->ksatb' through the (ns, norb) factorized view
            # picks the same entries as the combined-index pair diagonal
            # and lands them in the same spin-major (nd, nd) layout, so it
            # routes through the shared projection
            ham = project_density_pairs(ham_orig, nvol, nd, xp)

        elif self.spin_mode == "spin-diag":
            # chi0q_raw shape: (nblock=2, nmat, nvol, norb, norb) for reduced
            nblock_s, nfreq, nvol_c, norb1, norb2 = chi0q_raw.shape

            # Inflate per-spin-block chi0q to spin-orbital reduced space.
            # Source block g goes to spin block (g, g) on the diagonal, with
            # off-diagonal spin blocks exactly zero. Bit-identical to
            # np.einsum('glkab,gh->lkgahb', chi0q, I_ns), but faster.
            chi0q = xp.zeros((nfreq, nvol, nd, nd), dtype=chi0q_raw.dtype)
            for s in range(ns):
                sl = slice(s * norb, (s + 1) * norb)
                chi0q[..., sl, sl] = chi0q_raw[s]

            # 'ksasatbtb->ksatb' through the (ns, norb) factorized view
            # picks the same entries as the combined-index pair diagonal
            # and lands them in the same spin-major (nd, nd) layout, so it
            # routes through the shared projection
            ham = project_density_pairs(ham_orig, nvol, nd, xp)

        elif self.spin_mode == "spinful":
            # chi0q_raw shape: (nmat, nvol, nd, nd) for reduced
            chi0q = chi0q_raw

            ham = project_density_pairs(ham_orig, nvol, nd, xp)

        return chi0q, ham

    @do_profile
    def _build_myo_sc_cache(self):
        """Build, cache and return the full ``(Us, Uc)`` S/C matrices of the
        general path, ``(nvol, norb^2, norb^2)`` host arrays (see
        :meth:`_inflate_chi0q_and_ham_general`). The refusals and the
        once-per-solve warnings about the interaction are raised here."""
        from hwave.solver.offsite import (
            _OFFSITE_DENSITY_TYPES, sc_matrices_from_split,
            split_locality)

        # PairLift does not contribute to the particle-hole spin/charge
        # (S/C) vertex: its contribution is S=C=0 (verified against the full
        # 4-index RPA; cf. the same treatment in hwave.sc), so the MYO S/C
        # builder correctly omits it. It is therefore physically inert here,
        # but warn so a configured PairLift term is not silently ignored --
        # matching the Eliashberg-path wording.
        if "PairLift" in self.ham_info.param_ham:
            if getattr(self, "flex_hartree_fock", False):
                logger.warning(
                    "PairLift is configured but does not contribute to the S/C "
                    "pairing vertex (S=C=0); it enters only the Hartree-Fock term, "
                    "where it vanishes on the paramagnetic density.")
            else:
                logger.warning(
                    "PairLift is configured but does not contribute to the S/C "
                    "pairing vertex (S=C=0); it is ignored in the general FLEX "
                    "calculation.")

        # OFF-SITE entries (#181, Tier 1). The interaction is split by
        # PRE-fold locality and the two parts reach the S/C matrices
        # differently (hwave.solver._sc_matrices_myo
        # .build_sc_matrices_locality_split):
        #
        #   * on-site (R == 0) entries go through the full adjudicated
        #     Kanamori slot map, as always;
        #   * off-site CoulombInter / Hund / Ising enter the density
        #     (aa,bb) slots ONLY, a == b included, as the Hartree vertex
        #     V_ab(q). That is exactly q-representable and it is what the
        #     RPA ring carries for them: FLEX at one iteration is MEASURED
        #     element-complete equal to the ring for every such class
        #     (max|diff| ~1e-15 .. 1e-13 on the test fixtures, chiq of
        #     order 1e-1 .. 1; the tests enforce atol 1e-12, the four
        #     registry cells 1e-14; tests/test_flex_offsite_general.py),
        #     including under sublattice folding, where locality judged
        #     on the folded table would have put a folded bond's Fock
        #     crossing into the intra-supercell cross slot (1.3e-1
        #     against the ring, and an answer that depended on SubShape).
        #     Before the split the shared builder wrote off-site content
        #     into the cross (ab,ab) slots -- whose particle-hole pair is
        #     NON-local for R != 0 -- and its on-site `l1 != l3` gate
        #     deleted the same-orbital off-site Hund/Ising outright
        #     (2.4e-2 .. 4.6e-1 against the ring).
        #     The exchange (Fock) crossing of an off-site term is NOT
        #     representable by a q-only matrix and is absent here, as it
        #     is in the ring; the solver warns once per solve (bond-
        #     resolved treatment: #181 Tier 3).
        #
        # Still rejected, each for its own reason:
        #
        #   * off-site Exchange -- ADJUDICATED by exact diagonalization
        #     (#181 Tier 2, tests/test_offsite_exchange_ed_longitudinal
        #     .py): no q-representable longitudinal S/C content at all
        #     (density slots 1e-3 against the controls' 2.0 / 1.0; a
        #     purely imaginary J gives a numerically vanishing (< 1e-6)
        #     longitudinal response), its longitudinal remainder is the
        #     same non-local pair a density bond's Fock crossing is
        #     (Tier 3), and its physics is transverse (spin-flip
        #     response 40x larger). Accepting it would run a term with
        #     no effect; the user decided (2026-09-03) to keep the
        #     rejection rather than the PairLift-style inert-and-warn.
        #   * off-site PairHop -- no local-bilinear particle-hole
        #     regrouping exists at all (the ring drops it, #157).
        #   * any other off-site type -- fail closed. (CoulombIntra is
        #     on-site same-orbital by definition; the reader refuses an
        #     off-site row under that key, #93, so it is unreachable
        #     from file input.)
        #   * off-site PairLift -- accepted and inert: it has no
        #     particle-hole S/C content (vertex_table), so it is left out
        #     of the off-site part rather than rejected.
        # The pre-fold locality split lives in hwave.solver.offsite
        # (one owner, shared with the RPA bond-resolved gate; #181
        # Tier 3). It is declaration-based -- every declared off-site
        # entry of every type comes back -- and THIS path applies the
        # FLEX policy: off-site PairLift is inert (skipped, not
        # listed), Exchange/PairHop are rejected, and only the density
        # types reach the S/C builder (as their Hartree vertex).
        split = split_locality(self.ham_info, self.lattice,
                               site=getattr(self.ham_info, "orbital_site", None))
        has_fold = split.has_fold
        rejected_reason = {
            "Exchange": (
                "exact diagonalization finds NO q-representable "
                "longitudinal spin/charge content for an off-site "
                "Exchange term (GitHub issue #181, Tier 2; "
                "tests/test_offsite_exchange_ed_longitudinal.py) -- "
                "its physics is transverse (the local regrouping "
                "-J S+_i S-_j is a spin-flip object, outside this "
                "spin-free longitudinal solve; the RPA solver can "
                "represent it only through its experimental "
                "bond-resolved transverse channel, "
                "calc_type='ring+ladder' with "
                "transverse_bond_channels=true -- the plain "
                "transverse channel rejects it too), and what "
                "remains in the longitudinal channel is a non-local "
                "pair (bond-resolved, Tier 3); accepting it would "
                "give a term with no effect"),
            "PairHop": (
                "no local-bilinear particle-hole regrouping exists "
                "for an inter-site pair hopping (the RPA solver drops "
                "it, GitHub issue #157); it needs a bond-resolved "
                "vertex (GitHub issue #181, Tier 3)"),
        }
        for itype in split.offsite_types:
            if itype == "PairLift":
                continue
            if itype not in _OFFSITE_DENSITY_TYPES:
                # name the DECLARED (pre-fold) displacement
                (irvec, orbvec) = next(iter(split.offsite_prefold_tbl[itype]))
                reason = rejected_reason.get(
                    itype,
                    "no q-representable off-site vertex exists "
                    "for this type in the pair-space spin/charge "
                    "matrices")
                if tuple(int(x) for x in irvec) == (0, 0, 0):
                    reason += ("; this R = 0 row joins orbitals of different "
                               "sites ([mode.param] orbital_site), so it is "
                               "treated as an off-site entry")
                # No auto->reduced remediation hint here: the
                # reduced scheme rejects Exchange and PairHop as
                # well (no density-density content), so the hint
                # would send the user to a second error.
                raise ValueError(
                    "FLEX calc_scheme='general' does not support "
                    "an off-site '{}' entry (irvec={}, orbvec={} "
                    "-- the declared displacement and the "
                    "zero-based orbital pair, i.e. the file's "
                    "orbital indices minus one{}): {}. Remove the "
                    "off-site '{}' entries from the input to run "
                    "FLEX; off-site CoulombInter, Hund and Ising "
                    "are supported (as their Hartree "
                    "vertex).".format(
                        itype, tuple(irvec), tuple(orbvec),
                        ", before sublattice folding"
                        if has_fold else "", reason, itype))
        # (Reader-bypassing internal tables only: file input
        # rejects one-sided declarations since #93.)
        # One-sided TABLES are fine: BOTH solvers reduce a
        # declaration to its reversal-symmetric part (the physical
        # coefficient of n_a(i) n_a(i+R), even in R by the site
        # sum) -- the S/C builders since #114, and the ring's
        # _make_ham_inter since the same reading was given to
        # rpa.py. Measured: one-sided v and v/2 at both ends give
        # bit-identical chiq in both solvers.
        offsite_used = [t for t in split.offsite_types
                        if t in _OFFSITE_DENSITY_TYPES]

        if offsite_used:
            _msg = ("FLEX calc_scheme='general' (flex_second_order = local): the direct "
                    "skeleton and every local mixed term of the off-site entries of {} are "
                    "exact at second order; their exchange skeleton is included only with "
                    "longitudinal_bond_channels = true.")
            if getattr(self, "flex_hartree_fock", False):
                _msg += (" Their first-order exchange is carried by the "
                         "Hartree-Fock self-energy.")
            logger.warning(_msg.format(", ".join(sorted(offsite_used))))

        no = self.norb
        nx, ny, nz = self.lattice.shape

        # S/C matrices, (nx, ny, nz, norb^2, norb^2): whole table =
        # the reader's folded table normalised (bit-identical
        # summation order for the old class), the two folded parts
        # feed only their own slot roles, and the off-site part is
        # filtered to the density types. Grid contract: see
        # offsite.sc_matrices_from_split.
        Us, Uc = sc_matrices_from_split(
            split, _OFFSITE_DENSITY_TYPES, no, nx, ny, nz)

        # Reshape to (nvol, norb^2, norb^2) for the downstream channel solver.
        nvol = self.lattice.nvol
        Us = Us.reshape(nvol, no * no, no * no)
        Uc = Uc.reshape(nvol, no * no, no * no)

        self._myo_sc_cache = (Us, Uc)
        return self._myo_sc_cache

    def _inflate_chi0q_and_ham_general(self, chi0q_raw, ham_orig):
        """Pass chi0q through; build the full MYO S/C interaction matrices.

        This is the paramagnetic (spin-free) full-vertex general-path analogue
        of :meth:`_inflate_chi0q_and_ham`.  Unlike the reduced path,
        which collapses the vertex onto the density-density diagonal and works
        in the spin-orbital ``nd = norb * ns`` space, the MYO paramagnetic
        formalism (cond-mat/0407094 Eqs. 5/6) is purely in ORBITAL space and
        keeps the full rank-4 vertex.  Hence the working dimension here is
        ``no = self.norb`` (NOT ``self.nd``): chi0q stays orbital-only and the
        S/C matrices are ``norb^2 x norb^2`` MYO Kanamori blocks.

        chi0q is passed through UNCHANGED in its orbital-pair index order.
        ``RPA._calc_chi0q`` labels the rank-6 bare bubble as
        ``chi0[..., a, c, b, d]`` (rpa.py: ``chi0[a,c,b,d] = G[a,b] . G_rev[d,c]``);
        viewed as a ``(norb^2, norb^2)`` matrix with row ``(a,c)`` and column
        ``(b,d)`` that is ``chi0_{(mn),(mu nu)}(q) = -(T/N) sum_k G_{m mu}(k+q)
        G_{nu n}(k)``, which is exactly the order consumed by the downstream
        general-path machinery -- the S/C matrices,
        :meth:`_solve_channels_general`, :meth:`_calc_veff_general` and
        :meth:`_sigma_orbital_contract`.

        Earlier revisions applied an "RPA -> MYO" orbital-pair transpose here
        (and undid it on the way out).  That was wrong (issue #91): the
        round-trip left the public susceptibilities untouched but transposed
        ``V_eff``, so Sigma was built from the transposed bubble and came out
        wrong off the orbital diagonal.  The
        index order is now pinned by a ground truth independent of this codebase
        -- the O(U^2) self-energy of an exactly-diagonalized 3-orbital model, see
        ``tests/test_flex_sopt_index_order.py``.

        Parameters
        ----------
        chi0q_raw : ndarray
            Bare susceptibility, shape (nmat,nvol,norb,norb,norb,norb)
            (6-dim: freq, vol, 4 orbital legs) from ``RPA._calc_chi0q`` for the
            spin-free general scheme, in RPA orbital-pair convention
            ``[a,c,b,d]``, after the (size-1) spin-block dimension has been
            stripped in ``solve()``.
        ham_orig : ignored
            Present for signature parity with ``_inflate_chi0q_and_ham``; the
            general path rebuilds the interaction from the real-space
            ``self.ham_info.param_ham`` rather than the pre-inflated
            ``ham_inter_q``.

        Returns
        -------
        chi0q : ndarray
            ``chi0q_raw`` unchanged (6-dim ``(nmat,nvol,m,n,mu,nu)``, i.e. the
            native RPA ``[a,c,b,d]`` orbital-pair order).
        Us : ndarray
            MYO spin (S) interaction matrices, shape ``(nvol, norb^2, norb^2)``.
        Uc : ndarray
            MYO charge (C) interaction matrices, shape ``(nvol, norb^2, norb^2)``.

        Notes
        -----
        The S/C matrices are built via
        ``hwave.solver._sc_matrices_myo.build_sc_matrices_locality_split``
        from three ``inter_k`` dicts assembled with
        ``hwave.solver.eliashberg.vertex._build_interaction_k``: the whole (reader's folded,
        normalised) table, and its on-site and off-site parts split on the
        PRE-fold declarations (#181, Tier 1). On-site Kanamori entries give
        q-independent matrices; off-site entries give a q-DEPENDENT Hartree
        vertex V(q), so the k-array used to build ``inter_k`` must be the
        same C-ordered ``linspace(0, 2pi, n, endpoint=False)`` grid as
        chi0's FFT axis (verified element-complete against the RPA ring).
        The reshape to ``(nvol, norb^2, norb^2)`` yields the matrix-per-q
        form that the downstream channel-solver (``_solve_rpa``) consumes
        as ``ham``. Because the interaction is SCF-invariant, the matrices
        are cached across the iterations of one solve (``solve`` resets
        the cache); chi0q itself is passed straight through and so needs
        no per-iteration work here.
        """
        logger.debug(">>> FLEX._inflate_chi0q_and_ham_general")

        # RPA's _calc_chi0q labels the rank-6 bare bubble as chi0[..., a, c, b, d]
        # (rpa.py: chi0[a,c,b,d] = G[a,b]·G_rev[d,c]), i.e. as a (norb^2, norb^2)
        # matrix with row=(a,c) and col=(b,d) it is
        #     chi0_{(mn),(μν)}(q) = -(T/N) Σ_k G_{mμ}(k+q) G_{νn}(k),
        # which is ALREADY the orbital-pair order that the downstream general-path
        # machinery (MYO S/C matrices, _solve_channels_general, _calc_veff_general,
        # _sigma_orbital_contract) consumes.  No orbital-pair transpose here.
        #
        # This used to apply a `.transpose(0, 1, 4, 5, 2, 3)` "RPA→MYO" conversion.
        # That transpose was wrong (issue #91): it is invisible on the orbital
        # DIAGONAL and it cancelled out of the public chi_s/chi_c (which were
        # transposed back on the way out -- exactly so for symmetric S/C, see
        # _flex_compute_veff_general), but it transposed V_eff and hence the
        # orbital off-diagonal of Sigma.  For a density-only interaction
        # (CoulombIntra) it made the general path disagree with the reduced path
        # by ~20% of the diagonal scale while both susceptibilities still matched
        # to machine precision.  The correct index order is pinned by an exact
        # ground truth independent of this codebase: the O(U^2) self-energy of a
        # 3-orbital exactly-diagonalized model (tests/test_flex_sopt_index_order.py).
        chi0q = chi0q_raw
        # rank 6 on all pairs; rank 4 (nmat, nvol, n, n) on the same-site
        # pair space (#394), whose S/C matrices the cache then holds
        assert chi0q.ndim == 6 or (chi0q.ndim == 4 and self._pair_space is not None
                                   and chi0q.shape[-1] == self._pair_space.n)

        # The MYO S/C matrices depend only on the interaction (q-resolved for
        # off-site entries, constant over q for on-site Kanamori), never on the
        # SCF state, so build them once and cache across iterations. The chi0
        # transpose above stays OUTSIDE the cache (chi0 changes every
        # iteration).
        cache = getattr(self, "_myo_sc_cache", None)
        if cache is None:
            cache = self._build_myo_sc_cache()
        Us, Uc = cache

        # The S/C matrices are built (and cached) on the host; mirror them to
        # chi0q's backend so the downstream channel solve stays on one device.
        xp = _bk.array_module_of(chi0q)
        if xp is not np:
            Us = xp.asarray(Us)
            Uc = xp.asarray(Uc)

        return chi0q, Us, Uc

    @do_profile
    def _solve_channels_general(self, chi0q, Us, Uc):
        """Solve the spin and charge RPA channels for the general MYO path.

        In the MYO / Takimoto-Hotta-Ueda paramagnetic full-vertex convention
        (cond-mat/0407094 Eq. 4) the channel susceptibilities are

            chi_s = [I - chi0 . Us]^{-1} . chi0      (spin   channel)
            chi_c = [I + chi0 . Uc]^{-1} . chi0      (charge channel)

        i.e. the spin channel enters with a MINUS sign (it is the Stoner /
        magnetic-instability channel that diverges as chi0.Us -> I) and the
        charge channel with a PLUS sign.  This mirrors the sign discussion in
        :meth:`_build_spin_charge_vertices` for the reduced path.

        The inherited matrix solver :meth:`RPA._solve_rpa` computes
        ``[I + chi0 . ham]^{-1} . chi0``.  To realize the MYO signs we therefore
        pass ``ham_s = -Us`` (so ``+chi0.(-Us) = -chi0.Us``) and
        ``ham_c = +Uc``.  ``_solve_rpa`` accepts the orbital-space ``chi0q`` --
        a 6-dimensional array of shape ``(nmat, nvol, norb, norb, norb, norb)``
        (four orbital legs ``m,n,mu,nu``) -- and the ``(nvol, norb^2, norb^2)``
        interaction matrices directly (it reshapes chi0q to
        ``(nmat, nvol, norb^2, norb^2)`` internally), so ``Us``/``Uc`` from
        :meth:`_inflate_chi0q_and_ham_general` are used as-is.

        Parameters
        ----------
        chi0q : ndarray
            Bare susceptibility, shape ``(nmat, nvol, norb, norb, norb, norb)``
            (six dimensions: frequency, volume, and four orbital legs).
        Us : ndarray
            MYO spin (S) interaction matrices ``(nvol, norb^2, norb^2)``.
        Uc : ndarray
            MYO charge (C) interaction matrices ``(nvol, norb^2, norb^2)``.

        Returns
        -------
        chi_s : ndarray
            Spin-channel RPA susceptibility, same shape as ``chi0q``.
        chi_c : ndarray
            Charge-channel RPA susceptibility, same shape as ``chi0q``.
        """
        logger.debug(">>> FLEX._solve_channels_general")

        # _solve_rpa computes [I + chi0 ham]^-1 chi0; pass -Us / +Uc to obtain
        # chi_s = [I - chi0 Us]^-1 chi0 and chi_c = [I + chi0 Uc]^-1 chi0.
        chi_s = self._solve_rpa(chi0q, -Us)
        chi_c = self._solve_rpa(chi0q, +Uc)
        return chi_s, chi_c

    @do_profile
    def _build_spin_charge_vertices(self, ham_inflated):
        """Build spin and charge interaction vertices from inflated ham.

        The inflated ham is in reduced (nd x nd) form. We decompose it into
        spin and charge channels.

        For the Hubbard model with U on-site:
            ham_inflated has structure:
                [W_↑↑  W_↑↓]     where W_↑↑ = same-spin, W_↑↓ = cross-spin
                [W_↓↑  W_↓↓]

            Physical susceptibilities:
                chi_s = chi0 * [1 - U_s chi0]^{-1}  (spin, Stoner-enhanced)
                chi_c = chi0 * [1 + U_c chi0]^{-1}  (charge, suppressed)
            where:
                U_s = W_cross - W_same   (for Hubbard: U - 0 = U)
                U_c = W_cross + W_same   (for Hubbard: U + 0 = U)

            _solve_rpa convention: [1 + chi0 * ham]^{-1} chi0
                => ham_s = -U_s  (to get [1 - U_s chi0]^{-1})
                => ham_c = +U_c  (to get [1 + U_c chi0]^{-1})

        Parameters
        ----------
        ham_inflated : ndarray, shape (nvol, nd, nd)
            Interaction in reduced spin-orbital space.

        Returns
        -------
        ham_s : ndarray, shape (nvol, nd, nd)
            Spin channel vertex (with sign for _solve_rpa convention).
        ham_c : ndarray, shape (nvol, nd, nd)
            Charge channel vertex.
        """
        logger.debug(">>> FLEX._build_spin_charge_vertices")

        nvol = self.lattice.nvol
        norb = self.norb
        ns = self.ns
        nd = self.nd

        # ham_inflated is (nvol, nd, nd) where nd = norb * ns
        # Reshape to (nvol, ns, norb, ns, norb)
        ham_so = ham_inflated.reshape(nvol, ns, norb, ns, norb)

        # Same-spin block: (s, a) -> (s, a) same s
        # Cross-spin block: (s, a) -> (t, a) with s != t
        # Average over both spins for symmetry:
        w_same = 0.5 * (ham_so[:, 0, :, 0, :] + ham_so[:, 1, :, 1, :])
        w_cross = 0.5 * (ham_so[:, 1, :, 0, :] + ham_so[:, 0, :, 1, :])

        # U_s = w_cross - w_same (for Hubbard: U - 0 = U)
        # U_c = w_cross + w_same (for Hubbard: U + 0 = U)
        u_s = w_cross - w_same  # (nvol, norb, norb)
        u_c = w_cross + w_same  # (nvol, norb, norb)

        # For _solve_rpa [1 + chi0 * ham]^{-1} chi0:
        #   ham_s = -U_s  -> [1 - U_s chi0]^{-1} chi0  (Stoner enhancement)
        #   ham_c = +U_c  -> [1 + U_c chi0]^{-1} chi0  (charge suppression)
        # Inflate channel vertices to spin-orbital reduced space by scattering
        # onto the spin-block diagonal (Kronecker product with I_ns).
        # Bit-identical to np.einsum('kab,st->ksatb', u, I_ns), but faster.
        xp = _bk.array_module_of(ham_inflated)
        ham_s = xp.zeros((nvol, nd, nd), dtype=u_s.dtype)
        ham_c = xp.zeros((nvol, nd, nd), dtype=u_c.dtype)
        for s in range(ns):
            sl = slice(s * norb, (s + 1) * norb)
            ham_s[..., sl, sl] = -u_s
            ham_c[..., sl, sl] = u_c

        return ham_s, ham_c

    @do_profile
    def _calc_veff(self, chi0q, chi_s, chi_c, ham_inflated):
        """Compute effective FLEX interaction V_eff(q, ivn).

        V_eff = W * [3/2*chi_s + 1/2*chi_c - chi0] * W

        chi0 is subtracted exactly once: at zeroth order chi_s = chi_c = chi0,
        so the kernel reduces to chi0 and V_eff = W chi0 W reproduces the
        second-order (SOPT) bubble.  This single subtraction removes the
        double-counted second-order diagram contained in chi_s and chi_c.

        Parameters
        ----------
        chi0q : ndarray
            Bare susceptibility (inflated), shape (nfreq, nvol, nd, nd).
        chi_s : ndarray
            Spin susceptibility, same shape.
        chi_c : ndarray
            Charge susceptibility, same shape.
        ham_inflated : ndarray
            Interaction in reduced space, shape (nvol, nd, nd).

        Returns
        -------
        ndarray
            Effective interaction V_eff, shape (nfreq, nvol, nd, nd).
        """
        logger.debug(">>> FLEX._calc_veff")

        nfreq = chi0q.shape[0]
        nvol = chi0q.shape[1]
        nd = chi0q.shape[-1]

        # Reshape to matrices
        chi0q_2d = chi0q.reshape(nfreq, nvol, nd, nd)
        chi_s_2d = chi_s.reshape(nfreq, nvol, nd, nd)
        chi_c_2d = chi_c.reshape(nfreq, nvol, nd, nd)
        ham_2d = ham_inflated.reshape(nvol, nd, nd)

        # Fluctuation susceptibility.
        # FLEX kernel: 3/2 chi_s + 1/2 chi_c - chi0.  chi0 must be subtracted
        # exactly ONCE: at zeroth order chi_s = chi_c = chi0, so the kernel is
        # 3/2 chi0 + 1/2 chi0 - chi0 = chi0, giving V_eff = W chi0 W ~ U^2 (the
        # second-order bubble).  Subtracting chi0 in *both* terms would cancel
        # the O(U^0) part and lose the leading SOPT self-energy.
        fluct_chi = 1.5 * chi_s_2d + 0.5 * chi_c_2d - chi0q_2d

        # V_eff = W * fluct_chi * W
        # Use batched matmul instead of einsum for better BLAS utilization
        # W @ fluct_chi: broadcast (nvol, nd, nd) @ (nfreq, nvol, nd, nd)
        xp = _bk.array_module_of(chi0q)
        tmp = xp.matmul(ham_2d, fluct_chi)
        # tmp @ W: (nfreq, nvol, nd, nd) @ (nvol, nd, nd)
        v_eff = xp.matmul(tmp, ham_2d)

        return v_eff

    @do_profile
    def _calc_veff_general(self, chi0q, chi_s, chi_c, Us, Uc, factors=None):
        r"""Compute the full-vertex effective interaction V_eff(q, ivn) of
        the general scheme.

        The ring of the paramagnetic full-vertex interaction (MYO
        convention) is taken from THIRD order on and the exact local second
        order is added instead (spec 2026-09-08 section 2.3)::

            V(q) = 3/2 Us (chi_s - chibar) Us + 1/2 Uc (chi_c - chibar) Uc
                   + W2(chibar)

        Subtracting the bare bubble removes the whole second order from the
        two RPA channels -- what is left of them starts at third order -- and
        ``W2``, the exact local second-order kernel of
        :func:`hwave.solver.second_order.accumulate_batch`, replaces it. The
        first-order constant terms (``+3/2 Us - 1/2 Uc``) are intentionally
        EXCLUDED, like on the reduced path :meth:`_calc_veff`. For a one-band
        Hubbard interaction ``W2`` equals the second order of the
        Takimoto-Hotta-Ueda effective interaction ``3/2 Us chi_s Us + 1/2 Uc
        chi_c Uc - 1/4 (Us+Uc) chi0 (Us+Uc)`` (the kernel of H-wave 2.0.0 and
        earlier, retired by issue #253); the two differ wherever the MYO S/C
        reduction is not exact at second order (Hund/Exchange/PairHop/PairLift
        and every off-site type).

        All three susceptibilities are six-dimensional orbital-space arrays of
        shape ``(nmat, nvol, norb, norb, norb, norb)`` (four orbital legs).
        They are flattened to ``(nmat, nvol, ndx, ndx)`` matrices with
        ``ndx = norb^2`` BEFORE the matrix products, using the same flatten
        convention as the MYO S/C builder: the row index is
        ``(l1 * norb + l2)`` (``idx12``) and the column index is
        ``(l3 * norb + l4)`` (``idx34``), matching ``Us`` / ``Uc`` / ``chi0q``.
        ``Us`` / ``Uc`` are ``(nvol, ndx, ndx)`` and are broadcast over the
        frequency axis. The ring is added in the conserving pair orientation
        (:func:`_pair_transpose_into`, issue #251).

        Parameters
        ----------
        chi0q : ndarray
            Bare susceptibility, shape ``(nmat, nvol, norb, norb, norb, norb)``.
        chi_s : ndarray
            Spin-channel RPA susceptibility, same shape as ``chi0q``.
        chi_c : ndarray
            Charge-channel RPA susceptibility, same shape as ``chi0q``.
        Us : ndarray
            MYO spin (S) interaction matrices ``(nvol, norb^2, norb^2)``.
        Uc : ndarray
            MYO charge (C) interaction matrices ``(nvol, norb^2, norb^2)``.
        factors : SecondOrderFactors
            The compiled second-order factor pack
            (:func:`hwave.solver.second_order.build_factors`), host- or
            device-backed. Required; ``None`` is refused.

        On the same-site pair space (#394) the four inputs are pair
        matrices ``(nmat, nvol, n, n)`` / ``(nvol, n, n)`` in the order of
        :attr:`_pair_space`, the factors are the restricted pack, and the
        pair transpose is the permutation :attr:`_pair_tperm`; ``V_eff`` is
        then ``(nmat, nvol, n, n)`` (exact: it vanishes outside ``P x P``).

        Returns
        -------
        ndarray
            Effective interaction V_eff, shape
            ``(nmat, nvol, norb^2, norb^2)``.

        Notes
        -----
        On the host the frequencies are split over the ``HWAVE_RPA_THREADS``
        worker threads, in batches of about ``_VEFF_BATCH_BYTES`` per scratch
        array; the buffers of all the workers together hold at most ``nb``
        frequencies, so the memory statements below are upper bounds there.

        On the device the assembly runs in frequency batches of ``nb = max(1,
        nmat // 8)``, so besides ``v_eff`` itself no full-size ``(nmat, nvol, ndx,
        ndx)`` array is ever materialised -- neither ``W2`` nor any product.
        Exactly TWO ``(nb, nvol, ndx, ndx)`` temporaries are live at the peak
        (``T1``/``T2``): they are allocated once, reused across batches and
        across both channels -- every product goes through
        ``matmul(..., out=)`` rather than an expression temporary -- and then
        LENT to :func:`~hwave.solver.second_order.accumulate_batch` through
        its ``work`` argument, so the kernel allocates nothing of the batch
        shape either (its own contract: the density-slot gathers use index
        arrays, so they are copies, but only of the density rows or columns,
        at most ``1/norb`` of one batch array; the scatters write in place;
        and the boolean mask of its finiteness checkpoint is a sixteenth of
        one batch array, plus constant array-module buffering). That is the
        ``T_bytes = 2 nb nvol ndx^2 * 16`` budget of spec 2.5.
        """
        logger.debug(">>> FLEX._calc_veff_general")

        from hwave.solver.second_order import accumulate_batch
        if factors is None:
            raise ValueError('flex_second_order = "local" needs the compiled factors')
        xp = _bk.array_module_of(chi0q)
        nmat, nvol = chi0q.shape[0], chi0q.shape[1]
        tperm = None
        if chi0q.ndim == 4:
            # the same-site pair space (#394): (nmat, nvol, n, n) pair
            # matrices in the order of the pair space; the pair transpose is
            # a permutation of it
            no = None
            ndx = chi0q.shape[-1]
            tperm = xp.asarray(self._pair_tperm)
            if tperm.shape != (ndx * ndx,):
                raise ValueError("pair-space V_eff: the bubble has {} pairs but the pair "
                                 "space {}".format(ndx, int(round(tperm.size ** 0.5))))
        else:
            no = chi0q.shape[2]
            ndx = chi0q.shape[2] * chi0q.shape[3]
        # Flatten the four orbital legs to (row, col) matrices: row
        # (l1 * norb + l2), column (l3 * norb + l4) -- the pair convention
        # accumulate_batch reads its chibar in (pinned by
        # tests/test_second_order_oracle.py, which feeds it this very array).
        chi0_2d = chi0q.reshape(nmat, nvol, ndx, ndx)
        chis_2d = chi_s.reshape(nmat, nvol, ndx, ndx)
        chic_2d = chi_c.reshape(nmat, nvol, ndx, ndx)
        UsB = Us[np.newaxis]            # (1, nvol, ndx, ndx)
        UcB = Uc[np.newaxis]
        v_eff = xp.zeros((nmat, nvol, ndx, ndx), dtype=np.complex128)
        # batch length: the peak above v_eff is T_bytes = 2 * nb * nvol *
        # ndx^2 * 16 bytes (T1, T2), plus accumulate_batch's finiteness
        # mask (T_bytes / 32) and constant buffering -- see its docstring.
        nb = max(1, nmat // 8)

        def assemble(l0, l1, t1, t2):
            """V_eff of the frequencies [l0, l1) with the scratch t1, t2."""
            n = l1 - l0
            out = v_eff[l0:l1]
            # the ring from third order on:
            #   3/2 Us (chi_s - chibar) Us + 1/2 Uc (chi_c - chibar) Uc
            for chi_2d, UB, w in ((chis_2d, UsB, 1.5), (chic_2d, UcB, 0.5)):
                xp.subtract(chi_2d[l0:l1], chi0_2d[l0:l1], out=t1)
                xp.matmul(UB, t1, out=t2)
                xp.matmul(t2, UB, out=t1)
                t1 *= w
                # into the kernel's pair orientation (issue #251): the
                # transpose is copied into t2, which is free again here
                if tperm is None:
                    _pair_transpose_into(t2, t1, no)
                else:
                    xp.take(t1.reshape(n, nvol, ndx * ndx), tperm, axis=-1,
                            out=t2.reshape(n, nvol, ndx * ndx))
                out += t2
            # the exact local second order, added in place into the view.
            # The kernel borrows the SAME two buffers (sliced to this
            # batch's length, exactly like the ring products above), so
            # the whole assembly peaks at two temporaries, not four.
            accumulate_batch(out, chi0_2d[l0:l1], l0, factors, work=(t1, t2))

        def sweep(s):
            """The batches of the frequency slice s with one pair of buffers."""
            size = min(step, s.stop - s.start)
            T1 = xp.empty((size, nvol, ndx, ndx), dtype=np.complex128)
            T2 = xp.empty((size, nvol, ndx, ndx), dtype=np.complex128)
            for l0 in range(s.start, s.stop, step):
                l1 = min(s.stop, l0 + step)
                assemble(l0, l1, T1[:l1 - l0], T2[:l1 - l0])

        if xp is np:
            # worker threads over the frequencies, in batches that stay in
            # the cache (issue #391). All buffers together hold at most nb
            # frequencies. Every matrix product is the same for any split
            # (one BLAS thread), so the result does not depend on the workers.
            step = min(nb, max(1, _VEFF_BATCH_BYTES // (16 * nvol * ndx * ndx)))
            with _small_matrix_blas(xp):
                _threaded.run_slices(nmat, sweep, stack=nvol,
                                     workers=min(rpa_solve_workers(), nb // step))
        else:
            step = nb
            sweep(slice(0, nmat))
        return v_eff

    @do_profile
    def _calc_self_energy(self, green_kw, v_eff, beta):
        """Compute self-energy Sigma(k, iwn) via FFT convolution.

        Sigma(k, iwn) = T/Nk * sum_{q,m} V_eff(q, ivm) * G(k-q, iwn-ivm)

        The convolution is computed efficiently using FFT:
        1. Transform G and V_eff to (r, tau) space
        2. Multiply in (r, tau) space: Sigma(r,tau) = V(r,tau) * G(r,tau)
        3. Transform back to (k, iwn) space

        ``green_kw`` is the FULL physical Green's function (NOT the
        tail-subtracted one used for chi0q): the self-energy convolution is an
        exact cyclic frequency convolution and needs no tau-space tail
        reconstruction.

        Parameters
        ----------
        green_kw : ndarray
            Dressed Green's function, shape (nblock, nmat, nvol, nd_block, nd_block).
        v_eff : ndarray
            Effective interaction, shape (nfreq, nvol, nd, nd).
        beta : float
            Inverse temperature.

        Returns
        -------
        ndarray
            Self-energy, shape (nblock, nmat, nvol, nd_block, nd_block).
        """
        logger.debug(">>> FLEX._calc_self_energy")

        nx, ny, nz = self.lattice.shape
        nvol = self.lattice.nvol
        nmat = self.nmat
        nblock = green_kw.shape[0]
        nd_block = green_kw.shape[-1]
        nd_v = v_eff.shape[-1]
        nfreq = v_eff.shape[0]

        # The self-energy convolution Sigma(r,tau) = V_eff(r,tau) * G(r,tau)
        # requires V_eff and G to share the same imaginary-time grid, i.e. the
        # bosonic frequency count must equal the fermionic one.  A smaller
        # nfreq would silently leave tau slices at zero (n_common below), so
        # fail loudly instead of returning a wrong self-energy.
        if nfreq != nmat:
            raise ValueError(
                "FLEX self-energy requires a full bosonic frequency grid: "
                "V_eff has nfreq={} but Nmat={}".format(nfreq, nmat))

        xp = _bk.array_module_of(green_kw)
        workers = getattr(self, "fft_workers", 1)

        # --- Transform Green's function to (r, tau) space ---

        # Matsubara freq -> imaginary time for G (fermionic)
        green_flat = green_kw.reshape(nblock, nmat, nvol * nd_block * nd_block)
        green_kt = _ms.fermion_to_tau(green_flat, axis=1).reshape(
            nblock, nmat, nx, ny, nz, nd_block * nd_block)

        # k-space -> real-space for G
        green_rt = _bk.spatial_ifftn(green_kt, axes=(2, 3, 4), workers=workers
                                     ).reshape(nblock, nmat, nvol, nd_block, nd_block)

        # --- Transform V_eff to (r, tau) space ---

        # Bosonic Matsubara freq -> imaginary time
        v_flat = v_eff.reshape(nfreq, nvol * nd_v * nd_v)
        v_qt = _ms.boson_to_tau(v_flat, axis=0).reshape(
            nfreq, nx, ny, nz, nd_v * nd_v)

        # q-space -> real-space for V_eff
        v_rt = _bk.spatial_ifftn(v_qt, axes=(1, 2, 3), workers=workers
                                 ).reshape(nfreq, nvol, nd_v, nd_v)

        # --- Compute Sigma(r, tau) ---
        n_common = min(nfreq, nmat)

        # If nd_block != nd_v, each Green block only sees its own spin slot
        # of V_eff (spin-free: nd_block = norb, nd_v = norb*ns = nd)
        if nd_block != nd_v:
            # The inflated V_eff carries the (raw) chi0q block g on its spin
            # diagonal slot (g, g) (see _inflate_chi0q_and_ham), so:
            #   spin-diag (nblock == ns): Green block g pairs with slot g
            #   spin-free (nblock == 1):  both slots are identical, use slot 0
            # Sigma stays in block space (nd_block x nd_block); the spin
            # off-diagonal slots of the inflated form are exactly zero.
            norb = self.norb
            sigma_rt = xp.zeros((nblock, nmat, nvol, nd_block, nd_block),
                                dtype=np.complex128)
            for g in range(nblock):
                s = g if nblock == self.ns else 0
                sl = slice(s * norb, (s + 1) * norb)
                sigma_rt[g, :n_common] = (
                    v_rt[:n_common, :, sl, sl]
                    * green_rt[g, :n_common]
                )
        else:
            # Sigma(r,tau) = V_eff(r,tau) * G(r,tau)  (element-wise product)
            sigma_rt = xp.zeros((nblock, nmat, nvol, nd_v, nd_v),
                                dtype=np.complex128)
            sigma_rt[:, :n_common] = v_rt[:n_common] * green_rt[:, :n_common]

        # --- Transform Sigma back to (k, iwn) space ---
        nd_sig = sigma_rt.shape[-1]

        # Real-space -> k-space
        sigma_kt = _bk.spatial_fftn(
            sigma_rt.reshape(nblock, nmat, nx, ny, nz, nd_sig * nd_sig),
            axes=(2, 3, 4), workers=workers
        ).reshape(nblock, nmat, nvol * nd_sig * nd_sig)

        # Imaginary time -> Matsubara freq (fermionic)
        sigma_kw = (_ms.tau_to_fermion(sigma_kt, axis=1)
                    .reshape(nblock, nmat, nvol, nd_sig, nd_sig) * (1.0 / beta))

        return sigma_kw

    @do_profile
    def _sigma_orbital_contract(self, v_rt, green_rt):
        r"""Per-(r,tau) rank-4 orbital contraction.

        Implements the orbital part of MYO (cond-mat/0407094) Eq. 3::

            Sigma_{mn} = sum_{mu,nu} V_{(mu m),(nu n)} G_{mu nu}

        Parameters
        ----------
        v_rt : ndarray, shape (nfreq, nvol, norb^2, norb^2)
            MYO vertex in (r, tau).  The last two axes flatten the orbital
            pairs (mu, m) [row] and (nu, n) [col], i.e.
            ``v_rt.reshape(..., norb, norb, norb, norb)`` has axes
            (freq, vol, mu, m, nu, n).
        green_rt : ndarray, shape (nblock, nfreq, nvol, norb, norb)
            Green's function in (r, tau), last two axes (mu, nu).

        Returns
        -------
        ndarray, shape (nblock, nfreq, nvol, norb, norb)
            Self-energy in (r, tau), last two axes (m, n).

        A ``v_rt`` on the same-site pair space (``(nfreq, nvol, n, n)``,
        #394) is contracted by :meth:`_sigma_contract_pairs`.
        """
        xp = _bk.array_module_of(green_rt)
        nfreq, nvol = v_rt.shape[0], v_rt.shape[1]
        no = green_rt.shape[-1]
        if v_rt.shape[-1] != no * no:
            # V on the same-site pair space (#394)
            return self._sigma_contract_pairs(v_rt, green_rt)
        v6 = v_rt.reshape(nfreq, nvol, no, no, no, no)   # (f, r, mu, m, nu, n)
        # Sigma[g,f,r,m,n] = sum_{mu,nu} v6[f,r,mu,m,nu,n] * green_rt[g,f,r,mu,nu]
        return xp.einsum('frumvn,gfruv->gfrmn', v6, green_rt)

    def _sigma_contract_pairs(self, v_rt, green_rt):
        r""":meth:`_sigma_orbital_contract` with ``V`` on the pair space
        ``P`` (#394): ``v_rt`` is ``(nfreq, nvol, n, n)``, row ``i`` the pair
        ``(mu_i, m_i) = P[i]`` and column ``j`` the pair ``(nu_j, n_j) =
        P[j]`` of the kernel orientation. Every pair outside ``P`` carries
        ``V = 0``, so the full sum reduces to::

            Sigma_{mn} = sum_{i: m_i = m} sum_{j: n_j = n}
                         V_{ij} G_{mu_i nu_j}

        computed for each pair of sites as a matrix-vector product, row
        ``(m, n)`` and column ``(mu, nu)``, which touches every element of
        ``V`` once (:func:`hwave.solver.pair_space.self_energy_blocks`). The
        frequency (first) axis of ``V`` is cut into at most
        ``_SIGMA_PAIR_PIECES`` pieces of about ``_SIGMA_PAIR_PIECE_BYTES``
        or more, which bounds the gathered copy of a large ``V``."""
        xp = _bk.array_module_of(green_rt)
        ps = self._pair_space
        no = green_rt.shape[-1]
        if ps is None or v_rt.shape[-1] != ps.n or ps.norb != no:
            raise ValueError("pair-space self-energy: V has {} pairs, the pair space {}"
                             .format(v_rt.shape[-1], None if ps is None else ps.n))
        blocks = self._pair_sigma_blocks(xp)
        nblock, nfreq, nvol = green_rt.shape[:3]
        v_flat = v_rt.reshape(nfreq, nvol, ps.n * ps.n)
        g_flat = green_rt.reshape(nblock, nfreq, nvol, no * no)
        sigma = xp.zeros((nblock, nfreq, nvol, no * no), dtype=np.complex128)
        pieces = min(self._SIGMA_PAIR_PIECES,
                     max(1, v_rt.size * 16 // self._SIGMA_PAIR_PIECE_BYTES))
        step = max(1, -(-nfreq // pieces))
        for start in range(0, nfreq, step):
            sl = slice(start, start + step)
            for orb, elem in blocks:
                if orb.shape[-1] == 1:
                    # one-orbital sites: a product for each pair of sites
                    o = orb[..., 0]
                    sigma[:, sl][..., o] = (v_flat[sl].take(elem[..., 0, 0], axis=2)
                                            * g_flat[:, sl].take(o, axis=3))
                    continue
                # (f, r, s, t, mn, uv) @ (f, r, s, t, uv, g)
                x = xp.matmul(v_flat[sl].take(elem, axis=2),
                              xp.moveaxis(g_flat[:, sl].take(orb, axis=3), 0, -1))
                sigma[:, sl][..., orb] = xp.moveaxis(x, -1, 0)
        return sigma.reshape(nblock, nfreq, nvol, no, no)

    #: the largest number of pieces of the frequency axis of ``V`` in
    #: :meth:`_sigma_contract_pairs`, and the size below which ``V`` is not cut
    #: further (many small pieces are slow on a device)
    _SIGMA_PAIR_PIECES = 16
    _SIGMA_PAIR_PIECE_BYTES = 2 ** 24

    def _pair_sigma_blocks(self, xp):
        """:func:`hwave.solver.pair_space.self_energy_blocks` of the pair
        space as ``xp`` arrays, built and moved to the device once per
        solve."""
        cached = self._pair_sigma_index
        if (cached is None or cached[0] is not self._pair_space
                or cached[1] != xp.__name__):
            from hwave.solver.pair_space import self_energy_blocks
            blocks = [(xp.asarray(orb), xp.asarray(elem))
                      for orb, elem in self_energy_blocks(self._pair_space)]
            cached = self._pair_sigma_index = (self._pair_space, xp.__name__, blocks)
        return cached[2]

    @do_profile
    def _calc_self_energy_general(self, green_kw, v_eff, beta):
        r"""Compute Sigma(k, iwn) for the general (full-vertex) FLEX path.

        Implements MYO (cond-mat/0407094) Eq. 3::

            Sigma_{mn}(k, iwn)
              = T/Nk * sum_{q,iv} sum_{mu,nu}
                       V_{(mu m),(nu n)}(q, iv) G_{mu nu}(k-q, iwn-iv)

        The frequency/momentum FFT transport (G -> (r,tau), V -> (r,tau),
        per-(r,tau) combine, then back to (k, iwn)) is IDENTICAL to the reduced
        :meth:`_calc_self_energy`; see that method for the derivation.  The ONLY
        difference is the per-(r,tau) combine step: the reduced path uses an
        element-wise Hadamard ``V * G``, whereas here it is the rank-4 orbital
        contraction :meth:`_sigma_orbital_contract`.

        Because the general path is pure-orbital (``nd_block == nd_v == norb``),
        the spin-inflation branch of the reduced method is not needed and is
        dropped.

        Parameters
        ----------
        green_kw : ndarray, shape (nblock, nmat, nvol, norb, norb)
            Dressed Green's function (orbital axes (mu, nu)).
        v_eff : ndarray, shape (nfreq, nvol, norb^2, norb^2)
            MYO effective interaction; last two axes flatten the orbital pairs
            (mu, m) [row] and (nu, n) [col].
        beta : float
            Inverse temperature.

        Returns
        -------
        ndarray, shape (nblock, nmat, nvol, norb, norb)
            Self-energy (orbital axes (m, n)).
        """
        logger.debug(">>> FLEX._calc_self_energy_general")

        nx, ny, nz = self.lattice.shape
        nvol = self.lattice.nvol
        nmat = self.nmat
        nblock = green_kw.shape[0]
        norb = green_kw.shape[-1]
        ndx = v_eff.shape[-1]   # = norb^2
        nfreq = v_eff.shape[0]

        # Shared with _calc_self_energy: V_eff and G must share the imaginary-
        # time grid (bosonic freq count == fermionic), else tau slices would be
        # silently left at zero.  Fail loudly.
        if nfreq != nmat:
            raise ValueError(
                "FLEX self-energy requires a full bosonic frequency grid: "
                "V_eff has nfreq={} but Nmat={}".format(nfreq, nmat))

        workers = getattr(self, "fft_workers", 1)

        # --- Transform Green's function to (r, tau) space ---
        # (transport identical to _calc_self_energy)
        green_flat = green_kw.reshape(nblock, nmat, nvol * norb * norb)
        green_kt = _ms.fermion_to_tau(green_flat, axis=1).reshape(
            nblock, nmat, nx, ny, nz, norb * norb)
        green_rt = _bk.spatial_ifftn(green_kt, axes=(2, 3, 4), workers=workers
                                     ).reshape(nblock, nmat, nvol, norb, norb)

        # --- Transform V_eff to (r, tau) space ---
        # (transport identical to _calc_self_energy)
        v_flat = v_eff.reshape(nfreq, nvol * ndx * ndx)
        v_qt = _ms.boson_to_tau(v_flat, axis=0).reshape(
            nfreq, nx, ny, nz, ndx * ndx)
        v_rt = _bk.spatial_ifftn(v_qt, axes=(1, 2, 3), workers=workers
                                 ).reshape(nfreq, nvol, ndx, ndx)

        # --- Compute Sigma(r, tau): rank-4 orbital contraction (the only new
        # bug-prone step; the rest is reused transport). ---
        sigma_rt = self._sigma_orbital_contract(v_rt, green_rt)

        # --- Transform Sigma back to (k, iwn) space ---
        # (transport identical to _calc_self_energy)
        sigma_kt = _bk.spatial_fftn(
            sigma_rt.reshape(nblock, nmat, nx, ny, nz, norb * norb),
            axes=(2, 3, 4), workers=workers
        ).reshape(nblock, nmat, nvol * norb * norb)

        sigma_kw = (_ms.tau_to_fermion(sigma_kt, axis=1)
                    .reshape(nblock, nmat, nvol, norb, norb) * (1.0 / beta))

        return sigma_kw

    # Relative deviation max|Sigma(k, i w) - Sigma(k, -i w)^dag| / max|Sigma|
    # of a seed above which loading it warns (issue #281). A converged
    # archive of the Hermitian problem carries round-off; one written
    # without the projection may carry a slowly decaying remnant (~1e-5 was
    # reported) or sit on a symmetry-broken, non-causal branch (O(0.1)).
    SIGMA_SEED_ASYMMETRY_WARN = 1.0e-3
    # Final relative deviation of a run WITHOUT the projection above which
    # the end of solve warns: a converged run of the Hermitian problem is
    # symmetric to round-off, so 1e-6 is far above noise and far below the
    # symmetry-broken branch.
    SIGMA_UNPROJECTED_WARN = 1.0e-6
    _BROKEN_BRANCH_NOTE = (
        "a run without flex_sigma_hermitian_projection past the bare Stoner instability can "
        "converge to a symmetry-broken, non-causal fixed point that is "
        "not the self-energy of this Hermitian problem")

    # The final self-energy is reported as non-causal when the largest
    # eigenvalue of (Sigma - Sigma^dag)/2i at w_n > 0 exceeds this fraction
    # of max|Sigma| (issue #433). Causal solutions have a negative value,
    # which tends to 0 with the frequency cutoff, the interaction and the
    # weight of the least correlated orbital; a direction without any
    # self-energy gives rounding, about 1e-15 relative; the anti-Hermitian
    # rounding removed in one SCF update was at most 7e-9 (Nmat up to 16384).
    # The non-causal self-energies seen have 2e-3 to 1.
    SIGMA_CAUSALITY_RTOL = 1.0e-8

    def _check_final_causality(self, sigma):
        """End-of-solve diagnostic (issue #433): record the largest
        eigenvalue of ``(Sigma - Sigma^dag) / 2i`` at ``w_n > 0`` in
        ``self.sigma_max_im_eigenvalue`` and warn when it is positive beyond
        rounding. Like every diagnostic it must not fail a solve: a failure
        is logged and recorded as NaN."""
        from hwave.solver import flex_mixing as _fm
        try:
            with _small_matrix_blas(_bk.array_module_of(sigma)):
                value, scale = _fm.max_im_eigenvalue(sigma)
        except Exception as exc:          # diagnostics only
            logger.warning("FLEX: the causality check of the final self-energy was "
                           "skipped (%s: %s)", type(exc).__name__, exc)
            self.sigma_max_im_eigenvalue = float("nan")
            return
        self.sigma_max_im_eigenvalue = value
        if not np.isfinite(value):
            self.sigma_max_im_eigenvalue = float("nan")
            logger.warning("FLEX: the final self-energy is not finite; its causality could not "
                           "be checked")
        elif value > self.SIGMA_CAUSALITY_RTOL * scale:
            logger.warning(
                "FLEX: the final self-energy is not causal: the largest eigenvalue of "
                "(Sigma - Sigma^dag)/2i at positive Matsubara frequencies is {:.3e} (max|Sigma| = "
                "{:.3e}), and it must not be positive. This is not a physical solution, whatever "
                "the residual is. Start from the self-energy of a causal run at a higher "
                "temperature (sigma_init) and lower the temperature in steps{}.".format(
                    value, scale, "; mixing_scheme = \"linear\" may also avoid it"
                    if self.mixing_scheme == "anderson" else ""))
        else:
            logger.info("FLEX: largest eigenvalue of (Sigma - Sigma^dag)/2i at positive "
                        "Matsubara frequencies {:.3e} (causal)".format(value))

    @staticmethod
    def _sigma_deviation(sigma):
        from hwave.solver import flex_mixing as _fm
        if isinstance(sigma, _fm.SplitState):
            return max(_fm.frequency_hermitian_deviation(sigma.static)[1],
                       _fm.frequency_hermitian_deviation(sigma.fluct)[1],
                       _fm.frequency_hermitian_deviation(sigma.fluct, static=sigma.static)[1])
        return _fm.frequency_hermitian_deviation(sigma)[1]

    def _sigma_deviation_guarded(self, sigma, what):
        """The diagnostic deviation, which must never fail a solve: any
        failure (e.g. device memory exhausted after convergence) is logged
        and reported as NaN."""
        try:
            return self._sigma_deviation(sigma)
        except Exception as exc:          # diagnostics only
            logger.warning("FLEX: the Sigma(k, i w) = Sigma(k, -i w)^dag check of the %s was "
                           "skipped (%s: %s)", what, type(exc).__name__, exc)
            return float("nan")

    def _project_sigma_seed(self, sigma):
        """Project a warm-start seed (an array, or a Phase B SplitState)
        onto ``Sigma(k, i w) = Sigma(k, -i w)^dag`` (issue #281). The seed
        is only the starting point of the iteration, so a large asymmetry
        is reported loudly but not refused. With the projection off the
        seed is used as is, and only a large asymmetry is reported."""
        from hwave.solver import flex_mixing as _fm
        rel = self._sigma_deviation_guarded(sigma, "seed")
        self.sigma_seed_hermitian_deviation = rel
        far = rel > self.SIGMA_SEED_ASYMMETRY_WARN
        if not self.flex_sigma_hermitian_projection:
            if far:
                logger.warning(
                    "FLEX: sigma_init violates Sigma(k, i w) = Sigma(k, -i w)^dag by a relative "
                    "deviation of {:.3e} (> {:.0e}) and is used as is "
                    "(flex_sigma_hermitian_projection = false); {}".format(
                        rel, self.SIGMA_SEED_ASYMMETRY_WARN, self._BROKEN_BRANCH_NOTE))
            return sigma
        # in place: the seed arrays are this solve's own copies
        if isinstance(sigma, _fm.SplitState):
            out = _fm.project_split_state(sigma, inplace=True)
        else:
            out = _fm.project_frequency_hermitian_inplace(sigma)
        msg = ("FLEX: sigma_init projected onto Sigma(k, i w) = Sigma(k, -i w)^dag "
               "(relative deviation removed {:.3e})".format(rel))
        if far:
            logger.warning(msg + "; the seed is not the self-energy of this Hermitian problem "
                           "(threshold {:.0e}): {}".format(self.SIGMA_SEED_ASYMMETRY_WARN,
                                                           self._BROKEN_BRANCH_NOTE))
        else:
            logger.info(msg)
        return out

    def _log_sigma_projection_summary(self, sigma):
        """End-of-solve diagnostic: the largest deviation the projection
        removed, or -- with the projection off -- a warning when the final
        self-energy is not symmetric (issue #281)."""
        if self.flex_sigma_hermitian_projection:
            logger.info("FLEX: sigma Hermitian projection: largest relative deviation "
                        "removed in one update {:.3e}".format(self.sigma_hermitian_removed_max))
            return
        rel = self._sigma_deviation_guarded(sigma, "final self-energy")
        self.sigma_final_hermitian_deviation = rel
        if rel > self.SIGMA_UNPROJECTED_WARN:
            logger.warning(
                "FLEX: the final self-energy violates Sigma(k, i w) = Sigma(k, -i w)^dag by a "
                "relative deviation of {:.3e} (> {:.0e}); {}. Repeat the run with "
                "flex_sigma_hermitian_projection = true.".format(
                    rel, self.SIGMA_UNPROJECTED_WARN, self._BROKEN_BRANCH_NOTE))

    def _project_sigma_update(self, sigma, iteration):
        """Project the mixed self-energy (an array, or a Phase B SplitState)
        onto ``Sigma(k, i w) = Sigma(k, -i w)^dag`` (issue #281); see
        :mod:`hwave.solver.flex_mixing` for where the relation is exact.
        The relative deviation removed is logged (debug) and its running
        maximum kept in ``self.sigma_hermitian_removed_max``."""
        from hwave.solver import flex_mixing as _fm
        # in place, one frequency pair at a time (a few single-frequency
        # temporaries): the mixed iterate is a fresh array that no mixer
        # history references yet
        if isinstance(sigma, _fm.SplitState):
            _, (_, rel) = _fm.project_frequency_hermitian_inplace(sigma.fluct, with_deviation=True)
            _fm.project_frequency_hermitian_inplace(sigma.static)
            out = sigma
        else:
            out, (_, rel) = _fm.project_frequency_hermitian_inplace(sigma, with_deviation=True)
        logger.debug("  sigma Hermitian projection: relative deviation removed "
                     "{:.3e} (iteration {})".format(rel, iteration))
        self.sigma_hermitian_removed_max = max(
            getattr(self, "sigma_hermitian_removed_max", 0.0), rel)
        return out

    def _calc_convergence(self, sigma_old, sigma_new):
        """Calculate convergence criterion for self-energy.

        Parameters
        ----------
        sigma_old : ndarray
            Previous self-energy.
        sigma_new : ndarray
            New self-energy.

        Returns
        -------
        float
            Relative difference |sigma_new - sigma_old| / |sigma_new|.
        """
        xp = _bk.array_module_of(sigma_new)
        diff = float(xp.linalg.norm(sigma_new - sigma_old))
        norm = float(xp.linalg.norm(sigma_new))
        if norm < 1.0e-30:
            return diff
        return diff / norm

    #: the output notice of the spin-orbital bond FLEX (#270), without and
    #: with the bond archive
    _SO_OUTPUT_INFO = (
        "spin-orbital bond FLEX: chi0q and chiq are the channel-0 blocks of chibar_B and chi_B "
        "of the last SCF iteration; the bond-resolved arrays are written only with "
        "longitudinal_bond_output_full = true.")
    _SO_OUTPUT_INFO_ARCHIVE = (
        "spin-orbital bond FLEX: chi0q and chiq are the channel-0 blocks of chibar_B and chi_B "
        "of the last SCF iteration; the bond archive holds chi_B of the final Green function.")

    def _save_so_bond_archive(self, paths, green_members, payload, so_prov, run_members=None):
        """Write green.npz and the spin-orbital bond archive as one companion
        pair (#270): green.npz goes to a temporary name next to its target,
        the archive writer
        (:func:`hwave.solver.so_bond_archive.write_so_bond_archive`) renames
        it over ``paths["green"]`` once its own temporary index is written,
        then renames the index over ``paths["longitudinal_bond"]``. The
        temporary green file is removed here whatever happens (a failed
        removal is one WARNING and never hides the original exception).
        ``paths`` is the mapping the output paths were validated with;
        ``run_members`` the run members of a run that computed on the device
        (``None`` on the host)."""
        from hwave.solver import so_bond_archive
        from hwave.solver.eliashberg.bond_io import _tmp_name
        adm = self._so_admission
        green_path, path = paths["green"], paths["longitudinal_bond"]
        compiled = self.ham_info.so_context.compiled
        types = sorted({str(t) for t in np.asarray(compiled.records["type"]).reshape(-1)})
        scalars = dict(norb_phys=int(compiled.norb_phys), nd=int(adm.plan.nd),
                       nmat=int(self.nmat), B=int(adm.geom.B),
                       cell_shape=np.array(self.lattice.shape, dtype=np.int64),
                       beta=float(1.0 / self.T),
                       types=np.array(types, dtype=so_bond_archive.TYPES_DTYPE))
        # block_layout is written by the archive itself (its slot layout)
        provenance = {k: v for k, v in so_prov.items() if k != "block_layout"}
        momentum = dict(momentum_convention=MOMENTUM_CONVENTION, wavevector_unit=self.kvec,
                        wavevector_index=self.wavenum_table)
        green_tmp = _tmp_name(green_path)

        def commit_companion():
            os.replace(green_tmp, green_path)

        try:
            with open(green_tmp, "wb") as fh:
                np.savez(fh, **green_members)
            with self._traced("archive_write"):
                so_bond_archive.write_so_bond_archive(
                    path, chi_w=payload.chi_w, gamma_b=payload.gamma_b,
                    block_layout=adm.layout, output_layout=adm.archive.layout,
                    sector_map=adm.sector_map, scalars=scalars, provenance=provenance,
                    green_file=os.path.relpath(green_path, os.path.dirname(path)),
                    momentum=momentum, scf_converged=bool(self.scf_converged),
                    extra_members=payload.pole_members, commit_companion=commit_companion,
                    log=logger, run_members=run_members)
        finally:
            try:
                os.remove(green_tmp)
            except FileNotFoundError:
                pass
            except BaseException as exc:  # noqa: B036 - logged, never masks the original
                logger.warning(so_bond_archive.T_CLEANUP_FAILED.format(name=green_tmp,
                                                                       error=exc))
        logger.info("save_results: save green in file {}".format(green_path))
        logger.info("save_results: save the spin-orbital bond archive in file {} (layout {})"
                    .format(path, adm.archive.layout))

    #: the pairing outputs of longitudinal_bond_pairing (written by
    #: eliashberg.bond_io under their flex_bond._DEFAULT_FILES names)
    _PAIRING_OUTPUTS = ("eliashberg_bond_singlet", "eliashberg_bond_triplet",
                        "eigenvalue_bond_singlet", "eigenvalue_bond_triplet",
                        "gap_bond_singlet", "gap_bond_triplet")

    @staticmethod
    def _output_artifacts(info_outputfile):
        """``[(label, path)]`` of every file a FLEX run can write, made from
        ``info_outputfile`` and the default names only (no solver state, so
        it serves objects built with ``__new__`` and every configuration):
        energy; chi0q, chiq, sigma and green (``.npz`` appended as numpy
        does); chiq_s and chiq_c (written under their default names when not
        configured); the bond archive and its two sidecar ``.npy`` files; the
        six pairing files. A value that is not a string is taken as
        ``str(value)`` (``None`` is skipped), as the writers do. The
        temporary files of the spin-orbital bond archive and of the pairing
        outputs have random names and are not listed."""
        from hwave.solver import flex_bond
        path_to_output = info_outputfile.get("path_to_output", "output")
        artifacts = []

        def add(label, name, npz):
            # a non-string name is written under str(name), as
            # flex_bond.resolve_output_paths and the pairing writer do
            if name is None:
                return None
            path = os.path.join(str(path_to_output), str(name))
            if npz:
                path = npz_path(path)
            artifacts.append(("[file.output] {}".format(label), path))
            return path

        if "energy" in info_outputfile:
            add("energy", info_outputfile["energy"], False)
        for key in ("chi0q", "chiq", "sigma", "green"):
            if key in info_outputfile:
                add(key, info_outputfile[key], True)
        for key in ("chiq_s", "chiq_c"):
            add(key, info_outputfile.get(key, key), True)
        bond = add("longitudinal_bond",
                   info_outputfile.get("longitudinal_bond",
                                       flex_bond._DEFAULT_FILES["longitudinal_bond"]), True)
        if bond is not None:
            # the sidecar layout: <stem>_chi_s_w.npy / <stem>_chi_c_w.npy
            # next to the archive (see save_results)
            base = os.path.basename(bond)
            stem = base[:-4] if base.endswith(".npz") else base
            for member in ("chi_s_w", "chi_c_w"):
                artifacts.append(("[file.output] longitudinal_bond ({})".format(member),
                                  os.path.join(os.path.dirname(bond),
                                               "{}_{}.npy".format(stem, member))))
        for key in FLEX._PAIRING_OUTPUTS:
            add(key, info_outputfile.get(key, flex_bond._DEFAULT_FILES[key]),
                key in flex_bond._NPZ_ARTIFACTS)
        return artifacts

    # the pairing files are not listed: they are written under str(value)
    _output_name_keys = ("energy", "chi0q", "chiq", "chiq_s", "chiq_c",
                         "sigma", "green", "longitudinal_bond")

    def check_output_paths(self, info_outputfile, print_check=None):
        """Raise ValueError when an output file name
        (``_output_name_keys``) or ``[file.output] scf_status`` is not a
        string, when the status file is the same file as another output
        of the run, or when two outputs this configuration writes are the
        same file. FLEX writes no ``print_check`` file: the argument is
        accepted and ignored. Also reads ``[file.output] chi_full`` (#394) into :attr:`chi_full`; a
        value that is not a boolean is refused here, before any work."""
        # the bond archive name is used only when the archive is written
        bond_archive = (getattr(self, "longitudinal_bond_output_full", False)
                        and self.max_iter > 0)
        check_output_names(info_outputfile,
                           [key for key in self._output_name_keys
                            if key != "longitudinal_bond" or bond_archive])
        artifacts = self._output_artifacts(info_outputfile)
        check_scf_status_path(info_outputfile, artifacts)
        written = {"[file.output] " + key
                   for key in self._phase_b_active_outputs(info_outputfile)}
        if getattr(self, "longitudinal_bond_output_layout", "npz") == "sidecar":
            written |= {"[file.output] longitudinal_bond ({})".format(member)
                        for member in ("chi_s_w", "chi_c_w")
                        if "[file.output] longitudinal_bond" in written}
        check_distinct_outputs([(label, path) for label, path in artifacts
                                if label in written])
        self.chi_full = _chi_full_flag(info_outputfile)

    def _plain_zero_steps(self):
        """Whether the last solve of this object completed with zero steps
        and without ``flex_hartree_fock`` and ``longitudinal_bond_channels``:
        such a run has no result other than the status file."""
        return (bool(self._scf_record_valid)
                and not bool(getattr(self, "_phase_b_active", False))
                and int(self.scf_iterations) == 0)

    def _save_scf_status(self, info_outputfile):
        """Write the convergence status file of the last solve of this
        object. Nothing is written when no solve of this object completed."""
        if not self._scf_record_valid:
            return
        from hwave.results.status import (FLEX_PLAIN_RESIDUAL_DEFINITION,
                                          FLEX_RESIDUAL_DEFINITION)
        phase_b = bool(getattr(self, "_phase_b_active", False))
        if phase_b:
            parts = (self.scf_sigma_residual, self.scf_green_residual,
                     self.scf_component_residual)
            parts = [float(r) for r in parts]
            # the largest of the three, or NaN when any of them is not finite
            residual = (max(parts) if all(np.isfinite(r) for r in parts)
                        else float("nan"))
            definition = FLEX_RESIDUAL_DEFINITION
        else:
            residual = self.scf_residual
            definition = FLEX_PLAIN_RESIDUAL_DEFINITION
        write_scf_status(
            info_outputfile, solver_name="FLEX", converged=self.scf_converged,
            residual=residual, eps=float(self.eps), iterations=self.scf_iterations,
            iteration_max=self.max_iter, residual_definition=definition,
            sigma_max_im_eigenvalue=self.sigma_max_im_eigenvalue, log=logger)

    @do_profile
    def save_results(self, info_outputfile, green_info):
        """Save FLEX calculation results.

        Parameters
        ----------
        info_outputfile : dict
            Output file configuration.
        green_info : dict
            Calculation results.
        """
        logger.info("Save FLEX results")
        # the [file.output] scf_status name: refused before anything is written
        self.check_output_paths(info_outputfile)
        path_to_output = info_outputfile["path_to_output"]
        # #88: the fingerprint and state members of a spin-orbital run,
        # merged into green and sigma; the Green digest is that of the array
        # written to green.npz
        so_prov = {}
        # the marker of a spinful run. spin_orbital (#83) goes on every
        # archive of an enable_spin_orbital run and on no other: a
        # spin-resolved (9-column) Transfer (#323) takes the same spinful
        # route but is not a spin-orbital run (physical orbital indices, no
        # spin-orbital provenance), and marks its chi0q / chiq with
        # spin_resolved instead, as RPA does
        _spinful_run = bool(getattr(self, "_so_spinful", False))
        _ham_info = getattr(self, "ham_info", None)
        so_mark = ({"spin_orbital": True}
                   if _spinful_run and getattr(_ham_info, "enable_spin_orbital", False)
                   else {})
        chi_mark = so_mark or (
            {"spin_resolved": True}
            if _spinful_run and spin_orbital.spin_resolved_one_body(_ham_info) else {})
        # the chi0q / chiq provenance: the same members, with the digest and
        # the state point (mu, density) of the last map's Green function,
        # from which they were built
        so_prov_map = so_prov
        # green.npz of an on-site run names that digest too: the binding
        # between its final-state Green function and the run's chi0q / chiq
        so_green_map = {}
        so_adm = getattr(self, "_so_admission", None) if getattr(self, "_so_bond", False) \
            else None
        if (getattr(self, "_so_spinful", False)
                and getattr(self, "_so_state", None) is not None
                and green_info.get("green") is not None):
            self._so_fp_green = fingerprint.green_digest(
                green_info["green"], fingerprint.GREEN_LAYOUT)
            # no last-map digest only when no map ran (IterationMax = 0), and
            # then chi0q / chiq are not written
            assert self._so_fp_green_map is not None or self.max_iter == 0
            if so_adm is not None:
                from hwave.solver import so_bond_archive
                label = so_bond_archive.PRODUCER_LABEL
                so_prov = self._so_provenance("flex_so_bond", label, bond=so_adm.bond_inputs)
                # the bond block layout of the run ("dense" or "sz_packed");
                # the S_z sector map itself is not written on these outputs
                so_prov["block_layout"] = np.asarray(so_adm.layout, dtype="<U16")
                so_prov_map = (self._so_provenance("flex_so_bond", label,
                                                   bond=so_adm.bond_inputs,
                                                   fp_green=self._so_fp_green_map,
                                                   state=self._so_state_map)
                               if self._so_fp_green_map is not None else {})
                if so_prov_map:
                    so_prov_map["block_layout"] = so_prov["block_layout"]
            else:
                label = "hwave FLEX (spin-orbital)"
                so_prov = self._so_provenance("flex_so_onsite", label)
                so_prov_map = {}
                if self._so_fp_green_map is not None:
                    so_prov_map = self._so_provenance("flex_so_onsite", label,
                                                      fp_green=self._so_fp_green_map,
                                                      state=self._so_state_map)
                    so_green_map = {"fp_green_map": np.str_(self._so_fp_green_map)}
            if self._hf_dc is not None:
                # every archive of the run says from which reference its
                # static self-energy was measured
                from hwave.solver import hf_double_counting
                dc_members = dict(hf_double_counting.record_members(self._hf_dc),
                                  fp_hf_dc=np.str_(self._hf_dc.digest()))
                for members in (so_prov, so_prov_map):
                    if members:
                        members.update(dc_members)
        # the spin-orbital bond archive (#270): written when the run admitted
        # one AND its final susceptibility pass left the payload; the one
        # predicate of the green commit and of the archive write. The payload
        # leaves green_info before any write, so a failed write cannot leak it
        so_payload = green_info.pop("so_bond_archive", None)
        # the run members of a spin-orbital bond run that computed on the
        # device (#270); empty on every other run, whose outputs keep their
        # member sets
        so_run = dict(getattr(self, "_so_run_members", None) or {}) if so_adm is not None \
            else {}
        so_archive = (so_adm is not None and so_adm.archive is not None
                      and so_payload is not None)
        # the compact pair-space layout of the chi results (#394): set by a
        # restricted solve without chi_full (see chi_pair_space)
        chi_ps = getattr(self, "chi_pair_space", None)
        pair_meta = _pair_space_members(chi_ps) if chi_ps is not None else {}
        if chi_ps is not None:
            for key in ("chi0q", "chiq_s", "chiq_c"):
                arr = green_info.get(key)
                if arr is not None and (np.ndim(arr) != 4
                                        or tuple(np.shape(arr)[-2:]) != (chi_ps.n, chi_ps.n)):
                    raise ValueError(
                        "save_results: green_info[{!r}] of shape {} is not the pair-space "
                        "block of {} pairs this solve produced".format(
                            key, np.shape(arr), chi_ps.n))
            if getattr(self, "chi_full", False):
                logger.warning(
                    "save_results: [file.output] chi_full was not known when the solve ran "
                    "(hwave.qlms.run reads it before the solve, through check_output_paths); "
                    "the chi archives are written in the compact pair-space layout")
        if (so_adm is not None and self.max_iter > 0
                and ("chi0q" in info_outputfile or "chiq" in info_outputfile)):
            logger.info(FLEX._SO_OUTPUT_INFO_ARCHIVE if so_archive
                        else FLEX._SO_OUTPUT_INFO)
        if (so_adm is not None and not self.longitudinal_bond_output_full
                and "longitudinal_bond" in info_outputfile):
            from hwave.solver import so_bond_archive
            logger.info(so_bond_archive.T_ARCHIVE_KEY_IGNORED)
        _pb = getattr(self, "_phase_b_active", False)
        _bond_static = {}
        _last_map_omitted = False
        _paths = {}
        if _pb:
            # backstop of the output-path validation (spec 4.2); the spin-
            # orbital bond run writes green and the archive to its paths
            _paths = self.validate_output_paths(info_outputfile, path_to_output)
            _bond_static = {k: v for k, v in green_info.items()
                            if str(k).startswith("longitudinal_bond_")
                            and not str(k).endswith("_w")
                            and k not in ("longitudinal_bond_S", "longitudinal_bond_C")}
            if "chiq_s" not in green_info and "chiq" not in green_info:
                _last_map_omitted = True
                # the spin-orbital bond run with output_full said so once,
                # at its admission (so_bond_archive.T_NO_ARCHIVE_ITER0)
                if not (so_adm is not None and self.longitudinal_bond_output_full):
                    logger.info("save_results: no map was executed (IterationMax=0); the "
                                "last-map archives chi0q, chiq_s, chiq_c, chiq and the bond "
                                "archive are omitted.")

        # the convergence status of a plain run of zero steps, its only
        # result: after every refusal above, so a refused save leaves no file
        # behind. Every other run writes it after its last output (below)
        if self._plain_zero_steps():
            self._save_scf_status(info_outputfile)
            if scf_status_file_name(info_outputfile) != "":
                logger.info("save_results: no SCF step was performed; only the "
                            "convergence status is written.")
            else:
                logger.info("save_results: no SCF step was performed; nothing is "
                            "written ([file.output] scf_status is disabled).")
            return

        self._init_wavevec()

        # FLEX never applies the matsubara_frequency filter to its outputs
        # (unlike RPA.solve): every stored frequency axis is the full nmat
        # grid, so the metadata must describe that grid -- writing the
        # restricted user option (self.freq_index) would make the strict
        # hwave_sc loader reject a valid file.
        full_freq_index = np.arange(self.nmat)
        if not self._keeps_full_grid():
            logger.warning(
                "matsubara_frequency is restricted or reordered, but FLEX does "
                "not apply it to its outputs; the option is ignored.")

        # Stage 3: IR-native files replace the uniform-grid freq_index with
        # the sparse-node schema (design ir-matsubara-stage3.md Sec. 3).
        # freq_index is OMITTED on purpose -- its positional uniform-grid
        # semantics would lie about a node-resolved axis. (getattr: tests
        # drive save_results on __new__-built stubs without __init__.)
        ir_native = (getattr(self, "use_ir", False)
                     and not getattr(self, "write_densified", True))

        def _freq_meta(statistics):
            if not ir_native:
                return {"freq_index": full_freq_index}
            ax = self._ir_axF if statistics == "F" else self._ir_axB
            return {"matsubara_basis": "ir",
                    "frequency_grid": "sparse_ir_nodes",
                    "ir_freq_n": ax.freq_n,
                    "ir_beta": ax.beta,
                    "ir_wmax": ax.wmax,
                    "ir_tol": ax.eps,
                    "ir_L": ax.L,
                    "ir_statistics": ax.statistics}

        # Save physical observables (particle number, spin, chemical potential)
        # as a plain-text energy file, mirroring UHFr/UHFk.  In fixed-mu mode
        # the NCond line is the mu-N single point for the given mu.
        if "energy" in info_outputfile:
            physics = green_info.get("physics", getattr(self, "physics", None))
            if physics is None:
                logger.warning("save_results: no physics data to write to "
                               "'{}'".format(info_outputfile["energy"]))
            else:
                file_name = os.path.join(path_to_output,
                                         info_outputfile["energy"])
                with open(file_name, "w") as fw:
                    fw.write("NCond = {}\n".format(physics["NCond"]))
                    fw.write("Sz = {}\n".format(physics["Sz"]))
                    # the transverse components exist only for the
                    # spin-orbital run (#83), as in UHFk's energy file
                    for key in ("Sx", "Sy"):
                        if key in physics:
                            fw.write("{} = {}\n".format(key, physics[key]))
                    fw.write("ChemicalPotential = {}\n".format(physics["mu"]))
                logger.info("save_results: save energy in file {}".format(
                    file_name))

        # Save chi0q
        if "chi0q" in info_outputfile and not _last_map_omitted:
            file_name = os.path.join(path_to_output, info_outputfile["chi0q"])
            # coeff_tail provenance (issue #80): the tail correction changes
            # chi0q at O(1); record the producing value. On the IR path the
            # uniform-grid tail machinery is BYPASSED (aa = 0.0 if self.use_ir
            # in solve(); the fermionic basis carries the 1/(i w) tail
            # exactly), so the configured value was never applied -- omit the
            # key rather than claim a correction that did not happen. This
            # covers IR-native AND densified-IR output. (getattr: tests drive
            # save_results on __new__-built stubs without __init__.)
            from hwave.solver.rpa import TAIL_ENDPOINT_CONVENTION
            tail_meta = ({} if getattr(self, "use_ir", False)
                         else {"coeff_tail": getattr(self, "coeff_tail", 0.0),
                               # endpoint convention marker (issue #134)
                               "tail_endpoint": TAIL_ENDPOINT_CONVENTION})
            chi0_extra = (self._provenance_block("last_map")
                          if getattr(self, "_phase_b_active", False) else {})
            np.savez(file_name,
                     chi0q=green_info["chi0q"],
                     **chi0_extra,
                     # full grid size: lets consumers locate the zero bosonic
                     # frequency (index nmat//2) unambiguously (run
                     # provenance only on IR-native files)
                     nmat=self.nmat,
                     momentum_convention=MOMENTUM_CONVENTION,
                     wavevector_unit=self.kvec,
                     wavevector_index=self.wavenum_table,
                     # FLEX chi0q comes from the same spin-block-ordered RPA
                     # internals; tag it so the chi0q consumers (RPA read_chi0q,
                     # hwave_sc _load_chi0q) accept the file in SO mode.
                     index_convention=spin_orbital.INDEX_CONVENTION,
                     **tail_meta,
                     **_freq_meta("B"),
                     **_scheme_stamp(self),
                     # #83: the spin-orbital marker, written ONLY by a
                     # spin-orbital run (a non-spin-orbital archive keeps its
                     # member set); hwave_sc requires it in spin-orbital
                     # flex mode -- index_convention alone is on every file.
                     # A spin-resolved Transfer writes spin_resolved (#323)
                     **chi_mark,
                     **so_prov_map,
                     **so_run,
                     **pair_meta)
            logger.info("save_results: save chi0q in file {}".format(file_name))

        # Save susceptibilities (spin and charge channels separately for
        # Eliashberg). The chi_convention tag tells the downstream consumer
        # (_load_flex_susceptibilities / _compute_vertices_flex) how to
        # interpret the array layout: "myo" marks the general full-vertex
        # path's orbital-pair shape (nd = norb^2), "kuroki" the reduced path's
        # spin-orbital shape (nd = norb*ns). (The two builders' S/C VALUES
        # were unified by the #113 adjudication; the tag remains a layout /
        # provenance discriminator.)
        #
        # sc_vertex_version records which S/C vertex content the run used, so
        # a downstream Eliashberg run cannot silently pair these
        # susceptibilities with vertices from a different adjudication.
        # Version 2 = the #113 exact-diagonalization values (Hund / Exchange /
        # Ising corrected); files without the field predate #113. Version 3 =
        # version 2 with every off-site row on the bond of its Transfer row
        # (#232; version 2 put it on the opposite bond).
        common_meta = dict(nmat=self.nmat,
                           wavevector_unit=self.kvec,
                           wavevector_index=self.wavenum_table,
                           chi_convention=("spin_orbital" if self._so_spinful
                                           else "myo" if self._flex_general
                                           else "kuroki"),
                           sc_vertex_version=3,
                           # Fourier-sign provenance (issue #133): q labels
                           # follow the documented e^{+iqR} convention
                           momentum_convention=MOMENTUM_CONVENTION,
                           **_freq_meta("B"),
                           **_scheme_stamp(self))
        if self._flex_general:
            # Self-describing index-order marker for the ORBITAL-PAIR files
            # only: their axes are the pairs (a,c) and (b,d), stored in that
            # order. It lets the reader tell these files from pre-fix general
            # outputs, which stored the same arrays orbital-pair TRANSPOSED
            # under the same "myo" tag and are otherwise indistinguishable, and
            # makes any future layout change fail fast instead of being
            # silently misread.
            #
            # Deliberately NOT stamped on reduced files: those axes are
            # spin-orbital (s*norb + a), not four orbital legs -- the loader has
            # to extract a spin block before the array becomes an orbital-pair
            # object at all (see eliashberg.io._expand_flex_chi). Calling them "acbd" would
            # be false machine-readable metadata. The reader accepts
            # marker-less "kuroki" files; only "myo" requires the marker.
            common_meta["chi_orbital_layout"] = "acbd"
            # the compact pair-space block (#394) replaces the layout value
            # and adds the pair list
            common_meta.update(pair_meta)
        if getattr(self, "_phase_b_active", False):
            common_meta.update(self._provenance_block("last_map"))
        if self._onsite_pole is not None:
            # issue #397: the final on-site iterate past the static RPA pole,
            # on the chiq archives only and only then, so a stable run's
            # outputs are unchanged
            common_meta.update(self._onsite_pole.npz_members())

        _bond_into_chiq_s = {}
        if _bond_static:
            if "chiq" in info_outputfile:
                logger.info("save_results: the static longitudinal_bond_* keys are written "
                            "into the combined chiq archive")
            else:
                _bond_into_chiq_s = _bond_static
                logger.info("save_results: no combined chiq archive is configured; the "
                            "static longitudinal_bond_* keys (charge channel included) are "
                            "written into the chiq_s archive")
        if "chiq_s" in green_info:
            file_name = os.path.join(path_to_output,
                                     info_outputfile.get("chiq_s", "chiq_s"))
            np.savez(file_name, chiq_s=green_info["chiq_s"], **common_meta,
                     **_bond_into_chiq_s)
            logger.info("save_results: save chiq_s in file {}".format(file_name))

        if "chiq_c" in green_info:
            file_name = os.path.join(path_to_output,
                                     info_outputfile.get("chiq_c", "chiq_c"))
            np.savez(file_name, chiq_c=green_info["chiq_c"], **common_meta)
            logger.info("save_results: save chiq_c in file {}".format(file_name))

        if "chiq" in info_outputfile and not _last_map_omitted:
            file_name = os.path.join(path_to_output, info_outputfile["chiq"])
            save_dict = dict(**common_meta)
            save_dict.update(_bond_static)
            if "chiq_s" in green_info:
                save_dict["chiq_s"] = green_info["chiq_s"]
            if "chiq_c" in green_info:
                save_dict["chiq_c"] = green_info["chiq_c"]
            if self._so_spinful and "chiq" in green_info:
                # the single antisymmetrized spinful channel (#83)
                save_dict["chiq"] = green_info["chiq"]
                save_dict["index_convention"] = spin_orbital.INDEX_CONVENTION
            if self._so_spinful:
                # the marker of this spinful run (see chi0q above)
                save_dict.update(chi_mark)
                save_dict.update(so_prov_map)
                save_dict.update(so_run)
            np.savez(file_name, **save_dict)
            logger.info("save_results: save chiq in file {}".format(file_name))

        # Save self-energy
        if "sigma" in info_outputfile:
            file_name = os.path.join(path_to_output, info_outputfile["sigma"])
            # #167: no _scheme_stamp() here -- sigma/green are outside the
            # spec's listed npz-stamp scope (deliberate, not an omission).
            # #181 follow-up: the flex_second_order kernel provenance pair
            # is added separately below via _second_order_members(), since
            # a warm-started seed needs it (see read_init).
            sigma_extra = {}
            if getattr(self, "_phase_b_active", False):
                sigma_extra = dict(sigma_convention="split",
                                   sigma_static=green_info.get("sigma_static"),
                                   sigma_fluct=green_info.get("sigma_fluct"),
                                   **self._provenance_block("final_state"))
                from hwave.solver import hf_double_counting
                sigma_extra.update(hf_double_counting.record_members(self._hf_dc))
            if self._so_spinful:
                sigma_extra["index_convention"] = spin_orbital.INDEX_CONVENTION
                sigma_extra.update(so_mark)
                sigma_extra.update(so_prov)
                sigma_extra.update(so_run)
            np.savez(file_name,
                     sigma=green_info.get("sigma"),
                     **sigma_extra,
                     wavevector_unit=self.kvec,
                     wavevector_index=self.wavenum_table,
                     cell_shape=np.array(self.lattice.shape),
                     momentum_convention=MOMENTUM_CONVENTION,
                     # bond placement of issue #232 (see read_init)
                     sc_vertex_version=np.int64(3),
                     **_freq_meta("F"),
                     **self._second_order_members())
            logger.info("save_results: save sigma in file {}".format(file_name))

        # Save Green's function
        if "green" in info_outputfile:
            file_name = os.path.join(path_to_output, info_outputfile["green"])
            # #167: no _scheme_stamp() here -- sigma/green are outside the
            # spec's listed npz-stamp scope (deliberate, not an omission).
            # #181 follow-up: the flex_second_order kernel provenance pair
            # is added separately below via _second_order_members(), since
            # a warm-started seed needs it (see read_init).
            green_extra = {}
            if ir_native:
                # native-only provenance key (the densified green.npz key
                # set stays unchanged -- design R-S3-2)
                green_extra["cell_shape"] = np.array(self.lattice.shape)
            if getattr(self, "_phase_b_active", False):
                green_extra.update(self._provenance_block("final_state"))
            if self._so_spinful:
                # the layout of the stored array (the canonical Green layout
                # of the archive checks) and the spin-orbital marker
                green_extra["index_convention"] = spin_orbital.INDEX_CONVENTION
                green_extra["green_layout"] = fingerprint.GREEN_LAYOUT
                green_extra.update(so_mark)
                green_extra.update(so_prov)
                green_extra.update(so_green_map)
                green_extra.update(so_run)
            green_members = dict(
                green=green_info.get("green"),
                wavevector_unit=self.kvec,
                wavevector_index=self.wavenum_table,
                # temperature provenance (issue #86): the Eliashberg
                # consumer rebuilds the Matsubara grid from its own
                # beta and validates it against this field, so a file
                # from a different temperature fails fast instead of
                # silently corrupting the pair bubble
                beta=1.0 / self.T,
                momentum_convention=MOMENTUM_CONVENTION,
                # bond placement of issue #232 (checked by the
                # Eliashberg consumers, hwave.solver.eliashberg.vertex.check_placement_stamp)
                sc_vertex_version=np.int64(3),
                **green_extra,
                **_freq_meta("F"),
                **self._second_order_members())
            if so_archive:
                # written with the archive, as its companion
                self._save_so_bond_archive(_paths, green_members, so_payload, so_prov,
                                           run_members=so_run or None)
            elif so_adm is not None:
                # the spin-orbital bond run writes to the validated path
                np.savez(_paths["green"], **green_members)
                logger.info("save_results: save green in file {}".format(_paths["green"]))
                # an earlier archive naming this green file is left in place
                # (never removed): say so once
                from hwave.solver import flex_bond, so_bond_archive
                so_bond_archive.warn_stale_index(
                    flex_bond.resolve_output_paths(info_outputfile, path_to_output,
                                                   ("longitudinal_bond",))["longitudinal_bond"],
                    _paths["green"], logger)
            else:
                np.savez(file_name, **green_members)
                logger.info("save_results: save green in file {}".format(file_name))

        # Dedicated bond archive (spec 4.2, longitudinal_bond_output_full)
        if _pb and "longitudinal_bond_chi_s_w" in green_info:
            file_name = os.path.join(path_to_output,
                                     info_outputfile.get("longitudinal_bond",
                                                         "longitudinal_bond.npz"))
            chi_s_w = green_info["longitudinal_bond_chi_s_w"]
            chi_c_w = green_info["longitudinal_bond_chi_c_w"]
            layout = getattr(self, "longitudinal_bond_output_layout", "npz")
            logger.info("save_results: writing the dynamic bond archive {} (%.3f GiB of "
                        "channel data, layout {})".format(file_name, layout),
                        2 * chi_s_w.nbytes / 1024 ** 3)
            # every archive member EXCEPT the schema stamp and the two big
            # channel susceptibilities: the two are written inside the index
            # npz (default) or, under the sidecar layout, as separate
            # memory-mappable .npy files next to it (issue #205)
            tail_members = dict(
                S_bond=green_info["longitudinal_bond_S"],
                C_bond=green_info["longitudinal_bond_C"],
                norb=np.int64(self.norb),
                freq_axis=np.str_("bosonic l -> 2l - nmat"),
                beta=1.0 / self.T,
                T=self.T,
                nmat=self.nmat,
                cell_shape=np.array(self.lattice.shape),
                momentum_convention=MOMENTUM_CONVENTION,
                wavevector_unit=self.kvec,
                wavevector_index=self.wavenum_table,
                index_order=green_info["longitudinal_bond_index_order"],
                delta_r=green_info["longitudinal_bond_delta_r"],
                reverse=green_info["longitudinal_bond_reverse"],
                types=green_info["longitudinal_bond_types"],
                **_bond_static,
                **self._provenance_block("last_map"),
                **self._second_order_members())
            if layout == "sidecar":
                # the sidecar basenames next to the index: the index basename
                # with .npz replaced by _<member>.npy (post-processing resolves
                # them relative to the index's directory)
                base = os.path.basename(file_name)
                stem = base[:-4] if base.endswith(".npz") else base
                s_base = "{}_chi_s_w.npy".format(stem)
                c_base = "{}_chi_c_w.npy".format(stem)
                out_dir = os.path.dirname(file_name)
                # np.save writes a plain, memory-mappable .npy array
                np.save(os.path.join(out_dir, s_base), chi_s_w)
                np.save(os.path.join(out_dir, c_base), chi_c_w)
                np.savez(file_name,
                         # 3: rows filed on the bond of their Transfer rows (#232)
                         bond_archive_schema=np.int64(3),
                         bond_archive_layout=np.str_("sidecar"),
                         chi_s_w_file=np.str_(s_base),
                         chi_c_w_file=np.str_(c_base),
                         **tail_members)
            else:
                # the default single-file archive: every pre-existing member
                # keeps its exact positional order and bond_archive_layout is
                # APPENDED last, so the ordered prefix has the member order of
                # the archive written before the layout field existed (issue #205)
                np.savez(file_name,
                         # 3: rows filed on the bond of their Transfer rows (#232)
                         bond_archive_schema=np.int64(3),
                         chi_s_w=chi_s_w,
                         chi_c_w=chi_c_w,
                         **tail_members,
                         bond_archive_layout=np.str_("npz"))
            logger.info("save_results: save the bond archive in file {}".format(file_name))

        # In-process pairing (spec 7): AFTER every FLEX artifact, in its own
        # guarded block -- a failure here never costs the FLEX outputs.
        if getattr(self, "_pairing_controls", None) is not None:
            from hwave.solver.eliashberg import bond_io as eliashberg_bond_io
            eliashberg_bond_io.write_pairing_outputs(self, info_outputfile, green_info,
                                                     path_to_output)

        # the convergence status: LAST, after every output above, so a save
        # that fails part-way leaves no status file claiming a completed run
        # next to missing or stale outputs
        self._save_scf_status(info_outputfile)
