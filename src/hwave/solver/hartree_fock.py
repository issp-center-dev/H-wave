"""The Hartree-Fock (mean-field) kernel shared by UHFk and FLEX
(GitHub issue #181, Tier 3 Phase B; spec
docs/superpowers/specs/2026-09-06-flex-bond-sigma-phase-b-181-design.md,
section 2.2).

Two pure functions carry the interaction part of ``UHFk._make_ham_inter``
and ``UHFk._make_ham`` (spin-major layout; UHFk's ``enable_spin_orbital``
mode calls them on the virtual spin-block frame of
:mod:`hwave.solver.spin_orbital` and maps the result back, #83):

* :func:`build_interaction_tables` -- the raw pre-fold interaction dict ->
  per-type reversal-symmetrised real-space coefficient tables and the
  ``(2, 2, 2, 2)`` spin tables, plus a ``discarded`` report of every entry
  the per-type semantics drop (UHFk ignores it, FLEX refuses on it);
* :func:`accumulate_hf` -- the Hartree (+ Fock) contributions of every
  type added IN PLACE, in the original order and with the original
  expressions, onto the caller's ``(nvol, 2*norb, 2*norb)`` accumulator
  (UHFk starts it from the transfer Hamiltonian, FLEX from zero), so
  UHFk's per-iteration Hamiltonian is bit-identical to the pre-refactor
  code (tests/test_hartree_fock_kernel.py carries that code verbatim).

The FLEX-side density evaluator of the same spec lives here too
(:func:`equal_time_density`, section 2.1).

The module also holds the one Fermi function of the solvers and what the
chemical-potential searches build on it:

* :func:`masked_fermi` -- the overflow-guarded distribution (UHFk, RPA,
  FLEX, hwave_sc and the density evaluator above call it);
* :func:`masked_fermi_delta_n` -- the particle-number counter and its
  derivative, the function ``RPA._find_mu`` and hwave_sc root-find;
* :func:`polish_mu_root` -- the Newton polish of a root of that counter.
"""
from collections import namedtuple
from dataclasses import dataclass

import numpy as np

from . import backend as _bk
from .kgrid import fold_rvec, reverse_fft_axes
from ..qlmsio import wan90

InteractionTables = namedtuple("InteractionTables",
                               ["inter_table", "spin_table", "discarded"])

# The fixed type order of UHFk's interaction loop (accumulate_hf) and of
# the discarded report.
HF_TYPE_ORDER = ("CoulombIntra", "CoulombInter", "Hund", "Ising",
                 "PairLift", "Exchange", "PairHop")

class NonFiniteError(FloatingPointError):
    """A numerical checkpoint found a non-finite value (spec section 6)."""


def is_hermitian_batch(a, rel=1e-10):
    """``(ok, err)`` for a batch ``(..., n, n)``: ``err = max|a - a^dag|``
    relative to ``max(1, max|a|)``; ``ok`` iff ``err <= rel``."""
    a = np.asarray(a)
    err = float(np.max(np.abs(a - np.conj(np.swapaxes(a, -1, -2)))))
    scale = max(1.0, float(np.max(np.abs(a)))) if a.size else 1.0
    err = err / scale
    return (err <= rel), err


def _reverse_closed(tab_r):
    """``(V + V_ba(-r)^*) / 2`` -- UHFk's reversal/Hermitian symmetrisation."""
    tba = np.conjugate(
        np.transpose(
            reverse_fft_axes(tab_r, (0, 1, 2)),
            (0, 1, 2, 4, 3)
        )
    )
    return (tab_r + tba) / 2


def build_interaction_tables(param_ham, norb, shape):
    """UHFk's ``_make_ham_inter`` (normal mode) as a pure function.

    Returns :class:`InteractionTables`; ``inter_table[type]`` is ``None``
    for an absent type. The ambiguous aggregate ``Coulomb`` +
    ``CoulombIntra``/``CoulombInter`` case raises ``ValueError`` (UHFk's
    wrapper turns it into its legacy ``logger.error`` + ``SystemExit``).
    ``discarded`` lists, in :data:`HF_TYPE_ORDER` and insertion order,
    every declared entry the per-type semantics drop -- today the
    ``CoulombIntra`` entries that are not ``r = 0, a == b``.
    """
    nx, ny, nz = shape
    inter_table = {}
    spin_table = {}
    discarded = []

    def _zeros():
        return np.zeros((nx, ny, nz, norb, norb), dtype=np.complex128)

    if 'Coulomb' in param_ham.keys():
        if ('CoulombIntra' in param_ham.keys()
                or 'CoulombInter' in param_ham.keys()):
            raise ValueError(
                "Coulomb cannot be specified together with "
                "CoulombIntra or CoulombInter")
        coulomb_intra, coulomb_inter = wan90.split_coulomb(
            param_ham["Coulomb"])
        uab_r = _zeros()
        vab_r = _zeros()
        for (irvec, orbvec), v in coulomb_intra.items():
            uab_r[(*fold_rvec(irvec, shape), *orbvec)] += v
        for (irvec, orbvec), v in coulomb_inter.items():
            vab_r[(*fold_rvec(irvec, shape), *orbvec)] += v
        inter_table["CoulombIntra"] = uab_r  # r=0 component
        spin_table["CoulombIntra"] = np.zeros((2, 2, 2, 2), dtype=int)
        spin_table["CoulombIntra"][0, 1, 1, 0] = 1
        spin_table["CoulombIntra"][1, 0, 0, 1] = 1
        inter_table["CoulombInter"] = _reverse_closed(vab_r)
        spin_table["CoulombInter"] = np.zeros((2, 2, 2, 2), dtype=int)
        spin_table["CoulombInter"][0, 0, 0, 0] = 1
        spin_table["CoulombInter"][1, 1, 1, 1] = 1
        spin_table["CoulombInter"][0, 1, 1, 0] = 1
        spin_table["CoulombInter"][1, 0, 0, 1] = 1
    else:
        inter_table["CoulombIntra"] = None
        inter_table["CoulombInter"] = None
        if 'CoulombIntra' in param_ham.keys():
            uab_r = _zeros()
            for (irvec, orbvec), v in param_ham["CoulombIntra"].items():
                alpha, beta = orbvec
                if irvec == (0, 0, 0) and alpha == beta:
                    uab_r[(*fold_rvec(irvec, shape), *orbvec)] += v
                else:
                    discarded.append(("CoulombIntra", tuple(irvec),
                                      tuple(orbvec), v))
            inter_table["CoulombIntra"] = uab_r
            spin_table["CoulombIntra"] = np.zeros((2, 2, 2, 2), dtype=int)
            spin_table["CoulombIntra"][0, 1, 1, 0] = 1
            spin_table["CoulombIntra"][1, 0, 0, 1] = 1
        if 'CoulombInter' in param_ham.keys():
            vab_r = _zeros()
            for (irvec, orbvec), v in param_ham["CoulombInter"].items():
                vab_r[(*fold_rvec(irvec, shape), *orbvec)] += v
            inter_table["CoulombInter"] = _reverse_closed(vab_r)
            spin_table["CoulombInter"] = np.zeros((2, 2, 2, 2), dtype=int)
            spin_table["CoulombInter"][0, 0, 0, 0] = 1
            spin_table["CoulombInter"][1, 1, 1, 1] = 1
            spin_table["CoulombInter"][0, 1, 1, 0] = 1
            spin_table["CoulombInter"][1, 0, 0, 1] = 1
    if 'Hund' in param_ham.keys():
        jab_r = _zeros()
        for (irvec, orbvec), v in param_ham["Hund"].items():
            jab_r[(*fold_rvec(irvec, shape), *orbvec)] += v
        inter_table["Hund"] = -_reverse_closed(jab_r)
        spin_table["Hund"] = np.zeros((2, 2, 2, 2), dtype=int)
        spin_table["Hund"][0, 0, 0, 0] = 1
        spin_table["Hund"][1, 1, 1, 1] = 1
    else:
        inter_table["Hund"] = None
    if 'Ising' in param_ham.keys():
        jab_r = _zeros()
        for (irvec, orbvec), v in param_ham["Ising"].items():
            jab_r[(*fold_rvec(irvec, shape), *orbvec)] += v
        inter_table["Ising"] = _reverse_closed(jab_r)
        spin_table["Ising"] = np.zeros((2, 2, 2, 2), dtype=int)
        spin_table["Ising"][0, 0, 0, 0] = 1
        spin_table["Ising"][1, 1, 1, 1] = 1
        spin_table["Ising"][0, 1, 1, 0] = -1
        spin_table["Ising"][1, 0, 0, 1] = -1
    else:
        inter_table["Ising"] = None
    if 'PairLift' in param_ham.keys():
        jab_r = _zeros()
        for (irvec, orbvec), v in param_ham["PairLift"].items():
            jab_r[(*fold_rvec(irvec, shape), *orbvec)] += v
        inter_table["PairLift"] = _reverse_closed(jab_r)
        spin_table["PairLift"] = np.zeros((2, 2, 2, 2), dtype=int)
        spin_table["PairLift"][0, 0, 1, 1] = 1
        spin_table["PairLift"][1, 1, 0, 0] = 1
    else:
        inter_table["PairLift"] = None
    if 'Exchange' in param_ham.keys():
        jab_r = _zeros()
        for (irvec, orbvec), v in param_ham["Exchange"].items():
            jab_r[(*fold_rvec(irvec, shape), *orbvec)] += v
        inter_table["Exchange"] = -_reverse_closed(jab_r)
        spin_table["Exchange"] = np.zeros((2, 2, 2, 2), dtype=int)
        spin_table["Exchange"][0, 1, 0, 1] = 1
        spin_table["Exchange"][1, 0, 1, 0] = 1
    else:
        inter_table["Exchange"] = None
    if 'PairHop' in param_ham.keys():
        jab_r = _zeros()
        for (irvec, orbvec), v in param_ham["PairHop"].items():
            jab_r[(*fold_rvec(irvec, shape), *orbvec)] += v
        inter_table["PairHop"] = _reverse_closed(jab_r)
        spin_table["PairHop"] = np.zeros((2, 2, 2, 2), dtype=int)
        spin_table["PairHop"][0, 1, 1, 0] = 1
        spin_table["PairHop"][1, 0, 0, 1] = 1
    else:
        inter_table["PairHop"] = None

    return InteractionTables(inter_table, spin_table, tuple(discarded))


def sz_breaking_types(inter_table, spin_table):
    """The interaction types whose mean-field terms change S_z.

    Read from the raw tables of :func:`build_interaction_tables`, before
    any block mask. :func:`accumulate_hf` adds, for a nonzero spin-table
    entry ``spin[p, q, r, w]``, a Hartree term to ``H^{p w}`` driven by
    ``G^{q r}`` and a Fock term to ``H^{p r}`` driven by ``G^{q w}`` (the
    PairHop terms use the same index pairs through the conjugated G). Both
    conserve S_z exactly when the two spin labels written first carry the
    same total S_z as the two written last, ``p + q == r + w`` with the
    labels 0 (up) and 1 (down). An entry with ``p + q != r + w`` maps a
    Green function onto a spin-off-diagonal element that a spin-diagonal
    (fixed-2Sz) state cannot sustain, and the 2Sz block mask of UHFk
    removes it (today only PairLift: ``spin[0, 0, 1, 1]``).

    Returns the names, in :data:`HF_TYPE_ORDER`, of the types with a
    nonzero coefficient table and such a spin entry.
    """
    found = []
    for name in HF_TYPE_ORDER:
        table = inter_table.get(name)
        if table is None or not np.any(table != 0):
            continue
        p, q, r, w = np.nonzero(spin_table[name])
        if np.any(p + q != r + w):
            found.append(name)
    return found


def accumulate_hf(out, rho_so_r, inter_table, spin_table, shape, *,
                  include_fock, debug=None):
    """Add the Hartree (+ Fock) mean-field terms of every type onto ``out``
    IN PLACE (UHFk's ``_make_ham`` interaction loop, normal mode, verbatim
    expressions and order). ``rho_so_r`` is the real-space equal-time
    density ``(nvol, 2, norb, 2, norb)``, ``rho[r, s, a, t, b] =
    <c^dag_{s a}(r) c_{t b}(0)>`` (UHFk's ``Green``: the creation operator
    in the cell displaced by ``r``, so ``<c^dag_a(0) c_b(R)>`` is
    ``rho[-R]``); ``out`` is
    ``(nvol, 2*norb, 2*norb)`` complex128. Returns ``out``."""
    nx, ny, nz = shape
    nvol = int(nx * ny * nz)
    gab_r = rho_so_r
    norb_inter = gab_r.shape[2]
    nd = 2 * norb_inter
    nd_virt = nd
    gbb = np.diagonal(gab_r, axis1=2, axis2=4)[0, :, :, :]
    ham = out
    for type in ['CoulombIntra', 'CoulombInter', 'Hund', 'Ising', 'PairLift', 'Exchange']:
        if inter_table[type] is not None:
            if debug is not None:
                debug(type)
            jab_r = inter_table[type].reshape(nvol, norb_inter, norb_inter)
            spin = spin_table[type]
            hh0 = np.einsum('uvb, suvt -> stb', gbb, spin)
            hh1 = np.einsum('rab, stb -> rsta', jab_r, hh0)
            hh2 = np.einsum('rsta, ab -> rsatb', hh1, np.eye(norb_inter, norb_inter))
            hh3 = np.sum(hh2, axis=0)  # shape: (2, norb_inter, 2, norb_inter)
            hh3_nd = np.broadcast_to(hh3.reshape(nd, nd), (nvol, nd, nd))
            ham += hh3_nd
            if include_fock:
                hh4 = np.einsum('rab, rubva, sutv -> rsatb', jab_r, gab_r, spin, optimize=True)
                hh5 = np.fft.ifftn(hh4.reshape(nx, ny, nz, nd_virt, nd_virt), axes=(0, 1, 2), norm='forward')
                ham -= hh5.reshape(nvol, nd, nd)
    for type in ['PairHop']:
        if inter_table[type] is not None:
            if debug is not None:
                debug(type)
            jab_r = inter_table[type].reshape(nvol, norb_inter, norb_inter)
            spin = spin_table[type]
            if include_fock:
                hh1 = np.einsum('rvbua, suvt -> rsbta', np.conjugate(gab_r), spin)
                hh2 = np.einsum('rvbua, sutv -> rsbta', np.conjugate(gab_r), spin)
                hh3 = np.einsum('rab, rsbta -> rsatb', jab_r, (hh1 - hh2))
                hh4 = np.fft.ifftn(hh3.reshape(nx, ny, nz, nd_virt, nd_virt), axes=(0, 1, 2), norm='forward')
            else:
                hh1 = np.einsum('rvbua, suvt -> rsbta', np.conjugate(gab_r), spin)
                hh3 = np.einsum('rab, rsbta -> rsatb', jab_r, hh1)
                hh4 = np.fft.ifftn(hh3.reshape(nx, ny, nz, nd_virt, nd_virt), axes=(0, 1, 2), norm='forward')
            ham += hh4.reshape(nvol, nd, nd)
    return out


# =============================================================================
# The Fermi function, the particle-number counter and the mu polish
# =============================================================================

def masked_fermi(t, mu, ev, ene_cutoff=1.0e2):
    """Fermi function ``1 / (1 + exp((ev - mu) / t))`` with an overflow
    guard: an entry with ``(ev - mu) / t > ene_cutoff`` is exactly zero
    and never reaches ``exp``.

    An entry exactly at the cutoff is evaluated,
    ``1 / (1 + exp(ene_cutoff))``, and a NaN argument gives NaN: NaN is
    not beyond the cutoff, so it is not replaced by zero. Both are what
    the UHFr expression ``where(x > ene_cutoff, 0, 1 / (exp(x) + 1))``
    gives; unlike it, entries beyond the cutoff are masked before
    ``exp``, so they raise no overflow warning.

    ``ev`` is a NumPy or a CuPy array; the result is an array of the same
    module. ``ene_cutoff`` is the caller's: UHFk and RPA pass the
    ``ene_cutoff`` of the input file; the dressed Green function of FLEX
    and hwave_sc use 100.
    """
    xp = _bk.array_module_of(ev)
    w = (ev - mu) / t
    beyond = w > ene_cutoff
    w1 = xp.where(beyond, 0.0, w)
    v1 = 1.0 / (1.0 + xp.exp(w1))
    return xp.where(beyond, 0.0, v1)


def masked_fermi_delta_n(w, T, mu, target, ene_cutoff):
    """delta_n(mu) = sum over ALL (block, k, band) entries of the masked
    Fermi factor, minus ``target`` -- the exact counter ``RPA._find_mu``
    root-finds (a PLAIN sum: no k normalization, no spin factor; the
    caller pre-halves the target for spin-free) -- and its exact
    analytic derivative sum f(1-f)/T under the IDENTICAL mask. At the
    mask boundary the neglected derivative term is O(exp(-ene_cutoff)),
    far below every tolerance in use (#160 spec, Change 1).
    """
    f = masked_fermi(T, mu, w, ene_cutoff)
    n = float(np.sum(f).real) - target
    dn = float(np.sum(f * (1.0 - f)).real / T)
    return n, dn


def polish_mu_root(delta_n_and_deriv, mu_root, bracket=None, max_iter=3):
    """Transactional Newton polish of a mu root (#160 spec, Change 1).

    Accepts a candidate ONLY on a strictly smaller finite residual, so
    it can never return a worse root than ``mu_root``. Guards: zero/
    non-finite derivative, non-finite candidate, non-finite candidate
    residual, optional bracket clipping, ``max_iter`` rounds. Module
    level (not a closure) so the guard branches are unit-testable with
    synthetic counters.
    """
    best_mu = float(mu_root)
    n, dn = delta_n_and_deriv(best_mu)
    best_r = abs(n)
    if not np.isfinite(best_r):
        return best_mu
    for _ in range(max_iter):
        if best_r == 0.0:
            break
        if not (np.isfinite(dn) and dn > 0.0):
            break
        cand = best_mu - n / dn
        if not np.isfinite(cand):
            break
        if bracket is not None:
            cand = min(max(cand, bracket[0]), bracket[1])
        n_c, dn_c = delta_n_and_deriv(cand)
        r = abs(n_c)
        if np.isfinite(r) and r < best_r:
            best_mu, best_r, n, dn = cand, r, n_c, dn_c
        else:
            break
    return best_mu


# =============================================================================
# The Heff-referenced equal-time density (spec section 2.1)
# =============================================================================

@dataclass(frozen=True)
class DensityResult:
    """The projected (exactly Hermitian) real-space equal-time density
    ``rho_r[r, a, b] = <c^dag_a(r) c_b(0)>`` (per spin, per cell; the same
    orientation as UHFk's ``Green``), its
    reciprocal-space form reconstructed from the projected ``rho_r``, and
    the per-spin particle number ``n_per_spin = Nvol * Re Tr rho_r(0)``.
    Arrays are private, non-aliased and read-only.

    ``hermitian_deviation`` is the relative Frobenius deviation of
    ``rho_ab(r) = conj(rho_ba(-r))`` measured BEFORE the projection -- the
    quantity :func:`equal_time_density` compares against ``sym_tol``, and
    the one a warn-and-continue policy reads per iteration."""
    rho_k: np.ndarray
    rho_r: np.ndarray
    n_per_spin: float
    hermitian_deviation: float = 0.0


def heff_eigenpairs(H0_k, sigma_static, rel=1e-10):
    """Eigenpairs of ``Heff(k) = H0(k) + sigma_static(k)``, ``(e (nvol, n),
    U (nvol, n, n))`` with ``Heff = U diag(e) U^dag``; refused
    (``ValueError``) unless ``Heff`` is Hermitian to ``rel``."""
    heff = np.asarray(H0_k) + np.asarray(sigma_static)
    ok, err = is_hermitian_batch(heff, rel)
    if not ok:
        raise ValueError(
            "H0 + sigma_static is not Hermitian (relative deviation {:.3e} "
            "> {:.1e}); the static self-energy or the seed is corrupt"
            .format(err, rel))
    e, U = np.linalg.eigh(heff)
    return e, U


def equal_time_density(green_kw, heff_eig, mu, beta, shape, *, sym_tol=1e-8):
    """``rho`` from the dressed Matsubara Green function (spec 2.1):

        D_ab(k) = D^ref_ab(k) + T sum_n [ G_ab(k, i w_n) - G^ref_ab(k, i w_n) ]
        G^ref   = U diag(1 / (i w_n + mu - e_j)) U^dag,  D^ref_ab = sum_j U_aj conj(U_bj) f(e_j - mu)
        rho_k   = D^T (last two axes);  rho_r = fftn(rho_k, norm="forward")

    ``green_kw`` is ``(1, nmat, nvol, n, n)`` (the block axis of the SCF
    state); ``heff_eig`` the pair from :func:`heff_eigenpairs`. The
    Hermitian symmetry ``rho_ab(r) = conj(rho_ba(-r))`` is validated
    (relative Frobenius error ``<= sym_tol``, else ``ValueError``) and
    projected; non-finite input raises :class:`NonFiniteError`.

    ``sym_tol=None`` disables the REFUSAL only (the warn-and-continue
    policy of GitHub issue #199): the deviation is still measured and
    published as ``DensityResult.hermitian_deviation``, the density is
    still projected, a non-finite deviation still raises
    :class:`NonFiniteError`, and the ``Tr rho(0)`` imaginary-part check is
    unchanged. The caller then decides what to do with the deviation.
    """
    G = np.asarray(green_kw)
    if G.ndim != 5 or G.shape[0] != 1:
        raise ValueError(
            "equal_time_density: green_kw must be (1, nmat, nvol, n, n), got {}"
            .format(G.shape))
    if not np.all(np.isfinite(G)):
        raise NonFiniteError("equal_time_density: non-finite Green function")
    nmat, nvol, n = G.shape[1], G.shape[2], G.shape[3]
    nx, ny, nz = (int(x) for x in shape)
    if nx * ny * nz != nvol:
        raise ValueError("equal_time_density: prod(shape) != nvol")
    T = 1.0 / beta
    iw = 1j * (2 * np.arange(nmat) + 1 - nmat) * np.pi / beta
    D_ref, G_ref = _reference_parts(heff_eig, mu, beta, iw)
    D = D_ref + T * _reference_difference(G[0], G_ref).sum(axis=0)
    return _density_result(D, shape, sym_tol, "equal_time_density")


def equal_time_density_ir(green_ir, ax_fermi, heff_eig, mu, beta, shape, *,
                          sym_tol=1e-8):
    """``rho`` from the dressed Green function on the fermionic IR nodes of
    ``ax_fermi`` (an :class:`hwave.solver.ir_axis.IRAxis`, statistics 'F'),
    the IR counterpart of :func:`equal_time_density` with the same output
    convention, validation and projection:

        D_ab(k) = D^ref_ab(k) - [ G_ab(k, tau) - G^ref_ab(k, tau) ]_{tau = beta^-}
        G^ref   = U diag(1 / (i w_n + mu - e_j)) U^dag  on the IR nodes

    The difference is fitted onto the IR coefficients and evaluated at
    ``beta^-`` (``ax_fermi.u_beta_minus``); since ``-G(beta^-) = <c^dag c>``
    this is the same ``D`` as the regularized Matsubara sum of the uniform
    evaluator. The slowly decaying ``1/(i w)`` tail sits in the analytic
    ``D^ref``, so only the ``O(1/w^2)`` remainder goes through the basis;
    for a frequency-independent self-energy (``G == G^ref``) the result is
    ``D^ref`` exactly. ``green_ir`` is ``(1, n_freq, nvol, n, n)``.
    """
    G = np.asarray(green_ir)
    if G.ndim != 5 or G.shape[0] != 1:
        raise ValueError(
            "equal_time_density_ir: green_ir must be (1, n_freq, nvol, n, n), got {}"
            .format(G.shape))
    if getattr(ax_fermi, "statistics", None) != "F":
        raise ValueError("equal_time_density_ir: ax_fermi must be a fermionic IR axis")
    if G.shape[1] != ax_fermi.n_freq:
        raise ValueError(
            "equal_time_density_ir: green_ir has {} frequencies, the IR axis {} nodes"
            .format(G.shape[1], ax_fermi.n_freq))
    if not np.isclose(float(beta), ax_fermi.beta, rtol=1e-12, atol=0.0):
        raise ValueError(
            "equal_time_density_ir: beta={!r} differs from the IR axis beta={!r}"
            .format(beta, ax_fermi.beta))
    if not np.all(np.isfinite(G)):
        raise NonFiniteError("equal_time_density_ir: non-finite Green function")
    nvol = G.shape[2]
    nx, ny, nz = (int(x) for x in shape)
    if nx * ny * nz != nvol:
        raise ValueError("equal_time_density_ir: prod(shape) != nvol")
    iw = 1j * np.asarray(ax_fermi.freq_n, dtype=np.float64) * (np.pi / beta)
    D_ref, G_ref = _reference_parts(heff_eig, mu, beta, iw)
    dG = np.moveaxis(_reference_difference(G[0], G_ref), 0, -1)  # (nvol, n, n, n_freq)
    dG_beta = ax_fermi.fit_from_freq(dG) @ np.asarray(ax_fermi.u_beta_minus)
    D = D_ref - dG_beta
    return _density_result(D, shape, sym_tol, "equal_time_density_ir")


def _reference_difference(green, reference):
    """Use the private reference for G - G_ref, leaving the caller's G untouched."""
    # Preserve NumPy's type promotion for higher-precision input.
    out = reference if np.can_cast(green.dtype, reference.dtype) else None
    return np.subtract(green, reference, out=out)


# Each (frequency, k, band) tile holds at most this many entries
# (64 KiB for complex128) or a single band vector, whichever is larger.
_REFERENCE_BLOCK = 4096


def _reference_sum(u, uc, weights, out):
    """Write U diag(weights) U^dag for a tile of frequencies and k points.

    One output row at a time keeps only (w,k,j) weighted eigenvectors.
    The two contractions avoid the large three-operand iterator buffers
    of NumPy 1.26 (#354).
    """
    n = u.shape[1]
    for a in range(n):
        weighted = np.einsum('kj,wkj->wkj', u[:, a], weights)
        if n <= 4:
            # Preserve the exact einsum arithmetic of small FLEX
            # references, including two orbitals with spin (#354).
            for b in range(n):
                np.einsum('wkj,kj->wk', weighted, uc[:, b], out=out[:, :, a, b])
        else:
            # One (w,j) @ (j,b) product per k. Swap views so the
            # frequency-major output is filled in place.
            np.matmul(weighted.swapaxes(0, 1), uc.swapaxes(1, 2),
                      out=out[:, :, a, :].swapaxes(0, 1))
        del weighted


def _reference_parts(heff_eig, mu, beta, iw):
    """``(D_ref, G_ref)`` of the Heff reference on the frequencies ``iw``:
    ``D_ref_ab = sum_j U_aj f(e_j - mu) conj(U_bj)`` and
    ``G_ref = U diag(1 / (iw + mu - e)) U^dag`` of shape (nw, nvol, n, n)."""
    e, U = heff_eig
    T = 1.0 / beta
    f = masked_fermi(T, mu, e)                                   # (nvol, n)
    nvol, n = e.shape
    z = iw + mu
    D_ref = np.empty((nvol, n, n), dtype=np.result_type(U, f))
    G_ref = np.empty((len(iw), nvol, n, n), dtype=np.result_type(U, e, z))

    # Bound both the (k,a,j) conjugate and each (w,k,j) work array.
    nk = max(1, min(nvol, _REFERENCE_BLOCK // (n * n)))
    nw = max(1, _REFERENCE_BLOCK // (nk * n))
    for k in range(0, nvol, nk):
        ks = slice(k, k + nk)
        u = U[ks]
        uc = u.conj()
        _reference_sum(u, uc, f[None, ks], D_ref[None, ks])
        for w in range(0, len(iw), nw):
            ws = slice(w, w + nw)
            inv = z[ws, None, None] - e[ks]
            np.divide(1.0, inv, out=inv)
            _reference_sum(u, uc, inv, G_ref[ws, ks])
            del inv
    return D_ref, G_ref


def _density_result(D, shape, sym_tol, who):
    """Shared tail of the equal-time density evaluators: ``rho_k = D^T``,
    ``rho_r = fftn(rho_k, norm="forward")``, the Hermitian validation of
    ``rho_ab(r) = conj(rho_ba(-r))`` (refused above ``sym_tol``), the
    projection, and the ``Tr rho(0)`` check. ``who`` prefixes messages."""
    nvol, n = D.shape[0], D.shape[-1]
    nx, ny, nz = (int(x) for x in shape)
    rho_k = np.swapaxes(D, -1, -2)
    rho_r = np.fft.fftn(rho_k.reshape(nx, ny, nz, n, n), axes=(0, 1, 2),
                        norm="forward").reshape(nvol, n, n)
    # Hermitian symmetry rho_ab(r) = conj(rho_ba(-r))
    rev = np.conj(np.swapaxes(rho_r, -1, -2)).reshape(nx, ny, nz, n, n)
    for ax in (0, 1, 2):
        rev = np.flip(np.roll(rev, -1, axis=ax), axis=ax)       # r -> -r on a periodic axis
    rev = rev.reshape(nvol, n, n)
    err = float(np.linalg.norm((rho_r - rev).ravel())) / max(1.0, float(np.linalg.norm(rho_r.ravel())))
    if not np.isfinite(err):
        raise NonFiniteError("{}: non-finite density".format(who))
    if sym_tol is not None and err > sym_tol:
        raise ValueError(
            "{}: the equal-time density violates rho_ab(r) = "
            "conj(rho_ba(-r)) (relative deviation {:.3e} > {:.1e}); the Green "
            "function is not the Green function of a Hermitian problem"
            .format(who, err, sym_tol))
    rho_r = 0.5 * (rho_r + rev)
    rho_k = np.fft.ifftn(rho_r.reshape(nx, ny, nz, n, n), axes=(0, 1, 2),
                         norm="forward").reshape(nvol, n, n)
    tr0 = complex(np.trace(rho_r[0]))
    if abs(tr0.imag) > 1e-10 * max(1.0, abs(tr0.real)):
        raise ValueError(
            "{}: Tr rho(0) has a non-negligible imaginary part "
            "({:.3e})".format(who, tr0.imag))
    n_per_spin = float(nvol * tr0.real)
    rho_k.flags.writeable = False
    rho_r.flags.writeable = False
    return DensityResult(rho_k=rho_k, rho_r=rho_r, n_per_spin=n_per_spin,
                         hermitian_deviation=err)
