"""The dynamic (frequency-resolved) Eliashberg solver in spin-orbital mode
(``[mode] enable_spin_orbital = true`` with ``[eliashberg] frequency =
"dynamic"``, issue #284).

The gap is one spin-orbital matrix per momentum and fermionic Matsubara
frequency, ``Delta_AB(k, i w_n)`` over ``nd = 2 N`` spin-orbitals in
spin-block order (``A = s * N + a``), on the uniform centered grid
``w_n = (2 n + 1 - Nmat) pi T``. Fermion antisymmetry requires

    Delta_AB(k, i w_n) = -Delta_BA(-k, -i w_n),

where ``-i w_n`` is the index ``Nmat - 1 - n`` (the map
``eliashberg_dynamic._reverse_kw_and_orbital``). A fermionic frequency is
never zero, so no element is paired with itself and the antisymmetric space
has exactly half the dimension of the gap.

Pipeline (every piece below is shared with an existing, validated path):

* the pairing vertex at every bosonic frequency ``nu_m = (2 m - Nmat) pi T``,
  ``V(q, i nu_m) = 1/2 Gamma + (-Gamma chi(q, i nu_m) Gamma)``
  (:func:`hwave.solver.so_pairing.so_pairing_vertex_dynamic`), with ``Gamma``
  the antisymmetrized spinful vertex of the interaction files and ``chi`` the
  spinful susceptibility of a spin-orbital FLEX run (``chi0q_mode = "flex"``)
  or ``[1 + chi0 Gamma]^-1 chi0`` of the bare spinful bubble (``"calc"``);
* the frequency-resolved pair bubble ``calc_g2_dynamic`` and the tau-product
  kernel ``eliashberg_kernel_dynamic`` of the non-spin-orbital dynamic solver,
  at ``nd`` spin-orbitals (the kernel is generic in the orbital count; with
  this vertex it equals, to round-off, the ``BondPairKernel`` application
  that ``tests/test_so_pairing_ed.py`` validates against exact
  diagonalization with spin-orbit coupling);
* the eigenproblem on the fermion-antisymmetric coordinates ``E^dagger K E``
  (``eliashberg.eigen._SOAntisymmetricBasis`` with the frequency-reversing map) through the
  drivers of the static spin-orbital solver (``eliashberg.so_solve._so_solve_iteration`` /
  ``eliashberg.so_solve._so_solve_eigenvalue``, including the dense full-spectrum branch).

Frequency parity ``Delta_AB(k, i w_n) -> Delta_AB(k, -i w_n)`` is not a
symmetry of the spin-orbital kernel in general, so the whole antisymmetric
space (even- and odd-frequency gaps together) is solved; the even/odd-
frequency content of each gap is reported, not selected.

With ``[eliashberg] matsubara_basis = "ir"`` the susceptibility and the Green
function are read and checked on the uniform grid, then compressed onto the
sparse nodes of the intermediate representation
(``eliashberg.dynamic._ir_compress``); the eigenproblem runs there with
``eliashberg_kernel_ir``. The frequency-independent part of the vertex
(``1/2 Gamma``, plus ``-Gamma chi_const Gamma`` with ``ir_keep_static_chi``) is
a ``delta(tau)`` and is contracted separately. The fermionic nodes are
symmetric under ``w -> -w``, so the Pauli map is the same index reversal. The
gaps are expanded onto the uniform grid before they are analyzed and written.

With ``[eliashberg] bond_channels = true`` (issue #469) off-site interactions
are taken through the bond-resolved pairing vertex at every bosonic frequency
(:func:`_solve_so_bond_dynamic`): the same gap, the same antisymmetric space,
the same solve and the same outputs, with the operator of
``eliashberg.bond._so_bond_dynamic_operator``. That path is on the uniform
grid and on the CPU only.

Scope: ``chi0q_mode = "flex"`` or ``"calc"`` (the refusals are in
:func:`hwave.solver.so_pairing.check_so_config`).
"""
import logging
import os
import time

import numpy as np
from requests.structures import CaseInsensitiveDict
from scipy.sparse.linalg import LinearOperator

from hwave.solver import backend
from hwave.solver.eliashberg.dynamic import (
    _fix_gauge, _ir_axes_for_run, _ir_compress, _ir_keep_static_requested,
    _ir_vertex_to_rtau, _npz_freq_size, _reverse_kw_and_orbital,
    _reverse_w_dynamic, calc_g2_dynamic, eliashberg_kernel_dynamic,
    eliashberg_kernel_ir)

logger = logging.getLogger("qlms").getChild("eliashberg_dynamic_so")

#: default ``init_gap`` of the spin-orbital dynamic solver: a fixed-seed
#: random gap over (A, B, k, w_n). A frequency-flat seed is purely even in
#: frequency, and frequency parity is not a symmetry of the spin-orbital
#: kernel in general, so a power iteration started there could stay in the
#: even-frequency sector of a kernel that happens to conserve it.
DEFAULT_INIT_GAP = "random"
_RANDOM_GAP_SEED = 12345

#: Above this, ``pauli_leakage`` (the symmetric part of ``K`` applied to
#: antisymmetric probes) is reported with a warning. On the uniform grid and on
#: the IR nodes the kernel commutes with the Pauli map to round-off (~1e-15); the solve itself
#: is restricted to the antisymmetric space either way.
PAULI_LEAKAGE_WARN = 1.0e-8

#: labels of the two frequency-parity sectors, in output order
FREQUENCY_PARITY_LABELS = ("even_w", "odd_w")

_OUTPUT_NPZ = "gap_dynamic.npz"


# ---------------------------------------------------------------------------
# Antisymmetry and the weights of a dynamic spin-orbital gap
# ---------------------------------------------------------------------------

def antisymmetrize(gap_w):
    """``(Delta - R Delta) / 2`` with ``R Delta_AB(k, n) = Delta_BA(-k,
    nmat - 1 - n)``, on ``(nd, nd, Nx, Ny, Nz, nmat)``."""
    gap_w = np.asarray(gap_w)
    return 0.5 * (gap_w - _reverse_kw_and_orbital(gap_w))


def antisymmetry_residual(gap_w):
    """``||Delta + R Delta|| / (2 ||Delta||)`` (the symmetric part relative to
    the gap); ``inf`` for a zero or non-finite gap. Compare with
    ``eliashberg.so_solve._SO_ANTISYM_TOL``."""
    gap_w = np.asarray(gap_w)
    n = float(np.linalg.norm(gap_w))
    if n == 0.0 or not np.isfinite(n):
        return float("inf")
    return float(np.linalg.norm(0.5 * (gap_w + _reverse_kw_and_orbital(gap_w)))) / n


def gap_weights(gap_w, norb_phys):
    """Spin and frequency-parity content of a dynamic spin-orbital gap.

    With ``Delta_ab(k, i w_n) = (psi_ab + d_ab . sigma) i sigma_y`` per
    orbital pair (``so_pairing.so_spin_components``) and the frequency-parity
    halves ``Delta^(+/-) = (Delta(i w_n) +/- Delta(-i w_n)) / 2``, returns a
    dict of

    * ``spin`` ``(4,)``: ``w_X = sum_{n,k,a,b} |X_ab(k, n)|^2 / W``, X = psi,
      dx, dy, dz, ``W`` the sum over all four (the static #269 weights, now
      summed over frequency too);
    * ``spin_w`` ``(nmat, 4)``: the same per frequency, normalized by the
      same ``W`` (the whole array sums to 1);
    * ``parity`` ``(2,)``: ``|Delta^(+)|^2 / |Delta|^2`` and
      ``|Delta^(-)|^2 / |Delta|^2`` (even and odd frequency);
    * ``spin_parity`` ``(4, 2)``: ``w_X`` of the even and odd halves (sums
      to 1).

    On the antisymmetric space the momentum parity is minus the frequency
    parity, so these two sectors are the only ones. In the SU(2) limit
    ``(psi, even)`` is the even-frequency singlet, ``(d, even)`` the
    even-frequency triplet, ``(psi, odd)`` and ``(d, odd)`` the odd-frequency
    triplet-parity singlet and singlet-parity triplet. NaN for a zero gap."""
    from hwave.solver.so_pairing import so_spin_components
    gap_w = np.asarray(backend.to_host(gap_w))
    nmat = gap_w.shape[-1]
    comps = so_spin_components(gap_w, norb_phys)
    per = np.array([[float(np.sum(np.abs(c[..., n]) ** 2)) for c in comps]
                    for n in range(nmat)])                      # (nmat, 4)
    tot = float(per.sum())
    rev = _reverse_w_dynamic(gap_w)
    halves = (0.5 * (gap_w + rev), 0.5 * (gap_w - rev))
    sp = np.array([[float(np.sum(np.abs(c) ** 2))
                    for c in so_spin_components(h, norb_phys)] for h in halves]).T
    norm2 = float(np.linalg.norm(gap_w) ** 2)
    if not (tot > 0.0 and norm2 > 0.0):
        nan = float("nan")
        return {"spin": np.full(4, nan), "spin_w": np.full((nmat, 4), nan),
                "parity": np.full(2, nan), "spin_parity": np.full((4, 2), nan)}
    return {"spin": per.sum(axis=0) / tot,
            "spin_w": per / tot,
            "parity": np.array([float(np.linalg.norm(h) ** 2) / norm2
                                for h in halves]),
            "spin_parity": sp / float(sp.sum())}


# ---------------------------------------------------------------------------
# Memory
# ---------------------------------------------------------------------------

def estimate_memory_bytes(nd, Nk, nmat, solver_mode="iteration",
                          num_eigenvalues=10, chi0q_mode="flex", axes=None):
    """Estimated peak host memory (bytes) of a spin-orbital dynamic solve.

    With ``T = 16 nd^4 Nk nmat`` (one four-leg tensor: chi, chi0, the vertex,
    its (r, tau) form, G2), ``g = 16 nd^2 Nk nmat`` (the Green function, one
    gap vector), ``n = nd^2 Nk nmat`` and ``dim = n / 2``, the stages are
    (each measured with ``tracemalloc``, issue #284)

    * input: chi + chi0 + green, ``2 T + g`` (``"calc"``: the RPA bubble
      routine peaks at ``4.5 T``);
    * vertex: chi + V, ``2 T + g``;
    * vertex transform (slab by slab, :func:`vertex_to_rt`): V + V(r, tau)
      + slab buffers, ``2 T + 3 T / nd^2 + g``;
    * pair bubble: V(r, tau) + G2 (scaled in place) + G(-k), ``2 T + 2 g``;
    * solve: V(r, tau) + G2 + the eigensolver workspace (ARPACK: ``(ncv + 4)
      dim`` complex vectors, ``ncv = max(2 k + 1, 20)``; the dense branch for
      ``k >= dim - 1``: ``3 dim^2``; the power iteration: a few vectors) + the
      basis index arrays (``24 n`` bytes) + six gap-sized kernel temporaries.

    With the IR ``axes = (axF, axB)`` the input stage is unchanged (the
    susceptibility is read on the uniform grid), the compression holds chi, its
    reordered copy, the node array and the buffers of the fit (which runs in
    chunks of up to 256 MiB), and every later stage counts nodes
    instead of ``nmat``.

    The estimate is the largest stage plus 10 % for allocator slack."""
    nd, Nk, nmat = int(nd), int(Nk), int(nmat)
    T = 16 * nd ** 4 * Nk * nmat
    g = 16 * nd ** 2 * Nk * nmat
    n = nd ** 2 * Nk * (nmat if axes is None else axes[0].n_freq)
    dim = n // 2
    k = int(num_eigenvalues)
    if solver_mode in ("eigenvalue", "both"):
        if k >= dim - 1:
            work = 3 * 16 * dim * dim
        else:
            ncv = max(2 * k + 1, 20)
            work = 16 * (ncv + 4) * dim + 3 * 16 * ncv * ncv
    else:
        work = 16 * 4 * dim
    if axes is not None:
        axF, axB = axes
        t = 16 * nd ** 4 * Nk
        gF = 16 * n
        stages = (
            (4.5 * T if chi0q_mode == "calc" else 2 * T) + g,
            2 * T + 2 * t * axB.n_freq + g + 2.5 * min(T, 2 ** 28),
            # node values, coefficients, tau values, their r transform and the
            # buffers of the FFT
            t * (axB.n_freq + axB.L + 4 * axF.n_tau) + gF,
            t * (axF.n_tau + axF.n_freq) + 2 * gF,
            # one full gap is expanded at a time, next to the leading one, by a
            # matrix of n_freq x nmat
            t * (axF.n_tau + axF.n_freq + 1) + work + 24 * n + 6 * gF + 8 * g
            + 16 * axF.n_freq * nmat,
        )
        return int(1.1 * max(stages))
    stages = (
        (4.5 * T if chi0q_mode == "calc" else 2 * T) + g,
        2 * T + g,
        2 * T + 3 * T / nd ** 2 + g,
        2 * T + 2 * g,
        2 * T + work + 24 * n + 6 * g,
    )
    return int(1.1 * max(stages))


def check_memory(need, mem_limit_gb):
    """Refuse a run whose estimate exceeds ``[eliashberg] mem_limit_gb``
    (default: 80 % of the available memory, the smaller of the node's and the
    room under the process's cgroup limit; 0 disables the guard)."""
    from hwave.solver.eliashberg import dynamic as _ed
    _ed.log_per_case_memory(need, "spin-orbital dynamic Eliashberg")
    if mem_limit_gb == 0:
        logger.info("spin-orbital dynamic Eliashberg est. peak %.2f GiB (guard "
                    "disabled)", need / 2 ** 30)
        return
    limit, where = _ed.guard_limit(mem_limit_gb)
    logger.info("spin-orbital dynamic Eliashberg est. peak %.2f GiB (limit %.2f "
                "GiB)", need / 2 ** 30, limit / 2 ** 30)
    if need > limit:
        raise MemoryError(
            "[mode] enable_spin_orbital = true with frequency = \"dynamic\": the "
            "estimated peak memory {:.1f} GiB exceeds the limit {:.1f} GiB, {}. "
            "Every four-leg tensor scales as nd^4 Nk Nmat with nd = 2 x the "
            "physical orbitals. {}".format(need / 2 ** 30, limit / 2 ** 30, where,
                                           _ed.GUARD_REMEDY))


# ---------------------------------------------------------------------------
# The operator
# ---------------------------------------------------------------------------

def vertex_to_rt(V_w, workers=1):
    """``vertex_qw_to_rt`` (bosonic frequency -> tau, then q -> r) of the
    vertex ``(nd, nd, nd, nd, Nx, Ny, Nz, nmat)``, one ``(a, b)`` slab at a
    time: the transforms act on the last four axes only, so this is the same
    map with a working set of one slab (``1 / nd^2`` of the tensor) instead of
    two to three full-size FFT buffers. Same backend as ``V_w``."""
    from hwave.solver import matsubara as ms
    from hwave.solver.backend import spatial_ifftn
    xp = backend.array_module_of(V_w)
    out = xp.empty(V_w.shape, dtype=complex)
    nd = V_w.shape[0]
    for a in range(nd):
        for b in range(V_w.shape[1]):
            out[a, b] = spatial_ifftn(ms.boson_to_tau(V_w[a, b], axis=-1),
                                      axes=(2, 3, 4), workers=workers)
    return out


def ir_axes(eli, beta, epsilon_k, interactions, n_filling):
    """``(axF, axB)`` of ``matsubara_basis = "ir"``. An absent ``ir_wmax`` is
    estimated as in the non-spin-orbital solver (``ir_axis.auto_wmax``), from
    the spin-orbital band ``epsilon_k()`` (Extern included) at the chemical
    potential of ``n_filling`` and the largest interaction parameter."""
    from hwave.solver.eliashberg.band import _calc_eigenvalues, _determine_mu
    from hwave.solver.ir_axis import auto_wmax
    eli = CaseInsensitiveDict(eli)
    if eli.get("ir_wmax") is None:
        evals = _calc_eigenvalues(epsilon_k())[0]
        mu = _determine_mu(evals, beta, n_filling, evals.shape[-1])
        scale = max((float(np.abs(v)) for table in interactions.values()
                     for v in table.values()), default=0.0)
        eli["ir_wmax"] = auto_wmax(evals, mu, scale,
                                   param_hint="[eliashberg] ir_wmax")
        logger.info("IR: auto ir_wmax = %.6g (override with [eliashberg] "
                    "ir_wmax)", eli["ir_wmax"])
    return _ir_axes_for_run(eli, beta, None, None, None)


def compress_inputs(chi_w, green_w, axes, nmat, keep_static=False):
    """``(chi_nodes, chi_const, green_nodes)``: the susceptibility
    ``(nmat, nvol, nd^2, nd^2)`` on the bosonic nodes (frequency still first),
    its frequency-independent part ``(nvol, nd^2, nd^2)`` with ``keep_static``
    (``None``: dropped, the discretization constant of the uniform transform)
    and the Green function on the fermionic nodes. The fit of the
    susceptibility commutes with ``nu -> -nu``: the kernel keeps the
    fermion-antisymmetric space only then."""
    axF, axB = axes
    out = _ir_compress(np.ascontiguousarray(np.moveaxis(chi_w, 0, -1)), axB, nmat,
                       "chiq", drop_constant=True, return_constant=keep_static,
                       reversal_symmetric=True)
    nodes, const = out if keep_static else (out, None)
    return (np.ascontiguousarray(np.moveaxis(nodes, -1, 0)), const,
            _ir_compress(green_w, axF, nmat, "green"))


def flat_vertex(gam, chi_const, nd, spatial_shape):
    """The frequency-independent vertex of the IR kernel ``(nd, nd, nd, nd, Nx,
    Ny, Nz)``: ``1/2 Gamma``, plus ``-Gamma chi_const Gamma`` of a kept constant
    susceptibility."""
    from hwave.solver.so_pairing import so_pairing_vertex
    if chi_const is None:
        chi_const = np.zeros(np.shape(gam), dtype=complex)
    return so_pairing_vertex(gam, chi_const, nd, spatial_shape)


def expand_gap(gap, axF, nmat, label=None):
    """A gap on the fermionic IR nodes on the uniform grid of ``nmat``
    frequencies. The flat vertex gives the gap a frequency-independent part, so
    the expansion carries a constant
    (``IRAxis.nodes_to_uniform_with_constant``, also for ``label``)."""
    return axF.nodes_to_uniform_with_constant(gap, nmat, label=label)


def make_operator(Vs_rt, G2_w, beta, workers=1, axF=None, V_inst_rt=None):
    """``(A, basis)``: the dynamic kernel as a flat ``LinearOperator`` on
    ``(nd, nd, Nx, Ny, Nz, nmat)`` gaps (``eliashberg_kernel_dynamic`` with the
    hoisted vertex ``Vs_rt``; a cupy ``G2_w`` / ``Vs_rt`` runs it on the
    device, the vector crosses as a host array) and the fermion-antisymmetric
    basis of that space with the frequency-reversing Pauli map.

    With the fermionic IR axis ``axF`` the gaps live on its nodes, ``Vs_rt`` is
    the retarded vertex on its tau nodes and ``V_inst_rt`` the
    frequency-independent vertex in r space (``eliashberg_kernel_ir``)."""
    from hwave.solver.eliashberg.eigen import _SOAntisymmetricBasis
    nd = int(G2_w.shape[0])
    gap_shape = (nd, nd) + tuple(int(x) for x in G2_w.shape[4:8])
    n = int(np.prod(gap_shape))

    def _matvec(x):
        gap = np.asarray(x).reshape(gap_shape)
        if axF is not None:
            out = eliashberg_kernel_ir(Vs_rt, G2_w, gap, axF, beta,
                                       V_inst_rt=V_inst_rt, workers=workers)
        else:
            out = eliashberg_kernel_dynamic(None, G2_w, gap, nd, beta,
                                            Vs_rt=Vs_rt, workers=workers)
        return np.asarray(backend.to_host(out)).ravel()

    A = LinearOperator((n, n), matvec=_matvec, dtype=complex)
    basis = _SOAntisymmetricBasis(gap_shape, reverse=_reverse_kw_and_orbital)
    return A, basis


def build_operator(gam, chi_w, green_w, beta, xp=np, workers=1, axes=None,
                   keep_static=False):
    """The production operator from its inputs (the steps of
    :func:`solve_dynamic_so`, without the memory ordering): the vertex
    (:func:`hwave.solver.so_pairing.so_pairing_vertex_dynamic`) of ``gam``
    ``(nvol, nd^2, nd^2)`` and ``chi_w`` ``(nmat, nvol, nd^2, nd^2)``, its
    (r, tau) form, the pair bubble of ``green_w`` ``(nd, nd, Nx, Ny, Nz,
    nmat)``, then :func:`make_operator`. ``xp = cupy`` keeps the vertex and
    the pair bubble on the device. With the IR ``axes = (axF, axB)`` the inputs
    are still uniform and the operator acts on the fermionic nodes."""
    from hwave.solver.backend import spatial_ifftn
    from hwave.solver.so_pairing import so_pairing_vertex_dynamic
    nd = int(green_w.shape[0])
    shape = tuple(green_w.shape[2:5])
    axF = V_inst_rt = None
    if axes is not None:
        axF, axB = axes
        chi_w, chi_const, green_w = compress_inputs(
            chi_w, green_w, axes, green_w.shape[-1], keep_static)
        V_inst_rt = spatial_ifftn(xp.asarray(flat_vertex(gam, chi_const, nd, shape)),
                                  axes=(-3, -2, -1), workers=workers)
    V_w = xp.asarray(so_pairing_vertex_dynamic(gam, chi_w, nd, shape,
                                               include_bare=axes is None))
    Vs_rt = (vertex_to_rt(V_w, workers=workers) if axes is None
             else _ir_vertex_to_rtau(V_w, axB, axF, workers))
    del V_w
    G2_w = xp.asarray(calc_g2_dynamic(np.asarray(green_w), beta))
    return make_operator(Vs_rt, G2_w, beta, workers=workers, axF=axF,
                         V_inst_rt=V_inst_rt)


def pauli_leakage(A, basis, n_probe=3, seed=0):
    """``max ||sym(K E c)|| / ||K E c||`` over ``n_probe`` fixed-seed random
    reduced vectors ``c``: how far the kernel maps antisymmetric gaps out of
    the antisymmetric space (zero when ``K`` commutes with the Pauli map; the
    solve is restricted to the antisymmetric space regardless)."""
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(int(n_probe)):
        c = rng.standard_normal(basis.dim) + 1j * rng.standard_normal(basis.dim)
        y = np.asarray(A.matvec(basis.to_full(c))).reshape(basis.shape)
        ny = float(np.linalg.norm(y))
        if ny == 0.0:
            continue
        sym = 0.5 * (y + _reverse_kw_and_orbital(y))
        worst = max(worst, float(np.linalg.norm(sym)) / ny)
    return worst


# ---------------------------------------------------------------------------
# Seeds
# ---------------------------------------------------------------------------

def initial_gap(init_gap, norb_phys, kx, ky, kz, gap_shape):
    """The (normalized, antisymmetric) initial gap of the power iteration.

    ``"random"`` (the default, :data:`DEFAULT_INIT_GAP`): a fixed-seed random
    gap over every (A, B, k, w_n), projected onto the antisymmetric space --
    both frequency parities. A named form factor: the static spin-orbital seed
    (``so_pairing.so_initial_gap``) broadcast flat over frequency (an
    even-frequency gap)."""
    from hwave.solver.so_pairing import so_initial_gap
    if init_gap == "random":
        rng = np.random.default_rng(_RANDOM_GAP_SEED)
        g = rng.standard_normal(gap_shape) + 1j * rng.standard_normal(gap_shape)
    else:
        g0 = so_initial_gap(init_gap, norb_phys, kx, ky, kz)
        g = np.broadcast_to(g0[..., None], gap_shape).astype(complex)
    g = antisymmetrize(g)
    nrm = float(np.linalg.norm(g))
    if nrm == 0.0:
        raise ValueError(
            "[eliashberg] init_gap = {!r} has no fermion-antisymmetric component "
            "on this grid; choose another init_gap (the spin-orbital dynamic "
            "default is \"random\").".format(init_gap))
    return g / nrm


def load_seed(path, gap_shape, axF=None):
    """The flat, antisymmetrized eigenvector-continuation seed of
    ``[eliashberg] seed_eigenvector``: a ``gap_dynamic.npz`` of a
    spin-orbital dynamic run on the same grid (``gap_shape``, the uniform one;
    with ``axF`` the seed is returned on the IR nodes). A gap without the
    ``spin_orbital = True`` marker is refused (a non-spin-orbital gap over 2N
    orbitals has the same shape)."""
    from hwave.solver import spin_orbital
    from hwave.solver.rpa import (check_momentum_marker,
                                  validate_momentum_convention)
    with np.load(path) as data:
        check_momentum_marker(data, path)
        mark = np.asarray(data["spin_orbital"]) if "spin_orbital" in data else None
        if mark is None or mark.ndim != 0 or mark.dtype != np.bool_ or not bool(mark):
            raise ValueError(
                "seed_eigenvector '{}' is not the gap of a spin-orbital run (no "
                "spin_orbital = True marker); a spin-orbital dynamic run is seeded "
                "only by the gap_dynamic.npz of another one.".format(path))
        # required: an interleaved gap has the shape of a spin-block one
        tag = (str(data["index_convention"]) if "index_convention" in data
               else None)
        if tag != spin_orbital.INDEX_CONVENTION:
            raise ValueError(
                "seed_eigenvector '{}' carries index_convention = {!r}, expected "
                "{!r} (the spin-orbital order of the gap's first two axes cannot "
                "be told from its shape).".format(
                    path, tag, spin_orbital.INDEX_CONVENTION))
        gap = np.asarray(data["gap"])
        if gap.ndim != 6:
            raise ValueError(
                "seed_eigenvector '{}' has ndim = {}; a dynamic gap is (nd, nd, Nx, "
                "Ny, Nz, Nmat).".format(path, gap.ndim))
        validate_momentum_convention(data, path, gap, (2, 3, 4),
                                     tuple(gap.shape[2:5]))
    if gap.shape != tuple(gap_shape):
        raise ValueError(
            "seed_eigenvector '{}' has shape {}, this run {}; eigenvector "
            "continuation needs the same orbitals, k grid and Nmat.".format(
                path, gap.shape, tuple(gap_shape)))
    gap = gap.astype(complex)
    if axF is not None:
        # fitted with a constant: a gap has a frequency-independent part
        fit, _ = axF.uniform_matrices(gap.shape[-1], with_constant=True)
        sol = gap @ fit
        gap = axF.eval_to_freq(sol[..., :-1]) + sol[..., -1:]
    return np.ascontiguousarray(antisymmetrize(gap)).ravel()


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def _grid(mode_param):
    cell = mode_param["CellShape"]
    cs = list(cell) if isinstance(cell, (list, tuple)) else [cell]
    while len(cs) < 3:
        cs.append(1)
    ss = list(mode_param.get("SubShape", cs))
    while len(ss) < 3:
        ss.append(1)
    if ss != [1, 1, 1]:
        raise ValueError(
            "SubShape (sublattice folding) is not supported by the "
            "Eliashberg module: fold the model into the unit cell "
            "yourself, or set SubShape = [1, 1, 1] explicitly. (Note: "
            "omitting SubShape defaults it to CellShape -- the whole "
            "cell as one supercell -- per the package convention, so it "
            "must be set explicitly here.)")
    return tuple(int(x) for x in cs)


def _check_vertex_every_frequency(gam, chi_w, chi0_w, chi_path, T):
    """``eliashberg.so_solve._check_so_flex_vertex`` at every bosonic frequency: the stored
    chi must solve ``(1 + chi0 Gamma) chi = chi0`` with the stored chi0 and
    the Gamma of this run's interaction files, frequency by frequency."""
    from hwave.solver.eliashberg.so_solve import (
        _SO_FLEX_GAMMA_TOL,
        _so_flex_backward_error)
    nmat = chi_w.shape[0]
    errs = np.array([_so_flex_backward_error(gam, chi_w[m], chi0_w[m])
                     for m in range(nmat)])
    bad = np.where(~(errs <= _SO_FLEX_GAMMA_TOL))[0]
    worst = float(np.nanmax(errs)) if np.any(np.isfinite(errs)) else float("nan")
    logger.info("spin-orbital FLEX: vertex consistency backward error, max over "
                "%d bosonic frequencies %.3e", nmat, worst)
    if bad.size:
        m = int(bad[np.argmax(np.nan_to_num(errs[bad], nan=np.inf))])
        raise ValueError(
            "the interaction files of this run do not reproduce the vertex of "
            "the FLEX run that wrote '{}' (backward error {:.3e} > {:.1e} of "
            "(1 + chi0 Gamma) chi = chi0 at bosonic index {}, nu = {:.6g}; {} of "
            "{} bosonic frequencies fail). Use the same interaction files and "
            "[mode.param] as the FLEX run.".format(
                chi_path, errs[m], _SO_FLEX_GAMMA_TOL, m,
                (2 * m - nmat) * np.pi * T, bad.size, nmat))
    return worst


# ---------------------------------------------------------------------------
# Outputs
# ---------------------------------------------------------------------------

def _gap_layout(norb_phys):
    return ("Delta_AB(k, iw_n), A = spin * {} + orb (spin 0 = up, spin 1 = down), "
            "iw_n = (2n + 1 - Nmat) pi T; fermion-antisymmetric, Delta_AB(k, iw_n) "
            "= -Delta_BA(-k, -iw_n) (-iw_n is index Nmat - 1 - n)".format(norb_phys))


def _fmt_weights(labels, w):
    return " ".join("{}={:.8e}".format(k, float(v)) for k, v in zip(labels, w))


#: what a spin-orbital dynamic solve past the static RPA pole means (#397)
_POLE_CONSEQUENCE = (
    "The pairing vertex of this run is built on that susceptibility, so its pairing "
    "eigenvalue lambda describes no physical state; it is still reported "
    "(eigen_converged keeps its meaning of eigen-solver convergence).")


def _check_static_pole(chi0_static, gam, spatial_shape, chi0q_mode, archive=None,
                       where=None):
    """The static RPA pole check of the spinful channel (issue #397): the
    indicator ``max_q eig[-chi0(q, 0) Gamma]`` of the bubble the run
    dresses (``chi0q_mode = "flex"``: the FLEX run's archived bubble of its
    final iterate; ``"calc"``: the bare bubble). With ``archive`` (the
    FLEX run's chiq archive) the keys the FLEX run recorded there are
    preferred and compared with this value
    (:func:`~hwave.solver.bond_channels.resolve_archive_pole`). One INFO
    line and, past the pole, ONE WARNING. Returns the
    :class:`~hwave.solver.bond_channels.RpaPoleReport`. Changes no
    number."""
    from hwave.solver import bond_channels as _bc
    shape = tuple(int(x) for x in spatial_shape)
    try:
        entry = _bc.stoner_pole_indicator(chi0_static, gam, shape)
    except Exception as exc:     # a diagnostic must never end a run
        logger.debug("RPA pole indicator not computed: %s", exc)
        entry = _bc.POLE_UNAVAILABLE
    archived = {} if archive is None else _bc.archived_pole_indicators(
        archive, _bc.SPINFUL_CHANNELS, log=logger)
    return _bc.resolve_archive_pole(
        archived, {"spinful": entry}, archive=archive,
        where=where or "hwave_sc dynamic spin-orbital (chi0q_mode = {})".format(chi0q_mode),
        consequence=_POLE_CONSEQUENCE, log=logger)


def write_outputs(output_dir, gap_file, eigenvalue_file, *, gap_w, lam,
                  eigenvalues, eigen_weights, match, norb_phys, T, kx, ky, kz,
                  eigenvalue_selection, leakage, note=None, extra_prov=None,
                  sz_residual=None, sz_weights=None, provenance_members=None,
                  eigen_converged=None, pole_report=None, basis_members=None):
    """Write ``eigenvalue.dat``, ``gap.dat`` and ``gap_dynamic.npz`` in the
    spin-orbital schema of the static solver (#269) plus the frequency
    content (see the user guide).

    With ``sz_residual`` (the run's S_z-conservation residual,
    ``so_pairing.sz_conservation_residual``) the S_z report
    (``so_pairing.sz_report``) is logged and added to the archive;
    ``sz_weights`` are the ``so_pairing.so_sz_decomposition`` of the
    eigenvectors (default: of ``gap_w`` alone, iteration mode).

    ``provenance_members`` (#88, ``fingerprint.so_provenance_members`` of this
    run's band and the Green function and state its kernel used) go into the
    archive, and their scalar members into ``eigenvalue.dat``.

    ``eigen_converged`` (bool, optional) is written as the npz key and as an
    ``# eigen_converged=<true|false>`` line; false means the power iteration
    did not converge (``lam`` is NaN, the gap is not an eigenvector).

    ``pole_report`` (the run's
    :class:`~hwave.solver.bond_channels.RpaPoleReport`, issue #397) adds,
    past the static RPA pole only, its keys to both files.

    ``basis_members`` (IR basis: ``matsubara_basis``, ``ir_tol``, ``ir_wmax``,
    ``ir_L``, ``ir_keep_static_chi``) go into both files; ``gap_w`` is on the
    uniform grid either way."""
    from hwave.solver.eliashberg.so_solve import _so_provenance_lines
    from hwave.solver import so_pairing, spin_orbital
    os.makedirs(output_dir, exist_ok=True)
    comps = so_pairing.SPIN_COMPONENTS
    nd = gap_w.shape[0]
    Nx, Ny, Nz, nmat = gap_w.shape[2:6]
    iomega = (2.0 * np.arange(nmat) + 1.0 - nmat) * np.pi * T
    w = gap_weights(gap_w, norb_phys)
    layout = _gap_layout(norb_phys)

    prov = {
        "spin_orbital": "true",
        "index_convention": spin_orbital.INDEX_CONVENTION,
        "gap_layout": layout,
        "gap_npz": _OUTPUT_NPZ,
        "match_column": "1 = fermion-antisymmetric eigenvector",
        "spin_decomposition": (
            "Delta_ab(k, iw_n) = (psi_ab + d_ab . sigma) i sigma_y per orbital "
            "pair (a, b); w_X = sum_{n,k,a,b} |X_ab(k, iw_n)|^2 / sum_{n,k,a,b} "
            "(|psi_ab|^2 + |d_ab|^2), X = psi, dx, dy, dz"),
        "frequency_parity": (
            "w_even_w, w_odd_w = |Delta(iw_n) +/- Delta(-iw_n)|^2 / (4 |Delta|^2); "
            "frequency parity is not a symmetry of the spin-orbital kernel in "
            "general, so both sectors are solved together"),
        "weight_columns": ("w_psi w_dx w_dy w_dz w_even_w w_odd_w (after the "
                           "match column)"),
        "gap_spin_weights": _fmt_weights(comps, w["spin"]),
        "gap_frequency_parity_weights": _fmt_weights(FREQUENCY_PARITY_LABELS,
                                                     w["parity"]),
        "gap_spin_frequency_weights": " ".join(
            "{}_{}={:.8e}".format(c, p, w["spin_parity"][i, j])
            for i, c in enumerate(comps)
            for j, p in enumerate(FREQUENCY_PARITY_LABELS)),
        "pauli_leakage": "{:.3e}".format(leakage),
    }
    prov.update(extra_prov or {})
    prov.update({k: str(v).lower() if isinstance(v, bool) else str(v)
                 for k, v in (basis_members or {}).items()})
    prov.update(_so_provenance_lines(provenance_members))
    if pole_report is not None:
        prov.update(pole_report.text_members())
    with open(os.path.join(output_dir, eigenvalue_file), "w") as fw:
        fw.write("# Dynamic Eliashberg leading eigenvalue\n")
        if eigen_converged is not None:
            fw.write("# eigen_converged={}\n".format(
                str(bool(eigen_converged)).lower()))
        for key in sorted(prov):
            fw.write("# {} = {}\n".format(key, prov[key]))
        fw.write("# eigenvalue_selection: {}\n".format(eigenvalue_selection))
        if note:
            for line in str(note).splitlines():
                fw.write("# {}\n".format(line))
        fw.write("{:.8e}\n".format(lam))
        if eigenvalues is not None:
            fw.write("# index  Re(eigenvalue)  Im(eigenvalue)  |eigenvalue|  "
                     "match(1=fermion-antisymmetric)  w_psi  w_dx  w_dy  w_dz  "
                     "w_even_w  w_odd_w\n")
            for i, ev in enumerate(eigenvalues):
                row = "{:4d} {:15.8e} {:15.8e} {:15.8e} {:d}".format(
                    i, ev.real, ev.imag, abs(ev), int(bool(match[i])))
                row += "".join(" {:15.8e}".format(x) for x in eigen_weights[i])
                fw.write(row + "\n")

    record = {
        "gap": gap_w, "iomega": iomega, "T": T, "frequency": "dynamic",
        "eigenvalue": lam,
        "axis_order": "(A, B, kx, ky, kz, iomega), A = spin * norb_phys + orb",
        "normalization": ("L2-normalized over all (A,B,k,iomega) components; "
                          "global phase fixes the largest-|magnitude| component "
                          "real-positive (lexicographic tie-break)"),
        "momentum_convention": "e_plus_ikR",
        "index_convention": np.array(spin_orbital.INDEX_CONVENTION),
        "spin_orbital": np.array(True),
        "norb_phys": np.array(int(norb_phys)),
        "kx": np.asarray(kx), "ky": np.asarray(ky), "kz": np.asarray(kz),
        "spin_components": np.array(comps),
        "gap_spin_weights": w["spin"],
        "gap_spin_weights_w": w["spin_w"],
        "gap_frequency_parity_labels": np.array(FREQUENCY_PARITY_LABELS),
        "gap_frequency_parity_weights": w["parity"],
        "gap_spin_frequency_weights": w["spin_parity"],
        "eigenvalue_selection": str(eigenvalue_selection),
        "pauli_leakage": float(leakage),
    }
    if eigen_converged is not None:
        record["eigen_converged"] = bool(eigen_converged)
    if eigenvalues is not None:
        ew = np.asarray(eigen_weights)
        record.update({
            "eigenvalues": np.asarray(eigenvalues),
            "eigenvector_spin_weights": ew[:, :4],
            "eigenvector_frequency_parity_weights": ew[:, 4:6],
            "eigenvalue_match": np.asarray(match, dtype=bool)})
    if sz_residual is not None:
        if sz_weights is None:
            sz_weights = [so_pairing.so_sz_decomposition(gap_w, norb_phys)]
        record.update(so_pairing.sz_report(sz_weights, sz_residual, logger))
    record.update(basis_members or {})
    record.update(provenance_members or {})
    if pole_report is not None:
        record.update(pole_report.npz_members())
    np.savez(os.path.join(output_dir, _OUTPUT_NPZ), **record)

    n0 = nmat // 2
    with open(os.path.join(output_dir, gap_file), "w") as fw:
        fw.write("  ".join(["# frequency=dynamic", "index={}".format(n0),
                            "iomega_n={:.8e}".format(iomega[n0]),
                            "eigenvalue={:.8e}".format(lam),
                            "T={:.8e}".format(T)]) + "\n")
        fw.write("# spin_orbital = true\n")
        fw.write("# index_convention = {}\n".format(spin_orbital.INDEX_CONVENTION))
        fw.write("# gap_layout = {}; sigma_ij below is Delta_ij at iw_n\n".format(
            layout))
        cols = ["# kx", "ky", "kz"]
        for i in range(nd):
            for j in range(nd):
                cols += ["Re(sigma_{}{})".format(i, j), "Im(sigma_{}{})".format(i, j)]
        fw.write(" ".join(cols) + "\n")
        for ix in range(Nx):
            kxv = kx[ix] - 2.0 * np.pi if kx[ix] > np.pi else kx[ix]
            for iy in range(Ny):
                kyv = ky[iy] - 2.0 * np.pi if ky[iy] > np.pi else ky[iy]
                for iz in range(Nz):
                    kzv = kz[iz] - 2.0 * np.pi if kz[iz] > np.pi else kz[iz]
                    parts = ["{:.8f}".format(v) for v in (kxv, kyv, kzv)]
                    for i in range(nd):
                        for j in range(nd):
                            val = gap_w[i, j, ix, iy, iz, n0]
                            parts += ["{:.8e}".format(val.real),
                                      "{:.8e}".format(val.imag)]
                    fw.write(" ".join(parts) + "\n")
    return w


# ---------------------------------------------------------------------------
# The entry
# ---------------------------------------------------------------------------

def check_output_names(output_dir, gap_file, eigenvalue_file):
    """Refuse output names that collide: the three output files, resolved as
    they will be opened (absolute paths and ../ aliases included), must be
    distinct (names that differ only in case count as the same file). Called
    before any input is read."""
    from hwave.solver.base import _same_file_key
    outs = (("output_gap", gap_file), ("output_eigenvalue", eigenvalue_file),
            ("the gap archive", _OUTPUT_NPZ))
    resolved = [os.path.realpath(os.path.join(output_dir, name))
                for _, name in outs]
    for i in range(len(outs)):
        for j in range(i + 1, len(outs)):
            if _same_file_key(resolved[i]) == _same_file_key(resolved[j]):
                raise ValueError(
                    "[mode] enable_spin_orbital = true with frequency = "
                    "\"dynamic\": {} ({!r}) and {} ({!r}) resolve to the same "
                    "file '{}' (the gap archive is '{}' in path_to_output); "
                    "choose different names for [eliashberg] output_gap and "
                    "output_eigenvalue.".format(
                        outs[i][0], outs[i][1], outs[j][0], outs[j][1],
                        resolved[i], _OUTPUT_NPZ))


def _solve_and_write(A, basis, *, eli, nmat, axF, solver_mode, num_eigenvalues,
                     eigenvalue_method, spectral_shift, init_gap_mode, max_iter,
                     norb_phys, T, kx, ky, kz, output_dir, gap_file, eigenvalue_file,
                     extra, sz_residual, so_members, pole, basis_members, t_start):
    """The solve and the outputs of a spin-orbital dynamic run, shared by the
    on-site and the bond-resolved path: the Pauli leakage of the operator
    ``A``, the eigenvalue analysis or the power iteration on the
    antisymmetric space ``basis``, the gap analysis and
    :func:`write_outputs`. ``axF`` is the fermionic IR axis of the solve
    (``None``: the uniform grid); ``extra`` are provenance lines of
    ``eigenvalue.dat``. Returns the leading eigenvalue."""
    from hwave.solver.eliashberg.so_solve import (
        _SO_ANTISYM_TOL, _so_check_antisymmetric_eigenpairs, _so_solve_eigenvalue,
        _so_solve_iteration)
    from hwave.solver.eliashberg.output import (
        _last_iterate_text, _no_step_ran, _seed_mode_text, _shifted_eigenvalue_note,
        _unconverged_iteration_cause, _unconverged_iteration_remedy)
    from hwave.solver.eliashberg.eigen import _auto_lr_shift
    from hwave.solver import so_pairing
    use_ir = axF is not None

    leakage = pauli_leakage(A, basis)
    logger.info("Pauli leakage of the kernel (antisymmetric probes): %.3e", leakage)
    if not leakage <= PAULI_LEAKAGE_WARN:
        logger.warning(
            "the spin-orbital dynamic kernel maps antisymmetric gaps out of the "
            "antisymmetric space by %.3e (> %.0e); the solve is restricted to the "
            "antisymmetric space, but the kernel does not commute with the Pauli "
            "map to round-off.", leakage, PAULI_LEAKAGE_WARN)

    gap_shape = basis.shape
    seed_path = eli.get("seed_eigenvector")
    seed_full = (load_seed(seed_path, gap_shape[:-1] + (nmat,), axF)
                 if seed_path else None)

    def _on_grid(gap, written=True):
        # only the written gap is reported when its coefficients do not decay
        label = "gap on the uniform grid" if written else None
        return _fix_gauge(expand_gap(gap, axF, nmat, label) if use_ir else gap)

    if seed_full is not None:
        # what the seed does (issue #392), as dynamic.run_leading_eigenproblem
        # says it for the non-spin-orbital solver
        if solver_mode == "iteration":
            logger.info(
                "Spin-orbital dynamic Eliashberg: solver_mode = \"iteration\" "
                "ignores seed_eigenvector (the iteration starts from init_gap).")
        elif num_eigenvalues >= basis.dim - 1:
            logger.info(
                "Spin-orbital dynamic Eliashberg: seed_eigenvector is ignored on "
                "the dense branch (num_eigenvalues = %d >= dim - 1 = %d of the "
                "antisymmetric space): the complete spectrum is diagonalized and "
                "the largest real part is reported.", num_eigenvalues,
                basis.dim - 1)
        else:
            logger.info(
                "Spin-orbital dynamic Eliashberg: seed_eigenvector is used only "
                "as the ARPACK start vector; the reported eigenvalue is the "
                "largest real part, as in an unseeded run.")

    # --- solve ---
    eigenvalues_eig = eig_weights = match = sz_weights = None
    note = None
    t0 = time.time()
    if solver_mode == "iteration":
        sigma_init = initial_gap(init_gap_mode, norb_phys, kx, ky, kz, gap_shape)
        info = {}
        gap, lam, converged, n_iter = _so_solve_iteration(
            A, basis, sigma_init, max_iter,
            eli.get("alpha", 0.5), eli.get("convergence_tol", 1.0e-5),
            spectral_shift=spectral_shift, info_out=info)
        logger.info("Iteration result: eigenvalue = %.6f, converged = %s, n_iter = "
                    "%d", lam, converged, n_iter)
        selection = "iteration"
        eigen_converged = bool(converged)
        if spectral_shift is not None or not eigen_converged:
            # the SIGNED (validated) eigenvalue, or NaN and why
            note = _shifted_eigenvalue_note(
                "iteration", spectral_shift, eigen_converged, n_iter, info,
                kernel_label="dynamic kernel")
        if not eigen_converged and info.get("seed_is_eigenvector"):
            logger.warning(
                "Spin-orbital dynamic Eliashberg: no power iteration ran: %s. The "
                "eigenvalue is written as NaN with eigen_converged = false and "
                "the gap is the initial one. Use solver_mode = \"eigenvalue\" or "
                "another init_gap.", _seed_mode_text(info))
        elif not eigen_converged and _no_step_ran(info):
            logger.warning(
                "Spin-orbital dynamic Eliashberg: no power iteration ran "
                "(max_iter = %d). The eigenvalue is written as NaN with "
                "eigen_converged = false and the gap is the initial one. Raise "
                "max_iter or use solver_mode = \"eigenvalue\".", n_iter)
        elif not eigen_converged:
            logger.warning(
                "Spin-orbital dynamic Eliashberg: the power iteration %s; "
                "the eigenvalue is written as NaN with "
                "eigen_converged = false and the gap is %s. Use %s.",
                _unconverged_iteration_cause(info, n_iter),
                _last_iterate_text(info), _unconverged_iteration_remedy(info))
        gap_w = _on_grid(gap)
        if not antisymmetry_residual(gap_w) <= _SO_ANTISYM_TOL:
            raise ValueError(
                "[mode] enable_spin_orbital = true: the power iteration returned "
                "a gap that is not fermion-antisymmetric (Delta_AB(k, iw_n) = "
                "-Delta_BA(-k, -iw_n)) to round-off; it is not written.")
        lam = float(np.real(lam))
    else:
        if solver_mode == "both":
            logger.warning(
                "Dynamic solver_mode='both' runs the eigenvalue leg only; the "
                "power-iteration cross-check is skipped.")
        eigen_converged = True
        seed_red = basis.to_reduced(seed_full) if seed_full is not None else None
        # Issue #392: the seed (seed_eigenvector) is ONLY the ARPACK start
        # vector. It does not order the eigenpairs and does not exempt the
        # run from the largest-real re-solve, so a seeded run reports the
        # eigenvalue an unseeded one reports (the largest real part, #316).
        sel_info = {}
        vals, vecs = _so_solve_eigenvalue(
            A, basis, num_eigenvalues, eigenvalue_method,
            sigma_shift=eli.get("sigma_shift"), spectral_shift=spectral_shift,
            map_back=False, info_out=sel_info, start_vec=seed_red)
        selection = "LR" if spectral_shift is not None else "LM"
        if sel_info.get("selection") == "not-converged":
            # the NaN sentinel of a failed largest-real-part solve
            selection = "not-converged"
        elif sel_info.get("selection") == "LR_retry":
            # the shared driver already re-solved for the largest real part
            # (its LM set could not contain it)
            selection = "LR_retry"
            note = ("eigenvalue selection: the which='LM' set with "
                    "num_eigenvalues={} could not contain the largest real "
                    "part; the values below come from a second solve with "
                    "spectral_shift='auto' (largest real part)"
                    .format(num_eigenvalues))
        elif sel_info.get("selection") == "null-operator":
            # the kernel is exactly zero on the antisymmetric space: every
            # eigenvalue is 0
            selection = "null-operator"
        elif sel_info.get("selection") == "dense-LR" and spectral_shift is None:
            # the complete dense spectrum, selected by the largest real part
            selection = "dense-LR"
        # As in the non-spin-orbital dynamic solver: a plain which='LM' set
        # (no spectral_shift, and not every eigenpair returned; seeded or not)
        # whose leading eigenvalue is negative may have lost the physical
        # leading eigenvalue to large repulsive ones, which grow with Nmat;
        # re-solve ONCE with spectral_shift = "auto" (largest real part) on
        # the same reduced operator.
        if (selection == "LM" and eigenvalue_method == "arnoldi"
                and num_eigenvalues < basis.dim):
            # at dim - 1 the dense branch runs but keeps only the dim - 1
            # largest-magnitude eigenpairs, so it can miss the leading one too
            vals_arr = np.asarray(vals)
            scale = float(np.max(np.abs(vals_arr))) if vals_arr.size else 0.0
            neg_tol = 1.0e-8 * max(1.0, scale)
            leading_re = float(np.real(vals_arr[0])) if vals_arr.size else float("nan")
            if not vals_arr.size or leading_re < -neg_tol:
                # the set's largest |lambda| sizes the "auto" shift without a
                # second LM solve (issue #298)
                retry_shift = _auto_lr_shift(vals_arr) if vals_arr.size else "auto"
                advice = ("spectral_shift to a number (e.g. {:.4g}, the shift used "
                          "now)".format(retry_shift) if vals_arr.size
                          else "spectral_shift = \"auto\"")
                logger.warning(
                    "%s: arnoldi (which='LM', num_eigenvalues=%d) returned "
                    "no positive '%s' eigenvalue (leading Re(lambda) = "
                    "%.4g); re-solving with spectral_shift = \"auto\" "
                    "(largest real part) -- set [eliashberg] %s or use "
                    "solver_mode = \"iteration\" to avoid the extra solve",
                    "Spin-orbital dynamic Eliashberg", num_eigenvalues,
                    "fermion-antisymmetric", leading_re, advice)
                retry_info = {}
                vals, vecs = _so_solve_eigenvalue(
                    A, basis, num_eigenvalues, eigenvalue_method,
                    sigma_shift=eli.get("sigma_shift"), spectral_shift=retry_shift,
                    map_back=False, info_out=retry_info, start_vec=seed_red)
                retry_selection = retry_info.get("selection")
                vals_retry = np.asarray(vals)
                if (retry_selection == "not-converged" or not vals_retry.size
                        or not np.isfinite(float(np.real(vals_retry[0])))):
                    # the NaN sentinel of a failed largest-real-part solve
                    selection = "not-converged"
                else:
                    selection = ("LR_retry" if retry_selection == "LR"
                                 else retry_selection)
                    note = (
                        "eigenvalue selection: which='LM' with "
                        "num_eigenvalues={} returned no positive '{}' "
                        "eigenvalue (Re(lambda) = {:.4g}); the values below "
                        "come from a second solve with spectral_shift='auto' "
                        "(largest real part)".format(
                            num_eigenvalues, "fermion-antisymmetric",
                            leading_re))
        rows, match, sz_weights = [], [], []
        gap_w = None
        for i in range(len(vals)):
            g = _on_grid(basis.to_full(vecs[:, i]).reshape(gap_shape),
                         written=(i == 0))
            match.append(antisymmetry_residual(g) <= _SO_ANTISYM_TOL)
            wi = gap_weights(g, norb_phys)
            rows.append(np.concatenate([wi["spin"], wi["parity"]]))
            sz_weights.append(so_pairing.so_sz_decomposition(g, norb_phys))
            if i == 0:
                gap_w = g
        match = np.array(match, dtype=bool)
        _so_check_antisymmetric_eigenpairs(vals, match)
        eigenvalues_eig, eig_weights = np.asarray(vals), np.array(rows)
        lam = float(np.real(vals[0]))
        # NaN only when the largest-real-part solve failed on an operator
        # too large for the dense fallback (eliashberg.eigen._solve_leading)
        eigen_converged = bool(np.isfinite(lam))
        for i, ev in enumerate(vals):
            logger.info("  %3d: %.6f%+.6fi (|ev| = %.6f)", i, ev.real, ev.imag,
                        abs(ev))
    logger.info("Spin-orbital dynamic leading eigenvalue lambda = %.6f (solve "
                "%.2f s)", lam, time.time() - t0)

    extra = dict(extra)
    if solver_mode == "iteration":
        extra["init_gap"] = str(init_gap_mode)
    w = write_outputs(
        output_dir, gap_file, eigenvalue_file, gap_w=gap_w, lam=lam,
        eigenvalues=eigenvalues_eig, eigen_weights=eig_weights, match=match,
        norb_phys=norb_phys, T=T, kx=kx, ky=ky, kz=kz,
        eigenvalue_selection=selection, leakage=leakage, note=note,
        extra_prov=extra, sz_residual=sz_residual, sz_weights=sz_weights,
        provenance_members=so_members, eigen_converged=eigen_converged,
        pole_report=pole, basis_members=basis_members)
    logger.info("leading gap: spin weights %s; frequency parity %s",
                _fmt_weights(so_pairing.SPIN_COMPONENTS, w["spin"]),
                _fmt_weights(FREQUENCY_PARITY_LABELS, w["parity"]))
    logger.info("=== Done (%.2f s) ===", time.time() - t_start)
    return lam


_SO_BOND_DYNAMIC_LADDER = (
    "[eliashberg] bond_channels=true with chi0q_mode = \"calc\" is an RPA-ladder bond "
    "dressing, at every bosonic frequency, on the Green function %s. It is NOT a "
    "conserving FLEX result, so absolute lambda values are not comparable with those of "
    "chi0q_mode = \"flex\".")
_SO_BOND_ARCHIVE_UNCONVERGED = (
    "[eliashberg] flex_bond_archive = '%s' records scf_converged = false: the pairing "
    "vertex is built from the susceptibility of an unconverged FLEX run.")


def _solve_so_bond_dynamic(input_dict, cfg, *, so_run, cell, epsilon_k, beta, filling,
                           chi0q_mode, run_args):
    """The dynamic spin-orbital Eliashberg solve with bond-resolved channels
    (``[eliashberg] bond_channels = true``, issue #469), from the run's band
    ``epsilon_k`` on; returns the leading eigenvalue.

    ``chi0q_mode = "calc"``: the Green function is the band's, or the one
    read from ``bond_green``, and the bond susceptibility is the RPA ladder
    of its bubble. ``"flex"``: the dressed bond susceptibility of the
    archive ``flex_bond_archive`` of a spin-orbital bond FLEX run
    (:func:`hwave.solver.so_bond_archive.load_so_bond_archive`, which checks
    it against this run) and its companion Green function. The memory is
    admitted before the Green function of a file is read and before any bond
    array is allocated. ``run_args`` are the options of
    :func:`_solve_and_write` this function does not decide."""
    from hwave.solver.eliashberg.bond import (
        _admit_so_bond_dynamic, _so_bond_dynamic_operator, _so_bond_dynamic_vertex,
        _so_bond_green)
    from hwave.solver.eliashberg.io import _resolve_flex_dir
    from hwave.solver.eliashberg.so_solve import _so_own_state, _so_writer_members
    from hwave.solver.eliashberg.static import (
        _SO_BOND_B1_INFO, _SO_BOND_DYNAMIC_LABEL, _SO_BOND_PAIRLIFT_INFO,
        _so_bond_has_offsite_pairlift)
    eli, nmat, norb_phys = (run_args[k] for k in ("eli", "nmat", "norb_phys"))
    topo = so_run.bond.topo
    n_channels = len(topo.delta_r)
    delta_r_text = str([[int(x) for x in dr] for dr in topo.delta_r])
    logger.info("Bond channels: B = %d, Delta r = %s", n_channels, delta_r_text)
    if n_channels == 1:
        logger.info(_SO_BOND_B1_INFO)
    elif _so_bond_has_offsite_pairlift(so_run.context.compiled):
        logger.info(_SO_BOND_PAIRLIFT_INFO)

    def admit(archive_sources, green_path):
        return _admit_so_bond_dynamic(
            so_run, cfg=cfg, cell=cell, nmat=nmat, nd=2 * norb_phys,
            shape=np.shape(epsilon_k)[2:5], solver_mode=run_args["solver_mode"],
            num_eigenvalues=run_args["num_eigenvalues"], max_iter=max(1, run_args["max_iter"]),
            spectral_shift=eli.get("spectral_shift"),
            eigenvalue_method=run_args["eigenvalue_method"], log=logger, green_path=green_path,
            archive_sources=archive_sources)

    archive, green_path = None, cfg.green
    if chi0q_mode == "flex":
        from hwave.solver.so_bond_archive import load_so_bond_archive
        path = os.path.join(_resolve_flex_dir(input_dict),
                            str(eli.get("flex_bond_archive", "longitudinal_bond.npz")))
        admitted = []
        archive = load_so_bond_archive(
            path, run_band=so_run.band, run_state=so_run.state,
            run_interaction=so_run.context.interaction, run_bond=so_run.bond.inputs,
            admit=lambda *files: admitted.append(admit(*files)))
        admission, green_path = admitted[0], archive.green_path
        logger.info("Using the bond susceptibility of the spin-orbital FLEX run in '%s' "
                    "(all %d bosonic frequencies) and its Green function '%s'",
                    path, nmat, green_path)
        if archive.scf_converged is False:
            logger.warning(_SO_BOND_ARCHIVE_UNCONVERGED, path)
    else:
        admission = admit(None, green_path)
    so_green = _so_bond_green(
        epsilon_k, so_run, norb_phys=norb_phys, filling=filling, beta=beta, nmat=nmat,
        coeff_tail=cfg.coeff_tail, bond_green=green_path,
        coeff_tail_source=cfg.coeff_tail_source, frequency="dynamic", bubble=archive is None)
    if archive is None:
        # after a borrowed file is accepted: a refused one logs no ladder text
        logger.warning(_SO_BOND_DYNAMIC_LADDER,
                       "built from the Transfer (and Extern) input" if green_path is None
                       else "read from bond_green = '{}'".format(green_path))
    logger.info("mu = %.6f", so_green.mu)
    t0 = time.time()
    store, pole = _so_bond_dynamic_vertex(so_run, admission, so_green, beta=beta, nmat=nmat,
                                          archive=archive)
    dyn = _so_bond_dynamic_operator(admission, store, so_green, beta=beta,
                                    norb_phys=norb_phys, nmat=nmat)
    store.release()
    logger.info("bond vertex, pair bubble and basis built in %.2f s; antisymmetric "
                "space dimension %d of %d", time.time() - t0, dyn.basis.dim, dyn.basis.n)

    # the state of the Green function the kernel uses: the run's own for the
    # band's G, the producer's recorded state for one read from a file
    state = so_green.state
    if state is None:
        state = _so_own_state(so_green.eigenvalues, beta, so_green.mu, nmat,
                              so_run.state.target)
    members = _so_writer_members("sc_so_bond_dynamic", _SO_BOND_DYNAMIC_LABEL, so_run,
                                 so_green.fp_green, state, bond=so_run.bond.inputs,
                                 fp_green_source=so_green.fp_green_source)
    # a bond-resolved archive records its slot layout (fingerprint.check_layout_members)
    members["block_layout"] = np.array(str(admission.layout))
    extra = {
        "chi0q_mode": str(chi0q_mode),
        "bond_channels": "true",
        "bond_n_channels": str(n_channels),
        "bond_delta_r": delta_r_text,
        "bond_max_shells": ("unset" if cfg.max_shells is None
                            else str(int(cfg.max_shells))),
        "so_bond_layout": admission.layout,
        "so_bond_layout_reason": admission.layout_reason,
        "bond_memory_cap": admission.cap_summary,
    }
    if archive is None:
        extra["bond_coeff_tail"] = repr(float(cfg.coeff_tail))
        extra["bond_coeff_tail_source"] = str(cfg.coeff_tail_source)
        extra["approximation"] = "RPA-ladder bond dressing at every bosonic frequency" + (
            "" if green_path is None else " on a borrowed Green function")
        if green_path is not None:
            extra["bond_green"] = str(green_path)
            extra["bond_coeff_tail_applied"] = repr(float(
                so_green.carrier.coeff_tail_applied))
    else:
        extra["approximation"] = "FLEX bond susceptibility"
        extra["flex_bond_archive"] = str(path)
        extra["flex_bond_archive_green"] = str(green_path)
    if so_green.leak is not None:
        extra["bond_green_leak"] = "%.3e" % so_green.leak
    if so_green.scf_converged is not None:
        extra["bond_green_scf_converged"] = "true" if so_green.scf_converged else "false"
    del so_green, store
    return _solve_and_write(
        dyn.operator, dyn.basis, axF=None, extra=extra, sz_residual=max(dyn.r_V, dyn.r_G),
        so_members=members, pole=pole, basis_members=None, **run_args)


def solve_dynamic_so(input_dict):
    """Solve the spin-orbital dynamic Eliashberg equation (issue #284).

    Reached from ``sc.calc_eliashberg`` (and from a direct
    ``eliashberg_dynamic.solve_dynamic`` call) when ``[mode]
    enable_spin_orbital`` is set and ``[eliashberg] frequency = "dynamic"``.
    Returns the leading eigenvalue (the real part of the eigenvalue analysis'
    first eigenvalue, or the power iteration's value)."""
    from hwave.solver.eliashberg.static import DEFAULT_SOLVER_MODE, _SO_DYNAMIC_LABEL
    from hwave.solver.eliashberg.band import _calc_eigenvalues, _determine_mu
    from hwave.solver.eliashberg.config import (
        _coerce_run_beta, _read_so_bond_config, _so_bond_entry_warnings)
    from hwave.solver.eliashberg.bond import _build_bond_green
    from hwave.solver.eliashberg.so_solve import (
        _so_bond_run,
        _so_epsilon_k,
        _so_flex_writer_members,
        _so_own_state,
        _so_rpa_vertex,
        _so_run_inputs,
        _so_writer_members)
    from hwave.solver.eliashberg.io import (_DEFAULT_NMAT, _read_interaction_files, _read_so_extern, _resolve_flex_dir, _load_flex_so, _so_green_fp, _calc_chi0q_internal)
    from hwave.solver.eliashberg.eigen import _resolve_spectral_shift
    from hwave.solver.eliashberg.input_keys import read_max_iter, read_num_eigenvalues
    from hwave.solver import so_pairing, spin_orbital

    from hwave.solver.eliashberg.config import canonicalize_shape_keys
    # CellShape / SubShape are case-insensitive keys (#306)
    input_dict = canonicalize_shape_keys(input_dict)
    t_start = time.time()
    # this IS the dynamic entry (also when eliashberg_dynamic.solve_dynamic is
    # called directly, without a frequency key): check the configuration as a
    # dynamic one, before anything is read
    eli_raw = {k: v for k, v in (input_dict.get("eliashberg", {}) or {}).items()
               if str(k).lower() != "frequency"}
    eli_raw["frequency"] = "dynamic"
    so_pairing.check_so_config(dict(input_dict, eliashberg=eli_raw))
    eli = CaseInsensitiveDict(eli_raw)
    # the options are checked before anything is read (issue #391)
    from hwave.solver.rpa import rpa_solve_workers
    rpa_solve_workers()     # refuses a malformed HWAVE_RPA_THREADS here
    max_iter = read_max_iter(eli)
    bond_cfg = _read_so_bond_config(eli)
    fft_workers = 1
    if bond_cfg.use_bond:
        _so_bond_entry_warnings(eli, logger)
    else:       # the bond path does not use the key
        from hwave.solver.threaded import validate_fft_workers
        fft_workers = validate_fft_workers(eli.get("fft_workers", 1),
                                           "[eliashberg] fft_workers")
    mode_param = input_dict["mode"]["param"]
    T = mode_param["T"]
    beta = _coerce_run_beta(T)
    Nx, Ny, Nz = _grid(mode_param)
    Nk = Nx * Ny * Nz
    nmat = int(mode_param.get("Nmat", _DEFAULT_NMAT))
    if nmat <= 0 or nmat % 2 != 0:
        raise ValueError(
            "[mode] enable_spin_orbital = true with frequency = \"dynamic\" "
            "requires an even, positive [mode.param] Nmat; got {}".format(nmat))
    chi0q_mode = eli.get("chi0q_mode")
    solver_mode = eli.get("solver_mode", DEFAULT_SOLVER_MODE)
    num_eigenvalues = read_num_eigenvalues(eli)
    eigenvalue_method = eli.get("eigenvalue_method", "arnoldi")
    # an absent spectral_shift means "auto" for the power iteration and no
    # shift for the eigenvalue solver; "none" means no shift for both
    spectral_shift = _resolve_spectral_shift(
        eli.get("spectral_shift"),
        "iteration" if solver_mode == "iteration" else "eigenvalue")
    init_gap_mode = eli.get("init_gap", DEFAULT_INIT_GAP)
    use_ir = str(eli.get("matsubara_basis", "uniform")).lower() == "ir"
    ir_keep_static = use_ir and _ir_keep_static_requested(eli)
    for key in ("ir_wmax", "ir_tol", "ir_keep_static_chi"):
        if key in eli and not use_ir:
            logger.warning("[eliashberg] %s is not used on the uniform grid "
                           "(matsubara_basis = \"uniform\"); it is ignored.", key)
    gap_file = eli.get("output_gap", "gap.dat")
    eigenvalue_file = eli.get("output_eigenvalue", "eigenvalue.dat")
    output_dir = input_dict["file"]["output"]["path_to_output"]
    check_output_names(output_dir, gap_file, eigenvalue_file)

    # --- model (no heavy work yet) ---
    geom_info, hr, interactions = _read_interaction_files(input_dict)
    nd = geom_info["norb"]
    norb_phys = spin_orbital.physical_norb(
        nd, True, source="the Geometry file ({})".format(
            input_dict["file"]["input"]["interaction"].get("Geometry", "")))
    # every R = 0 row is treated exactly; [mode.param] orbital_site is never
    # parsed (one WARNING when given, from the entry context, which also
    # holds the interaction compiled once for the nested RPA runs)
    so_pairing.check_so_supported(input_dict, interactions, norb_phys=norb_phys)
    so_context = spin_orbital.build_so_entry_context(
        input_dict["mode"].get("param"), interactions, norb_phys, logger)
    # the Zeeman field of an Extern file (issue #88), read and checked in
    # every chi0q_mode before any heavy work
    extern_table, _extern_file = _read_so_extern(input_dict, norb_phys)
    n_filling = mode_param.get("filling")
    if n_filling is None:
        raise ValueError(
            "[mode.param] filling must be specified (the spin-orbital archive "
            "checks compare the filling target).")
    # this run's band and state, for the archive checks (#88)
    so_run = _so_run_inputs(input_dict, hr, extern_table, norb_phys, beta,
                            nmat, n_filling, context=so_context,
                            bond=(_so_bond_run(so_context, geom_info["rvec"],
                                               bond_cfg.max_shells)
                                  if bond_cfg.use_bond else None))
    logger.info("=== Spin-orbital dynamic Eliashberg solver (issue #284) ===")
    logger.info("T = %s, beta = %.6g, grid %dx%dx%d, Nmat = %d, nd = %d "
                "spin-orbitals (%d physical orbitals), chi0q_mode = %s, "
                "solver_mode = %s", T, beta, Nx, Ny, Nz, nmat, nd, norb_phys,
                chi0q_mode, solver_mode)

    kx = np.linspace(0, 2.0 * np.pi, Nx, endpoint=False)
    ky = np.linspace(0, 2.0 * np.pi, Ny, endpoint=False)
    kz = np.linspace(0, 2.0 * np.pi, Nz, endpoint=False)
    run_args = dict(
        eli=eli, nmat=nmat, solver_mode=solver_mode, num_eigenvalues=num_eigenvalues,
        eigenvalue_method=eigenvalue_method, spectral_shift=spectral_shift,
        init_gap_mode=init_gap_mode, max_iter=max_iter, norb_phys=norb_phys, T=T,
        kx=kx, ky=ky, kz=kz, output_dir=output_dir, gap_file=gap_file,
        eigenvalue_file=eigenvalue_file, t_start=t_start)
    if bond_cfg.use_bond:
        return _solve_so_bond_dynamic(
            input_dict, bond_cfg, so_run=so_run, cell=geom_info["rvec"],
            epsilon_k=_so_epsilon_k(input_dict, kx, ky, kz, hr, extern_table, norb_phys),
            beta=beta, filling=n_filling, chi0q_mode=chi0q_mode, run_args=run_args)

    # --- memory guard, from the configuration and the archive headers ---
    nmat_est = nmat
    if chi0q_mode == "flex":
        flex_dir = _resolve_flex_dir(input_dict)
        for fname, keys, axis in (
                (eli.get("flex_chiq", "chiq.npz"), ("chiq",), 0),
                (eli.get("flex_chi0q", "chi0q.npz"), ("chi0q",), 0),
                (eli.get("flex_green", "green.npz"), ("green",), 1)):
            nf = _npz_freq_size(os.path.join(flex_dir, fname), keys, axis)
            if nf is not None and nf != nmat:
                raise ValueError(
                    "FLEX archive '{}' holds {} Matsubara frequencies, but "
                    "[mode.param] Nmat = {}: frequency = \"dynamic\" needs the "
                    "FLEX outputs on the run's grid. Re-run FLEX with the same "
                    "Nmat.".format(os.path.join(flex_dir, fname), nf, nmat))

    axes = axF = axB = V_inst_rt = None
    if use_ir:
        axes = axF, axB = ir_axes(
            eli, beta, lambda: _so_epsilon_k(input_dict, kx, ky, kz, hr,
                                             extern_table, norb_phys),
            interactions, n_filling)
        # a grid too coarse for the basis is refused here, before the inputs
        axB.uniform_matrices(nmat, with_constant=True)
        axF.uniform_matrices(nmat)
        if eli.get("seed_eigenvector"):
            axF.uniform_matrices(nmat, with_constant=True)      # load_seed
    need = estimate_memory_bytes(nd, Nk, nmat_est, solver_mode, num_eigenvalues,
                                 chi0q_mode, axes=axes)
    check_memory(need, eli.get("mem_limit_gb"))

    use_gpu = backend.as_bool(eli.get("gpu", False))
    xp, gpu_active = backend.get_backend(
        use_gpu, logger=logger,
        required=backend.as_bool(eli.get("gpu_required", False)))

    # --- inputs: chi at every bosonic frequency, and G ---
    gam = _so_rpa_vertex(input_dict, so_context=so_run.context)
    if chi0q_mode == "flex":
        chi_w, green_w, chi0_w, chi_path, borrowed = _load_flex_so(
            input_dict, nd, Nx, Ny, Nz, interactions=interactions, full=True,
            so_run=so_run)
        logger.info("Using the spin-orbital FLEX chiq (all %d bosonic "
                    "frequencies) and dressed Green's function", nmat)
        # the borrowed G as consumed: its digest, mu and closure density on
        # this run's band (equal to the FLEX run's: the band was checked)
        so_members = _so_flex_writer_members(
            "sc_so_dynamic", _SO_DYNAMIC_LABEL, so_run, borrowed, green_w,
            _so_epsilon_k(input_dict, kx, ky, kz, hr, extern_table, norb_phys),
            beta)
        consistency = _check_vertex_every_frequency(gam, chi_w, chi0_w,
                                                    chi_path, T)
        # issue #397: the static RPA pole of the archived bubble (the FLEX
        # run's final iterate)
        pole = _check_static_pole(chi0_w[nmat // 2], gam, (Nx, Ny, Nz), chi0q_mode,
                                  archive=chi_path)
        del chi0_w
    else:
        # spin-block band, Extern included (the band of the spinful RPA chi0)
        epsilon_k = _so_epsilon_k(input_dict, kx, ky, kz, hr, extern_table,
                                  norb_phys)
        eigenvalues, eigenvectors = _calc_eigenvalues(epsilon_k)
        mu = _determine_mu(eigenvalues, beta, n_filling, nd)
        logger.info("mu = %.6f", mu)
        green_w = _build_bond_green(
            eigenvalues, eigenvectors, mu, beta, nmat, 0.0, None,
            spin_orbital_mode=True).full_sc
        # the kernel's own G and state
        so_members = _so_writer_members(
            "sc_so_dynamic", _SO_DYNAMIC_LABEL, so_run, _so_green_fp(green_w),
            _so_own_state(eigenvalues, beta, mu, nmat, so_run.state.target))
        chi0q_raw = _calc_chi0q_internal(input_dict, chi0q_tensor="general",
                                         precomputed_mu=mu,
                                         so_context=so_run.context)
        nvol, nd2 = Nk, nd * nd
        if np.shape(chi0q_raw) != (nmat, nvol) + (nd,) * 4:
            raise ValueError(
                "internal error: the spinful chi0q has shape {}, expected "
                "{}".format(np.shape(chi0q_raw), (nmat, nvol) + (nd,) * 4))
        # issue #397: the static RPA pole of the bare bubble
        pole = _check_static_pole(
            np.asarray(chi0q_raw[nmat // 2]).reshape(nvol, nd2, nd2), gam,
            (Nx, Ny, Nz), chi0q_mode)
        chi_w = np.empty((nmat, nvol, nd2, nd2), dtype=complex)
        eye = np.eye(nd2, dtype=complex)
        for m in range(nmat):
            c0 = np.asarray(chi0q_raw[m], dtype=complex).reshape(nvol, nd2, nd2)
            chi_w[m] = np.linalg.solve(eye[None] + c0 @ gam, c0)
        del chi0q_raw, c0       # c0 is a view: it would keep chi0q alive
        consistency = None

    # --- vertex (q, i nu) -> (r, tau), then the pair bubble ---
    t0 = time.time()
    sz_flat = 0.0
    if use_ir:
        # (q, i nu) and G on the nodes; the flat part of the vertex apart
        chi_w, chi_const, green_w = compress_inputs(
            chi_w, green_w, axes, nmat, ir_keep_static)
        V_inst = flat_vertex(gam, chi_const, nd, (Nx, Ny, Nz))
        logger.info("IR: frequency-independent vertex contracted separately "
                    "(max |V| = %.6g)", float(np.abs(V_inst).max()))
        sz_flat = so_pairing.sz_conservation_residual(V=V_inst, norb_phys=norb_phys)
        V_inst_rt = backend.spatial_ifftn(V_inst, axes=(-3, -2, -1),
                                          workers=fft_workers)
        del V_inst, chi_const
    V_w = so_pairing.so_pairing_vertex_dynamic(gam, chi_w, nd, (Nx, Ny, Nz),
                                               include_bare=not use_ir)
    del chi_w, gam
    # S_z-conservation residual (issue #88), once per run, on the host: r_V
    # before V_w moves to the device or is freed, r_G before green_w is freed
    sz_residual = max(sz_flat, so_pairing.sz_conservation_residual(
        V=V_w, norb_phys=norb_phys))
    if gpu_active:
        backend.warn_if_device_memory_short(
            (6 if use_ir else 3) * V_w.nbytes, logger, label="the spin-orbital dynamic Eliashberg "
            "kernel")
        logger.info("GPU backend active (CuPy): moving the pairing vertex and G2 "
                    "to the device (%.2f GB each).", V_w.nbytes / 1e9)
        V_w = xp.asarray(V_w)
        if use_ir:
            V_inst_rt = xp.asarray(V_inst_rt)
    Vs_rt = (_ir_vertex_to_rtau(V_w, axB, axF, fft_workers) if use_ir
             else vertex_to_rt(V_w, workers=fft_workers))
    del V_w
    G2_w = calc_g2_dynamic(green_w, beta)
    sz_residual = max(sz_residual, so_pairing.sz_conservation_residual(
        green=green_w, norb_phys=norb_phys))
    del green_w
    if gpu_active:
        G2_w = xp.asarray(G2_w)
    A, basis = make_operator(Vs_rt, G2_w, beta, workers=fft_workers, axF=axF,
                             V_inst_rt=V_inst_rt)
    logger.info("vertex, pair bubble and basis built in %.2f s; antisymmetric "
                "space dimension %d of %d (self-paired %d)", time.time() - t0,
                basis.dim, basis.n, basis.n_self)
    if basis.n_self != 0:
        raise ValueError("internal error: the dynamic Pauli map has {} "
                         "self-paired elements".format(basis.n_self))

    extra = {"chi0q_mode": str(chi0q_mode)}
    if consistency is not None:
        extra["flex_vertex_backward_error_max"] = "{:.3e}".format(consistency)
    basis_members = ({"matsubara_basis": "ir", "ir_tol": axF.eps,
                      "ir_wmax": axF.wmax, "ir_L": axF.L,
                      "ir_keep_static_chi": bool(ir_keep_static)}
                     if use_ir else None)
    return _solve_and_write(
        A, basis, axF=axF, extra=extra, sz_residual=sz_residual, so_members=so_members,
        pole=pole, basis_members=basis_members, **run_args)
