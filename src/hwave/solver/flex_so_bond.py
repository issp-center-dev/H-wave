"""The spin-orbital bond-resolved FLEX (issue #270): one map of the FLEX
self-consistency on the bond channels (:func:`so_bond_flex_map`) and the
admission rows of the FLEX SCF beyond the bond plan's own
(:func:`flex_so_bond_rows`, for :func:`hwave.solver.so_bond.plan_so_bond`
with the consumer ``flex_scf``).
"""
import contextlib
import dataclasses
import logging
import math
from typing import NamedTuple, Optional

import numpy as np

from . import backend as _bk, bond_channels, flex_bond, so_bond

logger = logging.getLogger(__name__)

__all__ = ["SOBondFlexMap", "so_bond_flex_map", "flex_so_bond_rows", "SOBondFlexAdmission",
           "admit_so_bond_flex", "CAP_KEY", "MAX_SHELLS_KEY", "FREQ_BATCH_CANDIDATES",
           "flex_so_bond_device_rows", "IndexCacheSpec", "DEVICE_INDEX_CACHE",
           "HEADER_ALLOWANCE", "device_bookkeeping_bytes", "SOBondDeviceContext",
           "SOBondMapDiagnostics", "so_bond_archive_pass", "host_archive_payload"]

_ENTRY = 16                     # bytes per complex128 entry
#: the per-map Green-function digest hashes at most this many bytes per copy
_DIGEST_COPY_CAP = 64 * 2 ** 20
#: the resident row of the solve's small objects (flex_so_bond_rows)
_SOLVER_BOOKKEEPING = 64 * 2 ** 10
#: numpy's compile-time iterator buffer size NPY_BUFSIZE in entries (einsum's
#: buffered iterator uses it; ``np.setbufsize`` does not change it)
_EINSUM_BUFSIZE = 8192


def flex_so_bond_rows(*, nmat, nvol, nd, depth, mixing, n_types, split_seed=False,
                      archive=None):
    """The FLEX SCF rows of a spin-orbital bond plan: ``(resident_rows,
    extra_rows)`` for :func:`hwave.solver.so_bond.plan_so_bond`
    (``resident_rows=`` and ``extra_rows=``).

    With ``G = 16 nmat nvol nd^2`` (one spin-orbital Green function) and
    ``C = 16 nmat nvol nd^4`` (one channel-0 susceptibility block over the
    frequency grid):

    * resident: the persistent rows of :func:`hwave.solver.flex_bond.
      flex_scf_rows` with ``nmodes = nd`` (``state``, ``seed_envelope``,
      ``anderson_history``, ``anderson_work``, ``eigenpairs_hf``,
      ``flex_arrays``, ``hf_tables``) and ``collapses = 2 C`` (the chi0q
      and chiq buffers of the last map);
    * extra: its phase rows (``green_mu``, ``density_hf``, ``convergence``,
      ``mixing``; each row named by its phase), ``("convergence",
      "green_digest", 2 min(G, 64 MiB))`` (the per-map Green-function
      digest), ``("transport", "transport", 4 G + 4 C)`` and
      ``("post_scf", "post_scf", G + C)``;
    * ``solver_bookkeeping = 64 KiB`` (resident): the small objects alive
      for the whole solve that no array row counts (the admission and slot
      geometry, the solver's attribute tables, the H0 / eigenpair copies,
      array headers); measured about 41 KB in about 390 blocks on a 4 x 4 mesh
      only (nd = 2 and 4), the same at Nmat 8 and 32 (2026-11-16, numpy 2.4.6
      and 1.26.4); some of these objects scale with nvol, so larger meshes
      are not covered by this measurement;
    * the iterator buffers of the two many-index ``einsum`` contractions,
      for numpy builds that evaluate them through a buffered ``nditer``
      (numpy 1.26: one buffer of ``min(n_iter, b)`` complex entries per
      buffered operand, ``n_iter`` the product of every index extent of the
      contraction and ``b = 8192`` numpy's compile-time
      buffer size NPY_BUFSIZE, which ``np.setbufsize`` does not change for einsum; numpy 2
      allocates none of it). The density's reference Green function
      ``einsum('kaj,wkj,kbj->wkab')`` (``n_iter = nmat nvol nd^3``, four
      buffered operands): ``density_einsum_workspace = 4 * 16 min(nmat
      nvol nd^3, 8192)`` in ``density_hf`` and in ``post_scf`` (the final
      state evaluates the same density); the transport contraction
      ``einsum('frcadb,frcd->frab')`` (``n_iter = nmat nvol nd^4``, two
      buffered operands): ``transport_einsum_workspace = 2 * 16 min(nmat
      nvol nd^4, 8192)`` in ``transport``. The buffer counts are measured
      (numpy 1.26.4: the peak above the output is these bytes, plus under
      2 KB, over nmat 2..128, nvol 16..256, nd 2 and 4).

    ``split_seed`` is False on the spin-orbital path (its seeds are
    refused), so ``seed_envelope`` is 0 by default.

    ``archive = (output_layout, inline_max_bytes)`` adds the rows of the
    archive's final susceptibility pass and write, with ``H = 16 nvol
    nd^2`` (one static field): ``final_state_live = 4 G + 2 H`` in the
    phases ``archive_bubble`` and ``archive_dressing`` (the Green function
    of the solve and its copy, the self-energy, the fluctuation
    self-energy, plus ``sigma_static`` and the density), and in
    ``archive_write``: ``archive_write = min(inline_max_bytes, 16 MiB) +
    1 MiB`` (the zip writer's chunk), ``archive_index = 65536`` and
    ``final_state_live = 3 G + 2 H``. ``inline_max_bytes`` is the largest
    member the archive stores inline. Every byte count is an ``int``."""
    nmat, nvol, nd = int(nmat), int(nvol), int(nd)
    persistent, phase = flex_bond.flex_scf_rows(nmat=nmat, nvol=nvol, nmodes=nd, depth=depth,
                                                mixing=mixing, n_types=n_types,
                                                split_seed=split_seed)
    G = _ENTRY * nmat * nvol * nd * nd
    C = _ENTRY * nmat * nvol * nd ** 4
    density_ws = _ENTRY * 4 * min(nmat * nvol * nd ** 3, _EINSUM_BUFSIZE)
    transport_ws = _ENTRY * 2 * min(nmat * nvol * nd ** 4, _EINSUM_BUFSIZE)
    resident = tuple((k, int(v)) for k, v in persistent.items()) + (
        ("collapses", int(2 * C)), ("solver_bookkeeping", _SOLVER_BOOKKEEPING))
    extra = tuple((k, k, int(v)) for k, v in phase.items()) + (
        ("density_hf", "density_einsum_workspace", int(density_ws)),
        ("convergence", "green_digest", int(2 * min(G, _DIGEST_COPY_CAP))),
        ("transport", "transport", int(4 * G + 4 * C)),
        ("transport", "transport_einsum_workspace", int(transport_ws)),
        ("post_scf", "post_scf", int(G + C)),
        ("post_scf", "density_einsum_workspace", int(density_ws)))
    if archive is not None:
        # the writer's zip chunk (numpy's zip writer copies one of this size)
        from .so_bond_archive import _ZIP_CHUNK
        layout, inline_max = archive
        if layout not in ("npz", "sidecar"):
            raise ValueError("flex_so_bond_rows: archive[0] must be 'npz' or 'sidecar', got {!r}"
                             .format(layout))
        if isinstance(inline_max, bool) or not isinstance(inline_max, (int, np.integer)) \
                or int(inline_max) < 0:
            raise ValueError("flex_so_bond_rows: archive[1] must be an integer >= 0, got {!r}"
                             .format(inline_max))
        H = _ENTRY * nvol * nd * nd
        extra += (("archive_bubble", "final_state_live", int(4 * G + 2 * H)),
                  ("archive_dressing", "final_state_live", int(4 * G + 2 * H)),
                  ("archive_write", "archive_write",
                   int(min(int(inline_max), _ZIP_CHUNK) + 2 ** 20)),
                  ("archive_write", "archive_index", 65536),
                  ("archive_write", "final_state_live", int(3 * G + 2 * H)))
    return resident, extra


# ---------------------------------------------------------------------------
# The device rows of the FLEX SCF
# ---------------------------------------------------------------------------

class IndexCacheSpec(NamedTuple):
    """One index array a device solve keeps on the device.

    ``shape(B, nd)`` returns the shapes of the arrays of the entry (one
    per S_z sector where the entry holds three); ``None`` for an entry whose
    shape depends on the call, not on ``(B, nd)``. ``lifetime`` is
    ``"store"`` (alive with the device store), ``"solve"`` (alive with the
    device context), ``"call"`` (built and dropped by one store call) or
    ``"guard call"`` (built and dropped by one guard call of the
    dressing); the last two are charged in the row of that call's phase,
    not in ``device_bookkeeping``."""
    name: str
    owner: str
    layouts: tuple
    shape: object
    dtype: np.dtype
    lifetime: str


def _sector_pairs(nd):
    """The pair counts of the S_z sectors ``0``, ``+1``, ``-1`` within one
    channel: ``2 norb**2``, ``norb**2``, ``norb**2`` (they sum to
    ``nd**2``)."""
    n = (nd // 2) ** 2
    return (2 * n, n, n)


def _per_sector(scale):
    return lambda B, nd: tuple((scale(B) * p,) for p in _sector_pairs(nd))


_PACKED_ONLY = ("sz_packed",)
_INT64 = np.dtype(np.int64)
#: the index arrays of a device solve: the S_z-packed store's slot maps
#: and the device context's channel-0 and p_b maps (the dense layout keeps
#: none of these: its p_b is a reshape of the store's blocks), the per-pair
#: maps of the store's put_pair / get_pair_full (charged inside the bubble's
#: pair block and the transport) and the indices of the exact blocks the
#: dressing guard gathers (at most nb * nvol int64 per guard call, so their
#: shape depends on the batch, not on (B, nd): charged inside the device row
#: guard_workspace). The pairing kernel's pp-sector gather and the Gamma_B
#: packing permutations are never moved to the device (the FLEX solve does
#: not read the first; Gamma_B is packed on the host before its one
#: transfer), so they are not entries
DEVICE_INDEX_CACHE = (
    IndexCacheSpec("local_d", "packed store", _PACKED_ONLY,
                   lambda B, nd: ((B * nd * nd,),), _INT64, "store"),
    IndexCacheSpec("rp_d", "packed store", _PACKED_ONLY, _per_sector(lambda B: 1), _INT64,
                   "store"),
    IndexCacheSpec("off_mask_d", "packed store", _PACKED_ONLY,
                   lambda B, nd: ((nd * nd, nd * nd),), np.dtype(np.bool_), "store"),
    IndexCacheSpec("c0_d", "device context", _PACKED_ONLY, _per_sector(lambda B: 1), _INT64,
                   "solve"),
    IndexCacheSpec("pb_perm_d", "device context", _PACKED_ONLY, _per_sector(lambda B: B),
                   _INT64, "solve"),
    IndexCacheSpec("rows_d", "packed store", _PACKED_ONLY, _per_sector(lambda B: 1), _INT64,
                   "call"),
    IndexCacheSpec("cols_d", "packed store", _PACKED_ONLY, _per_sector(lambda B: 1), _INT64,
                   "call"),
    IndexCacheSpec("exact_idx_d", "dressing guard", so_bond.LAYOUTS, None, _INT64,
                   "guard call"),
)
#: the array headers and small objects of the device solve
HEADER_ALLOWANCE = 65536


def device_bookkeeping_bytes(*, B, nd, layout):
    """The device row ``device_bookkeeping``: the bytes of every entry of
    :data:`DEVICE_INDEX_CACHE` with lifetime ``"store"`` or ``"solve"`` in
    ``layout`` plus :data:`HEADER_ALLOWANCE`; S_z-packed ``8 (2 ND + 2 P) +
    P**2 + 65536`` (``P = nd**2``, ``ND = B P``), dense ``65536``."""
    if layout not in so_bond.LAYOUTS:
        raise ValueError("device_bookkeeping_bytes: layout must be 'dense' or 'sz_packed', "
                         "got {!r}".format(layout))
    B, nd = int(B), int(nd)
    total = 0
    for spec in DEVICE_INDEX_CACHE:
        if spec.lifetime in ("store", "solve") and layout in spec.layouts:
            total += sum(math.prod(shape) for shape in spec.shape(B, nd)) * spec.dtype.itemsize
    return int(total + HEADER_ALLOWANCE)


def flex_so_bond_device_rows(*, nmat, nvol, nd, B, layout):
    """The device rows of the FLEX SCF beside the bond plan's own:
    ``(resident_rows, extra_rows)`` for :func:`hwave.solver.so_bond.
    plan_so_bond` (``device_resident_rows=`` and ``device_extra_rows=``).

    With ``G = 16 nmat nvol nd^2`` and ``C = 16 nmat nvol nd^4``:

    * resident: ``flex_arrays = 5 G`` (the Green function, the self-energy
      and their companions on the device), ``green_tails = 2 G``,
      ``eigenpairs = 2 * 16 nvol nd^2`` (the H0 eigenpairs) and
      ``device_bookkeeping`` (:func:`device_bookkeeping_bytes`);
    * extra: ``("transport", "transport", 4 G + 6 C)`` (the per-pair W block
      is one of the six ``C``) and ``dyson = 3 G`` in ``green_mu``,
      ``convergence`` and ``post_scf``.

    Every byte count is an ``int``."""
    nmat, nvol, nd, B = int(nmat), int(nvol), int(nd), int(B)
    G = _ENTRY * nmat * nvol * nd * nd
    C = _ENTRY * nmat * nvol * nd ** 4
    resident = (("flex_arrays", int(5 * G)), ("green_tails", int(2 * G)),
                ("eigenpairs", int(2 * _ENTRY * nvol * nd * nd)),
                ("device_bookkeeping", device_bookkeeping_bytes(B=B, nd=nd, layout=layout)))
    extra = (("transport", "transport", int(4 * G + 6 * C)),
             ("green_mu", "dyson", int(3 * G)), ("convergence", "dyson", int(3 * G)),
             ("post_scf", "dyson", int(3 * G)))
    return resident, extra


# ---------------------------------------------------------------------------
# One map of the spin-orbital bond FLEX
# ---------------------------------------------------------------------------

class SOBondFlexMap(NamedTuple):
    """The result of :func:`so_bond_flex_map`.

    Fields
    ------
    sigma_fluct : ndarray (1, nmat, nvol, nd, nd), complex128
        The fluctuation self-energy of the map.
    chi0_c0, chi_c0 : ndarray (nmat, nvol, nd**2, nd**2), complex128
        The channel-0 blocks of the bare bubble ``chibar_B`` and of its
        dressing ``chi_B`` on every bosonic slice (the caller's ``chi0_out``
        / ``chi_out`` when given).
    cond_min : float
        The smallest conditioning score of the dressing guard over the map;
        ``nan`` when the guard is off (``cond_tol = None``).
    sigma_min_sector, sigma_max_sector : str or None
        S_z-packed layout: the sectors of the smallest and largest singular
        value at the worst ``(l, q)`` of the map; ``None`` dense or without
        the guard.
    pole : tuple
        :func:`hwave.solver.so_bond.static_pole_indicator` of the ``nu =
        0`` slice of ``chibar_B``: ``(entry, per_sector, worst)``.

    Residency on a device map (``xp`` given): ``sigma_fluct`` is an array of
    the compute module ``xp``; ``chi0_c0`` and ``chi_c0`` are HOST arrays
    (the caller's buffers); ``pole`` is computed on the host; the floats
    are Python floats.
    """

    sigma_fluct: np.ndarray
    chi0_c0: np.ndarray
    chi_c0: np.ndarray
    cond_min: float
    sigma_min_sector: Optional[str]
    sigma_max_sector: Optional[str]
    pole: tuple


def _null_trace(name):
    return contextlib.nullcontext()


#: the diagnostic of an out-of-memory error while the device context moves
#: its arrays (the error is re-raised)
T_CONTEXT_OOM = ("spin-orbital bond device allocation failed in the \"device context\" phase "
                 "(Gamma_B and the tail; device pool used %.3f GiB): %s")


class SOBondDeviceContext:
    """Owner of the solve's IMMUTABLE device inputs of the spin-orbital bond
    FLEX: the vertex ``Gamma_B`` (dense array or ``so_bond.PackedArrays``)
    on the compute module ``xp`` (:attr:`gamma_b`), the host vertex it came
    from (:attr:`gamma_b_host`, for the static pole indicator, which runs on
    the host) and the bubble's tail ``green0_tail`` on ``xp`` (or ``None``).
    Each is moved once, at construction (the identity on numpy). An
    out-of-memory error of that move logs :data:`T_CONTEXT_OOM` and
    propagates.

    A context manager: :meth:`release` (on every exit of the ``with``
    block) drops the references and, on a device module, the cached device
    index arrays of that module (``so_bond.release_device_indices``): the
    context owns them for the solve, whichever helper filled the cache."""

    _NAMES = ("gamma_b", "gamma_b_host", "green0_tail")

    def __init__(self, xp, gamma_b, green0_tail=None):
        self.xp = xp
        self._released = True
        self._arrays = None
        host = so_bond.on_module(gamma_b, np)
        try:
            dev = so_bond.on_module(gamma_b, xp)
            tail = None if green0_tail is None else _bk.to_device(green0_tail, xp)
        except (MemoryError,) + tuple(_bk.oom_error_types()) as exc:
            logger.error(T_CONTEXT_OOM, _bk.device_pool_used_bytes() / 2.0 ** 30, exc)
            raise
        self._arrays = {"gamma_b": dev, "gamma_b_host": host, "green0_tail": tail}
        self._released = False

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.release()
        return False

    def __getattr__(self, name):
        if name in SOBondDeviceContext._NAMES:
            arrays = self.__dict__.get("_arrays")
            if self.__dict__.get("_released", True) or arrays is None:
                raise RuntimeError("SOBondDeviceContext: released")
            return arrays[name]
        raise AttributeError(name)

    def release(self):
        self._arrays = None
        self._released = True
        if self.xp is not np:
            so_bond.release_device_indices(self.xp)

    @property
    def released(self):
        return self._released


@dataclasses.dataclass
class SOBondMapDiagnostics:
    """What a device map reports beside :class:`SOBondFlexMap` (filled by
    :func:`so_bond_flex_map` when passed as ``diagnostics``; a host map
    leaves it unchanged).

    ``cond_bracket``: ``(low, up, index)`` when the guard minimum of the map
    is only bracketed by the conditioning interval (``index`` the
    flattened ``l * nvol + q`` of the bracketing block, or ``None``), else
    ``None``. ``guard_exact``: the mode the map ran with.
    ``guard_exact_blocks`` / ``guard_blocks``: the blocks decomposed
    exactly / guarded over the map."""
    cond_bracket: Optional[tuple] = None
    guard_exact: str = "always"
    guard_exact_blocks: int = 0
    guard_blocks: int = 0


def _shape_of(a):
    """The shape of a host or device array (``np.shape`` on the host)."""
    return tuple(a.shape) if so_bond._is_device(a) else tuple(np.shape(a))


def _dress_batch_step(store, gamma_b, gamma_b_host, *, plan, l0, l1, shape, cond_tol,
                      guard_exact, xp, l_static, guard_method="auto"):
    """The device batch operation of :func:`so_bond_flex_map` and
    :func:`so_bond_archive_pass`: ``(X, Y, diag, pole)``.

    * ``X``: the slices ``[l0, l1)`` of the slot ``chibar`` on the compute
      module ``xp`` (``flex_bond.freq_batch_on``: the slot's view on a
      store of that module, a staged copy from a host store);
    * ``pole``: when ``l0 <= l_static < l1``, the static pole indicator
      (``so_bond.static_pole_indicator``) of that slice, moved to the host,
      with the host vertex ``gamma_b_host``; else ``None``;
    * ``Y``: ``so_bond.so_bond_dress(X, gamma_b, ...)`` with
      ``guard_method``, ``guard_exact`` (on ``xp``);
    * ``diag``: its diagnostics (``cond_min``, the sectors) and its
      ``guard_exact_blocks`` / ``guard_blocks``. A ``GuardBracket`` index is
      returned flattened over the map's grid, ``l * nvol + q``, in both
      layouts."""
    dense = plan.layout == "dense"
    X = flex_bond.freq_batch_on(store, "chibar", l0, l1, xp)
    pole = None
    if l0 <= l_static < l1:
        i = l_static - l0
        static = X[i] if dense else so_bond.PackedArrays(X.sector_map,
                                                         tuple(b[i] for b in X.blocks))
        pole = so_bond.static_pole_indicator(so_bond.on_module(static, np), gamma_b_host, shape)
        del static
    diag, stats = {}, {"guard_exact_blocks": 0, "guard_blocks": 0}
    Y = so_bond.so_bond_dress(X, gamma_b, plan=plan, l0=l0, spatial_shape=shape,
                              cond_tol=cond_tol, diagnostics=diag, guard_method=guard_method,
                              guard_exact=guard_exact, stats=stats)
    c = diag.get("cond_min")
    if not dense and isinstance(c, bond_channels.GuardBracket):
        # the packed bracket index is batch-flattened; the dense one (from
        # dress_batch) is already l * nvol + q
        diag["cond_min"] = bond_channels.GuardBracket(
            low=c.low, up=c.up, index=l0 * plan.nvol + c.index, n_blocks=c.n_blocks)
    diag.update(stats)
    return X, Y, diag, pole


def _archive_put(store, l0, l1, Y):
    """``chibar[l0:l1] := Y`` on the store's array module: the store's
    ``put_freq_batch`` (a dense host store stages a device batch through
    its pinned buffer); a device S_z-packed batch into a host store goes
    sector by sector through the store's stager when it has one, else
    through ``so_bond.on_module``."""
    if isinstance(Y, so_bond.PackedArrays) and Y.xp is not np \
            and getattr(store, "xp", np) is np:
        stager = getattr(store, "stager", None)
        if stager is not None:
            st = stager(Y.xp)
            dst = store.get_freq_batch("chibar", l0, l1)
            for d, b in zip(dst.blocks, Y.blocks):
                st.copy_to_host(b, d)
            return
        Y = so_bond.on_module(Y, np)
    store.put_freq_batch("chibar", l0, l1, Y)


def _check_buffer(name, buf, shape):
    if buf is None:
        return np.empty(shape, dtype=np.complex128)
    if not (isinstance(buf, np.ndarray) and buf.dtype == np.complex128 and buf.shape == shape):
        raise ValueError("so_bond_flex_map: {} must be a complex128 array of shape {}, got {}"
                         .format(name, shape, so_bond._describe(buf)))
    return buf


def so_bond_flex_map(store, gamma_b, green_kw, green_scf, green0_tail, beta, geom, *,
                     plan, cond_tol, workers=1, trace=None, chi0_out=None, chi_out=None,
                     xp=None, gamma_b_host=None, guard_exact="always", diagnostics=None,
                     guard_method="auto"):
    """One map of the spin-orbital bond FLEX: the fluctuation self-energy of
    the Green function ``green_kw``.

    * bubble (phase ``bubble``): ``chibar_B`` of ``green_scf`` with its tail
      ``green0_tail`` on every bosonic slice into the store slot ``chibar``
      (:func:`hwave.solver.so_bond.so_bond_bubble`);
    * per frequency batch ``[l0, l1)`` of ``plan.nb`` slices (phase
      ``dressing``): the channel-0 block of ``chibar_B`` into ``chi0_c0``,
      the static pole indicator of the ``nu = 0`` slice (``l = nmat // 2``),
      the dressing ``chi_B = [1 + chibar_B Gamma_B]^{-1} chibar_B``
      (:func:`hwave.solver.so_bond.so_bond_dress` with ``cond_tol``) and its
      channel-0 block into ``chi_c0``; then (phase ``w_conversion``) ``W =
      P_B[Gamma_B (chi_B - chibar_B / 2) Gamma_B]``
      (:func:`hwave.solver.so_bond.so_bond_w_batch`) into the store slot
      ``W``, which may be an alias of ``chibar`` (the batch ``W`` is complete
      before it overwrites the batch of ``chibar`` it was built from);
    * transport (phase ``transport``):
      ``flex_bond.calc_self_energy_bond(store, green_kw, beta, geom,
      geom.spatial_shape, nd, workers)``.

    Parameters
    ----------
    store : the block store of ``plan`` (:func:`hwave.solver.so_bond.open_store`)
    gamma_b : the vertex ``Gamma_B`` in the plan's layout
        (:func:`hwave.solver.so_bond.so_bond_vertex`).
    green_kw, green_scf : ndarray (1, nmat, nvol, nd, nd)
        The Green function of the transport and the (tail-subtracted) one of
        the bubble; ``green0_tail`` the tail of ``green_scf`` (same shape) or
        ``None``.
    beta : float
    geom : hwave.solver.so_bond.BondSlotGeometry
        The slot geometry of the bond channels.
    plan : SOBondPlan
        A plan with the consumer ``flex_scf``.
    cond_tol : float or None
        The conditioning guard of the dressing (``None`` disables it).
    workers : int
        FFT workers of the transport (``flex_bond.calc_self_energy_bond``);
        the bubble (:func:`hwave.solver.so_bond.so_bond_bubble`) takes no
        workers argument and runs its FFTs on one worker.
    trace : callable, optional
        ``trace(phase)`` returns a context manager entered around each phase
        (e.g. a tracemalloc scope); ``None`` is a null context.
    chi0_out, chi_out : ndarray, optional
        Caller-owned complex128 ``(nmat, nvol, nd**2, nd**2)`` buffers,
        overwritten in place and returned as ``chi0_c0`` / ``chi_c0``;
        ``None`` allocates them. Host arrays also on a device map.
    xp : array module, optional
        ``None`` (the default): the host map above. Otherwise the compute
        module (CuPy) of a DEVICE map: ``gamma_b`` and ``green0_tail`` are
        on ``xp`` (:class:`SOBondDeviceContext`), so are ``green_kw`` and
        ``green_scf``; the store is a device store or a host store (its
        batches are staged to ``xp``). Per batch :func:`_dress_batch_step`
        (the batch on ``xp``, the static pole on the host with
        ``gamma_b_host``, the dressing with ``guard_method`` and
        ``guard_exact``), the channel-0 blocks copied to the host buffers,
        ``so_bond_w_batch`` on ``xp``; the transport on ``xp``.
    gamma_b_host : the host vertex (required with ``xp``).
    guard_exact : ``"always"`` or ``"decide"`` (device map only; see
        :func:`hwave.solver.so_bond.so_bond_dress`). When a batch is only
        bracketed, the map's ``cond_min`` is the exact minimum over the
        decomposed batches unless a bracket may lie below it: then it is
        ``nan``, the bracket is reported in ``diagnostics.cond_bracket``
        (``flex_bond._CondMin``) and the sectors are ``None``.
    diagnostics : :class:`SOBondMapDiagnostics`, optional
        Filled by a device map.
    guard_method : ``"auto"`` (the interval guard on the device) or
        ``"svd"`` (every guarded block gathered to the host: the run
        without device guard rows). Device map only.

    Residency of the results (device map): ``sigma_fluct`` on ``xp``;
    ``chi0_c0``, ``chi_c0`` on the host (the buffers); ``pole`` on the
    host; floats.

    Every module function is looked up at call time. Returns
    :class:`SOBondFlexMap`."""
    if not isinstance(plan, so_bond.SOBondPlan):
        raise ValueError("so_bond_flex_map: plan must be a SOBondPlan (plan_so_bond), got {}"
                         .format(type(plan).__name__))
    if xp is not None:
        return _device_map(store, gamma_b, green_kw, green_scf, green0_tail, beta, geom,
                           plan=plan, cond_tol=cond_tol, workers=workers, trace=trace,
                           chi0_out=chi0_out, chi_out=chi_out, xp=xp,
                           gamma_b_host=gamma_b_host, guard_exact=guard_exact,
                           diagnostics=diagnostics, guard_method=guard_method)
    if "flex_scf" not in plan.consumers:
        raise ValueError("so_bond_flex_map: the plan needs the consumer flex_scf (closed "
                         "consumers: {})".format(", ".join(plan.consumers)))
    nmat, nvol, nd, nb = plan.nmat, plan.nvol, plan.nd, plan.nb
    gshape = (1, nmat, nvol, nd, nd)
    for name, g in (("green_kw", green_kw), ("green_scf", green_scf),
                    ("green0_tail", green0_tail)):
        if g is None and name == "green0_tail":
            continue
        if tuple(np.shape(g)) != gshape:
            raise ValueError("so_bond_flex_map: {} must have shape {}, got {}".format(
                name, gshape, tuple(np.shape(g))))
    P = nd * nd
    cshape = (nmat, nvol, P, P)
    chi0_c0 = _check_buffer("chi0_out", chi0_out, cshape)
    chi_c0 = _check_buffer("chi_out", chi_out, cshape)
    if np.shares_memory(chi0_c0, chi_c0):
        raise ValueError("so_bond_flex_map: chi0_out and chi_out share memory")
    traced = _null_trace if trace is None else trace
    shape = tuple(geom.spatial_shape)
    dense = plan.layout == "dense"

    with traced("bubble"):
        so_bond.so_bond_bubble(green_scf, green0_tail, beta, geom, shape, plan=plan, freq="all",
                               sink=store)

    cond_min, s_min, s_max = math.inf, None, None
    pole = None
    l_static = nmat // 2
    for l0 in range(0, nmat, nb):
        l1 = min(l0 + nb, nmat)
        diag = {}
        with traced("dressing"):
            X = store.get_freq_batch("chibar", l0, l1)
            chi0_c0[l0:l1] = so_bond.channel0_block(X, nd=nd)
            if l0 <= l_static < l1:
                i = l_static - l0
                static = X[i] if dense else so_bond.PackedArrays(
                    X.sector_map, tuple(b[i] for b in X.blocks))
                pole = so_bond.static_pole_indicator(static, gamma_b, shape)
                del static
            Y = so_bond.so_bond_dress(X, gamma_b, plan=plan, l0=l0, spatial_shape=shape,
                                      cond_tol=cond_tol, diagnostics=diag)
            chi_c0[l0:l1] = so_bond.channel0_block(Y, nd=nd)
        with traced("w_conversion"):
            Wb = so_bond.so_bond_w_batch(X, Y, gamma_b, plan=plan)
            del Y
            store.put_freq_batch("W", l0, l1, Wb)
            del Wb, X
        c = diag.get("cond_min")
        if c is not None and c < cond_min:
            cond_min = float(c)
            s_min, s_max = diag.get("sigma_min_sector"), diag.get("sigma_max_sector")
    if cond_tol is None or not math.isfinite(cond_min):
        cond_min, s_min, s_max = float("nan"), None, None

    with traced("transport"):
        sigma = flex_bond.calc_self_energy_bond(store, green_kw, beta, geom, shape, nd, workers)
    return SOBondFlexMap(sigma, chi0_c0, chi_c0, cond_min, s_min, s_max, pole)


def _check_map_args(where, plan, greens, gamma_b_host, xp):
    if "flex_scf" not in plan.consumers:
        raise ValueError("{}: the plan needs the consumer flex_scf (closed consumers: {})"
                         .format(where, ", ".join(plan.consumers)))
    gshape = (1, plan.nmat, plan.nvol, plan.nd, plan.nd)
    for name, g in greens:
        if g is None and name == "green0_tail":
            continue
        if _shape_of(g) != gshape:
            raise ValueError("{}: {} must have shape {}, got {}".format(
                where, name, gshape, _shape_of(g)))
    if gamma_b_host is None:
        raise ValueError("{}: a device pass (xp = {}) needs gamma_b_host".format(
            where, so_bond._module_name(xp)))


def _device_map(store, gamma_b, green_kw, green_scf, green0_tail, beta, geom, *, plan,
                cond_tol, workers, trace, chi0_out, chi_out, xp, gamma_b_host, guard_exact,
                diagnostics, guard_method):
    """The device map of :func:`so_bond_flex_map` (``xp`` given)."""
    _check_map_args("so_bond_flex_map", plan, (("green_kw", green_kw),
                                               ("green_scf", green_scf),
                                               ("green0_tail", green0_tail)),
                    gamma_b_host, xp)
    nmat, nvol, nd, nb = plan.nmat, plan.nvol, plan.nd, plan.nb
    P = nd * nd
    cshape = (nmat, nvol, P, P)
    chi0_c0 = _check_buffer("chi0_out", chi0_out, cshape)
    chi_c0 = _check_buffer("chi_out", chi_out, cshape)
    if np.shares_memory(chi0_c0, chi_c0):
        raise ValueError("so_bond_flex_map: chi0_out and chi_out share memory")
    traced = _null_trace if trace is None else trace
    shape = tuple(geom.spatial_shape)

    with traced("bubble"):
        so_bond.so_bond_bubble(green_scf, green0_tail, beta, geom, shape, plan=plan, freq="all",
                               sink=store)

    cond = flex_bond._CondMin()
    best, s_min, s_max = math.inf, None, None
    n_exact = n_guarded = 0
    pole = None
    l_static = nmat // 2
    for l0 in range(0, nmat, nb):
        l1 = min(l0 + nb, nmat)
        with traced("dressing"):
            X, Y, diag, p = _dress_batch_step(store, gamma_b, gamma_b_host, plan=plan, l0=l0,
                                              l1=l1, shape=shape, cond_tol=cond_tol,
                                              guard_exact=guard_exact, xp=xp,
                                              l_static=l_static, guard_method=guard_method)
            if p is not None:
                pole = p
            chi0_c0[l0:l1] = _bk.to_host(so_bond.channel0_block(X, nd=nd))
            chi_c0[l0:l1] = _bk.to_host(so_bond.channel0_block(Y, nd=nd))
        with traced("w_conversion"):
            Wb = so_bond.so_bond_w_batch(X, Y, gamma_b, plan=plan)
            del Y
            store.put_freq_batch("W", l0, l1, Wb)
            del Wb, X
        c = diag.get("cond_min")
        cond.add(c)
        if c is not None and not isinstance(c, bond_channels.GuardBracket) and c < best:
            best = float(c)
            s_min, s_max = diag.get("sigma_min_sector"), diag.get("sigma_max_sector")
        n_exact += int(diag["guard_exact_blocks"])
        n_guarded += int(diag["guard_blocks"])
    cond_min, bracket = cond.result()
    if bracket is not None:
        s_min = s_max = None
    if cond_tol is None or not math.isfinite(cond_min):
        cond_min = float("nan")
        if bracket is None:
            s_min = s_max = None
    if diagnostics is not None:
        diagnostics.cond_bracket = bracket
        diagnostics.guard_exact = guard_exact
        diagnostics.guard_exact_blocks = n_exact
        diagnostics.guard_blocks = n_guarded

    with traced("transport"):
        sigma = flex_bond.calc_self_energy_bond(store, green_kw, beta, geom, shape, nd, workers,
                                                xp=xp)
    return SOBondFlexMap(sigma, chi0_c0, chi_c0, cond_min, s_min, s_max, pole)


# ---------------------------------------------------------------------------
# The susceptibility pass of the bond archive
# ---------------------------------------------------------------------------

class SOBondArchivePass(NamedTuple):
    """The result of :func:`so_bond_archive_pass`.

    Fields
    ------
    cond_min : float
        The smallest conditioning score of the dressing guard over the
        pass; ``nan`` when the guard is off (``cond_tol = None``).
    pole : tuple
        :func:`hwave.solver.so_bond.static_pole_indicator` of the ``nu =
        0`` slice of ``chibar_B`` of the final Green function: ``(entry,
        per_sector, worst)``.
    """

    cond_min: float
    pole: tuple


def so_bond_archive_pass(store, gamma_b, green_scf, green0_tail, beta, geom, *, plan, cond_tol,
                         trace=None, xp=None, gamma_b_host=None, guard_method="auto"):
    """The susceptibility ``chi_B`` of the final Green function, written over
    the store slot ``chibar`` (the bond archive's ``chi_w``).

    The kernels and arguments are those of :func:`so_bond_flex_map`, without
    the W conversion and the transport:

    * bubble (phase ``archive_bubble``): ``chibar_B`` of ``green_scf`` with
      its tail ``green0_tail`` on every bosonic slice into the slot
      ``chibar`` (:func:`hwave.solver.so_bond.so_bond_bubble`);
    * per frequency batch ``[l0, l1)`` of ``plan.nb`` slices (phase
      ``archive_dressing``): the static pole indicator of the ``nu = 0``
      slice (``l = nmat // 2``) before that batch is dressed, the dressing
      ``chi_B = [1 + chibar_B Gamma_B]^{-1} chibar_B``
      (:func:`hwave.solver.so_bond.so_bond_dress` with ``cond_tol``), and
      ``chi_B`` put over the batch of ``chibar`` once it is complete.

    Parameters
    ----------
    store : the block store of ``plan`` (:func:`hwave.solver.so_bond.open_store`)
    gamma_b : the vertex ``Gamma_B`` in the plan's layout.
    green_scf : ndarray (1, nmat, nvol, nd, nd)
        The final Green function with its tail subtracted (or the Green
        function itself without a tail); ``green0_tail`` its tail (same
        shape) or ``None``.
    beta : float
    geom : hwave.solver.so_bond.BondSlotGeometry
    plan : SOBondPlan
        A plan with the consumer ``flex_scf`` built with ``keep_chi = True``
        (its archive rows).
    cond_tol : float or None
        The conditioning guard of the dressing (``None`` disables it); a
        refusal (:class:`hwave.solver.bond_channels.BondConditioningError`)
        propagates.
    trace : callable, optional
        ``trace(phase)`` returns a context manager entered around each
        phase; ``None`` is a null context.
    xp : array module, optional
        ``None``: the host pass above. Otherwise a DEVICE pass on ``xp``
        (``gamma_b`` and ``green0_tail`` on ``xp``, ``gamma_b_host`` the host
        vertex, required): per batch :func:`_dress_batch_step` with
        ``guard_exact = "always"`` (every refusal rests on exact singular
        values) and :func:`_archive_put`; ``guard_method`` as in
        :func:`so_bond_flex_map`.

    Every module function is looked up at call time. Returns
    :class:`SOBondArchivePass`."""
    if not isinstance(plan, so_bond.SOBondPlan):
        raise ValueError("so_bond_archive_pass: plan must be a SOBondPlan (plan_so_bond), got {}"
                         .format(type(plan).__name__))
    if xp is not None:
        return _device_archive_pass(store, gamma_b, green_scf, green0_tail, beta, geom,
                                    plan=plan, cond_tol=cond_tol, trace=trace, xp=xp,
                                    gamma_b_host=gamma_b_host, guard_method=guard_method)
    if "flex_scf" not in plan.consumers:
        raise ValueError("so_bond_archive_pass: the plan needs the consumer flex_scf (closed "
                         "consumers: {})".format(", ".join(plan.consumers)))
    if not plan.keep_chi:
        raise ValueError("so_bond_archive_pass: the plan must be built with keep_chi = True "
                         "(plan_so_bond(..., keep_chi=True))")
    nmat, nvol, nd, nb = plan.nmat, plan.nvol, plan.nd, plan.nb
    gshape = (1, nmat, nvol, nd, nd)
    for name, g in (("green_scf", green_scf), ("green0_tail", green0_tail)):
        if g is None and name == "green0_tail":
            continue
        if tuple(np.shape(g)) != gshape:
            raise ValueError("so_bond_archive_pass: {} must have shape {}, got {}".format(
                name, gshape, tuple(np.shape(g))))
    traced = _null_trace if trace is None else trace
    shape = tuple(geom.spatial_shape)
    dense = plan.layout == "dense"

    with traced("archive_bubble"):
        so_bond.so_bond_bubble(green_scf, green0_tail, beta, geom, shape, plan=plan, freq="all",
                               sink=store)

    cond_min = math.inf
    pole = None
    l_static = nmat // 2
    for l0 in range(0, nmat, nb):
        l1 = min(l0 + nb, nmat)
        diag = {}
        with traced("archive_dressing"):
            X = store.get_freq_batch("chibar", l0, l1)
            if l0 <= l_static < l1:
                i = l_static - l0
                static = X[i] if dense else so_bond.PackedArrays(
                    X.sector_map, tuple(b[i] for b in X.blocks))
                pole = so_bond.static_pole_indicator(static, gamma_b, shape)
                del static
            Y = so_bond.so_bond_dress(X, gamma_b, plan=plan, l0=l0, spatial_shape=shape,
                                      cond_tol=cond_tol, diagnostics=diag)
            del X
            store.put_freq_batch("chibar", l0, l1, Y)
            del Y
        c = diag.get("cond_min")
        if c is not None and c < cond_min:
            cond_min = float(c)
    if cond_tol is None or not math.isfinite(cond_min):
        cond_min = float("nan")
    return SOBondArchivePass(cond_min, pole)


def _device_archive_pass(store, gamma_b, green_scf, green0_tail, beta, geom, *, plan, cond_tol,
                         trace, xp, gamma_b_host, guard_method):
    """The device pass of :func:`so_bond_archive_pass` (``xp`` given)."""
    _check_map_args("so_bond_archive_pass", plan, (("green_scf", green_scf),
                                                   ("green0_tail", green0_tail)),
                    gamma_b_host, xp)
    if not plan.keep_chi:
        raise ValueError("so_bond_archive_pass: the plan must be built with keep_chi = True "
                         "(plan_so_bond(..., keep_chi=True))")
    nmat, nb = plan.nmat, plan.nb
    traced = _null_trace if trace is None else trace
    shape = tuple(geom.spatial_shape)

    with traced("archive_bubble"):
        so_bond.so_bond_bubble(green_scf, green0_tail, beta, geom, shape, plan=plan, freq="all",
                               sink=store)

    cond_min = math.inf
    pole = None
    l_static = nmat // 2
    for l0 in range(0, nmat, nb):
        l1 = min(l0 + nb, nmat)
        with traced("archive_dressing"):
            X, Y, diag, p = _dress_batch_step(store, gamma_b, gamma_b_host, plan=plan, l0=l0,
                                              l1=l1, shape=shape, cond_tol=cond_tol,
                                              guard_exact="always", xp=xp, l_static=l_static,
                                              guard_method=guard_method)
            if p is not None:
                pole = p
            del X
            _archive_put(store, l0, l1, Y)
            del Y
        c = diag.get("cond_min")
        if c is not None and c < cond_min:
            cond_min = float(c)
    if cond_tol is None or not math.isfinite(cond_min):
        cond_min = float("nan")
    return SOBondArchivePass(cond_min, pole)


#: the precondition of the bond archive writer on a device run
T_PAYLOAD = ("internal: the bond archive payload must be host complex128 C-contiguous arrays "
             "({member}: {what})")


def _payload_problem(b):
    if so_bond._is_device(b) or not isinstance(b, np.ndarray):
        return "a {} array".format(type(b).__module__.split(".")[0]) \
            if so_bond._is_device(b) else "a {}".format(type(b).__name__)
    if b.dtype != np.complex128:
        return "dtype {}".format(b.dtype)
    if not b.flags.c_contiguous:
        return "not C-contiguous"
    return None


def host_archive_payload(chi_w, gamma_b_host, pole_members, *, store):
    """The :class:`~hwave.solver.so_bond_archive.SOBondArchivePayload` of a
    pass on either module, on the host.

    ``chi_w`` is the detached slot ``store.detach("chibar")`` (a dense array
    or ``so_bond.PackedArrays``) on the store's module. A device slot is
    copied to the host through the store's pinned stager (the dense
    ``store.stager(xp)``; packed: sector block by sector block), else
    ``backend.to_host``; only that slot crosses (``store.to_host()`` would
    also move a separate ``W`` slot). ``gamma_b_host`` is the host vertex
    and ``pole_members`` the pole group (host values). Before returning,
    every block of ``chi_w`` and ``gamma_b_host`` must be a numpy
    complex128 C-contiguous array; otherwise ``ValueError``
    (:data:`T_PAYLOAD`, naming the member and the problem)."""
    from . import so_bond_archive

    def host(b):
        if not so_bond._is_device(b):
            return b
        stager = getattr(store, "stager", None)
        if stager is not None:
            return stager(_bk.array_module_of(b)).to_host(b)
        return _bk.to_host(b)

    if isinstance(chi_w, so_bond.PackedArrays):
        chi_w = so_bond.PackedArrays(chi_w.sector_map, tuple(host(b) for b in chi_w.blocks))
    else:
        chi_w = host(chi_w)
    for name, arr in (("chi_w", chi_w), ("gamma_b", gamma_b_host)):
        if isinstance(arr, so_bond.PackedArrays):
            members = [("{}@{}".format(name, s), b)
                       for s, b in zip(so_bond.SECTOR_ORDER, arr.blocks)]
        else:
            members = [(name, arr)]
        for member, b in members:
            what = _payload_problem(b)
            if what is not None:
                raise ValueError(T_PAYLOAD.format(member=member, what=what))
    return so_bond_archive.SOBondArchivePayload(chi_w, gamma_b_host, pole_members)


# ---------------------------------------------------------------------------
# The admission of the spin-orbital bond FLEX
# ---------------------------------------------------------------------------

#: the settings named by the admission's texts
CAP_KEY = "[mode.param] longitudinal_bond_memory_cap_gb"
MAX_SHELLS_KEY = "[mode.param] longitudinal_bond_max_shells"
#: the frequency batches tried, largest first, when longitudinal_bond_freq_batch is unset
FREQ_BATCH_CANDIDATES = (16, 8, 4, 2, 1)
_B1_INFO = ("spin-orbital bond FLEX: no off-site row; the bond machinery runs with the "
            "on-site channel only (B = 1).")
_NB_INFO = ("spin-orbital bond FLEX: frequency batch nb = {nb} (the largest of 16, 8, 4, 2, "
            "1 not above Nmat that fits the cap)")
_REMEDY_AUTO = ("The frequency batch was selected automatically; the smallest batch (nb = 1) "
                "was tried.")
_REMEDY_SET = ("longitudinal_bond_freq_batch = {nb} is set; a smaller value, or removing it so "
               "that the run chooses, lowers the dressing rows.")
_REMEDY_SET_1 = "longitudinal_bond_freq_batch = 1 is set (the smallest batch)."


class SOBondFlexAdmission(NamedTuple):
    """The admission of a spin-orbital bond FLEX run
    (:func:`admit_so_bond_flex`), decided before any bond array exists.

    Fields
    ------
    topo, geom
        The bond topology (:func:`hwave.solver.so_bond.so_bond_topology`)
        and its slot geometry.
    layout, reason : str
        ``"dense"`` or ``"sz_packed"`` and the selection's reason line.
    sector_map
        The S_z sector map (packed layout; ``None`` dense).
    plan : SOBondPlan
        The admitting plan (consumer ``flex_scf``), the one memory authority
        of the run.
    caps : SOBondCaps
        The resolved host cap.
    bond_inputs : BondInputs
        The bond provenance of the topology.
    nb : int
        The frequency batch of the plan.
    sector_dyson : bool
        Whether the Dyson step inverts per S_z sector (the band and every
        interaction record conserve S_z).
    archive : so_bond_archive.ArchiveLayout or None
        The output layout of the bond archive when the run writes one
        (``longitudinal_bond_output_full = true`` and ``IterationMax >
        0``; the plan then carries the archive phases); ``None``
        otherwise."""
    topo: object
    geom: object
    layout: str
    reason: str
    sector_map: object
    plan: object
    caps: object
    bond_inputs: object
    nb: int
    sector_dyson: bool
    archive: object = None


def admit_so_bond_flex(*, compiled, transfer, extern, cell, shape, nmat, max_shells,
                       layout_request, cap_raw, freq_batch, depth, mixing, n_types, log,
                       output_full=False, output_layout=None, max_iter=1):
    """The :class:`SOBondFlexAdmission` of a spin-orbital bond FLEX run.

    ``compiled`` is the run's compiled interaction, ``transfer`` / ``extern``
    its pre-fold Transfer and Extern tables, ``cell`` the lattice vectors
    (rows; the Geometry ``rvec``), ``shape`` the k mesh, ``nmat`` the
    Matsubara count, ``max_shells`` the shell cutoff (``None``: every
    shell), ``layout_request`` the ``so_bond_layout`` value (``None``:
    ``"auto"``), ``cap_raw`` the raw memory cap in GiB (``None``: ``0.8 x``
    available, :func:`hwave.solver.so_bond.resolve_host_cap`),
    ``freq_batch`` the set frequency batch (``None``: the largest of
    :data:`FREQ_BATCH_CANDIDATES` not above ``nmat`` whose peak fits the
    cap), ``depth`` / ``mixing`` / ``n_types`` the SCF rows' parameters
    (:func:`flex_so_bond_rows`).

    ``output_full`` is ``longitudinal_bond_output_full``, ``output_layout``
    the ``longitudinal_bond_output_layout`` request (``None`` when unset)
    and ``max_iter`` the ``IterationMax`` of the run. With ``output_full``
    and ``max_iter > 0`` the run writes the bond archive: its output layout
    is chosen once the cap is resolved
    (:func:`hwave.solver.so_bond_archive.archive_layout`; an explicit
    ``"npz"`` above the small-array bound is refused here, before any bond
    array exists), and every plan is built with ``keep_chi = True`` and the
    archive rows (:func:`flex_so_bond_rows` ``archive=``); an over-cap
    refusal in an archive phase names the key that adds them. With
    ``output_full`` and ``max_iter = 0`` no archive is written (one INFO).

    Logs (on ``log``) the B = 1 notice, the layout's reason line, the cap,
    the auto-selected batch, the forced sidecar layout of the archive and
    the no-archive notice of ``max_iter = 0``. An over-cap run is refused
    with :func:`hwave.solver.so_bond.plan_so_bond`'s text, which names how
    the batch was chosen; no other exception of a candidate plan is
    caught."""
    nd = 2 * int(compiled.norb_phys)
    topo, bond_inputs, _ = so_bond.bond_run(compiled, cell, max_shells)
    shape = tuple(int(x) for x in shape)
    geom = so_bond.slot_geometry(topo, shape)
    B = int(geom.B)
    if B == 1:
        log.info(_B1_INFO)
    layout, reason = so_bond.select_layout(
        compiled, transfer, override="auto" if layout_request is None else layout_request)
    log.info(reason)
    sector_map = so_bond.sz_sector_map(geom, nd) if layout == "sz_packed" else None
    caps = so_bond.resolve_host_cap(cap_raw, key=CAP_KEY, log=log)
    nmat = int(nmat)
    nvol = int(np.prod(shape))
    arch = rows_archive = None
    if output_full and int(max_iter) > 0:
        from . import so_bond_archive
        arch = so_bond_archive.archive_layout(
            member_bytes=so_bond_archive.slot_member_bytes(nmat=nmat, nvol=nvol, B=B, nd=nd,
                                                           layout=layout),
            small_array_bytes=so_bond.small_array_bound(caps), request=output_layout)
        inline_max = so_bond_archive.inline_max_bytes(
            nmat=nmat, nvol=nvol, B=B, nd=nd, block_layout=layout, output_layout=arch.layout,
            n_transfer=len(transfer), n_extern=0 if extern is None else len(extern),
            n_rec=len(compiled.records),
            n_topology=int(np.asarray(compiled.declared_topology).reshape(-1, 3).shape[0]))
        rows_archive = (arch.layout, inline_max)
    elif output_full:
        from . import so_bond_archive
        log.info(so_bond_archive.T_NO_ARCHIVE_ITER0)
    resident, extra = flex_so_bond_rows(nmat=nmat, nvol=nvol, nd=nd, depth=depth,
                                        mixing=mixing, n_types=n_types, archive=rows_archive)
    common = dict(nmat=nmat, nvol=nvol, B=B, nd=nd, consumers=("flex_scf",), layout=layout,
                  layout_reason=reason, cap_key=CAP_KEY,
                  shell_rows=so_bond.shell_rows(compiled, topo, cell),
                  max_shells_key=MAX_SHELLS_KEY, resident_rows=resident, extra_rows=extra)
    if arch is not None:
        # the archive's final susceptibility pass dresses chibar in place
        # (keep_chi); its phases are named in an over-cap refusal
        common.update(keep_chi=True, archive_remedy=so_bond_archive.T_REMEDY_ARCHIVE)
    if freq_batch is None:
        candidates = [n for n in FREQ_BATCH_CANDIDATES if n <= nmat]
        nb = candidates[-1]
        unlimited = so_bond.SOBondCaps(None, None, None)
        for n in candidates:
            # the trial plans are not logged (their summary would name an
            # unlimited cap); the admitting plan below is
            trial = so_bond.plan_so_bond(caps=unlimited, nb=n, log_summary=False, **common)
            if caps.host_bytes is None or trial.peak_host <= caps.host_bytes:
                nb = n
                break
        note = _REMEDY_AUTO
    else:
        nb = int(freq_batch)
        note = _REMEDY_SET_1 if nb == 1 else _REMEDY_SET.format(nb=nb)
    plan = so_bond.plan_so_bond(caps=caps, nb=nb, remedy_note=note, **common)
    if freq_batch is None:
        log.info(_NB_INFO.format(nb=plan.nb))
    if arch is not None and arch.forced:
        log.info(so_bond_archive.T_FORCED.format(
            member=arch.member, size=so_bond_archive.format_bytes(arch.member_bytes),
            bound=so_bond_archive.format_bytes(arch.bound)))
    sector_dyson = bool(so_bond.input_conserves_sz(transfer, extern, compiled,
                                                   compiled.norb_phys).conserving)
    return SOBondFlexAdmission(topo, geom, layout, reason, sector_map, plan, caps, bond_inputs,
                               int(plan.nb), sector_dyson, arch)
