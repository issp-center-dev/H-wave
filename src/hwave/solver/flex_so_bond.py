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
           "SOBondMapDiagnostics", "so_bond_archive_pass", "host_archive_payload",
           "SOBondFlexSetup", "prepare_so_bond_flex", "SOBondBackendAdmission",
           "HOST_STORE_DEVICE_COMPUTE_AUTO", "admit_so_bond_flex_backend",
           "map_transfer_estimate", "archive_transfer_estimate", "device_need_after_oom",
           "readmit_host_store_after_oom", "log_transfer_volume"]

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
    context owns them for the solve, whichever helper filled the cache
    (the S_z-packed store's too: release the context after the store's last
    use, or the store transfers them again). After the release the three
    arrays are gone: reading one raises ``AttributeError`` (``hasattr`` is
    False)."""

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
        # after release the arrays are gone: AttributeError (so hasattr is
        # False), naming the release
        if name in SOBondDeviceContext._NAMES:
            arrays = self.__dict__.get("_arrays")
            if self.__dict__.get("_released", True) or arrays is None:
                raise AttributeError("SOBondDeviceContext: released ({!r} is no longer "
                                     "held)".format(name))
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
    """``chibar[l0:l1] := Y`` through the store's own ``put_freq_batch``
    in both layouts (its validation applies; a host store stages a device
    batch through its pinned buffer, the S_z-packed one sector block by
    sector block)."""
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
    # the host batch loop; _device_map runs the same loop on the device: a change here belongs
    # there too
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
        if so_bond._shape_of(g) != gshape:
            raise ValueError("{}: {} must have shape {}, got {}".format(
                where, name, gshape, so_bond._shape_of(g)))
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
    # the device batch loop; so_bond_flex_map runs the same loop on the host: a change here
    # belongs there too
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
    # the host batch loop; _device_archive_pass runs the same loop on the device: a change here
    # belongs there too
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
    # the device batch loop; so_bond_archive_pass runs the same loop on the host: a change here
    # belongs there too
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


class SOBondFlexSetup(NamedTuple):
    """What the admission of a spin-orbital bond FLEX run knows before any
    plan is built (:func:`prepare_so_bond_flex`): the bond topology and its
    slot geometry, the layout and its reason line, the S_z sector map
    (packed layout; ``None`` dense), the resolved host cap, the bond
    provenance, the sector-Dyson flag, the archive layout (or ``None``),
    the keyword arguments of :func:`hwave.solver.so_bond.plan_so_bond`
    shared by every plan of the run (``plan_args``: everything except
    ``caps``, ``nb``, the remedy note and the device arguments) and the set
    frequency batch (``None``: chosen by the admission)."""
    topo: object
    geom: object
    layout: str
    reason: str
    sector_map: object
    caps: object
    bond_inputs: object
    sector_dyson: bool
    archive: object
    plan_args: dict
    freq_batch: Optional[int] = None


def prepare_so_bond_flex(*, compiled, transfer, extern, cell, shape, nmat, max_shells,
                         layout_request, cap_raw, freq_batch, depth, mixing, n_types, log,
                         output_full=False, output_layout=None, max_iter=1):
    """The first stage of the admission of a spin-orbital bond FLEX run
    (the arguments are those of :func:`admit_so_bond_flex`): the topology,
    the slot geometry, the layout and its reason line, the sector map, the
    cap, the archive layout and the sector-Dyson flag, with their notices
    (the B = 1 notice, the layout's reason line, the cap, the no-archive
    notice of ``max_iter = 0``). No plan is built, so nothing is refused on
    the plan rows; an explicit ``"npz"`` archive above the small-array
    bound is refused here. Returns :class:`SOBondFlexSetup`."""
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
    sector_dyson = bool(so_bond.input_conserves_sz(transfer, extern, compiled,
                                                   compiled.norb_phys).conserving)
    return SOBondFlexSetup(topo, geom, layout, reason, sector_map, caps, bond_inputs,
                           sector_dyson, arch, common,
                           None if freq_batch is None else int(freq_batch))


def _batches(setup, freq_batch):
    """The frequency batches an admission tries, largest first, and the
    remedy note of its over-cap refusal."""
    if freq_batch is None:
        nmat = setup.plan_args["nmat"]
        return [n for n in FREQ_BATCH_CANDIDATES if n <= nmat], _REMEDY_AUTO
    nb = int(freq_batch)
    return [nb], (_REMEDY_SET_1 if nb == 1 else _REMEDY_SET.format(nb=nb))


def _host_admission(setup, freq_batch, log):
    """The host plan of today's admission (the arithmetic and the texts of
    :func:`admit_so_bond_flex`): the largest batch whose host peak fits
    (or the set one), the admitting plan, its notices."""
    common = setup.plan_args
    caps = setup.caps
    candidates, note = _batches(setup, freq_batch)
    if freq_batch is None:
        nb = candidates[-1]
        unlimited = so_bond.SOBondCaps(None, None, None)
        for n in candidates:
            # the trial plans are not logged (their summary would name an
            # unlimited cap); the admitting plan below is
            trial = so_bond.plan_so_bond(caps=unlimited, nb=n, log_summary=False, **common)
            if caps.host_bytes is None or trial.peak_host <= caps.host_bytes:
                nb = n
                break
    else:
        nb = candidates[0]
    plan = so_bond.plan_so_bond(caps=caps, nb=nb, remedy_note=note, **common)
    _log_plan_notices(setup, plan, freq_batch, log)
    return _admission(setup, plan)


def _log_plan_notices(setup, plan, freq_batch, log):
    if freq_batch is None:
        log.info(_NB_INFO.format(nb=plan.nb))
    arch = setup.archive
    if arch is not None and arch.forced:
        from . import so_bond_archive
        log.info(so_bond_archive.T_FORCED.format(
            member=arch.member, size=so_bond_archive.format_bytes(arch.member_bytes),
            bound=so_bond_archive.format_bytes(arch.bound)))


def _admission(setup, plan):
    return SOBondFlexAdmission(setup.topo, setup.geom, setup.layout, setup.reason,
                               setup.sector_map, plan, setup.caps, setup.bond_inputs,
                               int(plan.nb), setup.sector_dyson, setup.archive)


def admit_so_bond_flex(*, compiled, transfer, extern, cell, shape, nmat, max_shells,
                       layout_request, cap_raw, freq_batch, depth, mixing, n_types, log,
                       output_full=False, output_layout=None, max_iter=1):
    """The :class:`SOBondFlexAdmission` of a spin-orbital bond FLEX run
    that computes on the host: :func:`prepare_so_bond_flex`, then the host
    plan.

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
    setup = prepare_so_bond_flex(
        compiled=compiled, transfer=transfer, extern=extern, cell=cell, shape=shape,
        nmat=nmat, max_shells=max_shells, layout_request=layout_request, cap_raw=cap_raw,
        freq_batch=freq_batch, depth=depth, mixing=mixing, n_types=n_types, log=log,
        output_full=output_full, output_layout=output_layout, max_iter=max_iter)
    return _host_admission(setup, setup.freq_batch, log)


# ---------------------------------------------------------------------------
# The admission on the GPU backend
# ---------------------------------------------------------------------------

#: whether ``longitudinal_bond_store = "auto"`` takes the host store with
#: device compute when the device store does not fit (instead of computing
#: on the host); set from the wall-time benchmark of the three modes
#: (``benchmarks/bench_so_bond_flex_gpu.py`` on an A100-PCIE-40GB against
#: the host alone with 32 threads: the host store with device compute ran a
#: map 2 to 100 times faster in the four measured cases, dense and packed,
#: one orbital 8x8 Nmat 64 and two orbitals 16x16 Nmat 512; measured there
#: only)
HOST_STORE_DEVICE_COMPUTE_AUTO = True

#: the share of the device memory reading a plan may use
_DEVICE_SHARE = 0.9

T_PROVISIONAL = ("spin-orbital bond FLEX: gpu = true is set; the memory admission runs once the "
                 "backend is known")
T_DEVICE_TABLE = ("spin-orbital bond FLEX device plan (ESTIMATE): need {need:.4f} GiB in phase "
                  "{phase} against 0.9 * available {cap:.4f} GiB at frequency batch {nb}\n{table}")
T_STORE_DEVICE = ("longitudinal_bond_store = {req!r}: the spin-orbital bond store is kept in "
                  "DEVICE memory ({size:.4f} GiB, layout {layout}); frequency batch {nb}.")
T_STORE_HOST = ("longitudinal_bond_store = {req!r}: the spin-orbital bond store is kept in HOST "
                "memory ({size:.4f} GiB, layout {layout}): {reason}; the bubble, the dressing and "
                "the transport run on the device; frequency batch {nb}.")
T_HOST_ONLY = ("longitudinal_bond_store = {req!r}: the spin-orbital bond store does not fit on the "
               "device ({reason}); this run computes on the host (numpy); frequency batch {nb}.")
T_NO_READING = ("the GPU backend is active but the device memory could not be queried; the "
                "spin-orbital bond store stays in host memory and the device rows are not checked "
                "(frequency batch {nb}).")
T_STORE_DEVICE_NO_READING = (
    "[mode.param] longitudinal_bond_store = \"device\": the device memory could not be queried, "
    "so the device store cannot be admitted. Use \"auto\" or \"host\".")
T_STORE_DEVICE_NUMPY = (
    "[mode.param] longitudinal_bond_store = \"device\" needs the GPU backend (gpu = true with a "
    "usable CuPy / CUDA device); this run uses numpy. Use \"auto\" or \"host\".")
T_TRANSFER_VOLUME = ("spin-orbital bond FLEX host <-> device transfer (ESTIMATE): per SCF map "
                     "{h2d:.4f} GiB host-to-device, {d2h:.4f} GiB device-to-host")
T_TRANSFER_VOLUME_ARCHIVE = ("; the bond archive once: {ah2d:.4f} GiB host-to-device, "
                             "{ad2h:.4f} GiB device-to-host")
T_OOM_NO_FALLBACK = ("longitudinal_bond_store = \"auto\": allocating the spin-orbital bond store "
                     "on the device failed ({exc}) and the host store does not fit the device "
                     "either (need {need:.4f} GiB still to allocate on the device, the resident "
                     "rows not allocated yet and the largest phase with the 1.25 margin, against "
                     "0.9 * available {cap:.4f} GiB now); reduce longitudinal_bond_freq_batch, "
                     "Nmat or the k grid, or run with gpu = false.")
#: the refusal of host compute under gpu_required = true when the device
#: cannot hold the run; ``remedy`` is :data:`_REMEDY_REQUIRED_TRIED` when the
#: host store with device compute was tried, else :data:`_REMEDY_REQUIRED_HOST`
T_GPU_REQUIRED_HOST_ONLY = (
    "gpu_required = true: the spin-orbital bond FLEX does not fit the device "
    "(longitudinal_bond_store = {req!r}: {reason}): device need {need:.4f} GiB at frequency "
    "batch {nb} against 0.9 * available {cap:.4f} GiB, so it would compute on the host. {remedy}")
_REMEDY_REQUIRED_TRIED = ("Reduce longitudinal_bond_freq_batch, Nmat or the k grid, or set "
                          "gpu_required = false to allow the host run.")
_REMEDY_REQUIRED_HOST = ("Reduce longitudinal_bond_freq_batch or Nmat, set longitudinal_bond_store "
                         "= \"host\" (the bond store in host memory, the computation on the "
                         "device), or set gpu_required = false to allow the host run.")
#: the same refusal when the host rows of the device placements exceed the
#: host cap at every batch
T_GPU_REQUIRED_HOST_CAP = (
    "gpu_required = true: the host rows of the spin-orbital bond FLEX with the computation on "
    "the device exceed the host cap (longitudinal_bond_store = {req!r}: {reason}), so it would "
    "compute on the host. Raise [mode.param] longitudinal_bond_memory_cap_gb, or reduce the k "
    "grid or Nmat.")
#: the host-only WARNING of an explicit host store (the store is in host
#: memory already: the rest of the run does not fit the device)
T_HOST_ONLY_FLEX = ("longitudinal_bond_store = {req!r}: the spin-orbital bond FLEX does not fit "
                    "on the device ({reason}); this run computes on the host (numpy); frequency "
                    "batch {nb}.")
T_OOM_NO_READING = ("longitudinal_bond_store = \"auto\": the device memory could not be queried "
                    "after the device store failed to allocate; the host store is admitted "
                    "against the admission's reading alone (the current-memory check is "
                    "skipped).")
T_RUN = ("spin-orbital bond FLEX on the device: guard_method {method}, guard_exact {exact}, "
         "frequency batch {nb}, bond store in {store} memory")
T_OOM_FALLBACK = ("longitudinal_bond_store = \"auto\": allocating the spin-orbital bond store on "
                  "the device failed ({exc}); it is kept in HOST memory instead. Nothing was "
                  "computed yet, so the run is otherwise unchanged.")
#: the remedy note of a refused explicit device store
_REMEDY_DEVICE_STORE = "longitudinal_bond_store = \"device\" is set."
#: the reasons of the decision lines
_REASON_REQUESTED = "longitudinal_bond_store = \"host\" is set"
_REASON_OOM = "allocating the device store failed"
_REASON_NO_READING = "no device memory reading"
_READING_SOURCE = "memGetInfo+pool"


@dataclasses.dataclass(frozen=True)
class SOBondBackendAdmission:
    """The authoritative admission of a spin-orbital bond FLEX run once the
    backend is known (:func:`admit_so_bond_flex_backend`).

    Fields
    ------
    admission : SOBondFlexAdmission
        The admission (its ``plan`` is the plan of the chosen compute and
        placement, ``nb`` its batch).
    compute, placement : str
        ``"host"`` or ``"device"``: where the solve computes and where the
        bond store lives (``placement = "device"`` needs ``compute =
        "device"``).
    nb_host : int
        The batch the host cap alone admits for the chosen placement (the
        cap of the batch search).
    device_need, device_cap : float or None
        The device peak of the plan (``None`` under host compute) and ``0.9
        x`` the device reading (bytes; also kept when the CuPy admission
        chose host compute; ``None`` on the numpy backend and without a
        reading).
    store_reason : str
        Why the store lives where it does.
    device_available_snapshot : int or None
        The device reading the admission was made against (bytes), taken
        before any array of the solve moved to the device.
    device_reading_source : str
        ``"memGetInfo+pool"`` or ``"none"``.
    map_transfer, archive_transfer : tuple
        :func:`map_transfer_estimate` (per SCF map) and
        :func:`archive_transfer_estimate` (once), ``(h2d, d2h)`` bytes;
        ``(0, 0)`` under host compute.
    device_guard : bool
        Whether the dressing guard runs on the device (``False``: the exact
        gather of every guarded block runs on the host, the map's
        ``guard_method = "svd"``)."""
    admission: object
    compute: str
    placement: str
    nb_host: int
    device_need: Optional[float]
    device_cap: Optional[float]
    store_reason: str
    device_available_snapshot: Optional[int]
    device_reading_source: str
    map_transfer: tuple
    archive_transfer: tuple
    device_guard: bool = True


def _slot_entries(plan):
    return so_bond._layout_entries(plan.layout, plan.B, plan.nd)


def map_transfer_estimate(plan, *, placement):
    """The host <-> device traffic of ONE SCF map of a device solve, bytes
    of arrays with more than one dimension: ``(h2d, d2h)``.

    With ``S`` the entries of one code-slot matrix, ``P = nd**2``, ``G = 16
    nmat nvol nd**2`` and the slot ``U = 16 nmat nvol S``: a device store
    ``h2d = 0``, ``d2h = 2 * 16 nmat nvol P**2 + 16 nvol S + U + 5 G`` (the
    channel-0 blocks of chibar_B and chi_B; the static slice of the pole
    indicator; the exact blocks the guard gathers, at most every block; the
    self-energy, the density's copy of the Green function, the two residual
    copies and the streamed digest). A host store adds ``2 U`` each way
    (in: the dressing batches and the W sector pieces of the transport;
    out: the bubble's sector pieces and the W batches). The S_z-packed
    layout adds ``P**2`` bytes host-to-device: the store's off-sector mask
    (a ``P x P`` bool array, moved once, in the first map; found by the
    transfer budget test)."""
    if placement not in so_bond.PLACEMENTS:
        raise ValueError("map_transfer_estimate: placement must be 'host' or 'device', got {!r}"
                         .format(placement))
    nmat, nvol, nd = plan.nmat, plan.nvol, plan.nd
    P = nd * nd
    G = _ENTRY * nmat * nvol * nd * nd
    U = _ENTRY * nmat * nvol * _slot_entries(plan)
    h2d = 0
    d2h = 2 * _ENTRY * nmat * nvol * P * P + _ENTRY * nvol * _slot_entries(plan) + U + 5 * G
    if placement == "host":
        h2d += 2 * U
        d2h += 2 * U
    if plan.layout == "sz_packed":
        h2d += P * P
    return int(h2d), int(d2h)


def archive_transfer_estimate(plan, *, placement):
    """The host <-> device traffic of the one-off bond archive work (the
    final susceptibility pass and the host copy of its slot), bytes of
    arrays with more than one dimension: ``(h2d, d2h)``; ``(0, 0)`` for a
    plan without the archive (``keep_chi`` false). With ``S`` and ``U`` as
    in :func:`map_transfer_estimate`: a device store ``h2d = 0``, ``d2h =
    16 nvol S + 2 U`` (the static slice, the exact gathers, the host copy
    of the slot); a host store ``h2d = U`` (the dressing batches), ``d2h =
    16 nvol S + 3 U`` (the static slice, the exact gathers, the bubble's
    sector pieces, the dressed batches written back)."""
    if placement not in so_bond.PLACEMENTS:
        raise ValueError("archive_transfer_estimate: placement must be 'host' or 'device', "
                         "got {!r}".format(placement))
    if not plan.keep_chi:
        return 0, 0
    H = _ENTRY * plan.nvol * _slot_entries(plan)
    U = _ENTRY * plan.nmat * plan.nvol * _slot_entries(plan)
    if placement == "device":
        return 0, int(H + 2 * U)
    return int(U), int(H + 3 * U)


def _device_plan(setup, *, placement, nb, caps, device_guard, remedy_note=None,
                 log_summary=True):
    a = setup.plan_args
    dres, dext = flex_so_bond_device_rows(nmat=a["nmat"], nvol=a["nvol"], nd=a["nd"], B=a["B"],
                                          layout=a["layout"])
    return so_bond.plan_so_bond(caps=caps, nb=nb, remedy_note=remedy_note,
                                log_summary=log_summary, compute="device",
                                placement_request=placement, device_resident_rows=dres,
                                device_extra_rows=dext, device_guard=bool(device_guard), **a)


class _Search(NamedTuple):
    nb_cap: Optional[int]       # the largest batch whose host peak fits
    nb: Optional[int]           # the largest batch whose host and device peaks fit
    last: object                # the last trial plan (the smallest batch tried)
    host_fits_smallest: bool
    host_cap: Optional[float]


def _search(setup, *, placement, freq_batch, dcap, device_guard):
    """The batch search of one placement: trial plans (unlimited caps,
    quiet) from the largest batch down."""
    candidates, _ = _batches(setup, freq_batch)
    unlimited = so_bond.SOBondCaps(None, None, None)
    host = setup.caps.host_bytes
    nb_cap = chosen = None
    trial = None
    for n in candidates:
        trial = _device_plan(setup, placement=placement, nb=n, caps=unlimited,
                             device_guard=device_guard, log_summary=False)
        if host is not None and trial.peak_host > host:
            continue
        if nb_cap is None:
            nb_cap = trial.nb
        if dcap is None or trial.peak_device <= dcap:
            chosen = trial.nb
            break
    host_fits_smallest = host is None or trial.peak_host <= host
    return _Search(nb_cap, chosen, trial, host_fits_smallest, host)


def _why_not(search, dcap, floor=None):
    """Why a candidate placement was not taken (the reason of the decision
    lines)."""
    t = search.last
    if search.nb_cap is None:
        return ("its host rows need {:.4f} GiB in phase {} above the host cap {:.4f} GiB at "
                "frequency batch {}".format(t.peak_host / so_bond._GIB, t.peak_phase,
                                            search.host_cap / so_bond._GIB, t.nb))
    if search.nb is None:
        return ("need {:.4f} GiB in phase {} against 0.9 * available {:.4f} GiB at frequency "
                "batch {}".format(t.peak_device / so_bond._GIB, t.peak_device_phase,
                                  dcap / so_bond._GIB, t.nb))
    return ("it fits at frequency batch {} only, below the floor {} of the batch {} the host "
            "cap admits".format(search.nb, floor, search.nb_cap))


def _refuse(setup, *, placement, freq_batch, caps, device_guard, note):
    """Raise the refusal of the smallest batch (the host text when its host
    rows exceed the host cap, else the device text)."""
    candidates, _ = _batches(setup, freq_batch)
    _device_plan(setup, placement=placement, nb=candidates[-1], caps=caps,
                 device_guard=device_guard, remedy_note=note, log_summary=False)
    raise RuntimeError("internal error: the {} store plan at frequency batch {} fits but the "
                       "batch search refused it".format(placement, candidates[-1]))


def _store_bytes(plan):
    return float(_ENTRY * plan.nmat * plan.nvol * _slot_entries(plan) * len(plan.slots))


def _backend(setup, plan, *, placement, nb_host, dcap, reason, snapshot, source, device_guard):
    return SOBondBackendAdmission(
        admission=_admission(setup, plan), compute="device", placement=placement,
        nb_host=int(nb_host), device_need=float(plan.peak_device), device_cap=dcap,
        store_reason=reason, device_available_snapshot=snapshot, device_reading_source=source,
        map_transfer=map_transfer_estimate(plan, placement=placement),
        archive_transfer=archive_transfer_estimate(plan, placement=placement),
        device_guard=bool(device_guard))


def _log_device(setup, backend, freq_batch, req, log):
    """The decision lines of a device-compute admission."""
    plan = backend.admission.plan
    gib = so_bond._GIB
    _log_plan_notices(setup, plan, freq_batch, log)
    if backend.device_cap is not None:
        log.info(T_DEVICE_TABLE.format(need=backend.device_need / gib,
                                       phase=plan.peak_device_phase,
                                       cap=backend.device_cap / gib, nb=plan.nb,
                                       table=so_bond._row_table(plan.device_rows)))
    if backend.placement == "device":
        log.info(T_STORE_DEVICE.format(req=req, size=_store_bytes(plan) / gib,
                                       layout=plan.layout, nb=plan.nb))
    elif backend.device_cap is None:
        log.warning(T_NO_READING.format(nb=plan.nb))
    else:
        log.info(T_STORE_HOST.format(req=req, size=_store_bytes(plan) / gib,
                                     layout=plan.layout, reason=backend.store_reason,
                                     nb=plan.nb))
    log_transfer_volume(backend, log)


def log_transfer_volume(backend, log):
    """The INFO line :data:`T_TRANSFER_VOLUME` of a device-compute
    admission (with the archive's figures when the run writes one)."""
    gib = so_bond._GIB
    text = T_TRANSFER_VOLUME.format(h2d=backend.map_transfer[0] / gib,
                                    d2h=backend.map_transfer[1] / gib)
    if backend.admission.archive is not None:
        text += T_TRANSFER_VOLUME_ARCHIVE.format(ah2d=backend.archive_transfer[0] / gib,
                                                 ad2h=backend.archive_transfer[1] / gib)
    log.info(text)


def admit_so_bond_flex_backend(setup, *, compute, device_available, store_request, freq_batch,
                               device_guard=True, log, gpu_required=False,
                               _request_label=None, _host_reason=None, _no_host_only=False):
    """The ONE authoritative admission of a spin-orbital bond FLEX run, made
    once the backend is known and before any array of the solve moves to
    the device. Returns :class:`SOBondBackendAdmission`.

    * ``compute = "host"`` (the numpy backend): today's host admission
      (:func:`admit_so_bond_flex`'s plan, texts and batch rule).
    * ``compute = "device"`` (the CuPy backend; ``device_available`` the
      device reading in bytes, ``None`` when it could not be taken). Each
      candidate is a plan of :func:`hwave.solver.so_bond.plan_so_bond` with
      ``compute = "device"`` and the rows of :func:`flex_so_bond_device_rows`;
      it is taken at the largest batch (of :data:`FREQ_BATCH_CANDIDATES`
      not above Nmat, or the set ``freq_batch``) whose host peak fits the
      host cap AND whose device peak fits ``0.9 x device_available``. In
      order:

      1. ``store_request`` ``"auto"`` or ``"device"``: the DEVICE store;
         ``"auto"`` takes it only when its batch is not below
         ``min(nb_cap, ceil(4096 / nvol))`` (``nb_cap`` the largest batch
         its host peak admits);
      2. ``store_request = "host"``, or ``"auto"`` with
         :data:`HOST_STORE_DEVICE_COMPUTE_AUTO`: the HOST store with device
         compute;
      3. otherwise (``"auto"`` or ``"host"``): the host admission (the run
         computes on the host, WARNING :data:`T_HOST_ONLY`, or
         :data:`T_HOST_ONLY_FLEX` for ``"host"``); with ``gpu_required``
         this is refused instead: :data:`T_GPU_REQUIRED_HOST_ONLY` (the
         device need, the device cap and the remedies; the host store is
         suggested only when it was not tried), or
         :data:`T_GPU_REQUIRED_HOST_CAP` when the host rows exceed the host
         cap at every batch.

      ``"device"`` when (1) fails is refused with the plan's text at the
      smallest batch: the host over-cap text when its host rows exceed the
      host cap, else ``so_bond.DEVICE_OVER_TEXT`` with the note
      ``longitudinal_bond_store = "device" is set.``. Without a reading
      ``"device"`` is refused (:data:`T_STORE_DEVICE_NO_READING`); otherwise
      the host store is taken with the device rows unchecked
      (:data:`T_NO_READING`).

    ``device_guard`` is ``plan_so_bond``'s (``False``: the exact gather of
    the guard runs on the host; the map then runs with ``guard_method =
    "svd"``). Logs the plan's notices, the device table, the store decision
    and the transfer volume (:data:`T_TRANSFER_VOLUME`)."""
    if compute not in so_bond.COMPUTES:
        raise ValueError("admit_so_bond_flex_backend: compute must be 'host' or 'device', got "
                         "{!r}".format(compute))
    if store_request not in ("auto", "host", "device"):
        raise ValueError("admit_so_bond_flex_backend: store_request must be 'auto', 'host' or "
                         "'device', got {!r}".format(store_request))
    if compute == "host":
        adm = _host_admission(setup, freq_batch, log)
        return SOBondBackendAdmission(
            admission=adm, compute="host", placement="host", nb_host=int(adm.nb),
            device_need=None, device_cap=None, store_reason="host compute",
            device_available_snapshot=None, device_reading_source="none",
            map_transfer=(0, 0), archive_transfer=(0, 0), device_guard=bool(device_guard))
    req = store_request if _request_label is None else _request_label
    caps0 = setup.caps
    if device_available is None:
        if store_request == "device":
            raise ValueError(T_STORE_DEVICE_NO_READING)
        found = _search(setup, placement="host", freq_batch=freq_batch, dcap=None,
                        device_guard=device_guard)
        _, note = _batches(setup, freq_batch)
        if found.nb is None:
            _refuse(setup, placement="host", freq_batch=freq_batch, caps=caps0,
                    device_guard=device_guard, note=note)
        plan = _device_plan(setup, placement="host", nb=found.nb, caps=caps0,
                            device_guard=device_guard, remedy_note=note)
        backend = _backend(setup, plan, placement="host", nb_host=found.nb_cap, dcap=None,
                           reason=_REASON_NO_READING, snapshot=None, source="none",
                           device_guard=device_guard)
        _log_device(setup, backend, freq_batch, req, log)
        return backend
    snapshot = int(device_available)
    dcap = _DEVICE_SHARE * snapshot
    caps = so_bond.SOBondCaps(caps0.host_bytes, caps0.host_raw, dcap)
    _, note = _batches(setup, freq_batch)
    why = None
    if store_request in ("auto", "device"):
        found = _search(setup, placement="device", freq_batch=freq_batch, dcap=dcap,
                        device_guard=device_guard)
        floor = None
        ok = found.nb is not None
        if ok and store_request == "auto":
            # the smallest number of (frequency, k) blocks per batch "auto"
            # accepts for a device store: the floor of the non-spin-orbital
            # path (read at call time)
            floor = min(found.nb_cap, math.ceil(flex_bond.DEVICE_STORE_MIN_BLOCKS
                                                / setup.plan_args["nvol"]))
            ok = found.nb >= floor
        if ok:
            plan = _device_plan(setup, placement="device", nb=found.nb, caps=caps,
                                device_guard=device_guard, remedy_note=note)
            backend = _backend(setup, plan, placement="device", nb_host=found.nb_cap, dcap=dcap,
                               reason="the device store fits", snapshot=snapshot,
                               source=_READING_SOURCE, device_guard=device_guard)
            _log_device(setup, backend, freq_batch, req, log)
            return backend
        if store_request == "device":
            _refuse(setup, placement="device", freq_batch=freq_batch, caps=caps,
                    device_guard=device_guard,
                    note=_REMEDY_DEVICE_STORE if found.host_fits_smallest else note)
        why = _why_not(found, dcap, floor)
    if store_request == "host" or HOST_STORE_DEVICE_COMPUTE_AUTO:
        found = _search(setup, placement="host", freq_batch=freq_batch, dcap=dcap,
                        device_guard=device_guard)
        if found.nb is not None:
            plan = _device_plan(setup, placement="host", nb=found.nb, caps=caps,
                                device_guard=device_guard, remedy_note=note)
            reason = (_host_reason if _host_reason is not None else
                      _REASON_REQUESTED if store_request == "host" else
                      "the device store does not fit ({})".format(why))
            backend = _backend(setup, plan, placement="host", nb_host=found.nb_cap, dcap=dcap,
                               reason=reason, snapshot=snapshot, source=_READING_SOURCE,
                               device_guard=device_guard)
            _log_device(setup, backend, freq_batch, req, log)
            return backend
        if _no_host_only:
            # the re-admission after an out-of-memory failure: the solve is
            # already on the device, so the plan's own refusal
            _refuse(setup, placement="host", freq_batch=freq_batch, caps=caps,
                    device_guard=device_guard, note=note)
        host_why = _why_not(found, dcap)
        why = host_why if why is None else (
            why + "; the host store with device compute does not fit either ({})".format(
                host_why))
    # the run would compute on the host
    host_tried = store_request == "host" or HOST_STORE_DEVICE_COMPUTE_AUTO
    if gpu_required:
        last = found.last
        if found.nb_cap is None:
            raise ValueError(T_GPU_REQUIRED_HOST_CAP.format(req=req, reason=why))
        raise ValueError(T_GPU_REQUIRED_HOST_ONLY.format(
            req=req, reason=why, need=last.peak_device / so_bond._GIB, nb=last.nb,
            cap=dcap / so_bond._GIB,
            remedy=_REMEDY_REQUIRED_TRIED if host_tried else _REMEDY_REQUIRED_HOST))
    adm = _host_admission(setup, freq_batch, log)
    text = T_HOST_ONLY_FLEX if store_request == "host" else T_HOST_ONLY
    log.warning(text.format(req=req, reason=why, nb=adm.nb))
    return SOBondBackendAdmission(
        admission=adm, compute="host", placement="host", nb_host=int(adm.nb), device_need=None,
        device_cap=dcap, store_reason=why, device_available_snapshot=snapshot,
        device_reading_source=_READING_SOURCE, map_transfer=(0, 0), archive_transfer=(0, 0),
        device_guard=bool(device_guard))


#: the resident device rows NOT yet allocated when the device store fails
#: to allocate: Gamma_B (moved by the device context, after the store), the
#: cuFFT plan work areas (made by the first bubble) and the device index
#: arrays (built with the store and the context; the rest of
#: device_bookkeeping, HEADER_ALLOWANCE, covers the headers of arrays that
#: mostly exist already). The other resident rows (the H0 eigenpairs, the
#: FLEX arrays and their tails) are allocated before the store
_NOT_YET_ALLOCATED = ("gamma_b", "fft_plan_cache")


def device_need_after_oom(plan):
    """What ``plan`` (a host-store plan with device compute) still needs on
    the device when its device store failed to allocate (bytes): ``1.25 x``
    (the resident device rows not allocated yet -- ``gamma_b``,
    ``fft_plan_cache`` and the index-array part of ``device_bookkeeping``
    (``device_bookkeeping - HEADER_ALLOWANCE``) -- plus the largest
    non-resident device phase total). The resident rows already allocated
    (``eigenpairs``, ``flex_arrays``, ``green_tails`` and the header
    allowance) are inside the current device usage and are not charged
    again."""
    pending = sum(b for ph, nm, b in plan.device_rows
                  if ph == "resident" and nm in _NOT_YET_ALLOCATED)
    pending += sum(max(0, b - HEADER_ALLOWANCE) for ph, nm, b in plan.device_rows
                   if ph == "resident" and nm == "device_bookkeeping")
    phases = {ph for ph, _, _ in plan.device_rows if ph != "resident"}
    phase = max((sum(b for ph, _, b in plan.device_rows if ph == p) for p in phases),
                default=0)
    return 1.25 * (pending + phase)


def readmit_host_store_after_oom(backend_adm, setup, *, log, exc=None):
    """The one re-admission of a run: allocating the device store failed
    (``exc``) under ``longitudinal_bond_store = "auto"``. The host-store
    plan with device compute is rebuilt against the SAME device reading
    (``backend_adm.device_available_snapshot``, taken before any array of
    the solve moved; the batch is searched again, and a refusal is the
    plan's text, never host-only compute), then the device must have room
    now for what that plan still needs (:func:`device_need_after_oom`
    against ``0.9 x backend.device_available_bytes()`` now: the resident
    arrays already allocated are inside the current usage and are not
    charged twice, those not allocated yet are); otherwise ``ValueError``
    (:data:`T_OOM_NO_FALLBACK`). When the device cannot be queried now the
    check is skipped with a WARNING (:data:`T_OOM_NO_READING`). Logs the
    plan's lines again. Returns the new :class:`SOBondBackendAdmission`."""
    new = admit_so_bond_flex_backend(
        setup, compute="device", device_available=backend_adm.device_available_snapshot,
        store_request="host", freq_batch=setup.freq_batch, device_guard=backend_adm.device_guard,
        log=log, _request_label="auto", _host_reason=_REASON_OOM, _no_host_only=True)
    need = device_need_after_oom(new.admission.plan)
    now = _bk.device_available_bytes()
    if now is None:
        log.warning(T_OOM_NO_READING)
    elif need > _DEVICE_SHARE * now:
        raise ValueError(T_OOM_NO_FALLBACK.format(exc=exc, need=need / so_bond._GIB,
                                                  cap=_DEVICE_SHARE * now / so_bond._GIB))
    return new
