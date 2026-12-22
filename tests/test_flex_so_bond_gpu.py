"""The spin-orbital bond FLEX on a real CUDA device: the device map and the
FLEX entry against the host, and the device memory of the map against the
plan's device rows.

The real-device classes skip without a usable CUDA device and FAIL under
``HWAVE_REQUIRE_GPU=1`` (:mod:`tests.gpu_requirement`). Set
``HWAVE_GPU_EQUIV_REPORT=1`` to print the measured maxima, the condition
numbers and the memory ratios. Each real-device class has a CPU dry run on
the accounting fake of ``tests/fake_device.py`` (``...DryRun``): the same
code paths and comparisons, so that a defect of the test itself shows on
CPU; only the measurements of the real memory pool are left to the device.

Tolerances. The device computes with cuBLAS / cuSOLVER / cuFFT, the host
with its LAPACK and pocketfft, so the two agree to round-off amplified by
the dressing solve ``chi_B = [1 + chibar_B Gamma_B]^{-1} chibar_B``. The
amplification is bounded by :func:`kappa_dressing`, the largest 2-norm
condition number of the dressing matrices of the host inputs:

* map level (``TestMapEquivalence``, the same inputs on both modules):
  ``sigma_fluct``, ``chi0_c0``, ``chi_c0`` and ``cond_min`` within
  :data:`ARRAY_TOL` (max-norm relative) on fixtures whose ``kappa <=``
  :data:`KAPPA_MAX` (asserted on the host inputs);
* entry level (``TestEntryEquivalence``, fixed chemical potential): the
  first map's ``Sigma_HF``, ``Sigma_fluct``, ``chi0q`` and ``chiq`` within
  ``ENTRY_TOL * kappa``, ``kappa`` that of the host's first map; the
  converged solutions within ``max(10 * 10**-EPS, 1e-8)``.

Device memory (``TestDeviceMemory``). One map of each case runs as a
warm-up; its result is released and :meth:`PoolSampler.settle` asserts
that the default memory pool then holds exactly the declared resident
arrays (the vertex, the Green functions and the tail, the device store, the
cached device index arrays) and the cuFFT plan cache. The measured map
runs with the sampler as its phase tracer (the ``trace`` argument the FLEX
solve feeds with its ``_phase_tracer``): every phase starts from a pool
without cached blocks, and the pool's total at the end of the phase is the
phase's high-water. A CuPy memory hook follows the bytes in use through
the phase (every pool ``malloc`` and ``free``), so the largest LIVE growth
is read too. The checks, per traced phase ``ph``:

* the high-water within ``plan.phase_total_device(ph)``;
* the live growth over the phase (the largest bytes in use minus those at
  its start) within the device rows of ``ph`` alone: the rows describe the
  arrays alive at once;
* the pool growth (the pool's total at the end minus its total at the
  start: the live arrays plus the blocks the pool could not reuse, its
  fragmentation) within :data:`PLAN_MARGIN` times those rows, the margin
  of the plan's device peak;
* the resident bytes after the warm-up within the resident device rows,
  and the plan cache within the row ``fft_plan_cache``.

The map-level solve allocates fewer resident arrays than the FLEX solve
(``flex_arrays``, ``green_tails`` and ``eigenpairs`` are rows of the
solve, not of the map), so the first check alone leaves that difference as
slack; the second is the per-phase statement. Limitation: ``total_bytes()``
covers the default pool only -- not the CUDA context, the cuBLAS /
cuSOLVER handle workspaces allocated outside the pool, or the pinned pool.
The driver's free memory before and after the measured map is printed as a
diagnostic, not asserted.

``TestBenchmarkScript`` runs ``benchmarks/bench_so_bond_flex_gpu.py`` on
CPU (the host mode, and the device modes on the fake).

Tests must run from the repository root.
"""
import contextlib
import dataclasses
import functools
import gc
import math
import os
import types
import unittest
from unittest import mock

import numpy as np

from hwave.solver import bond_channels, flex_so_bond, so_bond
from hwave.solver.so_bond import (PackedArrays, plan_so_bond, select_layout, slot_geometry,
                                  so_bond_topology, so_bond_vertex, sz_sector_map)
from hwave.solver.so_records import compile_interaction
from tests import fake_device
from tests import so_bond_entry_fixtures as F
from tests import so_bond_flex_fixtures as X
from tests.gpu_requirement import skip_unless_gpu
from tests.so_bond_fixtures import NOCAP, c1a_green, canonical_green
from tests.so_bond_oracles import CELL, FIXTURE_II, FIXTURE_SZ_GRID

#: map level: max-norm relative agreement of the device and host maps
ARRAY_TOL = 1e-12
#: the largest dressing condition number of a map-level fixture
KAPPA_MAX = 1e2
#: entry level: the first map agrees within ENTRY_TOL * kappa
ENTRY_TOL = 1e-10
#: the allocation granularity of CuPy's default memory pool
POOL_ROUND = 512
COND_TOL = bond_channels._BOND_COND_FLOOR
#: the tail of the map-level Green functions, a fraction of G
TAIL = 0.25
#: the margin of the plan's device peak (``peak_device = 1.25 *`` the largest
#: phase total): what the pool may hold beyond the live arrays of a phase
PLAN_MARGIN = 1.25
#: the phases of one map
MAP_PHASES = ("bubble", "dressing", "w_conversion", "transport")
REPORT = os.environ.get("HWAVE_GPU_EQUIV_REPORT", "").strip().lower() \
    not in ("", "0", "false", "no", "off")


def _report(fmt, *args):
    if REPORT:
        print("\n[gpu-report] " + fmt % args)


def rel(a, b):
    """``max|a - b| / max|b|`` (max-norm relative; 0 when both vanish)."""
    a, b = np.asarray(a), np.asarray(b)
    den = float(np.abs(b).max()) if b.size else 0.0
    num = float(np.abs(a - b).max()) if a.size else 0.0
    if den == 0.0:
        return 0.0 if num == 0.0 else math.inf
    return num / den


def kappa_dressing(X, gamma_b):
    """``max over (l, q) of sigma_max(M) / sigma_min(M)``, ``M = 1 +
    chibar_B(q, i nu_l) Gamma_B(q)`` of a HOST batch ``X`` ``(n, nvol, ND,
    ND)`` (dense array, or ``PackedArrays`` with ``gamma_b`` packed too):
    the 2-norm condition number of the dressing matrices, from
    ``numpy.linalg.svd`` of every block. Packed: the singular values of the
    dense block are the union of the sectors', so its extremes are the
    minimum and maximum over the three sector blocks of that ``(l, q)``."""
    if isinstance(X, PackedArrays):
        pairs = list(zip(X.blocks, gamma_b.blocks))
        lead = tuple(X.lead_shape)
    else:
        pairs = [(np.asarray(X), np.asarray(gamma_b))]
        lead = tuple(np.shape(X)[:2])
    n = int(np.prod(lead))
    smin = np.full(n, np.inf)
    smax = np.zeros(n)
    for xb, gb in pairs:
        k = xb.shape[-1]
        if k == 0:
            continue
        m = np.matmul(xb, gb[None]) + np.eye(k)
        sv = np.linalg.svd(m.reshape(n, k, k), compute_uv=False)
        smin = np.minimum(smin, sv[:, -1])
        smax = np.maximum(smax, sv[:, 0])
    return float(np.max(smax / smin))


@contextlib.contextmanager
def kappa_spy(kappas):
    """Append :func:`kappa_dressing` of every ``so_bond.so_bond_dress`` call
    of a HOST map to ``kappas`` while active."""
    real = so_bond.so_bond_dress

    def spy(X, gamma_b, *a, **k):
        kappas.append(kappa_dressing(X, gamma_b))
        return real(X, gamma_b, *a, **k)
    with mock.patch.object(so_bond, "so_bond_dress", spy):
        yield kappas


# ---------------------------------------------------------------------------
# Pool sampling
# ---------------------------------------------------------------------------

def _flat_arrays(obj):
    """The device arrays of ``obj`` (an array, ``PackedArrays``, a tuple /
    list / dict of them; ``None`` skipped)."""
    if obj is None:
        return []
    if isinstance(obj, PackedArrays):
        return list(obj.blocks)
    if isinstance(obj, dict):
        return [a for v in obj.values() for a in _flat_arrays(v)]
    if isinstance(obj, (tuple, list)):
        return [a for v in obj for a in _flat_arrays(v)]
    return [obj]


def _allocations(arrays):
    """``{id(root): nbytes}`` of the allocations behind ``arrays`` (a view
    counts its root array once)."""
    out = {}
    for a in arrays:
        root = a
        while getattr(root, "base", None) is not None:
            root = root.base
        out[id(root)] = int(root.nbytes)
    return out


class PoolSampler:
    """Phase-boundary sampling of CuPy's default memory pool.

    ``declared_resident`` is ``{name: device array}`` (or ``PackedArrays``
    / tuples of arrays) of the allocations meant to stay alive between the
    phases. :meth:`settle` -- after the caller dropped the warm-up outputs
    -- collects garbage, synchronizes, frees the cached blocks and asserts
    that the pool's bytes in use are exactly the declared arrays plus the
    cuFFT plan cache, within :data:`POOL_ROUND` per allocation.

    ``sampler(phase)`` is a context manager (the ``trace`` of
    ``so_bond_flex_map``): on entry it synchronizes, frees the cached blocks
    and reads the bytes in use; on exit it synchronizes and reads the
    pool's total, the phase's high-water (the pool only grows inside the
    phase). ``peaks[phase]`` is the largest high-water over the entries of
    ``phase``, ``growth[phase]`` the largest growth of the pool's total over
    one entry (the total at the exit minus the total right after the
    entry's ``free_all_blocks``: blocks the pool cannot release -- free
    parts of an allocation another live array still uses -- are left out), ``live_growth[phase]`` the largest bytes in use
    during the phase minus those at its entry (a ``cupy.cuda.MemoryHook``
    on the pool's ``malloc`` / ``free``; empty when the module has no
    memory hooks), ``starts[phase]`` the bytes in use at the first
    entry. ``fft_cache_bytes`` is the plan cache's memory at the last
    settle or phase exit; ``driver_free_before`` / ``driver_free_after``
    the driver's free memory around :meth:`measuring` (logged only).

    ``strict=False`` (the CPU dry run on a fake module) records without the
    settle assertion."""

    def __init__(self, cupy, declared_resident, *, strict=True):
        self.cupy = cupy
        self.pool = cupy.get_default_memory_pool()
        self.declared = dict(declared_resident)
        self.strict = strict
        self.peaks = {}
        self.starts = {}
        self.growth = {}
        self.live_growth = {}
        self._live = 0
        self._live_peak = 0
        self.entries = {}
        self.fft_cache_bytes = 0
        self.fft_cache_plans = 0
        self.settled_used = None
        self.driver_free_before = None
        self.driver_free_after = None

    def _sync(self):
        self.cupy.cuda.Device().synchronize()

    def _read_cache(self):
        cache = self.cupy.fft.config.get_plan_cache()
        self.fft_cache_bytes = int(cache.get_curr_memsize())
        self.fft_cache_plans = int(cache.get_curr_size())

    @property
    def declared_allocations(self):
        return _allocations(_flat_arrays(self.declared))

    @property
    def declared_bytes(self):
        return int(sum(self.declared_allocations.values()))

    def settle(self):
        """Free everything but the declared arrays and the plan cache, and
        check that nothing else stays in the pool. Returns the bytes in
        use."""
        gc.collect()
        self._sync()
        self.pool.free_all_blocks()
        used = int(self.pool.used_bytes())
        self._read_cache()
        allocs = self.declared_allocations
        expect = int(sum(allocs.values())) + self.fft_cache_bytes
        slack = POOL_ROUND * (len(allocs) + self.fft_cache_plans)
        self.settled_used = used
        if self.strict:
            per = sorted(((name, sum(_allocations(_flat_arrays(v)).values()))
                          for name, v in self.declared.items()), key=lambda t: -t[1])
            assert abs(used - expect) <= slack, (
                "the pool holds {} bytes after the warm-up; the declared resident arrays and the "
                "cuFFT plan cache are {} bytes ({} allocations, {} plans, {} bytes of plan "
                "cache; tolerance {} bytes): {} bytes unaccounted. Declared: {}".format(
                    used, expect, len(allocs), self.fft_cache_plans, self.fft_cache_bytes,
                    slack, used - expect, per))
        return used

    def _live_hook(self):
        """A memory hook following the pool's bytes in use, or ``None``
        when the module has none."""
        base = getattr(self.cupy.cuda, "MemoryHook", None)
        if base is None:
            return None
        sampler = self

        class _Live(base):
            name = "PoolSamplerLive"

            def malloc_postprocess(self, **kw):
                if kw.get("mem_ptr", 0):
                    sampler._live += int(kw["mem_size"])
                    sampler._live_peak = max(sampler._live_peak, sampler._live)

            def free_postprocess(self, **kw):
                sampler._live -= int(kw["mem_size"])
        return _Live()

    @contextlib.contextmanager
    def __call__(self, phase):
        self._sync()
        self.pool.free_all_blocks()
        used0 = int(self.pool.used_bytes())
        total0 = int(self.pool.total_bytes())
        self.starts.setdefault(phase, used0)
        self._live = self._live_peak = used0
        hook = self._live_hook()
        try:
            with (hook if hook is not None else contextlib.nullcontext()):
                yield
        finally:
            self._sync()
            total = int(self.pool.total_bytes())
            self.peaks[phase] = max(self.peaks.get(phase, 0), total)
            self.growth[phase] = max(self.growth.get(phase, 0), total - total0)
            if hook is not None:
                self.live_growth[phase] = max(self.live_growth.get(phase, 0),
                                              self._live_peak - used0)
            self.entries[phase] = self.entries.get(phase, 0) + 1
            self._read_cache()

    @contextlib.contextmanager
    def measuring(self):
        """Record the driver's free memory before and after the block."""
        self._sync()
        self.driver_free_before = int(self.cupy.cuda.runtime.memGetInfo()[0])
        try:
            yield self
        finally:
            self._sync()
            self.driver_free_after = int(self.cupy.cuda.runtime.memGetInfo()[0])


def _resident_device(plan):
    return int(sum(b for ph, _, b in plan.device_rows if ph == "resident"))


def _phase_device(plan, phase):
    """The device bytes of ``phase``: ``plan.phase_total_device`` (the
    resident rows alone for a phase the plan has no row of)."""
    try:
        return int(plan.phase_total_device(phase))
    except ValueError:
        return _resident_device(plan)


def violations(plan, sampler):
    """The phases whose measurement exceeds the plan: ``[(phase, what,
    measured, bound)]`` for the high-water against ``phase_total_device``,
    the live growth against the phase's own device rows and the pool growth
    against :data:`PLAN_MARGIN` times them. Without a live reading (a
    module without memory hooks) the pool growth is held to the rows
    themselves."""
    out = []
    res = _resident_device(plan)
    for ph in sorted(sampler.peaks):
        bound = _phase_device(plan, ph)
        own = bound - res
        if sampler.peaks[ph] > bound:
            out.append((ph, "high-water", sampler.peaks[ph], bound))
        if ph in sampler.live_growth:
            if sampler.live_growth[ph] > own:
                out.append((ph, "live growth", sampler.live_growth[ph], own))
            if sampler.growth[ph] > PLAN_MARGIN * own:
                out.append((ph, "pool growth", sampler.growth[ph], PLAN_MARGIN * own))
        elif sampler.growth[ph] > own:
            out.append((ph, "growth", sampler.growth[ph], own))
    return out


# ---------------------------------------------------------------------------
# Map-level cases
# ---------------------------------------------------------------------------

@dataclasses.dataclass(frozen=True, eq=False)
class Case:
    """One map-level case: the compiled interaction, its topology and slot
    geometry, the layout (with the selection's reason and the S_z sector
    map), the Green function ``(1, nmat, nvol, nd, nd)`` and the batch
    (hashed by identity: the builders are cached)."""
    name: str
    layout: str
    nmat: int
    nb: int
    nvol: int
    B: int
    nd: int
    reason: object
    compiled: object
    topo: object
    geom: object
    sector_map: object
    green: np.ndarray
    beta: float


def _case(name, compiled, transfer, shape, nd, green, beta, nmat, nb):
    topo = so_bond_topology(compiled, CELL)
    geom = slot_geometry(topo, tuple(shape))
    layout, reason = select_layout(compiled, transfer, override="auto")
    sm = sz_sector_map(topo, nd) if layout == "sz_packed" else None
    g = np.array(green, dtype=np.complex128)
    if layout == "sz_packed":
        n = nd // 2
        g[..., :n, n:] = 0
        g[..., n:, :n] = 0
    g = np.ascontiguousarray(g)[None]
    g.flags.writeable = False
    return Case(name, layout, int(nmat), int(nb), int(np.prod(shape)), len(topo.delta_r), int(nd),
                reason, compiled, topo, geom, sm, g, float(beta))


@functools.lru_cache(maxsize=None)
def spec_case(fx, nmat, nb):
    """The case of a pinned oracle fixture (``FixtureSpec``): its band's
    free Green function."""
    c = compile_interaction(fx.tables_dict, fx.norb_phys)
    if fx == FIXTURE_SZ_GRID:
        g = canonical_green(fx, nmat)
    else:
        g = c1a_green(fx, "band", nmat)
    return _case("{} nmat {}".format("grid" if fx == FIXTURE_SZ_GRID else "II", nmat), c,
                 fx.transfer_dict, fx.spatial_shape, fx.nd, g, fx.beta, nmat, nb)


@functools.lru_cache(maxsize=None)
def entry_case(fx, nmat, nb):
    """The case of an entry fixture (``EntryFixture``): its literal band's
    Green function at ``beta = 1 / FLEX_T``."""
    c = compile_interaction(X.interaction_tables(fx), fx.norb_phys)
    transfer = {}
    for R, ab, v in F._transfer_rows(fx):
        transfer[(tuple(R), tuple(ab))] = transfer.get((tuple(R), tuple(ab)), 0) + v
    beta = 1.0 / X.FLEX_T
    G, _ = F.independent_green(fx, nmat=nmat, beta=beta)
    nd = fx.nd
    # (a, b, Nx, Ny, Nz, n) -> (n, k, a, b)
    g = np.ascontiguousarray(np.moveaxis(G.reshape(nd, nd, fx.nvol, nmat), (2, 3), (1, 0)))
    del G
    return _case("{} nmat {}".format(fx.name, nmat), c, transfer, fx.shape, nd, g, beta, nmat,
                 nb)


def case_plan(case, compute="host", placement="host", drop=()):
    """The ``flex_scf`` plan of ``case`` (unlimited caps); ``compute =
    "device"`` adds the FLEX device rows (``flex_so_bond_device_rows``)
    without the extra rows named in ``drop``."""
    kw = dict(nmat=case.nmat, nvol=case.nvol, B=case.B, nd=case.nd, consumers=("flex_scf",),
              caps=NOCAP, layout=case.layout, layout_reason=case.reason, nb=case.nb,
              log_summary=False)
    if compute == "device":
        dres, dext = flex_so_bond.flex_so_bond_device_rows(
            nmat=case.nmat, nvol=case.nvol, nd=case.nd, B=case.B, layout=case.layout)
        dext = tuple(r for r in dext if r[1] not in drop)
        kw.update(compute="device", placement_request=placement, device_resident_rows=dres,
                  device_extra_rows=dext)
    return plan_so_bond(**kw)


@functools.lru_cache(maxsize=None)
def case_gamma(case):
    return so_bond_vertex(case.compiled, case.topo, case.geom.spatial_shape,
                          plan=case_plan(case))


def _greens(case):
    g = case.green
    tail = TAIL * g
    return g, g - tail, tail


def _buffers(case):
    P = case.nd * case.nd
    shape = (case.nmat, case.nvol, P, P)
    return np.empty(shape, dtype=np.complex128), np.empty(shape, dtype=np.complex128)


def host_map(case, kappas=None):
    """The host map of ``case`` (``kappas`` collects the dressing condition
    numbers of its batches)."""
    plan = case_plan(case)
    gamma = case_gamma(case)
    g, gs, tail = _greens(case)
    with contextlib.ExitStack() as stack:
        if kappas is not None:
            stack.enter_context(kappa_spy(kappas))
        with so_bond.open_store(plan, case.sector_map) as st:
            return flex_so_bond.so_bond_flex_map(st, gamma, g, gs, tail, case.beta, case.geom,
                                                 plan=plan, cond_tol=COND_TOL, workers=1)


def device_map(cp, case, placement, guard_exact="always"):
    """The device map of ``case`` on ``cp`` with the production store of
    ``placement``: ``(sigma on the host, chi0_c0, chi_c0, cond_min,
    diagnostics)``."""
    plan = case_plan(case, "device", placement)
    gamma = case_gamma(case)
    g, gs, tail = _greens(case)
    diag = flex_so_bond.SOBondMapDiagnostics()
    gd, gsd = cp.asarray(g), cp.asarray(gs)
    with flex_so_bond.SOBondDeviceContext(cp, gamma, tail) as ctx, \
            so_bond.open_store(plan, case.sector_map, xp=cp) as st:
        assert st.resident == placement, (st.resident, placement)
        res = flex_so_bond.so_bond_flex_map(st, ctx.gamma_b, gd, gsd, ctx.green0_tail, case.beta,
                                            case.geom, plan=plan, cond_tol=COND_TOL, workers=1,
                                            xp=cp, gamma_b_host=ctx.gamma_b_host,
                                            guard_exact=guard_exact, diagnostics=diag)
        assert type(res.sigma_fluct).__module__.split(".")[0] == "cupy"
        sigma = cp.asnumpy(res.sigma_fluct)
    return sigma, res.chi0_c0, res.chi_c0, res.cond_min, diag


def _declared(cp, ctx, store, *arrays):
    """The resident device arrays of a map-level solve: the device context's
    vertex and tail, ``arrays`` (the Green functions), the device store's
    slots and the cached device index arrays of ``cp``."""
    out = {"gamma_b": ctx.gamma_b, "green0_tail": ctx.green0_tail}
    for i, a in enumerate(arrays):
        out["green_{}".format(i)] = a
    if store.resident == "device":
        for name, a in store._arrays.items():
            out["store " + name] = a
    for per_map in list(so_bond._DEVICE_INDEX.values()):
        for key, hit in list(per_map.items()):
            if hit[0] is cp:
                out["index {}".format(key)] = hit[2]
    return out


def measure_map(cp, case, placement, *, drop=(), strict=True):
    """``(plan, sampler)``: one warm-up map of ``case`` on ``cp``, the
    settle, then one map traced by a :class:`PoolSampler` (exact guard on
    every block: the largest device use of the dressing)."""
    plan = case_plan(case, "device", placement, drop)
    gamma = case_gamma(case)
    g, gs, tail = _greens(case)
    chi0, chi = _buffers(case)
    gc.collect()
    cp.cuda.Device().synchronize()
    cp.fft.config.get_plan_cache().clear()
    cp.get_default_memory_pool().free_all_blocks()
    gd, gsd = cp.asarray(g), cp.asarray(gs)
    with flex_so_bond.SOBondDeviceContext(cp, gamma, tail) as ctx, \
            so_bond.open_store(plan, case.sector_map, xp=cp) as st:
        kw = dict(plan=plan, cond_tol=COND_TOL, workers=1, chi0_out=chi0, chi_out=chi, xp=cp,
                  gamma_b_host=ctx.gamma_b_host, guard_exact="always")
        res = flex_so_bond.so_bond_flex_map(st, ctx.gamma_b, gd, gsd, ctx.green0_tail,
                                            case.beta, case.geom, **kw)
        del res
        sampler = PoolSampler(cp, _declared(cp, ctx, st, gd, gsd), strict=strict)
        sampler.settle()
        with sampler.measuring():
            res = flex_so_bond.so_bond_flex_map(st, ctx.gamma_b, gd, gsd, ctx.green0_tail,
                                                case.beta, case.geom, trace=sampler, **kw)
            del res
            cp.cuda.Device().synchronize()
        sampler.declared.clear()
    del gd, gsd
    return plan, sampler


def _row(plan, name):
    return int(sum(b for ph, n, b in plan.device_rows if ph == "resident" and n == name))


# ---------------------------------------------------------------------------
# CPU: the fixtures
# ---------------------------------------------------------------------------

#: the map-level cases: dense FIXTURE_II, S_z-packed FIXTURE_SZ_GRID
MAP_NMAT, MAP_NB = 8, 4
MAP_CASES = ((FIXTURE_II, "dense"), (FIXTURE_SZ_GRID, "sz_packed"))
#: the entry cases
ENTRY_CASES = ((X.ZEEMAN_SZ_ALL, "sz_packed"), (F.SOC_ALL_TYPES, "dense"))
#: the memory cases: (label, fixture, nmat, nb)
MEMORY_SMOKE = (("smoke packed", X.ZEEMAN_SZ_ALL, 8, 4), ("smoke dense", F.SOC_ALL_TYPES, 8, 4))
MEMORY_LARGE = (("large packed", X.BENCH_2ORB_PACKED, 512, 16),
                ("large dense", X.BENCH_2ORB_DENSE, 512, 16))


class TestFixtures(unittest.TestCase):
    """The fixtures of the device rows, on the host: the layouts, the
    conditioning bound of the map-level fixtures and the shape of the
    benchmark fixtures."""

    def test_map_cases(self):
        for fx, layout in MAP_CASES:
            case = spec_case(fx, MAP_NMAT, MAP_NB)
            with self.subTest(case=case.name):
                self.assertEqual(case.layout, layout)
                kappas = []
                host_map(case, kappas)
                self.assertEqual(len(kappas), -(-MAP_NMAT // MAP_NB))
                _report("map fixture %-14s kappa %.3e", case.name, max(kappas))
                self.assertLessEqual(max(kappas), KAPPA_MAX)
                self.assertGreater(max(kappas), 1.0)

    def test_entry_and_memory_cases(self):
        for label, fx, nmat, nb in MEMORY_SMOKE:
            with self.subTest(case=label):
                case = entry_case(fx, nmat, nb)
                self.assertEqual(case.layout, "sz_packed" if "packed" in label else "dense")
                self.assertEqual((case.B, case.nd, case.nvol), (5, 2, 16))
        for fx, layout in ((X.BENCH_2ORB_PACKED, "sz_packed"), (X.BENCH_2ORB_DENSE, "dense")):
            with self.subTest(case=fx.name):
                case = entry_case(fx, 4, 4)
                self.assertEqual((case.layout, case.B, case.nd, case.nvol),
                                 (layout, 5, 4, 256))

    def test_kappa_dressing(self):
        """Against a direct condition number: dense, and packed equal to the
        dense block it packs."""
        rng = np.random.default_rng(5)
        n, nvol, k = 2, 3, 4
        X_ = rng.normal(size=(n, nvol, k, k)) + 1j * rng.normal(size=(n, nvol, k, k))
        G_ = 0.3 * (rng.normal(size=(nvol, k, k)) + 1j * rng.normal(size=(nvol, k, k)))
        want = max(np.linalg.cond(np.eye(k) + X_[a, b] @ G_[b])
                   for a in range(n) for b in range(nvol))
        self.assertAlmostEqual(kappa_dressing(X_, G_), want, delta=1e-10 * want)
        case = spec_case(FIXTURE_SZ_GRID, MAP_NMAT, MAP_NB)
        sm = case.sector_map
        packed = PackedArrays(sm, tuple(
            0.2 * (rng.normal(size=(n, nvol, m, m)) + 1j * rng.normal(size=(n, nvol, m, m)))
            for m in sm.sizes))
        gam = PackedArrays(sm, tuple(
            0.2 * (rng.normal(size=(nvol, m, m)) + 1j * rng.normal(size=(nvol, m, m)))
            for m in sm.sizes))
        dense_x = packed.to_dense()
        dense_g = gam.to_dense()
        want = max(np.linalg.cond(np.eye(sm.ND) + dense_x[a, b] @ dense_g[b])
                   for a in range(n) for b in range(nvol))
        self.assertAlmostEqual(kappa_dressing(packed, gam), want, delta=1e-10 * want)


class TestPoolSamplerOnAModel(unittest.TestCase):
    """:class:`PoolSampler` on a model pool (CPU): the settle accounting,
    the per-phase high-water, pool growth and live growth (a model memory
    hook), :func:`violations`."""

    class _Arr:
        def __init__(self, nbytes, base=None):
            self.nbytes = nbytes
            self.base = base

    def _module(self):
        state = types.SimpleNamespace(used=0, total=0, frees=0, syncs=0, memsize=0, plans=0)

        class Pool:
            def used_bytes(self):
                return state.used

            def total_bytes(self):
                return state.total

            def free_all_blocks(self):
                state.frees += 1
                state.total = state.used

        cache = types.SimpleNamespace(get_curr_memsize=lambda: state.memsize,
                                      get_curr_size=lambda: state.plans)
        pool = Pool()
        cp = types.SimpleNamespace(
            get_default_memory_pool=lambda: pool,
            fft=types.SimpleNamespace(config=types.SimpleNamespace(
                get_plan_cache=lambda: cache)),
            cuda=types.SimpleNamespace(
                Device=lambda *a: types.SimpleNamespace(
                    synchronize=lambda: setattr(state, "syncs", state.syncs + 1)),
                runtime=types.SimpleNamespace(memGetInfo=lambda: (1000 - state.total, 1000))))
        return cp, state

    def _alloc(self, state, n):
        state.used += n
        state.total = max(state.total, state.used)

    def test_settle(self):
        cp, st = self._module()
        a = self._Arr(4000)
        view = self._Arr(100, base=a)
        b = self._Arr(1000)
        st.used, st.total, st.memsize, st.plans = 5000 + 2048 + 300, 9000, 2048, 1
        s = PoolSampler(cp, {"a": a, "view": view, "pair": (b, None)})
        self.assertEqual(s.declared_bytes, 5000)
        self.assertEqual(s.settle(), 7348)
        self.assertEqual((st.total, s.fft_cache_bytes, s.fft_cache_plans), (7348, 2048, 1))
        st.used += 3 * POOL_ROUND           # beyond 512 B per allocation (2 + 1 plan)
        with self.assertRaises(AssertionError) as cm:
            s.settle()
        self.assertIn("unaccounted", str(cm.exception))
        PoolSampler(cp, {"a": a}, strict=False).settle()

    def test_phases(self):
        cp, st = self._module()
        st.used = st.total = 100
        s = PoolSampler(cp, {})
        for k in (3, 5, 2):
            st.total = 150                  # cached blocks, freed at the entry
            with s("dressing"):
                self.assertEqual(st.total, 100)
                for _ in range(k):
                    self._alloc(st, 10)
                st.used -= 10 * k
        with s("transport"):
            self._alloc(st, 40)
            st.used -= 40
        self.assertEqual(s.peaks, {"dressing": 150, "transport": 140})
        self.assertEqual(s.growth, {"dressing": 50, "transport": 40})
        self.assertEqual(s.starts, {"dressing": 100, "transport": 100})
        self.assertEqual(s.entries, {"dressing": 3, "transport": 1})
        with s.measuring():
            self._alloc(st, 50)
        self.assertEqual((s.driver_free_before, s.driver_free_after), (860, 850))
        plan = types.SimpleNamespace(
            device_rows=(("resident", "r", 100), ("dressing", "d", 50), ("transport", "t", 30)),
            phase_total_device=lambda ph: {"dressing": 150, "transport": 130}[ph])
        self.assertEqual(violations(plan, s), [("transport", "high-water", 140, 130),
                                               ("transport", "growth", 40, 30)])

        def missing(ph):
            raise ValueError(ph)
        plan.phase_total_device = missing
        self.assertEqual([v[:2] for v in violations(plan, s)],
                         [("dressing", "high-water"), ("dressing", "growth"),
                          ("transport", "high-water"), ("transport", "growth")])

    def test_live_growth_with_a_memory_hook(self):
        """With memory hooks the live growth is read and held to the rows;
        the pool growth (fragmentation included) to 1.25 times them."""
        cp, st = self._module()
        st.hooks = []

        class MemoryHook:
            name = "base"

            def __enter__(self):
                st.hooks.append(self)
                return self

            def __exit__(self, *a):
                st.hooks.remove(self)

        cp.cuda.MemoryHook = MemoryHook

        def malloc(n, fresh):
            st.used += n
            if fresh:                        # no cached block fits: the pool grows
                st.total += n
            for h in st.hooks:
                h.malloc_postprocess(size=n, mem_size=n, mem_ptr=1, pmem_id=1)

        def free(n):
            st.used -= n
            for h in st.hooks:
                h.free_postprocess(mem_size=n, mem_ptr=1, pmem_id=1)
        st.used = st.total = 100
        s = PoolSampler(cp, {})
        with s("bubble"):
            malloc(30, True)
            free(30)
            malloc(40, True)                 # the freed 30 does not fit
            free(40)
        self.assertEqual(st.hooks, [])
        self.assertEqual((s.growth["bubble"], s.live_growth["bubble"]), (70, 40))

        def plan(own):
            return types.SimpleNamespace(device_rows=(("resident", "r", 150),
                                                      ("bubble", "b", own)),
                                         phase_total_device=lambda ph: 150 + own)
        self.assertEqual(violations(plan(60), s), [])
        self.assertEqual(violations(plan(50), s), [("bubble", "pool growth", 70, 62.5)])
        self.assertEqual(violations(plan(39), s), [("bubble", "live growth", 40, 39),
                                                   ("bubble", "pool growth", 70, 48.75)])


# ---------------------------------------------------------------------------
# The real device
# ---------------------------------------------------------------------------

def installed_memory_hooks(cp):
    """The names of the CuPy memory hooks installed in this thread (empty
    for a module without memory hooks)."""
    mh = getattr(cp.cuda, "memory_hook", None)
    get = getattr(mh, "get_memory_hooks", None)
    return sorted(get()) if get is not None else []


def release_pool(cp):
    """Drop what earlier tests of the process left in the default pool:
    collect garbage, synchronize, empty the cuFFT plan cache (its work
    areas live in the pool) and free every releasable cached block.
    Returns ``(used, total)`` afterwards."""
    gc.collect()
    cp.cuda.Device().synchronize()
    cp.fft.config.get_plan_cache().clear()
    pool = cp.get_default_memory_pool()
    pool.free_all_blocks()
    return int(pool.used_bytes()), int(pool.total_bytes())


class _CleanPool:
    """``setUp``: no memory hook left installed, the pool released;
    ``tearDown``: the pool released again (the test's arrays are gone)."""

    def setUp(self):
        super().setUp()
        self.assertEqual(installed_memory_hooks(self.cupy), [],
                         "a memory hook of an earlier test is still installed")
        release_pool(self.cupy)

    def tearDown(self):
        try:
            self.assertEqual(installed_memory_hooks(self.cupy), [])
        finally:
            release_pool(self.cupy)
            super().tearDown()

@skip_unless_gpu
class TestPoolMeasurementSelfTest(_CleanPool, unittest.TestCase):
    """CuPy's default pool behaves as :class:`PoolSampler` assumes,
    whatever earlier tests of the process left behind: every reading is
    relative to a baseline taken after :func:`release_pool`, and the test
    arrays are larger than any cached block that could not be released
    (the free part of an allocation a live array still uses), so none of
    them can be served from such a block."""

    N = 1000003          # complex128 entries: not a multiple of the rounding

    def _n(self):
        """``(N, rounded bytes)``: at least :attr:`N` entries and larger
        than the pool's cached bytes after the release."""
        pool = self.cupy.get_default_memory_pool()
        cached = int(pool.total_bytes()) - int(pool.used_bytes())
        n = self.N + cached // 16
        return n, -(-16 * n // POOL_ROUND) * POOL_ROUND

    def test_pool(self):
        cp = self.cupy
        pool = cp.get_default_memory_pool()
        used0, total0 = release_pool(cp)
        n, rounded = self._n()
        a = cp.zeros(n, dtype=np.complex128)
        self.assertEqual(pool.used_bytes() - used0, rounded)
        total1 = pool.total_bytes()
        self.assertEqual(total1 - total0, rounded)
        del a
        self.assertEqual(pool.used_bytes(), used0)
        self.assertEqual(pool.total_bytes(), total1)           # cached, not freed
        b = cp.zeros(n, dtype=np.complex128)
        self.assertEqual(pool.total_bytes(), total1)           # reused
        self.assertEqual(pool.used_bytes() - used0, rounded)
        del b
        pool.free_all_blocks()
        self.assertEqual(pool.total_bytes(), total0)

    def test_sampler_peak_is_the_high_water(self):
        cp = self.cupy
        pool = cp.get_default_memory_pool()
        release_pool(cp)
        sampler = PoolSampler(cp, {})
        n, rounded = self._n()
        for k in (1, 3, 2):
            with self.subTest(k=k):
                with sampler("phase {}".format(k)):
                    start = pool.total_bytes()       # after the sampler's free_all_blocks
                    arrays = [cp.zeros(n, dtype=np.complex128) for _ in range(k)]
                    del arrays
                self.assertEqual(installed_memory_hooks(cp), [])
                self.assertEqual(sampler.peaks["phase {}".format(k)], start + k * rounded)
                self.assertEqual(sampler.growth["phase {}".format(k)], k * rounded)
                self.assertEqual(sampler.live_growth["phase {}".format(k)], k * rounded)


@skip_unless_gpu
class TestMapEquivalence(_CleanPool, unittest.TestCase):
    """The device map against the host map on the same host inputs, both
    store placements, both layouts (``guard_exact = "always"``: every block
    decomposed, so ``cond_min`` is exact on both)."""

    def test_device_map_matches_host(self):
        cp = self.cupy
        for fx, layout in MAP_CASES:
            case = spec_case(fx, MAP_NMAT, MAP_NB)
            kappas = []
            ref = host_map(case, kappas)
            kappa = max(kappas)
            self.assertLessEqual(kappa, KAPPA_MAX, case.name)
            for placement in ("device", "host"):
                with self.subTest(case=case.name, placement=placement):
                    sigma, chi0, chi, cond, _ = device_map(cp, case, placement)
                    dev = {"sigma_fluct": rel(sigma, ref.sigma_fluct),
                           "chi0_c0": rel(chi0, ref.chi0_c0), "chi_c0": rel(chi, ref.chi_c0),
                           "cond_min": abs(cond - ref.cond_min) / abs(ref.cond_min)}
                    for k, v in dev.items():
                        _report("map %-14s %-6s %-11s %.3e (kappa %.3e)", case.name, placement,
                                k, v, kappa)
                    for k, v in dev.items():
                        self.assertLessEqual(v, ARRAY_TOL, k)

    def test_decide_matches_host(self):
        """Under ``"decide"`` the arrays are those of the exact guard."""
        cp = self.cupy
        for fx, layout in MAP_CASES:
            case = spec_case(fx, MAP_NMAT, MAP_NB)
            ref = host_map(case)
            with self.subTest(case=case.name):
                sigma, chi0, chi, cond, diag = device_map(cp, case, "device", "decide")
                self.assertEqual(diag.guard_exact, "decide")
                for k, a, b in (("sigma_fluct", sigma, ref.sigma_fluct),
                                ("chi0_c0", chi0, ref.chi0_c0), ("chi_c0", chi, ref.chi_c0)):
                    self.assertLessEqual(rel(a, b), ARRAY_TOL, k)
                if math.isfinite(cond):
                    self.assertGreaterEqual(cond, ref.cond_min * (1 - ARRAY_TOL))


def _entry_param(store=None):
    par = {"fft_workers": 1}
    if store is not None:
        par.update({"GPU": True, "GPU_Required": True, "Longitudinal_Bond_Store": store})
    return par


#: the payload members compared at the entry
ENTRY_KEYS = ("static_new", "fluct_new", "chi0q", "chiq_s", "chiq_c")


@skip_unless_gpu
class TestEntryEquivalence(_CleanPool, unittest.TestCase):
    """The FLEX entry (fixed chemical potential, ``gpu_required = true``)
    on the device against the host: the first map and the converged
    solution, both store placements."""

    def _check_device(self, solver, store):
        self.assertEqual(solver._so_backend.compute, "device")
        self.assertEqual(solver._so_backend.placement, store)

    def test_first_map(self):
        for fx, layout in ENTRY_CASES:
            kappas = []
            with kappa_spy(kappas):
                ref, solver = X.one_map(fx, param=_entry_param())
            self.assertEqual(solver._so_admission.layout, layout)
            kappa = max(kappas)
            for store in ("device", "host"):
                with self.subTest(fixture=fx.name, store=store):
                    got, solver = X.one_map(fx, param=_entry_param(store))
                    self._check_device(solver, store)
                    _report("entry %-14s %-6s mu difference %.3e", fx.name, store,
                            abs(got["mu"] - ref["mu"]))
                    self.assertEqual(got["mu"], ref["mu"])
                    for k in ENTRY_KEYS:
                        if ref[k] is None:
                            self.assertIsNone(got[k], k)
                            continue
                        d = rel(got[k], ref[k])
                        _report("entry %-14s %-6s %-10s %.3e (kappa %.3e, bound %.3e)",
                                fx.name, store, k, d, kappa, ENTRY_TOL * kappa)
                        self.assertLessEqual(d, ENTRY_TOL * kappa, k)

    def test_converged(self):
        eps = float(X.CONVERGE_PARAM["EPS"])
        tol = max(10.0 * 10.0 ** -eps, 1e-8)
        for fx, _ in ENTRY_CASES:
            ref = X.converge(fx, param=_entry_param())
            for store in ("device", "host"):
                with self.subTest(fixture=fx.name, store=store):
                    run = X.converge(fx, param=_entry_param(store))
                    self._check_device(run.solver, store)
                    self.assertTrue(run.solver.scf_converged)
                    _report("entry converged %-14s %-6s iterations %d (host %d)", fx.name,
                            store, run.solver.scf_iterations, ref.solver.scf_iterations)
                    a, b = run.payloads[-1], ref.payloads[-1]
                    for k in ENTRY_KEYS:
                        if b[k] is None:
                            continue
                        d = rel(a[k], b[k])
                        _report("entry converged %-14s %-6s %-10s %.3e (bound %.1e)", fx.name,
                                store, k, d, tol)
                        self.assertLessEqual(d, tol, k)


@skip_unless_gpu
class TestDeviceMemory(_CleanPool, unittest.TestCase):
    """The default pool's high-water of every phase of one map within the
    plan's device rows (module docstring), both placements, both layouts,
    a smoke and a large size."""

    SIZES = MEMORY_SMOKE + MEMORY_LARGE
    STRICT = True

    def _check(self, label, case, placement):
        plan, s = measure_map(self.cupy, case, placement, strict=self.STRICT)
        self.assertEqual(set(s.peaks), set(MAP_PHASES))
        for ph in MAP_PHASES:
            bound = _phase_device(plan, ph)
            own = bound - _resident_device(plan)
            live = s.live_growth.get(ph, float("nan"))
            _report("memory %-13s %-6s %-12s high-water %.4f GiB / %.4f GiB (%.3f); live growth "
                    "%.4f GiB / %.4f GiB (%.3f); pool growth %.4f GiB (%.3f)", label, placement,
                    ph, s.peaks[ph] / 2 ** 30, bound / 2 ** 30, s.peaks[ph] / bound,
                    live / 2 ** 30, own / 2 ** 30, live / own if own else math.inf,
                    s.growth[ph] / 2 ** 30, s.growth[ph] / own if own else math.inf)
        fft_row = _row(plan, "fft_plan_cache")
        _report("memory %-13s %-6s resident %.4f GiB / rows %.4f GiB; fft plan cache %.4f GiB / "
                "%.4f GiB (%d plans); driver free %.4f -> %.4f GiB", label, placement,
                s.settled_used / 2 ** 30, _resident_device(plan) / 2 ** 30,
                s.fft_cache_bytes / 2 ** 30, fft_row / 2 ** 30, s.fft_cache_plans,
                s.driver_free_before / 2 ** 30, s.driver_free_after / 2 ** 30)
        self.assertEqual(violations(plan, s), [])
        self.assertLessEqual(s.settled_used, _resident_device(plan))
        self.assertLessEqual(s.fft_cache_bytes, fft_row)

    def test_rows_bound_the_pool(self):
        for label, fx, nmat, nb in self.SIZES:
            case = entry_case(fx, nmat, nb)
            for placement in ("device", "host"):
                with self.subTest(case=label, placement=placement):
                    self._check(label, case, placement)

    def test_dropping_a_row_fails(self):
        """Without the caller's ``transport`` row the transport phase is
        over its bound."""
        label, fx, nmat, nb = MEMORY_SMOKE[1]
        case = entry_case(fx, nmat, nb)
        plan, s = measure_map(self.cupy, case, "device", drop=("transport",))
        self.assertNotIn("transport", [n for _, n, _ in plan.device_rows])
        found = violations(plan, s)
        _report("memory mutation (no transport row): %s", found)
        self.assertIn("transport", [v[0] for v in found])


# ---------------------------------------------------------------------------
# CPU dry runs of the real-device classes (the accounting fake)
# ---------------------------------------------------------------------------

class _FakePlanCache:
    def get_curr_memsize(self):
        return 0

    def get_curr_size(self):
        return 0

    def clear(self):
        return None


@contextlib.contextmanager
def dry_cupy():
    """The accounting fake with the pool, plan-cache and device calls the
    real-device classes make (the pool reads 0)."""
    with fake_device.fake_cupy() as cp:
        cp.fft.config = types.SimpleNamespace(get_plan_cache=_FakePlanCache)
        cp.cuda.Device = lambda *a: types.SimpleNamespace(synchronize=lambda: None)
        yield cp


class _DryRun:
    """Runs a real-device class on :func:`dry_cupy` (no pool assertions)."""

    STRICT = False

    @classmethod
    def setUpClass(cls):
        cls._stack = contextlib.ExitStack()
        cls.cupy = cls._stack.enter_context(dry_cupy())

    @classmethod
    def tearDownClass(cls):
        cls._stack.close()


class TestMapEquivalenceDryRun(_DryRun, TestMapEquivalence):
    pass


class TestEntryEquivalenceDryRun(_DryRun, TestEntryEquivalence):
    #: the converged solve on the accounting fake is already pinned by
    #: tests/test_flex_so_bond_device.py (TestEntryFakeDevice.
    #: test_converged_equals_host); the device run keeps it
    test_converged = None


class TestDeviceMemoryDryRun(_DryRun, TestDeviceMemory):
    SIZES = MEMORY_SMOKE

    def test_dropping_a_row_fails(self):
        """The code path of the mutation (the fake pool reads 0, so the
        violation itself needs the device)."""
        label, fx, nmat, nb = MEMORY_SMOKE[1]
        plan, s = measure_map(self.cupy, entry_case(fx, nmat, nb), "device",
                              drop=("transport",), strict=False)
        self.assertNotIn("transport", [n for _, n, _ in plan.device_rows])
        self.assertEqual(set(s.peaks), set(MAP_PHASES))
        self.assertEqual(violations(plan, s), [])


# ---------------------------------------------------------------------------
# CPU: the device self-test on a model of CuPy's pool, after residue
# ---------------------------------------------------------------------------

class _ModelPool:
    """CuPy's default pool in miniature: an allocation is rounded to
    :data:`POOL_ROUND`, served from the smallest cached free block that fits
    (split, the rest stays cached) or from a new driver allocation (a
    chunk); a freed block merges with its free neighbours; ``free_all_blocks``
    releases only chunks with no block in use (the free part of a chunk
    another array still uses stays cached). Memory hooks see every
    ``malloc`` / ``free``."""

    def __init__(self, module):
        self.module = module
        self.chunks = []                 # each: list of [size, token or None]

    def malloc(self, nbytes):
        n = -(-int(nbytes) // POOL_ROUND) * POOL_ROUND
        tok = object()
        best = None
        for c in self.chunks:
            for i, (size, owner) in enumerate(c):
                if owner is None and size >= n and (best is None or size < best[2]):
                    best = (c, i, size)
        if best is None:
            self.chunks.append([[n, tok]])
        else:
            c, i, size = best
            c[i] = [n, tok]
            if size > n:
                c.insert(i + 1, [size - n, None])
        for h in list(self.module.hooks.values()):
            h.malloc_postprocess(device_id=0, size=int(nbytes), mem_size=n, mem_ptr=id(tok),
                                 pmem_id=id(tok))
        return tok

    def free(self, tok):
        for c in self.chunks:
            for i, piece in enumerate(c):
                if piece[1] is tok:
                    piece[1] = None
                    n = piece[0]
                    j = 0
                    while j < len(c) - 1:            # merge free neighbours
                        if c[j][1] is None and c[j + 1][1] is None:
                            c[j][0] += c.pop(j + 1)[0]
                        else:
                            j += 1
                    for h in list(self.module.hooks.values()):
                        h.free_postprocess(device_id=0, mem_size=n, mem_ptr=id(tok),
                                           pmem_id=id(tok))
                    return

    def used_bytes(self):
        return sum(p[0] for c in self.chunks for p in c if p[1] is not None)

    def total_bytes(self):
        return sum(p[0] for c in self.chunks for p in c)

    def free_all_blocks(self):
        self.chunks = [c for c in self.chunks if any(p[1] is not None for p in c)]


class _ModelArray:
    def __init__(self, pool, nbytes):
        self.pool, self.nbytes, self.base = pool, int(nbytes), None
        self._tok = pool.malloc(nbytes)

    def __del__(self):
        self.pool.free(self._tok)


class _ModelPlanCache:
    def __init__(self):
        self.areas = []

    def get_curr_memsize(self):
        return sum(a.nbytes for a in self.areas)

    def get_curr_size(self):
        return len(self.areas)

    def clear(self):
        self.areas = []


def model_cupy():
    """A CPU module with the CuPy calls of the device self-test."""
    m = types.SimpleNamespace(hooks={})
    pool = _ModelPool(m)
    cache = _ModelPlanCache()

    class MemoryHook:
        name = "MemoryHook"

        def __enter__(self):
            if self.name in m.hooks:
                raise KeyError("memory hook %s already exists" % self.name)
            m.hooks[self.name] = self
            return self

        def __exit__(self, *a):
            del m.hooks[self.name]

        def malloc_postprocess(self, **kw):
            pass

        def free_postprocess(self, **kw):
            pass

    m.get_default_memory_pool = lambda: pool
    m.zeros = lambda n, dtype=np.complex128: _ModelArray(pool, int(n) * np.dtype(dtype).itemsize)
    m.fft = types.SimpleNamespace(config=types.SimpleNamespace(get_plan_cache=lambda: cache))
    m.cuda = types.SimpleNamespace(
        MemoryHook=MemoryHook,
        memory_hook=types.SimpleNamespace(get_memory_hooks=lambda: m.hooks),
        Device=lambda *a: types.SimpleNamespace(synchronize=lambda: None),
        runtime=types.SimpleNamespace(memGetInfo=lambda: (2 ** 40 - pool.total_bytes(), 2 ** 40)))
    return m


#: what the residue tests leave alive in the process (as a cache would)
_LEFT = []


class TestSelfTestOrderIndependence(unittest.TestCase):
    """``TestPoolMeasurementSelfTest`` on :func:`model_cupy` passes alone
    and after a test that leaves residue in the pool: a live small array
    split off a large cached block (whose free part the pool can then never
    release), a plan-cache work area and cached blocks. A memory hook left
    installed by an earlier test fails its ``setUp``."""

    def _classes(self, cp, leave_hook=False):
        class Residue(unittest.TestCase):
            def test_leave_residue(self):
                big = cp.zeros(5 * TestPoolMeasurementSelfTest.N)
                del big                                       # cached
                _LEFT.append(cp.zeros(1))                     # splits the cached block
                cp.fft.config.get_plan_cache().areas.append(cp.zeros(2048))
                cached = cp.zeros(4096)
                del cached
                if leave_hook:
                    hook = cp.cuda.MemoryHook()
                    hook.name = "LeftBehind"
                    hook.__enter__()

        class SelfTest(TestPoolMeasurementSelfTest):
            @classmethod
            def setUpClass(cls):
                cls.cupy = cp
        return Residue, SelfTest

    def _run(self, *classes):
        suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromTestCase(c)
                                   for c in classes)
        result = unittest.TestResult()
        suite.run(result)
        return result

    def tearDown(self):
        _LEFT.clear()

    def test_alone_and_after_residue(self):
        cp = model_cupy()
        Residue, SelfTest = self._classes(cp)
        alone = self._run(SelfTest)
        self.assertTrue(alone.wasSuccessful(), alone.failures + alone.errors)
        self.assertEqual(alone.testsRun, 2)
        cp = model_cupy()
        Residue, SelfTest = self._classes(cp)
        self._run(Residue)
        # the residue is there: after the release the pool keeps a cached
        # block larger than the self-test's arrays, which a fixed-size
        # allocation reuses (the total does not grow)
        used, total = release_pool(cp)
        n = TestPoolMeasurementSelfTest.N
        self.assertGreater(total - used, 16 * n)
        pool_total = cp.get_default_memory_pool().total_bytes()
        a = cp.zeros(n)
        self.assertEqual(cp.get_default_memory_pool().total_bytes(), pool_total)
        del a
        after = self._run(SelfTest)
        self.assertTrue(after.wasSuccessful(), after.failures + after.errors)
        self.assertEqual(after.testsRun, 2)

    def test_hook_left_installed_fails(self):
        cp = model_cupy()
        Residue, SelfTest = self._classes(cp, leave_hook=True)
        res = self._run(Residue, SelfTest)
        self.assertEqual(len(res.failures), 2)
        for _, text in res.failures:
            self.assertIn("a memory hook of an earlier test is still installed", text)
        cp.hooks.clear()


# ---------------------------------------------------------------------------
# The benchmark script (CPU: the host mode, and the device modes on the fake)
# ---------------------------------------------------------------------------

def _bench_module():
    import importlib.util
    path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "benchmarks", "bench_so_bond_flex_gpu.py")
    spec = importlib.util.spec_from_file_location("bench_so_bond_flex_gpu", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class TestBenchmarkScript(unittest.TestCase):
    """``benchmarks/bench_so_bond_flex_gpu.py`` end to end on a small Nmat:
    the JSON lines, the warm-up and measured maps, the admission of each
    mode, the transfer counter."""

    WANT = {"host": ("host", "host"), "host_store": ("host", "device"),
            "device_store": ("device", "device")}

    def _run(self, mode, layout):
        import json
        import tempfile
        bench = _bench_module()
        with tempfile.TemporaryDirectory() as d, contextlib.ExitStack() as stack:
            if mode != "host":
                stack.enter_context(dry_cupy())
            path = os.path.join(d, "out.jsonl")
            with contextlib.redirect_stdout(open(os.devnull, "w")):
                code = bench.main(["--layout", layout, "--size", "small", "--nmat", "8",
                                   "--mode", mode, "--maps", "2", "--json", path])
            with open(path) as f:
                lines = [json.loads(line) for line in f]
        return code, lines

    def test_modes(self):
        for mode, layout in (("host", "packed"), ("host_store", "dense"),
                             ("device_store", "packed"), ("device_store", "dense")):
            with self.subTest(mode=mode, layout=layout):
                code, lines = self._run(mode, layout)
                summary = lines[-1]
                self.assertEqual((code, summary["error"]), (0, None), summary.get("traceback"))
                maps = [r for r in lines if r["kind"] == "map"]
                self.assertEqual([r["warmup"] for r in maps], [True, False, False])
                self.assertEqual(summary["maps_run"], 3)
                self.assertEqual(len(summary["map_s"]), 2)
                self.assertEqual((summary["placement"], summary["compute"]), self.WANT[mode])
                self.assertEqual(summary["layout_selected"],
                                 "sz_packed" if layout == "packed" else "dense")
                for ph in MAP_PHASES:
                    self.assertGreater(summary["phase_median_s"][ph], 0.0, ph)
                moved = summary["transfer_measured_per_map_bytes"]
                if mode == "host":
                    self.assertIsNone(summary["transfer_estimate"])
                    self.assertIsNone(summary["transfer_estimate_bytes"])
                    self.assertEqual(moved, {"h2d": 0, "d2h": 0})
                else:
                    est = summary["transfer_estimate_bytes"]
                    line = summary["transfer_estimate"]
                    for k in ("h2d", "d2h"):
                        self.assertAlmostEqual(line[k + "_gib"], est[k] / 2 ** 30, places=4)
                        self.assertLessEqual(moved[k], est[k], k)
                    self.assertGreater(moved["d2h"], 0)
                    self.assertEqual(moved["h2d"] > 0, mode == "host_store")

    def test_help_states_the_thread_requirement(self):
        """The script neither sets nor checks OPENBLAS_NUM_THREADS: the help
        states it as a requirement on the caller."""
        import io
        bench = _bench_module()
        out = io.StringIO()
        with contextlib.redirect_stdout(out), self.assertRaises(SystemExit):
            bench.main(["--help"])
        text = " ".join(out.getvalue().split())
        self.assertIn("For the GPU arms set OPENBLAS_NUM_THREADS=1; for the host arm set it to "
                      "the physical core count.", text)

    def test_error_is_a_json_line(self):
        """A device mode without CuPy ends with an error line and exit code
        1."""
        import json
        import tempfile
        bench = _bench_module()
        with tempfile.TemporaryDirectory() as d, \
                mock.patch("hwave.solver.backend._import_cupy",
                           side_effect=ImportError("no cupy (test)")):
            path = os.path.join(d, "out.jsonl")
            with contextlib.redirect_stdout(open(os.devnull, "w")):
                code = bench.main(["--layout", "packed", "--size", "small", "--nmat", "8",
                                   "--mode", "device_store", "--maps", "1", "--json", path])
            with open(path) as f:
                last = json.loads(f.readlines()[-1])
        self.assertEqual(code, 1)
        self.assertEqual(last["error"], "ImportError: no cupy (test)")


if __name__ == "__main__":
    unittest.main()
