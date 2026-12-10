"""The spin-orbital bond FLEX map and the archive pass on the device
(``flex_so_bond.so_bond_flex_map(..., xp=...)``,
``flex_so_bond.so_bond_archive_pass(..., xp=...)``), CPU-only.

Two fakes of CuPy:

* the STRICT fake (``tests/strict_device.py``): its arrays are not
  ``ndarray``s and any numpy function reaching one raises, so every device
  branch reached here calls the array module only (``TestStrictMap``,
  ``TestStrictArchive``);
* the ACCOUNTING fake (``tests/fake_device.py``): ``ndarray`` subclasses
  with recorded transfers; the device map equals the host map
  (``TestMapOnFakeDevice``).

``TestDeviceContext`` pins the device context (one transfer per input, the
out-of-memory diagnostic, the release of the cached device index arrays)
and ``TestPrivateContracts`` the private helpers of the non-spin-orbital
code this path relies on.

The S_z-packed rows that need a packed store on the device (or a packed
host store feeding device batches) use small test doubles of the store
here (``_DevicePackedStore``, ``_StagedPackedStore``): the device-resident
packed store itself is tested with its own module.

Tests must run from the repository root.
"""
import functools
import inspect
import logging
import unittest
from unittest import mock

import numpy as np

from hwave.solver import backend, bond_channels, flex_bond, flex_so_bond, so_bond, staging
from hwave.solver.so_bond import (PackedArrays, PackedBondBlockStore, plan_so_bond,
                                  select_layout, slot_geometry, so_bond_topology, so_bond_vertex,
                                  sz_sector_map)
from hwave.solver.so_records import compile_interaction
from tests import fake_device
from tests.so_bond_fixtures import C1A_NMAT_FAST, NOCAP, PB_TABLES_SZ, c1a_green
from tests.so_bond_oracles import CELL, FIXTURE_II, FIXTURE_SZ_RING
from tests.strict_device import allow_numpy, is_device, strict_fake_cupy

NMAT = C1A_NMAT_FAST
NB = 3
NUMPY2 = int(np.__version__.split(".")[0]) >= 2
#: a device map against the host map (the same numpy arithmetic): bitwise on
#: numpy 2, this bound on numpy 1.26 (its batched products are not run-to-run
#: reproducible, see tests/test_flex_so_bond_map.py)
TOL = 1e-14
COND_TOL = bond_channels._BOND_COND_FLOOR

DENSE = ("II", FIXTURE_II, "fx", "dense")
PACKED = ("S_z ring", FIXTURE_SZ_RING, ("pb", False), "sz_packed")


def _tables(fx, key):
    return fx.tables_dict if key == "fx" else PB_TABLES_SZ[key[1]]


@functools.lru_cache(maxsize=None)
def _setup(case, compute="host", placement="host", keep_chi=False):
    """``(plan, gamma_b, geom, sector_map)`` of a case (consumer
    ``flex_scf``, ``nb = 3``)."""
    _, fx, key, layout = case
    c = compile_interaction(_tables(fx, key), fx.norb_phys)
    topo = so_bond_topology(c, CELL)
    geom = slot_geometry(topo, fx.spatial_shape)
    reason, sm = None, None
    if layout == "sz_packed":
        selected, reason = select_layout(c, fx.transfer_dict, override="auto")
        assert selected == "sz_packed", reason
        sm = sz_sector_map(topo, fx.nd)
    B = len(topo.delta_r)
    kw = dict(nmat=NMAT, nvol=fx.nvol, B=B, nd=fx.nd, consumers=("flex_scf",), caps=NOCAP,
              layout=layout, layout_reason=reason, nb=NB, keep_chi=keep_chi)
    if compute == "device":
        dres, dext = flex_so_bond.flex_so_bond_device_rows(nmat=NMAT, nvol=fx.nvol, nd=fx.nd,
                                                           B=B, layout=layout)
        kw.update(compute="device", placement_request=placement, device_resident_rows=dres,
                  device_extra_rows=dext)
    plan = plan_so_bond(**kw)
    gamma = so_bond_vertex(c, topo, fx.spatial_shape, plan=plan)
    return plan, gamma, geom, sm


def _green(case):
    _, fx, _, layout = case
    g = c1a_green(fx, "band", NMAT)
    if layout == "sz_packed":
        n = fx.norb_phys
        g[..., :n, n:] = 0
        g[..., n:, :n] = 0
    return np.ascontiguousarray(g)[None].copy()


def _tail(case):
    return 0.25 * _green(case)


def _host_map(case, tail=None, **kw):
    plan, gamma, geom, sm = _setup(case)
    g = _green(case)
    gs = g if tail is None else g - tail
    with so_bond.open_store(plan, sm) as st:
        return flex_so_bond.so_bond_flex_map(st, gamma, g, gs, tail, case[1].beta, geom,
                                             plan=plan, cond_tol=COND_TOL, workers=1, **kw)


def _dense_store(plan, xp):
    return flex_bond.BondBlockStore(plan.nslices, plan.nvol, plan.ND, plan.nd ** 2, plan.slots,
                                    dict(plan.aliases), xp=xp)


def _device_map(case, xp, placement, tail=None, **kw):
    """The device map of a dense case on the fake module ``xp``."""
    plan, gamma, geom, _ = _setup(case, "device", placement)
    g = _green(case)
    gs = g if tail is None else g - tail
    gd, gsd = xp.asarray(g), xp.asarray(gs)
    with flex_so_bond.SOBondDeviceContext(xp, gamma, tail) as ctx, \
            _dense_store(plan, xp if placement == "device" else np) as st:
        res = flex_so_bond.so_bond_flex_map(st, ctx.gamma_b, gd, gsd, ctx.green0_tail,
                                            case[1].beta, geom, plan=plan, cond_tol=COND_TOL,
                                            workers=1, xp=xp, gamma_b_host=ctx.gamma_b_host,
                                            **kw)
    return res


def _same(tc, got, want, what):
    got = backend.to_host(got) if not isinstance(got, np.ndarray) or is_device(got) else got
    got = np.asarray(got)
    if NUMPY2:
        np.testing.assert_array_equal(got, want, err_msg=what)
    else:
        scale = max(1.0, float(np.max(np.abs(want))))
        tc.assertLessEqual(float(np.max(np.abs(got - want))), TOL * scale, what)


def _same_float(tc, a, b, what="cond_min"):
    if NUMPY2:
        tc.assertEqual(a, b, what)
    else:
        tc.assertAlmostEqual(a, b, delta=TOL * max(1.0, abs(b)), msg=what)


def _same_pole(tc, a, b):
    tc.assertEqual(a[2], b[2])
    tc.assertEqual(a[0][1], b[0][1])
    tc.assertAlmostEqual(a[0][0], b[0][0], delta=TOL * max(1.0, abs(b[0][0])))


class _DevicePackedStore(PackedBondBlockStore):
    """A test double of a DEVICE S_z-packed store (slots on ``xp``) with
    the frequency-batch part of the store protocol."""

    def __init__(self, plan, sm, xp):
        super().__init__(plan.nslices, plan.nvol, sm, plan.slots, dict(plan.aliases))
        self._arrays = {n: tuple(xp.zeros(b.shape, dtype=b.dtype) for b in blocks)
                        for n, blocks in self._arrays.items()}
        self.xp = xp
        self.resident = "device"

    def get_freq_batch_on(self, name, l0, l1, xp):
        assert xp is self.xp
        return self.get_freq_batch(name, l0, l1)


class _StagedPackedStore(PackedBondBlockStore):
    """A test double of the HOST S_z-packed store under device compute:
    device batches through a pinned stager, sector block by sector block."""

    def __init__(self, plan, sm):
        super().__init__(plan.nslices, plan.nvol, sm, plan.slots, dict(plan.aliases))
        self._stager = None

    def stager(self, xp_dev):
        if self._stager is None:
            self._stager = staging.PinnedStager(xp_dev)
        return self._stager

    def get_freq_batch_on(self, name, l0, l1, xp):
        b = self.get_freq_batch(name, l0, l1)
        if xp is None or xp is np:
            return b
        st = self.stager(xp)
        return PackedArrays(b.sector_map, tuple(st.to_device(x) for x in b.blocks))


def _filled_host_slot(case, keep_chi=True):
    """The host ``chibar`` slot of a case's bubble (dense array or packed)."""
    plan, gamma, geom, sm = _setup(case, keep_chi=keep_chi)
    g = _green(case)
    with so_bond.open_store(plan, sm) as st:
        so_bond.so_bond_bubble(g, None, case[1].beta, geom, tuple(geom.spatial_shape),
                               plan=plan, freq="all", sink=st)
        slot = st.detach("chibar")
    if isinstance(slot, PackedArrays):
        return PackedArrays(slot.sector_map, tuple(b.copy() for b in slot.blocks))
    return slot.copy()


def _store_with(case, slot, xp, placement):
    """A store of the device plan holding ``slot`` in ``chibar``: on ``xp``
    (placement device) or on the host (placement host)."""
    plan, _, _, sm = _setup(case, "device", placement, True)
    if case[3] == "dense":
        st = _dense_store(plan, xp if placement == "device" else np)
        st.put_freq_batch("chibar", 0, plan.nmat, slot if placement == "host"
                          else xp.asarray(slot))
        return st
    if placement == "device":
        st = _DevicePackedStore(plan, sm, xp)
        for d, b in zip(st._arrays["chibar"], slot.blocks):
            d[...] = xp.asarray(b)
        return st
    st = _StagedPackedStore(plan, sm)
    st.put_freq_batch("chibar", 0, plan.nmat, slot)
    return st


def _no_device_to_dense(test):
    """``PackedArrays.to_dense`` never runs on a device array in the FLEX
    path (it would cache an extra index array on the device)."""
    real = PackedArrays.to_dense

    def guarded(self, out=None):
        test.assertIs(self.xp, np, "PackedArrays.to_dense on the device")
        return real(self, out=out)
    return mock.patch.object(PackedArrays, "to_dense", guarded)


# ---------------------------------------------------------------------------
# Strict fake
# ---------------------------------------------------------------------------

class TestStrictArchive(unittest.TestCase):
    """``_dress_batch_step`` (the one device batch operation of the map and
    of the archive pass) and ``_archive_put`` in strict mode."""

    def test_dress_batch_step_archive_mode(self):
        for case in (DENSE, PACKED):
            slot = _filled_host_slot(case)
            plan_h, gamma, geom, sm = _setup(case, keep_chi=True)
            shape = tuple(geom.spatial_shape)
            for placement in ("device", "host"):
                plan = _setup(case, "device", placement, True)[0]
                with strict_fake_cupy() as xp, _no_device_to_dense(self):
                    st = _store_with(case, slot, xp, placement)
                    gd = so_bond.on_module(gamma, xp)
                    for l0 in range(0, NMAT, NB):
                        l1 = min(l0 + NB, NMAT)
                        with self.subTest(case=case[0], placement=placement, l0=l0):
                            X = (slot[l0:l1] if case[3] == "dense" else PackedArrays(
                                sm, tuple(b[l0:l1] for b in slot.blocks)))
                            want_pole = None
                            if l0 <= NMAT // 2 < l1:
                                i = NMAT // 2 - l0
                                s = X[i] if case[3] == "dense" else PackedArrays(
                                    sm, tuple(b[i] for b in X.blocks))
                                want_pole = so_bond.static_pole_indicator(s, gamma, shape)
                            wdiag = {}
                            want = so_bond.so_bond_dress(X, gamma, plan=plan_h, l0=l0,
                                                         spatial_shape=shape,
                                                         cond_tol=COND_TOL, diagnostics=wdiag)
                            ctx = allow_numpy("host_index") if case[3] == "dense" \
                                else _Null()
                            pole_args = []
                            real_pole = so_bond.static_pole_indicator

                            def pole_spy(Xs, g, shp):
                                pole_args.append((Xs, g))
                                return real_pole(Xs, g, shp)
                            with ctx, mock.patch.object(so_bond, "static_pole_indicator",
                                                        pole_spy):
                                Xd, Y, diag, pole = flex_so_bond._dress_batch_step(
                                    st, gd, gamma, plan=plan, l0=l0, l1=l1, shape=shape,
                                    cond_tol=COND_TOL, guard_exact="always", xp=xp,
                                    l_static=NMAT // 2)
                            blocks = (Y,) if case[3] == "dense" else Y.blocks
                            wblocks = (want,) if case[3] == "dense" else want.blocks
                            for a, b in zip(blocks, wblocks):
                                self.assertTrue(is_device(a))
                                _same(self, xp.asnumpy(a), b, "Y")
                            _same_float(self, diag["cond_min"], wdiag["cond_min"])
                            self.assertGreater(diag["guard_exact_blocks"], 0)
                            self.assertEqual(diag["guard_blocks"], (l1 - l0) * plan.nvol)
                            if want_pole is None:
                                self.assertIsNone(pole)
                                self.assertEqual(pole_args, [])
                            else:
                                self.assertEqual(repr(pole), repr(want_pole))
                                # on the host, with the host vertex (no copy of it)
                                (Xs, g), = pole_args
                                self.assertIs(g, gamma)
                                for b in ((Xs,) if case[3] == "dense" else Xs.blocks):
                                    self.assertIs(type(b), np.ndarray)

    def test_dress_batch_step_bracket_index(self):
        """Under ``"decide"`` the bracket index of a batch is flattened over
        the map's grid, ``l * nvol + q``, in both layouts (the packed
        dressing reports it within the batch; the dense one already on the
        grid)."""
        for case in (DENSE, PACKED):
            slot = _filled_host_slot(case)
            plan_h, gamma, geom, sm = _setup(case, keep_chi=True)
            plan = _setup(case, "device", "device", True)[0]
            shape = tuple(geom.spatial_shape)
            l0, l1 = 3, 6
            with self.subTest(case=case[0]), strict_fake_cupy() as xp, \
                    allow_numpy("host_index"):
                st = _store_with(case, slot, xp, "device")
                gd = so_bond.on_module(gamma, xp)
                X = st.get_freq_batch("chibar", l0, l1)
                d = {}
                so_bond.so_bond_dress(X, gd, plan=plan, l0=l0, spatial_shape=shape,
                                      cond_tol=COND_TOL, diagnostics=d, guard_exact="decide")
                _, _, diag, _ = flex_so_bond._dress_batch_step(
                    st, gd, gamma, plan=plan, l0=l0, l1=l1, shape=shape, cond_tol=COND_TOL,
                    guard_exact="decide", xp=xp, l_static=NMAT // 2)
                br = diag["cond_min"]
                self.assertIsInstance(br, bond_channels.GuardBracket)
                local = d["cond_min"].index
                want = local if case[3] == "dense" else l0 * plan.nvol + local
                self.assertEqual(br.index, want)
                self.assertTrue(l0 * plan.nvol <= br.index < l1 * plan.nvol)
                self.assertEqual((diag["guard_exact_blocks"], diag["guard_blocks"]),
                                 (0, (l1 - l0) * plan.nvol))

    def test_archive_put_device_and_host_store(self):
        for case in (DENSE, PACKED):
            slot = _filled_host_slot(case)
            for placement in ("device", "host"):
                with self.subTest(case=case[0], placement=placement), \
                        strict_fake_cupy() as xp:
                    st = _store_with(case, slot, xp, placement)
                    if case[3] == "dense":
                        Y = xp.asarray(2.0 * slot[1:3])
                    else:
                        Y = PackedArrays(slot.sector_map,
                                         tuple(xp.asarray(2.0 * b[1:3]) for b in slot.blocks))
                    xp.reset()
                    flex_so_bond._archive_put(st, 1, 3, Y)
                    moved = list(xp.transfers)
                    got = st.get_freq_batch("chibar", 0, NMAT)
                    gblocks = (got,) if case[3] == "dense" else got.blocks
                    sblocks = (slot,) if case[3] == "dense" else slot.blocks
                    for g, s in zip(gblocks, sblocks):
                        self.assertEqual(is_device(g), placement == "device")
                        g = xp.asnumpy(g) if is_device(g) else g
                        np.testing.assert_array_equal(g[1:3], 2.0 * s[1:3])
                        np.testing.assert_array_equal(g[3:], s[3:])
                        np.testing.assert_array_equal(g[:1], s[:1])
                    if placement == "host":
                        # through the store's pinned staging: no plain asnumpy
                        self.assertGreater(st.stager(xp).chunks, 0)
                        self.assertGreater(len(xp.pinned_allocs), 0)
                        self.assertTrue(moved and all(t[0] == "d2h" for t in moved))
                    else:
                        self.assertEqual(moved, [])

    def test_archive_put_packed_host_store_without_stager(self):
        """A packed host store with no stager receives the batch through
        ``so_bond.on_module`` (one device-to-host copy per sector block)."""
        slot = _filled_host_slot(PACKED)
        plan, _, _, sm = _setup(PACKED, "device", "host", True)
        with strict_fake_cupy() as xp, PackedBondBlockStore(
                plan.nslices, plan.nvol, sm, plan.slots, dict(plan.aliases)) as st:
            Y = PackedArrays(sm, tuple(xp.asarray(3.0 * b[0:2]) for b in slot.blocks))
            xp.reset()
            flex_so_bond._archive_put(st, 0, 2, Y)
            self.assertEqual([t[0] for t in xp.transfers], ["d2h"] * 3)
            for g, s in zip(st.get_freq_batch("chibar", 0, 2).blocks, slot.blocks):
                np.testing.assert_array_equal(g, 3.0 * s[0:2])


class TestStrictMap(unittest.TestCase):

    def test_map_dense_device_store(self):
        """The whole dense device map in strict mode on a device store,
        equal to the host map. Non-spin-orbital code it calls and that is
        not edited here needs two allowances, named by the call:

        * ``bond_channels.resolve_conditioning_guard`` gathers the exact
          blocks with a host index (``mat_flat[idx]``, admitted by CuPy
          with an implicit index copy): ``"host_index"``;
        * ``flex_bond.assemble_bubble`` checks each pair block with
          ``bool(xp.all(xp.isfinite(block)))`` (a one-flag device-to-host
          copy, as on CuPy): ``"__bool__"``."""
        want = _host_map(DENSE)
        with strict_fake_cupy() as xp, allow_numpy("host_index", "__bool__"), \
                _no_device_to_dense(self):
            got = _device_map(DENSE, xp, "device")
            self.assertTrue(is_device(got.sigma_fluct))
            sigma = xp.asnumpy(got.sigma_fluct)
        _same(self, sigma, want.sigma_fluct, "sigma")
        _same(self, got.chi0_c0, want.chi0_c0, "chi0_c0")
        _same(self, got.chi_c0, want.chi_c0, "chi_c0")
        _same_float(self, got.cond_min, want.cond_min)
        _same_pole(self, got.pole, want.pole)

    def test_archive_conversion_strict(self):
        for case in (DENSE, PACKED):
            slot = _filled_host_slot(case)
            plan_h, gamma, _, sm = _setup(case, keep_chi=True)
            with self.subTest(case=case[0]), strict_fake_cupy() as xp, \
                    _no_device_to_dense(self):
                st = _store_with(case, slot, xp, "device")
                if case[3] == "dense":
                    st_stager = st
                else:
                    st_stager = _StagedPackedStore(plan_h, sm)
                    st.stager = st_stager.stager
                chi_w = st.detach("chibar")
                xp.reset()
                pay = flex_so_bond.host_archive_payload(chi_w, gamma, {"x": 1}, store=st)
                got = (pay.chi_w,) if case[3] == "dense" else pay.chi_w.blocks
                want = (slot,) if case[3] == "dense" else slot.blocks
                for g, w in zip(got, want):
                    self.assertIs(type(g), np.ndarray)
                    self.assertTrue(g.flags.c_contiguous)
                    np.testing.assert_array_equal(g, w)
                self.assertIs(pay.gamma_b, gamma)
                self.assertEqual(pay.pole_members, {"x": 1})
                self.assertTrue(xp.transfers)
                self.assertTrue(all(t[0] == "d2h" for t in xp.transfers))
                self.assertGreater(len(xp.pinned_allocs), 0)    # through the stager


# ---------------------------------------------------------------------------
# Accounting fake
# ---------------------------------------------------------------------------

class TestMapOnFakeDevice(unittest.TestCase):

    def test_one_map_dense(self):
        want = _host_map(DENSE)
        for placement in ("device", "host"):
            with self.subTest(placement=placement), fake_device.fake_cupy() as xp:
                got = _device_map(DENSE, xp, placement)
                _same(self, xp.asnumpy(got.sigma_fluct), want.sigma_fluct, "sigma")
                _same(self, got.chi0_c0, want.chi0_c0, "chi0_c0")
                _same(self, got.chi_c0, want.chi_c0, "chi_c0")
                _same_float(self, got.cond_min, want.cond_min)
                self.assertIsNone(got.sigma_min_sector)
                _same_pole(self, got.pole, want.pole)

    def test_tail_on_device(self):
        tail = _tail(DENSE)
        want = _host_map(DENSE, tail=tail)
        with fake_device.fake_cupy() as xp:
            got = _device_map(DENSE, xp, "device", tail=tail)
            _same(self, xp.asnumpy(got.sigma_fluct), want.sigma_fluct, "sigma")
            _same(self, got.chi0_c0, want.chi0_c0, "chi0_c0")
            # the host tail with a device Green function is refused by the bubble
            plan, gamma, geom, _ = _setup(DENSE, "device", "device")
            g = xp.asarray(_green(DENSE))
            with _dense_store(plan, xp) as st, self.assertRaises(ValueError) as cm:
                flex_so_bond.so_bond_flex_map(st, xp.asarray(gamma), g, g, tail, DENSE[1].beta,
                                              geom, plan=plan, cond_tol=COND_TOL, xp=xp,
                                              gamma_b_host=gamma)
            self.assertIn("green0_tail lives on numpy", str(cm.exception))

    def test_host_buffers(self):
        plan = _setup(DENSE, "device", "device")[0]
        P = plan.nd ** 2
        shape = (NMAT, plan.nvol, P, P)
        c0, c1 = np.empty(shape, np.complex128), np.empty(shape, np.complex128)
        with fake_device.fake_cupy() as xp:
            got = _device_map(DENSE, xp, "device", chi0_out=c0, chi_out=c1)
            self.assertIs(got.chi0_c0, c0)
            self.assertIs(got.chi_c0, c1)
            self.assertIs(type(got.chi0_c0), np.ndarray)

    def test_residency(self):
        with fake_device.fake_cupy() as xp:
            got = _device_map(DENSE, xp, "device")
            self.assertTrue(fake_device.is_device(got.sigma_fluct))
            for name in ("chi0_c0", "chi_c0"):
                self.assertIs(type(getattr(got, name)), np.ndarray, name)
            entry, per_sector, worst = got.pole
            for v in entry:
                self.assertFalse(fake_device.is_device(v))
            self.assertIsInstance(got.cond_min, float)

    def test_device_buffer_refused(self):
        plan = _setup(DENSE, "device", "device")[0]
        P = plan.nd ** 2
        with strict_fake_cupy() as sx, allow_numpy("host_index", "__bool__"):
            dev = sx.zeros((NMAT, plan.nvol, P, P), dtype=np.complex128)
            with self.assertRaises(ValueError) as cm:
                _device_map(DENSE, sx, "device", chi_out=dev)
            self.assertIn("chi_out must be a complex128 array", str(cm.exception))

    def test_decide_brackets_and_diagnostics(self):
        want = _host_map(DENSE)
        with fake_device.fake_cupy() as xp:
            diag = flex_so_bond.SOBondMapDiagnostics()
            got = _device_map(DENSE, xp, "device", guard_exact="decide", diagnostics=diag)
            _same(self, xp.asnumpy(got.sigma_fluct), want.sigma_fluct, "sigma")
            self.assertEqual(diag.guard_exact, "decide")
            plan = _setup(DENSE, "device", "device")[0]
            self.assertEqual(diag.guard_blocks, NMAT * plan.nvol)
            self.assertEqual(diag.guard_exact_blocks, 0)
            low, up, index = diag.cond_bracket
            self.assertTrue(np.isnan(got.cond_min))
            self.assertLessEqual(low, want.cond_min)
            self.assertLessEqual(want.cond_min, up)
            self.assertTrue(0 <= index < NMAT * plan.nvol)
            diag2 = flex_so_bond.SOBondMapDiagnostics()
            got2 = _device_map(DENSE, xp, "device", diagnostics=diag2)
            _same_float(self, got2.cond_min, want.cond_min)
            self.assertIsNone(diag2.cond_bracket)
            self.assertEqual(diag2.guard_blocks, NMAT * plan.nvol)
            self.assertTrue(0 < diag2.guard_exact_blocks <= diag2.guard_blocks)

    def test_svd_guard_method(self):
        """``guard_method = "svd"``: every guarded block is gathered to the
        host (no interval), with the host result."""
        want = _host_map(DENSE)
        with fake_device.fake_cupy() as xp, mock.patch.object(
                bond_channels, "bond_conditioning_interval",
                side_effect=AssertionError("no interval")):
            diag = flex_so_bond.SOBondMapDiagnostics()
            got = _device_map(DENSE, xp, "device", guard_method="svd", diagnostics=diag)
        _same(self, got.chi_c0, want.chi_c0, "chi_c0")
        _same_float(self, got.cond_min, want.cond_min)
        self.assertEqual(diag.guard_exact_blocks, diag.guard_blocks)

    def test_archive_pass_on_device(self):
        plan_h, gamma, geom, sm = _setup(DENSE, keep_chi=True)
        g = _green(DENSE)
        with so_bond.open_store(plan_h, sm) as st:
            want = flex_so_bond.so_bond_archive_pass(st, gamma, g, None, DENSE[1].beta, geom,
                                                     plan=plan_h, cond_tol=COND_TOL)
            want_slot = st.detach("chibar")
        for placement in ("device", "host"):
            plan = _setup(DENSE, "device", placement, True)[0]
            with self.subTest(placement=placement), fake_device.fake_cupy() as xp, \
                    flex_so_bond.SOBondDeviceContext(xp, gamma) as ctx, \
                    _dense_store(plan, xp if placement == "device" else np) as st:
                got = flex_so_bond.so_bond_archive_pass(
                    st, ctx.gamma_b, xp.asarray(g), None, DENSE[1].beta, geom, plan=plan,
                    cond_tol=COND_TOL, xp=xp, gamma_b_host=ctx.gamma_b_host)
                _same_float(self, got.cond_min, want.cond_min)
                _same_pole(self, got.pole, want.pole)
                pay = flex_so_bond.host_archive_payload(st.detach("chibar"), ctx.gamma_b_host,
                                                        {}, store=st)
                self.assertIs(type(pay.chi_w), np.ndarray)
                _same(self, pay.chi_w, want_slot, "chi_w")
                with self.assertRaises(ValueError):
                    flex_so_bond.so_bond_archive_pass(
                        st, ctx.gamma_b, xp.asarray(g), None, DENSE[1].beta, geom, plan=plan,
                        cond_tol=COND_TOL, xp=xp)                  # no gamma_b_host

    def test_archive_payload_precondition(self):
        slot = _filled_host_slot(DENSE)
        _, gamma, _, _ = _setup(DENSE)
        with fake_device.fake_cupy() as xp, _dense_store(_setup(DENSE)[0], np) as st:
            dev_gamma = xp.asarray(gamma)
            cases = {
                "gamma_b: a cupy array": (slot, dev_gamma),
                "chi_w: not C-contiguous": (np.asfortranarray(slot), gamma),
                "chi_w: dtype complex64": (slot.astype(np.complex64), gamma),
                "gamma_b: a list": (slot, gamma.tolist()),
            }
            for what, (chi_w, g) in cases.items():
                with self.subTest(what=what):
                    with self.assertRaises(ValueError) as cm:
                        flex_so_bond.host_archive_payload(chi_w, g, {}, store=st)
                    self.assertEqual(str(cm.exception), flex_so_bond.T_PAYLOAD.format(
                        member=what.split(": ")[0], what=what.split(": ")[1]))
            # a stager that would hand back a device array is caught after it
            with mock.patch.object(backend, "to_host", lambda a: a):
                with self.assertRaises(ValueError) as cm:
                    flex_so_bond.host_archive_payload(xp.asarray(slot), gamma, {},
                                                      store=object())
                self.assertIn("chi_w: a cupy array", str(cm.exception))
            # packed: a sector block is named
            pslot = _filled_host_slot(PACKED)
            bad = PackedArrays(pslot.sector_map, (pslot.blocks[0],
                                                  np.asfortranarray(pslot.blocks[1]),
                                                  pslot.blocks[2]))
            with self.assertRaises(ValueError) as cm:
                flex_so_bond.host_archive_payload(bad, _setup(PACKED)[1], {}, store=st)
            self.assertIn("chi_w@+1: not C-contiguous", str(cm.exception))
            # the accepted payload
            pay = flex_so_bond.host_archive_payload(xp.asarray(slot), gamma, {"p": 1},
                                                    store=st)
            self.assertIs(type(pay.chi_w), np.ndarray)
            np.testing.assert_array_equal(pay.chi_w, slot)


# ---------------------------------------------------------------------------
# The device context and the private contracts
# ---------------------------------------------------------------------------

class TestDeviceContext(unittest.TestCase):

    def test_one_transfer_each_and_release(self):
        for case in (DENSE, PACKED):
            _, gamma, _, _ = _setup(case)
            tail = _tail(case)
            with self.subTest(case=case[0]), strict_fake_cupy() as xp:
                with flex_so_bond.SOBondDeviceContext(xp, gamma, tail) as ctx:
                    n_g = 1 if case[3] == "dense" else 3
                    self.assertEqual(len(xp.transfers), n_g + 1)
                    self.assertTrue(all(t[0] == "h2d" for t in xp.transfers))
                    self.assertIs(ctx.gamma_b_host, gamma)
                    gd = ctx.gamma_b
                    for b in ((gd,) if case[3] == "dense" else gd.blocks):
                        self.assertTrue(is_device(b))
                    self.assertTrue(is_device(ctx.green0_tail))
                    if case[3] == "sz_packed":
                        so_bond.channel0_block(gd)           # fills the index cache
                self.assertTrue(ctx.released)
                with self.assertRaises(RuntimeError):
                    ctx.gamma_b
                self.assertEqual(so_bond.release_device_indices(xp), 0)
            with strict_fake_cupy() as xp:
                ctx = flex_so_bond.SOBondDeviceContext(xp, gamma)
                self.assertIsNone(ctx.green0_tail)
                ctx.release()
            ctx = flex_so_bond.SOBondDeviceContext(np, gamma, tail)
            self.assertIs(ctx.gamma_b, gamma)
            self.assertIs(ctx.green0_tail, tail)

    def test_release_drops_the_cached_indices(self):
        _, gamma, _, _ = _setup(PACKED)
        with strict_fake_cupy() as xp:
            ctx = flex_so_bond.SOBondDeviceContext(xp, gamma)
            so_bond.channel0_block(ctx.gamma_b)
            so_bond.p_b(ctx.gamma_b, PACKED[1].nd)
            seen = []
            real = so_bond.release_device_indices

            def spy(m):
                seen.append(real(m))
                return seen[-1]
            with mock.patch.object(so_bond, "release_device_indices", spy):
                ctx.release()
            self.assertEqual(len(seen), 1)
            self.assertGreater(seen[0], 0)
            xp.reset()
            so_bond.channel0_block(so_bond.on_module(gamma, xp))
            self.assertTrue(any(len(t[1]) == 1 for t in xp.transfers))   # re-transferred

    def test_oom_diagnostic(self):
        _, gamma, _, _ = _setup(DENSE)
        with fake_device.fake_cupy() as xp:
            err = xp.cuda.memory.OutOfMemoryError("no memory")
            with mock.patch.object(xp, "asarray", side_effect=err), \
                    self.assertLogs("hwave.solver.flex_so_bond", logging.ERROR) as logs, \
                    self.assertRaises(MemoryError):
                flex_so_bond.SOBondDeviceContext(xp, gamma)
        self.assertIn('failed in the "device context" phase (Gamma_B and the tail; device '
                      'pool used 0.000 GiB): no memory', logs.output[0])


class TestDevicePlanRequire(unittest.TestCase):

    def test_device_rows_satisfy_require(self):
        """Under device compute the bubble's pair block, the dressing batch
        and (placement device) the slot are device rows; the helpers'
        boundary checks accept them there."""
        for case in (DENSE, PACKED):
            for placement in ("device", "host"):
                plan = _setup(case, "device", placement)[0]
                with self.subTest(case=case[0], placement=placement):
                    host_names = {n for _, n, _ in plan.rows}
                    dev_names = {n for _, n, _ in plan.device_rows}
                    self.assertNotIn("dress_batch", host_names)
                    self.assertIn("dress_batch", dev_names)
                    plan.require("so_bond_dress", nvol=plan.nvol, ND=plan.ND, batch=1,
                                 layout=case[3])
                    plan.require("so_bond_bubble", freq="all", nvol=plan.nvol, B=plan.B,
                                 nd=plan.nd, ND=plan.ND, layout=case[3], nmat=plan.nmat,
                                 placement=placement, slots=plan.slots)
        host = _setup(DENSE)[0]
        self.assertEqual(host.device_rows, ())


class TestPrivateContracts(unittest.TestCase):
    """The private helpers of the non-spin-orbital code the device map relies
    on: a change of their signature or behaviour must show here."""

    def test_cond_min(self):
        self.assertEqual(str(inspect.signature(flex_bond._CondMin)), "()")
        GB = bond_channels.GuardBracket
        c = flex_bond._CondMin()
        self.assertEqual(c.result(), (np.inf, None))
        c.add(None)
        c.add(0.5)
        c.add(0.3)
        self.assertEqual(c.result(), (0.3, None))
        c.add(GB(low=0.4, up=0.9, index=7, n_blocks=3))
        self.assertEqual(c.result(), (0.3, None))                 # exact below every bracket
        c.add(GB(low=0.1, up=0.2, index=11, n_blocks=3))
        r = c.result()
        self.assertTrue(np.isnan(r[0]))
        self.assertEqual(r[1], (0.1, 0.2, 11))
        c = flex_bond._CondMin()
        c.add(0.15)
        c.add(GB(low=0.1, up=0.2, index=4, n_blocks=3))
        r = c.result()
        self.assertTrue(np.isnan(r[0]))
        self.assertEqual(r[1], (0.1, 0.15, None))

    def test_resolve_guard_method(self):
        f = bond_channels._resolve_guard_method
        self.assertEqual(str(inspect.signature(f)), "(guard_method, xp, dtype)")
        fake = object()
        self.assertEqual(f("auto", np, np.complex128), "svd")
        self.assertEqual(f("auto", fake, np.complex128), "interval")
        self.assertEqual(f("auto", fake, np.complex64), "svd")
        self.assertEqual(f("svd", fake, np.complex128), "svd")
        self.assertEqual(f("interval", np, np.complex128), "interval")

    def test_conditioning_refusal(self):
        f = bond_channels._conditioning_refusal
        self.assertEqual(str(inspect.signature(f)), "(name, score, cond_tol, Ny, Nz)")
        e = f("spinful", (1e-5, 7, 2e-5, 1e-5, 3e-5, 1.5), 1e-3, 2, 2)
        self.assertIsInstance(e, bond_channels.BondConditioningError)
        self.assertEqual((e.iq, e.q, e.worst, e.cond_tol), (7, (1, 1, 1), 1e-5, 1e-3))
        self.assertIn("the spinful RPA denominator is singular", str(e))

    def test_dress_refusal_text(self):
        f = bond_channels._dress_refusal_text
        self.assertEqual(str(inspect.signature(f)), "(channel, l, nmat, q)")
        self.assertEqual(
            f("spinful", 3, 8, (1, 0, 2)),
            "dress_batch: the spinful RPA denominator is singular or nearly singular at "
            "bosonic Matsubara index -2 (grid index l=3) and q-point index (1, 0, 2); the "
            "bond path has entered the instability region. Reduce the interaction strength, "
            "raise the temperature, refine or reduce the q grid, or lower cond_tol "
            "deliberately.")


class _Null:
    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


if __name__ == "__main__":
    unittest.main()
