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

The FLEX entry with ``gpu = true`` (``save_results`` included):

* ``TestBackendAdmission`` -- ``flex_so_bond.admit_so_bond_flex_backend``
  on a prepared setup: the candidates, the batch floor of ``"auto"``, the
  host over-cap text, the device guard rows;
* ``TestAdmissionStages`` -- the provisional preflight and the one
  authoritative admission after the backend;
* ``TestEntryFakeDevice`` (accounting fake) -- the device run equals the
  host run (one map, converged), the run members, the archive, the decision
  lines, the guard mode per map, the numpy fallback;
* ``TestTransfersAndDigest`` -- the recorded transfers within the logged
  estimates, the streamed per-map digest;
* ``TestOutOfMemoryFallback`` -- the fallback to the host store when the
  device store cannot be allocated;
* ``TestStrictEntry`` -- the whole entry under the strict fake, both layouts
  and placements.

The stores are the production ones (``so_bond.open_store(plan, sector_map,
xp=...)``): the dense ``flex_bond.BondBlockStore`` and the S_z-packed
``so_bond.PackedBondBlockStore``, on the device (placement device) or on the
host with a pinned stager (placement host, device compute). The packed store
on the device is pinned by ``TestStrictPackedStore`` (strict) and
``TestPackedStoreDevice`` (accounting).

Tests must run from the repository root.
"""
import contextlib
import functools
import gc
import inspect
import logging
import os
import types
import unittest
import weakref
from unittest import mock

import numpy as np

from hwave.solver import backend, bond_channels, flex_bond, flex_so_bond, so_bond
from hwave.solver.so_bond import (PackedArrays, PackedBondBlockStore, plan_so_bond,
                                  select_layout, slot_geometry, so_bond_topology, so_bond_vertex,
                                  sz_sector_map)
from hwave.solver.so_records import compile_interaction
from tests import fake_device
from tests import so_bond_flex_fixtures as X
from tests.so_bond_fixtures import (C1A_NMAT_FAST, NOCAP, PB_TABLES_SZ, c1a_green, exact,
                                   random_packed)
from tests.so_bond_oracles import CELL, FIXTURE_II, FIXTURE_SZ_RING
from tests.strict_device import allow_numpy, is_device, strict_fake_cupy
from tests.test_so_bond_packed import PAIR_REFUSAL

NMAT = C1A_NMAT_FAST
NB = 3
NUMPY2 = int(np.__version__.split(".")[0]) >= 2
#: a device map against the host map (the same numpy arithmetic): bitwise on
#: numpy 2, this bound on numpy 1.26 (its batched products are not run-to-run
#: reproducible, see tests/test_flex_so_bond_map.py)
TOL = 1e-14
COND_TOL = bond_channels._BOND_COND_FLOOR
#: the smallest relative miss a mutation must cause
MISS = 1e-3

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


def _device_map(case, xp, placement, tail=None, store_spy=None, **kw):
    """The device map of a case on the fake module ``xp`` with the
    production store of the plan (``so_bond.open_store``): on ``xp``
    (placement device) or on the host (placement host). ``store_spy(st)``
    is called with the open store before the map."""
    plan, gamma, geom, sm = _setup(case, "device", placement)
    g = _green(case)
    gs = g if tail is None else g - tail
    gd, gsd = xp.asarray(g), xp.asarray(gs)
    with flex_so_bond.SOBondDeviceContext(xp, gamma, tail) as ctx, \
            so_bond.open_store(plan, sm, xp=xp) as st:
        if store_spy is not None:
            store_spy(st)
        res = flex_so_bond.so_bond_flex_map(st, ctx.gamma_b, gd, gsd, ctx.green0_tail,
                                            case[1].beta, geom, plan=plan, cond_tol=COND_TOL,
                                            workers=1, xp=xp, gamma_b_host=ctx.gamma_b_host,
                                            **kw)
    return res


@contextlib.contextmanager
def _released_indices():
    """Record ``(bytes, keys)`` of every ``so_bond.release_device_indices``
    call (the device context's release) while active."""
    seen = []
    real = so_bond.release_device_indices

    def spy(xp):
        keys = _cached_bytes(xp)[1]
        seen.append((real(xp), keys))
        return seen[-1][0]
    with mock.patch.object(so_bond, "release_device_indices", spy):
        yield seen


def _cached_bytes(xp):
    """``(bytes, keys)`` of the device index arrays cached on ``xp`` (all
    sector maps)."""
    total, keys = 0, []
    for per_map in list(so_bond._DEVICE_INDEX.values()):
        for key, hit in per_map.items():
            if hit[0] is xp:
                total += int(hit[2].nbytes)
                keys.append(key)
    return total, keys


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
    """The pole indicator runs on the host on identical host inputs: bitwise
    on numpy 2 (every field), the entry within ``TOL`` on numpy 1.26."""
    if NUMPY2:
        tc.assertEqual(repr(a), repr(b))
        return
    tc.assertEqual(a[2], b[2])
    tc.assertEqual(a[0][1], b[0][1])
    tc.assertAlmostEqual(a[0][0], b[0][0], delta=TOL * max(1.0, abs(b[0][0])))


def _same_sectors(tc, got, want):
    tc.assertEqual((got.sigma_min_sector, got.sigma_max_sector),
                   (want.sigma_min_sector, want.sigma_max_sector))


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
    """The production store of the device plan holding ``slot`` in
    ``chibar``: on ``xp`` (placement device) or on the host (placement
    host)."""
    plan, _, _, sm = _setup(case, "device", placement, True)
    st = so_bond.open_store(plan, sm, xp=xp)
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

    def test_archive_put_through_the_store(self):
        """``_archive_put`` is the store's ``put_freq_batch`` in both layouts
        and both placements (no bypass), so the store's own validation
        applies to a device batch going into a host store."""
        for case in (DENSE, PACKED):
            slot = _filled_host_slot(case)
            for placement in ("device", "host"):
                with self.subTest(case=case[0], placement=placement), \
                        strict_fake_cupy() as xp:
                    st = _store_with(case, slot, xp, placement)
                    if case[3] == "dense":
                        Y = xp.asarray(slot[0:2])
                    else:
                        Y = PackedArrays(slot.sector_map,
                                         tuple(xp.asarray(b[0:2]) for b in slot.blocks))
                    calls = []
                    real = st.put_freq_batch

                    def spy(name, l0, l1, batch):
                        calls.append((name, l0, l1, batch))
                        return real(name, l0, l1, batch)
                    with mock.patch.object(st, "put_freq_batch", spy):
                        flex_so_bond._archive_put(st, 0, 2, Y)
                    self.assertEqual(len(calls), 1)
                    self.assertEqual(calls[0][:3], ("chibar", 0, 2))
                    self.assertIs(calls[0][3], Y)
                    if case[3] == "sz_packed":
                        # the store's validation: a batch of the wrong leading
                        # shape is refused before anything moves
                        xp.reset()
                        with self.assertRaisesRegex(ValueError, "^PackedBondBlockStore."
                                                    "put_freq_batch: the batch of 'chibar' "
                                                    "must be PackedArrays"):
                            flex_so_bond._archive_put(st, 0, 3, Y)
                        self.assertEqual(xp.transfers, [])

    def test_archive_pass_strict(self):
        """The whole device archive pass (bubble, ``_dress_batch_step``,
        ``_archive_put``) and the host payload in strict mode, both layouts,
        both placements, equal to the host pass. Non-spin-orbital code
        needs the allowances named in ``test_map_dense_device_store``
        (``"host_index"`` only on the dense guard)."""
        for case in (DENSE, PACKED):
            plan_h, gamma, geom, sm = _setup(case, keep_chi=True)
            g = _green(case)
            with so_bond.open_store(plan_h, sm) as st:
                want = flex_so_bond.so_bond_archive_pass(st, gamma, g, None, case[1].beta,
                                                         geom, plan=plan_h, cond_tol=COND_TOL)
                want_slot = st.detach("chibar")
            allow = ("host_index", "__bool__") if case[3] == "dense" else ("__bool__",)
            for placement in ("device", "host"):
                plan = _setup(case, "device", placement, True)[0]
                with self.subTest(case=case[0], placement=placement), \
                        strict_fake_cupy() as xp, allow_numpy(*allow), \
                        _no_device_to_dense(self), \
                        flex_so_bond.SOBondDeviceContext(xp, gamma) as ctx, \
                        so_bond.open_store(plan, sm, xp=xp) as st:
                    got = flex_so_bond.so_bond_archive_pass(
                        st, ctx.gamma_b, xp.asarray(g), None, case[1].beta, geom, plan=plan,
                        cond_tol=COND_TOL, xp=xp, gamma_b_host=ctx.gamma_b_host)
                    pay = flex_so_bond.host_archive_payload(st.detach("chibar"),
                                                            ctx.gamma_b_host, {}, store=st)
                    _same_float(self, got.cond_min, want.cond_min)
                    _same_pole(self, got.pole, want.pole)
                    gb = (pay.chi_w,) if case[3] == "dense" else pay.chi_w.blocks
                    wb = (want_slot,) if case[3] == "dense" else want_slot.blocks
                    for a, b in zip(gb, wb):
                        self.assertIs(type(a), np.ndarray)
                        _same(self, a, b, "chi_w")


class TestStrictMap(unittest.TestCase):

    def _map_packed(self, placement):
        """The whole S_z-packed device map in strict mode with the
        production packed store on ``placement``: equal to the host map,
        sector attribution included, and the index arrays it leaves on the
        device are exactly ``device_bookkeeping`` (no ``to_dense`` index).
        The non-spin-orbital bubble assembly needs ``"__bool__"`` (see
        ``test_map_dense_device_store``)."""
        want = _host_map(PACKED)
        plan = _setup(PACKED, "device", placement)[0]
        with strict_fake_cupy() as xp, allow_numpy("__bool__"), _no_device_to_dense(self), \
                _released_indices() as released:
            got = _device_map(PACKED, xp, placement)
            self.assertTrue(is_device(got.sigma_fluct))
            sigma = xp.asnumpy(got.sigma_fluct)
            if placement == "host":
                self.assertGreater(len(xp.pinned_allocs), 0)
        _same(self, sigma, want.sigma_fluct, "sigma")
        _same(self, got.chi0_c0, want.chi0_c0, "chi0_c0")
        _same(self, got.chi_c0, want.chi_c0, "chi_c0")
        _same_float(self, got.cond_min, want.cond_min)
        self.assertIsNotNone(want.sigma_min_sector)
        _same_sectors(self, got, want)
        _same_pole(self, got.pole, want.pole)
        (dropped, keys), = released
        self.assertEqual(dropped + flex_so_bond.HEADER_ALLOWANCE,
                         flex_so_bond.device_bookkeeping_bytes(B=plan.B, nd=PACKED[1].nd,
                                                               layout="sz_packed"))
        self.assertFalse([k for k in keys if k[0] == "sector_index"])

    def test_map_packed_device_store(self):
        self._map_packed("device")

    def test_map_packed_host_store(self):
        self._map_packed("host")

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
            gamma = _setup(case, keep_chi=True)[1]
            with self.subTest(case=case[0]), strict_fake_cupy() as xp, \
                    _no_device_to_dense(self):
                st = _store_with(case, slot, xp, "device")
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


def _store_inputs(n=4, seed=3):
    """``(plan, sm, x, pairs)``: a seeded packed slot ``x`` of leading shape
    ``(n, nvol)`` on the S_z ring's sector map and its dense pair blocks
    ``{(alpha, beta): block}`` (read from a host store)."""
    plan, _, _, sm = _setup(PACKED, "device", "device")
    x = random_packed(sm, (n, plan.nvol), seed)
    with PackedBondBlockStore(n, plan.nvol, sm, ("chibar",)) as hs:
        hs.put_freq_batch("chibar", 0, n, x)
        pairs = {(a, b): hs.get_pair("chibar", a, b) for a in range(sm.B) for b in range(sm.B)}
    return plan, sm, x, pairs


def _pair_counts(sm):
    """The pair counts ``p_sigma`` of the sectors in one channel (storage
    order)."""
    psig = sm.sector_of[:sm.nd ** 2]
    return tuple(int(np.count_nonzero(psig == s)) for s in sm.sigmas)


def _payload(transfers):
    """The recorded transfers of complex128 data (the slot entries), not
    the int64 / bool index arrays cached on the device or a float64 scalar
    synchronisation."""
    return [t for t in transfers if len(t[1]) >= 2 and t[2] == 16 * int(np.prod(t[1]))]


def _off_sector_entry(sm):
    """A pair index ``(i, j)`` of one channel between two S_z sectors."""
    psig = sm.sector_of[:sm.nd ** 2]
    i, j = np.argwhere(psig[:, None] != psig[None, :])[0]
    return int(i), int(j)


class TestStrictPackedStore(unittest.TestCase):
    """The S_z-packed store on the device and the host store under device
    compute, in strict mode with no allowance: every store operation calls
    the array module only."""

    def test_device_store_ops(self):
        plan, sm, x, pairs = _store_inputs()
        n, nvol = 4, plan.nvol
        P = sm.nd ** 2
        with strict_fake_cupy() as xp, _no_device_to_dense(self):
            with PackedBondBlockStore(n, nvol, sm, ("chibar", "chi"), aliases={"W": "chibar"},
                                      xp=xp) as st:
                self.assertIs(st.xp, xp)
                self.assertEqual(st.resident, "device")
                self.assertEqual(st.slot_names, ("chibar", "chi", "W"))
                for (a, b), blk in pairs.items():
                    st.put_pair("chibar", a, b, xp.asarray(blk))
                for g, w in zip(st.packed("chibar").blocks, x.blocks):
                    self.assertTrue(is_device(g))
                    np.testing.assert_array_equal(xp.asnumpy(g), w)
                for (a, b), blk in pairs.items():
                    with self.subTest(pair=(a, b)):
                        for res in (st.get_pair("chibar", a, b),
                                    st.get_pair_full("chibar", a, b),
                                    st.get_pair_full("chibar", a, b, xp=xp)):
                            self.assertTrue(is_device(res))
                            np.testing.assert_array_equal(xp.asnumpy(res), blk)
                        h = st.get_pair_full("W", a, b, xp=np)
                        self.assertIs(type(h), np.ndarray)
                        np.testing.assert_array_equal(h, blk)
                # frequency batches: views on the device, staged copies to the host
                v = st.get_freq_batch_on("W", 1, 3, xp)
                v.blocks[1][0, 0, 0, 0] = 7.0
                self.assertEqual(complex(xp.asnumpy(st.packed("chibar")[+1][1, 0, 0, 0])), 7.0)
                h = st.get_freq_batch_on("chibar", 1, 3, np)
                for a, b in zip(h.blocks, st.get_freq_batch("chibar", 1, 3).blocks):
                    self.assertIs(type(a), np.ndarray)
                    np.testing.assert_array_equal(a, xp.asnumpy(b))
                st.put_freq_batch("chi", 0, 2, PackedArrays(
                    sm, tuple(xp.asarray(b[0:2]) for b in x.blocks)))      # device batch
                st.put_freq_batch("chi", 2, 4, PackedArrays(
                    sm, tuple(b[2:4] for b in x.blocks)))                  # host batch
                for g, w in zip(st.packed("chi").blocks, x.blocks):
                    np.testing.assert_array_equal(xp.asnumpy(g), w)
                # the off-sector refusal on the device, the host text
                i, j = _off_sector_entry(sm)
                for val, text in ((1e-14, "1.000e-14"), (np.nan, "nan"), (np.inf, "inf")):
                    bad = xp.zeros((n, nvol, P, P), dtype=np.complex128)
                    bad[2, 1, i, j] = val
                    with self.subTest(entry=text), self.assertRaisesRegex(
                            ValueError, exact(PAIR_REFUSAL.format(1, 0, "chibar", text))):
                        st.put_pair("chibar", 1, 0, bad)
                # ownership
                with self.assertRaisesRegex(ValueError, exact(
                        "PackedBondBlockStore: cannot detach 'W', an alias of 'chibar'")):
                    st.detach("W")
                d = st.detach("chi")
                self.assertTrue(all(is_device(b) for b in d.blocks))
                self.assertEqual(st.slot_names, ("chibar", "W"))
                st.release_slot("chibar")
                st.release_slot("chibar")
                with self.assertRaisesRegex(KeyError, "slot 'chibar' was released"):
                    st.packed("W")
            self.assertTrue(st.released)

    def test_host_store_device_compute_ops(self):
        """A host store fed by and feeding the device: the pair blocks cross
        as sector pieces through the strict pinned staging, the batches as
        sector blocks."""
        plan, sm, x, pairs = _store_inputs()
        n, nvol = 4, plan.nvol
        pieces = {(p, p) for p in _pair_counts(sm)}
        with strict_fake_cupy() as xp, _no_device_to_dense(self), \
                PackedBondBlockStore(n, nvol, sm, ("chibar", "chi")) as st:
            self.assertIs(st.xp, np)
            self.assertEqual(st.resident, "host")
            dev = {k: xp.asarray(v) for k, v in pairs.items()}
            xp.reset()
            for (a, b), blk in dev.items():
                st.put_pair("chibar", a, b, blk)
            for g, w in zip(st.packed("chibar").blocks, x.blocks):
                self.assertIs(type(g), np.ndarray)
                np.testing.assert_array_equal(g, w)
            moved = _payload(xp.transfers)
            self.assertTrue(moved)
            self.assertTrue(all(t[0] == "d2h" and t[1][-2:] in pieces for t in moved), moved)
            self.assertGreater(len(xp.pinned_allocs), 0)
            self.assertGreater(st.stager(xp).chunks, 0)
            xp.reset()
            full = {k: st.get_pair_full("chibar", *k, xp=xp) for k in pairs}
            moved = _payload(xp.transfers)
            for k, got in full.items():
                self.assertTrue(is_device(got))
                np.testing.assert_array_equal(xp.asnumpy(got), pairs[k])
            self.assertTrue(moved)
            self.assertTrue(all(t[0] == "h2d" and t[1][-2:] in pieces for t in moved), moved)
            xp.reset()
            b = st.get_freq_batch_on("chibar", 1, 3, xp)
            for g, w in zip(b.blocks, x.blocks):
                self.assertTrue(is_device(g))
                np.testing.assert_array_equal(xp.asnumpy(g), w[1:3])
            st.put_freq_batch("chi", 1, 3, b)
            for g, w in zip(st.packed("chi").blocks, x.blocks):
                np.testing.assert_array_equal(g[1:3], w[1:3])
            sizes = {(m, m) for m in sm.sizes}
            self.assertTrue(all(t[1][-2:] in sizes for t in _payload(xp.transfers)))
            # the off-sector refusal of a DEVICE block into the host store:
            # the host text, nothing written (the slot keeps its values)
            P = sm.nd ** 2
            i, j = _off_sector_entry(sm)
            before = tuple(np.array(b, copy=True) for b in st.packed("chibar").blocks)
            for val, text in ((1e-14, "1.000e-14"), (np.nan, "nan"), (np.inf, "inf")):
                bad = xp.zeros((n, nvol, P, P), dtype=np.complex128)
                bad[2, 1, i, j] = val
                with self.subTest(entry=text), self.assertRaisesRegex(
                        ValueError, exact(PAIR_REFUSAL.format(1, 0, "chibar", text))):
                    st.put_pair("chibar", 1, 0, bad)
            for g, w in zip(st.packed("chibar").blocks, before):
                np.testing.assert_array_equal(g, w)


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
        for case in (DENSE, PACKED):
            plan_h, gamma, geom, sm = _setup(case, keep_chi=True)
            g = _green(case)
            with so_bond.open_store(plan_h, sm) as st:
                want = flex_so_bond.so_bond_archive_pass(st, gamma, g, None, case[1].beta,
                                                         geom, plan=plan_h, cond_tol=COND_TOL)
                want_slot = st.detach("chibar")
            for placement in ("device", "host"):
                plan = _setup(case, "device", placement, True)[0]
                with self.subTest(case=case[0], placement=placement), \
                        fake_device.fake_cupy() as xp, \
                        flex_so_bond.SOBondDeviceContext(xp, gamma) as ctx, \
                        so_bond.open_store(plan, sm, xp=xp) as st:
                    got = flex_so_bond.so_bond_archive_pass(
                        st, ctx.gamma_b, xp.asarray(g), None, case[1].beta, geom, plan=plan,
                        cond_tol=COND_TOL, xp=xp, gamma_b_host=ctx.gamma_b_host)
                    _same_float(self, got.cond_min, want.cond_min)
                    _same_pole(self, got.pole, want.pole)
                    pay = flex_so_bond.host_archive_payload(st.detach("chibar"),
                                                            ctx.gamma_b_host, {}, store=st)
                    gb = (pay.chi_w,) if case[3] == "dense" else pay.chi_w.blocks
                    wb = (want_slot,) if case[3] == "dense" else want_slot.blocks
                    for a, b in zip(gb, wb):
                        self.assertIs(type(a), np.ndarray)
                        _same(self, a, b, "chi_w")
                    with self.assertRaises(ValueError):
                        flex_so_bond.so_bond_archive_pass(
                            st, ctx.gamma_b, xp.asarray(g), None, case[1].beta, geom,
                            plan=plan, cond_tol=COND_TOL, xp=xp)      # no gamma_b_host

    def test_one_map_host_store_device_compute(self):
        """The host store under device compute, both layouts: the host map's
        results (the packed sector attribution included)."""
        for case in (DENSE, PACKED):
            want = _host_map(case)
            with self.subTest(case=case[0]), fake_device.fake_cupy() as xp:
                got = _device_map(case, xp, "host")
                _same(self, xp.asnumpy(got.sigma_fluct), want.sigma_fluct, "sigma")
                _same(self, got.chi0_c0, want.chi0_c0, "chi0_c0")
                _same(self, got.chi_c0, want.chi_c0, "chi_c0")
                _same_float(self, got.cond_min, want.cond_min)
                _same_sectors(self, got, want)
                _same_pole(self, got.pole, want.pole)

    def test_one_map_packed_device_store(self):
        want = _host_map(PACKED)
        self.assertIsNotNone(want.sigma_min_sector)
        with fake_device.fake_cupy() as xp:
            got = _device_map(PACKED, xp, "device")
            _same(self, xp.asnumpy(got.sigma_fluct), want.sigma_fluct, "sigma")
            _same(self, got.chi0_c0, want.chi0_c0, "chi0_c0")
            _same(self, got.chi_c0, want.chi_c0, "chi_c0")
            _same_float(self, got.cond_min, want.cond_min)
            _same_sectors(self, got, want)
            _same_pole(self, got.pole, want.pole)

    def test_packed_decide_reports_no_sectors(self):
        """Under ``"decide"`` a packed map whose minimum is only bracketed
        reports no sectors (the host map, exact, reports them)."""
        want = _host_map(PACKED)
        self.assertIsNotNone(want.sigma_min_sector)
        for placement in ("device", "host"):
            with self.subTest(placement=placement), fake_device.fake_cupy() as xp:
                diag = flex_so_bond.SOBondMapDiagnostics()
                got = _device_map(PACKED, xp, placement, guard_exact="decide",
                                  diagnostics=diag)
                _same(self, xp.asnumpy(got.sigma_fluct), want.sigma_fluct, "sigma")
                self.assertIsNotNone(diag.cond_bracket)
                low, up, _ = diag.cond_bracket
                self.assertLessEqual(low, want.cond_min)
                self.assertLessEqual(want.cond_min, up)
                self.assertTrue(np.isnan(got.cond_min))
                self.assertIsNone(got.sigma_min_sector)
                self.assertIsNone(got.sigma_max_sector)

    def test_scatter_drop_fails(self):
        """Mutation: the packed store's pair maps without sector ``-1`` (the
        last in storage order) leave that sector of every slot unwritten;
        the channel-0 blocks then miss the host map's."""
        want = _host_map(PACKED)
        real = PackedBondBlockStore._pair_maps
        applied = []

        def drop(self, alpha, beta, xp=np):
            first, maps = real(self, alpha, beta, xp)
            applied.append(len(maps))
            return first, maps[:2]
        for placement in ("device", "host"):
            del applied[:]
            with self.subTest(placement=placement), fake_device.fake_cupy() as xp, \
                    mock.patch.object(so_bond.PackedBondBlockStore, "_pair_maps", drop):
                got = _device_map(PACKED, xp, placement)
                self.assertTrue(applied)
                self.assertTrue(all(n == 3 for n in applied))
                for name in ("chi0_c0", "chi_c0"):
                    # the relative miss of each quantity on its own scale
                    scale = float(np.max(np.abs(getattr(want, name))))
                    miss = float(np.max(np.abs(getattr(got, name) - getattr(want, name))))
                    self.assertGreaterEqual(miss / scale, MISS, name)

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


class TestPackedStoreDevice(unittest.TestCase):
    """The S_z-packed store on the accounting fake: slots, views and
    conversions, the sector-sized traffic of the host store under device
    compute, one host synchronisation per pair block, ownership and the
    out-of-memory rollback, ``to_host``."""

    def test_slots_views_and_conversion(self):
        plan, _, _, sm = _setup(PACKED, "device", "device")
        x = random_packed(sm, (NMAT, plan.nvol), 4)
        with fake_device.fake_cupy() as xp:
            with self.assertRaisesRegex(ValueError, exact(
                    "open_store: a device plan needs the CuPy module")):
                so_bond.open_store(plan, sm)
            with so_bond.open_store(plan, sm, xp=xp, copy_workers=2) as st:
                self.assertIs(type(st), PackedBondBlockStore)
                self.assertEqual((st.resident, st.copy_workers), ("device", 2))
                self.assertIs(st.xp, xp)
                slot = st.packed("chibar")
                self.assertTrue(all(fake_device.is_device(b) for b in slot.blocks))
                xp.reset()
                st.put_freq_batch("chibar", 0, NMAT, x)          # host batch: one copy each
                self.assertEqual([t[0] for t in xp.transfers], ["h2d"] * 3)
                xp.reset()
                v = st.get_freq_batch_on("chibar", 1, 3, xp)       # the slot's view
                self.assertEqual(xp.transfers, [])
                for a, b in zip(v.blocks, slot.blocks):
                    self.assertTrue(np.shares_memory(a, b))
                xp.pinned_io.clear()
                h = st.get_freq_batch_on("chibar", 1, 3, np)       # staged
                for a, w in zip(h.blocks, x.blocks):
                    self.assertIs(type(a), np.ndarray)
                    np.testing.assert_array_equal(a, w[1:3])
                self.assertTrue(xp.pinned_io)
                self.assertTrue(all(io == ("d2h", True) for io in xp.pinned_io))
            hplan = _setup(PACKED, "device", "host")[0]
            with so_bond.open_store(hplan, sm, xp=xp) as hs:
                self.assertEqual((hs.resident, type(hs.packed("chibar").blocks[0])),
                                 ("host", np.ndarray))
                self.assertIs(hs.xp, np)
            dplan = _setup(DENSE, "device", "device")[0]
            with self.assertRaisesRegex(ValueError, exact(
                    "open_store: a device plan needs the CuPy module")):
                so_bond.open_store(dplan)
            with so_bond.open_store(dplan, xp=xp) as ds:
                self.assertIs(type(ds), flex_bond.BondBlockStore)
                self.assertEqual(ds.resident, "device")
            with so_bond.open_store(_setup(DENSE, "device", "host")[0], xp=xp) as ds:
                self.assertEqual(ds.resident, "host")

    def test_host_store_moves_sector_pieces(self):
        """A whole map on the host packed store under device compute: the
        pair blocks of the bubble and of the transport cross as sector
        pieces (``p_sigma x p_sigma``, never a dense ``P x P`` pair block),
        the frequency batches as sector blocks."""
        plan, _, _, sm = _setup(PACKED, "device", "host")
        pieces = {(p, p) for p in _pair_counts(sm)}
        sizes = {(n, n) for n in sm.sizes}
        P = sm.nd ** 2
        seen = {}
        with fake_device.fake_cupy() as xp:
            def store_spy(st):
                for name in ("put_pair", "get_pair_full", "get_freq_batch_on",
                             "put_freq_batch"):
                    def wrapped(*a, _real=getattr(st, name), _name=name, **k):
                        i = len(xp.transfers)
                        r = _real(*a, **k)
                        seen.setdefault(_name, []).extend(xp.transfers[i:])
                        return r
                    setattr(st, name, wrapped)
            _device_map(PACKED, xp, "host", store_spy=store_spy)
        nbytes = 16 * NMAT * plan.nvol * sum(p * p for p in _pair_counts(sm))
        for name, dims, direction in (("put_pair", pieces, "d2h"),
                                      ("get_pair_full", pieces, "h2d"),
                                      ("get_freq_batch_on", sizes, "h2d"),
                                      ("put_freq_batch", sizes, "d2h")):
            moved = _payload(seen[name])
            with self.subTest(op=name):
                self.assertTrue(moved)
                self.assertTrue(all(t[0] == direction and t[1][-2:] in dims for t in moved),
                                moved)
        for name in ("put_pair", "get_pair_full"):
            per_pair = sum(t[2] for t in _payload(seen[name])) // plan.B ** 2
            self.assertEqual(per_pair, nbytes)
            self.assertLess(per_pair, 16 * NMAT * plan.nvol * P * P)

    def test_one_sync_per_pair(self):
        """The off-sector check of a device pair block is ONE device
        reduction and ONE host synchronisation, on either placement."""
        plan = _setup(PACKED, "device", "device")[0]
        for placement in ("device", "host"):
            with self.subTest(placement=placement), fake_device.fake_cupy() as xp:
                n_max = [0]
                real_max = xp.max

                def max_spy(*a, **k):
                    n_max[0] += 1
                    return real_max(*a, **k)
                counts = []

                def store_spy(st):
                    real = st.put_pair

                    def wrapped(*a, **k):
                        n0 = n_max[0]
                        r = real(*a, **k)
                        counts.append(n_max[0] - n0)
                        return r
                    st.put_pair = wrapped
                with mock.patch.object(xp, "max", max_spy):
                    _device_map(PACKED, xp, placement, store_spy=store_spy)
                self.assertEqual(counts, [1] * plan.B ** 2)
            # the synchronisation itself: the strict fake records the 0-d pull
            with self.subTest(placement=placement, fake="strict"), strict_fake_cupy() as sx:
                _, sm, _, pairs = _store_inputs()
                dev = {k: sx.asarray(v) for k, v in pairs.items()}
                with PackedBondBlockStore(4, plan.nvol, sm, ("chibar",),
                                          xp=sx if placement == "device" else np) as st:
                    for (a, b), blk in dev.items():
                        sx.reset()
                        st.put_pair("chibar", a, b, blk)
                        self.assertEqual(sx.ops.get("max"), 1)
                        self.assertEqual([t for t in sx.transfers if t[1] == ()],
                                         [("d2h", (), 8)])

    def test_aliases_release_rollback_on_device(self):
        plan, _, _, sm = _setup(PACKED, "device", "device")
        slot = 16 * NMAT * plan.nvol * sum(n * n for n in sm.sizes)
        with fake_device.fake_cupy() as xp:
            with PackedBondBlockStore(NMAT, plan.nvol, sm, ("chibar", "chi"),
                                      aliases={"W": "chibar"}, xp=xp) as st:
                self.assertEqual(st.slot_names, ("chibar", "chi", "W"))
                self.assertEqual(st.nbytes, 2 * slot)
                with self.assertRaisesRegex(ValueError, exact(
                        "PackedBondBlockStore: cannot release 'W', an alias of 'chibar'")):
                    st.release_slot("W")
                d = st.detach("chi")
                self.assertTrue(all(fake_device.is_device(b) for b in d.blocks))
                self.assertEqual(st.nbytes, slot)
                st.release_slot("chibar")
                with self.assertRaisesRegex(KeyError, "slot 'chibar' was released"):
                    st.get_freq_batch_on("W", 0, 1, xp)
            with self.assertRaisesRegex(RuntimeError, exact("PackedBondBlockStore: released")):
                st.packed("chibar")
            # the out-of-memory rollback: the fifth block allocation fails
            made = []
            real_zeros = xp.zeros

            def zeros(shape, dtype=float, order="C"):
                if len(made) == 4:
                    raise xp.cuda.memory.OutOfMemoryError("fake cupy: out of memory")
                a = real_zeros(shape, dtype=dtype, order=order)
                made.append(weakref.ref(a))
                return a
            with mock.patch.object(xp, "zeros", zeros):
                with self.assertRaises(xp.cuda.memory.OutOfMemoryError):
                    PackedBondBlockStore(NMAT, plan.nvol, sm, ("chibar", "chi"), xp=xp)
            gc.collect()
            self.assertEqual(len(made), 4)
            self.assertEqual([r() for r in made], [None] * 4)    # handed back

    def test_to_host(self):
        plan, _, _, sm = _setup(PACKED, "device", "device")
        x = random_packed(sm, (NMAT, plan.nvol), 6)
        with fake_device.fake_cupy() as xp, PackedBondBlockStore(
                NMAT, plan.nvol, sm, ("chibar",), aliases={"W": "chibar"}, xp=xp) as st:
            st.put_freq_batch("chibar", 0, NMAT, x)
            xp.pinned_io.clear()
            self.assertIsNone(st.to_host())
            self.assertIs(st.xp, np)
            self.assertEqual(st.resident, "host")
            for g, w in zip(st.packed("W").blocks, x.blocks):
                self.assertIs(type(g), np.ndarray)
                np.testing.assert_array_equal(g, w)
            self.assertTrue(xp.pinned_io)
            self.assertTrue(all(io == ("d2h", True) for io in xp.pinned_io))
            xp.pinned_io.clear()
            self.assertIsNone(st.to_host())                    # the identity now
            self.assertEqual(xp.pinned_io, [])


class TestDeviceBookkeeping(unittest.TestCase):

    #: (B, nd) of the sector maps
    CASES = ((1, 2), (3, 2), (5, 4), (9, 4))

    @staticmethod
    def _map(B, nd):
        rev = np.arange(B)
        for i in range(1, B - 1, 2):
            rev[i], rev[i + 1] = i + 1, i
        return sz_sector_map(types.SimpleNamespace(reverse=rev), nd)

    def test_device_bookkeeping_matches_allocations(self):
        """The index arrays a device solve keeps on the device (every store,
        channel-0 and ``p_b`` operation run once, both placements of the
        packed store) are exactly the row ``device_bookkeeping`` less the
        header allowance; no ``to_dense`` index (``sector_index``) is among
        them, and the dense layout keeps none."""
        for B, nd in self.CASES:
            sm = self._map(B, nd)
            P = nd * nd
            x = random_packed(sm, (2, 1), 7)
            for layout in so_bond.LAYOUTS:
                with self.subTest(B=B, nd=nd, layout=layout), fake_device.fake_cupy() as xp:
                    if layout == "sz_packed":
                        with PackedBondBlockStore(2, 1, sm, ("chibar",), xp=xp) as st, \
                                PackedBondBlockStore(2, 1, sm, ("chibar",)) as hs:
                            hs.put_freq_batch("chibar", 0, 2, x)
                            for a in range(B):
                                for b in range(B):
                                    blk = xp.asarray(hs.get_pair("chibar", a, b))
                                    st.put_pair("chibar", a, b, blk)
                                    hs.put_pair("chibar", a, b, blk)
                                    st.get_pair_full("chibar", a, b, xp=np)
                                    hs.get_pair_full("chibar", a, b, xp=xp)
                            X = st.get_freq_batch_on("chibar", 0, 2, xp)
                            so_bond.channel0_block(X)
                            so_bond.p_b(X, nd)
                            hs.get_freq_batch_on("chibar", 0, 2, xp)
                    else:
                        with flex_bond.BondBlockStore(2, 1, B * P, P, ("chibar",),
                                                      xp=xp) as st:
                            st.put_pair("chibar", 0, 0, xp.zeros((2, 1, P, P), np.complex128))
                            X = st.get_freq_batch("chibar", 0, 2)
                            so_bond.channel0_block(X, nd=nd)
                            so_bond.p_b(X, nd)
                    cached, keys = _cached_bytes(xp)
                    self.assertEqual(cached + flex_so_bond.HEADER_ALLOWANCE,
                                     flex_so_bond.device_bookkeeping_bytes(B=B, nd=nd,
                                                                           layout=layout))
                    self.assertFalse([k for k in keys if k[0] == "sector_index"])
                    self.assertEqual(so_bond.release_device_indices(xp), cached)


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
                with self.assertRaisesRegex(AttributeError, exact(
                        "SOBondDeviceContext: released ('gamma_b' is no longer held)")):
                    ctx.gamma_b
                for name in ("gamma_b", "gamma_b_host", "green0_tail"):
                    self.assertFalse(hasattr(ctx, name), name)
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


# ---------------------------------------------------------------------------
# The FLEX entry on the device (gpu = true)
# ---------------------------------------------------------------------------

#: the entry fixture of each layout (4 x 4 mesh, B = 5, Nmat 16)
ENTRY = {"dense": X.SOC_ALL_TYPES_CPH, "sz_packed": X.ZEEMAN_SZ_ALL}
#: the longitudinal_bond_store request of each placement under device compute
REQUEST = {"device": "device", "host": "host"}
#: two maps (the first under "decide", the last always exact), one FFT worker
ENTRY_PARAM = {"fft_workers": 1, "IterationMax": 2}
#: the archive key of the [mode.param] table, in mixed case
FULL = {"Longitudinal_Bond_Output_Full": True}
#: the files of the entry rows that read their outputs
FILES = ("green", "sigma", "chi0q", "chiq")
#: the run members of a run that computed on the device
RUN = ("longitudinal_bond_device", "longitudinal_bond_guard_method",
       "longitudinal_bond_guard_exact", "longitudinal_bond_nb",
       "longitudinal_bond_store_resident")
GIB = float(2 ** 30)
#: the texts of the admission on the GPU backend (literals: a changed text
#: fails here)
T_PROVISIONAL = ("spin-orbital bond FLEX: gpu = true is set; the memory admission runs once the "
                 "backend is known")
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
T_DEVICE_TABLE = ("spin-orbital bond FLEX device plan (ESTIMATE): need {need:.4f} GiB in phase "
                  "{phase} against 0.9 * available {cap:.4f} GiB at frequency batch {nb}\n")
T_TRANSFER_VOLUME = ("spin-orbital bond FLEX host <-> device transfer (ESTIMATE): per SCF map "
                     "{h2d:.4f} GiB host-to-device, {d2h:.4f} GiB device-to-host")
T_TRANSFER_ARCHIVE = ("; the bond archive once: {ah2d:.4f} GiB host-to-device, {ad2h:.4f} GiB "
                      "device-to-host")
T_RUN = ("spin-orbital bond FLEX on the device: guard_method {method}, guard_exact {exact}, "
         "frequency batch {nb}, bond store in {store} memory")
T_OOM_FALLBACK = ("longitudinal_bond_store = \"auto\": allocating the spin-orbital bond store on "
                  "the device failed ({exc}); it is kept in HOST memory instead. Nothing was "
                  "computed yet, so the run is otherwise unchanged.")
T_OOM_NO_FALLBACK_HEAD = ("longitudinal_bond_store = \"auto\": allocating the spin-orbital bond "
                          "store on the device failed (")
T_GUARD_EXACT = ("[mode] enable_spin_orbital = true with [mode.param] longitudinal_bond_channels "
                 "= true (FLEX): longitudinal_bond_guard_exact has no effect (the spin-orbital "
                 "dressing decomposes every block exactly).")
T_DEVICE_OVER_HEAD = "spin-orbital bond FLEX needs an estimated device peak of"
T_HOST_OVER_HEAD = "spin-orbital bond FLEX needs an estimated peak of"


def _gpu(store="auto"):
    return {"GPU": True, "Longitudinal_Bond_Store": store}


def _no_cupy():
    """The backend without CuPy (``gpu = true`` falls back to numpy)."""
    def missing():
        raise ImportError("no cupy (test)")
    return mock.patch.object(backend, "_import_cupy", missing)


def _messages(run, level=None):
    return [r.getMessage() for r in run.records if level is None or r.levelname == level]


def _load(path):
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k] for k in z.files}


def _outputs(run):
    return {name: _load(os.path.join(run.out, name + ".npz")) for name in FILES}


def _assert_same_members(tc, got, want, what, skip=()):
    """Every member of ``want`` (but ``skip``) equal in ``got``: bitwise on
    numpy 2; on numpy < 2 (whose batched products are not run-to-run
    reproducible) floating members within ``TOL`` (relative) and the
    digests (``fp_*``, hashes of those values) not compared."""
    tc.assertEqual(sorted(set(got) - set(skip)), sorted(set(want) - set(skip)), what)
    for k in want:
        if k in skip or (not NUMPY2 and str(k).startswith("fp_")):
            continue
        a, b = np.asarray(got[k]), np.asarray(want[k])
        if NUMPY2 or a.dtype.kind not in "fc":
            np.testing.assert_array_equal(a, b, err_msg="{}: {}".format(what, k))
        else:
            finite = np.abs(b[np.isfinite(b)]) if b.size else np.zeros(0)
            scale = max(1.0, float(np.max(finite))) if finite.size else 1.0
            np.testing.assert_allclose(a, b, rtol=0.0, atol=TOL * scale, equal_nan=True,
                                       err_msg="{}: {}".format(what, k))


def _setup_of(layout, param=None):
    """The prepared admission (``SOBondFlexSetup``) of the entry fixture of
    ``layout`` with ``param`` (no cap unless set)."""
    import tempfile
    par = {"longitudinal_bond_memory_cap_gb": 0, "GPU": True}
    par.update(param or {})
    with tempfile.TemporaryDirectory() as d:
        s, gi = X.build_solver(X.write_flex_case(d, ENTRY.get(layout, layout), param=par))
        s.use_gpu = True
        s._phase_b_reset(gi)
        s._phase_b_preflight(gi)
        return s._so_setup


def _plan(setup, placement, nb, device_guard=True):
    """A quiet device-compute plan of ``setup`` (unlimited caps)."""
    return flex_so_bond._device_plan(setup, placement=placement, nb=nb,
                                     caps=so_bond.SOBondCaps(None, None, None),
                                     device_guard=device_guard, log_summary=False)


class TestBackendAdmission(unittest.TestCase):
    """``flex_so_bond.admit_so_bond_flex_backend`` on a prepared setup: the
    candidates, the batch floor of ``"auto"``, the refusal texts."""

    @classmethod
    def setUpClass(cls):
        cls.st = _setup_of("sz_packed")
        cls.log = logging.getLogger("test.flex_so_bond_device")

    def admit(self, request, free, **kw):
        return flex_so_bond.admit_so_bond_flex_backend(
            self.st, compute="device", device_available=free, store_request=request,
            freq_batch=None, log=self.log, **kw)

    def test_host_compute_is_the_host_admission(self):
        b = flex_so_bond.admit_so_bond_flex_backend(
            self.st, compute="host", device_available=None, store_request="auto",
            freq_batch=None, log=self.log)
        want = flex_so_bond._host_admission(self.st, None, self.log)
        self.assertEqual((b.compute, b.placement, b.map_transfer, b.archive_transfer),
                         ("host", "host", (0, 0), (0, 0)))
        self.assertEqual(b.admission.plan, want.plan)
        self.assertEqual(b.admission.plan.compute, "host")

    def test_auto_floor(self):
        """The device store fits only below the batch the host cap admits
        (16, the floor here: min(16, ceil(4096 / 16))): "auto" computes on
        the host (or, with the host-store rule, keeps the device compute with
        the host store), "device" takes the device store at the smaller
        batch."""
        d16, d8 = _plan(self.st, "device", 16), _plan(self.st, "device", 8)
        free = int(0.5 * (d16.peak_device + d8.peak_device) / 0.9)
        b = self.admit("auto", free)
        self.assertEqual((b.compute, b.placement), ("host", "host"))
        self.assertIn("it fits at frequency batch 8 only, below the floor 16", b.store_reason)
        b = self.admit("device", free)
        self.assertEqual((b.compute, b.placement, b.admission.nb), ("device", "device", 8))
        with mock.patch.object(flex_so_bond, "HOST_STORE_DEVICE_COMPUTE_AUTO", True):
            b = self.admit("auto", free)
        self.assertEqual((b.compute, b.placement), ("device", "host"))
        self.assertEqual(b.admission.nb, 8)
        # a device that admits batch 16: the device store
        b = self.admit("auto", 2 ** 40)
        self.assertEqual((b.compute, b.placement, b.admission.nb, b.nb_host),
                         ("device", "device", 16, 16))
        self.assertEqual(b.device_available_snapshot, 2 ** 40)
        self.assertEqual(b.device_cap, 0.9 * 2 ** 40)
        self.assertEqual(b.device_reading_source, "memGetInfo+pool")

    def test_host_cap_in_every_candidate(self):
        """The host rows over the host cap at every batch: the host
        over-cap text, never the device text (the device is ample)."""
        st = _setup_of("sz_packed", {"Longitudinal_Bond_Memory_Cap_GB": 1e-6})
        for request in ("auto", "device", "host"):
            with self.subTest(request=request), self.assertRaises(ValueError) as cm:
                flex_so_bond.admit_so_bond_flex_backend(
                    st, compute="device", device_available=2 ** 40, store_request=request,
                    freq_batch=None, log=self.log)
            text = str(cm.exception)
            self.assertTrue(text.startswith(T_HOST_OVER_HEAD), text)
            self.assertIn("[mode.param] longitudinal_bond_memory_cap_gb", text)
            self.assertIn(flex_so_bond._REMEDY_AUTO, text)

    def test_device_guard_rows(self):
        on = _plan(self.st, "device", 16, device_guard=True)
        off = _plan(self.st, "device", 16, device_guard=False)
        rows = {(ph, nm): b for ph, nm, b in on.device_rows}
        self.assertGreater(rows[("dressing", "guard_workspace")], 0)
        self.assertEqual({b for ph, nm, b in off.device_rows if nm == "guard_workspace"}, {0})
        b = self.admit("auto", 2 ** 40, device_guard=False)
        self.assertFalse(b.device_guard)
        self.assertEqual({x for ph, nm, x in b.admission.plan.device_rows
                          if nm == "guard_workspace"}, {0})
