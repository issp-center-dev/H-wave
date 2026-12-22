"""The conditioning guard of the spin-orbital bond dressing on either array
module (``so_bond.so_bond_dress`` with ``guard_method`` / ``guard_exact``).

The S_z-packed dressing guards the DENSE block of every ``(l, q)``: its
singular values are the union of the three sector blocks'. On the device
the guard bounds each sector's singular values
(``bond_channels.bond_conditioning_interval``), combines the three
intervals (``so_bond.combine_sector_intervals``: ``sigma_min`` in ``[min
low, min up]``, ``sigma_max`` in ``[max low, max up]``, valid only where
every sector is) and decomposes on the host only the blocks that can hold
the minimum; under ``guard_exact = "decide"`` a batch the interval alone
proves safe is not decomposed at all (threshold with the LARGEST sector
dimension).

* ``TestCombine``: the union rule; the combined interval encloses the dense
  block's exact score on production inputs.
* ``TestIntervalPacked`` (numpy): under ``"always"`` the interval path is
  bitwise the host SVD path; ``"decide"`` skips and brackets; the
  threshold's dimension; an invalid sector forces the exact path; the
  bracket index and the sectors.
* ``TestMutations``: the exact global combination and the interval
  combination, each broken in the mode it decides.
* ``TestStrictDress``: the dense and packed dressing on the strict fake
  CuPy (no numpy call reaches a device array), and the exact-block gather
  with a DEVICE index.

Tests must run from the repository root.
"""
import dataclasses
import unittest
from unittest import mock

import numpy as np

from hwave.solver import bond_channels, so_bond
from hwave.solver.so_bond import PackedArrays
from tests.so_bond_fixtures import dress_inputs, dress_plan
from tests.so_bond_oracles import FIXTURE_LZSZ, FIXTURE_SZ_GRID
from tests.strict_device import StrictDeviceArray, allow_numpy, is_device, strict_fake_cupy

FIXTURES = ((FIXTURE_SZ_GRID, "grid"), (FIXTURE_LZSZ, "lzsz"))
KINDS = ("static", "batch")
COND_TOL = bond_channels._BOND_COND_FLOOR
#: the floor of a deliberate break (relative)
MISS = 1e-3


def _sector_mats(xpk, gp):
    """Per present sector: ``X_s Gamma_s + 1`` flattened to ``(n, n_s, n_s)``."""
    out = []
    for b, g in zip(xpk.blocks, gp.blocks):
        n = b.shape[-1]
        m = np.matmul(b, g[None])
        m[..., np.arange(n), np.arange(n)] += 1.0
        out.append(m.reshape(-1, n, n))
    return out


def _dense_scores(xd, gd):
    """The guard score of every dense block (host SVD)."""
    nd = xd.shape[-1]
    m = np.matmul(xd, gd[None])
    m[..., np.arange(nd), np.arange(nd)] += 1.0
    sv = np.linalg.svd(m.reshape(-1, nd, nd), compute_uv=False)
    smin, smax = sv[:, -1], sv[:, 0]
    return np.minimum(smin / smax, smin / np.maximum(1.0, smax))


def _interval_dress(fx, kind, xpk, gp, l0, guard_exact, scale=1.0, cond_tol=COND_TOL, **kw):
    """``(chi, diagnostics, stats)`` of ``so_bond_dress`` with the interval
    guard on numpy."""
    diag, stats = {}, {}
    chi = so_bond.so_bond_dress(xpk, gp, plan=dress_plan(fx, "sz_packed", kind), l0=l0,
                                spatial_shape=fx.spatial_shape, cond_tol=cond_tol,
                                diagnostics=diag, guard_method="interval",
                                guard_exact=guard_exact, stats=stats, **kw)
    return chi, diag, stats


def _host_dress(fx, kind, x, g, l0, layout, cond_tol=COND_TOL):
    diag = {}
    chi = so_bond.so_bond_dress(x, g, plan=dress_plan(fx, layout, kind), l0=l0,
                                spatial_shape=fx.spatial_shape, cond_tol=cond_tol,
                                diagnostics=diag)
    return chi, diag


def _blocks(a):
    return a.blocks if isinstance(a, PackedArrays) else (a,)


def _random_interval(rng, n):
    lo = rng.uniform(0.1, 1.0, n)
    hi = lo + rng.uniform(0.0, 1.0, n)
    return bond_channels.GuardInterval(
        sigma_max_low=hi, sigma_max_up=hi + rng.uniform(0, 1, n), sigma_min_low=lo * 0.5,
        sigma_min_up=lo, rho=rng.uniform(0, 0.5, n), valid=rng.uniform(size=n) > 0.2)


class TestCombine(unittest.TestCase):

    def test_union_rule(self):
        rng = np.random.default_rng(3)
        ivs = [_random_interval(rng, 7) for _ in range(3)]
        got = so_bond.combine_sector_intervals(ivs)
        st = {f: np.stack([getattr(iv, f) for iv in ivs])
              for f in ("sigma_max_low", "sigma_max_up", "sigma_min_low", "sigma_min_up",
                        "rho", "valid")}
        np.testing.assert_array_equal(got.sigma_min_low, st["sigma_min_low"].min(0))
        np.testing.assert_array_equal(got.sigma_min_up, st["sigma_min_up"].min(0))
        np.testing.assert_array_equal(got.sigma_max_low, st["sigma_max_low"].max(0))
        np.testing.assert_array_equal(got.sigma_max_up, st["sigma_max_up"].max(0))
        np.testing.assert_array_equal(got.rho, st["rho"].max(0))
        np.testing.assert_array_equal(got.valid, st["valid"].all(0))
        self.assertIsInstance(got, bond_channels.GuardInterval)
        self.assertFalse(got.valid.all())                   # some block is invalid
        with self.assertRaises(ValueError):
            so_bond.combine_sector_intervals([])
        with self.assertRaises(ValueError):
            so_bond.combine_sector_intervals([ivs[0], _random_interval(rng, 3)])

    def test_encloses_dense_score(self):
        for fx, name in FIXTURES:
            for kind in KINDS:
                with self.subTest(fixture=name, kind=kind):
                    xd, xpk, gd, gp, _l0 = dress_inputs(fx, kind)
                    combined = so_bond.combine_sector_intervals(
                        [bond_channels.bond_conditioning_interval(m, np)
                         for m in _sector_mats(xpk, gp)])
                    self.assertTrue(combined.valid.all())
                    score = _dense_scores(xd, gd)
                    self.assertTrue(np.all(combined.score_low <= score), (combined.score_low,
                                                                         score))
                    self.assertTrue(np.all(score <= combined.score_up))
                    self.assertTrue(np.all(combined.score_low > 0))


class TestIntervalPacked(unittest.TestCase):

    def test_always_equals_svd_bitwise(self):
        for fx, name in FIXTURES:
            for kind in KINDS:
                with self.subTest(fixture=name, kind=kind):
                    xd, xpk, gd, gp, l0 = dress_inputs(fx, kind)
                    ref, rdiag = _host_dress(fx, kind, xpk, gp, l0, "sz_packed")
                    chi, diag, stats = _interval_dress(fx, kind, xpk, gp, l0, "always")
                    for a, b in zip(chi.blocks, ref.blocks):
                        np.testing.assert_array_equal(a, b)
                    self.assertEqual(diag, rdiag)
                    self.assertIsInstance(diag["cond_min"], float)
                    n = xpk.lead_shape[0] * xpk.lead_shape[1]
                    self.assertEqual(stats["guard_blocks"], n)
                    self.assertTrue(1 <= stats["guard_exact_blocks"] <= n)
                    # and the guard of the dense layout on the same batch
                    _, ddiag = _host_dress(fx, kind, xd, gd, l0, "dense")
                    self.assertAlmostEqual(diag["cond_min"], ddiag["cond_min"], delta=1e-13)

    def test_decide_skips_and_brackets(self):
        for fx, name in FIXTURES:
            for kind in KINDS:
                with self.subTest(fixture=name, kind=kind):
                    xd, xpk, gd, gp, l0 = dress_inputs(fx, kind)
                    ref, rdiag = _host_dress(fx, kind, xpk, gp, l0, "sz_packed")
                    chi, diag, stats = _interval_dress(fx, kind, xpk, gp, l0, "decide")
                    br = diag["cond_min"]
                    self.assertIsInstance(br, bond_channels.GuardBracket)
                    self.assertLessEqual(br.low, rdiag["cond_min"])
                    self.assertLessEqual(rdiag["cond_min"], br.up)
                    n = xpk.lead_shape[0] * xpk.lead_shape[1]
                    self.assertEqual((stats["guard_exact_blocks"], stats["guard_blocks"]), (0, n))
                    self.assertEqual(br.n_blocks, n)
                    self.assertIsNone(diag["sigma_min_sector"])
                    self.assertIsNone(diag["sigma_max_sector"])
                    for a, b in zip(chi.blocks, ref.blocks):
                        np.testing.assert_array_equal(a, b)

    def test_threshold_uses_largest_sector(self):
        fx = FIXTURE_SZ_GRID
        xd, xpk, gd, gp, l0 = dress_inputs(fx, "batch")
        sizes = xpk.sector_map.sizes
        self.assertGreater(len(set(sizes)), 1)
        seen = []
        real = bond_channels.interval_decides_pass

        def spy(interval, cond_tol, ND):
            seen.append(ND)
            return real(interval, cond_tol, ND)
        with mock.patch.object(bond_channels, "interval_decides_pass", spy):
            _interval_dress(fx, "batch", xpk, gp, l0, "decide")
        self.assertEqual(seen, [max(sizes)])
        self.assertNotEqual(max(sizes), sum(sizes))

    def test_invalid_sector_forces_exact(self):
        fx = FIXTURE_SZ_GRID
        xd, xpk, gd, gp, l0 = dress_inputs(fx, "batch")
        ref, rdiag = _host_dress(fx, "batch", xpk, gp, l0, "sz_packed")
        real = bond_channels.bond_conditioning_interval
        calls = []

        def one_invalid(mat_flat, xp, **kw):
            iv = real(mat_flat, xp, **kw)
            calls.append(mat_flat.shape)
            if len(calls) == 2:                   # the second sector: no valid bound at all
                iv = dataclasses.replace(iv, valid=np.zeros_like(iv.valid))
            return iv
        with mock.patch.object(bond_channels, "bond_conditioning_interval", one_invalid):
            chi, diag, stats = _interval_dress(fx, "batch", xpk, gp, l0, "decide")
        self.assertEqual(len(calls), 3)
        n = xpk.lead_shape[0] * xpk.lead_shape[1]
        self.assertEqual((stats["guard_exact_blocks"], stats["guard_blocks"]), (n, n))
        self.assertEqual(diag, rdiag)
        for a, b in zip(chi.blocks, ref.blocks):
            np.testing.assert_array_equal(a, b)

    def test_bracket_index_and_sectors(self):
        """A bracket's index is batch-flattened ``(l - l0) * nvol + q`` of the
        block with the smallest upper end of the combined interval; an exact
        guard names the sectors of the worst block (those of the host path)."""
        fx = FIXTURE_SZ_GRID
        xd, xpk, gd, gp, l0 = dress_inputs(fx, "batch")
        combined = so_bond.combine_sector_intervals(
            [bond_channels.bond_conditioning_interval(m, np) for m in _sector_mats(xpk, gp)])
        _, diag, _ = _interval_dress(fx, "batch", xpk, gp, l0, "decide")
        br = diag["cond_min"]
        self.assertEqual(br.index, int(np.argmin(combined.score_up)))
        self.assertLess(br.index, xpk.lead_shape[0] * xpk.lead_shape[1])
        self.assertAlmostEqual(br.up, float(combined.score_up.min()), delta=0.0)
        _, rdiag = _host_dress(fx, "batch", xpk, gp, l0, "sz_packed")
        _, ediag, _ = _interval_dress(fx, "batch", xpk, gp, l0, "always")
        self.assertIn(ediag["sigma_min_sector"], so_bond.SECTOR_ORDER)
        self.assertEqual((ediag["sigma_min_sector"], ediag["sigma_max_sector"]),
                         (rdiag["sigma_min_sector"], rdiag["sigma_max_sector"]))
        # a refusal names the same block and sectors as the host path
        tol = rdiag["cond_min"] * 1.01
        with self.assertRaises(bond_channels.BondConditioningError) as host:
            _host_dress(fx, "batch", xpk, gp, l0, "sz_packed", cond_tol=tol)
        for mode in ("always", "decide"):
            with self.subTest(mode=mode):
                with self.assertRaises(bond_channels.BondConditioningError) as dev:
                    _interval_dress(fx, "batch", xpk, gp, l0, mode, cond_tol=tol)
                self.assertEqual(str(dev.exception), str(host.exception))
                self.assertEqual((dev.exception.l, dev.exception.iq),
                                 (host.exception.l, host.exception.iq))


class TestMutations(unittest.TestCase):

    def test_exact_combination_mutation_always(self):
        """The global sigma_min / sigma_max of a block are the extremes over
        its sectors; a min-of-per-sector-scores rule misses the dense score."""
        fx = FIXTURE_SZ_GRID
        xd, xpk, gd, gp, l0 = dress_inputs(fx, "batch")      # perturbed by PERTURB
        dense = float(_dense_scores(xd, gd).min())
        _, diag, _ = _interval_dress(fx, "batch", xpk, gp, l0, "always")
        self.assertAlmostEqual(diag["cond_min"], dense, delta=1e-13 * dense)
        applied = []

        def per_sector(smin, smax):
            # each block takes the sector of its smallest per-sector score
            applied.append(True)
            with np.errstate(divide="ignore", invalid="ignore"):
                sc = np.minimum(smin / smax, smin / np.maximum(1.0, smax))
            sc = np.where(np.isfinite(sc), sc, np.inf)
            k = np.argmin(sc, axis=0)
            cols = np.arange(smin.shape[1])
            return smin[k, cols], smax[k, cols]
        with mock.patch.object(so_bond, "_global_extremes", per_sector):
            _, mdiag, _ = _interval_dress(fx, "batch", xpk, gp, l0, "always")
        self.assertTrue(applied)
        self.assertGreaterEqual(abs(mdiag["cond_min"] - dense) / dense, MISS)

    def test_interval_combination_mutation_decide(self):
        """With Gamma scaled so that the dense score lies below the skip
        threshold while every sector's own score lies above it, the union
        rule decomposes exactly; a per-sector rule wrongly skips."""
        fx = FIXTURE_SZ_GRID
        xd, xpk, gd, gp, l0 = dress_inputs(fx, "batch", scale=3.0)
        ivs = [bond_channels.bond_conditioning_interval(m, np) for m in _sector_mats(xpk, gp)]
        dense = float(_dense_scores(xd, gd).min())
        low_sector = float(min(iv.score_low.min() for iv in ivs))
        n_max = max(xpk.sector_map.sizes)
        tiny = bond_channels.interval_skip_threshold(0.0, n_max)
        mid = 0.5 * (dense + low_sector)
        cond_tol = (mid - tiny) / bond_channels._GUARD_SKIP_MARGIN
        thr = bond_channels.interval_skip_threshold(cond_tol, n_max)
        self.assertTrue(cond_tol < dense < thr < low_sector, (cond_tol, dense, thr, low_sector))
        chi, diag, stats = _interval_dress(fx, "batch", xpk, gp, l0, "decide", scale=3.0,
                                           cond_tol=cond_tol)
        self.assertIsInstance(diag["cond_min"], float)
        self.assertGreater(stats["guard_exact_blocks"], 0)
        self.assertAlmostEqual(diag["cond_min"], dense, delta=1e-13 * dense)
        applied = []

        def per_sector(intervals):
            applied.append(True)
            intervals = list(intervals)
            lo = np.min([iv.score_low for iv in intervals], axis=0)
            up = np.min([iv.score_up for iv in intervals], axis=0)
            one = np.ones_like(lo)
            return bond_channels.GuardInterval(
                sigma_max_low=one, sigma_max_up=one, sigma_min_low=lo, sigma_min_up=up,
                rho=np.max([iv.rho for iv in intervals], axis=0),
                valid=np.all([iv.valid for iv in intervals], axis=0))
        with mock.patch.object(so_bond, "combine_sector_intervals", per_sector):
            _, mdiag, mstats = _interval_dress(fx, "batch", xpk, gp, l0, "decide", scale=3.0,
                                               cond_tol=cond_tol)
        self.assertTrue(applied)
        self.assertIsInstance(mdiag["cond_min"], bond_channels.GuardBracket)
        self.assertEqual(mstats["guard_exact_blocks"], 0)
        self.assertGreater(mdiag["cond_min"].low, dense)      # the bracket misses the minimum


def _device_inputs(xp, fx, kind):
    xd, xpk, gd, gp, l0 = dress_inputs(fx, kind)
    dev = so_bond.on_module
    return (xd, xpk, gd, gp, l0), (dev(xd, xp), dev(xpk, xp), dev(gd, xp), dev(gp, xp))


class TestStrictDress(unittest.TestCase):
    """Strict mode: any numpy function reaching a device array raises."""

    def _check(self, fx, kind, layout):
        with strict_fake_cupy() as xp:
            (xd, xpk, gd, gp, l0), (dxd, dxp, dgd, dgp) = _device_inputs(xp, fx, kind)
            x, g, dx, dg = (xd, gd, dxd, dgd) if layout == "dense" else (xpk, gp, dxp, dgp)
            ref, rdiag = _host_dress(fx, kind, x, g, l0, layout)
            plan = dress_plan(fx, layout, kind)
            for mode in ("always", "decide"):
                with self.subTest(layout=layout, kind=kind, mode=mode):
                    diag, stats = {}, {}
                    # dense: bond_channels.resolve_conditioning_guard (non-SO code,
                    # not edited here) gathers the exact blocks with a HOST index
                    # (mat_flat[idx]); CuPy accepts that index with an implicit
                    # copy, the strict fake only when allowed by name
                    ctx = allow_numpy("host_index") if layout == "dense" else _null()
                    with ctx:
                        chi = so_bond.so_bond_dress(dx, dg, plan=plan, l0=l0,
                                                    spatial_shape=fx.spatial_shape,
                                                    cond_tol=COND_TOL, diagnostics=diag,
                                                    guard_exact=mode, stats=stats)
                    for b in _blocks(chi):
                        self.assertTrue(is_device(b))
                    for a, b in zip(_blocks(chi), _blocks(ref)):
                        np.testing.assert_array_equal(xp.asnumpy(a), b)
                    if mode == "always":
                        self.assertEqual(diag, rdiag)
                        self.assertGreater(stats["guard_exact_blocks"], 0)
                    else:
                        br = diag["cond_min"]
                        self.assertIsInstance(br, bond_channels.GuardBracket)
                        self.assertLessEqual(br.low, rdiag["cond_min"])
                        self.assertLessEqual(rdiag["cond_min"], br.up)
                        self.assertEqual(stats["guard_exact_blocks"], 0)

    def test_dense_exact_and_decide(self):
        for fx, _name in FIXTURES:
            for kind in KINDS:
                self._check(fx, kind, "dense")

    def test_packed_exact_and_decide(self):
        for fx, _name in FIXTURES:
            for kind in KINDS:
                self._check(fx, kind, "sz_packed")

    def test_packed_svd_guard_gathers_on_the_host(self):
        """``guard_method = "svd"`` on a device batch: every block is copied
        to the host and decomposed (no interval), with the host result."""
        fx = FIXTURE_SZ_GRID
        with strict_fake_cupy() as xp:
            (xd, xpk, gd, gp, l0), (_dxd, dxp, _dgd, dgp) = _device_inputs(xp, fx, "batch")
            ref, rdiag = _host_dress(fx, "batch", xpk, gp, l0, "sz_packed")
            diag, stats = {}, {}
            with mock.patch.object(bond_channels, "bond_conditioning_interval",
                                   side_effect=AssertionError("no interval")):
                chi = so_bond.so_bond_dress(dxp, dgp, plan=dress_plan(fx, "sz_packed", "batch"),
                                            l0=l0, spatial_shape=fx.spatial_shape,
                                            cond_tol=COND_TOL, diagnostics=diag,
                                            guard_method="svd", stats=stats)
            self.assertEqual(diag, rdiag)
            n = xpk.lead_shape[0] * xpk.lead_shape[1]
            self.assertEqual((stats["guard_exact_blocks"], stats["guard_blocks"]), (n, n))
            for a, b in zip(chi.blocks, ref.blocks):
                np.testing.assert_array_equal(xp.asnumpy(a), b)

    def test_exact_gather_device_index(self):
        """The exact blocks of every sector are gathered with a DEVICE index
        (``mat_s[xp.asarray(idx)]``); no host index reaches a device array."""
        fx = FIXTURE_SZ_GRID
        keys = []
        real = StrictDeviceArray.__getitem__

        def spy(self, key):
            keys.append(key)
            return real(self, key)
        with strict_fake_cupy() as xp:
            (_xd, xpk, _gd, gp, l0), (_dxd, dxp, _dgd, dgp) = _device_inputs(xp, fx, "batch")
            with mock.patch.object(StrictDeviceArray, "__getitem__", spy):
                so_bond.so_bond_dress(dxp, dgp, plan=dress_plan(fx, "sz_packed", "batch"),
                                      l0=l0, spatial_shape=fx.spatial_shape, cond_tol=COND_TOL,
                                      guard_exact="always")
        gathers = [k for k in keys if is_device(k) and k.ndim == 1
                   and np.issubdtype(k.dtype, np.integer)]
        self.assertEqual(len(gathers), len(xpk.sector_map.sizes))      # one per sector
        self.assertTrue(all(g is gathers[0] for g in gathers))         # one index transfer
        self.assertFalse([k for k in keys if isinstance(k, np.ndarray) and k.ndim > 0])

    def test_refusals_on_device(self):
        fx = FIXTURE_SZ_GRID
        with strict_fake_cupy() as xp:
            (xd, xpk, gd, gp, l0), (dxd, dxp, dgd, dgp) = _device_inputs(xp, fx, "batch")
            plan = dress_plan(fx, "sz_packed", "batch")
            with self.assertRaises(ValueError) as cm:
                so_bond.so_bond_dress(dxp, gp, plan=plan, l0=l0, spatial_shape=fx.spatial_shape)
            self.assertIn("gamma_b is on the array module numpy, X on cupy", str(cm.exception))
            bad = PackedArrays(dxp.sector_map, tuple(b.copy() for b in dxp.blocks))
            bad.blocks[1][0, 0, 0, 0] = np.nan
            with self.assertRaises(so_bond.NonFiniteError):
                so_bond.so_bond_dress(bad, dgp, plan=plan, l0=l0,
                                      spatial_shape=fx.spatial_shape)
            # the dense device check: one device reduction per input, pulled
            # explicitly, refused before the dressing runs
            dplan = dress_plan(fx, "dense", "batch")
            for arg in ("X", "gamma_b"):
                x_in, g_in = dxd.copy(), dgd.copy()
                (x_in if arg == "X" else g_in)[(0,) * (x_in.ndim if arg == "X"
                                                       else g_in.ndim)] = np.nan
                with self.subTest(dense=arg), self.assertRaisesRegex(
                        so_bond.NonFiniteError,
                        "^so_bond_dress: {} has non-finite entries$".format(arg)), \
                        mock.patch.object(bond_channels, "dress_batch",
                                          side_effect=AssertionError("dressed")):
                    so_bond.so_bond_dress(x_in, g_in, plan=dplan, l0=l0,
                                          spatial_shape=fx.spatial_shape)
            for kw in (dict(guard_method="exact"), dict(guard_exact="never")):
                with self.assertRaises(ValueError):
                    so_bond.so_bond_dress(dxp, dgp, plan=plan, l0=l0,
                                          spatial_shape=fx.spatial_shape, **kw)


class _null:
    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


if __name__ == "__main__":
    unittest.main()
