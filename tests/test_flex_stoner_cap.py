"""``[mode.param] flex_stoner_cap``: scaled ladders past the RPA pole (#428).

The first maps of a cold start can have a Stoner factor above 1. With the
option set, such a map runs its RPA ladders on the interaction scaled by
``cap / factor``; the second order and the Hartree-Fock term keep the full
interaction, and a scaled map is never accepted as converged.

* :class:`TestParameter` -- accepted and refused values.
* :class:`TestScaledMap` -- one map: the scaled factor equals the cap, the
  effective interaction against the formula, the second order on every path.
* :class:`TestLoop` -- complete runs: untouched below the pole, the same
  solution as without the option, the same result on all paths, and the run
  that settles on a scaled map.
"""
import contextlib
import logging
import os
import shutil
import tempfile
import unittest
from unittest import mock

import numpy as np

from hwave.solver.flex import FLEX
from tests import test_flex_spin_orbital as so
from tests.gpu_requirement import requires_cuda
from tests.test_flex_sigma_hermitian import _dimer_solver, _write_dimer

try:
    import sparse_ir  # noqa: F401
    _HAVE_SPARSE_IR = True
except ImportError:
    _HAVE_SPARSE_IR = False

_HF = {"scheme": "general", "flex_hartree_fock": True}
_IR = dict(_HF, Nmat=256, matsubara_basis="ir", ir_wmax=20.0)
_PATHS = {"reduced": {}, "general": {"scheme": "general"}, "hf": _HF}


class _Base(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="flex_cap_")
        self.addCleanup(shutil.rmtree, self.d, True)

    def _dimer(self, U=4.0, V=None, **par):
        p = dict(T=0.3, Nmat=64, IterationMax=300, EPS=8, Mix=0.3, mixing_scheme="anderson")
        p.update(par)
        return _dimer_solver(self.d, _write_dimer(self.d, U, V=V), **p)

    def _so(self, spin_orbital, U=4.0, **par):
        """The two-orbital chain with the on-site repulsion ``U``."""
        d = os.path.join(self.d, "so%d" % spin_orbital)
        os.makedirs(d, exist_ok=True)
        files = so._write_model(d, spin_orbital)
        so._wfile(os.path.join(d, files["CoulombIntra"]), "CoulombIntra", so.NP,
                  [(0, 0, 0, a + 1, a + 1, U, 0.0) for a in range(so.NP)])
        return so._build(d, files, so=spin_orbital, nmat=32,
                         **dict(dict(T=0.1, EPS=9, Mix=0.3), **par))

    @contextlib.contextmanager
    def _messages(self):
        records = []
        handler = logging.Handler(level=logging.WARNING)
        handler.emit = lambda r: records.append(r.getMessage())
        log = logging.getLogger("hwave.solver.flex")
        log.addHandler(handler)
        try:
            yield records
        finally:
            log.removeHandler(handler)

    def _solve(self, s, gi):
        """Solve; returns the largest Stoner factor of every map and keeps
        the bubble and the (unscaled) vertices of the last in ``self.last``."""
        seen, real = [], s._stoner_factors

        def spy(chi0q, channels):
            out = real(chi0q, channels)
            seen.append(max(e[0] for e in out.values()))
            self.last = chi0q, tuple(channels)
            return out

        with mock.patch.object(s, "_stoner_factors", spy):
            s.solve(gi, self.d)
        return seen


class TestParameter(_Base):
    def test_default_is_off(self):
        self.assertIsNone(self._dimer()[0].flex_stoner_cap)

    def test_accepted(self):
        for v in (0.98, np.float64(0.5)):
            self.assertEqual(self._dimer(flex_stoner_cap=v)[0].flex_stoner_cap, float(v))

    def test_refused(self):
        for v in (0, 0.0, 1, 1.0, -0.5, 1.5, float("nan"), float("inf"), True, False, "0.98",
                  [0.98]):
            with self.subTest(v), self.assertRaisesRegex(ValueError, "flex_stoner_cap"):
                self._dimer(flex_stoner_cap=v)

    def test_refused_with_bond_channels(self):
        with self.assertRaisesRegex(ValueError, "flex_stoner_cap.*longitudinal_bond_channels"):
            self._dimer(flex_stoner_cap=0.98, longitudinal_bond_channels=True, **_HF)


class TestScaledMap(_Base):

    def test_factor_is_the_cap(self):
        for name, extra in dict(_PATHS, inter=dict(_HF, V=0.4)).items():
            for cap in (0.6, 0.98):
                with self.subTest(name, cap=cap):
                    s, gi = self._dimer(IterationMax=1, flex_stoner_cap=cap, **extra)
                    lam, = self._solve(s, gi)
                    self.assertGreater(lam, 1.2)
                    self.assertAlmostEqual(s._stoner_scale, cap / lam, places=12)
                    self.assertEqual(s.scf_capped_iterations, 1)
                    chi0q, channels = self.last
                    scaled = [(n, w * s._stoner_scale) for n, w in channels]
                    got = max(e[0] for e in s._stoner_factors(chi0q, scaled).values())
                    self.assertAlmostEqual(got, cap, places=10)

    def test_reduced_effective_interaction(self):
        """V = W chi0 W + s^2 W (3/2 chi_s + 1/2 chi_c - 2 chi0) W with the
        ladders of s W."""
        s, gi = self._dimer(IterationMax=1, flex_stoner_cap=0.9)
        box, real = [], s._calc_veff

        def spy(chi0q, chi_s, chi_c, ham):
            box.append((np.array(ham), real(chi0q, chi_s, chi_c, ham)))
            return box[-1][1]

        with mock.patch.object(s, "_calc_veff", spy):
            self._solve(s, gi)
        (ham, v), = box
        x = s._stoner_scale
        self.assertLess(x, 0.8)
        chi0q, ((_, w_s), (_, w_c)) = self.last
        n = w_s.shape[-1]
        chi0q, W, one = chi0q.reshape(v.shape), ham.reshape(-1, n, n) / x, np.eye(n)
        self.assertAlmostEqual(np.abs(W).max(), 4.0, places=12)       # the U of the model
        chi_s = np.linalg.solve(one + x * chi0q @ w_s, chi0q)
        chi_c = np.linalg.solve(one + x * chi0q @ w_c, chi0q)
        ref = W @ (chi0q + x ** 2 * (1.5 * chi_s + 0.5 * chi_c - 2 * chi0q)) @ W
        np.testing.assert_allclose(v, ref, rtol=0, atol=1e-10 * np.abs(ref).max())

    def _sigma(self, build, scale):
        """The self-energy of one full-step map with the ladder scale set."""
        def fixed(this):
            this._stoner_scale = scale
            return scale

        s, gi = build(IterationMax=1, Mix=1.0, mixing_scheme="linear")
        with mock.patch.object(FLEX, "_update_stoner_scale", fixed):
            s.solve(gi, self.d)
        return np.asarray(s.sigma)

    def test_second_order_is_not_scaled(self):
        """The part above second order vanishes as s^3, so at small s every
        path is left with its full second order. That is taken here from the
        unscaled map of a weak interaction, Sigma(e U) / e^2."""
        def dimer(extra):
            return lambda U=4.0, **p: self._dimer(U=U, **dict(p, **extra))

        e = 1e-4
        for name, extra in _PATHS.items():
            with self.subTest(name):
                f = dimer(dict(extra, flex_stoner_cap=0.9))
                weak = self._sigma(lambda **p: f(U=4.0 * e, **p), 1.0)
                if name == "hf":            # leaves out the first order
                    weak = weak - weak.mean(axis=1, keepdims=True)
                got = self._sigma(f, e)
                if name == "hf":
                    got = got - got.mean(axis=1, keepdims=True)
                ref = weak / e ** 2
                self.assertGreater(np.abs(ref).max(), 0.1)
                np.testing.assert_allclose(got, ref, rtol=0, atol=2e-3 * np.abs(ref).max())

    def test_spin_orbital_map_equals_the_spin_free_one(self):
        out = []
        for spin_orbital in (False, True):
            s, gi = self._so(spin_orbital, IterationMax=1, flex_stoner_cap=0.9)
            lam, = self._solve(s, gi)
            self.assertGreater(lam, 1.05)
            out.append((s._stoner_scale, np.asarray(gi["sigma_fluct"])))
        (xa, a), (xb, b) = out
        self.assertAlmostEqual(xa, xb, places=11)
        self.assertGreater(np.abs(a).max(), 1e-2)
        for i in (0, so.NP):
            np.testing.assert_allclose(b[..., i:i + so.NP, i:i + so.NP], a, rtol=0, atol=1e-10)

    def test_factor_not_available(self):
        s, gi = self._dimer(IterationMax=1, flex_stoner_cap=0.9)
        with mock.patch.object(s, "_stoner_factors", lambda *a: None), \
                self._messages() as out:
            s.solve(gi, self.d)
        self.assertEqual(s._stoner_scale, 1.0)
        self.assertTrue(any("is not scaled" in m for m in out))


class TestLoop(_Base):

    def test_untouched_below_the_pole(self):
        """A run whose factor never reaches 1 is the run without the option,
        also when the factor exceeds the cap."""
        for name, extra in _PATHS.items():
            with self.subTest(name):
                a, ga = self._dimer(U=2.0, **extra)
                b, gb = self._dimer(U=2.0, flex_stoner_cap=0.3, **extra)
                self._solve(a, ga)
                lam = self._solve(b, gb)
                self.assertTrue(0.3 < max(lam) < 1.0, max(lam))
                self.assertTrue(b.scf_converged)
                self.assertEqual(b.scf_capped_iterations, 0)
                self.assertEqual(a.scf_iterations, b.scf_iterations)
                np.testing.assert_allclose(b.sigma, a.sigma, rtol=0, atol=1e-13)

    def test_same_solution(self):
        """At U = 4, T = 0.3 the loop without the option reaches the causal
        solution as well."""
        sigma = {}
        for name, extra in _PATHS.items():
            with self.subTest(name):
                a, ga = self._dimer(**extra)
                b, gb = self._dimer(flex_stoner_cap=0.95, **extra)
                a.solve(ga, self.d)
                lam = self._solve(b, gb)
                self.assertTrue(a.scf_converged and b.scf_converged)
                self.assertGreater(lam[0], 1.2)
                self.assertGreaterEqual(b.scf_capped_iterations, 1)
                self.assertEqual(b._stoner_scale, 1.0)        # the last map
                self.assertLess(b.sigma_max_im_eigenvalue, 0.0)
                np.testing.assert_allclose(b.sigma, a.sigma, rtol=0,
                                           atol=1e-5 * np.abs(a.sigma).max())
                sigma[name] = np.array(b.sigma)
        np.testing.assert_allclose(sigma["general"], sigma["reduced"], rtol=0, atol=1e-9)

    @unittest.skipUnless(_HAVE_SPARSE_IR, "needs sparse_ir")
    def test_ir(self):
        a, ga = self._dimer(**dict(_IR, mixing_scheme="linear", IterationMax=1000))
        b, gb = self._dimer(flex_stoner_cap=0.95, **_IR)
        a.solve(ga, self.d)
        b.solve(gb, self.d)
        self.assertTrue(a.scf_converged and b.scf_converged)
        self.assertGreaterEqual(b.scf_capped_iterations, 1)
        self.assertLess(max(a.sigma_max_im_eigenvalue, b.sigma_max_im_eigenvalue), 0.0)
        np.testing.assert_allclose(b.sigma, a.sigma, rtol=0, atol=1e-5 * np.abs(a.sigma).max())

    def test_strong_coupling_reaches_a_causal_solution(self):
        for name, extra in _PATHS.items():
            with self.subTest(name):
                s, gi = self._dimer(U=6.0, flex_stoner_cap=0.95, **extra)
                lam = self._solve(s, gi)
                self.assertTrue(s.scf_converged)
                self.assertGreater(lam[0], 2.0)
                self.assertLess(lam[-1], 1.0)
                self.assertLess(s.sigma_max_im_eigenvalue, 0.0)

    def test_settling_on_a_scaled_map_is_not_convergence(self):
        """The solution at U = 4, T = 0.3 has the factor 0.83. A cap well
        below it leaves a fixed point of the scaled interaction."""
        for name, extra in _PATHS.items():
            with self.subTest(name):
                s, gi = self._dimer(flex_stoner_cap=0.4, **extra)
                with self._messages() as out:
                    lam = self._solve(s, gi)
                self.assertFalse(s.scf_converged)
                self.assertLess(s.scf_iterations, 300)
                self.assertEqual(s.scf_capped_iterations, s.scf_iterations)
                self.assertGreaterEqual(lam[-1], 1.0)
                settled = [m for m in out if "settled while flex_stoner_cap" in m]
                self.assertEqual(len(settled), 1)
                self.assertIn("closer to 1", settled[0])
                self.assertTrue(any("did not converge after {} iterations".format(
                    s.scf_iterations) in m for m in out))

    def test_last_map_scaled_writes_the_full_susceptibility(self):
        for name, extra in _PATHS.items():
            with self.subTest(name):
                s, gi = self._dimer(IterationMax=1, flex_stoner_cap=0.9, **extra)
                with self._messages() as out:
                    self._solve(s, gi)
                self.assertTrue(any("written for the full interaction" in m for m in out))
                chi0q, channels = self.last
                n = channels[0][1].shape[-1]
                bub = np.asarray(chi0q).reshape(chi0q.shape[:2] + (n, n))
                for key, (_, w) in zip(("chiq_s", "chiq_c"), channels):
                    ref = np.linalg.solve(np.eye(n) + bub @ np.asarray(w).reshape(-1, n, n), bub)
                    got = np.asarray(gi[key]).reshape(ref.shape)
                    np.testing.assert_allclose(got, ref, rtol=0, atol=1e-10 * np.abs(ref).max())

    def test_spin_orbital(self):
        """The spin-orbital encoding of a spin-free model: the same loop."""
        out = []
        for spin_orbital in (False, True):
            s, gi = self._so(spin_orbital, flex_stoner_cap=0.95)
            self._solve(s, gi)
            self.assertTrue(s.scf_converged)
            self.assertGreaterEqual(s.scf_capped_iterations, 1)
            out.append((s, np.asarray(gi["sigma_fluct"])))
        (a, x), (b, y) = out
        self.assertEqual(a.scf_iterations, b.scf_iterations)
        self.assertEqual(a.scf_capped_iterations, b.scf_capped_iterations)
        np.testing.assert_allclose(y[..., :so.NP, :so.NP], x, rtol=0, atol=1e-8)

    def test_spin_orbital_last_map_scaled(self):
        s, gi = self._so(True, IterationMax=1, flex_stoner_cap=0.9)
        self._solve(s, gi)
        self.assertLess(s._stoner_scale, 1.0)
        chi0q, ((_, w),) = self.last
        n = w.shape[-1]
        bub = np.asarray(chi0q).reshape(chi0q.shape[:2] + (n, n))
        ref = np.linalg.solve(np.eye(n) + bub @ np.asarray(w), bub)
        got = np.asarray(gi["chiq"]).reshape(ref.shape)
        np.testing.assert_allclose(got, ref, rtol=0, atol=1e-10 * np.abs(ref).max())

    def test_passes_of_the_criterion_are_of_one_interaction(self):
        """The Hartree-Fock loop asks for three consecutive passes; passes on
        scaled maps do not count towards those of the full interaction."""
        scales = iter((0.5, 0.5, 1.0, 1.0, 1.0, 1.0))

        def scripted(this):
            this._stoner_scale = next(scales)
            return this._stoner_scale

        s, gi = self._dimer(flex_stoner_cap=0.9, **_HF)
        with mock.patch.object(FLEX, "_update_stoner_scale", scripted), \
                mock.patch("hwave.solver.flex_mixing.residuals", lambda *a, **k: (0.0,) * 3):
            s.solve(gi, self.d)
        self.assertTrue(s.scf_converged)
        self.assertEqual(s.scf_iterations, 5)

    def test_second_solve_starts_fresh(self):
        s, gi = self._dimer(IterationMax=1, flex_stoner_cap=0.9)
        s.solve(gi, self.d)
        self.assertEqual(s.scf_capped_iterations, 1)
        s.max_iter = 0
        s.solve(gi, self.d)
        self.assertEqual((s._stoner_scale, s.scf_capped_iterations), (1.0, 0))


@requires_cuda
class TestDevice(_Base):
    def test_device_equals_host(self):
        for name, extra in _PATHS.items():
            with self.subTest(name):
                self._compare(lambda gpu: self._dimer(gpu=gpu, flex_stoner_cap=0.95, **extra))
        for n_map, cap in ((None, 0.95), (1, 0.9)):
            with self.subTest("spin-orbital", n_map=n_map):
                extra = {} if n_map is None else {"IterationMax": n_map}
                self._compare(lambda gpu: self._so(True, gpu=gpu, flex_stoner_cap=cap, **extra))

    def _compare(self, build):
        res = []
        for gpu in (False, True):
            s, gi = build(gpu)
            s.solve(gi, self.d)
            self.assertGreaterEqual(s.scf_capped_iterations, 1)
            res.append((s, gi))
        (a, ga), (b, gb) = res
        self.assertEqual(a.scf_iterations, b.scf_iterations)
        self.assertEqual(a.scf_capped_iterations, b.scf_capped_iterations)
        key = "chiq_s" if "chiq_s" in ga else "chiq"
        for x, y in ((a.sigma, b.sigma), (ga[key], gb[key])):
            np.testing.assert_allclose(y, x, rtol=0, atol=1e-8 * np.abs(x).max())


if __name__ == "__main__":
    unittest.main()
