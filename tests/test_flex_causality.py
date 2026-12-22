"""The causality check of the final FLEX self-energy (GitHub issue #433).

A causal self-energy has no positive eigenvalue of
``(Sigma - Sigma^dag) / 2i`` at ``w_n > 0``. A self-consistent iteration can
converge to a solution that violates this; every run
that executed at least one map therefore evaluates the largest eigenvalue
over the blocks, k and ``w_n > 0``, warns when it is positive beyond
rounding, and records it in the status file
(``sigma_max_im_eigenvalue``).

* :class:`TestKernel` -- ``flex_mixing.max_im_eigenvalue`` against the
  whole-array formula and on constructed matrices (sign, frequency half,
  off-diagonal-only violation, static part, limits).
* :class:`TestEveryLoop` -- the value of both self-consistency loops on every
  path equals the formula on the final self-energy: reduced and general,
  uniform grid and IR basis (on the nodes), Hartree-Fock, double counting,
  bond channels, spin-orbital.
* :class:`TestEndToEnd` -- ``hwave.qlms.run`` on a small lattice whose cold
  start converges to a non-causal solution, and on the same input with another
  ``Mix``, which converges to the causal one: the warning and the
  status file.
* :class:`TestNeverFailsTheSolve` -- a failure inside the check.
"""
import contextlib
import logging
import os
import shutil
import tempfile
import unittest
from unittest import mock

import numpy as np

from hwave import qlms
from hwave.solver import flex_mixing as fm
from hwave.solver.flex import FLEX
from tests.gpu_requirement import requires_cuda
from tests.test_flex_scf_status import _plain_input
from tests.test_flex_sigma_hermitian import _dimer_solver, _max_im_eig, _write_dimer
from tests.test_uhf_scf_status import read_status

try:
    import sparse_ir  # noqa: F401
    _HAVE_SPARSE_IR = True
except ImportError:
    _HAVE_SPARSE_IR = False

_KEY = "sigma_max_im_eigenvalue"
_LOGGER = "hwave.solver.flex"
_IR = dict(Nmat=256, matsubara_basis="ir", ir_wmax=20.0)


def _random(shape, seed=0):
    rng = np.random.default_rng(seed)
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def _not_causal(messages):
    return [m for m in messages if "not causal" in m]


class TestKernel(unittest.TestCase):

    def test_equals_the_whole_array_formula(self):
        for n in (1, 2, 3):
            for nblock in (1, 2):
                with self.subTest(n=n, nblock=nblock):
                    s = _random((nblock, 8, 5, n, n), seed=n)
                    value, scale = fm.max_im_eigenvalue(s)
                    self.assertIsInstance(value, float)
                    self.assertAlmostEqual(value, _max_im_eig(s), places=13)
                    self.assertEqual(scale, float(np.abs(s[:, 4:]).max()))

    def test_input_is_not_modified(self):
        s = _random((1, 4, 3, 2, 2))
        before = s.copy()
        fm.max_im_eigenvalue(s)
        np.testing.assert_array_equal(s, before)

    def test_sign_and_frequency_half(self):
        # -i gamma sign(w_n) is causal, its opposite is not, and only the
        # upper half (w_n > 0) of the axis counts
        sign = np.array([-1, -1, 1, 1.0])[None, :, None, None, None]
        for n in (1, 2):
            causal = -0.3j * sign * np.eye(n) * np.ones((1, 1, 3, 1, 1))
            self.assertAlmostEqual(fm.max_im_eigenvalue(causal)[0], -0.3, places=14)
            self.assertAlmostEqual(fm.max_im_eigenvalue(-causal)[0], 0.3, places=14)

    def test_one_violating_entry_is_found(self):
        base = -1j * np.eye(2) * np.ones((2, 6, 4, 1, 1))
        for block, freq, k in ((0, 3, 0), (1, 5, 3), (1, 4, 2)):
            s = base.copy()
            s[block, freq, k, 1, 1] = 0.25j
            self.assertAlmostEqual(fm.max_im_eigenvalue(s)[0], 0.25, places=14)
        s = base.copy()
        s[0, 2, 0, 1, 1] = 0.25j           # w_n < 0
        self.assertAlmostEqual(fm.max_im_eigenvalue(s)[0], -1.0, places=14)

    def test_off_diagonal_violation(self):
        # both diagonal elements have a negative imaginary part; the matrix
        # is not causal all the same: eigenvalues -0.1 +- 0.5
        s = np.zeros((1, 2, 1, 2, 2), dtype=complex)
        s[0, 1, 0] = [[-0.1j, 0.5j], [0.5j, -0.1j]]
        self.assertAlmostEqual(fm.max_im_eigenvalue(s)[0], 0.4, places=14)

    def test_static_hermitian_part_drops_out(self):
        s = _random((1, 6, 4, 3, 3))
        h = _random((1, 1, 4, 3, 3), seed=5)
        h = 10.0 * (h + np.conj(np.swapaxes(h, -1, -2)))
        self.assertAlmostEqual(fm.max_im_eigenvalue(s + h)[0], fm.max_im_eigenvalue(s)[0],
                               places=12)

    def test_zero_empty_and_not_finite(self):
        self.assertEqual(fm.max_im_eigenvalue(np.zeros((1, 4, 2, 2, 2), complex)), (0.0, 0.0))
        self.assertEqual(fm.max_im_eigenvalue(np.zeros((1, 0, 2, 2, 2), complex)), (0.0, 0.0))
        for bad in (np.nan, np.inf, -np.inf):
            s = np.zeros((1, 4, 2, 1, 1), complex)
            s[0, 3, 1] = 1j * bad
            self.assertTrue(np.isnan(fm.max_im_eigenvalue(s)[0]), bad)


class _TmpDir(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="flex_causality_")
        self.addCleanup(shutil.rmtree, self.d, True)
        # qlms.run sets the root level; put it back
        root = logging.getLogger()
        self.addCleanup(root.setLevel, root.level)

    @contextlib.contextmanager
    def _warnings(self):
        """The WARNING messages of the FLEX solver (possibly none)."""
        records = []
        handler = logging.Handler(level=logging.WARNING)
        handler.emit = lambda record: records.append(record.getMessage())
        log = logging.getLogger(_LOGGER)
        log.addHandler(handler)
        try:
            yield records
        finally:
            log.removeHandler(handler)


class TestEveryLoop(_TmpDir):

    def _check(self, s, gi, ir=False):
        """One check per solve, with the formula's value; ``ir``: on the
        sampling nodes, not on the uniform output grid."""
        seen = []
        real = fm.max_im_eigenvalue

        def spy(sigma):
            seen.append(np.array(sigma))
            return real(sigma)

        with mock.patch.object(fm, "max_im_eigenvalue", spy), self._warnings() as out:
            s.solve(gi, self.d)
        self.assertEqual(len(seen), 1)
        self.assertEqual(s.sigma_max_im_eigenvalue, _max_im_eig(seen[0]))
        if not ir:
            np.testing.assert_allclose(s.sigma_max_im_eigenvalue, _max_im_eig(s.sigma),
                                       rtol=1e-10)
        else:
            self.assertEqual(seen[0].shape[1], s._ir_axF.n_freq)
            self.assertLess(s._ir_axF.n_freq, s.nmat)
        self.assertGreater(float(np.abs(seen[0]).max()), 1e-3)
        self.assertLess(s.sigma_max_im_eigenvalue, 0.0)
        self.assertEqual(_not_causal(out), [])
        return s

    def _dimer(self, V=None, **par):
        return _dimer_solver(self.d, _write_dimer(self.d, 1.5, V=V), **par)

    def test_reduced(self):
        self._check(*self._dimer())

    def test_general(self):
        self._check(*self._dimer(V=0.4, scheme="general"))

    def test_hartree_fock(self):
        self._check(*self._dimer(V=0.4, scheme="general", flex_hartree_fock=True))

    def test_double_counting(self):
        self._check(*self._dimer(scheme="general", flex_hartree_fock=True,
                                 flex_hf_double_counting="fll_noninteracting"))

    @unittest.skipUnless(_HAVE_SPARSE_IR, "needs sparse_ir")
    def test_ir_is_checked_on_the_nodes(self):
        for extra in ({}, {"scheme": "general"},
                      {"scheme": "general", "flex_hartree_fock": True}):
            with self.subTest(**{k: str(v) for k, v in extra.items()}):
                s, gi = self._dimer(**_IR, **extra)
                self._check(s, gi, ir=True)

    def test_bond_channels(self):
        from tests import test_flex_bond_gate as bg
        s, r = bg._flex({"IterationMax": 3})
        self._check(s, r.get_param("green"))

    def test_spin_orbital(self):
        from tests.test_flex_spin_orbital import _build, _write_model
        s, gi = _build(self.d, _write_model(self.d, True, soc=0.2), IterationMax=3)
        self._check(s, gi)

    def test_no_map_no_value(self):
        for extra in ({}, {"scheme": "general", "flex_hartree_fock": True}):
            with self.subTest(**{k: str(v) for k, v in extra.items()}):
                s, gi = self._dimer(IterationMax=1, **extra)
                s.solve(gi, self.d)
                self.assertIsNotNone(s.sigma_max_im_eigenvalue)
                # the value of an earlier solve does not survive
                s.max_iter = 0
                with self._warnings() as out:
                    s.solve(gi, self.d)
                self.assertIsNone(s.sigma_max_im_eigenvalue)
                self.assertEqual(_not_causal(out), [])

    def test_tolerance(self):
        s, _ = self._dimer()
        sigma = -1j * np.ones((1, 4, 1, 1, 1))
        for excess, warns in ((0.0, False), (0.5, False), (2.0, True)):
            sigma[0, 3] = 1j * excess * FLEX.SIGMA_CAUSALITY_RTOL
            for factor in (1.0, 1e-6, 1e6):         # relative to max |Sigma|
                with self._warnings() as out:
                    s._check_final_causality(factor * sigma)
                self.assertEqual(len(_not_causal(out)), int(warns), (excess, factor))

    def test_remedy_names_linear_mixing_after_anderson_only(self):
        sigma = 1j * np.ones((1, 4, 1, 1, 1))
        for scheme in ("linear", "anderson"):
            s, _ = self._dimer(mixing_scheme=scheme)
            with self._warnings() as out:
                s._check_final_causality(sigma)
            (message,) = _not_causal(out)
            self.assertIn("sigma_init", message)
            self.assertEqual('mixing_scheme = "linear"' in message, scheme == "anderson")

    def test_not_finite(self):
        s, _ = self._dimer()
        sigma = -1j * np.ones((1, 4, 1, 1, 1))
        for bad in (np.nan, np.inf):
            sigma[0, 3] = bad
            with self.subTest(bad), self._warnings() as out:
                s._check_final_causality(sigma)
            self.assertTrue(np.isnan(s.sigma_max_im_eigenvalue))
            self.assertEqual(len(out), 1)
            self.assertIn("not finite", out[0])
            self.assertEqual(_not_causal(out), [])
        # an overflow of the eigenvalue alone; the status file never has inf
        with mock.patch.object(fm, "max_im_eigenvalue", lambda s: (np.inf, 1.0)), \
                self._warnings() as out:
            s._check_final_causality(sigma)
        self.assertTrue(np.isnan(s.sigma_max_im_eigenvalue))
        self.assertIn("not finite", out[0])


class TestEndToEnd(_TmpDir):
    """The one-orbital tutorial at U = 2, T = 0.05 on 4 x 4 at half filling.
    With linear mixing at ``Mix = 0.04`` the cold start converges to a
    solution with a max eigenvalue of about +0.44; at ``Mix = 0.3`` it
    converges to the causal one (about -0.016). Both outcomes are unchanged
    under relative changes of U of 1e-4, 5e-4 and 1e-3 of either sign; at
    ``Mix`` between 0.05 and 0.1 they are not."""

    def _run(self, name, mix, **param):
        out = os.path.join(self.d, name)
        case = os.path.join(self.d, "in")
        inp = _plain_input(out, **dict(dict(T=0.05, Nmat=64, Mix=mix, EPS=6,
                                            IterationMax=1000), **param))
        if not os.path.isdir(case):
            shutil.copytree(inp["file"]["input"]["path_to_input"], case,
                            ignore=shutil.ignore_patterns("output*"))
            path = os.path.join(case, "coulombintra.dat")
            with open(path) as f:
                lines = f.read().splitlines()
            fields = lines[-1].split()
            fields[-2] = "2.0"
            with open(path, "w") as f:
                f.write("\n".join(lines[:-1] + [" ".join(fields)]) + "\n")
        inp["file"]["input"]["path_to_input"] = case
        inp["file"]["input"]["interaction"]["path_to_input"] = case
        if param.get("flex_hartree_fock"):
            inp["mode"]["calc_scheme"] = "general"
        with self._warnings() as warn:
            ret = qlms.run(input_dict=inp)
        table, _ = read_status(os.path.join(out, "scf_status.dat"))
        sigma = np.load(os.path.join(out, "sigma.npz"))["sigma"]
        return ret, table, sigma, warn

    def test_non_causal_solution(self):
        for name, extra in (("plain", {}), ("hf", {"flex_hartree_fock": True})):
            with self.subTest(name):
                ret, table, sigma, warn = self._run(name, 0.04, **extra)
                self.assertTrue(ret["scf_converged"])
                value = _max_im_eig(sigma)
                self.assertGreater(value, 0.1)
                np.testing.assert_allclose(float(table[_KEY]), value, rtol=1e-10)
                self.assertEqual(table["converged"], "true")
                messages = _not_causal(warn)
                self.assertEqual(len(messages), 1)
                self.assertIn("{:.3e}".format(float(table[_KEY])), messages[0])
                self.assertIn("not a physical", messages[0])
                self.assertNotIn("mixing_scheme", messages[0])       # is linear already
                self.assertIn("sigma_init", messages[0])

    def test_causal_solution(self):
        ret, table, sigma, warn = self._run("causal", 0.3)
        self.assertTrue(ret["scf_converged"])
        self.assertLess(_max_im_eig(sigma), -1e-3)
        np.testing.assert_allclose(float(table[_KEY]), _max_im_eig(sigma), rtol=1e-10)
        self.assertEqual(_not_causal(warn), [])

    def test_unconverged_run(self):
        # recorded and reported as well, and the warning does not claim
        # convergence
        with mock.patch.object(FLEX, "_calc_convergence", lambda *a: 1.0):
            ret, table, sigma, warn = self._run("cut", 0.04, IterationMax=350)
        self.assertFalse(ret["scf_converged"])
        self.assertEqual(table["converged"], "false")
        self.assertGreater(float(table[_KEY]), 0.1)
        messages = _not_causal(warn)
        self.assertEqual(len(messages), 1)
        self.assertNotIn("converged", messages[0])


class TestNeverFailsTheSolve(_TmpDir):

    def test_failure_is_reported_and_recorded_as_nan(self):
        def boom(*a, **k):
            raise MemoryError("simulated out-of-memory in the diagnostic")

        for name, extra in (("plain", {}), ("hf", {"flex_hartree_fock": True})):
            with self.subTest(name):
                out = os.path.join(self.d, name)
                inp = _plain_input(out, IterationMax=3, **extra)
                if extra:
                    inp["mode"]["calc_scheme"] = "general"
                with mock.patch.object(fm, "max_im_eigenvalue", boom), \
                        self._warnings() as warn:
                    ret = qlms.run(input_dict=inp)
                self.assertTrue(any("causality check" in m and "skipped" in m
                                    and "MemoryError" in m for m in warn))
                self.assertEqual(ret["scf_iterations"], 3)
                table, _ = read_status(os.path.join(out, "scf_status.dat"))
                self.assertEqual(table[_KEY], "nan")
                self.assertTrue(os.path.exists(os.path.join(out, "sigma.npz")))


@requires_cuda
def test_kernel_on_the_device_matches_the_host():
    import cupy
    for n in (1, 2, 3):
        s = _random((2, 8, 5, n, n), seed=n)
        value, scale = fm.max_im_eigenvalue(cupy.asarray(s))
        ref, ref_scale = fm.max_im_eigenvalue(s)
        assert isinstance(value, float) and isinstance(scale, float)
        np.testing.assert_allclose((value, scale), (ref, ref_scale), rtol=1e-12)


@requires_cuda
def test_gpu_run_records_the_host_value():
    from tests.test_flex_gpu import _run_flex
    _, host = _run_flex(gpu=False, return_solver=True)
    _, dev = _run_flex(gpu=True, return_solver=True)
    assert host.sigma_max_im_eigenvalue < 0
    np.testing.assert_allclose(dev.sigma_max_im_eigenvalue, host.sigma_max_im_eigenvalue,
                               rtol=1e-8)


if __name__ == "__main__":
    unittest.main()
