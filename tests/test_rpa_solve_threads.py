#!/usr/bin/env python3
"""Thread use of the RPA channel solve and the threaded linear algebra (issue #391).

* The serial branch of ``RPA._solve_rpa`` runs numpy's batched solve with the
  BLAS pinned to one thread: a multithreaded OpenBLAS makes the many tiny
  (16 x 16) LAPACK calls several times slower, not faster.
* With the serial branch pinned, the frequency-chunked thread pool gives the
  serial result bit for bit (every matrix goes through the same
  single-threaded LAPACK call; the chunks only split the frequency axis).
* The number of worker threads is capped below the thread limit of the loaded
  OpenBLAS build (``MAX_THREADS``), which a larger pool exceeds and crashes.
* Without threadpoolctl the solve stays serial and says so once.

Every test is independent of the machine's core count (the core count, the
OpenBLAS limit and the presence of threadpoolctl are patched).
"""

import logging
import os
import unittest
from unittest import mock

import numpy as np

import hwave.solver.rpa as rpa_module
from hwave.solver import threaded as tl


def _stub(nvol):
    class LatticeStub:
        pass

    stub = object.__new__(rpa_module.RPA)
    stub.lattice = LatticeStub()
    stub.lattice.nvol = nvol
    return stub


def _case(nmat=1024, nvol=4, ndx=16, seed=11):
    # nmat * nvol * ndx^2 >= 1e6 and ndx >= 16: the shape the pool takes
    rng = np.random.default_rng(seed)
    shape = (nmat, nvol, ndx, ndx)
    chi0q = 0.05 * (rng.standard_normal(shape) + 1j * rng.standard_normal(shape))
    ham = 0.3 * (rng.standard_normal((nvol, ndx, ndx)) + 0j)
    return _stub(nvol), chi0q, ham


def _solve(stub, chi0q, ham, threads):
    env = {"HWAVE_RPA_THREADS": threads}
    with mock.patch.dict(os.environ, env):
        return rpa_module.RPA._solve_rpa(stub, chi0q, ham)


def _visible_blas():
    if not tl.available():
        return []
    from threadpoolctl import threadpool_info
    return [i for i in threadpool_info() if i.get("user_api") == "blas"]


class _CapReset(unittest.TestCase):
    """Reset the cached worker cap and the once-only warnings around a test."""

    def setUp(self):
        self._saved = (tl._max_workers, tl._warned, set(tl._warned_caps))
        tl._max_workers = None
        tl._warned = False
        tl._warned_caps.clear()

    def tearDown(self):
        tl._max_workers, tl._warned = self._saved[0], self._saved[1]
        tl._warned_caps.clear()
        tl._warned_caps.update(self._saved[2])


class TestSerialBranchPinsTheBlas(unittest.TestCase):

    def test_serial_branch_enters_the_single_thread_region(self):
        stub, chi0q, ham = _case(nmat=8, nvol=2, ndx=4)
        entered = []
        real = tl.single_blas_thread

        def spy():
            entered.append(True)
            return real()

        with mock.patch.object(tl, "single_blas_thread", side_effect=spy):
            _solve(stub, chi0q, ham, "1")
        self.assertEqual(entered, [True])

    def test_serial_solve_runs_with_one_blas_thread(self):
        blas = _visible_blas()
        if not blas:
            # Apple Accelerate is invisible to threadpoolctl; OpenBLAS (CI) is not
            self.skipTest("no BLAS visible to threadpoolctl")
        from threadpoolctl import threadpool_info
        stub, chi0q, ham = _case(nmat=8, nvol=2, ndx=4)
        seen = []
        real_solve = np.linalg.solve

        def spy(a, b):
            seen.append([i["num_threads"] for i in threadpool_info()
                         if i.get("user_api") == "blas"])
            return real_solve(a, b)

        with mock.patch.object(np.linalg, "solve", side_effect=spy):
            _solve(stub, chi0q, ham, "1")
        self.assertEqual(len(seen), 1)
        self.assertTrue(all(n == 1 for n in seen[0]), seen)

    def test_single_thread_regions_nest(self):
        # a pinned section reached from inside another one must not deadlock
        import threading
        done = []

        def nested():
            with tl.single_blas_thread():
                with tl.single_blas_thread():
                    done.append(True)

        t = threading.Thread(target=nested, daemon=True)
        t.start()
        t.join(10)
        self.assertEqual(done, [True])

    def test_serial_and_threaded_solves_are_bitwise_equal(self):
        if not tl.available():
            self.skipTest("threadpoolctl is not installed")
        stub, chi0q, ham = _case()
        with mock.patch.object(rpa_module.RPA, "_solve_rpa_parallel",
                               side_effect=rpa_module.RPA._solve_rpa_parallel) as par:
            threaded = _solve(stub, chi0q, ham, "4")
        self.assertEqual(par.call_count, 1)                    # the pool ran
        serial = _solve(stub, chi0q, ham, "1")
        self.assertTrue(np.array_equal(serial, threaded))


class TestWorkerCap(_CapReset):

    def test_max_threads_is_read_from_the_openblas_config(self):
        cfg = "OpenBLAS 0.3.23.dev  USE64BITINT DYNAMIC_ARCH NO_AFFINITY armv8 MAX_THREADS=64"
        self.assertEqual(tl._parse_max_threads(cfg), 64)
        self.assertIsNone(tl._parse_max_threads("OpenBLAS 0.3.23 DYNAMIC_ARCH"))
        self.assertIsNone(tl._parse_max_threads(None))

    def test_cap_is_one_below_the_openblas_limit(self):
        with mock.patch.object(tl, "_openblas_max_threads", return_value=64):
            self.assertEqual(tl.max_workers(), 63)

    def test_cap_falls_back_when_the_limit_is_unknown(self):
        with mock.patch.object(tl, "_openblas_max_threads", return_value=None):
            self.assertEqual(tl.max_workers(), tl.FALLBACK_MAX_WORKERS)
        self.assertEqual(tl.FALLBACK_MAX_WORKERS, 32)

    def test_cap_matches_the_loaded_openblas(self):
        ob = [i for i in _visible_blas() if i.get("internal_api") == "openblas"]
        if not ob:
            self.skipTest("no OpenBLAS visible to threadpoolctl")
        limit = tl._openblas_max_threads()
        self.assertIsNotNone(limit)
        self.assertEqual(tl.max_workers(), limit - 1)

    def test_explicit_request_above_the_cap_is_reduced_with_one_warning(self):
        if not tl.available():
            self.skipTest("threadpoolctl is not installed")
        with mock.patch.object(tl, "_openblas_max_threads", return_value=64), \
                self.assertLogs("qlms.solver.threaded", level="WARNING") as logs:
            self.assertEqual(tl._effective_workers(128), 63)
            self.assertEqual(tl._effective_workers(128), 63)
            self.assertEqual(tl._effective_workers(8), 8)
        self.assertEqual(len(logs.records), 1)
        self.assertIn("128", logs.output[0])
        self.assertIn("63", logs.output[0])

    def test_all_cores_request_is_capped(self):
        if not tl.available():
            self.skipTest("threadpoolctl is not installed")
        with mock.patch.object(tl, "_openblas_max_threads", return_value=64), \
                mock.patch.object(tl.os, "cpu_count", return_value=128), \
                self.assertLogs("qlms.solver.threaded", level="WARNING"):
            self.assertEqual(tl._effective_workers(-1), 63)

    def test_rpa_threads_env_is_capped(self):
        if not tl.available():
            self.skipTest("threadpoolctl is not installed")
        stub, chi0q, ham = _case(nmat=64, nvol=64, ndx=16)
        with mock.patch.object(tl, "_openblas_max_threads", return_value=8), \
                mock.patch.object(rpa_module.RPA, "_solve_rpa_parallel",
                                  side_effect=rpa_module.RPA._solve_rpa_parallel) as par, \
                self.assertLogs("qlms.solver.threaded", level="WARNING") as logs:
            _solve(stub, chi0q, ham, "128")
        self.assertEqual(par.call_args[0][3], 7)
        self.assertEqual(len(logs.records), 1)

    def test_default_worker_count(self):
        if not tl.available():
            self.skipTest("threadpoolctl is not installed")
        with mock.patch.dict(os.environ, {"HWAVE_RPA_THREADS": "0"}), \
                mock.patch.object(tl, "_openblas_max_threads", return_value=64):
            for cores, expected in ((1, 1), (2, 2), (8, 4), (128, 4)):
                with self.subTest(cores=cores), \
                        mock.patch.object(rpa_module.os, "cpu_count", return_value=cores):
                    self.assertEqual(rpa_module.rpa_solve_workers(), expected)
        # a tiny OpenBLAS limit bounds the default too (no warning: nothing was requested)
        tl._max_workers = None
        with mock.patch.dict(os.environ, {"HWAVE_RPA_THREADS": "0"}), \
                mock.patch.object(tl, "_openblas_max_threads", return_value=3), \
                mock.patch.object(rpa_module.os, "cpu_count", return_value=128), \
                mock.patch.object(tl.logger, "warning") as warn:
            self.assertEqual(rpa_module.rpa_solve_workers(), 2)
        warn.assert_not_called()

    def test_env_value_one_or_below_is_serial(self):
        for value in ("1", "-3"):
            with self.subTest(value=value), \
                    mock.patch.dict(os.environ, {"HWAVE_RPA_THREADS": value}):
                self.assertEqual(rpa_module.rpa_solve_workers(), 1)


class TestWithoutThreadpoolctl(_CapReset):

    def test_default_solve_warns_once_and_stays_serial(self):
        stub, chi0q, ham = _case()
        ref = np.linalg.solve(np.eye(16) + chi0q @ ham[np.newaxis], chi0q)
        with mock.patch.object(tl, "threadpool_limits", None), \
                mock.patch.object(rpa_module.RPA, "_solve_rpa_parallel") as par, \
                self.assertLogs("qlms.solver.threaded", level="WARNING") as logs:
            sol = _solve(stub, chi0q, ham, "0")
            _solve(stub, chi0q, ham, "0")
            _solve(stub, chi0q, ham, "4")       # an explicit request: no second warning
        par.assert_not_called()
        self.assertEqual(len(logs.records), 1)
        self.assertIn("threadpoolctl", logs.output[0])
        self.assertIn("pip install threadpoolctl", logs.output[0])
        np.testing.assert_allclose(sol, ref, rtol=0, atol=1e-12 * np.abs(ref).max())

    def test_single_thread_region_is_a_no_op(self):
        with mock.patch.object(tl, "threadpool_limits", None):
            with tl.single_blas_thread():
                pass


class TestFlexLogsTheThreadSettings(_CapReset):

    def test_info_line_names_fft_workers_and_rpa_workers(self):
        from tests.test_flex_general import _make_solver
        with mock.patch.dict(os.environ, {"HWAVE_RPA_THREADS": "3"}), \
                self.assertLogs("hwave.solver.flex", level="INFO") as logs:
            _make_solver("FLEX", Lx=4, Ly=4, Nmat=8,
                         extra_mode={"param": {"T": 2.0, "mu": 0.0,
                                               "CellShape": [4, 4, 1],
                                               "SubShape": [1, 1, 1],
                                               "Nmat": 8, "fft_workers": 2}})
        lines = [r.getMessage() for r in logs.records if "fft_workers" in r.getMessage()]
        self.assertEqual(len(lines), 1, logs.output)
        self.assertIn("fft_workers = 2", lines[0])
        expected = 3 if tl.available() else 1
        self.assertIn("RPA solve workers = {}".format(expected), lines[0])


class TestFlexSmallMatrixSectionsPinTheBlas(unittest.TestCase):
    """The dressed-Green inversion and the eigenvalues of the mu search run
    inside ``threaded.single_blas_thread`` (issue #391): many tiny matrices,
    several times slower on a multithreaded OpenBLAS."""

    def _run(self):
        import tempfile
        import hwave.qlmsio.read_input_k as read_input_k
        import hwave.solver.flex as flex_mod
        from tests.test_flex_general import _write_2d_2orb_onsite_fixture
        dirpath = os.path.join(tempfile.gettempdir(), "hwave_flex_2d_2orb_onsite_391")
        _write_2d_2orb_onsite_fixture(dirpath)
        info_input = {
            'path_to_input': dirpath,
            'interaction': {
                'path_to_input': dirpath,
                'Geometry': 'geom.dat', 'Transfer': 'transfer.dat',
                'CoulombIntra': 'coulombintra.dat',
            },
        }
        rd = read_input_k.QLMSkInput(info_input)
        info_mode = {
            'mode': 'FLEX',
            # filling mode: the mu search runs
            'param': {'T': 2.0, 'Ncond': 4.0, 'CellShape': [4, 4, 1],
                      'SubShape': [1, 1, 1], 'Nmat': 8,
                      'IterationMax': 1, 'Mix': 0.5},
            'calc_scheme': 'reduced',
        }
        solver = flex_mod.FLEX(rd.get_param('ham'), {}, info_mode)
        inside = []
        seen = {"inv": [], "eigvals": []}
        real_eigvals_small = flex_mod._eigvals_small
        real_region = tl.single_blas_thread

        import contextlib

        @contextlib.contextmanager
        def region():
            inside.append(True)
            try:
                with real_region():
                    yield
            finally:
                inside.pop()

        real_inv = np.linalg.inv

        def inv(a):
            seen["inv"].append(bool(inside))
            return real_inv(a)

        def eigvals(m):
            # the mu search's eigenvalues (LAPACK geev for nd >= 3)
            seen["eigvals"].append(bool(inside))
            return real_eigvals_small(m)

        os.makedirs('tests/flex/output', exist_ok=True)
        with mock.patch.object(tl, "single_blas_thread", side_effect=region), \
                mock.patch.object(np.linalg, "inv", side_effect=inv), \
                mock.patch.object(flex_mod, "_eigvals_small", side_effect=eigvals):
            solver.solve(rd.get_param('green'), 'tests/flex/output')
        return solver, seen

    def test_inversions_and_eigenvalues_run_in_the_single_thread_region(self):
        solver, seen = self._run()
        self.assertTrue(seen["inv"], "no dressed-Green inversion was observed")
        self.assertTrue(all(seen["inv"]), seen["inv"])
        self.assertTrue(seen["eigvals"], "no mu search was observed")
        self.assertTrue(all(seen["eigvals"]), seen["eigvals"])


if __name__ == "__main__":
    logging.basicConfig(level=logging.WARNING)
    unittest.main()
