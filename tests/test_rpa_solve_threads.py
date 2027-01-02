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

import contextlib
import logging
import os
import unittest
from unittest import mock

import numpy as np

import hwave.solver.rpa as rpa_module
from hwave.solver import threaded as tl
from tests.scratch_dirs import scratch_dir
from tests.solver_checks import solver_checks_only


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


class _ConfigFn:
    """Stands in for a ctypes function returning ``openblas_get_config()``."""

    def __init__(self, config):
        self.config = config
        self.restype = None

    def __call__(self):
        return self.config


def _lib(symbol, config, api="openblas", get_symbol=False):
    """A threadpoolctl library controller stand-in: ``symbol`` is the name
    of the config function on ``dynlib`` (legacy lookup), ``get_symbol``
    exposes it through ``_get_symbol`` instead (threadpoolctl >= 3.5)."""
    import types
    dynlib = types.SimpleNamespace()
    if symbol is not None:
        setattr(dynlib, symbol, _ConfigFn(config))
    lib = types.SimpleNamespace(internal_api=api, dynlib=dynlib)
    if get_symbol:
        fn = _ConfigFn(config)
        lib._get_symbol = lambda name: fn if name == "openblas_get_config" else None
    return lib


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

    def test_block_diagonal_serial_branch_solves_inside_the_region(self):
        # two independent blocks; serial (HWAVE_RPA_THREADS=1): every block
        # solve must run inside the pinned region
        rng = np.random.default_rng(5)
        nmat, nvol, ndx = 6, 2, 8
        mask = np.zeros((ndx, ndx), bool)
        mask[:4, :4] = mask[4:, 4:] = True
        chi0q = 0.05 * (rng.standard_normal((nmat, nvol, ndx, ndx)) + 0j) * mask
        ham = 0.3 * (rng.standard_normal((nvol, ndx, ndx)) + 0j) * mask
        inside, seen = [], []
        real_region, real_solve = tl.single_blas_thread, np.linalg.solve

        @contextlib.contextmanager
        def region():
            inside.append(True)
            try:
                with real_region():
                    yield
            finally:
                inside.pop()

        def solve(a, b):
            seen.append(bool(inside))
            return real_solve(a, b)

        with mock.patch.object(tl, "single_blas_thread", side_effect=region), \
                mock.patch.object(np.linalg, "solve", side_effect=solve), \
                mock.patch.object(rpa_module.logger, "info"):
            _solve(_stub(nvol), chi0q, ham, "1")
        self.assertEqual(len(seen), 2)                          # one solve per block
        self.assertTrue(all(seen), seen)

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
        self.assertEqual(tl._parse_max_threads(cfg.encode()), 64)
        self.assertIsNone(tl._parse_max_threads("OpenBLAS 0.3.23 DYNAMIC_ARCH"))
        self.assertIsNone(tl._parse_max_threads(None))

    def test_every_symbol_spelling_is_found_without_get_symbol(self):
        for prefix in ("", "scipy_"):
            for suffix in ("", "64_", "_64"):
                name = prefix + "openblas_get_config" + suffix
                with self.subTest(symbol=name):
                    lib = _lib(symbol=name, config=b"OpenBLAS 0.3.27 MAX_THREADS=24")
                    self.assertEqual(tl._cap_from_libs([lib]), (23, True))

    def test_get_symbol_is_used_when_present(self):
        lib = _lib(symbol=None, config=b"OpenBLAS 0.3.30 MAX_THREADS=128", get_symbol=True)
        self.assertEqual(tl._cap_from_libs([lib]), (127, True))

    def test_caps_combine_conservatively(self):
        known16 = _lib(symbol="openblas_get_config", config=b"OpenBLAS MAX_THREADS=16")
        known64 = _lib(symbol="openblas_get_config64_", config=b"OpenBLAS MAX_THREADS=64")
        unknown = _lib(symbol=None, config=None)                 # no config symbol
        silent = _lib(symbol="openblas_get_config", config=b"OpenBLAS 0.3.20 DYNAMIC_ARCH")
        mkl = _lib(symbol=None, config=None, api="mkl")
        cases = (
            ([unknown, known16], 15, True),      # the smaller known cap wins
            ([known64, unknown], 32, False),     # the unknown library caps at 32
            ([known64, silent], 32, False),
            ([known64, known16], 15, True),
            ([known64], 63, True),
            ([mkl], 32, False),                  # no OpenBLAS: nothing to read
            ([], 32, False),
        )
        for libs, cap, known in cases:
            with self.subTest(cap=cap, n=len(libs)):
                self.assertEqual(tl._cap_from_libs(libs), (cap, known))

    def test_a_failing_library_query_falls_back(self):
        with mock.patch.object(tl, "_lib_controllers", side_effect=OSError("boom")):
            self.assertEqual(tl._blas_cap(), (tl.FALLBACK_MAX_WORKERS, False))

    def test_cap_is_one_below_the_openblas_limit(self):
        with mock.patch.object(tl, "_blas_cap", return_value=(63, True)):
            self.assertEqual(tl.max_workers(), 63)

    def test_cap_falls_back_when_the_limit_is_unknown(self):
        self.assertEqual(tl.FALLBACK_MAX_WORKERS, 32)
        with mock.patch.object(tl, "_blas_cap", return_value=(32, False)):
            self.assertEqual(tl.max_workers(), 32)

    def test_cap_matches_the_loaded_openblas(self):
        ob = [i for i in _visible_blas() if i.get("internal_api") == "openblas"]
        if not ob:
            self.skipTest("no OpenBLAS visible to threadpoolctl")
        limits = [tl._parse_max_threads(tl._openblas_config(lib))
                  for lib in tl._lib_controllers() if lib.internal_api == "openblas"]
        if None in limits:
            self.skipTest("an OpenBLAS does not report MAX_THREADS")
        self.assertEqual(tl.max_workers(), min(limits) - 1)

    def test_explicit_request_above_the_cap_is_reduced_with_one_warning(self):
        if not tl.available():
            self.skipTest("threadpoolctl is not installed")
        with mock.patch.object(tl, "_blas_cap", return_value=(63, True)), \
                self.assertLogs("qlms.solver.threaded", level="WARNING") as logs:
            self.assertEqual(tl._effective_workers(128), 63)
            self.assertEqual(tl._effective_workers(128), 63)
            self.assertEqual(tl._effective_workers(8), 8)
        self.assertEqual(len(logs.records), 1)
        self.assertIn("128", logs.output[0])
        self.assertIn("63", logs.output[0])
        self.assertIn("MAX_THREADS", logs.output[0])

    def test_reduction_without_a_readable_limit_says_so(self):
        if not tl.available():
            self.skipTest("threadpoolctl is not installed")
        with mock.patch.object(tl, "_blas_cap", return_value=(32, False)), \
                self.assertLogs("qlms.solver.threaded", level="WARNING") as logs:
            self.assertEqual(tl._effective_workers(64), 32)
        self.assertIn("could not be read", logs.output[0])
        self.assertIn("32", logs.output[0])
        self.assertNotIn("allows", logs.output[0])
        self.assertNotIn("MAX_THREADS", logs.output[0])

    def test_all_cores_request_is_capped(self):
        if not tl.available():
            self.skipTest("threadpoolctl is not installed")
        with mock.patch.object(tl, "_blas_cap", return_value=(63, True)), \
                mock.patch.object(tl.os, "cpu_count", return_value=128), \
                self.assertLogs("qlms.solver.threaded", level="WARNING"):
            self.assertEqual(tl._effective_workers(-1), 63)

    def test_rpa_threads_env_is_capped(self):
        if not tl.available():
            self.skipTest("threadpoolctl is not installed")
        stub, chi0q, ham = _case(nmat=64, nvol=64, ndx=16)
        with mock.patch.object(tl, "_blas_cap", return_value=(7, True)), \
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
                mock.patch.object(tl, "_blas_cap", return_value=(63, True)):
            for cores, expected in ((1, 1), (2, 2), (8, 4), (128, 4)):
                with self.subTest(cores=cores), \
                        mock.patch.object(rpa_module.os, "cpu_count", return_value=cores):
                    self.assertEqual(rpa_module.rpa_solve_workers(), expected)
        # a tiny OpenBLAS limit bounds the default too (no warning: nothing was requested)
        tl._max_workers = None
        with mock.patch.dict(os.environ, {"HWAVE_RPA_THREADS": "0"}), \
                mock.patch.object(tl, "_blas_cap", return_value=(2, True)), \
                mock.patch.object(rpa_module.os, "cpu_count", return_value=128), \
                mock.patch.object(tl.logger, "warning") as warn:
            self.assertEqual(rpa_module.rpa_solve_workers(), 2)
        warn.assert_not_called()

    def test_env_value_one_or_below_is_serial(self):
        for value in ("1", "-3"):
            with self.subTest(value=value), \
                    mock.patch.dict(os.environ, {"HWAVE_RPA_THREADS": value}):
                self.assertEqual(rpa_module.rpa_solve_workers(), 1)

    def test_empty_env_value_means_unset(self):
        with mock.patch.object(tl, "_blas_cap", return_value=(63, True)), \
                mock.patch.object(rpa_module.os, "cpu_count", return_value=8):
            for value in ("", "  "):
                with self.subTest(value=value), \
                        mock.patch.dict(os.environ, {"HWAVE_RPA_THREADS": value}):
                    self.assertEqual(rpa_module.rpa_solve_workers(),
                                     4 if tl.available() else 1)

    def test_non_integer_env_value_is_refused_by_name(self):
        for value in ("four", "2.5"):
            with self.subTest(value=value), \
                    mock.patch.dict(os.environ, {"HWAVE_RPA_THREADS": value}):
                with self.assertRaises(ValueError) as cm:
                    rpa_module.rpa_solve_workers()
                self.assertIn("HWAVE_RPA_THREADS", str(cm.exception))
                self.assertIn(repr(value), str(cm.exception))

    def test_workers_are_clamped_to_a_quarter_of_the_frequencies(self):
        # 64 requested, nmat 128: the pool runs with 32 workers (not serially)
        # and still gives the serial result bit for bit
        if not tl.available():
            self.skipTest("threadpoolctl is not installed")
        stub, chi0q, ham = _case(nmat=128, nvol=32, ndx=16)
        with mock.patch.object(tl, "_blas_cap", return_value=(127, True)), \
                mock.patch.object(rpa_module.RPA, "_solve_rpa_parallel",
                                  side_effect=rpa_module.RPA._solve_rpa_parallel) as par:
            threaded = _solve(stub, chi0q, ham, "64")
        self.assertEqual(par.call_count, 1)
        self.assertEqual(par.call_args[0][3], 32)
        self.assertTrue(np.array_equal(threaded, _solve(stub, chi0q, ham, "1")))

    def test_few_frequencies_still_solve_serially(self):
        # nmat < 8: a quarter is a single worker, which is the serial branch
        stub, chi0q, ham = _case(nmat=7, nvol=1024, ndx=16)
        with mock.patch.object(tl, "_blas_cap", return_value=(63, True)), \
                mock.patch.object(rpa_module.RPA, "_solve_rpa_parallel") as par:
            _solve(stub, chi0q, ham, "8")
        par.assert_not_called()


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
        self.assertIn("threadpoolctl>=3.1", logs.output[0])
        np.testing.assert_allclose(sol, ref, rtol=0, atol=1e-12 * np.abs(ref).max())

    def test_single_thread_region_is_a_no_op_that_warns_once(self):
        with mock.patch.object(tl, "threadpool_limits", None), \
                self.assertLogs("qlms.solver.threaded", level="WARNING") as logs:
            with tl.single_blas_thread():
                pass
            with tl.single_blas_thread():
                pass
        self.assertEqual(len(logs.records), 1)
        self.assertIn("pinned", logs.output[0])

    def test_serial_rpa_and_flex_sections_warn_exactly_once(self):
        # HWAVE_RPA_THREADS=1 asks for no pool, but the BLAS still cannot be
        # pinned: one warning across the serial RPA solve, the dressed-Green
        # inversion and the mu search
        stub, chi0q, ham = _case(nmat=8, nvol=2, ndx=4)
        with mock.patch.object(tl, "threadpool_limits", None), \
                mock.patch.dict(os.environ, {"HWAVE_RPA_THREADS": "1"}), \
                self.assertLogs("qlms.solver.threaded", level="WARNING") as logs:
            _solve(stub, chi0q, ham, "1")
            _flex_filling_solve()
        self.assertEqual(len(logs.records), 1, logs.output)

    def test_threadpoolctl_without_a_controller_counts_as_missing(self):
        # threadpoolctl 3.0.x left in place by an editable or --no-deps install
        class OldController:      # no limit()
            pass
        for stand_in in (None, OldController):
            tl._warned = False
            with self.subTest(controller=stand_in), \
                    mock.patch.object(tl, "ThreadpoolController", stand_in), \
                    self.assertLogs("qlms.solver.threaded", level="WARNING") as logs:
                self.assertFalse(tl.available())
                with tl.single_blas_thread():
                    pass
                self.assertEqual(tl._effective_workers(4), 1)
            self.assertEqual(len(logs.records), 1)
            self.assertIn("3.1", logs.output[0])


class TestFlexLogsTheThreadSettings(_CapReset):

    def _lines(self, fft_workers, cores=6):
        with mock.patch.dict(os.environ, {"HWAVE_RPA_THREADS": "3"}), \
                mock.patch.object(tl, "_blas_cap", return_value=(63, True)), \
                mock.patch("os.cpu_count", return_value=cores), \
                self.assertLogs("hwave.solver.flex", level="INFO") as logs:
            _flex_filling_solve({"fft_workers": fft_workers})
        return [r.getMessage() for r in logs.records if "CPU threads" in r.getMessage()]

    def test_line_names_fft_workers_and_the_pool(self):
        lines = self._lines(2)
        self.assertEqual(len(lines), 1, lines)
        self.assertIn("fft_workers = 2,", lines[0])
        expected = 3 if tl.available() else 1
        self.assertIn("RPA solve pool: up to {} workers".format(expected), lines[0])
        self.assertIn("used for large arrays", lines[0])

    def test_all_cores_is_reported_resolved(self):
        lines = self._lines(-1, cores=6)
        self.assertIn("fft_workers = 6 (from -1)", lines[0])

    def _text(self, fft_workers, cores):
        solver = object.__new__(flex_mod_())
        solver.fft_workers = fft_workers
        with mock.patch("os.cpu_count", return_value=cores):
            return solver._fft_workers_text()

    def test_negative_workers_resolve_by_scipys_rule(self):
        with mock.patch.object(tl.os, "cpu_count", return_value=8):
            self.assertEqual(tl._resolve_workers(-1), 8)
            self.assertEqual(tl._resolve_workers(-2), 7)
            self.assertEqual(tl._resolve_workers(-8), 1)
            self.assertEqual(tl._resolve_workers(5), 5)
            self.assertEqual(tl._resolve_workers(None), 1)
            self.assertEqual(tl._resolve_workers(0), 1)          # serial, like 1
            for bad in (-9, -20):
                with self.subTest(workers=bad):
                    with self.assertRaisesRegex(ValueError, "fft_workers"):
                        tl._resolve_workers(bad)

    def test_svdvals_runs_with_minus_two(self):
        rng = np.random.default_rng(3)
        a = rng.standard_normal((300, 5, 5)) + 3.0 * np.eye(5)
        with mock.patch.object(tl.os, "cpu_count", return_value=4):
            got = tl.svdvals(a, workers=-2, min_rows=1)
        np.testing.assert_allclose(got, np.linalg.svd(a, compute_uv=False),
                                   rtol=1e-10, atol=1e-13)

    def test_log_text_matches_the_worker_count_used(self):
        for fw in (-1, -2, -8, 0, 3):
            with self.subTest(fft_workers=fw), \
                    mock.patch.object(tl.os, "cpu_count", return_value=8):
                text = self._text(fw, 8)
                shown = 1 if text == "0 (serial)" else int(text.split()[0])
                self.assertEqual(shown, tl._resolve_workers(fw))

    def test_negative_values_follow_scipy_and_are_not_invented(self):
        self.assertEqual(self._text(-1, 8), "8 (from -1)")
        self.assertEqual(self._text(-8, 8), "1 (from -8)")       # -cpu_count: one core
        self.assertEqual(self._text(0, 8), "0 (serial)")
        self.assertEqual(self._text(3, 8), "3")
        # values below -cpu_count never reach the log: refused when the
        # configuration is read (TestFftWorkersValidation)

    def _gpu_line(self, bond):
        solver = object.__new__(flex_mod_())
        solver.fft_workers = -1
        solver.longitudinal_bond_channels = bond
        with mock.patch("os.cpu_count", return_value=4), \
                mock.patch.dict(os.environ, {"HWAVE_RPA_THREADS": "1"}), \
                self.assertLogs("hwave.solver.flex", level="INFO") as logs:
            solver._log_cpu_threads(gpu_active=True)
        self.assertEqual(len(logs.records), 1)
        return logs.records[0].getMessage()

    def test_gpu_line_without_host_work(self):
        line = self._gpu_line(False)
        self.assertIn("fft_workers is unused", line)
        self.assertIn("up to 1 workers for the host-side eigenvalues", line)

    def test_gpu_bond_line_names_the_host_guard_threads(self):
        line = self._gpu_line(True)
        self.assertIn("up to 1 workers for the host-side eigenvalues", line)
        self.assertIn("fft_workers = 4 (from -1)", line)
        self.assertIn("host-side bond conditioning guard", line)
        self.assertNotIn("unused", line)


class TestFftWorkersValidation(_CapReset):
    """``fft_workers`` (issue #391): 0 is serial like 1, ``-k`` follows SciPy,
    and a value below minus the core count is refused when the solver reads
    the configuration, naming the setting."""

    def test_zero_is_serial_on_the_bond_path(self):
        with mock.patch.object(tl.os, "cpu_count", return_value=8):
            self.assertEqual(tl._resolve_workers(0), 1)
            self.assertEqual(tl.resolve_scipy_workers(0), 1)
        a = np.random.default_rng(1).standard_normal((300, 5, 5)) + 3.0 * np.eye(5)
        with mock.patch.object(tl, "_run") as run:
            got = tl.svdvals(a, workers=0, min_rows=1)
        run.assert_not_called()
        np.testing.assert_array_equal(got, np.linalg.svd(a, compute_uv=False))

    def test_zero_is_serial_on_the_fft_path(self):
        from hwave.solver import backend
        a = np.random.default_rng(2).standard_normal((4, 4, 3)) + 0j
        sfft = mock.MagicMock()
        with mock.patch.object(backend, "_SFFT", sfft):
            got = backend.spatial_fftn(a, axes=(0, 1), workers=0)
        sfft.fftn.assert_not_called()
        np.testing.assert_array_equal(got, np.fft.fftn(a, axes=(0, 1)))

    def test_zero_is_accepted_and_logged_as_serial(self):
        with mock.patch.dict(os.environ, {"HWAVE_RPA_THREADS": "1"}), \
                self.assertLogs("hwave.solver.flex", level="INFO") as logs:
            _flex_filling_solve({"fft_workers": 0})
        line = [r.getMessage() for r in logs.records if "CPU threads" in r.getMessage()][0]
        self.assertIn("fft_workers = 0 (serial)", line)

    def test_below_minus_cpu_count_is_refused_at_construction(self):
        from tests.test_flex_general import _make_solver
        from tests.test_flex_bond_gate import _flex
        with mock.patch("os.cpu_count", return_value=8):
            for label, build in (
                    ("FLEX", lambda: _make_solver(
                        "FLEX", extra_mode={"param": {"T": 2.0, "mu": 0.0,
                                                      "CellShape": [4, 4, 1],
                                                      "SubShape": [1, 1, 1], "Nmat": 8,
                                                      "fft_workers": -9}})),
                    ("RPA", lambda: _make_solver(
                        "RPA", extra_mode={"param": {"T": 2.0, "mu": 0.0,
                                                     "CellShape": [4, 4, 1],
                                                     "SubShape": [1, 1, 1], "Nmat": 8,
                                                     "fft_workers": -9}})),
                    ("FLEX bond", lambda: _flex({"IterationMax": 1, "fft_workers": -9}))):
                with self.subTest(label), self.assertRaisesRegex(ValueError, "fft_workers"):
                    build()
            # the boundary itself is accepted
            _make_solver("FLEX", extra_mode={"param": {"T": 2.0, "mu": 0.0,
                                                       "CellShape": [4, 4, 1],
                                                       "SubShape": [1, 1, 1], "Nmat": 8,
                                                       "fft_workers": -8}})

    @solver_checks_only()
    def test_dynamic_eliashberg_refuses_it_before_reading_anything(self):
        from hwave.solver.eliashberg import dynamic
        with mock.patch("os.cpu_count", return_value=8), \
                self.assertRaisesRegex(ValueError, "fft_workers"):
            dynamic.solve_dynamic({"mode": {"param": {}},
                                   "eliashberg": {"fft_workers": -9}})

    def test_non_integers_are_refused(self):
        from decimal import Decimal
        from fractions import Fraction
        bads = (1.5, True, "two", "1.5", np.float32(1.5), Decimal("1.5"), Fraction(3, 2),
                float("inf"), float("-inf"), float("nan"), None, [2],
                np.bool_(True), np.bool_(False))
        for bad in bads:
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "fft_workers"):
                tl.validate_fft_workers(bad)
        for good, expected in ((2.0, 2), (np.int64(4), 4), (4.0, 4), (np.float64(3.0), 3),
                               (Decimal("2"), 2), (Fraction(4, 2), 2), ("3", 3)):
            with self.subTest(good=good):
                self.assertEqual(tl.validate_fft_workers(good), expected)
                self.assertIs(type(tl.validate_fft_workers(good)), int)

    def test_pairing_controls_refuse_the_same_values(self):
        from decimal import Decimal
        from fractions import Fraction
        from hwave.solver.eliashberg.bond_io import PairingControls
        for bad in (np.float32(1.5), Decimal("1.5"), Fraction(3, 2), float("inf"),
                    float("-inf"), "3", 0, np.bool_(True)):
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "fft_workers"):
                PairingControls.from_param({"fft_workers": bad}, pairing_types=("singlet",))
        for good, expected in ((np.int64(4), 4), (4.0, 4), (-1, -1)):
            with self.subTest(good=good):
                c = PairingControls.from_param({"fft_workers": good},
                                               pairing_types=("singlet",))
                self.assertEqual(c.fft_workers, expected)

    @solver_checks_only()
    def test_spin_orbital_dynamic_eliashberg_refuses_it_before_reading_anything(self):
        from hwave.solver.eliashberg import dynamic_so
        with mock.patch("os.cpu_count", return_value=8), \
                mock.patch("hwave.solver.eliashberg.io._read_interaction_files") as read, \
                self.assertRaisesRegex(ValueError, "fft_workers"):
            dynamic_so.solve_dynamic_so({"mode": {"enable_spin_orbital": True, "param": {}},
                                         "eliashberg": {"chi0q_mode": "calc",
                                                        "fft_workers": -9}})
        read.assert_not_called()

    def test_minus_two_is_capped_after_resolution(self):
        with mock.patch.object(tl.os, "cpu_count", return_value=128), \
                mock.patch.object(tl, "_blas_cap", return_value=(63, True)):
            if tl.available():
                self.assertEqual(tl._effective_workers(-2), 63)
            else:
                self.assertEqual(tl._effective_workers(-2), 1)

    def test_minus_two_in_the_bond_dressing_matches_serial(self):
        from hwave.solver import bond_channels as bc
        from tests.test_flex_bond_dressing import _problem
        chi_bar, S, _ = _problem(nmat=6, nvol=8)
        kw = dict(l0=0, nmat=6, spatial_shape=(8, 1, 1), guard_freqs="all", guard_method="svd")
        with mock.patch.object(tl.os, "cpu_count", return_value=4):
            ref = bc.dress_batch(chi_bar, S, "spin", workers=1, **kw)
            got = bc.dress_batch(chi_bar, S, "spin", workers=-2, **kw)
        np.testing.assert_allclose(got[0], ref[0], rtol=1e-10, atol=1e-13)
        np.testing.assert_allclose(got[1], ref[1], rtol=1e-10)


def flex_mod_():
    import hwave.solver.flex as flex_mod
    return flex_mod.FLEX


def _flex_filling_solve(extra_param=None):
    """A small filling-mode FLEX solve (2 orbitals, reduced, 4 x 4, Nmat 8):
    exercises the RPA solve, the dressed-Green inversion and the mu search."""
    import tempfile
    import hwave.qlmsio.read_input_k as read_input_k
    import hwave.solver.flex as flex_mod
    from tests.test_flex_general import _write_2d_2orb_onsite_fixture
    dirpath = scratch_dir("hwave_flex_2d_2orb_onsite_391")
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
    param = {'T': 2.0, 'Ncond': 4.0, 'CellShape': [4, 4, 1],
             'SubShape': [1, 1, 1], 'Nmat': 8, 'IterationMax': 1, 'Mix': 0.5}
    param.update(extra_param or {})
    info_mode = {'mode': 'FLEX', 'param': param, 'calc_scheme': 'reduced'}
    solver = flex_mod.FLEX(rd.get_param('ham'), {}, info_mode)
    with tempfile.TemporaryDirectory() as out:
        solver.solve(rd.get_param('green'), out)
    return solver


class TestFlexSmallMatrixSectionsPinTheBlas(unittest.TestCase):
    """The dressed-Green inversion and the eigenvalues of the mu search run
    inside ``threaded.single_blas_thread`` (issue #391): many tiny matrices,
    several times slower on a multithreaded OpenBLAS."""

    def _run(self):
        import hwave.solver.flex as flex_mod
        inside = []
        seen = {"inv": [], "eigvals": []}
        real_eigvals_small = flex_mod._eigvals_small
        real_region = tl.single_blas_thread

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

        with mock.patch.object(tl, "single_blas_thread", side_effect=region), \
                mock.patch.object(np.linalg, "inv", side_effect=inv), \
                mock.patch.object(flex_mod, "_eigvals_small", side_effect=eigvals):
            solver = _flex_filling_solve()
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
