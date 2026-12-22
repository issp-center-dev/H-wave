"""Memory preflight of the bond-resolved FLEX gate (spec 2026-09-06
section 3.6): the named-buffer table, the batch selection, the refusal
naming every row, the operation warnings, the tracer invariant and the
subprocess RSS validation."""
import contextlib
import json
import logging
import os
import subprocess
import sys
import tempfile
import tracemalloc
import unittest

import numpy as np

from tests.heavy_tests import heavy
from tests.isolated_trace import run_isolated, start_tracing

_IN2 = "tests/rpa/input_2orb"
#: this module under the name the isolated child imports it by (unittest
#: discovery from tests/ imports it without the package prefix)
_THIS = "tests.test_flex_bond_memory"


def _kw(**over):
    kw = dict(nmat=8, nvol=16, norb=2, B=3, depth=0, output_full=False, split_seed=False,
              n_types=1, freq_batch=None, cap_gb=8.0, mixing="linear")
    kw.update(over)
    return kw


class TestEstimate(unittest.TestCase):

    def test_rows_follow_the_table(self):
        from hwave.solver.flex_bond import estimate_bond_memory
        est = estimate_bond_memory(**_kw(depth=4, mixing="anderson", output_full=True, split_seed=True,
                                         n_types=2))
        nmat, nvol, norb, B = 8, 16, 2, 3
        P = norb ** 2; ND = B * P
        U = nmat * nvol * ND * ND * 16; G = nmat * nvol * P * 16; C = nmat * nvol * P * P * 16
        S = nvol * ND * ND * 16; H = nvol * P * 16
        pr = est["persistent_rows"]
        self.assertEqual(pr["chibar_W"], 2 * U)
        self.assertEqual(pr["chi_sc_w"], 2 * U)
        self.assertEqual(pr["vertices_static"], 5 * S)
        self.assertEqual(pr["state"], G + H)
        self.assertEqual(pr["seed_envelope"], 2 * G + H)
        self.assertEqual(pr["anderson_history"], 2 * 4 * 2 * G)
        self.assertEqual(pr["anderson_work"], 2 * 3 * 2 * G)
        self.assertEqual(pr["collapses"], 3 * C)
        self.assertEqual(pr["eigenpairs_hf"], 5 * H)
        self.assertEqual(pr["flex_arrays"], 5 * G)
        self.assertEqual(pr["hf_tables"], 2 * H)
        # the second-order factor pack: this call passes no factor bytes
        # (the default of the estimator's factor_bytes argument)
        self.assertEqual(pr["second_order_factors"], 0)
        self.assertEqual(est["persistent"], sum(pr.values()))
        ph = est["phase_rows"]
        self.assertEqual(ph["green_mu"], 6 * G + H)
        self.assertEqual(ph["density_hf"], 2 * G + 35 * H)
        prep = 16 * nvol * (ND ** 2 + 4 * P * (nmat + 2))
        pair = 16 * nvol * (2 * ND ** 2 + 3 * nmat * P ** 2 + 2 * nmat * P + 8 * P)
        self.assertEqual(ph["bubble"], max(prep, pair))
        self.assertEqual(ph["dressing"], 6 * est["nb"] * nvol * ND * ND * 16)
        self.assertEqual(ph["transport"], 4 * G + 4 * C)
        self.assertEqual(ph["convergence"], 7 * G + H)
        self.assertEqual(ph["mixing"], 4 * G)
        self.assertEqual(ph["post_scf"], G + U)
        self.assertEqual(est["nb"], nmat)
        self.assertAlmostEqual(est["peak"], 1.25 * (est["persistent"] + max(ph.values())))

    def test_nb_selection_and_refusal(self):
        from hwave.solver.flex_bond import estimate_bond_memory
        big = estimate_bond_memory(**_kw())
        nvol, ND = 16, 12
        per_batch = 6 * nvol * ND * ND * 16
        others = max(v for k, v in big["phase_rows"].items() if k != "dressing")
        # a cap that admits exactly three batches worth of dressing
        cap = 1.25 * (big["persistent"] + max(others, 3 * per_batch)) / 1024 ** 3
        est = estimate_bond_memory(**_kw(cap_gb=cap * (1 + 1e-9)))
        self.assertEqual(est["nb"], 3 if 3 * per_batch >= others else 8)
        est = estimate_bond_memory(**_kw(cap_gb=cap * (1 + 1e-9), freq_batch=2))
        self.assertEqual(est["nb"], 2)
        with self.assertRaises(ValueError) as cm:
            estimate_bond_memory(**_kw(cap_gb=cap * (1 + 1e-9), freq_batch=8))
        self.assertIn("longitudinal_bond_freq_batch", str(cm.exception))
        with self.assertRaises(ValueError) as cm:
            estimate_bond_memory(**_kw(cap_gb=1e-6))
        msg = str(cm.exception)
        for row in ("chibar_W", "green_mu", "dressing", "transport", "post_scf", "GiB"):
            self.assertIn(row, msg)

    def test_operation_formulas(self):
        from hwave.solver.flex_bond import dressing_ops, transport_ops
        self.assertEqual(dressing_ops(8, 16, 12), 2 * 8 * 16 * 12 ** 3)
        P = 4
        self.assertAlmostEqual(transport_ops(3, 8, 16, 2),
                               9 * 8 * 16 * (P ** 2 * np.log2(8 * 16) + P ** 3))


def _solver(param_extra=None, inter=None):
    import hwave.qlmsio.read_input_k as read_input_k
    import hwave.solver.flex as flex_mod
    idict = {"path_to_input": _IN2, "Geometry": "geom.dat", "Transfer": "transfer.dat"}
    idict.update({"CoulombInter": "coulombinter.dat"} if inter is None else inter)
    r = read_input_k.QLMSkInput({"path_to_input": _IN2, "interaction": idict})
    par = {"T": 2.0, "filling": 0.5, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
           "Nmat": 8, "IterationMax": 2, "Mix": 0.5, "EPS": 1e-12,
           "flex_hartree_fock": True, "longitudinal_bond_channels": True}
    par.update(param_extra or {})
    info = {"mode": "FLEX", "param": par, "enable_spin_orbital": False, "calc_scheme": "general"}
    return flex_mod.FLEX(r.get_param("ham"), {}, info), r


def _preimport():
    """Import everything the solve imports lazily, so that module objects do
    not count as solve memory."""
    import scipy.fft, scipy.linalg  # noqa: F401
    from hwave.solver import (flex_bond, flex_hf, flex_mixing, hartree_fock, bubble,  # noqa: F401
                              bond_channels, offsite, matsubara, backend, vertex_table)
    from hwave.solver import _sc_matrices_myo  # noqa: F401
    # the spin-orbital bond FLEX modules (flex.py imports flex_so_bond
    # inside the solve): compiling them under -B is not solve memory
    from hwave.solver import flex_so_bond, so_bond  # noqa: F401
    # the spin-orbital bond archive and its writer's imports (the archive
    # phases are traced; their first use is not archive memory)
    from hwave.solver import so_bond_archive, fingerprint  # noqa: F401
    from hwave.solver.eliashberg import bond_io as eliashberg_bond_io  # noqa: F401
    import secrets, zipfile  # noqa: F401
    import hwave.sc  # noqa: F401


@contextlib.contextmanager
def _coverage_paused():
    """Pause a running coverage measurement (``pytest --cov``) for the
    traced solve. The coverage tracer allocates its own bookkeeping while it
    runs, and tracemalloc counts it: under CI's ``--cov`` the measured phase
    peaks of the two-orbital fixture grew by about 17 KB, more than the whole
    margin of ``post_scf`` (about 15 KB without coverage, on Linux and macOS
    alike), so the develop tree itself failed the invariant when this test
    ran alone. Every line the traced solve executes has already run in an
    untraced solve or another test, so nothing goes uncovered.

    Since issue #266 the traced solves run in a fresh process started
    without the coverage hand-over variables (``tests/isolated_trace.py``),
    so normally no coverage measurement is running there; the pause stays
    as a guard for a child that starts one anyway (e.g. through a
    ``COVERAGE_PROCESS_START``-style site hook)."""
    try:
        import coverage
        cov = coverage.Coverage.current()
    except ImportError:
        cov = None
    if cov is not None:
        cov.stop()
    try:
        yield
    finally:
        if cov is not None:
            cov.start()


class _TracerScope:
    """One traced phase of :class:`_Tracer` (a module-level class: a class
    created per call would be a reference cycle that only the garbage
    collector frees, so every traced scope would leave a type object behind
    inside the measurement -- about 13 KB over two spin-orbital bond
    maps)."""

    __slots__ = ("tracer", "name")

    def __init__(self, tracer, name):
        self.tracer, self.name = tracer, name

    def __enter__(self):
        tracemalloc.reset_peak()
        return self

    def __exit__(self, *exc):
        tracer = self.tracer
        peak = tracemalloc.get_traced_memory()[1]
        tracer.peaks[self.name] = max(tracer.peaks.get(self.name, 0), peak - tracer.base)
        return False


class _Tracer:
    """``solver._phase_tracer``: per-phase tracemalloc peaks measured from
    the traced memory at SOLVE entry (``base``), so every buffer the solve
    allocates -- persistent ones included, also those a phase allocates
    for the first time such as the Anderson stacks -- counts, while the
    process's pre-solve state does not. The invariant compares each phase
    with persistent + its row."""

    def __init__(self, base=0):
        self.peaks = {}
        self.base = base

    def __call__(self, name):
        return _TracerScope(self, name)


class TestSolverPreflight(unittest.TestCase):

    def test_operation_warnings_are_logged(self):
        import hwave.solver.flex_bond as fb
        s, r = _solver()
        old = fb._DRESSING_OPS_WARN, fb._TRANSPORT_OPS_WARN
        fb._DRESSING_OPS_WARN, fb._TRANSPORT_OPS_WARN = 1.0, 1.0
        try:
            with self.assertLogs("hwave.solver.flex", level="WARNING") as cm:
                s._phase_b_reset({})
                s._phase_b_preflight(r.get_param("green"))
        finally:
            fb._DRESSING_OPS_WARN, fb._TRANSPORT_OPS_WARN = old
        text = "\n".join(cm.output)
        self.assertIn("dense", text)
        self.assertIn("transport", text)

    def _assert_phase_bounds(self, res, label=""):
        self.assertTrue(res["peaks"], "no phase was traced")
        for name, measured in res["peaks"].items():
            self.assertIn(name, res["phase_rows"])
            bound = res["persistent"] + res["phase_rows"][name]
            self.assertLessEqual(measured, bound,
                                 "{}phase {} peak since solve entry {} > persistent {} + row {}".format(
                                     label, name, measured, res["persistent"], res["phase_rows"][name]))

    def test_preflight_rows_match_tracemalloc_per_phase(self):
        for mixing in ("linear", "anderson"):
            with self.subTest(mixing=mixing):
                res = run_isolated(_THIS, "_traced_solve",
                                   {"mixing_scheme": mixing, "anderson_depth": 3,
                                    "longitudinal_bond_output_full": True})
                self._assert_phase_bounds(res)
                self.assertGreaterEqual(len(res["peaks"]), 7)

    def test_test_process_state_does_not_reach_the_measurement(self):
        """Issue #266: the traced solve used to run in the test process, so
        whatever earlier tests left behind counted as solve memory -- e.g. a
        logger level lowered and not restored makes the solver emit DEBUG
        records, which pytest's capture handlers keep (``pytest
        --log-level=DEBUG`` alone pushed the Anderson ``mixing`` phase 1.2 %
        over its bound). Lower the level and attach a record-keeping handler
        here: the isolated solve must see neither, and must still meet the
        bounds."""
        with self.assertLogs("hwave", level="DEBUG"):
            logging.getLogger("hwave.solver.flex").debug("keep records from here on")
            res = run_isolated(_THIS, "_traced_solve",
                               {"mixing_scheme": "anderson", "anderson_depth": 3,
                                "longitudinal_bond_output_full": True})
        self.assertEqual(res["flex_log_level"], logging.WARNING)
        self.assertEqual(res["root_handlers"], 0)
        self._assert_phase_bounds(res)

    def test_tracer_invariant_split_warm_start(self):
        res = run_isolated(_THIS, "_traced_warm_start")
        self.assertEqual(res["persistent_rows"]["seed_envelope"] > 0, True)
        self._assert_phase_bounds(res, "split warm start: ")


def _traced_result(solver, tracer):
    est = solver._bond_est
    return {"peaks": tracer.peaks, "persistent": est["persistent"],
            "phase_rows": est["phase_rows"], "persistent_rows": est["persistent_rows"],
            # the logging state the measured solve saw (issue #266 regression test)
            "flex_log_level": logging.getLogger("hwave.solver.flex").getEffectiveLevel(),
            "root_handlers": len(logging.getLogger().handlers)}


def _traced_solve(param_extra):
    """The per-phase tracemalloc measurement behind
    ``TestSolverPreflight.test_preflight_rows_match_tracemalloc_per_phase``.
    It runs in a fresh process (:func:`tests.isolated_trace.run_isolated`,
    issue #266); calling it in the test process would let state left by
    earlier tests leak into the peaks."""
    s, r = _solver(param_extra)
    gi = r.get_param("green")
    _preimport()
    tracer = _Tracer()
    s._phase_tracer = tracer
    with _coverage_paused():
        # an identical untraced solve first, with coverage paused too:
        # code that so far ran only under the coverage tracer allocates
        # the interpreter's specialization caches on its first untraced
        # run (a few hundred bytes), which must not land in the peaks;
        # first-use allocations of the solve itself are likewise made here
        w, rw = _solver(param_extra)
        gw = rw.get_param("green")
        with tempfile.TemporaryDirectory() as out:
            w.solve(gw, out)
        del w, rw, gw
        start_tracing()
        try:
            with tempfile.TemporaryDirectory() as out:
                tracer.base = tracemalloc.get_traced_memory()[0]
                s.solve(gi, out)
        finally:
            tracemalloc.stop()
    return _traced_result(s, tracer)


def _traced_warm_start():
    """The traced split warm start behind
    ``TestSolverPreflight.test_tracer_invariant_split_warm_start``; runs in
    a fresh process like :func:`_traced_solve`."""
    s, r = _solver({"IterationMax": 1})
    gi = r.get_param("green")
    with tempfile.TemporaryDirectory() as out, _coverage_paused():
        # the seed solve also runs with coverage paused (see _traced_solve)
        s.solve(gi, out)
        s.save_results({"path_to_output": out, "sigma": "sigma.npz"}, gi)
        s2, r2 = _solver({"IterationMax": 1})
        gi2 = r2.get_param("green")
        gi2.update(s2.read_init({"path_to_input": out, "sigma_init": "sigma.npz"}))
        _preimport()
        tracer = _Tracer()
        s2._phase_tracer = tracer
        start_tracing()
        try:
            tracer.base = tracemalloc.get_traced_memory()[0]
            s2.solve(gi2, out)
        finally:
            tracemalloc.stop()
    return _traced_result(s2, tracer)


_RSS_SCRIPT = r"""
import json, resource, sys, tempfile
import hwave.qlmsio.read_input_k as read_input_k
import hwave.solver.flex as flex_mod
solve = sys.argv[1] == "solve"
idict = {"path_to_input": "tests/rpa/input_2orb", "Geometry": "geom.dat", "Transfer": "transfer.dat",
         "CoulombInter": "coulombinter.dat"}
r = read_input_k.QLMSkInput({"path_to_input": "tests/rpa/input_2orb", "interaction": idict})
par = {"T": 2.0, "filling": 0.5, "CellShape": [6, 6, 1], "SubShape": [1, 1, 1], "Nmat": 64,
       "IterationMax": 3, "Mix": 0.5, "EPS": 1e-12, "flex_hartree_fock": True,
       "longitudinal_bond_channels": True, "longitudinal_bond_output_full": True,
       "mixing_scheme": "anderson", "anderson_depth": 8}
info = {"mode": "FLEX", "param": par, "enable_spin_orbital": False, "calc_scheme": "general"}
s = flex_mod.FLEX(r.get_param("ham"), {}, info)
gi = r.get_param("green")
peak = None
if solve:
    with tempfile.TemporaryDirectory() as out:
        s.solve(gi, out)
        s.save_results({"path_to_output": out, "sigma": "sigma.npz", "green": "green.npz"}, gi)
    peak = s._bond_est["peak"]
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
if sys.platform != "darwin":
    rss *= 1024
print(json.dumps({"rss": rss, "peak": peak}))
"""


class TestSubprocessRSS(unittest.TestCase):
    #: incremental regression bound (gated peak RSS minus the calibrated
    #: baseline), calibrated 2026-09-06 on the 6x6, Nmat=64, depth-8,
    #: output_full case (measured: baseline 80 MiB, gated 238 MiB, estimate
    #: 186 MiB, increment 158 MiB); 20 % slack is applied in the assertion.
    INCREMENT_BOUND_BYTES = 165 * 1024 ** 2

    @heavy
    def test_subprocess_rss_below_estimate_plus_allowance(self):
        env = dict(os.environ, PYTHONPATH="src:.")

        def _run(kind):
            out = subprocess.run([sys.executable, "-B", "-c", _RSS_SCRIPT, kind], env=env,
                                 capture_output=True, text=True, check=True)
            line = [ln for ln in out.stdout.splitlines() if ln.startswith("{")][-1]
            return json.loads(line)
        base = _run("baseline")
        gated = _run("solve")
        logging.getLogger("qlms").info("RSS baseline %.1f MiB, gated %.1f MiB, estimate %.1f MiB",
                                       base["rss"] / 2 ** 20, gated["rss"] / 2 ** 20,
                                       gated["peak"] / 2 ** 20)
        self.assertLess(gated["rss"], gated["peak"] + base["rss"])
        self.assertLess(gated["rss"] - base["rss"], 1.2 * self.INCREMENT_BOUND_BYTES)


class TestDeviceMemoryTable(unittest.TestCase):
    _KW = dict(nmat=64, nvol=16, norb=2, B=3, depth=4, output_full=False, split_seed=False,
               n_types=1, freq_batch=None, cap_gb=200.0, mixing="anderson")

    def test_no_device_table_without_available_bytes(self):
        from hwave.solver.flex_bond import estimate_bond_memory
        est = estimate_bond_memory(**self._KW)
        self.assertNotIn("device_rows", est)

    #: the device table's symbols at ``_KW`` (spec 4.6 plus the two
    #: persistent rows that are resident for the whole Phase B solve)
    _IT = 16
    _NVOL = 16
    _P = 4
    _ND = 3 * _P
    _NMAT = 64

    @classmethod
    def _sym(cls):
        it, nvol, P, ND, nmat = cls._IT, cls._NVOL, cls._P, cls._ND, cls._NMAT
        return (nvol * ND * ND * it,                 # S
                nmat * nvol * P * it,                # G
                nmat * nvol * P * P * it,            # C
                7 * nvol * ND * ND * it)             # dressing per batch row

    @classmethod
    def _bubble(cls):
        """The bubble's device temporaries -- the same expression as the
        host row, which was derived for that allocation pattern."""
        it, nvol, P, ND, nmat = cls._IT, cls._NVOL, cls._P, cls._ND, cls._NMAT
        prep = it * nvol * (ND ** 2 + 4 * P * (nmat + 2))
        pair = it * nvol * (2 * ND ** 2 + 3 * nmat * P ** 2 + 2 * nmat * P + 8 * P)
        return max(prep, pair)

    @classmethod
    def _guard(cls, nb):
        """The conditioning guard's device row (issue #197), incremental
        to the dressing row at the same batch (under
        ``guard_freqs = "all"``, the default; factor 4, raised from 3 to
        keep headroom over the measured ~3x peak)."""
        return 4 * nb * cls._NVOL * cls._ND * cls._ND * cls._IT

    @classmethod
    def _need(cls, nb, factor_bytes=0):
        S, G, C, per = cls._sym()
        # 5 G the SCF loop's arrays, one more G the bubble's tail (issue #196)
        return 1.25 * (5 * S + 5 * G + G + factor_bytes
                       + max(per * nb + cls._guard(nb), 6 * C, cls._bubble()))

    def test_device_rows_and_selection(self):
        from hwave.solver.flex_bond import estimate_bond_memory
        S, G, C, per = self._sym()
        est = estimate_bond_memory(device_available=int(2.0e8), **self._KW)
        self.assertEqual(est["device_rows"]["vertices_static"], 5 * S)
        # the SCF loop's device Green-function/sigma arrays outlive every bond
        # phase, so they are a persistent device row like the host's
        self.assertEqual(est["device_rows"]["flex_arrays"], 5 * G)
        self.assertEqual(est["device_rows"]["second_order_factors"], 0)
        self.assertEqual(est["device_rows"]["transport"], 6 * C)
        # the bubble runs on the device too (issue #196), so its temporaries
        # are a device phase row with the host row's expression
        self.assertEqual(est["device_rows"]["bubble"], self._bubble())
        # ... and its tail is a solve-scoped device copy, so a persistent row
        self.assertEqual(est["device_rows"]["green0_tail"], G)
        nb = est["device_nb"]
        self.assertEqual(est["device_rows"]["dressing"], per * nb)
        self.assertEqual(est["device_rows"]["guard"], self._guard(nb))
        self.assertLessEqual(self._need(nb), 0.9 * 2.0e8)
        self.assertTrue(nb == self._NMAT or self._need(nb + 1) > 0.9 * 2.0e8)
        nb_host = estimate_bond_memory(device_available=None, **self._KW)["nb"]
        self.assertEqual(est["nb"], min(nb_host, est["device_nb"]))

    def test_guard_freqs_static_caps_the_row_at_one_slice(self):
        """Under ``guard_freqs = "static"`` only the zero-frequency slice
        (``nvol`` blocks) is ever guarded per batch, so the row does not
        scale with the selected ``nb``."""
        from hwave.solver.flex_bond import estimate_bond_memory
        S, G, C, per = self._sym()
        est = estimate_bond_memory(device_available=int(2.0e8), guard_freqs="static", **self._KW)
        self.assertEqual(est["device_rows"]["guard"], 4 * self._NVOL * self._ND * self._ND * self._IT)

    def test_guard_disabled_allocates_nothing(self):
        """``guard_enabled=False`` (the conditioning floor is off,
        ``cond_tol is None``) allocates no device guard row at all."""
        from hwave.solver.flex_bond import estimate_bond_memory
        est = estimate_bond_memory(device_available=int(2.0e8), guard_enabled=False, **self._KW)
        self.assertEqual(est["device_rows"]["guard"], 0)

    def test_second_order_mirror_tightens_the_device_batch(self):
        """``flex_second_order = "local"`` compiles a factor pack that is
        mirrored on the device for the whole solve, so it has to lower the
        admissible batch (and, at a tight enough cap, refuse the run)."""
        from hwave.solver.flex_bond import estimate_bond_memory
        cap = 1.1e7
        avail = int(cap / 0.9)
        bare = estimate_bond_memory(device_available=avail, **self._KW)
        fb = 2_000_000
        packed = estimate_bond_memory(device_available=avail, factor_bytes=fb, **self._KW)
        self.assertEqual(packed["device_rows"]["second_order_factors"], fb)
        self.assertLess(packed["device_nb"], bare["device_nb"])
        self.assertLessEqual(self._need(packed["device_nb"], fb), cap)
        # and a pack large enough to eat the remaining headroom refuses at nb = 1
        tight = int(self._need(1) * 1.01 / 0.9)
        estimate_bond_memory(device_available=tight, **self._KW)      # fits without the mirror
        with self.assertRaises(ValueError) as cm:
            estimate_bond_memory(device_available=tight,
                                 factor_bytes=int(self._need(1)), **self._KW)
        self.assertIn("second_order_factors", str(cm.exception))

    def test_refusal_names_the_phase(self):
        from hwave.solver.flex_bond import estimate_bond_memory
        with self.assertRaises(ValueError) as cm:
            estimate_bond_memory(device_available=1000, **self._KW)
        self.assertIn("device", str(cm.exception).lower())
        self.assertTrue("dressing" in str(cm.exception) or "transport" in str(cm.exception))

    def test_the_tail_row_can_decide_admission(self):
        """``BondDeviceContext`` allocates the tail AFTER the reading the
        device table is written against, so a run that fits without it and
        not with it has to be refused rather than fail mid-solve."""
        from hwave.solver.flex_bond import estimate_bond_memory
        S, G, C, per = self._sym()
        phase = max(per * 1 + self._guard(1), 6 * C, self._bubble())
        without = 1.25 * (5 * S + 5 * G + phase)
        with_tail = 1.25 * (5 * S + 5 * G + G + phase)
        self.assertGreater(with_tail, without)
        cap = 0.5 * (without + with_tail)
        avail = int(cap / 0.9)
        with self.assertRaises(ValueError) as cm:
            estimate_bond_memory(device_available=avail, **self._KW)
        self.assertIn("green0_tail", str(cm.exception))

    def test_explicit_batch_validated_against_both_tables(self):
        from hwave.solver.flex_bond import estimate_bond_memory
        # Pick device_available so the nb=64 device need clears the cap (but
        # nb=1 still fits, so this exercises the explicit-batch check rather
        # than the generic phase-at-nb=1 refusal).
        it = 16; nvol = 16; P = 4; ND = 3 * P; nmat = 64
        S = nvol * ND * ND * it; C = nmat * nvol * P * P * it
        dev_need_64 = 1.25 * (5 * S + max(7 * 64 * nvol * ND * ND * it, 6 * C))
        device_available = int(dev_need_64 / 0.9 * 0.8)
        kw = dict(self._KW, freq_batch=64)
        with self.assertRaises(ValueError) as cm:
            estimate_bond_memory(device_available=device_available, **kw)
        msg = str(cm.exception)
        self.assertIn("longitudinal_bond_freq_batch", msg)
        self.assertIn("device", msg.lower())


class TestHostBubbleRowOnTheDevicePath(unittest.TestCase):
    """With the bubble on the device the HOST no longer allocates its
    temporaries: it holds one finished channel-pair block at a time on its
    way into the store, i.e. ``C`` bytes (issue #196). The host-only
    preflight call, which runs before the backend is known, keeps the CPU
    expression."""

    _KW = dict(nmat=64, nvol=16, norb=2, B=3, depth=4, output_full=False, split_seed=False,
               n_types=1, freq_batch=None, cap_gb=200.0, mixing="anderson")

    @classmethod
    def _sym(cls):
        it, nvol, P, ND, nmat = 16, 16, 4, 3 * 4, 64
        prep = it * nvol * (ND ** 2 + 4 * P * (nmat + 2))
        pair = it * nvol * (2 * ND ** 2 + 3 * nmat * P ** 2 + 2 * nmat * P + 8 * P)
        return max(prep, pair), nmat * nvol * P * P * it

    def test_host_only_call_keeps_the_cpu_expression(self):
        from hwave.solver.flex_bond import estimate_bond_memory
        cpu_row, _C = self._sym()
        est = estimate_bond_memory(**self._KW)
        self.assertEqual(est["phase_rows"]["bubble"], cpu_row)

    def test_with_a_device_reading_the_host_row_is_one_block(self):
        from hwave.solver.flex_bond import estimate_bond_memory
        cpu_row, C = self._sym()
        self.assertNotEqual(cpu_row, C)
        est = estimate_bond_memory(device_available=2 ** 62, **self._KW)
        self.assertEqual(est["phase_rows"]["bubble"], C)


class TestDevicePhasePrecedence(unittest.TestCase):
    """Which phase row a refusal names when two of them are exactly equal:
    bubble, then dressing, then transport."""

    def test_helper_breaks_ties_in_order(self):
        from hwave.solver.flex_bond import _largest_dev_phase
        self.assertEqual(_largest_dev_phase({"bubble": 5, "dressing": 5, "transport": 5}),
                         "bubble")
        self.assertEqual(_largest_dev_phase({"bubble": 4, "dressing": 5, "transport": 5}),
                         "dressing")
        self.assertEqual(_largest_dev_phase({"bubble": 4, "dressing": 4, "transport": 5}),
                         "transport")
        self.assertEqual(_largest_dev_phase({"bubble": 6, "dressing": 4, "transport": 5}),
                         "bubble")

    def test_a_real_bubble_transport_tie_names_the_bubble(self):
        """norb = 1, B = 4, Nmat = 40: ``pair`` and ``6 C`` coincide."""
        from hwave.solver.flex_bond import estimate_bond_memory
        kw = dict(nmat=40, nvol=8, norb=1, B=4, depth=0, output_full=False, split_seed=False,
                  n_types=1, freq_batch=None, cap_gb=200.0, mixing="linear")
        it, nvol, P, ND, nmat = 16, 8, 1, 4, 40
        pair = it * nvol * (2 * ND ** 2 + 3 * nmat * P ** 2 + 2 * nmat * P + 8 * P)
        self.assertEqual(pair, 6 * nmat * nvol * P * P * it)
        self.assertGreater(pair, 7 * nvol * ND * ND * it)
        with self.assertRaises(ValueError) as cm:
            estimate_bond_memory(device_available=1000, **kw)
        self.assertIn("'bubble'", str(cm.exception))

    def test_a_real_dressing_transport_tie_names_the_dressing(self):
        """norb = 2, B = 6, Nmat = 42: the dressing batch and ``6 C``
        coincide, and both are above the bubble."""
        from hwave.solver.flex_bond import estimate_bond_memory
        kw = dict(nmat=42, nvol=4, norb=2, B=6, depth=0, output_full=False, split_seed=False,
                  n_types=1, freq_batch=None, cap_gb=200.0, mixing="linear")
        it, nvol, P, ND, nmat = 16, 4, 4, 24, 42
        pair = it * nvol * (2 * ND ** 2 + 3 * nmat * P ** 2 + 2 * nmat * P + 8 * P)
        dressing = 7 * nvol * ND * ND * it
        self.assertEqual(dressing, 6 * nmat * nvol * P * P * it)
        self.assertGreater(dressing, pair)
        with self.assertRaises(ValueError) as cm:
            estimate_bond_memory(device_available=1000, **kw)
        self.assertIn("'dressing'", str(cm.exception))


class TestDeviceBubbleRow(unittest.TestCase):
    """A shape whose BUBBLE is the largest of the three device phase rows
    (issue #196). ``B = 5``, ``norb = 1``, ``Nmat = 44``, ``nvol = 8``:
    the bubble's per-pair buffers grow with ``Nmat`` while the dressing
    batch (plus its incremental guard row, issue #197) does not, and the
    transport's ``6 C`` stays below them at ``norb = 1``. ``Nmat`` is 44,
    not 42: the guard row's factor was raised from 3 to 4 (issue #197
    review), which would otherwise put the guarded dressing row above the
    bubble at ``Nmat = 42``; 44 is the minimal integer that keeps the
    bubble dominant."""

    _KW = dict(nmat=44, nvol=8, norb=1, B=5, depth=0, output_full=False, split_seed=False,
               n_types=1, freq_batch=None, cap_gb=200.0, mixing="linear")

    _IT, _NVOL, _P, _ND, _NMAT, _B = 16, 8, 1, 5, 44, 5

    @classmethod
    def _rows(cls):
        it, nvol, P, ND, nmat = cls._IT, cls._NVOL, cls._P, cls._ND, cls._NMAT
        prep = it * nvol * (ND ** 2 + 4 * P * (nmat + 2))
        pair = it * nvol * (2 * ND ** 2 + 3 * nmat * P ** 2 + 2 * nmat * P + 8 * P)
        return dict(bubble=max(prep, pair),
                    transport=6 * nmat * nvol * P * P * it,
                    dressing1=7 * 1 * nvol * ND * ND * it,
                    guard1=4 * 1 * nvol * ND * ND * it,
                    # 5 S vertices, 5 G the SCF arrays, one more G the tail
                    persistent=5 * nvol * ND * ND * it + 6 * nmat * nvol * P * it)

    def test_the_fixture_really_is_bubble_dominated(self):
        r = self._rows()
        self.assertGreater(r["bubble"], r["transport"])
        self.assertGreater(r["bubble"], r["dressing1"] + r["guard1"])

    def test_device_need_takes_the_bubble_row(self):
        from hwave.solver.flex_bond import estimate_bond_memory
        r = self._rows()
        need1 = 1.25 * (r["persistent"] + r["bubble"])
        need2 = 1.25 * (r["persistent"] + 2 * (r["dressing1"] + r["guard1"]))
        self.assertGreater(need2, need1)          # nb = 2 is dressing-dominated
        # admit nb = 1 and refuse nb = 2, so the selected batch is 1 and the
        # bubble is the phase row the need is built on
        avail = int((need1 + need2) / 2 / 0.9)
        est = estimate_bond_memory(device_available=avail, **self._KW)
        self.assertEqual(est["device_nb"], 1)
        self.assertEqual(est["device_rows"]["bubble"], r["bubble"])
        self.assertAlmostEqual(est["device_need"], need1, delta=1e-6 * need1)

    def test_refusal_names_the_bubble_when_it_is_the_largest_row(self):
        from hwave.solver.flex_bond import estimate_bond_memory
        with self.assertRaises(ValueError) as cm:
            estimate_bond_memory(device_available=1000, **self._KW)
        msg = str(cm.exception)
        self.assertIn("device", msg.lower())
        self.assertIn("'bubble'", msg)

    def test_the_table_print_carries_the_row(self):
        from hwave.solver.flex_bond import estimate_bond_memory
        r = self._rows()
        need1 = 1.25 * (r["persistent"] + r["bubble"])
        est = estimate_bond_memory(device_available=int(need1 * 1.5 / 0.9), **self._KW)
        self.assertIn("bubble", est["device_table"])



# ---------------------------------------------------------------------------
# The spin-orbital bond FLEX (issue #270): the plan rows against the traced
# memory of the solve, and the over-cap refusal
# ---------------------------------------------------------------------------

#: the traced phases of the spin-orbital bond solve (one per ``_traced``
#: scope), each a phase of the admitted plan
_SO_PHASES = ("green_mu", "density_hf", "bubble", "dressing", "w_conversion", "transport",
              "convergence", "mixing", "post_scf")
#: the resident rows allocated before ``green_mu`` of the first map: the
#: vertex, the store slot, the two chi0q / chiq buffers, the solver's small
#: objects and the SCF persistent rows
_SO_RESIDENT = ("gamma_b", "chibar", "collapses", "solver_bookkeeping", "state",
                "seed_envelope", "anderson_history", "anderson_work", "eigenpairs_hf",
                "flex_arrays", "hf_tables")
#: the fixtures of the gate and the layout each admits
_SO_CASES = (("SOC_ALL_TYPES", "dense"), ("ZEEMAN_SZ_ALL", "sz_packed"))
_SO_CAP_KEY = "[mode.param] longitudinal_bond_memory_cap_gb"
_SO_OVERCAP_HEAD = "spin-orbital bond FLEX needs an estimated peak of"
_SO_REMEDY_AUTO = ("The frequency batch was selected automatically; the smallest batch "
                   "(nb = 1) was tried.")


def _so_fixture(name):
    from tests import so_bond_entry_fixtures as F
    from tests import so_bond_flex_fixtures as X
    return getattr(X, name, None) or getattr(F, name)


def _so_traced_solve(fixture, nmat, drop=None):
    """The traced spin-orbital bond FLEX solve behind
    :class:`TestSOBondPlanRows` (4 x 4 mesh, ``Nmat = nmat``, two maps);
    runs in a fresh process (:func:`tests.isolated_trace.run_isolated`,
    issue #266). ``drop`` names an extra row that
    ``flex_so_bond.flex_so_bond_rows`` leaves out (a mutation of the
    admission's rows; a traced phase without a row is bounded by the
    resident rows alone)."""
    from unittest import mock
    from hwave.solver import flex_so_bond
    from tests import so_bond_flex_fixtures as X
    fx = _so_fixture(fixture)
    param = {"Nmat": int(nmat), "IterationMax": 2}
    rows = flex_so_bond.flex_so_bond_rows

    def _rows(**kw):
        resident, extra = rows(**kw)
        return resident, tuple(r for r in extra if r[1] != drop)

    patch = (mock.patch.object(flex_so_bond, "flex_so_bond_rows", _rows) if drop is not None
             else contextlib.nullcontext())
    _preimport()
    from hwave.solver import so_bond, fingerprint  # noqa: F401
    with tempfile.TemporaryDirectory() as d, tempfile.TemporaryDirectory() as out, \
            _coverage_paused(), patch:
        # an identical untraced solve first (see _traced_solve)
        w, gw = X.build_solver(X.write_flex_case(d, fx, param=param))
        w.solve(gw, out)
        del w, gw
        s, gi = X.build_solver(X.write_flex_case(d, fx, param=param))
        tracer = _Tracer()
        s._phase_tracer = tracer
        start_tracing()
        try:
            tracer.base = tracemalloc.get_traced_memory()[0]
            s.solve(gi, out)
        finally:
            tracemalloc.stop()
    plan = s._so_admission.plan
    phases = {ph for ph, _, _ in plan.rows if ph != "resident"}
    resident = sum(b for ph, _, b in plan.rows if ph == "resident")
    out = {}
    for ph, peak in tracer.peaks.items():
        bound = plan.phase_total(ph) if ph in phases else resident
        out[ph] = {"peak": peak, "bound": bound,
                   "rows": sum(b for q, _, b in plan.rows if q == ph)}
    return {"phases": out, "resident_total": resident, "layout": plan.layout, "nb": plan.nb,
            "resident_rows": [nm for ph, nm, _ in plan.rows if ph == "resident"],
            "row_names": [nm for ph, nm, _ in plan.rows if ph != "resident"],
            "maps": int(s.map_iteration)}


def _so_bound_failures(res):
    """The traced phases whose peak since solve entry exceeds the plan's
    phase total (no lower bound is asserted)."""
    return sorted(ph for ph, v in res["phases"].items() if v["peak"] > v["bound"])


def _so_ratio_report(label, res):
    """The per-phase ratio ``(peak - resident_total) / rows(phase)``,
    logged (reported, not asserted)."""
    lines = []
    for ph in _SO_PHASES:
        v = res["phases"][ph]
        ratio = (v["peak"] - res["resident_total"]) / v["rows"] if v["rows"] else float("nan")
        lines.append("  {:<13s} peak {:>10d}  bound {:>10d}  ratio {:.3f}".format(
            ph, v["peak"], v["bound"], ratio))
    logging.getLogger("qlms").info("%s (%s, nb = %d, resident %d):\n%s", label, res["layout"],
                                   res["nb"], res["resident_total"], "\n".join(lines))


#: the traced phases of the spin-orbital bond archive (#270): the final
#: susceptibility pass after the self-consistency (bubble, dressing) and the
#: writer call of ``save_results``
_SO_ARCHIVE_PHASES = ("archive_bubble", "archive_dressing", "archive_write")
#: the outputs of the archive runs (green.npz is the archive's companion)
_SO_ARCHIVE_OUTPUTS = {"green": "green", "sigma": "sigma", "chi0q": "chi0q", "chiq": "chiq"}
#: name -> (fixture, extra [mode.param], block layout, output layout)
_SO_ARCHIVE_CASES = {
    "dense_npz": ("SOC_ALL_TYPES", {}, "dense", "npz"),
    "packed_sidecar": ("ZEEMAN_SZ_ALL", {"longitudinal_bond_output_layout": "sidecar"},
                       "sz_packed", "sidecar"),
}


def _so_archive_traced_solve(case, nmat, drops=(None,)):
    """The traced spin-orbital bond FLEX solves and saves behind
    :class:`TestSOBondArchiveRows` (4 x 4 mesh, ``Nmat = nmat``, two maps,
    ``longitudinal_bond_output_full = true``); runs in a fresh process
    (:func:`tests.isolated_trace.run_isolated`, issue #266). After one
    untraced solve and save, one traced solve and save per entry of
    ``drops``, in order; returns one result per entry. The peaks are
    measured from the traced memory at SOLVE entry, through ``save_results``
    (whose writer call is the ``archive_write`` phase). An entry ``[phase,
    name]`` leaves that row out of ``so_bond._plan_rows`` for its run (a
    mutation of the admitted plan); ``None`` runs the plan unchanged."""
    from unittest import mock
    from hwave.solver import so_bond
    from tests import so_bond_flex_fixtures as X
    fixture, extra, _bl, _ol = _SO_ARCHIVE_CASES[case]
    fx = _so_fixture(fixture)
    param = dict({"Nmat": int(nmat), "IterationMax": 2, "Mix": 0.5,
                  "longitudinal_bond_output_full": True}, **extra)
    plan_rows = so_bond._plan_rows

    def _patch(drop):
        if drop is None:
            return contextlib.nullcontext()

        def _rows(*a, **kw):
            return tuple(r for r in plan_rows(*a, **kw) if [r[0], r[1]] != list(drop))
        return mock.patch.object(so_bond, "_plan_rows", _rows)

    def _run(d, tracer=None):
        inp = X.write_flex_case(d, fx, param=param, output=dict(_SO_ARCHIVE_OUTPUTS))
        info = inp["file"]["output"]
        out = info["path_to_output"]
        os.makedirs(out, exist_ok=True)
        s, gi = X.build_solver(inp)
        s.validate_output_paths(info, out)
        if tracer is None:
            s.solve(gi, out)
            s.save_results(info, gi)
            return s
        s._phase_tracer = tracer
        start_tracing()
        try:
            tracer.base = tracemalloc.get_traced_memory()[0]
            s.solve(gi, out)
            s.save_results(info, gi)
        finally:
            tracemalloc.stop()
        return s

    def _result(s, tracer, out_dir):
        plan = s._so_admission.plan
        resident = sum(b for ph, _, b in plan.rows if ph == "resident")
        phases = {}
        for ph in _SO_ARCHIVE_PHASES:
            if ph in tracer.peaks:
                phases[ph] = {"peak": tracer.peaks[ph], "bound": plan.phase_total(ph),
                              "rows": sum(b for q, _, b in plan.rows if q == ph)}
        return {"phases": phases, "resident_total": resident, "layout": plan.layout,
                "nb": plan.nb, "output_layout": s._so_admission.archive.layout,
                "rows": [[ph, nm, b] for ph, nm, b in plan.rows],
                "maps": int(s.map_iteration), "written": sorted(os.listdir(out_dir))}

    _preimport()
    results = []
    with tempfile.TemporaryDirectory() as dw, _coverage_paused():
        # an identical untraced solve and save first, into its own
        # directory (see _traced_solve): the first use of the archive
        # writer (zip, secrets, the npy header code) is not archive memory
        _run(dw)
        for drop in drops:
            with tempfile.TemporaryDirectory() as d, _patch(drop):
                tracer = _Tracer()
                s = _run(d, tracer)
                results.append(_result(s, tracer, os.path.join(d, "out")))
            del s, tracer
    return results


def _so_archive_ratio_report(label, res):
    """The per-phase ratios ``peak / phase_total`` and ``(peak -
    resident_total) / rows(phase)``, logged (reported, not asserted)."""
    lines = []
    for ph in _SO_ARCHIVE_PHASES:
        v = res["phases"][ph]
        lines.append("  {:<16s} peak {:>10d}  bound {:>10d}  peak/bound {:.3f}  "
                     "(peak - resident)/rows {:.3f}".format(
                         ph, v["peak"], v["bound"], v["peak"] / v["bound"],
                         (v["peak"] - res["resident_total"]) / v["rows"]))
    logging.getLogger("qlms").info("%s (%s, %s, nb = %d, resident %d):\n%s", label,
                                   res["layout"], res["output_layout"], res["nb"],
                                   res["resident_total"], "\n".join(lines))


#: the row the break of :class:`TestSOBondArchiveRows` leaves out of the plan
_SO_ARCHIVE_DROP = ["archive_dressing", "dress_batch"]


class TestSOBondArchiveRows(unittest.TestCase):
    """Host memory of the spin-orbital bond archive (#270): each traced
    archive phase (the final susceptibility pass and the writer call of
    ``save_results``) stays within the admitted plan's phase total, measured
    from solve entry in a fresh process.

    The break (the plan without the archive's ``dress_batch`` row) runs in
    the same fresh process as the unchanged dense run, after it: measured
    on macOS (numpy 2.4.6 and 1.26.4), the traced ``archive_dressing`` peak
    then exceeds the broken bound by about 24 % of the dropped row, and the
    three phases of repeated runs in one process agree to about 1 KB.

    The ``archive_write`` row is a bound, not a copy detector: at these
    sizes its headroom (about 1.1 MB, dominated by the zip-chunk term) is
    larger than ``chi_w`` itself (819 KB dense, 307 KB packed), so a full
    copy of ``chi_w`` in the writer would still pass it. The writer's
    no-copy property is covered by ``TestNoCopy`` of
    ``tests/test_so_bond_archive.py`` (64 MiB) and by
    ``TestWiring.test_no_store_copy`` of
    ``tests/test_so_bond_archive_flex.py`` (the store's own slot)."""

    _cache = {}

    @classmethod
    def _measure(cls, case):
        """The isolated results of ``case``: ``[unchanged]``, or for
        ``dense_npz`` ``[unchanged, without _SO_ARCHIVE_DROP]`` (one process,
        shared by the two tests that read it)."""
        if case not in cls._cache:
            drops = [None, _SO_ARCHIVE_DROP] if case == "dense_npz" else [None]
            cls._cache[case] = run_isolated(_THIS, "_so_archive_traced_solve", case, 8, drops)
        return cls._cache[case]

    @classmethod
    def tearDownClass(cls):
        cls._cache.clear()

    def _check(self, case):
        _fx, _extra, layout, output_layout = _SO_ARCHIVE_CASES[case]
        res = self._measure(case)[0]
        self.assertEqual((res["layout"], res["output_layout"]), (layout, output_layout))
        self.assertEqual(res["maps"], 2)
        self.assertIn("longitudinal_bond.npz", res["written"])
        self.assertIn("green.npz", res["written"])
        self.assertIn(_SO_ARCHIVE_DROP, [r[:2] for r in res["rows"]])
        self.assertEqual(sorted(res["phases"]), sorted(_SO_ARCHIVE_PHASES))
        _so_archive_ratio_report(case, res)
        for ph in _SO_ARCHIVE_PHASES:
            v = res["phases"][ph]
            self.assertLessEqual(v["peak"], v["bound"],
                                 "{}: phase {} peak since solve entry {} > plan phase total {}"
                                 .format(case, ph, v["peak"], v["bound"]))

    def test_dense_npz(self):
        self._check("dense_npz")

    def test_packed_sidecar(self):
        self._check("packed_sidecar")

    def test_dropping_dress_batch_fails(self):
        ref, res = self._measure("dense_npz")
        # the mutation applied: the admitted plan lost exactly the archive's
        # dress_batch row (the SCF dressing keeps its own)
        self.assertNotIn(_SO_ARCHIVE_DROP, [r[:2] for r in res["rows"]])
        self.assertEqual(res["rows"], [r for r in ref["rows"] if r[:2] != _SO_ARCHIVE_DROP])
        self.assertIn(["dressing", "dress_batch"], [r[:2] for r in res["rows"]])
        self.assertEqual(sorted(res["phases"]), sorted(_SO_ARCHIVE_PHASES))
        v = res["phases"]["archive_dressing"]
        self.assertGreater(v["peak"], v["bound"],
                           "the archive_dressing peak {} stays within the bound {} of the plan "
                           "without its dress_batch row".format(v["peak"], v["bound"]))


def _traced_interning(counts):
    """The bytes tracemalloc counts while ``n`` new names are interned, for
    each ``n`` of ``counts`` in order, after one
    :func:`tests.isolated_trace.start_tracing`; runs in a fresh process."""
    names = [["traced_name_{}_{}".format(k, i) for i in range(n)] for k, n in enumerate(counts)]
    out = []
    start_tracing()
    try:
        for group in names:
            base = tracemalloc.get_traced_memory()[0]
            for name in group:
                sys.intern(name)
            out.append(tracemalloc.get_traced_memory()[0] - base)
    finally:
        tracemalloc.stop()
    return out


class TestStartTracing(unittest.TestCase):
    """The growth of the interpreter's table of interned strings, one
    allocation of a few MB in these processes, is not part of a
    measurement that begins with ``start_tracing``: which phase it fell in
    depended on the number of names in all imported modules."""

    def test_room_for_new_names(self):
        few, many = run_isolated(_THIS, "_traced_interning", [5000, 400000])
        self.assertLess(few, 2 ** 12)
        # the growth is an allocation tracemalloc counts
        self.assertGreater(many, 10 ** 6)


class TestSOBondPlanRows(unittest.TestCase):
    """Host memory: every traced phase of the spin-orbital bond FLEX
    solve stays within the admitted plan's phase total (resident rows plus
    the phase's rows), both layouts."""

    def _check(self, nmat):
        for fixture, layout in _SO_CASES:
            with self.subTest(fixture=fixture, nmat=nmat):
                res = run_isolated(_THIS, "_so_traced_solve", fixture, nmat)
                self.assertEqual(res["layout"], layout)
                self.assertEqual(res["maps"], 2)
                self.assertEqual(sorted(res["resident_rows"]), sorted(_SO_RESIDENT))
                self.assertEqual(sorted(res["phases"]), sorted(_SO_PHASES))
                _so_ratio_report("{} Nmat {}".format(fixture, nmat), res)
                for ph in _SO_PHASES:
                    v = res["phases"][ph]
                    self.assertLessEqual(v["peak"], v["bound"],
                                         "{} Nmat {}: phase {} peak since solve entry {} > plan "
                                         "phase total {}".format(fixture, nmat, ph, v["peak"],
                                                                 v["bound"]))

    def test_rows_bound_traced_smoke(self):
        self._check(8)

    def test_rows_bound_traced(self):
        # measured 1.4 s (numpy 2.4.6) / 1.6 s (numpy 1.26.4) on macOS, the
        # process start included: below the heavy threshold
        self._check(32)

    def test_dropping_a_row_fails(self):
        fixture = _SO_CASES[0][0]
        res = run_isolated(_THIS, "_so_traced_solve", fixture, 8, "transport")
        # the mutation applied: the admitted plan has no transport row
        self.assertNotIn("transport", res["row_names"])
        self.assertIn("transport", _so_bound_failures(res))


def _so_overcap_solve(fixture):
    """The over-cap spin-orbital bond FLEX run behind
    :class:`TestSOBondRefusal`, through ``solve`` in a fresh process: the
    refusal text, the traced peak of the refused solve above its entry and
    the calls of the preflight and of the store/vertex allocation."""
    from unittest import mock
    import hwave.solver.flex as flex_mod
    from hwave.solver import so_bond
    from tests import so_bond_flex_fixtures as X
    calls = {"preflight": 0, "open_store": 0, "so_bond_vertex": 0}

    def _spy(name, fn):
        def wrapped(*a, **kw):
            calls[name] += 1
            return fn(*a, **kw)
        return wrapped

    _preimport()
    with tempfile.TemporaryDirectory() as d, tempfile.TemporaryDirectory() as out, \
            _coverage_paused(), \
            mock.patch.object(flex_mod.FLEX, "_phase_b_preflight",
                              _spy("preflight", flex_mod.FLEX._phase_b_preflight)), \
            mock.patch.object(so_bond, "open_store", _spy("open_store", so_bond.open_store)), \
            mock.patch.object(so_bond, "so_bond_vertex",
                              _spy("so_bond_vertex", so_bond.so_bond_vertex)):
        s, gi = X.build_solver(X.write_flex_case(
            d, _so_fixture(fixture), param={"Nmat": 32, _SO_CAP_KEY.split()[-1]: 1e-6}))
        msg = None
        start_tracing()
        try:
            base = tracemalloc.get_traced_memory()[0]
            tracemalloc.reset_peak()
            try:
                s.solve(gi, out)
            except ValueError as exc:
                msg = str(exc)
            peak = tracemalloc.get_traced_memory()[1] - base
        finally:
            tracemalloc.stop()
    return {"message": msg, "peak": peak, "calls": calls,
            "admission": s._so_admission is not None}


class TestSOBondRefusal(unittest.TestCase):

    def test_message_and_no_allocation(self):
        for fixture, _layout in _SO_CASES:
            with self.subTest(fixture=fixture):
                res = run_isolated(_THIS, "_so_overcap_solve", fixture)
                msg = res["message"]
                self.assertIsNotNone(msg, "the over-cap run was not refused")
                self.assertTrue(msg.startswith(_SO_OVERCAP_HEAD), msg)
                self.assertIn("(" + _SO_CAP_KEY + "). " + _SO_REMEDY_AUTO + " ", msg)
                self.assertIn("raise " + _SO_CAP_KEY, msg)
                self.assertIn("shells (shell  |dr|  max|v|):", msg)
                self.assertNotIn("admitted cases", msg)
                self.assertNotIn("hwave_sc static", msg)
                # refused in the preflight, before the store and the vertex
                self.assertEqual(res["calls"], {"preflight": 1, "open_store": 0,
                                                "so_bond_vertex": 0})
                self.assertFalse(res["admission"])
                self.assertLessEqual(res["peak"], 2 ** 20)


if __name__ == "__main__":
    unittest.main()
