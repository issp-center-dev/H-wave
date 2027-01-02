"""``scf_status.dat``: the convergence status that UHFr and UHFk record.

Format version 1: one ``"{key} = {value}\\n"`` line per key, in the order of
:data:`KEYS`. ``[file.output] scf_status`` names the file (default
``"scf_status.dat"``); ``""`` disables it. With ``IterationMax = 0`` the
file is the only result written (a configured ``print_check`` file exists
and is empty), and one WARNING says so. The key is matched exactly; a
value that is not a string is refused before the SCF starts.
"""
import copy
import logging
import math
import os
import re
import shutil
import tempfile
import unittest

import tomli

from hwave import qlms
from hwave.input_spec import InputError
from tests.solver_checks import solver_checks_only

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

KEYS = ("format_version", "solver", "converged", "residual", "eps", "iterations",
        "iteration_max", "residual_definition", "note")

_DEFINITION = {"UHFk": "two_frobenius_over_size:uhfk_all_r",
               "UHFr": "two_frobenius_over_size:uhfr_full"}

_CASE = {"UHFk": "tests/uhfk/CoulombIntra", "UHFr": "tests/uhfr/coulombintra"}

_ZERO_WARNING = "no SCF step was performed (IterationMax = 0)"

def _input(solver, out, iteration_max=None, random_start=False, print_check=None,
           output=True):
    """The committed input of ``solver``'s case, with absolute input paths
    and the output in ``out``."""
    case = os.path.join(_REPO, _CASE[solver])
    with open(os.path.join(case, "input.toml"), "rb") as f:
        inp = tomli.load(f)
    inp["log"]["print_level"] = 0
    if print_check is not None:
        inp["log"]["print_check"] = print_check
    finput = inp["file"]["input"]
    finput["path_to_input"] = case
    if "interaction" in finput and solver == "UHFk":
        finput["interaction"]["path_to_input"] = case
    if random_start:
        finput.pop("initial", None)
        finput.pop("Initial", None)
        if solver == "UHFk":
            finput["initial_mode"] = "random"
    if iteration_max is not None:
        inp["mode"]["param"]["IterationMax"] = iteration_max
    if output:
        inp["file"]["output"]["path_to_output"] = out
    else:
        del inp["file"]["output"]
    return inp


def read_status(path):
    """``{key: value string}`` of a status file, and its raw text."""
    with open(path, "rb") as f:
        raw = f.read().decode()
    table = {}
    for line in raw.splitlines():
        key, _, value = line.partition(" = ")
        table[key] = value
    return table, raw


def check_invariants(test, table):
    eps = float(table["eps"])
    iterations = int(table["iterations"])
    iteration_max = int(table["iteration_max"])
    residual = float(table["residual"])
    test.assertTrue(math.isfinite(eps) and eps > 0)
    test.assertIn(table["converged"], ("true", "false"))
    test.assertTrue(0 <= iterations <= iteration_max)
    if iterations > 0:
        if table["residual"] == "nan":
            test.assertEqual(table["note"],
                             "residual not finite after step {}".format(iterations))
            test.assertEqual(table["converged"], "false")
        else:
            test.assertTrue(math.isfinite(residual) and residual >= 0)
    if table["converged"] == "true":
        test.assertGreater(iterations, 0)
        test.assertLess(residual, eps)
    if iterations == 0:
        test.assertEqual(table["converged"], "false")
        test.assertEqual(table["residual"], "nan")


class _Base(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self._level = logging.getLogger().level
        logging.getLogger().setLevel(logging.ERROR)

    def tearDown(self):
        logging.getLogger().setLevel(self._level)
        shutil.rmtree(self.d, ignore_errors=True)

    def _out(self, name):
        return os.path.join(self.d, name)

    def _run(self, inp):
        qlms.run(input_dict=copy.deepcopy(inp))

    def _status(self, out, name="scf_status.dat"):
        table, raw = read_status(os.path.join(out, name))
        check_invariants(self, table)
        return table, raw


class TestConvergence(_Base):

    def test_uhfk_converged(self):
        out = self._out("k")
        self._run(_input("UHFk", out))
        t, _ = self._status(out)
        self.assertEqual(t["format_version"], "1")
        self.assertEqual(t["solver"], "UHFk")
        self.assertEqual(t["converged"], "true")
        self.assertEqual(t["iterations"], "1")
        self.assertEqual(t["iteration_max"], "1000")
        self.assertLess(float(t["residual"]), 1e-12)
        self.assertEqual(t["eps"], repr(1e-12))
        self.assertEqual(t["residual_definition"], _DEFINITION["UHFk"])
        self.assertEqual(t["note"], "")

    def test_uhfk_not_converged(self):
        out = self._out("k")
        self._run(_input("UHFk", out, iteration_max=5, random_start=True))
        t, _ = self._status(out)
        self.assertEqual(t["converged"], "false")
        self.assertEqual(t["iterations"], "5")
        self.assertEqual(t["iteration_max"], "5")
        self.assertGreater(float(t["residual"]), float(t["eps"]))
        # the other results are still written
        self.assertTrue(os.path.exists(os.path.join(out, "energy.dat")))

    def test_uhfr_converged(self):
        out = self._out("r")
        self._run(_input("UHFr", out))
        t, _ = self._status(out)
        self.assertEqual(t["solver"], "UHFr")
        self.assertEqual(t["converged"], "true")
        self.assertGreater(int(t["iterations"]), 0)
        self.assertLess(float(t["residual"]), float(t["eps"]))
        self.assertEqual(t["eps"], repr(1e-8))
        self.assertEqual(t["residual_definition"], _DEFINITION["UHFr"])
        self.assertEqual(t["note"], "")

    def test_uhfr_not_converged(self):
        out = self._out("r")
        self._run(_input("UHFr", out, iteration_max=5, random_start=True))
        t, _ = self._status(out)
        self.assertEqual(t["converged"], "false")
        self.assertEqual(t["iterations"], "5")
        self.assertGreater(float(t["residual"]), float(t["eps"]))
        self.assertTrue(os.path.exists(os.path.join(out, "energy.dat")))

    def test_attributes_after_steps(self):
        """After a 5-step run the solver's attributes match the last line of
        the ``print_check`` trace (Rest to 8 significant digits)."""
        from hwave.solver import uhfk, uhfr
        for solver, cls in (("UHFk", uhfk.UHFk), ("UHFr", uhfr.UHFr)):
            with self.subTest(solver=solver):
                seen = []
                orig = cls.save_results

                def spy(this, *args, **kw):
                    seen.append((this.scf_converged, this.scf_iterations,
                                 this.scf_residual))
                    return orig(this, *args, **kw)

                out = self._out(solver + "_attr")
                cls.save_results = spy
                try:
                    self._run(_input(solver, out, iteration_max=5, random_start=True,
                                     print_check="check.dat"))
                finally:
                    cls.save_results = orig
                (converged, iterations, residual), = seen
                self.assertIs(converged, False)
                self.assertEqual(iterations, 5)
                with open(os.path.join(out, "check.dat")) as f:
                    last = f.read().splitlines()[-1].split(",")
                self.assertEqual(int(last[0]), 4)
                self.assertEqual("{:.8g}".format(residual), last[1].strip())
                t, _ = self._status(out)
                self.assertEqual(t["residual"], repr(residual))


class TestIterationMaxZero(_Base):

    def _zero_run(self, solver, **kw):
        out = self._out(solver)
        inp = _input(solver, out, iteration_max=0, **kw)
        with self.assertLogs("qlms", level="WARNING") as logs:
            self._run(inp)
        warnings = [r for r in logs.records if _ZERO_WARNING in r.getMessage()]
        self.assertEqual(len(warnings), 1, logs.output)
        return out, inp, warnings[0].getMessage()

    def _assert_zero_status(self, t, solver):
        self.assertEqual(t["solver"], solver)
        self.assertEqual(t["converged"], "false")
        self.assertEqual(t["iterations"], "0")
        self.assertEqual(t["iteration_max"], "0")
        self.assertEqual(t["residual"], "nan")
        self.assertEqual(t["note"], "no SCF step performed")

    def test_iteration_max_zero_via_run(self):
        for solver in ("UHFk", "UHFr"):
            with self.subTest(solver=solver):
                out, inp, msg = self._zero_run(solver)
                # energy, eigen and green are all configured
                for key in ("energy", "eigen", "green"):
                    self.assertIn(key, inp["file"]["output"])
                self.assertEqual(sorted(os.listdir(out)), ["scf_status.dat"])
                self.assertIn("no result file other than scf_status.dat is written", msg)
                t, _ = self._status(out)
                self._assert_zero_status(t, solver)

    def test_iteration_max_zero_with_print_check(self):
        for solver in ("UHFk", "UHFr"):
            with self.subTest(solver=solver):
                out, _, _ = self._zero_run(solver, print_check="check.dat")
                self.assertEqual(sorted(os.listdir(out)), ["check.dat", "scf_status.dat"])
                self.assertEqual(os.path.getsize(os.path.join(out, "check.dat")), 0)
                self._assert_zero_status(self._status(out)[0], solver)

    def test_iteration_max_zero_opted_out(self):
        for solver in ("UHFk", "UHFr"):
            with self.subTest(solver=solver):
                out = self._out(solver)
                inp = _input(solver, out, iteration_max=0)
                inp["file"]["output"]["scf_status"] = ""
                with self.assertLogs("qlms", level="WARNING") as logs:
                    self._run(inp)
                msgs = [r.getMessage() for r in logs.records
                        if _ZERO_WARNING in r.getMessage()]
                self.assertEqual(len(msgs), 1, logs.output)
                self.assertIn("no result file is written", msgs[0])
                self.assertEqual(os.listdir(out), [])

    def test_iteration_max_zero_direct(self):
        """The solver API without ``qlms.run``, built as qlms.run builds it."""
        from hwave.qlmsio.read_input import QLMSInput
        from requests.structures import CaseInsensitiveDict
        from hwave.qlmsio.read_input_k import QLMSkInput
        from hwave.solver.base import ParamDict
        from hwave.solver.uhfk import UHFk
        from hwave.solver.uhfr import UHFr
        for solver in ("UHFk", "UHFr"):
            with self.subTest(solver=solver):
                out = self._out(solver + "_direct")
                os.makedirs(out)
                inp = _input(solver, out, iteration_max=0)
                info_log = dict(inp["log"], print_step=1)
                info_mode = dict(inp["mode"])
                info_mode["param"] = ParamDict(info_mode["param"])
                finput = inp["file"]["input"]
                if solver == "UHFk":
                    read_io = QLMSkInput(finput)
                    cls = UHFk
                else:
                    files = CaseInsensitiveDict(
                        {k: os.path.join(finput["path_to_input"], v)
                         for k, v in finput["interaction"].items()})
                    for key in ("Initial", "OneBodyG"):
                        if key in finput:
                            files[key] = os.path.join(finput["path_to_input"], finput[key])
                    read_io = QLMSInput(files)
                    cls = UHFr
                green_info = read_io.get_param("green")
                sol = cls(read_io.get_param("ham"), info_log, info_mode)
                sol.solve(green_info, out)
                self.assertEqual((sol.scf_converged, sol.scf_iterations), (False, 0))
                self.assertTrue(math.isnan(sol.scf_residual))
                sol.save_results(inp["file"]["output"], green_info)
                self.assertEqual(sorted(os.listdir(out)), ["scf_status.dat"])
                self._assert_zero_status(self._status(out)[0], solver)


class TestFileFormat(_Base):

    def test_line_format_and_order(self):
        for solver in ("UHFk", "UHFr"):
            with self.subTest(solver=solver):
                out = self._out(solver)
                self._run(_input(solver, out))
                _, raw = self._status(out)
                lines = raw.splitlines(keepends=True)
                self.assertEqual([ln.split(" = ")[0] for ln in lines], list(KEYS))
                for line in lines:
                    self.assertRegex(line, r"^[a-z_]+ = .*\n$")
                self.assertEqual(lines[-1], "note = \n")
                self.assertNotIn("np.", raw)

    def test_default_without_file_output(self):
        """No ``[file.output]`` table: qlms.run writes into ``output``
        relative to the working directory."""
        here = os.getcwd()
        work = self._out("cwd")
        os.makedirs(work)
        try:
            os.chdir(work)
            self._run(_input("UHFk", None, output=False))
        finally:
            os.chdir(here)
        t, _ = self._status(os.path.join(work, "output"))
        self.assertEqual(t["converged"], "true")

    def test_custom_name(self):
        out = self._out("k")
        inp = _input("UHFk", out)
        inp["file"]["output"]["scf_status"] = "status.txt"
        self._run(inp)
        self.assertFalse(os.path.exists(os.path.join(out, "scf_status.dat")))
        self.assertEqual(self._status(out, "status.txt")[0]["converged"], "true")

    def test_disabled(self):
        for solver in ("UHFk", "UHFr"):
            with self.subTest(solver=solver):
                out = self._out(solver)
                inp = _input(solver, out)
                inp["file"]["output"]["scf_status"] = ""
                self._run(inp)
                self.assertFalse(os.path.exists(os.path.join(out, "scf_status.dat")))
                self.assertTrue(os.path.exists(os.path.join(out, "energy.dat")))


class TestEdgeCases(_Base):
    """A non-finite residual, a negative ``IterationMax``, a misspelled or
    non-string ``scf_status`` and the warnings of a zero-step run."""

    def _inject(self, cls, value, from_step):
        """Make ``cls._calc_phys`` report ``value`` as the residual from the
        ``from_step``-th call (1-based) on; returns the restore callable."""
        orig = cls._calc_phys
        calls = []

        def patched(this, *args, **kw):
            result = orig(this, *args, **kw)
            calls.append(1)
            if len(calls) >= from_step:
                this.physics["Rest"] = value
            return result

        cls._calc_phys = patched
        return lambda: setattr(cls, "_calc_phys", orig)

    def test_non_finite_residual(self):
        from hwave.solver import uhfk, uhfr
        for solver, cls, value in (("UHFk", uhfk.UHFk, float("nan")),
                                   ("UHFr", uhfr.UHFr, float("nan")),
                                   ("UHFk", uhfk.UHFk, float("inf"))):
            with self.subTest(solver=solver, value=value):
                out = self._out(solver + repr(value))
                restore = self._inject(cls, value, from_step=3)
                try:
                    self._run(_input(solver, out, iteration_max=5, random_start=True))
                finally:
                    restore()
                t, _ = self._status(out)
                self.assertEqual(t["iterations"], "5")
                self.assertEqual(t["residual"], "nan")
                self.assertEqual(t["converged"], "false")
                self.assertEqual(t["note"], "residual not finite after step 5")
                # the other results are written as after any capped run
                self.assertTrue(os.path.exists(os.path.join(out, "energy.dat")))

    def test_negative_iteration_max(self):
        """Reachable only with relaxed parameter checks."""
        for solver in ("UHFk", "UHFr"):
            with self.subTest(solver=solver):
                out = self._out(solver)
                inp = _input(solver, out, iteration_max=-3)
                inp["mode"]["param"]["trustme_interaction_range"] = True
                with self.assertLogs("qlms", level="WARNING") as logs:
                    self._run(inp)
                msgs = [r.getMessage() for r in logs.records
                        if "no SCF step was performed" in r.getMessage()]
                self.assertEqual(len(msgs), 1, logs.output)
                self.assertIn("(IterationMax = -3)", msgs[0])
                self.assertEqual(sorted(os.listdir(out)), ["scf_status.dat"])
                t, _ = self._status(out)
                self.assertEqual(t["iteration_max"], "0")
                self.assertEqual(t["iterations"], "0")
                self.assertEqual(t["residual"], "nan")
                self.assertEqual(t["note"], "IterationMax -3 treated as 0")

    def test_key_in_any_case(self):
        out = self._out("k")
        inp = _input("UHFk", out)
        inp["file"]["output"]["SCF_Status"] = "other.dat"
        self._run(inp)
        self.assertEqual(self._status(out, "other.dat")[0]["converged"], "true")
        self.assertFalse(os.path.exists(os.path.join(out, "scf_status.dat")))

    @solver_checks_only()
    def test_non_string_value_refused_before_solve(self):
        from hwave.solver.base import scf_status_file_name
        for solver in ("UHFk", "UHFr"):
            for value in (False, 0, None):
                with self.subTest(solver=solver, value=value):
                    out = self._out(solver + repr(value))
                    inp = _input(solver, out, print_check="check.dat")
                    inp["file"]["output"]["scf_status"] = value
                    with self.assertRaisesRegex(ValueError, "scf_status"):
                        self._run(inp)
                    # solve creates the print_check file first: it never ran
                    self.assertEqual(os.listdir(out), [])
        with self.assertRaises(ValueError):
            scf_status_file_name({"scf_status": 1})
        self.assertEqual(scf_status_file_name({}), "scf_status.dat")
        self.assertEqual(scf_status_file_name({"scf_status": ""}), "")

    def test_zero_steps_single_warning(self):
        """After zero steps the one zero-step WARNING is the only warning
        (UHFr no longer adds "calculation is failed: rest=1.0")."""
        for solver in ("UHFk", "UHFr"):
            with self.subTest(solver=solver):
                out = self._out(solver)
                inp = _input(solver, out, iteration_max=0)
                # the committed UHFr case starts from a file and does not
                # read RndSeed, which qlms.run reports as an unused key
                del inp["mode"]["param"]["RndSeed"]
                with self.assertLogs("qlms", level="INFO") as logs:
                    self._run(inp)
                warnings = [r for r in logs.records if r.levelno >= logging.WARNING]
                self.assertEqual(len(warnings), 1, logs.output)
                self.assertIn(_ZERO_WARNING, warnings[0].getMessage())
                # nor a "calculation failed: rest=1.0" message at any level
                # (UHFk logged one at INFO, UHFr at WARNING)
                self.assertFalse([r for r in logs.records
                                  if "calculation" in r.getMessage()
                                  and "failed" in r.getMessage()], logs.output)

    def _clash(self, solver, output=None, log=None, drop=()):
        """``qlms.run`` with ``output``/``log`` overrides must refuse the
        status name before the SCF starts (no file is written at all)."""
        out = self._out("{}{}".format(solver, len(os.listdir(self.d))))
        inp = _input(solver, out)
        inp["file"]["output"].update(output or {})
        inp["log"].update(log or {})
        for key in drop:
            del inp["file"]["output"][key]
        with self.assertRaisesRegex(ValueError, "is the same file as") as cm:
            self._run(inp)
        self.assertIn("scf_status", str(cm.exception))
        if isinstance(cm.exception, InputError):
            self.assertFalse(os.path.exists(out))
        with solver_checks_only(), \
                self.assertRaisesRegex(ValueError, "scf_status .* is the same file as"):
            self._run(inp)
        self.assertEqual(os.listdir(out), [])

    def test_name_clash_refused_before_solve(self):
        """A status name that is the same file as another output of the run
        is refused before the SCF starts; files are compared as written."""
        for solver in ("UHFk", "UHFr"):
            with self.subTest(solver=solver):
                self._clash(solver, {"scf_status": "energy.dat"})
                self._clash(solver, {"scf_status": "check.dat"},
                            {"print_check": "check.dat"})
                # the same file under another spelling
                self._clash(solver, {"scf_status": "./check.dat"},
                            {"print_check": "check.dat"})
                self._clash(solver, {"scf_status": "sub/../energy.dat"})
        # UHFr writes green as given
        self._clash("UHFr", {"scf_status": "green.dat"})

    def test_name_clash_case_only(self):
        """Names that differ only in case are refused on every platform: on
        a case-insensitive file system (macOS, Windows) they are one file."""
        for solver in ("UHFk", "UHFr"):
            with self.subTest(solver=solver):
                self._clash(solver, {"scf_status": "Energy.dat"})
                self._clash(solver, {"scf_status": "CHECK.dat"},
                            {"print_check": "check.dat"})
        self._clash("UHFk", {"scf_status": "HAM_transfer.dat",
                             "export_hamiltonian": "ham_"})
        self._clash("UHFr", {"scf_status": "SZ-FREE_eigen.dat.NPZ"})

    def test_name_clash_implicit_suffix_and_default(self):
        """UHFk writes green, eigen and rpa with numpy.savez, which appends
        .npz; green is written as "green" when the key is absent."""
        self._clash("UHFk", {"scf_status": "green.dat.npz"})
        self._clash("UHFk", {"scf_status": "eigen.dat.npz"})
        self._clash("UHFk", {"scf_status": "green.npz"}, drop=("green",))
        self._clash("UHFk", {"scf_status": "green.npz", "green": "green"})
        self._clash("UHFk", {"scf_status": "tm.npz", "rpa": "tm"})
        self._clash("UHFk", {"scf_status": "ham_Transfer.dat",
                             "export_hamiltonian": "ham_"})
        # the name as configured is not what is written, so no clash
        out = self._out("k_ok")
        inp = _input("UHFk", out)
        inp["file"]["output"]["scf_status"] = "green.dat"
        self.assertEqual(qlms.run(input_dict=copy.deepcopy(inp)), {})
        self.assertIn("green.dat.npz", os.listdir(out))
        self.assertEqual(read_status(os.path.join(out, "green.dat"))[0]["solver"], "UHFk")

    def test_name_clash_uhfr_generated_names(self):
        """UHFr prefixes eigen and fij files with the block name."""
        # tests/uhfr/coulombintra leaves 2Sz unset: one "sz-free" block
        self._clash("UHFr", {"scf_status": "sz-free_eigen.dat.npz"})
        self._clash("UHFr", {"scf_status": "sz-free_fij.dat", "fij": "fij.dat"})
        self._clash("UHFr", {"scf_status": "init.dat", "initial": "init.dat"})

    def test_name_clash_direct_api(self):
        """save_results refuses the clash itself, before writing anything,
        for a program that drives the solver without qlms.run."""
        from hwave.qlmsio.read_input_k import QLMSkInput
        from hwave.solver.base import ParamDict
        from hwave.solver.uhfk import UHFk
        out = self._out("direct")
        os.makedirs(out)
        inp = _input("UHFk", out)
        info_mode = dict(inp["mode"])
        info_mode["param"] = ParamDict(info_mode["param"])
        read_io = QLMSkInput(inp["file"]["input"])
        green_info = read_io.get_param("green")
        sol = UHFk(read_io.get_param("ham"), dict(inp["log"], print_step=1), info_mode)
        sol.solve(green_info, out)
        output = dict(inp["file"]["output"], scf_status="green.dat.npz")
        with self.assertRaisesRegex(ValueError, "is the same file as"):
            sol.save_results(output, green_info)
        self.assertEqual(os.listdir(out), [])

    def test_run_still_returns_empty_dict(self):
        for solver in ("UHFk", "UHFr"):
            with self.subTest(solver=solver):
                out = self._out(solver + "_ret")
                self.assertEqual(qlms.run(input_dict=copy.deepcopy(_input(solver, out))), {})
                self.assertIn("scf_status.dat", os.listdir(out))

    @solver_checks_only()
    def test_unusable_eps_refused(self):
        """EPS must give a finite threshold 10^(-EPS) > 0: NaN and infinite
        values and a large EPS that underflows are refused before the SCF
        loop (even with relaxed parameter checks)."""
        for solver in ("UHFk", "UHFr"):
            for value in (float("nan"), float("inf"), 400, -400):
                with self.subTest(solver=solver, EPS=value):
                    out = self._out("{}eps{}".format(solver, value))
                    inp = _input(solver, out)
                    inp["mode"]["param"]["EPS"] = value
                    inp["mode"]["param"]["trustme_interaction_range"] = True
                    with self.assertLogs("qlms", level="ERROR") as logs, \
                            self.assertRaises(SystemExit):
                        self._run(inp)
                    self.assertIn("EPS", "\n".join(logs.output))
                    self.assertEqual(os.listdir(out), [])


class TestInvariants(_Base):
    """``test_invariants`` re-reads every status file of a set of runs (a
    converged and a capped run of each solver, and the zero-step runs) and
    checks the invariants of format version 1 on each. The runs are made
    here, so the test does not depend on the order in which the others
    run."""

    def test_invariants(self):
        files = []
        for solver in ("UHFk", "UHFr"):
            for name, kw in (("conv", {}),
                             ("cap", {"iteration_max": 5, "random_start": True}),
                             ("zero", {"iteration_max": 0})):
                out = self._out(solver + name)
                self._run(_input(solver, out, **kw))
                files.append(os.path.join(out, "scf_status.dat"))
        for path in files:
            with self.subTest(path=os.path.basename(os.path.dirname(path))):
                table, raw = read_status(path)
                self.assertEqual(tuple(table), KEYS)
                check_invariants(self, table)


class TestSharedWriter(_Base):
    """``write_scf_status`` / ``check_scf_status_path`` of the solver base."""

    def _write(self, **kw):
        from hwave.solver.base import write_scf_status
        args = dict(solver_name="X", converged=True, residual=1e-9, eps=1e-6,
                    iterations=5, iteration_max=10, residual_definition="def:x")
        args.update(kw)
        info = {"path_to_output": self.d}
        n = write_scf_status(info, **args)
        return n, read_status(os.path.join(self.d, "scf_status.dat"))

    def test_nine_line_format(self):
        n, (t, raw) = self._write()
        self.assertEqual(n, 5)
        self.assertEqual(raw, "format_version = 1\nsolver = X\nconverged = true\n"
                              "residual = 1e-09\neps = 1e-06\niterations = 5\n"
                              "iteration_max = 10\nresidual_definition = def:x\n"
                              "note = \n")

    def test_notes(self):
        _, (t, _) = self._write(iterations=0, converged=False,
                                residual=float("nan"))
        self.assertEqual(t["note"], "no SCF step performed")
        _, (t, _) = self._write(iteration_max=-3, iterations=0, converged=False,
                                residual=float("nan"))
        self.assertEqual(t["note"], "IterationMax -3 treated as 0")
        self.assertEqual(t["iteration_max"], "0")
        _, (t, _) = self._write(residual=float("inf"))
        self.assertEqual(t["note"], "residual not finite after step 5")
        self.assertEqual(t["residual"], "nan")
        self.assertEqual(t["converged"], "false")
        # negative iteration_max wins over a non-zero step count
        _, (t, _) = self._write(iteration_max=-1, iterations=3)
        self.assertEqual(t["note"], "IterationMax -1 treated as 0")
        # zero steps wins over a non-finite residual
        _, (t, _) = self._write(iterations=0, converged=True,
                                residual=float("inf"))
        self.assertEqual(t["note"], "no SCF step performed")
        self.assertEqual(t["residual"], "inf")  # only the note changes
        self.assertEqual(t["converged"], "false")

    def test_disabled(self):
        from hwave.solver.base import write_scf_status
        info = {"path_to_output": self.d, "scf_status": ""}
        n = write_scf_status(info, solver_name="X", converged=True, residual=0.0,
                             eps=1e-6, iterations=2, iteration_max=3,
                             residual_definition="d")
        self.assertEqual(n, 2)
        self.assertEqual(os.listdir(self.d), [])

    def test_path_check(self):
        from hwave.solver.base import check_scf_status_path
        info = {"path_to_output": self.d}
        check_scf_status_path(info, [("energy", os.path.join(self.d, "e.dat"))])
        with self.assertRaisesRegex(ValueError,
                                    "is the same file as the output of energy"):
            check_scf_status_path(info, [("energy",
                                          os.path.join(self.d, "SCF_STATUS.dat"))])
        with self.assertRaisesRegex(ValueError,
                                    "is the same file as the output of "
                                    r"\[log\] print_check"):
            check_scf_status_path(info, [], print_check="scf_status.dat")
        with self.assertRaises(ValueError):
            check_scf_status_path({"path_to_output": self.d, "scf_status": 3}, [])
        check_scf_status_path({"path_to_output": self.d, "scf_status": ""},
                              [("e", os.path.join(self.d, "scf_status.dat"))])

    def test_bytes_equal_uhfk_run(self):
        from hwave.solver.base import write_scf_status
        out = self._out("uhfk")
        self._run(_input("UHFk", out))
        t, raw = self._status(out)
        other = self._out("shared")
        os.makedirs(other)
        write_scf_status({"path_to_output": other}, solver_name=t["solver"],
                         converged=t["converged"] == "true",
                         residual=float(t["residual"]), eps=float(t["eps"]),
                         iterations=int(t["iterations"]),
                         iteration_max=int(t["iteration_max"]),
                         residual_definition=t["residual_definition"])
        with open(os.path.join(other, "scf_status.dat"), "rb") as f:
            self.assertEqual(f.read().decode(), raw)


if __name__ == "__main__":
    unittest.main()
