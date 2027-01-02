"""An ``[eliashberg] solver_mode`` outside "iteration", "eigenvalue" and "both"
is refused before anything is read, computed or written. The static on-site
solver used to skip every solve and end with exit status 0, leaving the files
of an earlier run in place as if they were the result; the dynamic one ran the
eigenvalue solver instead."""

import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import hwave.sc as sc
from hwave.solver.eliashberg import dynamic, input_keys
from hwave.solver.eliashberg import io as sc_io
from hwave.solver.eliashberg import static as sc_static
from tests.test_sc_spin_orbital import _quiet

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_SAMPLE = os.path.join(_ROOT, "docs", "tutorial", "Hubbard", "SC")
_BAD = ("bogus", "Eigenvalue", "BOTH", "", 1, True, None, ["both"])
_MESSAGE = r"\[eliashberg\] solver_mode"

_TOML = """[mode]
mode = "RPA"
[mode.param]
T = 0.5
CellShape = [6, 5, 1]
SubShape = [1, 1, 1]
Nmat = 64
filling = 0.5
[file.input]
path_to_input = "{sample}"
[file.input.interaction]
path_to_input = "{sample}"
Geometry = "geom.dat"
Transfer = "transfer.dat"
CoulombIntra = "coulombintra.dat"
[file.output]
path_to_output = "{out}"
[eliashberg]
chi0q_mode = "calc"
num_eigenvalues = 2
solver_mode = "{solver_mode}"
"""


def _config(solver_mode, frequency="static", so=False, **eli):
    """An input whose files do not exist: reading one is another error."""
    files = {"path_to_input": "missing", "Geometry": "missing.dat",
             "Transfer": "missing.dat"}
    return {"mode": {"mode": "FLEX", "enable_spin_orbital": so,
                     "param": {"T": 1.0, "CellShape": [2, 2, 1], "SubShape": [1, 1, 1],
                               "Nmat": 16, "filling": 0.5}},
            "file": {"input": {"path_to_input": "missing", "interaction": files},
                     "output": {"path_to_output": "missing"}},
            "eliashberg": dict({
                "solver_mode": solver_mode, "frequency": frequency,
                "chi0q_mode": "calc" if frequency == "static" else "flex"}, **eli)}


class TestSolverMode(unittest.TestCase):
    def test_reader(self):
        read = input_keys.read_solver_mode
        for table, want in ((None, sc.DEFAULT_SOLVER_MODE), ({}, sc.DEFAULT_SOLVER_MODE),
                            ({"solver_mode": "iteration"}, "iteration"),
                            ({"Solver_Mode": "both"}, "both"),
                            ({"solver_mode": "eigenvalue"}, "eigenvalue")):
            with self.subTest(table=table):
                self.assertEqual(read(table), want)
        for value in _BAD:
            with self.subTest(value=value), self.assertRaises(ValueError) as cm:
                read({"solver_mode": value})
            for text in (repr(value), '"iteration"', '"eigenvalue"', '"both"'):
                self.assertIn(text, str(cm.exception))

    def test_entries_refuse_before_reading(self):
        for so in (False, True):
            for call, frequency in ((sc.calc_eliashberg, "static"),
                                    (sc.calc_eliashberg, "dynamic"),
                                    (dynamic.solve_dynamic, "dynamic")):
                for value in (v for v in _BAD if v is not None):    # None: not given
                    with self.subTest(so=so, entry=call.__name__, frequency=frequency,
                                      value=value), _quiet(), \
                            self.assertRaisesRegex(ValueError, _MESSAGE):
                        call(_config(value, frequency, so))

    def test_bond_entries_refuse_before_reading(self):
        # the dynamic bond path accepts the three names in any case
        for frequency in ("static", "dynamic"):
            for value in ("bogus", "", 1):
                with self.subTest(frequency=frequency, value=value), _quiet(), \
                        self.assertRaisesRegex(ValueError, _MESSAGE):
                    sc.calc_eliashberg(_config(value, frequency, bond_channels=True))

    def test_leading_eigenproblem(self):
        with self.assertRaisesRegex(ValueError, _MESSAGE):
            dynamic.run_leading_eigenproblem(
                None, (1, 1, 1, 1, 1, 2), {"solver_mode": "bogus"}, "singlet",
                phi0=None, seed_vec=None, use_ir=False, axF=None, nmat=2)


class TestCommand(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = tmp.name
        self.out = os.path.join(self.tmp, "out")

    def _toml(self, solver_mode):
        path = os.path.join(self.tmp, "input.toml")
        with open(path, "w") as fh:
            fh.write(_TOML.format(sample=_SAMPLE, out=self.out, solver_mode=solver_mode))
        return path

    def _hwave_sc(self, solver_mode):
        env = dict(os.environ, PYTHONPATH=os.path.join(_ROOT, "src"))
        return subprocess.run(
            [sys.executable, "-c", "from hwave.sc import main; main()",
             self._toml(solver_mode)],
            cwd=self.tmp, env=env, capture_output=True, text=True, timeout=600)

    def _contents(self):
        found = {}
        for name in sorted(os.listdir(self.out)):
            path = os.path.join(self.out, name)
            with open(path, "rb") as fh:
                found[name] = (fh.read(), os.stat(path).st_mtime_ns)
        return found

    def test_new_output_directory(self):
        run = self._hwave_sc("bogus")
        self.assertNotEqual(run.returncode, 0)
        self.assertRegex(run.stderr, _MESSAGE)
        self.assertFalse(os.path.exists(self.out))

    def test_existing_outputs(self):
        run = self._hwave_sc("eigenvalue")
        self.assertEqual(run.returncode, 0, run.stderr)
        before = self._contents()
        self.assertEqual(sorted(before), ["eigenvalue.dat", "gap.dat"])
        run = self._hwave_sc("bogus")
        self.assertNotEqual(run.returncode, 0)
        self.assertRegex(run.stderr, _MESSAGE)
        self.assertEqual(self._contents(), before)

    def test_no_stage_runs(self):
        with mock.patch.object(sc_io, "_read_interaction_files") as read, \
                mock.patch.object(sc_static, "_read_model") as model, \
                mock.patch.object(sc_static, "_write_results") as write, \
                mock.patch("sys.argv", ["hwave_sc", "-q", self._toml("bogus")]), \
                self.assertLogs(sc_static.logger, "ERROR") as log, \
                self.assertRaises(SystemExit) as cm:
            sc.main()
        self.assertEqual(cm.exception.code, 1)
        self.assertRegex(log.output[0], _MESSAGE)
        for stage in (read, model, write):
            stage.assert_not_called()

    def test_no_result_is_not_a_success(self):
        """No value at all is a failure of the command, whatever led to it."""
        with mock.patch.object(sc_static, "calc_eliashberg", return_value=None), \
                mock.patch("sys.argv", ["hwave_sc", "-q", self._toml("both")]), \
                self.assertLogs(sc_static.logger, "ERROR"), \
                self.assertRaises(SystemExit) as cm:
            sc.main()
        self.assertEqual(cm.exception.code, 1)


if __name__ == "__main__":
    unittest.main()
