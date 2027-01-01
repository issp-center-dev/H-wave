"""``hwave`` refuses a misspelled or misplaced key of ``[mode]`` /
``[mode.param]`` before the run, and reports the keys the run did not read
(GitHub issues #236 and #376)."""
import copy
import logging
import pathlib
import shutil
import tempfile
import unittest

from hwave.input_spec import InputError
from hwave.solver.base import ParamDict


class TestParamDict(unittest.TestCase):

    def test_reads_are_recorded_case_insensitively(self):
        p = ParamDict({"CellShape": [2, 2, 1], "T": 1.0, "Mix": 0.5})
        _ = p["cellshape"]
        _ = p.get("t")
        _ = "MIX" in p
        _ = "absent" in p
        self.assertEqual(p.accessed, {"cellshape", "t", "mix", "absent"})

    def test_iteration_is_not_a_read(self):
        p = ParamDict({"A": 1, "B": 2})
        self.assertEqual(sorted(k for k, _ in p.items()), ["A", "B"])
        self.assertEqual(sorted(p.values()), [1, 2])
        self.assertEqual(sorted(p), ["A", "B"])
        self.assertEqual(p.accessed, set())

    def test_views_follow_later_changes(self):
        p = ParamDict({"A": 1})
        items, values = p.items(), p.values()
        p["B"] = 2
        self.assertEqual(sorted(items), [("A", 1), ("B", 2)])
        self.assertEqual(sorted(values), [1, 2])
        self.assertIn(("a", 1), items)
        self.assertNotIn(("A", 2), items)
        self.assertEqual(len(items), 2)
        self.assertEqual(p.accessed, set())

    def test_copy_method_shares_the_record(self):
        p = ParamDict({"A": 1})
        q = p.copy()
        self.assertIsInstance(q, ParamDict)
        _ = q["a"]
        self.assertEqual(p.accessed, {"a"})

    def test_a_copy_shares_the_record_and_is_not_a_read(self):
        p = ParamDict({"A": 1, "B": 2})
        q = ParamDict(p)
        self.assertEqual(p.accessed, set())
        _ = q["b"]
        self.assertEqual(p.accessed, {"b"})
        self.assertEqual(q["A"], 1)


def _tiny_flex_input(d, extra_mode=None, extra_param=None):
    d = pathlib.Path(d)
    (d / "geom.dat").write_text("1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n1\n0.0 0.0 0.0\n")
    (d / "transfer.dat").write_text(
        "transfer\n1\n4\n 1 1 1 1\n"
        "  1  0  0  1  1  -1.0  0.0\n -1  0  0  1  1  -1.0  0.0\n"
        "  0  1  0  1  1  -1.0  0.0\n  0 -1  0  1  1  -1.0  0.0\n")
    (d / "coulombintra.dat").write_text("coulombintra\n1\n1\n 1\n0 0 0 1 1 4.0 0.0\n")
    param = {"T": 4.0, "CellShape": [2, 2, 1], "SubShape": [1, 1, 1], "Nmat": 16,
             "filling": 0.5, "IterationMax": 2, "Mix": 0.5, "EPS": 6}
    param.update(extra_param or {})
    mode = {"mode": "FLEX", "calc_scheme": "reduced", "param": param}
    mode.update(extra_mode or {})
    return {
        "log": {"print_level": 0},
        "mode": mode,
        "file": {"input": {"path_to_input": "",
                           "interaction": {"path_to_input": str(d),
                                           "Geometry": "geom.dat",
                                           "Transfer": "transfer.dat",
                                           "CoulombIntra": "coulombintra.dat"}},
                 "output": {"path_to_output": str(d / "output")}},
    }


def _with_mode(inp, mode, **param):
    inp = copy.deepcopy(inp)
    inp["mode"]["mode"] = mode
    inp["mode"].pop("calc_scheme", None)
    inp["mode"]["param"].update(param)
    return inp


class TestRunReports(unittest.TestCase):
    """End to end through ``hwave.qlms.run``."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _run(self, inp):
        import hwave.qlms as qlms
        return qlms.run(input_dict=copy.deepcopy(inp))

    def _refused(self, inp, *words):
        """Refused with these words, and nothing is written."""
        with self.assertRaises(InputError) as cm:
            self._run(inp)
        for word in words:
            self.assertIn(word, str(cm.exception))
        self.assertFalse((pathlib.Path(self.tmp) / "output").exists())

    def test_misspelled_key_stops_the_run(self):
        self._refused(_tiny_flex_input(self.tmp, extra_param={"Tempreature": 0.1}),
                      "[mode.param]", "'Tempreature'")
        base = _tiny_flex_input(self.tmp)
        for mode in ("RPA", "UHFk", "UHFr"):
            with self.subTest(mode=mode):
                inp = _with_mode(base, mode, CellShap=[2, 2, 1])
                if mode == "UHFr":
                    inp["file"]["input"]["interaction"] = {}
                self._refused(inp, "'CellShap'", "'CellShape'")

    def test_clean_input_reports_nothing(self):
        inp = _tiny_flex_input(self.tmp)
        logger = logging.getLogger("qlms")
        with self.assertLogs(logger, level=logging.WARNING) as logs:
            logger.warning("sentinel")         # assertLogs needs one record
            self._run(inp)
        self.assertFalse([m for m in logs.output if "not read by" in m], logs.output)

    def _warnings(self, inp, words):
        logger = logging.getLogger("qlms")
        with self.assertLogs(logger, level=logging.WARNING) as logs:
            logger.warning("sentinel")         # assertLogs needs one record
            self._run(inp)
        return [m for m in logs.output if any(w in m for w in words)]

    def test_key_of_another_solver(self):
        """Warned about once, at the start."""
        base = _tiny_flex_input(self.tmp)
        cases = {
            "RPA": _with_mode(base, "RPA"),
            # UHFk checks the interaction range against the cell
            "UHFk": _with_mode(base, "UHFk", Ncond=16, CellShape=[4, 4, 1]),
        }
        for mode, inp in cases.items():
            # keep only the keys this solver reads (RPA is not iterative;
            # UHFk has no Matsubara axis and takes Ncond)
            drop = {"RPA": ("IterationMax", "Mix", "EPS"),
                    "UHFk": ("Nmat", "filling")}[mode]
            for key in drop:
                inp["mode"]["param"].pop(key)
            with self.subTest(mode=mode, clean=True):
                self.assertEqual(self._warnings(inp, drop), [])
            with self.subTest(mode=mode, clean=False):
                key = "RndSeed" if mode == "RPA" else "Nmat"
                inp["mode"]["param"][key] = 16
                hits = self._warnings(inp, (key,))
                self.assertEqual(len(hits), 1, hits)
                self.assertIn("[mode.param]", hits[0])
                self.assertNotIn("not read by", hits[0])

    def test_uhfr_reports_the_unread_key(self):
        import os
        import tomli
        here = os.path.dirname(os.path.abspath(__file__))
        work = os.path.join(self.tmp, "uhfr")
        shutil.copytree(os.path.join(here, "uhfr", "coulombintra"), work)
        with open(os.path.join(work, "input.toml"), "rb") as f:
            inp = tomli.load(f)
        inp["log"]["print_level"] = 0
        cwd = os.getcwd()
        os.chdir(work)
        try:
            hits = self._warnings(inp, ("not read by",))
        finally:
            os.chdir(cwd)
        self.assertEqual(len(hits), 1, hits)
        # RndSeed is not read when the initial Green function is loaded
        self.assertIn("RndSeed", hits[0])

    def test_misplaced_calc_scheme_stops_the_run(self):
        self._refused(_tiny_flex_input(self.tmp, extra_param={"calc_scheme": "general"}),
                      "[mode.param]", "calc_scheme", "[mode]")

    def test_mode_keys_in_another_case(self):
        """``Calc_Scheme`` and ``iterationmax`` are read."""
        inp = _tiny_flex_input(self.tmp)
        inp["mode"]["Calc_Scheme"] = inp["mode"].pop("calc_scheme")
        inp["mode"]["param"]["iterationmax"] = inp["mode"]["param"].pop("IterationMax")
        self.assertEqual(self._warnings(inp, ("not read by", "Scheme", "iterationmax")), [])

    def test_the_caller_input_is_not_modified(self):
        inp = _tiny_flex_input(self.tmp)
        import hwave.qlms as qlms
        qlms.run(input_dict=inp)
        self.assertIs(type(inp["mode"]["param"]), dict)


if __name__ == "__main__":
    unittest.main()
