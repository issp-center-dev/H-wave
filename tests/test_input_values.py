"""``hwave.input_values.check_settings``: the values of an input of ``hwave``
and ``hwave_sc`` (GitHub issue #376). ``tests/test_input_spec_values.py`` compares the bounds
and the words of every key with the solvers."""
import copy
import glob
import logging
import math
import os
import pathlib
import tempfile
import unittest

import numpy as np
import tomli

from hwave import input_spec, input_values, qlms
from hwave.input_values import check_settings

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

_K_FILES = {"Geometry": "geom.dat", "Transfer": "transfer.dat", "CoulombIntra": "u.dat"}
_PARAM = {"UHFr": {"Nsite": 8, "Ncond": 8},
          "UHFk": {"CellShape": [4, 4, 1], "Ncond": 16},
          "RPA": {"CellShape": [4, 4, 1], "T": 0.5, "filling": 0.5},
          "FLEX": {"CellShape": [4, 4, 1], "T": 0.5, "filling": 0.5}}
_SOLVERS = tuple(_PARAM)


def _input(solver, param=None, mode=None, **tables):
    """A complete input; None in ``param`` leaves a key out."""
    values = dict(_PARAM[solver], **(param or {}))
    return {"mode": dict(mode or {}, mode=solver,
                         param={k: v for k, v in values.items() if v is not None}),
            "file": {"input": dict({"interaction": (
                {"Trans": "trans.def"} if solver == "UHFr" else dict(_K_FILES))},
                **tables.get("input", {})),
                "output": tables.get("output", {})},
            "log": tables.get("log", {})}


def _found(solver, *args, level="error", **kwargs):
    findings = check_settings(_input(solver, *args, **kwargs), "hwave")[1]
    return [(f.code, f.key) for f in findings if f.level == level]


def _message(solver, *args, **kwargs):
    (finding,) = check_settings(_input(solver, *args, **kwargs), "hwave")[1]
    return finding.message


class TestValues(unittest.TestCase):

    def check(self, cases):
        for solver, param, expected in cases:
            with self.subTest(solver=solver, param=param):
                self.assertEqual(_found(solver, param), expected)

    def test_complete_inputs_pass_unchanged(self):
        for solver in _SOLVERS:
            given = _input(solver)
            before = copy.deepcopy(given)
            self.assertEqual(check_settings(given, "hwave"), (before, []))
            self.assertEqual(given, before)

    def test_every_input_of_the_repository_passes(self):
        count = {"hwave": 0, "hwave_sc": 0}
        for directory in ("docs", "samples", "sample", "tests", "examples"):
            for path in glob.glob(os.path.join(ROOT, directory, "**", "*.toml"), recursive=True):
                with open(path, "rb") as f:
                    tables = tomli.load(f)
                for program, wanted in (("hwave", "mode" in tables.get("mode", {})),
                                        ("hwave_sc", "eliashberg" in tables)):
                    if not wanted:
                        continue
                    count[program] += 1
                    with self.subTest(path=path, program=program):
                        findings = check_settings(tables, program)[1]
                        self.assertEqual([f for f in findings if f.level == "error"], [])
        self.assertGreater(count["hwave"], 30)
        self.assertGreater(count["hwave_sc"], 3)

    def test_wrong_types(self):
        wrong = "wrong-type"
        self.check([
            ("UHFr", {"T": "0.1"}, [(wrong, "T")]),
            ("UHFr", {"Nsite": "8"}, [(wrong, "Nsite")]),
            ("UHFk", {"IterationMax": "100"}, [(wrong, "IterationMax")]),
            ("UHFk", {"EPS": "6"}, [(wrong, "EPS")]),
            ("UHFk", {"Mix": "0.5"}, [(wrong, "Mix")]),
            ("UHFk", {"Mix": True}, [(wrong, "Mix")]),
            ("FLEX", {"IterationMax": 1.5}, [(wrong, "IterationMax")]),
            ("RPA", {"T": [0.5]}, [(wrong, "T")]),
            ("RPA", {"CellShape": []}, [(wrong, "CellShape")]),
            ("RPA", {"CellShape": [4, "4", 1]}, [(wrong, "CellShape")]),
            ("RPA", {"T": {"value": 1}}, [(wrong, "T")]),
            ("RPA", {"T": math.nan}, [("not-finite", "T")]),
            ("RPA", {"Nmat": math.inf}, [("not-finite", "Nmat")]),
            ("RPA", {"CellShape": [4, math.nan, 1]}, [("not-finite", "CellShape")])])

    def test_messages(self):
        for args, text in (
                (("RPA", {"T": "0.5"}),
                 "[mode.param] T must be a number, got '0.5'. Remove the quotes."),
                (("RPA", {"T": "low"}), "[mode.param] T must be a number, got 'low'."),
                (("RPA", {"T": 0}), "[mode.param] T must be > 0, got 0."),
                (("FLEX", {"Mix": 2}), "[mode.param] Mix must be >= 0.0 and <= 1.0, got 2."),
                (("RPA", {"CellShape": "4"}), "[mode.param] CellShape must be an integer or "
                 "a list of integers, got '4'. Remove the quotes."),
                (("RPA", {"gpu": "maybe"}),
                 "[mode.param] gpu must be a boolean (true or false), got 'maybe'."),
                (("UHFr", {"strict_hermite": "false"}), "[mode.param] strict_hermite must be a "
                 "boolean (true or false), got 'false'. Remove the quotes."),
                (("FLEX", None, {"calc_type": "ring+ladder"}), "[mode] calc_type must be 'ring', "
                 "got 'ring+ladder'. 'ring+ladder' exists in RPA only."),
                (("RPA", None, {"calc_type": "Ring"}), "[mode] calc_type must be one of 'ring', "
                 "'ring+ladder', got 'Ring'. Write it as 'ring'."),
                (("RPA", None, {"calc_scheme": "full"}), "[mode] calc_scheme must be one of "
                 "'auto', 'general', 'reduced' (in any case), got 'full'.")):
            with self.subTest(args=args):
                self.assertEqual(_message(*args), text)

    def test_words_that_the_solver_strips(self):
        for key, value in (("so_bond_layout", " Dense "), ("flex_second_order", " local "),
                           ("longitudinal_bond_store", " auto ")):
            self.check([("FLEX", {key: value}, [])])
        # a run that reads the key
        param = {"flex_hartree_fock": True, "longitudinal_bond_channels": True,
                 "SubShape": [1, 1, 1], "so_bond_layout": " Dense "}
        mode = {"enable_spin_orbital": True, "calc_scheme": "general"}
        tables, findings = check_settings(_input("FLEX", param, mode), "hwave")
        self.assertEqual(findings, [])
        from hwave.solver.flex import FLEX
        self.assertEqual(FLEX._parse_flex_keys(tables["mode"])["so_bond_layout"], "dense")

    def test_values_of_earlier_versions(self):
        from hwave.solver.flex import FLEX
        from hwave.solver.rpa import SQUASHED_REMOVED
        self.assertEqual(_message("RPA", mode={"calc_scheme": "Squashed"}),
                         "[mode] " + SQUASHED_REMOVED)
        self.assertEqual(_message("FLEX", {"flex_second_order": "takimoto"}),
                         "[mode.param] " + FLEX._RETIRED_SECOND_ORDER_MESSAGE)

    def test_values_the_run_does_not_use(self):
        self.check([("FLEX", {"ir_tol": 2.0}, [("out-of-range", "ir_tol")]),
                    ("RPA", {"longitudinal_bond_max_shells": "3"},
                     [("wrong-type", "longitudinal_bond_max_shells")])])

    def test_booleans(self):
        words = [True, False, 1, 0, "true", " ON ", "off", "No"]
        for solver, key, good, bad in (
                ("RPA", "gpu", words, ["maybe", "", 2, 1.0, []]),
                ("FLEX", "write_densified", [True, 1, "yes"], ["maybe", 2]),
                ("UHFk", "trustme_interaction_range", [True, False, 0, 1], ["false", "on", 2]),
                ("UHFr", "strict_hermite", [True, False, 0, 1], ["false", 2]),
                ("RPA", "longitudinal_bond_channels", [True, False], [1, "true"])):
            for values, expected in ((good, []), (bad, [("wrong-type", key)])):
                for value in values:
                    with self.subTest(key=key, value=value):
                        tables, findings = check_settings(_input(solver, {key: value}), "hwave")
                        self.assertEqual([(f.code, f.key) for f in findings], expected)
                        self.assertEqual(tables["mode"]["param"][key], value)
                        self.assertIs(type(tables["mode"]["param"][key]), type(value))

        for solver, good, bad in (("UHFk", ["ON", 0, 0.0, 1.0], [" ON ", 0.5]),
                                  ("UHFr", [True, False, 1], ["ON", 2])):
            for values, expected in ((good, []), (bad, [("wrong-type", "flag_fock")])):
                for value in values:
                    with self.subTest(key="flag_fock", solver=solver, value=value):
                        self.assertEqual(_found(solver, mode={"flag_fock": value}), expected)

    def test_the_solver_sees_plain_integers(self):
        tables, findings = check_settings(_input("FLEX", {
            "CellShape": (4.0, np.int64(4), 1), "SubShape": np.array([2, 2, 1]), "Nmat": 64.0,
            "IterationMax": np.int32(3), "T": np.float64(0.5), "EPS": 6.0, "mu": None,
            "orbital_site": None}), "hwave")
        self.assertEqual(findings, [])
        param = tables["mode"]["param"]
        self.assertEqual(param, {"CellShape": [4, 4, 1], "SubShape": [2, 2, 1], "Nmat": 64,
                                 "IterationMax": 3, "T": 0.5, "EPS": 6.0, "filling": 0.5})
        for value in param["CellShape"] + param["SubShape"] + [param["Nmat"],
                                                               param["IterationMax"]]:
            self.assertIs(type(value), int)
        self.assertIs(type(param["EPS"]), float)    # may be a float

    def test_none_is_not_given(self):
        given = _input("RPA")
        given["mode"]["param"].update(mu=None, T=None)
        tables, findings = check_settings(given, "hwave")
        self.assertEqual([(f.code, f.key) for f in findings], [("missing-key", "T")])
        self.assertNotIn("mu", tables["mode"]["param"])
        self.assertIn("mu", given["mode"]["param"])
        given = _input("UHFk")
        given["log"] = {"print_step": None, "print_check": None}
        tables, findings = check_settings(given, "hwave")
        self.assertEqual((tables["log"], findings), ({}, []))

    def test_keys_that_must_be_given(self):
        for solver, key in (("UHFr", "Nsite"), ("UHFk", "CellShape"), ("RPA", "CellShape"),
                            ("RPA", "T"), ("FLEX", "T")):
            with self.subTest(solver=solver, key=key):
                self.assertEqual(_found(solver, {key: None}), [("missing-key", key)])
        for solver in ("UHFk", "RPA", "FLEX"):
            for key in ("Geometry", "Transfer"):
                given = _input(solver)
                del given["file"]["input"]["interaction"][key]
                with self.subTest(solver=solver, key=key):
                    self.assertEqual([(f.code, f.key) for f in check_settings(given, "hwave")[1]],
                                     [("missing-key", key)])
        given = _input("RPA", input={"trans_mod": "one_body.npz"})
        del given["file"]["input"]["interaction"]["Transfer"]
        self.assertEqual(check_settings(given, "hwave")[1], [])
        for solver, expected in (("RPA", []), ("FLEX", [("missing-key", "Transfer")])):
            given = _input(solver, input={"chi0q_init": "chi0q.npz"})
            del given["file"]["input"]["interaction"]["Transfer"]
            self.assertEqual([(f.code, f.key) for f in check_settings(given, "hwave")[1]
                              if f.level == "error"], expected)

    def test_unusual_objects(self):
        """A value of any kind ends in a finding."""
        class AnyPath(os.PathLike):
            def __init__(self, name):
                self.name = name

            def __fspath__(self):
                return self.name

        two = np.array(["a", "b"])
        for value in (two, [], {"a": 1}, b"a", AnyPath(b"a"), AnyPath(3)):
            for key in ("energy", "path_to_output"):
                with self.subTest(key=key, value=value):
                    self.assertEqual(_found("UHFk", {"Mix": 2}, output={key: value}),
                                     [("out-of-range", "Mix"), ("wrong-type", key)])
        for value in (two, np.array([1, 1]), {"a": 1}, b"a", 1.0):
            with self.subTest(value=value):
                self.assertEqual(
                    _found("UHFk", {"T": -1, "Ncond": 7, "2Sz": 0,
                                    "trustme_interaction_range": value}),
                    [("out-of-range", "T"), ("wrong-type", "trustme_interaction_range")])
        for key, value in (("T", 10 ** 400), ("Mix", 10 ** 5000), ("Ncond", 10 ** 400),
                           ("CellShape", [10 ** 400, 1, 1])):
            self.check([("UHFk", {key: value}, [("out-of-range", key)])])
        for key, value in (("Mix", {"a": 10 ** 5000}), ("CellShape", [4, 10 ** 5000, 1]),
                           ("strict_hermite", 10 ** 5000)):
            # not subTest(value=...): the value cannot be printed
            code = "out-of-range" if key == "CellShape" else "wrong-type"
            self.assertCountEqual(_found("UHFk", {"T": -1, key: value}),
                                  [("out-of-range", "T"), (code, key)])
        self.assertEqual(_found("UHFk", {"Mix": 2}, output={"energy": "a\0b"}),
                         [("out-of-range", "Mix"), ("unknown-value", "energy")])
        for name in (np.array("a"), AnyPath("a")):
            tables, findings = check_settings(
                _input("UHFk", output={"energy": name, "green": "b"}), "hwave")
            self.assertEqual((findings, tables["file"]["output"]["energy"]), ([], "a"))
        class BadPath(os.PathLike):
            def __fspath__(self):
                raise OSError("no such thing")

        for key in ("path_to_output", "energy", "green"):
            for name in (None, BadPath()):
                with self.subTest(key=key, name=name):
                    self.assertEqual(_found("UHFk", output={key: name}), [("wrong-type", key)])
        self.assertEqual(_found("UHFk", output={"path_to_output": AnyPath("")}),
                         [("unknown-value", "path_to_output")])
        self.assertEqual(_found("UHFk", {"EPS": 10 ** 5000, "Ncond": "16",
                                         "trustme_interaction_range": True}),
                         [("wrong-type", "Ncond"), ("out-of-range", "EPS")])
        tables, findings = check_settings(
            _input("RPA", {"gpu": np.array("false"), "gpu_required": np.array(False)}), "hwave")
        self.assertEqual(findings, [])
        self.assertEqual(tables["mode"]["param"]["gpu"], "false")
        self.assertIs(tables["mode"]["param"]["gpu_required"], False)
        self.check([("FLEX", {"flex_hf_density_tol": 10 ** 30}, []),
                    ("RPA", {"Nmat": 10 ** 30, "matsubara_frequency": [0, 10 ** 25]}, [])])

    def test_names_of_files(self):
        for name, expected in ((3, [("wrong-type", "energy")]), (pathlib.Path("e.dat"), []),
                               (True, [("wrong-type", "energy")])):
            with self.subTest(name=name):
                self.assertEqual(_found("UHFk", output={"energy": name}), expected)
        self.assertEqual(_found("UHFk", output={"path_to_output": ""}),
                         [("unknown-value", "path_to_output")])

    def test_every_problem_is_found(self):
        findings = check_settings(
            _input("UHFk", {"T": "0", "Mix": 3, "cellshape": [1, 1, 1], "Nmatt": 3},
                   log={"print_step": 0}), "hwave")[1]
        self.assertEqual({(f.code, f.key) for f in findings if f.level == "error"}, {
            ("duplicate-key", "CellShape"), ("unknown-key", "Nmatt"), ("wrong-type", "T"),
            ("out-of-range", "Mix"), ("out-of-range", "print_step")})

    def test_without_a_mode(self):
        for mode in ({}, {"mode": "uhf", "param": {"T": "x"}}):
            findings = check_settings({"mode": mode}, "hwave")[1]
            self.assertEqual(len(findings), 1)

    def test_other_programs(self):
        self.assertRaises(ValueError, check_settings, {}, "hwave_dos")


class TestRules(unittest.TestCase):

    def check(self, cases):
        for solver, param, expected in cases:
            with self.subTest(solver=solver, param=param):
                self.assertEqual(_found(solver, param), expected)

    def test_electron_number(self):
        for solver in ("UHFr", "UHFk"):
            self.check([
                (solver, {"Ncond": None}, [("missing-key", "Ncond")]),
                (solver, {"Ncond": 0}, [("missing-key", "Ncond")]),
                (solver, {"Ncond": 0, "filling": 0.5}, []),
                (solver, {"Ncond": None, "Nelec": 8}, []),
                (solver, {"filling": 0.5}, [("conflict", "filling")]),
                (solver, {"Ncond": 8.5, "T": 0.1}, []),
                (solver, {"Ncond": 8.5}, [("conflict", "Ncond")]),
                (solver, {"Ncond": 8.5, "T": 0.1, "2Sz": 0}, [("conflict", "Ncond")]),
                (solver, {"Ncond": 7, "2Sz": 0}, [("conflict", "2Sz")]),
                (solver, {"Ncond": 7, "2Sz": -1}, []),
                (solver, {"Ncond": 7, "2Sz": "free"}, []),
                (solver, {"Ncond": 7, "2Sz": 0, "trustme_interaction_range": True}, [])])
        for solver in ("RPA", "FLEX"):
            self.check([
                (solver, {"filling": None}, [("missing-key", "filling")]),
                (solver, {"filling": None, "mu": 0}, []),
                (solver, {"mu": 0.0}, [("conflict", "mu")]),
                (solver, {"Nelec": 4}, [("conflict", "filling")]),
                (solver, {"filling": None, "Nelec": 4, "Ncond": 4}, [])])

    def test_relaxed_ranges(self):
        relaxed = {"trustme_interaction_range": True}
        for key, value in (("T", -1.0), ("Mix", 1.5), ("EPS", -1), ("IterationMax", -1)):
            self.check([("UHFk", {key: value}, [("out-of-range", key)]),
                        ("UHFk", dict(relaxed, **{key: value}), []),
                        ("UHFk", dict(relaxed, **{key: str(value)}), [("wrong-type", key)])])
        self.check([("UHFr", dict(relaxed, Nsite=0), [("out-of-range", "Nsite")]),
                    ("UHFr", dict(relaxed, EPS=400), [("out-of-range", "EPS")]),
                    ("UHFr", dict(relaxed, EPS=-400), [("out-of-range", "EPS")])])

    def test_shapes(self):
        self.check([
            ("UHFk", {"CellShape": [4, 4]}, [("out-of-range", "CellShape")]),
            ("RPA", {"CellShape": 4}, []),
            ("RPA", {"CellShape": [4, 4]}, []),
            ("RPA", {"CellShape": [4, 4, 1, 1]}, [("out-of-range", "CellShape")]),
            ("RPA", {"SubShape": [2, 2]}, [("conflict", "SubShape")]),
            ("FLEX", {"SubShape": [3, 1, 1]}, [("conflict", "SubShape")]),
            ("UHFk", {"SubShape": [2, 2, 1]}, [])])

    def test_frequencies(self):
        good = ["all", "center", "zero", 0, 7, [3], [0, 7], [7, 0, -1], [0, 7, 2]]
        bad = [8, -1, [0, 8], [5, 3], [0, 3, 0], [0, 1, 1, 1], [0, 7, -1], [3, -1, -1]]
        for value in good + bad:
            self.check([("RPA", {"Nmat": 8, "matsubara_frequency": value},
                         [] if value in good else [("out-of-range", "matsubara_frequency")])])
        self.check([("FLEX", {"matsubara_frequency": 1023}, []),
                    ("FLEX", {"matsubara_frequency": 1024},
                     [("out-of-range", "matsubara_frequency")]),
                    ("RPA", {"Nmat": 7}, [("out-of-range", "Nmat")])])

    def test_frequencies_agree_with_the_solver(self):
        from hwave.solver.rpa import RPA
        solver = object.__new__(RPA)
        solver.nmat = 6
        ends = range(-1, 8)
        for value in [[a, b, c] for a in ends for b in ends for c in (-4, -1, 0, 1, 3)]:
            try:
                solver._find_index_range(value)
                expected = []
            except (ValueError, SystemExit):
                expected = [("out-of-range", "matsubara_frequency")]
            self.assertEqual(_found("RPA", {"Nmat": 6, "matsubara_frequency": value}),
                             expected, value)

    def test_switches_that_exclude_each_other(self):
        self.assertEqual(_found("UHFk", {"2Sz": 0}, {"enable_spin_orbital": True}),
                         [("conflict", "2Sz")])
        self.assertEqual(_found("UHFk", {"2Sz": 0}, {"enable_spin_orbital": "off"}), [])
        self.assertEqual(
            _found("RPA", None, {"calc_type": "ring+ladder", "calc_scheme": "Reduced"}),
            [("conflict", "calc_type")])
        self.assertEqual(
            _found("RPA", {"longitudinal_bond_channels": True,
                           "transverse_bond_channels": True}, {"calc_scheme": "general"}),
            [("conflict", "transverse_bond_channels")])
        self.assertEqual(_found("FLEX", {"write_densified": False}),
                         [("conflict", "write_densified")])
        self.assertEqual(_found("RPA", {"gpu_required": True}, level="warning"),
                         [("no-effect", "gpu_required")])

    def test_the_rules_of_flex(self):
        """Those of the solver; its log comes from the solver alone."""
        with self.assertRaises(AssertionError), self.assertLogs("hwave", "INFO"):
            findings = check_settings(_input("FLEX", {
                "matsubara_basis": "ir", "flex_hartree_fock": False, "ir_wmax": 10.0,
                "longitudinal_bond_channels": True}, {"calc_scheme": "general"}), "hwave")[1]
        self.assertEqual([(f.code, f.level) for f in findings], [("conflict", "error")])
        self.assertEqual(logging.getLogger("hwave.solver.flex").filters, [])

    def test_print_step(self):
        """Refused where the solver would divide by it."""
        refused = [("out-of-range", "print_step")]
        for solver, steps, level, expected in (
                ("UHFr", 5, 1, refused), ("UHFr", 5, 0, refused), ("UHFr", 0, 1, []),
                ("UHFk", 5, 1, refused), ("UHFk", 5, 0, []), ("UHFk", 0, 1, [])):
            with self.subTest(solver=solver, steps=steps, level=level):
                self.assertEqual(_found(solver, {"IterationMax": steps}, log={
                    "print_step": 0, "print_level": level}), expected)

    def test_two_outputs_in_one_file(self):
        for solver, param, output, key in (
                ("UHFr", None, {"energy": "a", "green": "./a"}, "green"),
                ("UHFr", None, {"energy": "scf_status.dat"}, "scf_status"),
                ("UHFr", None, {"energy": "a", "initial": "A"}, "initial"),
                ("UHFk", None, {"eigen": "green"}, "green"),
                ("UHFk", None, {"eigen": "a", "rpa": "a.npz"}, "rpa"),
                ("UHFk", None, {"eigen": "green", "green": ""}, None),
                ("UHFk", None, {"eigen": "a", "energy": "a"}, None),
                ("RPA", None, {"chi0q": "a", "chiq": "a"}, "chiq"),
                ("FLEX", None, {"chi0q": "a", "sigma": "a.npz"}, "chi0q"),
                ("FLEX", {"IterationMax": 0}, {"chi0q": "a", "chiq": "a"}, None)):
            with self.subTest(solver=solver, output=output):
                self.assertEqual(_found(solver, param, output=output),
                                 [("same-output", key)] if key else [])


def _pairing(eliashberg=None, param=None, mode=None, **tables):
    """A complete input of ``hwave_sc``; None leaves a key of ``param`` out."""
    given = _input("FLEX", dict({"SubShape": [1, 1, 1], "Nmat": 64}, **(param or {})),
                   mode, **dict({"output": {"path_to_output": "output"}}, **tables))
    del given["mode"]["mode"]
    given["eliashberg"] = dict({"pairing_type": "singlet", "chi0q_mode": "calc"},
                               **(eliashberg or {}))
    return given


class TestPairing(unittest.TestCase):
    """The values of ``hwave_sc``."""

    SO = {"enable_spin_orbital": True}

    def found(self, *args, level="error", direct=False, **kwargs):
        findings = check_settings(_pairing(*args, **kwargs), "hwave_sc", dynamic=direct)[1]
        return [(f.code, f.key) for f in findings if f.level == level]

    def check(self, cases):
        for eliashberg, expected in cases:
            with self.subTest(eliashberg=eliashberg):
                self.assertEqual(self.found(eliashberg), expected)

    def test_complete_input_passes_unchanged(self):
        for eliashberg in ({}, {"frequency": "dynamic", "chi0q_mode": "flex"},
                           {"frequency": "dynamic", "chi0q_mode": "flex", "spectral_shift": 0.5, "fft_workers": -1}):
            given = _pairing(eliashberg)
            before = copy.deepcopy(given)
            self.assertEqual(check_settings(given, "hwave_sc"), (before, []))
            self.assertEqual(given, before)

    def test_values(self):
        self.check([
            ({"max_iter": "50"}, [("wrong-type", "max_iter")]),
            ({"max_iter": 0}, [("out-of-range", "max_iter")]),
            ({"num_eigenvalues": 0}, [("out-of-range", "num_eigenvalues")]),
            ({"num_eigenvalues": None}, []),
            ({"alpha": "0.5"}, [("wrong-type", "alpha")]),
            ({"chi0q_mode": "rpa"}, [("unknown-value", "chi0q_mode")]),
            ({"matsubara_basis": "dlr"}, [("unknown-value", "matsubara_basis")]),
            # also a value that the run does not use
            ({"fft_workers": 1.5}, [("wrong-type", "fft_workers")]),
            ({"max_iter": "50", "alpha": "0.5"},
             [("wrong-type", "alpha"), ("wrong-type", "max_iter")])])
        self.assertEqual(self.found(param={"T": "0.5"}), [("wrong-type", "T")])

    def test_static_bond_solver_reads_no_flex_susceptibility(self):
        self.check([({"bond_channels": True, "chi0q_mode": "flex"}, [("conflict", None)]),
                    ({"bond_channels": True, "chi0q_mode": "calc"}, []),
                    ({"bond_channels": False, "chi0q_mode": "flex"}, [])])

    def test_direct_solver_by_bond_reads_words_in_any_case(self):
        given = {"chi0q_mode": "flex", "pairing_type": "Triplet"}
        self.assertEqual(self.found(given, direct="bond"), [])
        self.assertEqual(self.found(given, direct=True), [("unknown-value", "pairing_type")])

    def test_none_is_not_given(self):
        given = _pairing({"max_iter": None})
        tables, findings = check_settings(given, "hwave_sc")
        self.assertEqual(findings, [])
        self.assertNotIn("max_iter", tables["eliashberg"])
        self.assertIn("max_iter", given["eliashberg"])

    def test_spectral_shift(self):
        unused = [("conflict", "spectral_shift")]
        self.check([
            ({"spectral_shift": "auto"}, []),
            ({"spectral_shift": "Auto"}, [("unknown-value", "spectral_shift")]),
            ({"spectral_shift": "none", "eigenvalue_method": "subspace"}, []),
            ({"spectral_shift": 1.0, "eigenvalue_method": "subspace"}, unused),
            ({"spectral_shift": 1.0, "eigenvalue_method": "shift-invert-gmres",
              "solver_mode": "both"}, unused),
            ({"spectral_shift": 1.0, "eigenvalue_method": "shift-invert-gmres",
              "solver_mode": "iteration"}, [])])

    def test_exact_words(self):
        """Only the bond route of the dynamic solver ignores the case."""
        for key, value in (("solver_mode", "Eigenvalue"), ("pairing_type", "Singlet"),
                           ("eigenvalue_method", "Arnoldi")):
            self.check([({key: value}, [("unknown-value", key)]),
                        ({key: value, "frequency": "dynamic"}, [("unknown-value", key)])])
            self.assertEqual(self.found({
                key: value, "frequency": "dynamic", "chi0q_mode": "flex",
                "bond_channels": True}), [])

    def test_subspace_is_static(self):
        self.check([({"eigenvalue_method": "subspace"}, []),
                    ({"eigenvalue_method": "subspace", "frequency": "dynamic"},
                     [("conflict", "eigenvalue_method")])])

    def test_mode_param(self):
        self.assertEqual(self.found(param={"filling": None}), [("missing-key", "filling")])
        # one report for one key
        for key, other in (("filling", "Filling"), ("T", "t")):
            given = _pairing()
            given["mode"]["param"].update({key: None, other: 0.5})
            with self.subTest(key=key):
                self.assertEqual([(f.code, f.key) for f in check_settings(given, "hwave_sc")[1]],
                                 [("duplicate-key", key)])
        (finding,) = check_settings(_pairing(param={"filling": None, "Ncond": 4}),
                                    "hwave_sc")[1]
        self.assertIn("Ncond not yet supported", finding.message)
        for param, expected in (
                ({"SubShape": None}, [("conflict", "SubShape")]),
                ({"SubShape": [2, 2, 1]}, [("conflict", "SubShape")]),
                ({"CellShape": 4}, [("wrong-type", "CellShape")]),
                ({"T": 1e-320}, [("out-of-range", "T")]),
                ({"CellShape": [2, 2, 1, 1], "SubShape": [1, 1, 1, 1]},
                 [("out-of-range", "CellShape"), ("out-of-range", "SubShape")]),
                ({"Nmat": 63}, [("out-of-range", "Nmat")])):
            with self.subTest(param=param):
                self.assertEqual(self.found(param=param), expected)

    def test_a_dynamic_solver_called_itself(self):
        """It needs neither ``frequency`` nor, without spin-orbital coupling, ``filling``."""
        for param, expected in (({"filling": None}, []),
                                ({"Nmat": 63}, [("out-of-range", "Nmat")])):
            with self.subTest(param=param):
                self.assertEqual(self.found(param=param, direct=True), expected)
        self.assertEqual(self.found(param={"filling": None}, mode=self.SO, direct=True),
                         [("missing-key", "filling")])
        # the spin-orbital one needs no enable_spin_orbital
        flex = {"pairing_type": None, "chi0q_mode": "flex"}
        self.assertEqual(self.found(flex, {"filling": None}, direct="spin-orbital"),
                         [("missing-key", "filling")])
        self.assertEqual(self.found(flex, {"CellShape": 4}, direct="spin-orbital"), [])
        from hwave.solver.eliashberg.dynamic_so import solve_dynamic_so
        with self.assertRaisesRegex(input_spec.InputError, "filling must be specified"):
            solve_dynamic_so(_pairing(flex, {"filling": None}))
        # and the one by bond refuses what it would ignore
        for key, value in (("zero_chi_s", True), ("zero_chi_c", "true"), ("bond_green", "g"),
                           ("bond_max_shells", 1)):
            with self.subTest(key=key):
                self.assertEqual(self.found({"chi0q_mode": "flex", key: value}, direct="bond"),
                                 [("conflict", None)])
        self.assertEqual(self.found({"chi0q_mode": "flex", "zero_chi_s": False}, direct="bond"),
                         [])

    def test_the_dynamic_solver_by_bond_refuses_spin_orbital_mode(self):
        (finding,) = check_settings(_pairing({"chi0q_mode": "flex"}, mode=self.SO),
                                    "hwave_sc", dynamic="bond")[1]
        self.assertIn("enable_spin_orbital = true is not supported", finding.message)

    def test_path_to_input_none_is_refused(self):
        for solver in ("hwave", "hwave_sc"):
            for table in ("input", "interaction"):
                given = _pairing() if solver == "hwave_sc" else _input("RPA")
                files = given["file"]["input"]
                (files if table == "input" else files["interaction"])["path_to_input"] = None
                with self.subTest(solver=solver, table=table):
                    self.assertEqual([(f.code, f.key) for f in check_settings(given, solver)[1]],
                                     [("wrong-type", "path_to_input")])

    def test_rules_of_the_solvers(self):
        """Each solver check adds one finding, without its log."""
        for eliashberg, mode, text in (
                ({"frequency": "dynamic", "chi0q_mode": "load"}, None, "chi0q_mode"),
                ({"pairing_type": "singlet"}, self.SO, "pairing_type")):
            with self.subTest(eliashberg=eliashberg):
                with self.assertRaises(AssertionError), self.assertLogs(level="INFO"):
                    findings = check_settings(_pairing(eliashberg, mode=mode), "hwave_sc")[1]
                self.assertEqual([f.code for f in findings], ["conflict"])
                self.assertIn(text, findings[0].message)

    def test_gpu_required_without_gpu(self):
        self.assertEqual(self.found({"gpu_required": True}, level="warning"),
                         [("no-effect", "gpu_required")])
        self.assertEqual(self.found({"gpu_required": True, "gpu": True}, level="warning"), [])

    def test_two_outputs_in_one_file(self):
        names = {"output_gap": "a.dat", "output_eigenvalue": "./a.dat"}
        self.assertEqual([code for code, _ in self.found(names)], ["same-output"])
        self.assertEqual(self.found({"output_gap": "a.dat"}), [])

    def test_empty_output_name(self):
        for key in ("output_gap", "output_eigenvalue"):
            with self.subTest(key=key):
                self.assertEqual(self.found({key: ""}), [("unknown-value", key)])

    def test_entries_refuse_before_reading(self):
        from hwave.solver.eliashberg.static import calc_eliashberg
        given = _pairing({"max_iter": "50", "alpha": "x"})
        before = copy.deepcopy(given)
        with self.assertRaises(input_spec.InputError) as caught:
            calc_eliashberg(given)
        self.assertEqual({f.key for f in caught.exception.findings}, {"max_iter", "alpha"})
        self.assertEqual(given, before)


class TestPairingInFlex(unittest.TestCase):
    """``[eliashberg]`` of a FLEX run with ``longitudinal_bond_pairing``."""

    PARAM = {"SubShape": [1, 1, 1], "flex_hartree_fock": True,
             "longitudinal_bond_channels": True, "longitudinal_bond_pairing": "singlet"}

    def found(self, eliashberg, **param):
        given = _input("FLEX", dict(self.PARAM, **param), {"calc_scheme": "general"})
        given["eliashberg"] = eliashberg
        return [(f.code, f.key) for f in check_settings(given, "hwave")[1] if f.level == "error"]

    def test_values(self):
        for eliashberg, expected in (
                ({}, []),
                ({"solver_mode": "both", "max_iter": 10}, []),
                ({"max_iter": "10"}, [("wrong-type", "max_iter")]),
                ({"init_gap": "nowave"}, [("unknown-value", "init_gap")]),
                ({"spectral_shift": "large"}, [("unknown-value", "spectral_shift")]),
                ({"sigma_shift": "x"}, [("wrong-type", "sigma_shift")]),
                ({"pairing_type": "singlet"}, [("conflict", "pairing_type")])):
            with self.subTest(eliashberg=eliashberg):
                self.assertEqual(self.found(eliashberg), expected)
                # a run without the pairing step does not read the table
                self.assertEqual(self.found(eliashberg, longitudinal_bond_pairing="none"), [])
                if expected:
                    with self.assertRaises(input_spec.InputError) as caught:
                        input_values.checked_pairing(eliashberg)
                    self.assertEqual([(f.code, f.key) for f in caught.exception.findings],
                                     expected)
                else:
                    self.assertEqual(input_values.checked_pairing(eliashberg), eliashberg)
        self.assertEqual(input_values.checked_pairing(None), {})
        # one report for one key
        self.assertEqual(self.found({"pairing_type": "singlet", "Pairing_Type": "singlet"}),
                         [("duplicate-key", "pairing_type")])


class TestSweep(unittest.TestCase):

    def test_every_problem_once(self):
        """Both steps read T and Nmat; each key is reported once."""
        from hwave import tsweep
        given = _pairing({"frequency": "dynamic", "chi0q_mode": "flex", "max_iter": "50"},
                         {"Nmat": 63, "Mix": 2})
        given["mode"]["mode"] = "FLEX"
        with self.assertRaises(input_spec.InputError) as caught:
            tsweep.run(dict(given, continuation={"temperatures": [0.5, 0.4]}))
        self.assertEqual(sorted(f.key for f in caught.exception.findings),
                         ["Mix", "Nmat", "max_iter"])

    def test_settings_of_the_sweep(self):
        good = {"temperatures": [0.5, 0.4]}
        for given, expected in (
                (None, [("missing-key", "T_start")]),
                ({}, [("missing-key", "T_start")]),
                ({"T_start": 0.5, "T_stop": 0.1}, [("missing-key", "num")]),
                ({"temperatures": []}, [("wrong-type", "temperatures")]),
                ({"temperatures": [0.5, 0]}, [("out-of-range", "temperatures")]),
                ({"T_start": 0.5, "T_stop": -0.1, "num": 1.5},
                 [("out-of-range", "T_stop"), ("wrong-type", "num")]),
                (dict(good, warm_start="false"), [("wrong-type", "warm_start")]),
                (dict(good, run_eliashberg=0), [("wrong-type", "run_eliashberg")]),
                (dict(good, seed_gap="no", resume=1),
                 [("wrong-type", "resume"), ("wrong-type", "seed_gap")]),
                (dict(good, summary_file=""), [("unknown-value", "summary_file")])):
            with self.subTest(given=given):
                with self.assertRaises(input_spec.InputError) as caught:
                    input_values.checked_sweep(given)
                self.assertEqual(sorted((f.code, f.key) for f in caught.exception.findings),
                                 sorted(expected))
        self.assertEqual(input_values.checked_sweep(dict(good, warm_start=None)), good)


class TestRun(unittest.TestCase):

    def test_nothing_is_written(self):
        from hwave.solver import rpa
        for run in (qlms.run, rpa.run):
            with tempfile.TemporaryDirectory() as root:
                given = _input("RPA", {"T": "0.5", "Nmat": 7},
                               output={"path_to_output": os.path.join(root, "output")})
                before = copy.deepcopy(given)
                with self.assertRaises(input_spec.InputError) as caught:
                    run(input_dict=given)
                self.assertEqual({f.key for f in caught.exception.findings}, {"T", "Nmat"})
                self.assertEqual(given, before)
                self.assertEqual(os.listdir(root), [])

    def test_bubble_of_an_archive_needs_no_transfer(self):
        """RPA on the chi0q of an earlier run, without one-body terms."""
        def table(size, rows):
            return "x\n1\n{}\n{}\n{}\n".format(size, " ".join(["1"] * size), "\n".join(rows))

        with tempfile.TemporaryDirectory() as root:
            for name, text in (
                    ("geom.dat", "1 0 0\n0 1 0\n0 0 1\n1\n0 0 0\n"),
                    ("transfer.dat", table(4, ("1 0 0 1 1 -1 0", "-1 0 0 1 1 -1 0",
                                               "0 1 0 1 1 -1 0", "0 -1 0 1 1 -1 0"))),
                    ("u.dat", table(1, ("0 0 0 1 1 1 0",)))):
                pathlib.Path(root, name).write_text(text)

            def run(name, **keys):
                out = os.path.join(root, name)
                given = _input("RPA", {"SubShape": [1, 1, 1], "Nmat": 32},
                               input=dict(keys, path_to_input=root),
                               output={"path_to_output": out, "chi0q": "chi0q", "chiq": "chiq"})
                interaction = given["file"]["input"]["interaction"]
                interaction["path_to_input"] = root
                if keys:
                    del interaction["Transfer"]
                qlms.run(input_dict=given)
                with np.load(os.path.join(out, "chiq.npz")) as archive:
                    return archive["chiq"]

            first = run("first")
            self.assertGreater(np.abs(first).max(), 0)
            np.testing.assert_allclose(run("second", chi0q_init="first/chi0q.npz"), first,
                                       rtol=1e-12, atol=0)

    def test_warnings_are_logged(self):
        with self.assertLogs("qlms", "WARNING") as logs:
            input_values.checked(_input("RPA", {"gpu_required": True}), "hwave", "qlms")
        self.assertEqual(len(logs.records), 1)


if __name__ == "__main__":
    unittest.main()
