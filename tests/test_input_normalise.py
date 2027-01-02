"""``hwave.input_spec.normalise``: the names of sections and keys of an input
(GitHub issue #376)."""
import copy
import glob
import os
import pickle
import unittest

import tomli
from requests.structures import CaseInsensitiveDict

from hwave import input_spec
from hwave.input_spec import InputError, normalise

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _input(mode="RPA", **param):
    return {"mode": {"mode": mode, "param": dict(param)}}


def _codes(tables, program="hwave", level="error"):
    return [(f.code, f.table, f.key) for f in normalise(tables, program)[1]
            if f.level == level]


class TestNames(unittest.TestCase):

    def test_any_case_becomes_the_canonical_spelling(self):
        tables, findings = normalise({
            "MODE": {"Mode": "FLEX", "CALC_scheme": "general",
                     "Param": {"t": 0.1, "cellshape": [2, 2, 1]}},
            "File": {"INPUT": {"Path_To_Input": "in",
                               "Interaction": {"geometry": "g", "TRANSFER": "t"}},
                     "Output": {"SIGMA": "s"}},
            "Eliashberg": {"MAX_ITER": 3},
            "LOG": {"Print_Level": 0},
        }, "hwave")
        self.assertEqual(findings, [])
        self.assertEqual(tables, {
            "mode": {"mode": "FLEX", "calc_scheme": "general",
                     "param": {"T": 0.1, "CellShape": [2, 2, 1]}},
            "file": {"input": {"path_to_input": "in",
                               "interaction": {"Geometry": "g", "Transfer": "t"}},
                     "output": {"sigma": "s"}},
            "eliashberg": {"max_iter": 3},
            "log": {"print_level": 0},
        })

    def test_order_is_kept(self):
        tables, _ = normalise(_input(nmat=8, t=1, filling=0.5), "hwave")
        self.assertEqual(list(tables["mode"]["param"]), ["Nmat", "T", "filling"])

    def test_the_argument_is_not_changed_or_shared(self):
        value = object()
        given = _input(cellshape=[2, 2, 1], T=value)
        before = copy.copy(given["mode"]["param"])
        tables, _ = normalise(given, "hwave")
        tables["mode"]["param"]["CellShape"].append(5)
        tables["mode"]["mode"] = "x"
        self.assertEqual(given["mode"]["param"], before)
        self.assertEqual(given["mode"]["param"]["cellshape"], [2, 2, 1])
        self.assertEqual(given["mode"]["mode"], "RPA")
        self.assertIs(tables["mode"]["param"]["T"], value)

    def test_case_insensitive_mappings(self):
        given = CaseInsensitiveDict({"mode": CaseInsensitiveDict(
            {"Mode": "RPA", "param": CaseInsensitiveDict({"t": 1.0})})})
        tables, findings = normalise(given, "hwave")
        self.assertEqual(findings, [])
        self.assertEqual(tables, {"mode": {"mode": "RPA", "param": {"T": 1.0}}})
        self.assertIs(type(tables["mode"]["param"]), dict)

    def test_missing_and_empty_tables_stay(self):
        given = {"mode": {"mode": "RPA", "param": None}, "file": {"input": {}}}
        self.assertEqual(normalise(given, "hwave"), (given, []))

    def test_every_key_of_the_list_is_accepted(self):
        for spec in input_spec.KEYS:
            if spec.name in ("mode", "param", "interaction"):
                continue
            mode = next((m for m in input_spec.SOLVER_MODES if m in spec.used_by), "RPA")
            tables = {"mode": {"mode": mode}}
            inner = tables
            for part in spec.table.split("."):
                inner = inner.setdefault(part, {})
            inner[spec.name.upper()] = 1
            with self.subTest(key=spec.name, table=spec.table):
                out, findings = normalise(tables, "hwave")
                self.assertEqual(findings, [])
                for part in spec.table.split("."):
                    out = out[part]
                self.assertIn(spec.name, out)


class TestErrors(unittest.TestCase):

    def test_two_spellings(self):
        given = _input(T=1.0, t=2.0)
        self.assertEqual(_codes(given), [("duplicate-key", "mode.param", "T")])
        tables, findings = normalise(given, "hwave")
        self.assertIn("'T', 't'", findings[0].message)
        self.assertEqual(tables["mode"]["param"], {"T": 1.0})
        # without the canonical spelling the last one is kept
        self.assertEqual(normalise(_input(NMAT=1, nmat=2), "hwave")[0]["mode"]["param"],
                         {"Nmat": 2})

    def test_two_spellings_of_a_section(self):
        given = {"mode": {"mode": "RPA"}, "Log": {}, "log": {}}
        self.assertEqual(_codes(given), [("duplicate-key", "", "log")])

    def test_unknown_key_names_the_nearest(self):
        given = _input(CellShap=[1, 1, 1])
        self.assertEqual(_codes(given), [("unknown-key", "mode.param", "CellShap")])
        finding = normalise(given, "hwave")[1][0]
        self.assertEqual(finding.suggestion, "CellShape")
        self.assertIn("'CellShape'", finding.message)
        finding = normalise(_input(qqqqqq=1), "hwave")[1][0]
        self.assertIsNone(finding.suggestion)

    def test_two_spellings_of_an_unknown_key(self):
        findings = input_spec.normalise(_input(Foobar=1, FOOBAR=2), "hwave")[1]
        self.assertEqual([f.code for f in findings], ["duplicate-key", "unknown-key"])

    def test_a_dotted_name_is_not_a_section(self):
        given = dict(_input(), **{"file.output": {"energy": "e.dat"}})
        result, findings = input_spec.normalise(given, "hwave")
        self.assertEqual([(f.code, f.key) for f in findings],
                         [("unknown-section", "file.output")])
        self.assertIn("file.output", result)

    def test_unknown_key_stays_in_the_result(self):
        self.assertEqual(normalise(_input(Foo=1), "hwave")[0]["mode"]["param"], {"Foo": 1})

    def test_unknown_section(self):
        given = dict(_input(), eliashburg={})
        self.assertEqual(_codes(given), [("unknown-section", "", "eliashburg")])
        self.assertEqual(normalise(given, "hwave")[1][0].suggestion, "eliashberg")
        given = dict(_input(), file={"inptu": {}})
        self.assertEqual(_codes(given), [("unknown-section", "file", "inptu")])

    def test_wrong_table(self):
        cases = [
            ({"mode": {"mode": "RPA", "T": 1.0}}, ("mode", "T"), "[mode.param]"),
            (_input(calc_scheme="general"), ("mode.param", "calc_scheme"), "[mode]"),
            (dict(_input(), file={"path_to_output": "o"}), ("file", "path_to_output"),
             "[file.output]"),
            (dict(_input(), T=1.0), ("", "T"), "[mode.param]"),
            (dict(_input(), param={"T": 1.0}), ("", "param"), "[mode.param]"),
            (dict(_input(), eliashberg={"IterationMax": 3}), ("eliashberg", "IterationMax"),
             "[mode.param]"),
            (dict(_input(), file={"input": {"chiq": "o", "Geometry": "g"}}),
             ("file.input", "chiq"), "[file.output]"),
        ]
        for given, where, target in cases:
            with self.subTest(where=where):
                finding = normalise(given, "hwave")[1][0]
                self.assertEqual((finding.code, finding.table, finding.key),
                                 ("misplaced-key",) + where)
                self.assertIn(target, finding.message)

    def test_mode_in_the_wrong_table(self):
        finding, = normalise(_input(Mode="RPA"), "hwave")[1]
        self.assertIn("write it as 'mode' in [mode].", finding.message)

    def test_nested_param(self):
        finding, = normalise(_input(param={"T": 1}), "hwave")[1]
        self.assertEqual((finding.level, finding.code), ("error", "misplaced-key"))
        self.assertIn("no nested param table", finding.message)

    def test_not_a_table(self):
        self.assertEqual(_codes({"mode": {"mode": "RPA", "param": 3}}),
                         [("not-a-table", "mode", "param")])
        self.assertEqual(_codes(dict(_input(), log=3)), [("not-a-table", "", "log")])
        self.assertEqual(_codes(3), [("not-a-table", "", None)])

    def test_all_problems_are_collected(self):
        given = {"mode": {"mode": "RPA", "T": 1, "param": {"Foo": 1, "t": 1, "T": 2}},
                 "bar": {}}
        self.assertEqual(len(_codes(given)), 4)

    def test_notes(self):
        given = dict(_input(), **{"x-notes": {"anything": 1}, "X-more": 3})
        tables, findings = normalise(given, "hwave")
        self.assertEqual(findings, [])
        self.assertEqual(tables, given)
        self.assertEqual(_codes(_input(**{"x-note": 1}))[0][0], "unknown-key")


class TestMode(unittest.TestCase):

    def test_mode_is_required_by_hwave_only(self):
        self.assertEqual(_codes({}), [("missing-mode", "mode", "mode")])
        for program in ("hwave_sc", "hwave_dos", "hwave_tsweep"):
            self.assertEqual(normalise({}, program)[1], [])
            self.assertEqual(normalise({"mode": {"mode": "SC"}}, program)[1], [])

    def test_wrong_mode(self):
        finding, = normalise({"mode": {"mode": "uhfk"}}, "hwave")[1]
        self.assertEqual((finding.code, finding.suggestion), ("wrong-mode", "UHFk"))
        self.assertIn("mode is incorrect: mode=uhfk", finding.message)
        self.assertIsNone(normalise({"mode": {"mode": 3}}, "hwave")[1][0].suggestion)
        self.assertEqual(_codes({"mode": {"mode": ["RPA"]}})[0][0], "wrong-mode")

    def test_keys_are_checked_with_a_wrong_mode(self):
        given = _input("SC", Foo=1, RndSeed=3)
        self.assertEqual([f.code for f in normalise(given, "hwave")[1]],
                         ["wrong-mode", "unknown-key"])

    def test_unknown_program(self):
        with self.assertRaises(ValueError):
            normalise({}, "RPA")


class TestUnusedKeys(unittest.TestCase):

    def test_key_of_another_solver(self):
        given = _input(RndSeed=3, T=1.0)
        self.assertEqual(_codes(given), [])
        self.assertEqual(_codes(given, level="warning"),
                         [("unused-key", "mode.param", "RndSeed")])
        for program in ("hwave_sc", "hwave_dos", "hwave_tsweep"):
            self.assertEqual(normalise(given, program)[1], [])

    def test_print_check(self):
        given = dict(_input("RPA"), log={"print_level": 1, "print_step": 1,
                                         "print_check": "c.dat"})
        self.assertEqual([f.key for f in input_spec.normalise(given, "hwave")[1]],
                         ["print_check"])

    def test_report_after_the_run(self):
        # keys of this solver the run did not read; the key of another
        # solver (RndSeed) was reported at the start
        import logging
        from hwave.qlms import report_unused_params
        from hwave.solver.base import ParamDict
        param = ParamDict({"T": 0.1, "Nmat": 64, "RndSeed": 3, "Mu": 0.0})
        param["T"]
        log = logging.getLogger("test_report")
        with self.assertLogs(log, "WARNING") as cm:
            report_unused_params({"mode": "RPA", "param": param}, None, log)
        self.assertEqual([r.getMessage() for r in cm.records], [
            "[mode.param] key(s) not read by this RPA run: Mu, Nmat. They only apply "
            "to other settings of the solver."])

    def test_keys_of_other_programs_are_silent(self):
        given = dict(_input(), eliashberg={"max_iter": 3},
                     continuation={"T_start": 1.0}, log={"print_step": 2})
        self.assertEqual(normalise(given, "hwave")[1], [])

    def test_keys_of_hwave_sc_are_silent_with_its_section(self):
        given = _input("UHFk")
        given["file"] = {"output": {"chi0q": "c"}}
        self.assertEqual(_codes(given, level="warning"),
                         [("unused-key", "file.output", "chi0q")])
        given["eliashberg"] = {}
        self.assertEqual(normalise(given, "hwave")[1], [])


class TestInteraction(unittest.TestCase):

    def _given(self, mode, **keys):
        return dict(_input(mode), file={"input": {"interaction": keys}})

    def test_keys_of_the_other_reader(self):
        table = "file.input.interaction"
        for mode, key, other in (("UHFr", "Transfer", "Trans"), ("UHFk", "trans", "Transfer"),
                                 ("UHFr", "path_to_input", None), ("RPA", "InterAll", None)):
            with self.subTest(mode=mode, key=key):
                finding, = normalise(self._given(mode, **{key: "x"}), "hwave")[1]
                self.assertEqual((finding.level, finding.code, finding.table, finding.suggestion),
                                 ("error", "wrong-reader", table, other))
        for program in ("hwave_sc", "hwave_dos", "hwave_tsweep"):
            self.assertEqual(_codes(self._given("FLEX", Trans="x"), program),
                             [("wrong-reader", table, "Trans")])

    def test_key_without_effect(self):
        self.assertEqual(_codes(self._given("UHFk", extern="x"), level="warning"),
                         [("unused-key", "file.input.interaction", "Extern")])


class TestInputError(unittest.TestCase):

    def test_error(self):
        findings = normalise(_input(Foo=1, Bar=2, RndSeed=1), "hwave")[1]
        error = InputError(findings)
        self.assertIsInstance(error, ValueError)
        self.assertEqual([f.key for f in error.findings], ["Foo", "Bar"])
        self.assertIn("'Foo'", str(error))
        self.assertIn("'Bar'", str(error))
        self.assertNotIn("RndSeed", str(error))
        self.assertEqual(str(pickle.loads(pickle.dumps(error))), str(error))

    def test_checked(self):
        given = _input(rndseed=1)
        with self.assertLogs("normalise-test", "WARNING") as logs:
            tables = input_spec.checked(given, "hwave", "normalise-test")
        self.assertEqual(tables["mode"]["param"], {"RndSeed": 1})
        self.assertEqual(len(logs.output), 1)
        with self.assertRaises(InputError):
            input_spec.checked(_input(Foo=1), "hwave", "normalise-test")

    def test_command(self):
        with self.assertLogs("normalise-test", "ERROR") as logs, \
                self.assertRaises(SystemExit) as stop:
            with input_spec.exit_on_input_error("normalise-test"):
                input_spec.checked(_input(Foo=1, Bar=1), "hwave", "normalise-test")
        self.assertEqual(stop.exception.code, 1)
        self.assertEqual(len(logs.output), 2)


class TestRepositoryInputs(unittest.TestCase):

    def test_inputs_have_no_errors(self):
        files = [name for pattern in ("docs/**/*.toml", "sample/**/*.toml", "tests/**/*.toml")
                 for name in glob.glob(os.path.join(ROOT, pattern), recursive=True)]
        self.assertGreater(len(files), 30)
        for name in files:
            with open(name, "rb") as stream:
                given = tomli.load(stream)
            is_hwave = given["mode"].get("mode") in input_spec.SOLVER_MODES
            with self.subTest(name=os.path.relpath(name, ROOT)):
                self.assertEqual(
                    _codes(given, "hwave" if is_hwave else "hwave_sc"), [])


if __name__ == "__main__":
    unittest.main()
