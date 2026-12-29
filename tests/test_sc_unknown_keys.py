"""hwave_sc refuses an unknown ``[file.input.interaction]`` key and reports
the ``[eliashberg]`` / ``[mode]`` / ``[mode.param]`` keys to correct
(issue #335). A misspelled interaction used to be left out of the
calculation, and a misspelled option replaced by its default, in silence."""

import ast
import glob
import os
import re
import shutil
import tempfile
import unittest
from unittest import mock

import tomli
from requests.structures import CaseInsensitiveDict

import hwave.sc as sc
from hwave.qlms import MODE_TABLE_KEYS
from hwave.qlmsio.keys import KSPACE_KEYS
from hwave.solver.eliashberg import io as sc_io
from hwave.solver.eliashberg import input_keys
from hwave.solver.eliashberg.input_keys import unused_key_messages
from tests.test_sc_non_so_refuses_so_archive import _write_two_orbital_non_so
from tests.test_sc_spin_orbital import (_count_warnings, _input, _quiet,
                                        _write_one_orbital)

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_HEAD = "Configuration keys to correct for hwave_sc"


class TestInteractionKeys(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = tempfile.mkdtemp(prefix="sc_keys_")
        cls.so_files = _write_one_orbital(cls.d)
        cls.n = os.path.join(cls.d, "nso")
        os.makedirs(cls.n)
        for f in ("geom.dat", "transfer.dat"):
            shutil.copy(os.path.join(cls.d, f), cls.n)
        cls.nso_files = _write_two_orbital_non_so(cls.n)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.d, True)

    def _inp(self, so=False, **eli):
        eli = dict({"solver_mode": "eigenvalue", "num_eigenvalues": 2,
                    "chi0q_mode": "calc"}, **eli)
        return _input(self.d if so else self.n,
                      self.so_files if so else self.nso_files, so, eli, nmat=16)

    def _refused(self, key, inp, call=sc.calc_eliashberg):
        table = inp["file"]["input"]["interaction"]
        table[key] = table.pop("CoulombIntra")
        # no file may be read before the refusal
        table["Geometry"] = "missing.dat"
        with _quiet(), self.assertRaises(ValueError) as cm:
            call(inp)
        self.assertIn("unknown key(s): {!r}".format(key), str(cm.exception))
        self.assertIn("CoulombIntra", str(cm.exception))

    def test_unknown_key_is_refused(self):
        """Every entry: static and dynamic, bond, spin-orbital."""
        dynamic = {"frequency": "dynamic", "chi0q_mode": "flex"}
        for so, eli in ((False, {}), (False, dynamic), (True, {}), (True, dynamic),
                        (False, {"bond_channels": True}),
                        (False, dict(dynamic, bond_channels=True))):
            with self.subTest(so=so, eli=eli):
                self._refused("CoulombIntr", self._inp(so, **eli))

    def test_reader_refuses_it_too(self):
        self._refused("CoulombIntr", self._inp(), sc_io._read_interaction_files)

    def test_real_space_names_are_refused(self):
        for key in ("Trans", "InterAll"):
            with self.subTest(key=key):
                self._refused(key, self._inp())

    def test_known_keys_in_any_case(self):
        input_keys.check_interaction_keys({k.lower(): "" for k in KSPACE_KEYS})
        input_keys.check_interaction_keys({k.upper(): "" for k in KSPACE_KEYS})
        input_keys.check_interaction_keys(None)

    def test_run_warns_and_keeps_the_result(self):
        for so in (False, True):
            with self.subTest(so=so):
                with _count_warnings() as clean:
                    ref = sc.calc_eliashberg(self._inp(so))
                inp = self._inp(so, num_eigenvalue=3)
                inp["mode"]["param"]["filing"] = 0.1
                with _count_warnings() as seen:
                    got = sc.calc_eliashberg(inp)
                self.assertAlmostEqual(ref, got, delta=1e-9)
                self.assertFalse([m for m in clean if _HEAD in m])
                hits = [m for m in seen if _HEAD in m]
                self.assertEqual(len(hits), 1)
                self.assertIn("[eliashberg] unknown key(s): 'num_eigenvalue'.", hits[0])
                self.assertIn("[mode.param] unknown key(s): 'filing'.", hits[0])


    def test_param_in_another_case(self):
        """The chi0q calculation reads the key, hwave_sc does not: the
        message says so, and does not call the key unused."""
        def run(**param):
            inp = self._inp()
            inp["mode"]["param"].update(param)
            with _count_warnings() as seen:
                return sc.calc_eliashberg(inp), [m for m in seen if _HEAD in m]
        ref, _ = run()
        tail, hits = run(coeff_tail=1.0)
        self.assertEqual(hits, [])
        self.assertGreater(abs(tail - ref), 1e-3)
        other, hits = run(Coeff_Tail=1.0)
        self.assertAlmostEqual(other, tail, delta=1e-9)
        self.assertIn("ignores case and may use it. Write 'coeff_tail' only", hits[0])

    def test_eliashberg_keys_in_any_case(self):
        for so in (False, True):
            with self.subTest(so=so), _count_warnings() as seen:
                ref = sc.calc_eliashberg(self._inp(so, sigma_shift=0.0))
                got = sc.calc_eliashberg(self._inp(so, Sigma_Shift=0.0))
                self.assertAlmostEqual(ref, got, delta=1e-9)
                self.assertFalse([m for m in seen if _HEAD in m])

    def test_eliashberg_key_written_twice(self):
        """Refused before any file is read, at every entry that reads the
        table outside spin-orbital mode."""
        from hwave.solver.eliashberg import bond_io, dynamic
        for call in (sc.calc_eliashberg, dynamic.solve_dynamic,
                     bond_io.solve_dynamic_bond):
            with self.subTest(call=call.__name__):
                inp = self._inp(frequency="dynamic", chi0q_mode="flex", Frequency="static")
                inp["file"]["input"]["interaction"]["Geometry"] = "missing.dat"
                with _quiet(), self.assertRaisesRegex(
                        ValueError, r"\[eliashberg\] frequency is given more than once"):
                    call(inp)

    def test_spin_orbital_frequency_written_twice(self):
        """Spin-orbital mode uses the last spelling, for the choice of the
        solver too: the static run is not handed to a dynamic solver that
        ignores the spin-orbital coupling."""
        from hwave.solver.eliashberg import bond_io, dynamic, dynamic_so
        with _quiet():
            ref = sc.calc_eliashberg(self._inp(True, frequency="static"))
            with mock.patch.object(dynamic, "solve_dynamic", side_effect=AssertionError), \
                    mock.patch.object(dynamic_so, "solve_dynamic_so",
                                      side_effect=AssertionError), \
                    mock.patch.object(bond_io, "solve_dynamic_bond",
                                      side_effect=AssertionError):
                got = sc.calc_eliashberg(
                    self._inp(True, frequency="dynamic", Frequency="static"))
            self.assertAlmostEqual(ref, got, delta=1e-9)
            with mock.patch.object(dynamic_so, "solve_dynamic_so", return_value=1.5):
                self.assertEqual(sc.calc_eliashberg(self._inp(
                    True, chi0q_mode="flex", frequency="static",
                    Frequency="dynamic")), 1.5)


class TestUnusedKeyMessages(unittest.TestCase):
    @staticmethod
    def _messages(mode=(), param=(), eli=()):
        return unused_key_messages(
            {"mode": dict(mode, param=dict(param)), "eliashberg": dict(eli)})

    def test_known_keys_give_no_message(self):
        self.assertEqual(self._messages(
            mode={"mode": "SC", "Enable_Spin_Orbital": False},
            param=dict.fromkeys(input_keys.PARAM_KEYS),
            eli=dict.fromkeys(input_keys.ELIASHBERG_KEYS)), [])
        self.assertEqual(unused_key_messages({}), [])

    def test_eliashberg_case(self):
        """Read in any case; the table is renamed without touching the
        caller's, and an unknown key is kept for the report."""
        eli = {"Alpha": 0.5, "G2_tail": True, "alhpa": 1, "gap": 2}
        found = self._messages(eli=eli)
        self.assertEqual(found, ["[eliashberg] unknown key(s): 'alhpa', 'gap'."])
        inp = {"mode": {}, "eliashberg": eli}
        out = input_keys.canonicalize_eliashberg_keys(inp)
        self.assertEqual(out["eliashberg"],
                         {"alpha": 0.5, "g2_tail": True, "alhpa": 1, "gap": 2})
        self.assertIn("Alpha", inp["eliashberg"])
        self.assertIs(input_keys.canonicalize_eliashberg_keys(out), out)
        self.assertEqual(input_keys.canonicalize_eliashberg_keys({}), {})
        table = input_keys.canonicalize_eliashberg_table(CaseInsensitiveDict(eli))
        self.assertEqual(table, out["eliashberg"])

    def test_param_case(self):
        param = {"t": 0.1, "nmat": 8, "Filling": 0.5, "MU": 0.0, "Coeff_Tail": 0.0,
                 "cellshape": [1, 1, 1], "mix": 0.5}
        found = self._messages(param=param)
        self.assertEqual(len(found), 5)
        for text, key, name in zip(found, param,
                                   ("T", "Nmat", "filling", "mu", "coeff_tail")):
            self.assertIn("{!r}: hwave_sc looks up {!r}".format(key, name), text)

    def test_case_insensitive_mappings_find_every_case(self):
        inp = {"mode": {"param": CaseInsensitiveDict({"nmat": 8})},
               "eliashberg": CaseInsensitiveDict({"Alpha": 0.5})}
        self.assertEqual(unused_key_messages(inp), [])
        inp["eliashberg"]["alhpa"] = 0.5
        self.assertEqual(len(unused_key_messages(inp)), 1)

    def test_misplaced_mode_keys(self):
        found = self._messages(mode={"T": 0.1}, param={"enable_spin_orbital": True})
        self.assertEqual(len(found), 2)
        self.assertIn("[mode] 'T'", found[0])
        self.assertIn("read from [mode], not from [mode.param]", found[1])

    def test_shipped_inputs(self):
        """No tutorial or sample input is reported."""
        files = [f for top in ("docs", "sample")
                 for f in glob.glob(os.path.join(_ROOT, top, "**", "*.toml"),
                                    recursive=True)]
        checked = 0
        for path in files:
            with open(path, "rb") as f:
                inp = tomli.load(f)
            if "eliashberg" in inp:
                checked += 1
                self.assertEqual(unused_key_messages(inp), [], path)
        self.assertGreater(checked, 0)


def _reads(paths, tables, helpers=()):
    """The string keys read from a table named in ``tables`` (``t["k"]``,
    ``t.get("k")``, ``"k" in t``; a table is a name, an attribute, or the
    key it was looked up under) or through a function in ``helpers``."""
    def name(node):
        if isinstance(node, ast.Name):
            return node.id
        if isinstance(node, ast.Attribute):
            return node.attr
        if isinstance(node, ast.Subscript):
            return name(node.slice)
        if isinstance(node, ast.Constant):
            return node.value
        if isinstance(node, ast.BoolOp):
            return name(node.values[0])
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Attribute) and node.func.attr == "get":
                return name(node.args[0])
            return name(node.args[0]) if node.args else None
        return None

    found = set()
    for path in paths:
        with open(path, encoding="utf-8") as f:
            tree = ast.parse(f.read())
        for node in ast.walk(tree):
            keys = ()
            if isinstance(node, ast.Subscript) and name(node.value) in tables:
                keys = (node.slice,)
            elif isinstance(node, ast.Compare) and isinstance(
                    node.ops[0], (ast.In, ast.NotIn)) and name(
                        node.comparators[0]) in tables:
                keys = (node.left,)
            elif isinstance(node, ast.Call):
                if (isinstance(node.func, ast.Attribute) and node.func.attr == "get"
                        and name(node.func.value) in tables):
                    keys = node.args[:1]
                elif name(node.func) in helpers:
                    keys = node.args[:2]
            found |= {k.value for k in keys
                      if isinstance(k, ast.Constant) and isinstance(k.value, str)}
    return found


class TestKeyListsMatchTheSources(unittest.TestCase):
    """A key the code reads or the manual names must be in the lists: a key
    missing there would be reported as unknown although it works."""

    @staticmethod
    def _sources(*patterns):
        return sorted(f for p in patterns for f in glob.glob(
            os.path.join(_ROOT, "src", "hwave", "solver", p)))

    @staticmethod
    def _named(section):
        """The ``[section] some_key`` mentions of the sources and the manual."""
        found = set()
        for top, ext in (("src", "py"), ("docs", "rst")):
            for path in glob.glob(os.path.join(_ROOT, top, "**", "*." + ext),
                                  recursive=True):
                with open(path, encoding="utf-8") as f:
                    found |= set(re.findall(
                        re.escape(section) + r"[` ]+([a-z0-9]+(?:_[a-z0-9]+)+)\b(?!_)",
                        f.read()))
        return found

    def test_eliashberg(self):
        read = _reads(self._sources("eliashberg/*.py", "so_pairing.py"),
                      {"eli", "eli_param", "eli_raw", "eliashberg", "p"},
                      {"_bond_bool_option", "_bond_int_option", "_bond_float_option",
                       "_pos_int", "_pos_float", "_bool", "_fft_workers"})
        # read in a loop over their names (config.py), which _reads cannot see
        read |= {"bond_precondition_atol", "bond_precondition_rtol"}
        self.assertEqual(read, set(input_keys.ELIASHBERG_KEYS))
        self.assertEqual(self._named("[eliashberg]") - set(input_keys.ELIASHBERG_KEYS),
                         set())

    def test_mode_param(self):
        read = _reads(self._sources("*.py", "eliashberg/*.py"),
                      {"param_mod", "mode_param", "param"})
        # check_mode_tables reports the [mode] keys (flag_fock is read there)
        known = {k.lower() for k in input_keys.PARAM_KEYS + MODE_TABLE_KEYS}
        self.assertGreater(len(read), 35)
        self.assertEqual({k for k in read if k.lower() not in known}, set())
        self.assertEqual(self._named("[mode.param]") - known, set())

    def test_no_stale_entry(self):
        """Every listed key occurs as a string in the solvers."""
        text = ""
        for path in self._sources("*.py", "eliashberg/*.py"):
            if not path.endswith("input_keys.py"):
                with open(path, encoding="utf-8") as f:
                    text += f.read()
        for key in input_keys.ELIASHBERG_KEYS + input_keys.PARAM_KEYS:
            self.assertRegex(text, r"[\"']{}[\"']".format(re.escape(key)))


class TestMaxIter(unittest.TestCase):
    """``[eliashberg] max_iter`` that is not an integer is refused by name before any file
    is read; a quoted number used to fail in the iteration loop only (issue #457)."""

    BAD = ("50", "many", 1.5, True, float("nan"), float("inf"), [50])

    def test_values(self):
        read = input_keys.read_max_iter
        for table, want in ((None, 1000), ({}, 1000), ({"max_iter": 0}, 0),
                            ({"Max_Iter": 50}, 50), ({"max_iter": 50.0}, 50)):
            with self.subTest(table=table):
                self.assertEqual(read(table), want)
                self.assertIs(type(read(table)), int)
        for value in self.BAD:
            with self.subTest(value=value), \
                    self.assertRaisesRegex(ValueError, "max_iter must be an integer, got"):
                read({"max_iter": value})

    def test_entries_refuse_before_reading(self):
        from hwave import tsweep
        from hwave.solver.eliashberg import dynamic
        param = {"T": 1.0, "CellShape": [2, 2, 1], "SubShape": [1, 1, 1], "Nmat": 16,
                 "filling": 0.5}
        files = {"path_to_input": "missing",
                 "interaction": {"path_to_input": "missing", "Geometry": "missing.dat",
                                 "Transfer": "missing.dat"}}
        for so in (False, True):
            for call, frequency in ((sc.calc_eliashberg, "static"),
                                    (sc.calc_eliashberg, "dynamic"),
                                    (dynamic.solve_dynamic, "dynamic")):
                eli = {"solver_mode": "iteration", "frequency": frequency,
                       "chi0q_mode": "calc" if frequency == "static" else "flex",
                       "max_iter": "50"}
                inp = {"mode": {"mode": "FLEX", "enable_spin_orbital": so, "param": param},
                       "file": {"input": files, "output": {}}, "eliashberg": eli}
                with self.subTest(so=so, entry=call.__name__, frequency=frequency), _quiet(), \
                        self.assertRaisesRegex(
                            ValueError, r"\[eliashberg\] max_iter must be an integer, got '50'"):
                    call(inp)
        for run, extra in ((True, {}), (False, {"longitudinal_bond_pairing": "singlet"})):
            with self.subTest(run_eliashberg=run), self.assertRaisesRegex(
                    ValueError, "max_iter must be an integer, got '50'"):
                tsweep.preflight({"mode": {"param": dict(param, **extra)}, "eliashberg": {
                    "solver_mode": "both", "max_iter": "50"}}, {"run_eliashberg": run})

    def test_num_eigenvalues(self):
        """``num_eigenvalues`` follows the same rule."""
        from hwave.solver.eliashberg import dynamic
        read = input_keys.read_num_eigenvalues
        for table, want in ((None, 10), ({}, 10), ({"Num_Eigenvalues": 4}, 4),
                            ({"num_eigenvalues": 4.0}, 4)):
            with self.subTest(table=table):
                self.assertEqual(read(table), want)
                self.assertIs(type(read(table)), int)
        for value in self.BAD:
            for so in (False, True):
                for call, frequency in ((sc.calc_eliashberg, "static"),
                                        (sc.calc_eliashberg, "dynamic"),
                                        (dynamic.solve_dynamic, "dynamic")):
                    inp = {"mode": {"mode": "FLEX", "enable_spin_orbital": so,
                                    "param": {"T": 1.0, "CellShape": [2, 2, 1],
                                              "SubShape": [1, 1, 1], "Nmat": 16,
                                              "filling": 0.5}},
                           "file": {"input": {"path_to_input": "missing", "interaction": {
                               "path_to_input": "missing", "Geometry": "missing.dat",
                               "Transfer": "missing.dat"}}, "output": {}},
                           "eliashberg": {"frequency": frequency, "num_eigenvalues": value,
                                          "chi0q_mode": ("calc" if frequency == "static"
                                                         else "flex")}}
                    with self.subTest(value=value, so=so, entry=call.__name__,
                                      frequency=frequency), _quiet(), \
                            self.assertRaisesRegex(
                                ValueError,
                                r"\[eliashberg\] num_eigenvalues must be an integer, got"):
                        call(inp)

    def test_in_process_pairing(self):
        from hwave.solver.eliashberg.bond_io import PairingControls
        for value in self.BAD:
            with self.subTest(value=value), self.assertRaisesRegex(
                    ValueError, r"\[eliashberg\] max_iter must be a positive integer"):
                PairingControls.from_param({"max_iter": value}, pairing_types=("singlet",))


if __name__ == "__main__":
    unittest.main()
