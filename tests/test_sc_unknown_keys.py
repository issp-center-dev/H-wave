"""hwave_sc refuses a misspelled or misplaced key of any table before it
reads a file, and reads a known key in any case (issues #335 and #376). A
misspelled interaction used to be left out of the calculation, and a
misspelled option replaced by its default, in silence."""

import glob
import os
import re
import shutil
import tempfile
import unittest

import hwave.sc as sc
from hwave import input_spec
from hwave.input_spec import InputError
from hwave.solver.eliashberg import input_keys
from tests.test_sc_non_so_refuses_so_archive import _write_two_orbital_non_so
from tests.test_sc_spin_orbital import (_count_warnings, _input, _quiet,
                                        _write_one_orbital)

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class TestKeys(unittest.TestCase):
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

    def _refused(self, key, inp):
        table = inp["file"]["input"]["interaction"]
        table[key] = table.pop("CoulombIntra")
        # no file may be read before the refusal
        table["Geometry"] = "missing.dat"
        with _quiet(), self.assertRaises(InputError) as cm:
            sc.calc_eliashberg(inp)
        self.assertIn(repr(key), str(cm.exception))
        return str(cm.exception)

    def test_unknown_key_is_refused(self):
        """Every entry: static and dynamic, bond, spin-orbital."""
        dynamic = {"frequency": "dynamic", "chi0q_mode": "flex"}
        for so, eli in ((False, {}), (False, dynamic), (True, {}), (True, dynamic),
                        (False, {"bond_channels": True}),
                        (False, dict(dynamic, bond_channels=True))):
            with self.subTest(so=so, eli=eli):
                self.assertIn("'CoulombIntra'",
                              self._refused("CoulombIntr", self._inp(so, **eli)))

    def test_real_space_names_are_refused(self):
        for key in ("Trans", "InterAll"):
            with self.subTest(key=key):
                self._refused(key, self._inp())

    def test_misspelled_options_are_refused(self):
        for so in (False, True):
            for table, key, nearest in (("eliashberg", "num_eigenvalue", "num_eigenvalues"),
                                        ("param", "filing", "filling")):
                with self.subTest(so=so, key=key):
                    inp = self._inp(so)
                    (inp if table == "eliashberg" else inp["mode"])[table][key] = 3
                    inp["file"]["input"]["interaction"]["Geometry"] = "missing.dat"
                    with _quiet(), self.assertRaisesRegex(
                            InputError, "'{}'.*'{}'".format(key, nearest)):
                        sc.calc_eliashberg(inp)

    def test_param_in_another_case(self):
        def run(**param):
            inp = self._inp()
            inp["mode"]["param"].update(param)
            with _count_warnings() as seen:
                return sc.calc_eliashberg(inp), [m for m in seen if "oeff_" in m]
        ref, _ = run()
        tail, hits = run(coeff_tail=1.0)
        self.assertEqual(hits, [])
        self.assertGreater(abs(tail - ref), 1e-3)
        other, hits = run(Coeff_Tail=1.0)
        self.assertEqual(hits, [])
        self.assertAlmostEqual(other, tail, delta=1e-9)

    def test_eliashberg_keys_in_any_case(self):
        for so in (False, True):
            with self.subTest(so=so), _quiet():
                ref = sc.calc_eliashberg(self._inp(so, sigma_shift=0.0))
                got = sc.calc_eliashberg(self._inp(so, Sigma_Shift=0.0))
                self.assertAlmostEqual(ref, got, delta=1e-9)

    def test_eliashberg_key_written_twice(self):
        """Refused before any file is read, at every entry."""
        from hwave.solver.eliashberg import bond_io, dynamic, dynamic_so
        for so, call in ((False, sc.calc_eliashberg), (False, dynamic.solve_dynamic),
                         (False, bond_io.solve_dynamic_bond),
                         (True, sc.calc_eliashberg), (True, dynamic_so.solve_dynamic_so)):
            with self.subTest(so=so, call=call.__name__):
                inp = self._inp(so, frequency="dynamic", chi0q_mode="flex", Frequency="static")
                inp["file"]["input"]["interaction"]["Geometry"] = "missing.dat"
                with _quiet(), self.assertRaisesRegex(
                        InputError, "'frequency', 'Frequency'"):
                    call(inp)


class TestNamesInTheText(unittest.TestCase):
    """The keys that the sources and the manual write as ``[section] key``
    exist: a message must not advise a key that is refused."""

    def test_names(self):
        known = {t: {k.lower() for k in input_spec.key_names(t)}
                 for t in ("eliashberg", "mode.param")}
        found = {t: set() for t in known}
        for top, ext in (("src", "py"), ("docs", "rst")):
            for path in glob.glob(os.path.join(_ROOT, top, "**", "*." + ext),
                                  recursive=True):
                with open(path, encoding="utf-8") as f:
                    text = f.read()
                for table in found:
                    found[table] |= set(re.findall(
                        re.escape("[" + table + "]")
                        + r"[` ]+([a-z0-9]+(?:_[a-z0-9]+)+)\b(?!_)", text))
        for table, names in found.items():
            with self.subTest(table=table):
                self.assertTrue(names)
                self.assertEqual(names - known[table], set())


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
        for run, extra in ((True, {}), (False, {"longitudinal_bond_pairing": "singlet",
                                          "longitudinal_bond_channels": True,
                                          "flex_hartree_fock": True})):
            with self.subTest(run_eliashberg=run), self.assertRaisesRegex(
                    ValueError, "max_iter must be an integer, got '50'"):
                tsweep.preflight({
                    "mode": {"mode": "FLEX", "calc_scheme": "general",
                             "param": dict(param, **extra)},
                    "file": {"input": files, "output": {}},
                    "eliashberg": {"solver_mode": "both", "max_iter": "50",
                                   "chi0q_mode": "calc"}}, {"run_eliashberg": run})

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
                                r"\[eliashberg\] num_eigenvalues must be (an integer|finite), got"):
                        call(inp)

    def test_in_process_pairing(self):
        from hwave.solver.eliashberg.bond_io import PairingControls
        for value in self.BAD:
            with self.subTest(value=value), self.assertRaisesRegex(
                    ValueError, r"\[eliashberg\] max_iter must be a positive integer"):
                PairingControls.from_param({"max_iter": value}, pairing_types=("singlet",))


if __name__ == "__main__":
    unittest.main()
