"""hwave_sc reads ``CellShape`` / ``SubShape`` case-insensitively (#306).

Config keys are case-insensitive; the shared lookups of the static and
dynamic hwave_sc paths (spin-orbital and not) used the exact spelling, so a
file writing ``cellshape`` / ``SUBSHAPE`` was read by one layer and missed by
another. Every run below is made through the public entry with the mixed-case
spelling and must reproduce the canonical spelling's eigenvalue exactly.
"""

import os
import shutil
import tempfile
import unittest

from unittest import mock

import hwave.sc as sc
from hwave.solver.eliashberg import bond_io
from hwave.solver.eliashberg import dynamic as eliashberg_dynamic
from hwave.solver.eliashberg import dynamic_so
from hwave.solver.eliashberg import io as sc_io
from hwave.solver.eliashberg.config import canonicalize_shape_keys
from tests.test_sc_non_so_refuses_so_archive import _write_two_orbital_non_so
from tests.test_sc_spin_orbital import (_input, _quiet, _run_flex,
                                        _write_one_orbital)


def _respell(inp, cell="cellshape", sub="SUBSHAPE"):
    param = inp["mode"]["param"]
    param[cell] = param.pop("CellShape")
    param[sub] = param.pop("SubShape")
    return inp


class TestShapeKeysCaseInsensitive(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = tempfile.mkdtemp(prefix="sc_case_")
        cls.so_files = _write_one_orbital(cls.d)
        cls.so_flex = _run_flex(cls.d, cls.so_files, "so_flex", nmat=32)
        cls.n = os.path.join(cls.d, "nso")
        os.makedirs(cls.n)
        for f in ("geom.dat", "transfer.dat"):
            shutil.copy(os.path.join(cls.d, f), cls.n)
        cls.nso_files = _write_two_orbital_non_so(cls.n)
        cls.nso_flex = _run_flex(cls.n, cls.nso_files, "nso_flex", so=False,
                                 nmat=32)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.d, True)

    def _inp(self, so, dynamic, out):
        d, files, flex = ((self.d, self.so_files, self.so_flex) if so else
                          (self.n, self.nso_files, self.nso_flex))
        eli = {"solver_mode": "eigenvalue", "num_eigenvalues": 4}
        if dynamic:
            eli.update(frequency="dynamic", chi0q_mode="flex")
        else:
            eli["chi0q_mode"] = "calc"
        inp = _input(d, files, so, eli, nmat=32, out=out)
        inp["file"]["input"]["path_to_input"] = d
        inp["file"]["input"]["path_to_flex_output"] = flex
        if not so:
            inp["file"]["output"]["path_to_output"] = os.path.join(d, out)
        return inp

    def _same(self, so, dynamic, **spelling):
        tag = "{}{}".format("so" if so else "nso", "dyn" if dynamic else "sta")
        with _quiet():
            ref = sc.calc_eliashberg(self._inp(so, dynamic, tag + "_ref"))
            got = sc.calc_eliashberg(_respell(
                self._inp(so, dynamic, tag + "_mix"), **spelling))
        # equal up to the eigensolver's run-to-run noise (random start)
        self.assertAlmostEqual(ref, got, delta=1e-9)

    def test_static(self):
        self._same(False, False)

    def test_dynamic(self):
        self._same(False, True)

    def test_static_spin_orbital(self):
        self._same(True, False)

    def test_dynamic_spin_orbital(self):
        self._same(True, True)

    def test_other_spellings(self):
        self._same(False, False, cell="CELLSHAPE", sub="subshape")
        self._same(True, True, cell="Cellshape", sub="Subshape")

    def _direct(self, so, entry, **spelling):
        """The entry called directly (not through ``calc_eliashberg``) with
        mixed-case keys gives the canonical spelling's eigenvalue."""
        tag = "{}dir".format("so" if so else "nso")
        with _quiet():
            ref = entry(self._inp(so, True, tag + "_ref"))
            got = entry(_respell(self._inp(so, True, tag + "_mix"), **spelling))
        self.assertAlmostEqual(ref, got, delta=1e-9)

    def test_direct_solve_dynamic(self):
        self._direct(False, eliashberg_dynamic.solve_dynamic)

    def test_direct_solve_dynamic_so(self):
        self._direct(True, dynamic_so.solve_dynamic_so)

    def test_direct_solve_dynamic_bond(self):
        """solve_dynamic_bond reads the shape keys before anything else; a
        sentinel on the first file read shows it got past them."""
        inp = _respell(self._inp(False, True, "bonddir"))
        inp["eliashberg"]["bond_channels"] = True
        with _quiet(), mock.patch.object(
                sc_io, "_read_interaction_files",
                side_effect=RuntimeError("past the shape keys")):
            with self.assertRaisesRegex(RuntimeError, "past the shape keys"):
                bond_io.solve_dynamic_bond(inp)


class TestCanonicalizeShapeKeys(unittest.TestCase):
    @staticmethod
    def _inp(**param):
        return {"mode": {"mode": "RPA", "param": dict(T=0.1, **param)},
                "eliashberg": {}}

    def test_respells_and_keeps_other_keys(self):
        inp = self._inp(cellshape=[2, 2, 1], SUBSHAPE=[1, 1, 1], Nmat=8)
        out = canonicalize_shape_keys(inp)
        self.assertEqual(out["mode"]["param"], {
            "T": 0.1, "CellShape": [2, 2, 1], "SubShape": [1, 1, 1],
            "Nmat": 8})
        self.assertIs(out["eliashberg"], inp["eliashberg"])

    def test_duplicate_spellings_are_refused(self):
        for param in ({"CellShape": [2, 2, 1], "cellshape": [2, 2, 1]},
                      {"SubShape": [1, 1, 1], "SUBSHAPE": [1, 1, 1]}):
            with self.subTest(param=sorted(param)):
                with self.assertRaisesRegex(
                        ValueError, "more than once.*case-insensitive"):
                    canonicalize_shape_keys(self._inp(**param))

    def test_canonical_input_is_returned_as_is(self):
        inp = self._inp(CellShape=[2, 2, 1], SubShape=[1, 1, 1])
        self.assertIs(canonicalize_shape_keys(inp), inp)
        bare = {"x": 1}                  # no [mode.param] at all
        self.assertIs(canonicalize_shape_keys(bare), bare)

    def test_callers_dict_is_not_mutated(self):
        inp = self._inp(cellshape=[2, 2, 1])
        out = canonicalize_shape_keys(inp)
        self.assertIsNot(out, inp)
        self.assertEqual(sorted(inp["mode"]["param"]), ["T", "cellshape"])


if __name__ == "__main__":
    unittest.main()
