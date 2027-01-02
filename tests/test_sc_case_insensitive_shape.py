"""hwave_sc reads ``CellShape`` / ``SubShape`` case-insensitively (#306).

The shared lookups of the static and dynamic hwave_sc paths (spin-orbital
and not) used the exact spelling, so a file writing ``cellshape`` /
``SUBSHAPE`` was read by one layer and missed by another. Every run below is made through the public entry with the mixed-case
spelling and must reproduce the canonical spelling's eigenvalue exactly.
"""

import os
import shutil
import tempfile
import unittest

from unittest import mock

import hwave.sc as sc
from hwave.input_spec import InputError
from hwave.solver.eliashberg import bond_io
from hwave.solver.eliashberg import dynamic as eliashberg_dynamic
from hwave.solver.eliashberg import dynamic_so
from hwave.solver.eliashberg import io as sc_io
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

    def test_shapes_of_different_length(self):
        """Missing entries are 1, also in the RPA run inside hwave_sc, which
        needs two shapes of the same length."""
        def chain(so, dynamic, cell, sub, out):
            inp = self._inp(so, dynamic, out)
            inp["mode"]["param"].update(CellShape=cell, SubShape=sub)
            if dynamic:
                inp["eliashberg"]["chi0q_mode"] = "calc"
            with _quiet():
                return sc.calc_eliashberg(inp)
        for so, dynamic, cell, sub in ((False, False, [4, 1], [1, 1, 1]),
                                       (False, False, [4, 1, 1], [1]),
                                       (True, False, [4], [1, 1]),
                                       (True, True, [4, 1], [1, 1, 1]),
                                       (True, True, 4, [1, 1, 1])):
            with self.subTest(so=so, dynamic=dynamic, cell=cell, sub=sub):
                self.assertAlmostEqual(
                    chain(so, dynamic, [4, 1, 1], [1, 1, 1], "chain_ref"),
                    chain(so, dynamic, cell, sub, "chain"), delta=1e-9)

    def test_two_spellings_are_refused(self):
        for so, call in ((False, sc.calc_eliashberg), (True, sc.calc_eliashberg),
                         (False, eliashberg_dynamic.solve_dynamic),
                         (True, dynamic_so.solve_dynamic_so),
                         (False, bond_io.solve_dynamic_bond)):
            inp = self._inp(so, True, "twice")
            inp["mode"]["param"]["cellshape"] = [2, 2, 1]
            with self.subTest(so=so, call=call.__name__), _quiet(), \
                    self.assertRaisesRegex(InputError, "'CellShape', 'cellshape'"):
                call(inp)


if __name__ == "__main__":
    unittest.main()
