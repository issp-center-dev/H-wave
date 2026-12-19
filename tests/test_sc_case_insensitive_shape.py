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

import hwave.sc as sc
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


if __name__ == "__main__":
    unittest.main()
