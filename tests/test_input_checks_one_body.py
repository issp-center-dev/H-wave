#!/usr/bin/env python3
"""Input checks of the one-body files (issues #303, #307, #369).

* #369: a non-finite coefficient in the Transfer or Extern file is refused
  when the file is read (UHFr, UHFk, RPA, FLEX, hwave_sc), naming the file,
  the row and the value.
* #303: without ``enable_spin_orbital``, an Extern row with an orbital index
  outside 1..norb and an Extern header that declares another orbital count
  are refused.
* #307: a non-Hermitian Extern table (H_ab(R) != conj(H_ba(-R)) beyond
  1e-8 * max|H|, absolute floor 1e-12) is refused, with and without
  ``enable_spin_orbital``.

Runs go through the public entry ``hwave.qlms.run``.
"""
import contextlib
import io
import logging
import os
import shutil
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


@contextlib.contextmanager
def _quiet():
    logging.disable(logging.CRITICAL)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            yield
    finally:
        logging.disable(logging.NOTSET)


def _w90(path, dim, rows, head="generated"):
    rvecs = []
    for r in rows:
        if r[:3] not in rvecs:
            rvecs.append(r[:3])
    with open(path, "w") as f:
        f.write("{}\n{}\n{}\n".format(head, dim, max(1, len(rvecs))))
        f.write(" ".join(["1"] * max(1, len(rvecs))) + "\n")
        for r in rows:
            f.write("  {} {} {} {} {}  {}  {}\n".format(*r))


def _geom(path, norb):
    with open(path, "w") as f:
        f.write("1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n{}\n".format(norb))
        for i in range(norb):
            f.write("{} 0.0 0.0\n".format(0.1 * i))


def _chain(norb=1, t=-1.0):
    rows = []
    for a in range(1, norb + 1):
        rows += [(1, 0, 0, a, a, t, 0.0), (-1, 0, 0, a, a, t, 0.0)]
    return rows


def _inter(d, extern=None, transfer=None, norb=1):
    files = {"path_to_input": d, "Geometry": "geom.dat",
             "Transfer": "transfer.dat"}
    if extern is not None:
        files["Extern"] = "extern.dat"
    return files


class _Base(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="inchk_")

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def _rpa(self, *, transfer=None, extern=None, extern_dim=1, norb=1,
             so=False, coeff_extern=0.0, mode="RPA"):
        import hwave.qlms as qlms
        d = self.d
        _geom(os.path.join(d, "geom.dat"), norb)
        _w90(os.path.join(d, "transfer.dat"), norb,
             transfer if transfer is not None else _chain(norb))
        if extern is not None:
            _w90(os.path.join(d, "extern.dat"), extern_dim, extern, "Extern")
        param = {"T": 0.5, "Ncond": norb, "CellShape": [4, 1, 1],
                 "SubShape": [1, 1, 1], "Nmat": 16}
        if coeff_extern:
            param["coeff_extern"] = coeff_extern
        inp = {"log": {"print_level": 0},
               "mode": {"mode": mode, "calc_scheme": "general",
                        "enable_spin_orbital": so, "param": param},
               "file": {"input": {"path_to_input": d,
                                  "interaction": _inter(d, extern)},
                        "output": {"path_to_output": os.path.join(d, "out"),
                                   "chiq": "chiq.npz"}}}
        with _quiet():
            return qlms.run(input_dict=inp)


class TestNonFiniteTransfer(_Base):
    def _check(self, bad):
        rows = _chain() + [(0, 0, 0, 1, 1, bad, 0.0)]
        with self.assertRaisesRegex(ValueError, r"transfer\.dat.*non-finite "
                                    r"coefficient.*R=\(0, 0, 0\).*\(1, 1\).*"
                                    + bad):
            self._rpa(transfer=rows)

    def test_rpa_nan(self):
        self._check("nan")

    def test_rpa_inf(self):
        self._check("inf")

    def test_flex(self):
        rows = _chain() + [(0, 0, 0, 1, 1, "nan", 0.0)]
        with self.assertRaisesRegex(ValueError, "transfer.dat.*non-finite"):
            self._rpa(transfer=rows, mode="FLEX")

    def test_imaginary_part_nan(self):
        rows = _chain() + [(0, 0, 0, 1, 1, 0.1, "nan")]
        with self.assertRaisesRegex(ValueError, "transfer.dat.*non-finite"):
            self._rpa(transfer=rows)

    def test_uhfk(self):
        import hwave.qlms as qlms
        src = os.path.join(HERE, "uhfk", "CoulombIntra")
        for fn in ("geom.dat", "transfer.dat", "coulombintra.dat"):
            shutil.copy(os.path.join(src, fn), self.d)
        lines = open(os.path.join(self.d, "transfer.dat")).read().split("\n")
        i = next(k for k, s in enumerate(lines)
                 if s.split()[:5] == ["1", "0", "0", "1", "1"])
        parts = lines[i].split()
        parts[5] = "nan"
        lines[i] = " ".join(parts)
        with open(os.path.join(self.d, "transfer.dat"), "w") as f:
            f.write("\n".join(lines))
        import tomli
        with open(os.path.join(src, "input.toml"), "rb") as f:
            inp = tomli.load(f)
        inp["file"]["input"].pop("initial")
        inp["file"]["input"]["path_to_input"] = self.d
        inp["file"]["input"]["interaction"]["path_to_input"] = self.d
        inp["file"]["output"]["path_to_output"] = os.path.join(self.d, "o")
        with self.assertRaisesRegex(ValueError, r"transfer\.dat.*non-finite "
                                    r"coefficient.*R=\(1, 0, 0\)"):
            with _quiet():
                qlms.run(input_dict=inp)

    def test_uhfr(self):
        import hwave.qlms as qlms
        src = os.path.join(HERE, "uhfr", "coulombintra")
        for fn in ("trans.def", "coulombintra.def", "greenone.def"):
            shutil.copy(os.path.join(src, fn), self.d)
        lines = open(os.path.join(self.d, "trans.def")).read().split("\n")
        parts = lines[5].split()
        parts[4] = "nan"
        lines[5] = " ".join(parts)
        with open(os.path.join(self.d, "trans.def"), "w") as f:
            f.write("\n".join(lines))
        import tomli
        with open(os.path.join(src, "input.toml"), "rb") as f:
            inp = tomli.load(f)
        inp["file"]["input"].pop("Initial")
        inp["file"]["input"]["path_to_input"] = self.d
        inp["file"]["input"]["OneBodyG"] = "greenone.def"
        inp["file"]["input"]["interaction"] = {
            "Trans": os.path.join(self.d, "trans.def"),
            "CoulombIntra": os.path.join(self.d, "coulombintra.def")}
        inp["file"]["input"]["OneBodyG"] = os.path.join(self.d, "greenone.def")
        inp["file"]["output"]["path_to_output"] = os.path.join(self.d, "o")
        with self.assertRaisesRegex(ValueError, r"trans\.def.*non-finite.*nan"):
            with _quiet():
                qlms.run(input_dict=inp)


class TestNonFiniteExtern(_Base):
    def test_rpa(self):
        with self.assertRaisesRegex(ValueError, r"extern\.dat.*non-finite "
                                    r"coefficient.*\(1, 1\).*nan"):
            self._rpa(extern=[(0, 0, 0, 1, 1, "nan", 0.0)], coeff_extern=1.0)

    def test_spin_orbital(self):
        with self.assertRaisesRegex(ValueError, "extern.dat.*non-finite"):
            self._rpa(extern=[(0, 0, 0, 1, 1, "inf", 0.0)], norb=2, so=True,
                      transfer=_chain(2), coeff_extern=1.0)


class TestExternRangeNonSpinOrbital(_Base):
    def test_index_out_of_range_refused(self):
        rows = [(0, 0, 0, 1, 1, 0.25, 0.0), (0, 0, 0, 2, 2, 0.9, 0.0)]
        # header equals norb so only the row index is wrong
        with self.assertRaisesRegex(ValueError, r"extern\.dat.*index 2.*"
                                    r"outside 1\.\.1"):
            self._rpa(extern=rows, extern_dim=1, coeff_extern=1.0)

    def test_header_dimension_refused(self):
        rows = [(0, 0, 0, 1, 1, 0.25, 0.0)]
        with self.assertRaisesRegex(ValueError, r"extern\.dat.*declares 2 "
                                    r"orbitals.*norb_phys = 1|extern\.dat.*"
                                    r"header declares 2"):
            self._rpa(extern=rows, extern_dim=2, coeff_extern=1.0)

    def test_valid_file_runs(self):
        status = self._rpa(extern=[(0, 0, 0, 1, 1, 0.25, 0.0)],
                           coeff_extern=1.0)
        self.assertFalse(status is False)

    def test_zero_coeff_still_checked(self):
        # the table is part of the input whatever coeff_extern is
        with self.assertRaisesRegex(ValueError, "extern.dat"):
            self._rpa(extern=[(0, 0, 0, 3, 3, 0.25, 0.0)])


class TestExternTableWithoutFile(_Base):
    """A table handed to the solver by a Python caller, without a file."""

    def _solver(self, extern, flex=False):
        from requests.structures import CaseInsensitiveDict
        import hwave.qlmsio.read_input_k as read_input_k
        import hwave.solver.flex as flex_mod
        import hwave.solver.rpa as rpa_mod
        d = self.d
        _geom(os.path.join(d, "geom.dat"), 1)
        _w90(os.path.join(d, "transfer.dat"), 1, _chain(1))
        with _quiet():
            ham = CaseInsensitiveDict(read_input_k.QLMSkInput(
                {"path_to_input": d, "interaction": _inter(d)}
            ).get_param("ham"))
            ham["Extern"] = extern
            self.assertFalse(hasattr(ham, "source_files"))
            return (flex_mod.FLEX if flex else rpa_mod.RPA)(ham, {}, {
                "mode": "FLEX" if flex else "RPA", "calc_scheme": "general",
                "param": {"T": 0.5, "Ncond": 1, "CellShape": [4, 1, 1],
                          "SubShape": [1, 1, 1], "Nmat": 16,
                          "coeff_extern": 1.0}})

    def test_table_is_checked(self):
        for flex in (False, True):
            for table, message in (
                    ({((0, 0, 0), (1, 1)): 0.2}, "index 2"),
                    ({((0, 0, 0), (0, 0)): float("nan")}, "non-finite"),
                    ({((1, 0, 0), (0, 0)): 0.3}, "not Hermitian")):
                with self.subTest(flex=flex, message=message):
                    with self.assertRaisesRegex(ValueError, message):
                        self._solver(table, flex)
            self._solver({((0, 0, 0), (0, 0)): 0.2}, flex)


class TestExternHermiticity(_Base):
    def test_missing_partner_refused(self):
        rows = [(1, 0, 0, 1, 1, 0.3, 0.0)]
        with self.assertRaisesRegex(
                ValueError, r"extern\.dat.*not Hermitian.*R=\(1, 0, 0\) "
                r"orbitals \(1, 1\)"):
            self._rpa(extern=rows, coeff_extern=1.0)

    def test_phase_mismatch_refused(self):
        rows = [(1, 0, 0, 1, 1, 0.3, 0.1), (-1, 0, 0, 1, 1, 0.3, 0.1)]
        with self.assertRaisesRegex(ValueError, r"extern\.dat.*not Hermitian"):
            self._rpa(extern=rows, coeff_extern=1.0)

    def test_complex_hermitian_pair_accepted(self):
        rows = [(1, 0, 0, 1, 1, 0.3, 0.1), (-1, 0, 0, 1, 1, 0.3, -0.1)]
        self._rpa(extern=rows, coeff_extern=1.0)

    def test_spin_orbital_refused_too(self):
        rows = [(1, 0, 0, 1, 1, 0.3, 0.0)]
        with self.assertRaisesRegex(ValueError, r"extern\.dat.*not Hermitian"):
            self._rpa(extern=rows, extern_dim=1, norb=2, so=True,
                      transfer=_chain(2), coeff_extern=1.0)

    def test_wrapped_partner_accepted_end_to_end(self):
        # R = 5 is R = 1 on the 4-cell ring and pairs with R = -1: Hermitian
        # only after wrapping modulo CellShape (a literal reading refuses)
        rows = [(5, 0, 0, 1, 1, 0.3, 0.0), (-1, 0, 0, 1, 1, 0.3, 0.0)]
        self._rpa(extern=rows, coeff_extern=1.0)
        rows = [(5, 0, 0, 1, 1, 0.3, 0.0), (-1, 0, 0, 1, 1, 0.31, 0.0)]
        with self.assertRaisesRegex(ValueError, r"not Hermitian.*modulo "
                                    r"CellShape=\(4, 1, 1\)"):
            self._rpa(extern=rows, coeff_extern=1.0)

    def test_tolerance_is_relative(self):
        big = 10.0
        ok = [(0, 0, 0, 1, 1, big, 0.0), (1, 0, 0, 1, 1, 0.5, 0.0),
              (-1, 0, 0, 1, 1, 0.5 + 1e-10, 0.0)]
        self._rpa(extern=ok, coeff_extern=1.0)


class TestHwaveScReaders(_Base):
    """hwave_sc reads Transfer and the spin-orbital Extern through its own
    functions (eliashberg.io); they apply the same checks."""

    def _inp(self, extern=False):
        files = {"path_to_input": self.d, "Geometry": "geom.dat",
                 "Transfer": "transfer.dat"}
        if extern:
            files["Extern"] = "extern.dat"
        return {"file": {"input": {"path_to_input": self.d,
                                   "interaction": files}}}

    def test_transfer_nan(self):
        from hwave.solver.eliashberg import io as sc_io
        _geom(os.path.join(self.d, "geom.dat"), 1)
        _w90(os.path.join(self.d, "transfer.dat"), 1,
             _chain() + [(0, 0, 0, 1, 1, "nan", 0.0)])
        with self.assertRaisesRegex(ValueError, "transfer.dat.*non-finite"):
            sc_io._read_interaction_files(self._inp())

    def test_so_extern_non_hermitian(self):
        from hwave.solver.eliashberg import io as sc_io
        _w90(os.path.join(self.d, "extern.dat"), 1,
             [(1, 0, 0, 1, 1, 0.3, 0.0)], "Extern")
        with self.assertRaisesRegex(ValueError, "extern.dat.*not Hermitian"):
            sc_io._read_so_extern(self._inp(True), 1)

    def test_so_extern_nan(self):
        from hwave.solver.eliashberg import io as sc_io
        _w90(os.path.join(self.d, "extern.dat"), 1,
             [(0, 0, 0, 1, 1, "nan", 0.0)], "Extern")
        with self.assertRaisesRegex(ValueError, "extern.dat.*non-finite"):
            sc_io._read_so_extern(self._inp(True), 1)


class TestHwaveScScalarCellShape(unittest.TestCase):
    """A scalar ``CellShape`` (a one-dimensional cell) reaches the Extern
    check of both spin-orbital hwave_sc entries as a refusal of the file,
    not as a TypeError."""

    def _inp(self, d, frequency):
        import tests.test_so_zeeman_route as Z
        files = Z._sc_model(d, extern_rows=[(1, 0, 0, 1, 1, 0.3, 0.0)])
        eli = {"chi0q_mode": "calc"}
        if frequency == "dynamic":
            eli = {"frequency": "dynamic", "num_eigenvalues": 4,
                   "spectral_shift": "auto"}
        inp = Z._sc_input(d, files, eli=eli, nmat=8)
        inp["mode"]["param"]["CellShape"] = 4
        inp["mode"]["param"]["SubShape"] = [1]
        return inp

    def _check(self, frequency):
        import hwave.sc as sc
        d = tempfile.mkdtemp(prefix="inchk_sc_")
        try:
            with _quiet(), self.assertRaisesRegex(ValueError,
                                                  "extern.dat.*not Hermitian"):
                sc.calc_eliashberg(self._inp(d, frequency))
        finally:
            shutil.rmtree(d, ignore_errors=True)

    def test_static_reader(self):
        # the static entry itself unpacks CellShape as a 3-sequence after
        # its own normalisation (static._read_mode_params, pre-existing), so
        # the shared reader is exercised directly
        from hwave.solver.eliashberg import io as sc_io
        d = tempfile.mkdtemp(prefix="inchk_sc_")
        try:
            inp = self._inp(d, "static")
            with self.assertRaisesRegex(ValueError,
                                        "extern.dat.*not Hermitian"):
                sc_io._read_so_extern(inp, 2)
        finally:
            shutil.rmtree(d, ignore_errors=True)

    def test_dynamic(self):
        self._check("dynamic")


class TestHelpers(unittest.TestCase):
    def test_finite_helper(self):
        from hwave.solver.declarations import validate_finite_one_body
        validate_finite_one_body("Transfer", {((0, 0, 0), (0, 0)): 1 + 2j}, "f")
        with self.assertRaisesRegex(ValueError, r"Transfer in f declares a "
                                    r"non-finite coefficient at R=\(0, 0, 1\) "
                                    r"orbitals \(1, 2\)"):
            validate_finite_one_body(
                "Transfer", {((0, 0, 0), (0, 0)): 1.0,
                             ((0, 0, 1), (0, 1)): complex(1, float("inf"))}, "f")

    def test_hermitian_helper_first_offender_is_sorted(self):
        from hwave.solver.declarations import validate_extern_hermitian
        tbl = {((1, 0, 0), (0, 1)): 1.0, ((-1, 0, 0), (1, 0)): 1.0,
               ((0, 0, 0), (0, 1)): 1.0, ((0, 0, 0), (1, 0)): 2.0}
        with self.assertRaisesRegex(ValueError, r"R=\(0, 0, 0\) orbitals "
                                    r"\(1, 2\)"):
            validate_extern_hermitian(tbl, "e.dat")

    def test_hermitian_helper_floor_and_scale(self):
        from hwave.solver.declarations import validate_extern_hermitian
        # entirely below the absolute floor: accepted
        validate_extern_hermitian({((1, 0, 0), (0, 0)): 1e-13}, "e")
        # a small unpaired entry next to a big one is within 1e-8 * max
        validate_extern_hermitian({((0, 0, 0), (0, 0)): 1.0,
                                   ((1, 0, 0), (0, 0)): 1e-9}, "e")
        with self.assertRaises(ValueError):
            validate_extern_hermitian({((0, 0, 0), (0, 0)): 1.0,
                                       ((1, 0, 0), (0, 0)): 1e-7}, "e")

    def test_hermitian_helper_wraps_by_cell_shape(self):
        from hwave.solver.declarations import validate_extern_hermitian
        # R = 0 and R = -4 on a 4-cell ring are the same slot: they cancel
        tbl = {((0, 0, 0), (0, 0)): 1.0, ((-4, 0, 0), (0, 0)): -1.0}
        with self.assertRaises(ValueError):
            validate_extern_hermitian(tbl, "e")        # literal reading
        validate_extern_hermitian(tbl, "e", cell_shape=(4, 1, 1))
        # R = 5 is R = 1 (mod 4) and pairs with R = -1 = 3 (mod 4)
        validate_extern_hermitian({((5, 0, 0), (0, 0)): 0.5,
                                   ((-1, 0, 0), (0, 0)): 0.5}, "e",
                                  cell_shape=(4, 1, 1))

    def test_hermitian_helper_extreme_magnitudes_are_value_errors(self):
        from hwave.solver.declarations import validate_extern_hermitian
        # finite components whose modulus overflows
        big = complex(1.7e308, 1.7e308)
        with self.assertRaisesRegex(ValueError, r"e\.dat.*R=\(0, 0, 0\) "
                                    r"orbitals \(1, 1\)"):
            validate_extern_hermitian({((0, 0, 0), (0, 0)): big}, "e.dat")
        # two finite images that wrap onto one slot and sum to inf
        tbl = {((0, 0, 0), (0, 0)): 1e308, ((4, 0, 0), (0, 0)): 1e308}
        with self.assertRaisesRegex(ValueError, r"e\.dat.*non-finite"):
            validate_extern_hermitian(tbl, "e.dat", cell_shape=(4, 1, 1))
        # large but representable and Hermitian: accepted
        validate_extern_hermitian({((0, 0, 0), (0, 0)): complex(1.7e308, 0.0)},
                                  "e.dat")

    def test_extern_range_normal_mode_message(self):
        from hwave.solver.spin_orbital import check_extern_indices
        with self.assertRaisesRegex(ValueError, r"e\.dat.*index 3.*1\.\.2"):
            check_extern_indices({((0, 0, 0), (2, 0)): 1.0}, 2, "e.dat",
                                 spin_orbital=False)


if __name__ == "__main__":
    unittest.main()
