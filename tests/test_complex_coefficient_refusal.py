"""Complex two-body coefficients at the solver boundary (issue #378).

For CoulombInter, Hund, Ising, Exchange, PairLift (and the aggregate
Coulomb table, whose off-diagonal rows are CoulombInter rows) the
Hartree-Fock kernel keeps a declared complex coefficient and builds a
potential that is not Hermitian, with or without the Fock term. Every
solver that runs the kernel on these tables refuses such a coefficient and
names the term and the row:

* UHFk (``logger.error`` + exit, the input-error style of its neighbouring
  checks), in normal and spin-orbital mode;
* RPA with ``green_init`` (its band is UHFk's T + Hartree + Fock);
* FLEX with ``flex_hartree_fock = true``.

An imaginary part within ``REVERSE_ATOL + REVERSE_RTOL * |v|`` counts as
zero; Transfer and PairHop stay complex. Every case runs through the public
entry ``hwave.qlms.run``.
"""

import logging
import os
import shutil
import tempfile
import unittest

import hwave.qlms
from hwave.solver import declarations

FIVE = ("CoulombInter", "Hund", "Ising", "Exchange", "PairLift")
V = 0.2 + 0.1j
#: the row named first: ascending (Rx, Ry, Rz, a, b) puts (-1, 0, 0), (1, 0)
#: before (1, 0, 0), (0, 1)
FIRST_ROW = r"R=\(-1, 0, 0\) orbitals \(2, 1\) \(1-based\)"


def _write_table(path, norb, rows):
    """H-wave wannier90-like table; rows (rx, ry, rz, a, b, value) with
    0-based orbitals."""
    rvecs = sorted({r[:3] for r in rows})
    with open(path, "w") as f:
        f.write("table\n{}\n{}\n".format(norb, len(rvecs)))
        f.write(" ".join("1" for _ in rvecs) + "\n")
        for (rx, ry, rz, a, b, v) in rows:
            v = complex(v)
            f.write("{} {} {} {} {} {!r} {!r}\n".format(rx, ry, rz, a + 1, b + 1,
                                                       v.real, v.imag))


def _bond(v):
    """A Hermitian-closed off-site bond between orbitals 1 and 2:
    X_12(R) = v, X_21(-R) = conj(v)."""
    v = complex(v)
    return [(1, 0, 0, 0, 1, v), (-1, 0, 0, 1, 0, v.conjugate())]


def _onsite(v):
    """A Hermitian-closed on-site inter-orbital pair (orbitals 1, 2)."""
    v = complex(v)
    return [(0, 0, 0, 0, 1, v), (0, 0, 0, 1, 0, v.conjugate())]


def _transfer(norb, so=False):
    rows = []
    for a in range(norb):
        for (rx, ry) in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            rows.append((rx, ry, 0, a, a, -1.0))
    # a complex inter-orbital hopping (Transfer stays complex-capable)
    rows += [(0, 0, 0, 0, 1, 0.3 + 0.2j), (0, 0, 0, 1, 0, 0.3 - 0.2j)]
    if so:
        rows = [(rx, ry, rz, 2 * a + s, 2 * b + s, v)
                for (rx, ry, rz, a, b, v) in rows for s in range(2)]
    return rows


class _Base(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir, True)
        self.n = 0

    def model(self, tables, so=False):
        """Write geometry, transfer, an on-site CoulombIntra and ``tables``
        ({type: rows}); returns [file.input]."""
        self.n += 1
        d = os.path.join(self.dir, "m{}".format(self.n))
        os.makedirs(d)
        norb = 2
        nd = 2 * norb if so else norb
        with open(os.path.join(d, "geom.dat"), "w") as f:
            f.write("1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n{}\n".format(nd))
            for _ in range(nd):
                f.write("0.0 0.0 0.0\n")
        _write_table(os.path.join(d, "transfer.dat"), nd, _transfer(norb, so))
        inter = {"path_to_input": d, "Geometry": "geom.dat", "Transfer": "transfer.dat"}
        if "Coulomb" not in tables:
            _write_table(os.path.join(d, "coulombintra.dat"), norb,
                         [(0, 0, 0, a, a, 2.0) for a in range(norb)])
            inter["CoulombIntra"] = "coulombintra.dat"
        for typ, rows in tables.items():
            _write_table(os.path.join(d, typ.lower() + ".dat"), norb, rows)
            inter[typ] = typ.lower() + ".dat"
        return {"path_to_input": "", "interaction": inter}, d

    def uhfk(self, fin, d, *, fock=True, so=False, green=False):
        param = {"T": 0.1, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
                 "Ncond": 32, "IterationMax": 3, "Mix": 0.5, "EPS": 6}
        mode = {"mode": "UHFk", "flag_fock": fock, "param": param}
        if so:
            mode["enable_spin_orbital"] = True
        else:
            param["2Sz"] = 0
        out = {"path_to_output": os.path.join(d, "out"), "energy": "energy.dat"}
        if green:
            out["green"] = "green"
        return {"log": {"print_level": 0}, "mode": mode,
                "file": {"input": fin, "output": out}}

    def assert_uhfk_refused(self, cfg, name, row=FIRST_ROW):
        with self.assertLogs("qlms.uhfk", logging.ERROR) as cm, \
                self.assertRaises(SystemExit):
            hwave.qlms.run(input_dict=cfg)
        text = "\n".join(cm.output)
        self.assertRegex(text, r"{} coefficient at {}".format(name, row))
        self.assertIn("is complex: ", text)
        self.assertIn("Hartree-Fock potential UHFk builds", text)
        self.assertIn("only Transfer and PairHop may carry a complex coefficient", text)

    def run_ok(self, cfg):
        hwave.qlms.run(input_dict=cfg)
        path = os.path.join(cfg["file"]["output"]["path_to_output"], "energy.dat")
        self.assertTrue(os.path.exists(path))


class TestUHFk(_Base):

    def test_each_type_refused_fock_on_and_off(self):
        for name in FIVE:
            for fock in (True, False):
                with self.subTest(name=name, fock=fock):
                    fin, d = self.model({name: _bond(V)})
                    self.assert_uhfk_refused(self.uhfk(fin, d, fock=fock), name)

    def test_refusal_names_the_file(self):
        fin, d = self.model({"Hund": _bond(V)})
        with self.assertLogs("qlms.uhfk", logging.ERROR) as cm, \
                self.assertRaises(SystemExit):
            hwave.qlms.run(input_dict=self.uhfk(fin, d))
        self.assertIn(os.path.join(d, "hund.dat"), "\n".join(cm.output))

    def test_aggregate_coulomb_offsite_refused(self):
        rows = [(0, 0, 0, a, a, 2.0) for a in range(2)] + _bond(V)
        fin, d = self.model({"Coulomb": rows})
        self.assert_uhfk_refused(self.uhfk(fin, d), "Coulomb")

    def test_sublattice_refused_on_declared_rows(self):
        # the check reads the declarations before the SubShape fold, so the
        # row is named in the original cell
        for name in ("Hund", "Exchange"):
            with self.subTest(name=name):
                fin, d = self.model({name: _bond(V)})
                cfg = self.uhfk(fin, d)
                cfg["mode"]["param"]["SubShape"] = [2, 1, 1]
                self.assert_uhfk_refused(cfg, name)

    def test_spin_orbital_mode_refused(self):
        for name in FIVE:
            with self.subTest(name=name):
                fin, d = self.model({name: _bond(V)}, so=True)
                self.assert_uhfk_refused(self.uhfk(fin, d, so=True), name)

    def test_imaginary_part_within_tolerance_accepted(self):
        # 1e-12 < REVERSE_ATOL: accepted as real
        self.assertLess(1e-12, declarations.REVERSE_ATOL)
        for name in FIVE:
            for fock in (True, False):
                with self.subTest(name=name, fock=fock):
                    fin, d = self.model({name: _bond(0.2 + 1e-12j)})
                    self.run_ok(self.uhfk(fin, d, fock=fock))

    def test_imaginary_part_just_beyond_tolerance_refused(self):
        v = 0.2
        im = 2 * (declarations.REVERSE_ATOL + declarations.REVERSE_RTOL * v)
        fin, d = self.model({"Ising": _bond(complex(v, im))})
        self.assert_uhfk_refused(self.uhfk(fin, d), "Ising")

    def test_complex_pairhop_accepted(self):
        for fock in (True, False):
            for so in (False, True):
                with self.subTest(fock=fock, so=so):
                    fin, d = self.model({"PairHop": _bond(V)}, so=so)
                    self.run_ok(self.uhfk(fin, d, fock=fock, so=so))


class TestRPAGreenInit(_Base):
    """RPA's green_init band runs the Hartree-Fock kernel on the tables."""

    def rpa(self, fin, d, green_dir=None):
        param = {"T": 0.5, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
                 "Nmat": 4, "filling": 0.5}
        fin = dict(fin)
        if green_dir is not None:
            fin["path_to_input"] = green_dir
            fin["green_init"] = "green.npz"
        return {"log": {"print_level": 0},
                "mode": {"mode": "RPA", "calc_scheme": "general", "param": param},
                "file": {"input": fin,
                         "output": {"path_to_output": os.path.join(d, "rpa"),
                                    "chiq": "chiq"}}}

    def test_green_init_refused(self):
        # a Green function from a real-coefficient UHFk run
        fin0, d0 = self.model({})
        hwave.qlms.run(input_dict=self.uhfk(fin0, d0, green=True))
        gdir = os.path.join(d0, "out")
        self.assertTrue(os.path.exists(os.path.join(gdir, "green.npz")))
        for name in FIVE:
            with self.subTest(name=name):
                fin, d = self.model({name: _onsite(V)})
                with self.assertRaisesRegex(
                        ValueError, r"green_init .*{} coefficient at R=\(0, 0, 0\) "
                                    r"orbitals \(1, 2\)".format(name)):
                    hwave.qlms.run(input_dict=self.rpa(fin, d, gdir))
        # PairHop stays complex on this route
        fin, d = self.model({"PairHop": _onsite(V)})
        hwave.qlms.run(input_dict=self.rpa(fin, d, gdir))

    def test_without_green_init_unchanged(self):
        # the RPA vertex reads the same-operator mean, which drops the
        # imaginary part; that route does not run the kernel and is kept
        fin, d = self.model({"Hund": _onsite(V)})
        hwave.qlms.run(input_dict=self.rpa(fin, d))


class TestFLEXHartreeFock(_Base):

    def flex(self, fin, d):
        param = {"T": 0.5, "filling": 0.5, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
                 "Nmat": 4, "IterationMax": 2, "Mix": 0.3, "EPS": 4,
                 "flex_hartree_fock": True}
        return {"log": {"print_level": 0},
                "mode": {"mode": "FLEX", "calc_scheme": "general", "param": param},
                "file": {"input": fin,
                         "output": {"path_to_output": os.path.join(d, "flex")}}}

    def test_flex_hartree_fock_refused(self):
        for name in FIVE:
            with self.subTest(name=name):
                fin, d = self.model({name: _onsite(V)})
                with self.assertRaisesRegex(
                        ValueError, r"flex_hartree_fock = true: {} coefficient at "
                                    r"R=\(0, 0, 0\) orbitals \(1, 2\)".format(name)):
                    hwave.qlms.run(input_dict=self.flex(fin, d))


    def test_aggregate_coulomb_refused(self):
        rows = [(0, 0, 0, a, a, 2.0) for a in range(2)] + _onsite(V)
        fin, d = self.model({"Coulomb": rows})
        with self.assertRaisesRegex(
                ValueError, r"flex_hartree_fock = true: Coulomb coefficient at "
                            r"R=\(0, 0, 0\) orbitals \(1, 2\)"):
            hwave.qlms.run(input_dict=self.flex(fin, d))


class TestSharedFinder(unittest.TestCase):
    """The finder the solvers, hwave.initial and the spin-orbital compiler
    share."""

    def test_order_case_and_tolerance(self):
        tables = {"hund": {((1, 0, 0), (0, 1)): 0.1 + 0.2j,
                           ((-1, 0, 0), (1, 0)): 0.1 - 0.2j},
                  "Ising": {((0, 0, 0), (0, 1)): 0.3 + 0.1j},
                  "PairHop": {((0, 0, 0), (0, 1)): 1j}}
        found = declarations.find_complex_coefficient(tables)
        self.assertEqual(found, ("Hund", ((-1, 0, 0), (1, 0)), 0.1 - 0.2j))
        self.assertIsNone(declarations.find_complex_coefficient({"PairHop": {((0, 0, 0), (0, 1)): 1j}}))
        self.assertIsNone(declarations.find_complex_coefficient(
            {"Exchange": {((0, 0, 0), (0, 1)): 1.0 + 1e-9j}}))   # 1e-9 < 1e-10 + 1e-8
        self.assertIsNotNone(declarations.find_complex_coefficient(
            {"Exchange": {((0, 0, 0), (0, 1)): 1.0 + 1e-7j}}))

    def test_initial_and_so_rule_use_it(self):
        from hwave.solver import initial_facade, so_records
        self.assertEqual(initial_facade.REAL_TWO_BODY_TYPES,
                         declarations.REAL_COEFFICIENT_TYPES_WITH_AGGREGATE)
        self.assertEqual(so_records._REAL_TYPES, declarations.REAL_COEFFICIENT_TYPES)


if __name__ == "__main__":
    unittest.main()
