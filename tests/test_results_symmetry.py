"""Tests of the lattice point groups of ``hwave.results.symmetry`` (C4v and
C6v as integer actions on the direct lattice and on the k mesh) and of the
shared hwave_sc lattice helper ``hwave.results._lattice``."""
import itertools
import math
import unittest
from fractions import Fraction
from unittest import mock

import numpy as np
import tomli

from hwave.results import (
    MissingOutputError, UnsupportedLayoutError, read_pairing_gap)
from hwave.results import _io
from hwave.results import pairing as results_pairing
from hwave.results._lattice import ScLattice, sc_geometry, sc_lattice, sc_mesh
from hwave.results.run import as_run
from hwave.results.symmetry import (
    POINT_GROUPS, _actions, _compatible, _frame, _group, _InvalidGap,
    _InvalidLattice, _LatticeNotSymmetric, _MeshNotInvariant, _validate_lattice,
    _ZeroGap, lattice_point_groups)
from tests.results_fixtures import _write_toml, copy_fixture, fixture

SQUARE = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
TRIANGULAR = [[1.0, 0.0, 0.0], [0.5, math.sqrt(3.0) / 2.0, 0.0], [0.0, 0.0, 1.0]]
_R45 = 1.0 / math.sqrt(2.0)
SQUARE_45 = [[_R45, _R45, 0.0], [-_R45, _R45, 0.0], [0.0, 0.0, 1.0]]
SQUARE_XZ = [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]]
SQUARE_SWAPPED = [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]


def _edit_toml(toml, edit):
    with open(toml, "rb") as f:
        config = tomli.load(f)
    edit(config)
    _write_toml(toml, config)


def _matrices(actions):
    return [np.asarray(d).tolist() for d in actions]


# --------------------------------------------------------- the lattice helper


class TestLatticeHelper(unittest.TestCase):
    """``_lattice`` reads the hwave_sc mesh and Geometry; ``pairing`` keeps
    its refusals and their order."""

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("sc_static")

    def test_mesh_and_geometry(self):
        run = as_run(self.toml)
        self.assertEqual(sc_mesh(run), (8, 8, 1))
        self.assertEqual(sc_geometry(run).norb, 2)
        lattice = sc_lattice(run)
        self.assertIsInstance(lattice, ScLattice)
        self.assertEqual(lattice.mesh, (8, 8, 1))
        self.assertEqual(lattice.geometry.norb, 2)
        np.testing.assert_allclose(lattice.geometry.lattice_vectors, SQUARE,
                                   rtol=0, atol=1e-12)
        with self.assertRaises(Exception):
            lattice.mesh = (1, 1, 1)
        # pairing delegates
        self.assertEqual(results_pairing._mesh(run), (8, 8, 1))
        self.assertEqual(results_pairing._geometry_norb(run), 2)

    def _raised(self, toml):
        with self.assertRaises(Exception) as ctx:
            read_pairing_gap(toml)
        return ctx.exception

    def test_pairing_exception_order_unchanged(self):
        # (a) a bad frequency is refused before a bad CellShape
        toml = copy_fixture("sc_static")
        _edit_toml(toml, lambda c: (c["eliashberg"].update(frequency="bogus"),
                                    c["mode"]["param"].update(CellShape=[0, 8, 1])))
        exc = self._raised(toml)
        self.assertIs(type(exc), UnsupportedLayoutError)
        self.assertIn("[eliashberg] frequency = 'bogus' in", str(exc))
        self.assertIn('hwave_sc reads "static" or "dynamic"', str(exc))
        # (b) a bad CellShape before a missing Geometry
        toml = copy_fixture("sc_static")
        _edit_toml(toml, lambda c: c["mode"]["param"].update(CellShape=[0, 8, 1]))
        (toml.parent / "geom.dat").unlink()
        exc = self._raised(toml)
        self.assertIs(type(exc), UnsupportedLayoutError)
        self.assertIn("[mode.param] CellShape = (0, 8, 1) is not a list of one to "
                      "three positive integers", str(exc))
        # (c) a missing gap.dat before a missing Geometry (the gap's path is
        # resolved before the Geometry is read)
        toml = copy_fixture("sc_static")
        (toml.parent / "geom.dat").unlink()
        (toml.parent / "output" / "gap.dat").unlink()
        exc = self._raised(toml)
        self.assertIs(type(exc), MissingOutputError)
        self.assertIn("output 'eliashberg:gap': file", str(exc))
        self.assertIn("gap.dat does not exist", str(exc))
        # (d) a missing Geometry alone
        toml = copy_fixture("sc_static")
        (toml.parent / "geom.dat").unlink()
        exc = self._raised(toml)
        self.assertIs(type(exc), MissingOutputError)
        self.assertIn("geom.dat", str(exc))
        self.assertIn("does not exist", str(exc))

    def test_geometry_norb_no_mesh_check(self):
        toml = copy_fixture("sc_static")
        _edit_toml(toml, lambda c: c["mode"]["param"].update(CellShape=[0, 8, 1]))
        run = as_run(toml)
        self.assertEqual(results_pairing._geometry_norb(run), 2)
        self.assertEqual(sc_geometry(run).norb, 2)
        with self.assertRaises(UnsupportedLayoutError):
            sc_mesh(run)

    def test_preloaded_lattice_reads_geometry_once(self):
        run = as_run(self.toml)
        reference = read_pairing_gap(run)
        with mock.patch.object(_io, "read_geometry",
                               wraps=_io.read_geometry) as spy:
            lattice = sc_lattice(run)
            gap = results_pairing._read_pairing_gap(
                run, legacy=False, with_vectors=False, lattice=lattice)
        self.assertEqual(spy.call_count, 1)
        self.assertEqual(gap.gap.shape, reference.gap.shape)
        np.testing.assert_allclose(gap.gap, reference.gap, rtol=0, atol=1e-15)
        self.assertEqual(gap.converged, reference.converged)
        with mock.patch.object(_io, "read_geometry",
                               wraps=_io.read_geometry) as spy:
            read_pairing_gap(run)
        self.assertGreaterEqual(spy.call_count, 1)

    def test_lattice_point_groups_of_runs(self):
        self.assertEqual(lattice_point_groups(self.toml), ("C4v",))
        # a malformed Geometry raises, naming the file; never ()
        toml = copy_fixture("sc_static")
        geom = toml.parent / "geom.dat"
        lines = geom.read_text().splitlines()
        lines[1] = "  nan 1.0 0.0"
        geom.write_text("\n".join(lines) + "\n")
        with self.assertRaises(UnsupportedLayoutError) as ctx:
            lattice_point_groups(toml)
        self.assertEqual(ctx.exception.path.resolve(), geom.resolve())
        self.assertIn("geom.dat", str(ctx.exception))
        self.assertIn("finite", str(ctx.exception))
        # an argument error is not a layout error
        with self.assertRaises(ValueError) as ctx:
            lattice_point_groups(self.toml, lattice_tol=-1.0)
        self.assertNotIsInstance(ctx.exception, UnsupportedLayoutError)


# ------------------------------------------------------ groups and actions


class TestGroupsAndActions(unittest.TestCase):
    """Pure tests of the groups, the frame and the integer actions."""

    def test_point_groups_and_names(self):
        self.assertEqual(POINT_GROUPS, ("C4v", "C6v"))
        for name in POINT_GROUPS:
            self.assertEqual(_group(name).name, name)
        for bad in ("c4v", "D4", "", None, 4):
            with self.assertRaises(ValueError) as ctx:
                _group(bad)
            self.assertIn("C4v", str(ctx.exception))
            self.assertIn("C6v", str(ctx.exception))
        for cls in (_InvalidLattice, _LatticeNotSymmetric, _MeshNotInvariant,
                    _InvalidGap, _ZeroGap):
            self.assertTrue(issubclass(cls, ValueError))
            self.assertIsNone(cls("m").element)
            self.assertEqual(cls("m", element="C4(90°)").element, "C4(90°)")
        self.assertTrue(issubclass(_ZeroGap, _InvalidGap))

    def test_tables(self):
        c4v = _group("C4v")
        self.assertEqual(c4v.classes, ("E", "2C4", "C2", "2σv", "2σd"))
        self.assertEqual(c4v.irreps, ("A1", "A2", "B1", "B2", "E"))
        self.assertEqual(dict(c4v.characters), {
            "A1": (1, 1, 1, 1, 1), "A2": (1, 1, 1, -1, -1),
            "B1": (1, -1, 1, 1, -1), "B2": (1, -1, 1, -1, 1),
            "E": (2, 0, -2, 0, 0)})
        self.assertEqual(dict(c4v.labels), {
            "A1": "s", "A2": "g", "B1": "d_{x²−y²}", "B2": "d_{xy}", "E": "p"})
        self.assertEqual(c4v.odd, frozenset({"E"}))
        c6v = _group("C6v")
        self.assertEqual(c6v.classes, ("E", "2C6", "2C3", "C2", "3σv", "3σd"))
        self.assertEqual(c6v.irreps, ("A1", "A2", "B1", "B2", "E1", "E2"))
        self.assertEqual(dict(c6v.characters), {
            "A1": (1, 1, 1, 1, 1, 1), "A2": (1, 1, 1, 1, -1, -1),
            "B1": (1, -1, 1, -1, 1, -1), "B2": (1, -1, 1, -1, -1, 1),
            "E1": (2, 1, -1, -2, 0, 0), "E2": (2, -1, -1, 2, 0, 0)})
        self.assertEqual(dict(c6v.labels), {
            "A1": "s", "A2": "i", "B1": "f", "B2": "f′", "E1": "p", "E2": "d"})
        self.assertEqual(c6v.odd, frozenset({"B1", "B2", "E1"}))
        for group in (c4v, c6v):
            c2 = group.classes.index("C2")
            self.assertEqual(group.odd, frozenset(
                g for g in group.irreps
                if group.characters[g][c2] == -group.dims[g]))
            with self.assertRaises(TypeError):
                group.characters["A1"] = (0,)
            with self.assertRaises(Exception):
                group.name = "x"
            for _, _, R in group.elements:
                self.assertFalse(R.flags.writeable)

    def test_character_orthogonality(self):
        for name, order in (("C4v", 8), ("C6v", 12)):
            group = _group(name)
            self.assertEqual(len(group.elements), order)
            sizes = [sum(1 for c, _, _ in group.elements if c == cls)
                     for cls in group.classes]
            self.assertEqual(sum(sizes), order)
            self.assertEqual(sum(group.dims[g] ** 2 for g in group.irreps), order)
            for a, b in itertools.product(group.irreps, repeat=2):
                row = sum(n * x * y for n, x, y in zip(
                    sizes, group.characters[a], group.characters[b]))
                self.assertEqual(row, order if a == b else 0, (name, a, b))
            for i, j in itertools.product(range(len(group.classes)), repeat=2):
                column = sum(group.characters[g][i] * group.characters[g][j]
                             for g in group.irreps)
                self.assertEqual(column, Fraction(order, sizes[i]) if i == j else 0,
                                 (name, i, j))
            for g in group.irreps:
                self.assertEqual(group.characters[g][0], group.dims[g])

    def test_elements_are_group(self):
        for name in POINT_GROUPS:
            group = _group(name)
            mats = [R for _, _, R in group.elements]
            labels = [label for _, label, _ in group.elements]
            self.assertEqual(len(set(labels)), len(labels))
            self.assertEqual(group.elements[0][:2], ("E", "E"))
            for (cls, label, R) in group.elements:
                np.testing.assert_allclose(R @ R.T, np.eye(3), rtol=0, atol=1e-12)
                det = np.linalg.det(R)
                self.assertAlmostEqual(det, -1.0 if "σ" in cls else 1.0, delta=1e-12)
                np.testing.assert_allclose(R[2], [0, 0, 1], rtol=0, atol=1e-12)
            index = {}
            for a, b in itertools.product(range(len(mats)), repeat=2):
                product = mats[a] @ mats[b]
                hits = [c for c, m in enumerate(mats)
                        if np.max(np.abs(m - product)) < 1e-12]
                self.assertEqual(len(hits), 1, (name, labels[a], labels[b]))
                index[a, b] = hits[0]
            # the one-dimensional characters are homomorphisms, and the
            # two-dimensional vector representation has the E (E1) characters
            cls_of = [group.classes.index(c) for c, _, _ in group.elements]
            for g in group.irreps:
                if group.dims[g] != 1:
                    continue
                chi = [group.characters[g][cls_of[e]] for e in range(len(mats))]
                for (a, b), c in index.items():
                    self.assertEqual(chi[a] * chi[b], chi[c], (name, g))
            vector = "E" if name == "C4v" else "E1"
            for e, R in enumerate(mats):
                self.assertAlmostEqual(np.trace(R[:2, :2]),
                                       group.characters[vector][cls_of[e]],
                                       delta=1e-12)

    def test_one_dimensional_basis_functions(self):
        # f(R^-1 r) = chi(g) f(r) for the polynomial named by each label
        basis = {
            "C4v": {"A1": lambda x, y: x * x + y * y,
                    "A2": lambda x, y: x * y * (x * x - y * y),
                    "B1": lambda x, y: x * x - y * y,
                    "B2": lambda x, y: x * y},
            "C6v": {"A1": lambda x, y: x * x + y * y,
                    "A2": lambda x, y: ((x + 1j * y) ** 6).imag,
                    "B1": lambda x, y: x * (x * x - 3 * y * y),
                    "B2": lambda x, y: y * (3 * x * x - y * y)},
        }
        points = np.array([[0.3, 0.7], [-1.1, 0.4], [0.9, -0.2]])
        for name, funcs in basis.items():
            group = _group(name)
            for cls, label, R in group.elements:
                chi_class = group.classes.index(cls)
                inv = R.T
                for irrep, f in funcs.items():
                    chi = group.characters[irrep][chi_class]
                    for x, y in points:
                        xr, yr = inv[:2, :2] @ np.array([x, y])
                        self.assertAlmostEqual(f(xr, yr), chi * f(x, y), delta=1e-12,
                                               msg=(name, label, irrep))

    def test_frame_right_handed(self):
        for lattice in (SQUARE, SQUARE_45, SQUARE_XZ, SQUARE_SWAPPED, TRIANGULAR):
            F = _frame(lattice)
            self.assertAlmostEqual(np.linalg.det(F), 1.0, delta=1e-12)
            np.testing.assert_allclose(F @ F.T, np.eye(3), rtol=0, atol=1e-12)
            a1, a2 = np.asarray(lattice[0]), np.asarray(lattice[1])
            np.testing.assert_allclose(F[0], a1 / np.linalg.norm(a1), atol=1e-12)
            n = np.cross(a1, a2)
            np.testing.assert_allclose(F[2], n / np.linalg.norm(n), atol=1e-12)
            # a2 has a positive component along e2
            self.assertGreater(F[1] @ a2, 0.0)
        np.testing.assert_allclose(_frame(SQUARE_SWAPPED)[2], [0, 0, -1], atol=1e-12)

    def test_square_actions(self):
        actions, deviation, basis = _actions(SQUARE, _group("C4v"), (8, 8, 1), 1e-6)
        labels = [label for _, label, _ in _group("C4v").elements]
        D = dict(zip(labels, actions))
        self.assertEqual(D["C4(90°)"].tolist(), [[0, -1, 0], [1, 0, 0], [0, 0, 1]])
        self.assertEqual(D["E"].tolist(), np.eye(3, dtype=int).tolist())
        self.assertEqual(D["σv(0°)"].tolist(), [[1, 0, 0], [0, -1, 0], [0, 0, 1]])
        self.assertEqual(D["σd(45°)"].tolist(), [[0, 1, 0], [1, 0, 0], [0, 0, 1]])
        for d in actions:
            self.assertEqual(d.dtype, np.int64)
        self.assertLessEqual(deviation, 1e-15)
        self.assertEqual(basis, "a1,a2")
        _, _, basis = _actions(SQUARE, _group("C4v"), (8, 8, 2), 1e-6)
        self.assertEqual(basis, "a1,a2,a3")

    def test_triangular_actions(self):
        group = _group("C6v")
        actions, deviation, _ = _actions(TRIANGULAR, group, (6, 6, 1), 1e-6)
        D = {label: d for (_, label, _), d in zip(group.elements, actions)}
        self.assertEqual(D["C6(60°)"][:2, :2].tolist(), [[0, -1], [1, 1]])
        self.assertEqual(D["σv(0°)"][:2, :2].tolist(), [[1, 1], [0, -1]])
        self.assertEqual(D["σd(30°)"][:2, :2].tolist(), [[0, 1], [1, 0]])
        self.assertLess(deviation, 1e-12)
        with self.assertRaises(_LatticeNotSymmetric) as ctx:
            _actions(TRIANGULAR, _group("C4v"), (6, 6, 1), 1e-6)
        self.assertIn("C4", ctx.exception.element)
        self.assertIn("C4", str(ctx.exception))
        self.assertIn("not a lattice vector", str(ctx.exception))

    def test_six_digit_triangular(self):
        lattice = [[1.0, 0.0, 0.0], [0.5, 0.866025, 0.0], [0.0, 0.0, 1.0]]
        _, deviation, _ = _actions(lattice, _group("C6v"), (6, 6, 1), 1e-6)
        self.assertGreater(deviation, 1e-7)
        self.assertLess(deviation, 1e-6)
        with self.assertRaises(_LatticeNotSymmetric) as ctx:
            _actions(lattice, _group("C6v"), (6, 6, 1), 1e-8)
        self.assertIsNotNone(ctx.exception.element)
        self.assertEqual(_compatible(lattice, (6, 6, 1), 1e-6), ("C6v",))
        self.assertEqual(_compatible(lattice, (6, 6, 1), 1e-8), ())

    def test_distorted_refused(self):
        lattice = [[1.0, 0.0, 0.0], [0.0, 1.02, 0.0], [0.0, 0.0, 1.0]]
        with self.assertRaises(_LatticeNotSymmetric) as ctx:
            _actions(lattice, _group("C4v"), (8, 8, 1), 1e-6)
        self.assertIn("C4", ctx.exception.element)
        self.assertIn("deviation", str(ctx.exception))

    def test_rotated_frames_same_actions(self):
        group = _group("C4v")
        reference, _, _ = _actions(SQUARE, group, (8, 8, 1), 1e-6)
        for lattice in (SQUARE_45, SQUARE_XZ):
            actions, deviation, basis = _actions(lattice, group, (8, 8, 1), 1e-6)
            self.assertEqual(_matrices(actions), _matrices(reference))
            self.assertLess(deviation, 1e-12)
            self.assertEqual(basis, "a1,a2")

    def test_swapped_a1_a2(self):
        group = _group("C4v")
        reference, _, _ = _actions(SQUARE, group, (8, 8, 1), 1e-6)
        actions, _, _ = _actions(SQUARE_SWAPPED, group, (8, 8, 1), 1e-6)
        as_set = lambda mats: sorted(map(str, _matrices(mats)))
        self.assertEqual(as_set(actions), as_set(reference))
        # element by element too: the frame follows a1 and a2, so the mirror
        # classes (and the B1/B2 labels) do not swap
        self.assertEqual(_matrices(actions), _matrices(reference))

    def test_tilted_a3_nz1_in_plane(self):
        lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 1.0]]
        group = _group("C4v")
        actions, deviation, basis = _actions(lattice, group, (8, 8, 1), 1e-6)
        self.assertEqual(basis, "a1,a2")
        self.assertLess(deviation, 1e-12)
        reference, _, _ = _actions(SQUARE, group, (8, 8, 1), 1e-6)
        self.assertEqual(_matrices(actions), _matrices(reference))
        with self.assertRaises(_MeshNotInvariant) as ctx:
            _actions(lattice, group, (8, 8, 2), 1e-6)
        self.assertNotIsInstance(ctx.exception, _LatticeNotSymmetric)
        self.assertIn("C4", ctx.exception.element)
        self.assertIn("not invariant", str(ctx.exception))

    def test_lattice_and_tol_refusals(self):
        nan = [list(row) for row in SQUARE]
        nan[1][1] = float("nan")
        bad = {
            "nan": nan,
            "3x2": [[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]],
            "2x3": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            "ragged": [[1.0, 0.0, 0.0], [0.0, 1.0], [0.0, 0.0, 1.0]],
            "complex": np.array(SQUARE) * (1 + 0j),
            "string": [["1", "0", "0"], ["0", "1", "0"], ["0", "0", "1"]],
        }
        for what, lattice in bad.items():
            with self.assertRaises(_InvalidLattice, msg=what):
                _validate_lattice(lattice, 1e-6)
            with self.assertRaises(_InvalidLattice, msg=what):
                _actions(lattice, _group("C4v"), (8, 8, 1), 1e-6)
        with self.assertRaises(_InvalidLattice) as ctx:
            _validate_lattice([[1, 0, 0], [0, 1, 0], [1, 1, 0]], 1e-6)
        self.assertIn("singular", str(ctx.exception))
        with self.assertRaises(_InvalidLattice) as ctx:
            _validate_lattice([[1, 0, 0], [2, 0, 0], [0, 0, 1]], 1e-6)
        self.assertIn("collinear", str(ctx.exception))
        lattice, tol = _validate_lattice(SQUARE, 0)
        self.assertEqual(lattice.dtype, np.float64)
        self.assertEqual(tol, 0.0)
        for tol in (-1e-6, float("nan"), float("inf"), True, "1e-6", None):
            with self.assertRaises(ValueError, msg=repr(tol)) as ctx:
                _validate_lattice(SQUARE, tol)
            self.assertNotIsInstance(ctx.exception, _InvalidLattice)
            self.assertIn("lattice_tol", str(ctx.exception))

    def test_mesh_refusals(self):
        with self.assertRaises(_MeshNotInvariant) as ctx:
            _actions(SQUARE, _group("C4v"), (8, 6, 1), 1e-6)
        self.assertIn("C4", ctx.exception.element)
        self.assertIn("(8, 6, 1)", str(ctx.exception))
        for mesh in ((8, 8), (8, 0, 1), (8, 8, True), (8.0, 8, 1), None):
            with self.assertRaises(ValueError, msg=repr(mesh)) as ctx:
                _actions(SQUARE, _group("C4v"), mesh, 1e-6)
            self.assertNotIsInstance(ctx.exception, (_MeshNotInvariant,
                                                     _InvalidLattice))

    def test_compatible(self):
        self.assertEqual(_compatible(SQUARE, (8, 8, 1), 1e-6), ("C4v",))
        self.assertEqual(_compatible(TRIANGULAR, (6, 6, 1), 1e-6), ("C6v",))
        self.assertEqual(_compatible([[1, 0, 0], [0, 2, 0], [0, 0, 1]], (8, 8, 1),
                                     1e-6), ())
        self.assertEqual(_compatible(SQUARE, (8, 6, 1), 1e-6), ())
        nan = [list(row) for row in SQUARE]
        nan[0][0] = float("nan")
        with self.assertRaises(_InvalidLattice):
            _compatible(nan, (8, 8, 1), 1e-6)
        with self.assertRaises(ValueError):
            _compatible(SQUARE, (8, 8, 1), -1.0)


if __name__ == "__main__":
    unittest.main()
