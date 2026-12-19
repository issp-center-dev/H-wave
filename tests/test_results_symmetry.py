"""Tests of the lattice point groups of ``hwave.results.symmetry`` (C4v and
C6v as integer actions on the direct lattice and on the k mesh) and of the
shared hwave_sc lattice helper ``hwave.results._lattice``."""
import dataclasses
import itertools
import math
import os
import shutil
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path
from unittest import mock

import numpy as np
import tomli

from hwave.results import (
    MissingOutputError, UnsupportedLayoutError, read_pairing_gap)
from hwave.results import symmetry as results_symmetry
from hwave.results import _io
from hwave.results import pairing as results_pairing
from hwave.results._lattice import ScLattice, sc_geometry, sc_lattice, sc_mesh
from hwave.results.run import as_run
from hwave.results.symmetry import (
    POINT_GROUPS, GapSymmetry, _actions, _compatible, _dominant, _frame, _gathers,
    _group, _InvalidGap, _InvalidLattice, _LatticeNotSymmetric, _MeshNotInvariant,
    _validate_lattice, _ZeroGap, decompose, gap_symmetry, lattice_point_groups)
from tests.results_fixtures import (
    REPO, _run, _run_sc, _write_toml, assert_deep_frozen, copy_fixture, fixture, run_input)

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

    def test_scale_free_lattice_tests(self):
        # the magnitude of the lattice vectors does not matter: 1e-200 and
        # 1e+200 are accepted (no under- or overflow of |a1 x a2|) and
        # collinear or singular vectors are refused for that reason
        for scale in (1e-200, 1e+200):
            for lattice, groups in ((SQUARE, ("C4v",)), (TRIANGULAR, ("C6v",))):
                scaled = np.array(lattice) * scale
                with self.subTest(scale=scale, groups=groups):
                    validated, _ = _validate_lattice(scaled, 1e-6)
                    np.testing.assert_array_equal(validated, scaled)
                    self.assertEqual(_compatible(scaled, (6, 6, 1) if groups
                                                 == ("C6v",) else (8, 8, 1), 1e-6),
                                     groups)
                    np.testing.assert_allclose(_frame(scaled), _frame(lattice),
                                               rtol=0, atol=1e-15)
            collinear = np.array([[1.0, 0, 0], [2.0, 0, 0], [0, 0, 1.0]]) * scale
            with self.assertRaises(_InvalidLattice) as ctx:
                _validate_lattice(collinear, 1e-6)
            self.assertIn("collinear", str(ctx.exception))
            self.assertNotIn("inf", str(ctx.exception))
            singular = np.array([[1.0, 0, 0], [0, 1.0, 0], [1.0, 1.0, 0]]) * scale
            with self.assertRaises(_InvalidLattice) as ctx:
                _validate_lattice(singular, 1e-6)
            self.assertIn("singular", str(ctx.exception))
            self.assertNotIn("inf", str(ctx.exception))
        # mixed magnitudes: a tiny a3 is still independent
        mixed = np.array(SQUARE)
        mixed[2] *= 1e-200
        self.assertEqual(_compatible(mixed, (8, 8, 1), 1e-6), ("C4v",))
        zero = np.array(SQUARE)
        zero[2] = 0.0
        with self.assertRaises(_InvalidLattice) as ctx:
            _validate_lattice(zero, 1e-6)
        self.assertIn("a3 is zero", str(ctx.exception))

    def test_lattice_tol_cap(self):
        # at most 1e-3: a 5 % rectangle cannot pass as C4v any more
        rectangle = [[1.0, 0.0, 0.0], [0.0, 1.05, 0.0], [0.0, 0.0, 1.0]]
        for tol in (0.1, 0.5, 1.0, 1.0000001e-3):
            with self.assertRaises(ValueError, msg=tol) as ctx:
                _actions(rectangle, _group("C4v"), (8, 8, 1), tol)
            self.assertNotIsInstance(ctx.exception, _InvalidLattice)
            self.assertIn("lattice_tol must be at most 0.001", str(ctx.exception))
            with self.assertRaises(ValueError, msg=tol):
                _compatible(rectangle, (8, 8, 1), tol)
            with self.assertRaises(ValueError, msg=tol):
                decompose(_gap(np.ones((8, 8, 1))), mesh_shape=(8, 8, 1),
                          lattice_vectors=SQUARE, point_group="C4v",
                          k_fractional=_canonical((8, 8, 1)), lattice_tol=tol)
        _, tol = _validate_lattice(SQUARE, 1e-3)
        self.assertEqual(tol, 1e-3)
        with self.assertRaises(_LatticeNotSymmetric):
            _actions(rectangle, _group("C4v"), (8, 8, 1), 1e-3)
        self.assertEqual(_compatible(rectangle, (8, 8, 1), 1e-3), ())
        # a Geometry written with four digits (deviation ~ 1e-5) fits at 1e-3
        four = [[1.0, 0.0, 0.0], [0.5, 0.8660, 0.0], [0.0, 0.0, 1.0]]
        self.assertEqual(_compatible(four, (6, 6, 1), 1e-6), ())
        self.assertEqual(_compatible(four, (6, 6, 1), 1e-3), ("C6v",))
        with self.assertRaises(ValueError):
            lattice_point_groups(fixture("sc_1orb_dwave"), lattice_tol=0.1)
        with self.assertRaises(ValueError):
            gap_symmetry(fixture("sc_1orb_dwave"), point_group="C4v",
                         lattice_tol=0.1)

    def test_mixed_case_shape_keys(self):
        """hwave_sc reads CellShape / SubShape in any case (#306); the
        readers follow it."""
        ref = gap_symmetry(fixture("sc_1orb_dwave"), point_group="C4v")
        toml = copy_fixture("sc_1orb_dwave")

        def respell(c):
            param = c["mode"]["param"]
            param["cellshape"] = param.pop("CellShape")
            param["SUBSHAPE"] = param.pop("SubShape", [1, 1, 1])
        _edit_toml(toml, respell)
        got = gap_symmetry(toml, point_group="C4v")
        self.assertEqual(got.weights, ref.weights)
        self.assertEqual(sc_mesh(as_run(toml)), (8, 8, 1))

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


# ------------------------------------------------------- the decomposition

C4V_IRREPS = _group("C4v").irreps
C6V_IRREPS = _group("C6v").irreps


def _canonical(mesh):
    return tuple(np.arange(n, dtype=float) / n for n in mesh)


def _k_frame(lattice, mesh):
    """Frame coordinates ``(kx, ky)`` (e1, e2 of the frame anchored to a1)
    of ``k = 2 pi sum_a (i_a / N_a) b_a`` on the mesh, with ``a_i . b_j =
    delta_ij``; arrays of shape ``mesh``."""
    A = np.asarray(lattice, dtype=float)
    B = np.linalg.inv(A).T
    f = np.stack(np.meshgrid(*_canonical(mesh), indexing="ij"), axis=-1)
    k = 2.0 * np.pi * f @ B
    kf = k @ _frame(lattice).T
    return kf[..., 0], kf[..., 1]


def _unit(values):
    return values / np.linalg.norm(values)


def _square(lattice=SQUARE, mesh=(8, 8, 1)):
    kx, ky = _k_frame(lattice, mesh)
    return {
        "A1": np.cos(kx) + np.cos(ky),
        "A2": np.sin(kx) * np.sin(ky) * (np.cos(kx) - np.cos(ky)),
        "B1": np.cos(kx) - np.cos(ky),
        "B2": np.sin(kx) * np.sin(ky),
        "E": np.sin(kx),
    }


def _triangular(mesh=(6, 6, 1)):
    kx, ky = _k_frame(TRIANGULAR, mesh)
    dot = lambda d: kx * d[0] + ky * d[1]
    a1 = (1.0, 0.0)
    a2 = (0.5, math.sqrt(3.0) / 2.0)
    r120 = (-0.5, math.sqrt(3.0) / 2.0)
    r240 = (-0.5, -math.sqrt(3.0) / 2.0)
    return {
        "A1": np.cos(dot(a1)) + np.cos(dot(a2)) + np.cos(dot(r120)),
        "B1": np.sin(dot(a1)) + np.sin(dot(r120)) + np.sin(dot(r240)),
        "E2": np.cos(dot(a1)) - 0.5 * (np.cos(dot(r120)) + np.cos(dot(r240))),
    }


def _gap(values):
    return np.asarray(values)[None, None]


def _decompose(gap, lattice=SQUARE, point_group="C4v", mesh=None, **kwargs):
    mesh = tuple(gap.shape[2:5]) if mesh is None else mesh
    kwargs.setdefault("k_fractional", _canonical(mesh))
    return decompose(gap, mesh_shape=mesh, lattice_vectors=lattice,
                     point_group=point_group, **kwargs)


def _mix(phi_a, phi_b, wa, wb):
    return math.sqrt(wa) * _unit(phi_a) + math.sqrt(wb) * _unit(phi_b)


class TestDecompose(unittest.TestCase):
    """``decompose``: character projectors on the k mesh, in memory."""

    def assertWeights(self, result, expected, atol=1e-12):
        self.assertEqual(tuple(result.weights), _group(result.point_group).irreps)
        for irrep, weight in result.weights.items():
            self.assertAlmostEqual(weight, expected.get(irrep, 0.0), delta=atol,
                                   msg=irrep)

    def test_square_irreps(self):
        for irrep, values in _square().items():
            result = _decompose(_gap(values))
            self.assertWeights(result, {irrep: 1.0})
            self.assertEqual(result.dominant, irrep)
            self.assertEqual(result.tied_irreps, ())
            self.assertEqual(result.point_group, "C4v")
            self.assertEqual(result.frequency, "static")
        result = _decompose(_gap(_square()["B1"]))
        self.assertEqual(result.labels["B1"], "d_{x²−y²}")
        self.assertEqual(dict(result.labels), dict(_group("C4v").labels))

    def test_triangular_irreps(self):
        for irrep, values in _triangular().items():
            result = _decompose(_gap(values), lattice=TRIANGULAR, point_group="C6v")
            self.assertWeights(result, {irrep: 1.0})
            self.assertEqual(result.dominant, irrep)
            self.assertEqual(result.tied_irreps, ())

    def test_mixed_irreps(self):
        phi = _square()
        result = _decompose(_gap(_mix(phi["B1"], phi["A1"], 0.3, 0.7)))
        self.assertWeights(result, {"B1": 0.3, "A1": 0.7})
        self.assertEqual(result.dominant, "A1")
        phi = _triangular()
        result = _decompose(_gap(_mix(phi["B1"], phi["E2"], 0.3, 0.7)),
                            lattice=TRIANGULAR, point_group="C6v")
        self.assertWeights(result, {"B1": 0.3, "E2": 0.7})
        self.assertEqual(result.dominant, "E2")

    def test_gather_uses_inverse(self):
        mesh = (8, 8, 1)
        group = _group("C4v")
        actions, _, _ = _actions(SQUARE, group, mesh, 1e-6)
        gathers = _gathers(actions, mesh)
        self.assertEqual(len(gathers), len(group.elements))
        labels = [label for _, label, _ in group.elements]
        np.testing.assert_array_equal(gathers[labels.index("E")], np.arange(64))
        kx, ky = _k_frame(SQUARE, mesh)
        f = lambda x, y: np.cos(x) + 2.0 * np.sin(y)
        gathered = f(kx, ky).ravel()[gathers[labels.index("C4(90°)")]]
        # g^-1 k with g the 90 degree rotation: R(-90°) (kx, ky) = (ky, -kx)
        np.testing.assert_allclose(gathered, f(ky, -kx).ravel(), rtol=0, atol=1e-12)
        self.assertGreater(np.max(np.abs(gathered - f(-ky, kx).ravel())), 1.0)

    def test_rotated_lattice_same_weights(self):
        reference_gap = _mix(_square()["B1"], _square()["A1"], 0.3, 0.7)
        reference = _decompose(_gap(reference_gap))
        for lattice in (SQUARE_45, SQUARE_XZ, SQUARE_SWAPPED):
            phi = _square(lattice)
            values = _mix(phi["B1"], phi["A1"], 0.3, 0.7)
            # the same function in the frame of a1 is the same mesh array
            np.testing.assert_allclose(values, reference_gap, rtol=0, atol=1e-12)
            result = _decompose(_gap(values), lattice=lattice)
            self.assertWeights(result, dict(reference.weights))
            self.assertEqual(dict(result.labels), dict(reference.labels))
            self.assertEqual(result.dominant, reference.dominant)
            self.assertEqual(result.meta["action_basis"], "a1,a2")

    def test_dynamic_and_singletons(self):
        phi = _square()
        c = np.array([1.0, 1j, -0.5 + 2j, 0.3 - 0.1j])
        gap = _gap(phi["B1"][..., None] * c)
        self.assertEqual(gap.shape, (1, 1, 8, 8, 1, 4))
        result = _decompose(gap)
        self.assertWeights(result, {"B1": 1.0})
        self.assertEqual(result.frequency, "dynamic")
        gap = np.zeros((1, 1, 8, 8, 1, 4), dtype=complex)
        gap[0, 0, ..., 0] = math.sqrt(0.3) * _unit(phi["B1"])
        gap[0, 0, ..., 1] = math.sqrt(0.7) * _unit(phi["A1"]) * 1j
        result = _decompose(gap)
        self.assertWeights(result, {"B1": 0.3, "A1": 0.7})
        self.assertEqual(result.frequency, "dynamic")

    def test_ties(self):
        phi = _square()
        result = _decompose(_gap(_unit(phi["B1"]) + _unit(phi["A1"])))
        self.assertWeights(result, {"A1": 0.5, "B1": 0.5})
        self.assertEqual(result.dominant, "A1")
        self.assertEqual(result.tied_irreps, ("B1",))
        notes = result.meta["notes"]
        self.assertEqual(len(notes), 1)
        self.assertIn("A1", notes[0])
        self.assertIn("B1", notes[0])
        self.assertEqual(_decompose(_gap(phi["B1"])).meta["notes"], ())

    def test_tie_rule_earliest(self):
        weights = {"A1": 0.5 - 5e-13, "A2": 0.0, "B1": 0.5, "B2": 0.0, "E": 0.0}
        self.assertEqual(_dominant(weights, C4V_IRREPS), ("A1", ("B1",)))
        self.assertEqual(_dominant({"A1": 0.4, "B1": 0.6}, C4V_IRREPS), ("B1", ()))
        weights = {"A1": 0.5 - 2e-12, "A2": 0.0, "B1": 0.5, "B2": 0.0, "E": 0.0}
        self.assertEqual(_dominant(weights, C4V_IRREPS), ("B1", ()))
        weights = {"A1": 0.0, "A2": 0.0, "B1": 0.0, "B2": 0.0, "E1": 0.5,
                   "E2": 0.5}
        self.assertEqual(_dominant(weights, C6V_IRREPS), ("E1", ("E2",)))

    def _make(self, **changes):
        fields = dict(point_group="C4v",
                      weights={"A1": 0.7, "A2": 0.0, "B1": 0.3, "B2": 0.0, "E": 0.0},
                      dominant="A1", labels=dict(_group("C4v").labels),
                      parity_consistent=None, frequency="static", converged=None,
                      sources=(), meta={"notes": ()})
        fields.update(changes)
        return GapSymmetry(**fields)

    def test_gap_symmetry_direct_construction(self):
        weights = {"A1": 0.7, "A2": 0.0, "B1": 0.3, "B2": 0.0, "E": 0.0}
        meta = {"notes": ["a"], "nested": {"x": np.arange(3)}}
        result = self._make(weights=weights, meta=meta)
        weights["A1"] = 0.0
        meta["nested"]["x"][0] = 7
        self.assertEqual(result.weights["A1"], 0.7)
        with self.assertRaises(TypeError):
            result.weights["A1"] = 1.0
        with self.assertRaises(TypeError):
            result.labels["A1"] = "x"
        with self.assertRaises(TypeError):
            result.meta["notes"] = ()
        self.assertEqual(result.meta["nested"]["x"].tolist(), [0, 1, 2])
        assert_deep_frozen(result)
        self.assertLessEqual(result.completeness_residual, 1e-15)
        self.assertEqual(result.tied_irreps, ())
        tied = self._make(weights={"A1": 0.5, "A2": 0.0, "B1": 0.5, "B2": 0.0,
                                   "E": 0.0})
        self.assertEqual(tied.tied_irreps, ("B1",))
        inexact = self._make(weights={"A1": 0.7, "A2": 0.0, "B1": 0.3 + 5e-11,
                                      "B2": 0.0, "E": 0.0})
        self.assertAlmostEqual(inexact.completeness_residual, 5e-11, delta=1e-15)
        self.assertEqual(self._make(sources=(Path("x"),)).sources, (Path("x"),))
        bad = {
            "unknown irrep": dict(weights={"A1": 0.7, "A2": 0.0, "B1": 0.3, "B2": 0.0,
                                           "E": 0.0, "X": 0.0}),
            "missing irrep": dict(weights={"A1": 0.7, "B1": 0.3}),
            "dominant not in weights": dict(dominant="Z"),
            "dominant not the choice": dict(dominant="B1"),
            "sum 0.9": dict(weights={"A1": 0.6, "A2": 0.0, "B1": 0.3, "B2": 0.0,
                                     "E": 0.0}),
            "NaN": dict(weights={"A1": float("nan"), "A2": 0.0, "B1": 0.3, "B2": 0.0,
                                 "E": 0.0}),
            "negative": dict(weights={"A1": 1.1, "A2": -0.1, "B1": 0.0, "B2": 0.0,
                                      "E": 0.0}),
            "complex": dict(weights={"A1": 0.7 + 0j, "A2": 0.0, "B1": 0.3, "B2": 0.0,
                                     "E": 0.0}),
            "point group": dict(point_group="D4h"),
            "labels": dict(labels={"A1": "s"}),
            "frequency": dict(frequency="matsubara"),
            "parity": dict(parity_consistent="yes"),
            "converged": dict(converged=1),
            "sources list": dict(sources=["x"]),
            "sources str": dict(sources=("x",)),
            "meta": dict(meta=None),
        }
        for what, change in bad.items():
            with self.assertRaises(ValueError, msg=what):
                self._make(**change)
        for name in ("completeness_residual", "tied_irreps"):
            with self.assertRaises(TypeError, msg=name):
                self._make(**{name: 0.0})

    def test_contract_refusals(self):
        b1 = _gap(_square()["B1"])
        with self.assertRaises(_InvalidGap) as ctx:
            _decompose(b1[0], mesh=(8, 8, 1))
        self.assertIn("rank", str(ctx.exception))
        with self.assertRaises(_InvalidGap):
            _decompose(np.repeat(np.repeat(b1, 2, axis=0), 2, axis=1))
        with self.assertRaises(ValueError) as ctx:
            _decompose(b1, mesh=(8, 8, True))
        self.assertNotIsInstance(ctx.exception, _InvalidGap)
        self.assertIn("mesh_shape", str(ctx.exception))
        nan = b1.astype(complex)
        nan[0, 0, 3, 5, 0] = complex(1.0, float("nan"))
        nan[0, 0, 6, 1, 0] = float("inf")
        with self.assertRaises(_InvalidGap) as ctx:
            _decompose(nan)
        self.assertIn("(0, 0, 3, 5, 0)", str(ctx.exception))
        with self.assertRaises(_ZeroGap):
            _decompose(np.zeros_like(b1))
        with self.assertRaises(ValueError) as ctx:
            _decompose(b1, point_group="D4h")
        self.assertNotIsInstance(ctx.exception, _InvalidGap)
        self.assertIn("point_group", str(ctx.exception))
        with self.assertRaises(_InvalidGap):
            _decompose(b1.astype(object))
        with self.assertRaises(_InvalidGap):
            _decompose(b1.astype(str))
        with self.assertRaises(_InvalidGap):
            _decompose(b1 > 0)
        with self.assertRaises(_InvalidLattice):
            _decompose(b1, lattice=[[1, 0, 0], [2, 0, 0], [0, 0, 1]])
        with self.assertRaises(_LatticeNotSymmetric):
            _decompose(b1, lattice=TRIANGULAR)
        with self.assertRaises(_MeshNotInvariant):
            _decompose(_gap(np.ones((8, 6, 1))))

    def test_mesh_shape_mismatch(self):
        with self.assertRaises(_InvalidGap) as ctx:
            _decompose(_gap(_square()["B1"]), mesh=(8, 4, 1))
        self.assertIn("mesh_shape", str(ctx.exception))

    def test_k_fractional_required(self):
        b1 = _gap(_square()["B1"])
        with self.assertRaises(TypeError):
            decompose(b1, mesh_shape=(8, 8, 1), lattice_vectors=SQUARE,
                      point_group="C4v")
        for value in (None, _canonical((8, 8, 1))[:2], "abc", 3.0,
                      _canonical((8, 8, 1)) + (np.zeros(1),)):
            with self.assertRaises(_InvalidGap, msg=repr(value)) as ctx:
                _decompose(b1, k_fractional=value)
            self.assertIn("k_fractional", str(ctx.exception))

    def test_shuffled_k_fractional_refused(self):
        b1 = _gap(_square()["B1"])
        mesh = (8, 8, 1)
        permuted = _canonical(mesh)[1][[1, 0, 2, 3, 4, 5, 6, 7]]
        nan = _canonical(mesh)[0].copy()
        nan[3] = float("nan")
        cases = {
            0: (_canonical(mesh)[0] + 1e-6,) + _canonical(mesh)[1:],
            1: (_canonical(mesh)[0], permuted, _canonical(mesh)[2]),
            2: _canonical(mesh)[:2] + (np.zeros(1, dtype=complex),),
        }
        cases_nan = (nan,) + _canonical(mesh)[1:]
        short = (_canonical(mesh)[0][:7],) + _canonical(mesh)[1:]
        two_d = (_canonical(mesh)[0][None],) + _canonical(mesh)[1:]
        for axis, value in list(cases.items()) + [(0, cases_nan), (0, short),
                                                  (0, two_d)]:
            with self.assertRaises(_InvalidGap, msg=axis) as ctx:
                _decompose(b1, k_fractional=value)
            self.assertIn("axis {}".format(axis), str(ctx.exception))
        reference = _decompose(b1)
        for shift in (1.0, -1.0, 3.0):
            shifted = tuple(k + shift for k in _canonical(mesh))
            result = _decompose(b1, k_fractional=shifted)
            self.assertWeights(result, dict(reference.weights))
        as_lists = tuple(k.tolist() for k in _canonical(mesh))
        self.assertWeights(_decompose(b1, k_fractional=as_lists),
                           dict(reference.weights))

    def test_fftshifted_refused(self):
        mesh = (8, 8, 1)
        phi = _square()
        values = _gap(_mix(phi["B1"], phi["E"], 0.3, 0.7))
        shifted = np.fft.fftshift(values, axes=(2, 3, 4))
        axes = tuple((np.arange(n) - n // 2) / n for n in mesh[:2]) + (np.zeros(1),)
        with self.assertRaises(_InvalidGap) as ctx:
            _decompose(shifted, k_fractional=axes)
        self.assertIn("axis 0", str(ctx.exception))
        result = _decompose(values)
        self.assertWeights(result, {"B1": 0.3, "E": 0.7})

    def test_precision(self):
        phi = _square()
        values = _gap(_mix(phi["B1"], phi["A1"], 0.3, 0.7))
        reference = _decompose(values.astype(np.complex128))
        single = _decompose(values.astype(np.float32))
        self.assertWeights(single, dict(reference.weights), atol=1e-6)
        self.assertWeights(_decompose(values.astype(np.complex64)),
                           dict(reference.weights), atol=1e-6)
        for scale in (1e-200, 1e200):
            self.assertWeights(_decompose(values * scale), dict(reference.weights))
            self.assertWeights(_decompose(values * scale * (1 - 1j)),
                               dict(reference.weights))
        self.assertWeights(_decompose(values.real), dict(reference.weights))
        self.assertWeights(_decompose(values.tolist(), mesh=(8, 8, 1)),
                           dict(reference.weights))

    def test_extreme_magnitudes(self):
        phi = _square()
        values = _gap(_mix(phi["B1"], phi["A1"], 0.3, 0.7))
        reference = _decompose(values)
        # components near the largest float: |gap| overflows, the components
        # do not
        huge = values / np.max(np.abs(values)) * 1.5e308
        self.assertTrue(np.all(np.isfinite(huge)))
        self.assertWeights(_decompose(huge), dict(reference.weights))
        both = huge.real + 1j * huge.real
        self.assertFalse(np.all(np.isfinite(np.abs(both))))
        self.assertWeights(_decompose(both), dict(reference.weights))
        # a subnormal gap is refused (too few significant bits), as a
        # ValueError, never an internal error
        for tiny in (1e-310, 5e-324):
            with self.assertRaises(_InvalidGap, msg=tiny) as ctx:
                _decompose(values / np.max(np.abs(values)) * tiny)
            self.assertIn("subnormal", str(ctx.exception))

    def test_empty_frequency_axis(self):
        with self.assertRaises(_InvalidGap) as ctx:
            _decompose(np.zeros((1, 1, 8, 8, 1, 0), dtype=complex))
        self.assertIn("frequency axis", str(ctx.exception))
        self.assertIn("nω = 0", str(ctx.exception))

    def test_direct_construction_messages(self):
        base = dict(point_group="C4v", dominant="A1",
                    labels=dict(_group("C4v").labels), parity_consistent=None,
                    frequency="static", converged=None, sources=(), meta={})
        weights = {g: 0.0 for g in C4V_IRREPS}
        with self.assertRaises(ValueError) as ctx:
            GapSymmetry(weights=dict(weights, A1=1.5, B1=-0.5), **base)
        self.assertIn("[-1e-12, 1 + 1e-10]", str(ctx.exception))
        with self.assertRaises(ValueError) as ctx:
            GapSymmetry(weights=dict(weights, A1=0.9), **base)
        self.assertIn("they deviate from 1 by 0.1, more than 1e-10",
                      str(ctx.exception))

    def test_frozen_result(self):
        result = _decompose(_gap(_square()["B1"]))
        assert_deep_frozen(result)
        self.assertNotIn("tied_irreps", result.meta)
        self.assertNotIn("completeness_residual", result.meta)
        self.assertLessEqual(result.completeness_residual, 1e-10)
        self.assertEqual(result.meta["hamiltonian_symmetry"], "not checked")
        self.assertEqual(result.meta["action_basis"], "a1,a2")
        self.assertIsInstance(result.meta["notes"], tuple)
        self.assertIsInstance(result.meta["lattice_deviation"], float)
        self.assertLessEqual(result.meta["lattice_deviation"], 1e-15)
        self.assertIsNone(result.parity_consistent)
        self.assertIsNone(result.converged)
        self.assertEqual(result.sources, ())
        for weight in result.weights.values():
            self.assertIs(type(weight), float)
        with self.assertRaises(TypeError):
            result.weights["B1"] = 0.0
        with self.assertRaises(dataclasses.FrozenInstanceError):
            result.dominant = "A1"
        layered = _decompose(np.repeat(_gap(_square(SQUARE, (4, 4, 1))["B1"]), 2,
                                       axis=4))
        self.assertEqual(layered.meta["action_basis"], "a1,a2,a3")
        self.assertWeights(layered, {"B1": 1.0})


# ------------------------------------------------------- gap_symmetry on runs

#: recorded at implementation (flex_1orb_dynamic, C4v): a pure B1 gap
#: (the other weights below 1e-29). The purity is structural, not evidence
#: about the dynamics: the tutorial t' (on (1,1) and (-1,-1) only) breaks the
#: σv mirrors, which would mix A2 into B1, but on the 4 x 4 mesh every k
#: orbit is special (i, j in {0, 1, 2, 3} with -1 = 3 and -2 = 2, so no orbit
#: has the eight points of a generic one) and the A2 subspace is empty
FLEX_DOMINANT = "B1"
FLEX_WEIGHTS = {"A1": 0.0, "A2": 0.0, "B1": 1.0, "B2": 0.0, "E": 0.0}
ORBITAL_HINT = "the decomposition needs orbital representation matrices, not available yet"
HAMILTONIAN_NOTE = ("the Hamiltonian's symmetry is not checked: the weights describe "
                    "the gap only")
#: the C4v character table (classes E, 2C4, C2, 2σv, 2σd), for the oracle
_C4V_TABLE = {"A1": (1, 1, 1, 1, 1), "A2": (1, 1, 1, -1, -1), "B1": (1, -1, 1, 1, -1),
              "B2": (1, -1, 1, -1, 1), "E": (2, 0, -2, 0, 0)}
#: the eight operations of the unit square on mesh indices, with their class
_SQUARE_MAPS = ((0, lambda i, j: (i, j)), (1, lambda i, j: (j, -i)),
                (1, lambda i, j: (-j, i)), (2, lambda i, j: (-i, -j)),
                (3, lambda i, j: (i, -j)), (3, lambda i, j: (-i, j)),
                (4, lambda i, j: (j, i)), (4, lambda i, j: (-j, -i)))


def _oracle_weights(values):
    """C4v weights of a static ``(N, N)`` array by explicit index maps."""
    n = values.shape[0]
    i, j = np.indices(values.shape)
    moved = [(cls, values[tuple(np.mod(m(i, j), n))]) for cls, m in _SQUARE_MAPS]
    norm = np.sum(np.abs(values) ** 2)
    out = {}
    for irrep, chars in _C4V_TABLE.items():
        proj = sum(chars[cls] * x for cls, x in moved) * chars[0] / 8.0
        out[irrep] = float(np.sum(np.abs(proj) ** 2) / norm)
    return out


def _odd_fraction(gap):
    """``Σ|Δ − Δ(−k)|² / (4 Σ|Δ|²)`` over every axis of a one-orbital gap."""
    flipped = gap
    for axis in (2, 3, 4):
        n = gap.shape[axis]
        flipped = np.take(flipped, (-np.arange(n)) % n, axis=axis)
    return float(np.sum(np.abs(gap - flipped) ** 2) / (4.0 * np.sum(np.abs(gap) ** 2)))


def _replacing_gap(**changes):
    """A stand-in for ``pairing._read_pairing_gap`` returning the real gap
    with ``changes`` applied (``meta`` entries merged)."""
    real = results_pairing._read_pairing_gap
    meta_changes = changes.pop("meta", {})

    def fake(*args, **kwargs):
        gap = real(*args, **kwargs)
        meta = dict(gap.meta)
        meta.update(meta_changes)
        return dataclasses.replace(gap, meta=meta, **changes)
    return mock.patch.object(results_pairing, "_read_pairing_gap", side_effect=fake)


def _cubic(mesh=(4, 4, 4)):
    """``(kx, ky, kz)`` on the canonical mesh of the cubic lattice."""
    f = np.meshgrid(*_canonical(mesh), indexing="ij")
    return tuple(2.0 * np.pi * x for x in f)


class TestParityInversion(unittest.TestCase):
    """``parity_consistent`` compares Δ(k) with Δ(−k) on the mesh, not the
    in-plane C2: on a mesh with Nz > 1 the two differ."""

    @staticmethod
    def _parity(values, pairing_type, frequency="static", selection=None):
        values = _gap(values)
        result = _decompose(values)
        gap = mock.Mock(pairing_type=pairing_type, frequency=frequency,
                        meta={"sector_selection": selection}, gap=values)
        return result, results_symmetry._parity(result, gap)

    def test_three_dimensional_mesh(self):
        kx, ky, kz = _cubic()
        cases = (
            # (gap, pairing type, expected, dominant C4v irrep)
            (np.sin(kx) * np.sin(kz), "singlet", True, "E"),
            (np.sin(kz), "triplet", True, "A1"),
            (np.sin(kz), "singlet", False, "A1"),
            (np.sin(kx) * np.sin(kz), "triplet", False, "E"),
            (np.sin(kx), "triplet", True, "E"),
            (np.sin(kx), "singlet", False, "E"),
            (np.cos(kx) - np.cos(ky), "singlet", True, "B1"),
            (np.cos(kx) - np.cos(ky), "triplet", False, "B1"),
        )
        for values, pairing_type, expected, dominant in cases:
            with self.subTest(pairing_type=pairing_type, dominant=dominant,
                              expected=expected):
                result, (parity, note) = self._parity(values, pairing_type)
                self.assertEqual(result.meta["action_basis"], "a1,a2,a3")
                self.assertEqual(result.dominant, dominant)
                self.assertAlmostEqual(result.weights[dominant], 1.0, delta=1e-12)
                self.assertIs(parity, expected)
                self.assertIsNone(note)

    def test_dynamic_channel_three_dimensional(self):
        kx, ky, kz = _cubic()
        # distinct, non-proportional slices, all even under k -> -k
        even = np.stack([np.sin(kx) * np.sin(kz), np.cos(kx) - np.cos(ky),
                         2.0 * np.sin(ky) * np.sin(kz) + np.cos(kz)], axis=-1)
        _, (parity, _) = self._parity(even, "singlet", "dynamic", "channel")
        self.assertIs(parity, True)
        _, (parity, _) = self._parity(even, "triplet", "dynamic", "channel")
        self.assertIs(parity, False)
        # a gap whose slices mix the parities differently: the weights are
        # those of k -> -k at the same frequency (the frequency axis is
        # never reversed)
        rng = np.random.default_rng(11)
        shape = (4, 4, 4, 3)
        values = rng.normal(size=shape) + 1j * rng.normal(size=shape)
        values[..., 0] += 3.0 * np.sin(kz)
        values[..., 2] += 5.0 * np.cos(kx)
        inverse = [(-np.arange(n)) % n for n in shape[:3]]
        flipped = values[np.ix_(*inverse)]          # frequency order unchanged
        norm = np.sum(np.abs(values) ** 2)
        oracle_odd = np.sum(np.abs(values - flipped) ** 2) / (4.0 * norm)
        reversed_odd = (np.sum(np.abs(values - flipped[..., ::-1]) ** 2)
                        / (4.0 * norm))
        self.assertGreater(abs(oracle_odd - reversed_odd), 1e-2)
        even_w, odd_w = results_symmetry._inversion_weights(_gap(values))
        self.assertAlmostEqual(odd_w, oracle_odd, delta=1e-13)
        self.assertAlmostEqual(even_w, 1.0 - oracle_odd, delta=1e-13)
        for w in range(shape[3]):
            with self.subTest(slice=w):
                x, f = values[..., w], flipped[..., w]
                odd = np.sum(np.abs(x - f) ** 2) / (4.0 * np.sum(np.abs(x) ** 2))
                self.assertAlmostEqual(
                    results_symmetry._inversion_weights(_gap(x[..., None]))[1],
                    odd, delta=1e-13)

    def test_odd_sized_mesh(self):
        # odd N: the inversion indices are [0, N-1, ..., 1]
        mesh = (5, 5, 3)
        for n in mesh:
            self.assertEqual(((-np.arange(n)) % n).tolist(),
                             [0] + list(range(n - 1, 0, -1)))
        rng = np.random.default_rng(5)
        values = rng.normal(size=mesh) + 1j * rng.normal(size=mesh)
        flipped = values[[0, 4, 3, 2, 1]][:, [0, 4, 3, 2, 1]][:, :, [0, 2, 1]]
        odd = np.sum(np.abs(values - flipped) ** 2) / (
            4.0 * np.sum(np.abs(values) ** 2))
        self.assertAlmostEqual(results_symmetry._inversion_weights(_gap(values))[1],
                               odd, delta=1e-13)
        kx, ky, kz = _cubic(mesh)
        for gap, pairing_type, expected in (
                (np.sin(kx) * np.sin(kz), "singlet", True),
                (np.sin(kz), "triplet", True),
                (np.sin(kz), "singlet", False),
                (np.sin(kx) * np.sin(kz), "triplet", False),
                (np.cos(kx) + np.cos(ky) + np.cos(kz), "singlet", True)):
            with self.subTest(pairing_type=pairing_type, expected=expected):
                result, (parity, _) = self._parity(gap, pairing_type)
                self.assertEqual(result.meta["action_basis"], "a1,a2,a3")
                self.assertIs(parity, expected)

    def test_inversion_weights(self):
        kx, ky, kz = _cubic()
        values = _gap(np.sin(kz) + 0.5 * np.cos(kx) * np.sin(ky) ** 2)
        even, odd = results_symmetry._inversion_weights(values)
        self.assertAlmostEqual(even + odd, 1.0, delta=1e-14)
        self.assertAlmostEqual(odd, _odd_fraction(values), delta=1e-14)
        # scale-free
        for scale in (1e-300, 1e300):
            self.assertAlmostEqual(
                results_symmetry._inversion_weights(values * scale)[1], odd,
                delta=1e-14)

    def test_one_layer_mesh_matches_c2_irreps(self):
        # on a one-layer mesh k -> -k is the in-plane C2: the odd part is the
        # weight of the irreps odd under C2 (the earlier rule)
        rng = np.random.default_rng(7)
        for lattice, group, mesh in ((SQUARE, "C4v", (8, 8, 1)),
                                     (TRIANGULAR, "C6v", (6, 6, 1))):
            values = _gap(rng.normal(size=mesh) + 1j * rng.normal(size=mesh))
            result = _decompose(values, lattice=lattice, point_group=group)
            odd = math.fsum(w for g, w in result.weights.items()
                            if g in _group(group).odd)
            self.assertAlmostEqual(
                results_symmetry._inversion_weights(values)[1], odd, delta=1e-12)

    def test_gap_symmetry_three_dimensional(self):
        toml = fixture("sc_1orb_dwave")
        run = as_run(toml)
        real_lattice = sc_lattice(run)
        real_gap = read_pairing_gap(toml)
        mesh = (4, 4, 4)
        lattice = dataclasses.replace(real_lattice, mesh=mesh)
        kx, _, kz = _cubic(mesh)
        for values, pairing_type, expected in (
                (np.sin(kx) * np.sin(kz), "singlet", True),
                (np.sin(kz), "triplet", True),
                (np.sin(kz), "singlet", False)):
            gap = dataclasses.replace(
                real_gap, gap=_gap(values).astype(complex),
                k_fractional=_canonical(mesh), pairing_type=pairing_type)
            with mock.patch.object(results_symmetry, "sc_lattice",
                                   return_value=lattice), \
                    mock.patch.object(results_pairing, "_read_pairing_gap",
                                      return_value=gap):
                result = gap_symmetry(toml, point_group="C4v")
            with self.subTest(pairing_type=pairing_type, expected=expected):
                self.assertEqual(result.meta["action_basis"], "a1,a2,a3")
                self.assertIs(result.parity_consistent, expected)


class TestGapSymmetryRuns(unittest.TestCase):
    """``gap_symmetry`` on real hwave_sc runs."""

    @classmethod
    def setUpClass(cls):
        cls.dwave = fixture("sc_1orb_dwave")
        cls.flex = fixture("flex_1orb_dynamic")

    def test_dwave_run(self):
        result = gap_symmetry(self.dwave, point_group="C4v")
        self.assertEqual(result.dominant, "B1")
        self.assertGreaterEqual(result.weights["B1"], 1.0 - 1e-8)
        self.assertIs(result.parity_consistent, True)
        self.assertIs(result.converged, True)
        self.assertEqual(result.frequency, "static")
        self.assertEqual(result.point_group, "C4v")
        self.assertEqual(result.labels["B1"], "d_{x²−y²}")
        self.assertEqual(result.sources[-1].name, "geom.dat")
        gap = read_pairing_gap(self.dwave)
        self.assertEqual(result.sources[:-1], gap.sources)
        self.assertEqual(result.meta["action_basis"], "a1,a2")
        self.assertEqual(result.meta["hamiltonian_symmetry"], "not checked")
        self.assertIn(HAMILTONIAN_NOTE, result.meta["notes"])
        self.assertNotIn("parity_note", result.meta)
        self.assertLessEqual(result.completeness_residual, 1e-10)
        assert_deep_frozen(result)
        self.assertEqual(lattice_point_groups(self.dwave), ("C4v",))

    def test_brute_force_oracle(self):
        result = gap_symmetry(self.dwave, point_group="C4v")
        values = read_pairing_gap(self.dwave).gap[0, 0, :, :, 0]
        for irrep, weight in _oracle_weights(values).items():
            self.assertAlmostEqual(result.weights[irrep], weight, delta=1e-12,
                                   msg=irrep)

    def test_odd_weight_vs_parity_residual(self):
        result = gap_symmetry(self.dwave, point_group="C4v")
        gap = read_pairing_gap(self.dwave)
        self.assertAlmostEqual(result.weights["E"], _odd_fraction(gap.gap),
                               delta=1e-12)
        n_k = gap.gap[0, 0].size
        self.assertLessEqual(result.weights["E"],
                             n_k * gap.parity_residual ** 2 / 4.0 + 1e-15)

    def test_flex_dynamic_run(self):
        result = gap_symmetry(self.flex, point_group="C4v")
        gap = read_pairing_gap(self.flex)
        self.assertEqual(result.frequency, "dynamic")
        self.assertEqual(gap.meta["sector_selection"], "channel")
        self.assertLessEqual(result.completeness_residual, 1e-10)
        self.assertIs(result.parity_consistent, True)
        self.assertIs(result.converged, gap.converged)
        self.assertAlmostEqual(result.weights["E"], _odd_fraction(gap.gap),
                               delta=1e-12)
        n_total = gap.gap[0, 0].size          # N_k · nω
        self.assertLessEqual(result.weights["E"],
                             n_total * gap.parity_residual ** 2 / 4.0 + 1e-15)
        self.assertEqual(result.dominant, FLEX_DOMINANT)
        for irrep, weight in FLEX_WEIGHTS.items():
            self.assertAlmostEqual(result.weights[irrep], weight, delta=1e-6,
                                   msg=irrep)


class TestGapSymmetryCopies(unittest.TestCase):
    """``gap_symmetry`` on edited copies of ``sc_1orb_dwave``."""

    def test_hand_written_gap_dat(self):
        toml = copy_fixture("sc_1orb_dwave")
        lines = ["# kx ky kz Re(sigma_00) Im(sigma_00)"]
        for i in range(8):
            for j in range(8):
                kx, ky = (2.0 * np.pi * n / 8 for n in (i, j))
                value = np.cos(kx) - np.cos(ky)
                kx, ky = (k - 2.0 * np.pi if k > np.pi else k for k in (kx, ky))
                lines.append("{:.8f} {:.8f} {:.8f} {:.8e} {:.8e}".format(
                    kx, ky, 0.0, value, 0.0))
        (toml.parent / "output" / "gap.dat").write_text("\n".join(lines) + "\n")
        result = gap_symmetry(toml, point_group="C4v")
        self.assertEqual(result.dominant, "B1")
        self.assertAlmostEqual(result.weights["B1"], 1.0, delta=1e-7)
        self.assertIs(result.parity_consistent, True)

    def test_attractive_u_swave(self):
        # the same model with U = -1, rerun: an s-wave (A1) gap
        toml = copy_fixture("sc_1orb_dwave")
        intra = toml.parent / "coulombintra.dat"
        text = intra.read_text()
        self.assertEqual(text.count("2.000000000000"), 1)
        intra.write_text(text.replace("2.000000000000", "-1.000000000000"))
        run_input(toml)
        _run_sc(toml)
        result = gap_symmetry(toml, point_group="C4v")
        self.assertEqual(result.dominant, "A1")
        self.assertGreaterEqual(result.weights["A1"], 1.0 - 1e-8)
        self.assertIs(result.parity_consistent, True)
        self.assertIs(result.converged, True)
        values = read_pairing_gap(toml).gap[0, 0, :, :, 0]
        for irrep, weight in _oracle_weights(values).items():
            self.assertAlmostEqual(result.weights[irrep], weight, delta=1e-12,
                                   msg=irrep)

    def _triangular_copy(self):
        toml = copy_fixture("sc_1orb_dwave")
        (toml.parent / "geom.dat").write_text(
            "1.0 0.0 0.0\n0.5 {!r} 0.0\n0.0 0.0 1.0\n1\n0.0 0.0 0.0\n".format(
                math.sqrt(3.0) / 2.0))
        return toml

    def test_c4v_on_triangular_refused(self):
        toml = self._triangular_copy()
        geom = toml.parent / "geom.dat"
        with self.assertRaises(UnsupportedLayoutError) as ctx:
            gap_symmetry(toml, point_group="C4v")
        self.assertEqual(ctx.exception.path.resolve(), geom.resolve())
        self.assertIn("C6v", ctx.exception.hint)
        self.assertIn("this lattice and mesh support C6v", ctx.exception.hint)
        self.assertEqual(lattice_point_groups(toml), ("C6v",))
        # the decomposition runs in C6v (the gap is not the model's, but it
        # is a function on the mesh)
        result = gap_symmetry(toml, point_group="C6v")
        self.assertLessEqual(result.completeness_residual, 1e-10)

    def test_nx_ne_ny_refused(self):
        toml = copy_fixture("sc_1orb_dwave")
        _edit_toml(toml, lambda c: c["mode"]["param"].update(CellShape=[8, 4, 1]))
        run_input(toml)
        _run_sc(toml)
        self.assertEqual(read_pairing_gap(toml).gap.shape[2:], (8, 4, 1))
        with self.assertRaises(UnsupportedLayoutError) as ctx:
            gap_symmetry(toml, point_group="C4v")
        self.assertEqual(ctx.exception.path.resolve(), toml.resolve())
        self.assertEqual(ctx.exception.hint, "the lattice and k mesh are not invariant "
                         "under any supported group (C4v, C6v)")
        self.assertEqual(lattice_point_groups(toml), ())

    def test_nan_geometry_raises(self):
        toml = copy_fixture("sc_1orb_dwave")
        geom = toml.parent / "geom.dat"
        lines = geom.read_text().splitlines()
        lines[1] = "  nan 1.0 0.0"
        geom.write_text("\n".join(lines) + "\n")
        for call in (lambda: lattice_point_groups(toml),
                     lambda: gap_symmetry(toml, point_group="C4v")):
            with self.assertRaises(UnsupportedLayoutError) as ctx:
                call()
            self.assertEqual(ctx.exception.path.resolve(), geom.resolve())
            self.assertIn("geom.dat", str(ctx.exception))
        self.assertEqual(ctx.exception.hint,
                         "fix the lattice vectors of the Geometry file")

    def test_zero_gap_refused(self):
        toml = copy_fixture("sc_1orb_dwave")
        gap_file = toml.parent / "output" / "gap.dat"
        lines = gap_file.read_text().splitlines()
        rows = [" ".join(line.split()[:3] + ["0.00000000e+00"] * 2)
                for line in lines[1:]]
        gap_file.write_text("\n".join(lines[:1] + rows) + "\n")
        with self.assertRaises(UnsupportedLayoutError) as ctx:
            gap_symmetry(toml, point_group="C4v")
        self.assertEqual(ctx.exception.path.resolve(), gap_file.resolve())
        self.assertEqual(ctx.exception.hint, "regenerate the gap with hwave_sc")
        self.assertIn("zero", str(ctx.exception))

    def test_exception_order(self):
        # the lattice and the mesh are read before the gap: unlike
        # read_pairing_gap, a bad CellShape wins over a bad frequency, and a
        # missing Geometry over a bad CellShape and over a missing gap.dat
        toml = copy_fixture("sc_1orb_dwave")
        _edit_toml(toml, lambda c: (c["eliashberg"].update(frequency="bogus"),
                                    c["mode"]["param"].update(CellShape=[0, 8, 1])))
        with self.assertRaises(UnsupportedLayoutError) as ctx:
            gap_symmetry(toml, point_group="C4v")
        self.assertIn("CellShape", str(ctx.exception))
        (toml.parent / "geom.dat").unlink()
        with self.assertRaises(MissingOutputError) as ctx:
            gap_symmetry(toml, point_group="C4v")
        self.assertIn("geom.dat", str(ctx.exception))
        toml = copy_fixture("sc_1orb_dwave")
        (toml.parent / "geom.dat").unlink()
        (toml.parent / "output" / "gap.dat").unlink()
        with self.assertRaises(MissingOutputError) as ctx:
            gap_symmetry(toml, point_group="C4v")
        self.assertIn("geom.dat", str(ctx.exception))
        # a bad frequency alone is the gap reader's refusal
        toml = copy_fixture("sc_1orb_dwave")
        _edit_toml(toml, lambda c: c["eliashberg"].update(frequency="bogus"))
        with self.assertRaises(UnsupportedLayoutError) as ctx:
            gap_symmetry(toml, point_group="C4v")
        self.assertIn("[eliashberg] frequency = 'bogus'", str(ctx.exception))
        # the arguments before any file: a bad point group with no input
        with self.assertRaises(ValueError) as ctx:
            gap_symmetry(toml.parent / "absent.toml", point_group="D4h")
        self.assertNotIsInstance(ctx.exception, UnsupportedLayoutError)

    def test_not_converged(self):
        toml = fixture("sc_1orb_dwave")
        note = results_pairing.LAST_ITERATE_NOTE
        with _replacing_gap(converged=False, meta={"notes": [note]}):
            result = gap_symmetry(toml, point_group="C4v")
        self.assertIs(result.converged, False)
        self.assertIn(note, result.meta["notes"])
        self.assertIn(HAMILTONIAN_NOTE, result.meta["notes"])

    def test_parity_rules(self):
        toml = fixture("sc_1orb_dwave")
        # a triplet B1 gap breaks the parity; an odd one does not
        with _replacing_gap(pairing_type="triplet"):
            self.assertIs(gap_symmetry(toml, point_group="C4v").parity_consistent,
                          False)
        real = read_pairing_gap(toml)
        kx = 2.0 * np.pi * real.k_fractional[0][:, None, None]
        odd = np.broadcast_to(np.sin(kx), real.gap.shape[2:])[None, None]
        with _replacing_gap(pairing_type="triplet", gap=odd.astype(complex)):
            result = gap_symmetry(toml, point_group="C4v")
        self.assertEqual(result.dominant, "E")
        self.assertIs(result.parity_consistent, True)
        with _replacing_gap(gap=odd.astype(complex)):
            self.assertIs(gap_symmetry(toml, point_group="C4v").parity_consistent,
                          False)
        # an unknown pairing type is not checked
        with _replacing_gap(pairing_type=None):
            result = gap_symmetry(toml, point_group="C4v")
        self.assertIsNone(result.parity_consistent)
        self.assertIn("pairing type", result.meta["parity_note"])
        # a dynamic gap outside the channel sector is not checked
        dyn = real.gap[..., None]
        with _replacing_gap(frequency="dynamic", gap=dyn,
                            meta={"sector_selection": "strict"}):
            result = gap_symmetry(toml, point_group="C4v")
        self.assertEqual(result.frequency, "dynamic")
        self.assertIsNone(result.parity_consistent)
        self.assertEqual(result.meta["parity_note"],
                         "odd-frequency pairing reverses the spatial parity; not "
                         "checked for sector_selection = 'strict'")
        with _replacing_gap(frequency="dynamic", gap=dyn,
                            meta={"sector_selection": "channel"}):
            self.assertIs(gap_symmetry(toml, point_group="C4v").parity_consistent,
                          True)

    def test_geometry_read_once(self):
        toml = fixture("sc_1orb_dwave")
        with mock.patch.object(_io, "read_geometry", wraps=_io.read_geometry) as spy:
            gap_symmetry(toml, point_group="C4v")
        self.assertEqual(spy.call_count, 1)
        with mock.patch.object(_io, "read_geometry", wraps=_io.read_geometry) as spy:
            read_pairing_gap(toml)
        self.assertGreaterEqual(spy.call_count, 1)


class TestGapSymmetryRefusals(unittest.TestCase):
    """Runs outside the scope (one orbital, not spin-orbital) and bad
    arguments."""

    @classmethod
    def setUpClass(cls):
        cls.two_orbital = fixture("sc_static")
        cls.so = fixture("so_rpa")

    def _refused(self, toml):
        with mock.patch.object(results_pairing, "_read_pairing_gap",
                               side_effect=AssertionError("gap read")) as reader:
            with self.assertRaises(UnsupportedLayoutError) as ctx:
                gap_symmetry(toml, point_group="C4v")
        reader.assert_not_called()
        self.assertEqual(ctx.exception.hint, ORBITAL_HINT)
        self.assertEqual(ctx.exception.path.name, "geom.dat")
        return ctx.exception

    def test_two_orbital_refused(self):
        exc = self._refused(self.two_orbital)
        self.assertIn("2 orbitals", str(exc))

    def test_spin_orbital_refused(self):
        exc = self._refused(self.so)
        self.assertIn("spin-orbital", str(exc))

    def test_bad_arguments(self):
        with mock.patch.object(results_symmetry, "sc_lattice",
                               side_effect=AssertionError("read")) as reader:
            for kwargs in (dict(point_group="D4h"), dict(point_group="c4v"),
                           dict(point_group=None),
                           dict(point_group="C4v", lattice_tol=-1),
                           dict(point_group="C4v", lattice_tol=float("nan")),
                           dict(point_group="C4v", lattice_tol=True)):
                with self.assertRaises(ValueError, msg=kwargs) as ctx:
                    gap_symmetry(self.two_orbital, **kwargs)
                self.assertNotIsInstance(ctx.exception, UnsupportedLayoutError)
        reader.assert_not_called()


# ------------------------------------------------------------- the docs page

#: the page of the point-group decomposition, in each language
DOCS_PAGES = {lang: REPO / "docs" / lang / "source" / "howtouse" / "results_symmetry.rst"
              for lang in ("en", "ja")}


def _code_blocks(path):
    """``[(language, caption, text)]`` of the ``code-block`` directives of an
    rst page, in order, the text dedented."""
    import textwrap
    lines = path.read_text(encoding="utf-8").splitlines()
    blocks = []
    i = 0
    while i < len(lines):
        line = lines[i]
        if not line.startswith(".. code-block::"):
            i += 1
            continue
        language = line.split("::", 1)[1].strip()
        caption = None
        i += 1
        while i < len(lines) and lines[i].strip().startswith(":"):
            option = lines[i].strip()
            if option.startswith(":caption:"):
                caption = option[len(":caption:"):].strip()
            i += 1
        body = []
        while i < len(lines) and (not lines[i].strip() or lines[i].startswith("   ")):
            body.append(lines[i])
            i += 1
        blocks.append((language, caption, textwrap.dedent("\n".join(body)).strip("\n")
                       + "\n"))
    return blocks


class TestDocsSymmetryExample(unittest.TestCase):
    """The worked example of docs/*/source/howtouse/results_symmetry.rst,
    run as written: its four files are written from the page, ``hwave`` and
    ``hwave_sc`` run on them, then the Python blocks run in order."""

    @classmethod
    def setUpClass(cls):
        cls.blocks = _code_blocks(DOCS_PAGES["en"])
        cls.cwd = Path(tempfile.mkdtemp(prefix="symmetry-docs-"))
        for _, caption, text in cls.blocks:
            if caption is not None:
                (cls.cwd / caption).write_text(text, encoding="utf-8")
        _run(cls.cwd / "input.toml")
        _run_sc(cls.cwd / "input.toml")
        cls.flex = fixture("flex_1orb_dynamic")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.cwd, ignore_errors=True)

    def _python(self):
        return [text for language, _, text in self.blocks if language == "python"]

    def _exec(self, sources, cwd):
        here = os.getcwd()
        os.chdir(cwd)
        try:
            namespace = {}
            for source in sources:
                exec(compile(source, str(DOCS_PAGES["en"]), "exec"), namespace)
            return namespace
        finally:
            os.chdir(here)

    def test_same_code_in_both_languages(self):
        ja = _code_blocks(DOCS_PAGES["ja"])
        self.assertEqual([(lang, cap, text) for lang, cap, text in ja],
                         [(lang, cap, text) for lang, cap, text in self.blocks])
        self.assertEqual(sorted(c for _, c, _ in self.blocks if c),
                         ["coulombintra.dat", "geom.dat", "input.toml", "transfer.dat"])

    def test_input_is_the_fixture(self):
        """The page's input equals that of the ``sc_1orb_dwave`` fixture."""
        from tests.results_fixtures import _sc_1orb_dwave_config
        with open(self.cwd / "input.toml", "rb") as f:
            self.assertEqual(tomli.load(f), _sc_1orb_dwave_config())

    def test_worked_example(self):
        ns = self._exec(self._python()[:3], self.cwd)
        hr = ns["hr"]
        self.assertEqual(hr.lattice_point_groups(self.cwd / "input.toml"), ("C4v",))
        sym = ns["sym"]
        self.assertEqual(sym.dominant, "B1")
        self.assertEqual(sym.labels[sym.dominant], "d_{x²−y²}")
        self.assertAlmostEqual(sym.weights["B1"], 1.0, delta=1e-12)
        for irrep in ("A1", "A2", "B2", "E"):
            self.assertLess(sym.weights[irrep], 1e-12)
        self.assertEqual((sym.parity_consistent, sym.converged), (True, True))
        self.assertEqual(sym.meta["action_basis"], "a1,a2")
        self.assertEqual(sym.meta["hamiltonian_symmetry"], "not checked")
        self.assertAlmostEqual(ns["same"].weights["B1"], 1.0, delta=1e-12)
        self.assertEqual(ns["table"].row(0)["gap_symmetry"], "B1")
        self.assertAlmostEqual(ns["table"].row(0)["lambda"], 0.1749, delta=5e-5)
        self.assertEqual(ns["table"].problems, ())
        # the fixture of the same input gives the same weights
        fixture_sym = gap_symmetry(fixture("sc_1orb_dwave"), point_group="C4v")
        for irrep, weight in fixture_sym.weights.items():
            self.assertAlmostEqual(sym.weights[irrep], weight, delta=1e-12)

    def test_per_frequency(self):
        sources = self._python()
        ns = self._exec(["import hwave.results as hr\nimport numpy as np\n",
                         sources[3]], self.flex.parent)
        per_frequency = ns["per_frequency"]
        pg = ns["pg"]
        self.assertEqual(len(per_frequency), pg.gap.shape[-1])
        total = gap_symmetry(self.flex, point_group="C4v")
        # the weights summed over frequency are the |Δ|²-weighted mean
        norms = np.sum(np.abs(pg.gap) ** 2, axis=(0, 1, 2, 3, 4))
        for irrep in total.weights:
            mean = sum(w[irrep] * n for w, n in zip(per_frequency, norms)) / norms.sum()
            self.assertAlmostEqual(mean, total.weights[irrep], delta=1e-12)


if __name__ == "__main__":
    unittest.main()
