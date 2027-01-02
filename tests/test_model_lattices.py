"""The named lattices of ``hwave.model`` (GitHub issue #359) against
closed band formulas, bond lengths and tables written by StdFace.

The bands go through the solver's own Fourier transform
(``hamiltonian_k.one_body_k``); the formulas and the neighbour search do not
use any bond list of the package.
"""
import itertools
import json
import os
import unittest

import numpy as np

from hwave.model import lattice
from hwave.solver.hamiltonian_k import one_body_k

NAMES = ("chain", "square", "triangular", "honeycomb", "cubic")
# different lengths along the axes, so that exchanged axes are noticed
SIZES = {"chain": (7,), "square": (5, 6), "triangular": (6, 5), "honeycomb": (3, 4),
         "cubic": (3, 4, 5)}
STDFACE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "model", "stdface.json")


def hamiltonian_k(model):
    table = {(r, (a, b)): v for (r, a, b), v in model.hopping.items()}
    return one_body_k(table, model.size, model.norb)


def bands(model):
    return np.linalg.eigvalsh(hamiltonian_k(model))


def phases(model):
    """``k . a_i`` for every k point, as three arrays."""
    grid = [2 * np.pi * np.arange(n) / n for n in model.size]
    return [x.ravel() for x in np.meshgrid(*grid, indexing="ij")]


def closed_bands(name, model, t, tp, tpp):
    a, b, c = phases(model)
    cos = np.cos
    if name == "chain":
        e = -2 * (t * cos(a) + tp * cos(2 * a) + tpp * cos(3 * a))
    elif name == "square":
        e = (-2 * t * (cos(a) + cos(b)) - 4 * tp * cos(a) * cos(b)
             - 2 * tpp * (cos(2 * a) + cos(2 * b)))
    elif name == "cubic":
        e = (-2 * t * (cos(a) + cos(b) + cos(c))
             - 4 * tp * (cos(a) * cos(b) + cos(b) * cos(c) + cos(c) * cos(a))
             - 8 * tpp * cos(a) * cos(b) * cos(c))
    else:
        # Cartesian wave vector of a triangular Bravais lattice with |a_i| = 1
        kx, ky = a, (2 * b - a) / np.sqrt(3)
        s3 = np.sqrt(3)
        first = 2 * cos(kx) + 4 * cos(kx / 2) * cos(s3 * ky / 2)
        if name == "triangular":
            second = 2 * cos(s3 * ky) + 4 * cos(1.5 * kx) * cos(s3 * ky / 2)
            third = 2 * cos(2 * kx) + 4 * cos(kx) * cos(s3 * ky)
            e = -t * first - tp * second - tpp * third
        else:
            # from A to its nearest B: 1/sqrt(3) long, at 30, 150 and 270
            # degrees; the third neighbours lie at -2 delta
            deltas = [(0.5, 0.5 / s3), (-0.5, 0.5 / s3), (0.0, -1 / s3)]
            f1 = sum(np.exp(1j * (kx * x + ky * y)) for x, y in deltas)
            f3 = sum(np.exp(-2j * (kx * x + ky * y)) for x, y in deltas)
            split = abs(t * f1 + tpp * f3)
            return np.stack([-tp * first - split, -tp * first + split], axis=1)
    return e[:, None]


def distances(model):
    """``{(R, a, b): length}`` of all pairs of orbitals within the cells
    next to the origin, from the vectors and the positions only."""
    vec, pos = np.array(model.vectors), np.array(model.positions)
    dims = {(8, 1, 1): 1, (8, 8, 1): 2, (8, 8, 8): 3}[model.size]
    out = {}
    for r in itertools.product(range(-4, 5), repeat=dims):
        r = r + (0,) * (3 - dims)
        for a, b in itertools.product(range(model.norb), repeat=2):
            d = float(np.linalg.norm((np.array(r) + pos[b] - pos[a]) @ vec))
            if d > 1e-9:
                out[(r, a, b)] = d
    return out


class TestBands(unittest.TestCase):
    def test_each_shell(self):
        for name in NAMES:
            for amp in ({"t": 1.3}, {"tp": 0.7}, {"tpp": -0.4},
                        {"t": 1.0, "tp": 0.3, "tpp": 0.17}):
                full = dict({"t": 0.0, "tp": 0.0, "tpp": 0.0}, **amp)
                size = tuple(max(s, 5) for s in SIZES[name])
                if name == "chain":
                    size = SIZES[name]
                m = lattice(name, size=size, n=1.0, **full)
                with self.subTest(name=name, **amp):
                    want = np.sort(closed_bands(name, m, **full), axis=1)
                    np.testing.assert_allclose(bands(m), want, atol=1e-13)

    def test_smallest_lattices(self):
        for name in NAMES:
            m = lattice(name, size=SIZES[name], n=1.0, t=1.0)
            with self.subTest(name=name):
                np.testing.assert_allclose(
                    bands(m), closed_bands(name, m, 1.0, 0.0, 0.0), atol=1e-13)

    def test_positive_t_lowers_the_energy_at_the_zone_centre(self):
        for name, z in (("chain", 2), ("square", 4), ("triangular", 6), ("honeycomb", 3),
                        ("cubic", 6)):
            e = bands(lattice(name, size=SIZES[name], n=1.0, t=1.0))
            with self.subTest(name=name):
                self.assertAlmostEqual(e[0, 0], -z, places=12)
                self.assertAlmostEqual(e.min(), -z, places=12)

    def test_honeycomb_touches_at_the_zone_corner(self):
        e = bands(lattice("honeycomb", size=(6, 6), n=1.0))
        self.assertEqual(int(np.sum(abs(e[:, 0]) < 1e-12)), 2)

    def test_hopping_matrix_and_levels(self):
        # H(k) = E - (t e^{ik} + t^+ e^{-ik}) for T(R) along +x
        t = np.array([[1.0, 0.2 + 0.3j], [-0.5j, 0.6]])
        m = lattice("chain", size=5, n=1.0, orbitals=2, t=t, levels=(0.25, -0.5))
        k = 2 * np.pi * np.arange(5) / 5
        want = [np.diag([0.25, -0.5]) - np.exp(1j * q) * t - np.exp(-1j * q) * t.conj().T
                for q in k]
        np.testing.assert_allclose(hamiltonian_k(m), want, atol=1e-14)

    def test_hopping_matrix_between_the_honeycomb_sites(self):
        t = np.array([[1.0, 0.2 + 0.3j], [-0.5j, 0.6]])
        m = lattice("honeycomb", size=(3, 4), n=1.0, orbitals=2, t=t)
        a, b, _ = phases(m)
        f = 1 + np.exp(-1j * a) + np.exp(-1j * b)
        h = hamiltonian_k(m)
        np.testing.assert_allclose(h[:, :2, 2:], -f[:, None, None] * t, atol=1e-14)
        np.testing.assert_allclose(h[:, :2, :2], 0, atol=1e-14)

    def test_a_number_acts_within_each_orbital(self):
        one = lattice("triangular", size=(3, 3), n=1.0, t=0.8)
        two = lattice("triangular", size=(3, 3), n=1.0, t=0.8, orbitals=2)
        np.testing.assert_allclose(bands(two), np.repeat(bands(one), 2, axis=1), atol=1e-13)


class TestShells(unittest.TestCase):
    #: length and number of neighbours of the first three shells
    WANT = {
        "chain": ((1, 2), (2, 2), (3, 2)),
        "square": ((1, 4), (2 ** 0.5, 4), (2, 4)),
        "triangular": ((1, 6), (3 ** 0.5, 6), (2, 6)),
        "honeycomb": ((3 ** -0.5, 3), (1, 6), (2 / 3 ** 0.5, 3)),
        "cubic": ((1, 6), (2 ** 0.5, 12), (3 ** 0.5, 8)),
    }

    def test_shells_are_the_nearest_neighbours(self):
        off = {"t": 0.0, "tp": 0.0, "tpp": 0.0}
        for name, shells in self.WANT.items():
            size = {"chain": 8, "cubic": (8, 8, 8)}.get(name, (8, 8))
            for i, (hop, rep) in enumerate((("t", "V"), ("tp", "Vp"), ("tpp", "Vpp"))):
                m = lattice(name, size=size, n=1.0, **dict(off, **{hop: 1.0, rep: 0.5}))
                dist = distances(m)
                length = sorted({round(d, 9) for d in dist.values()})[i]
                want = {k for k, d in dist.items() if abs(d - length) < 1e-8}
                with self.subTest(name=name, shell=hop):
                    self.assertAlmostEqual(length, shells[i][0], places=8)
                    self.assertEqual(len(want), shells[i][1] * m.norb)
                    self.assertEqual(set(m.hopping), want)
                    self.assertEqual(set(m.hopping.values()), {-1.0})
                    self.assertEqual(set(m.interactions["CoulombInter"]), want)
                    self.assertEqual(set(m.interactions["CoulombInter"].values()), {0.5})


class TestStdFace(unittest.TestCase):
    """The same Hamiltonians as StdFace. ``tests/model/stdface.json`` holds
    the tables it wrote and the commit and parameters used."""

    def test_same_tables(self):
        with open(STDFACE) as f:
            doc = json.load(f)
        p = doc["parameters"]
        kw = dict(t=p["t"], tp=p["t'"], tpp=p["t''"], U=p["U"], V=p["V"], Vp=p["V'"],
                  Vpp=p["V''"])
        self.assertEqual(sorted(doc["lattices"]), sorted(NAMES))
        for name, ref in doc["lattices"].items():
            size = {"chain": 8, "cubic": (6, 6, 6)}.get(name, (8, 8))
            m = lattice(name, size=size, n=1.0, **kw)
            with self.subTest(name=name):
                # the chain of StdFace runs along the second axis
                axes = (1, 0, 2) if name == "chain" else (0, 1, 2)
                if name != "chain":
                    np.testing.assert_allclose(m.vectors, ref["vectors"], atol=1e-12)
                np.testing.assert_allclose(m.positions, ref["positions"], atol=1e-15)
                ours = {"Transfer": m.hopping, **m.interactions}
                for table in ("Transfer", "CoulombIntra", "CoulombInter"):
                    rows = {(tuple(int(r[i]) for i in axes), int(r[3]) - 1, int(r[4]) - 1):
                            complex(r[5], r[6]) for r in ref[table]}
                    self.assertEqual(len(rows), len(ref[table]))
                    self.assertEqual(set(ours[table]), set(rows))
                    for key, value in rows.items():
                        self.assertAlmostEqual(ours[table][key], value, delta=1e-12)
                self.assertEqual(set(ours), {"Transfer", "CoulombIntra", "CoulombInter"})


if __name__ == "__main__":
    unittest.main()
