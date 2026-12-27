#!/usr/bin/env python3

"""The spin-flip pair slots of chiq at zero spin-orbit coupling (#335).

A one-body term declared with a spin index (spin-orbital mode or a
spin-resolved Transfer) that does not mix the spins used to leave the
spin-flip slots of the general chiq at zero, while any nonzero mixing gave
the full response: the limit was discontinuous. Reference: the spinful
solve at a tiny mixing, which exact diagonalization validates in
tests/test_rpa_spinful_vertex_exchange.py.

Tests must run from the repository root.
"""

import itertools
import os
import tempfile
import unittest

import numpy as np

import hwave.qlmsio.read_input_k as read_input_k
import hwave.solver.rpa as solver_rpa
from tests.gpu_requirement import gpu_or_skip

LX, NORB, NMAT, T = 4, 2, 32, 0.5
ND = 2 * NORB
EPS = 1e-6
PH = 0.3 * np.exp(0.4j)
ONSITE = {
    "CoulombIntra": [(0, 0, 0, 0.3), (0, 1, 1, 0.4)],
    "CoulombInter": [(0, 0, 1, 0.3), (0, 1, 0, 0.3)],
    "Hund": [(0, 0, 1, 0.3), (0, 1, 0, 0.3)],
    "Ising": [(0, 0, 1, 0.3), (0, 1, 0, 0.3)],
    "Exchange": [(0, 0, 1, 0.3), (0, 1, 0, 0.3)],
    "PairLift": [(0, 0, 1, 0.3), (0, 1, 0, 0.3)],
    "PairHop": [(0, 0, 1, PH), (0, 1, 0, np.conj(PH))],
}
KANAMORI = {
    "CoulombIntra": [(0, 0, 0, 0.5), (0, 1, 1, 0.5)],
    "CoulombInter": [(0, 0, 1, 0.3), (0, 1, 0, 0.3)],
    "Hund": [(0, 0, 1, 0.1), (0, 1, 0, 0.1)],
    "Exchange": [(0, 0, 1, 0.1), (0, 1, 0, 0.1)],
    "PairHop": [(0, 0, 1, 0.1), (0, 1, 0, 0.1)],
}
OFFSITE = dict(KANAMORI, CoulombInter=KANAMORI["CoulombInter"] + [
    (r, a, a, 0.15) for r in (1, -1) for a in range(NORB)])


def _slot(chi, spins):
    """The orbital block of a (frequency, q, nd, nd, nd, nd) array, 0 = up."""
    n = chi.shape[-1] // 2
    return chi[(Ellipsis,) + tuple(slice(s * n, (s + 1) * n) for s in spins)]


FLIP = ((0, 1, 0, 1), (1, 0, 1, 0))


def _hoppings(eps, h):
    """(R, a, s, b, t, value); the two orbitals differ, the field h is
    orbital dependent and eps mixes the spins on site."""
    t = {(0, 0): 0.7 + 0.3j, (1, 1): 0.5 - 0.2j, (0, 1): 0.25 + 0.15j,
         (1, 0): 0.25 + 0.15j}
    for (a, b), s in itertools.product(t, (0, 1)):
        yield 1, a, s, b, s, t[a, b]
        yield -1, a, s, b, s, np.conj(t[b, a])
    for a, s in itertools.product(range(NORB), (0, 1)):
        field = (1 - 2 * s) * h * (1.0 + 0.5 * a)
        yield 0, a, s, a, s, (0.10, -0.05)[a] + field
        if eps:
            yield 0, a, s, a, 1 - s, eps * (1.0 + 0.5j * (1 - 2 * s))


def _solve(d, inter, eps=0.0, h=0.0, mode="so", param=None, green=None,
           calc_type="ring", scheme="general"):
    """mode: "so" (spin-orbital), "resolved" (9-column Transfer) or "plain"."""
    so = mode == "so"
    ngeom = ND if so else NORB
    with open(os.path.join(d, "geom.dat"), "w") as f:
        f.write("1 0 0\n0 1 0\n0 0 1\n%d\n" % ngeom + "0 0 0\n" * ngeom)
    with open(os.path.join(d, "transfer.dat"), "w") as f:
        f.write("%s\n%d\n3\n1 1 1\n"
                % ("w90spin/1" if mode == "resolved" else "hdr", ngeom))
        for R, a, s, b, t, v in _hoppings(eps, h):
            if mode == "plain" and s == 1:
                continue
            v = complex(v)
            idx = {"so": (2 * a + s + 1, 2 * b + t + 1),
                   "resolved": (a + 1, b + 1, s, t),
                   "plain": (a + 1, b + 1)}[mode]
            f.write("%d 0 0 %s %.17g %.17g\n"
                    % (R, " ".join(map(str, idx)), v.real, v.imag))
    files = {"path_to_input": d, "Geometry": "geom.dat",
             "Transfer": "transfer.dat"}
    for name, rows in inter.items():
        files[name] = name + ".dat"
        rs = sorted({r[0] for r in rows})
        with open(os.path.join(d, files[name]), "w") as f:
            f.write("hdr\n%d\n%d\n%s\n" % (NORB, len(rs), "1 " * len(rs)))
            for R, a, b, v in rows:
                v = complex(v)
                f.write("%d 0 0 %d %d %.17g %.17g\n"
                        % (R, a + 1, b + 1, v.real, v.imag))
    io = read_input_k.QLMSkInput({"path_to_input": d, "interaction": files})
    solver = solver_rpa.RPA(io.get_param("ham"), {}, {
        "mode": "RPA", "enable_spin_orbital": so, "calc_scheme": scheme,
        "calc_type": calc_type,
        "param": dict({"T": T, "mu": 0.2, "CellShape": [LX, 1, 1],
                       "SubShape": [1, 1, 1], "Nmat": NMAT,
                       "matsubara_frequency": "all",
                       "coeff_tail": 1.0}, **(param or {}))})
    info = io.get_param("green")
    info.update(green or {})
    solver.solve(info, d)
    return solver, info


class TestZeroMixingLimit(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = tmp.name

    def _chiq(self, *args, **kwargs):
        solver, info = _solve(self.d, *args, **kwargs)
        return solver.spin_mode, np.asarray(info["chiq"])

    def _check(self, inter, h=0.0, **kwargs):
        mode0, zero = self._chiq(inter, 0.0, h, **kwargs)
        mode1, tiny = self._chiq(inter, EPS, h, **kwargs)
        self.assertEqual((mode0, mode1),
                         ("spin-diag" if h else "spin-free", "spinful"))
        self.assertEqual(zero.shape, tiny.shape)
        # every slot is continuous; the odd ones are of order EPS
        np.testing.assert_allclose(zero, tiny, rtol=0, atol=10 * EPS)
        for slot in FLIP:
            self.assertGreater(np.abs(_slot(zero, slot)).max(), 1e-2)
        return zero

    def test_every_interaction_type(self):
        for name, h in itertools.product(ONSITE, (0.0, 0.2)):
            with self.subTest(name=name, h=h):
                self._check({name: ONSITE[name]}, h)

    def test_both_declarations_and_options(self):
        for mode, h, param in itertools.product(
                ("so", "resolved"), (0.0, 0.2),
                ({}, {"spinful_vertex_exchange": False},
                 {"matsubara_frequency": [12, 19]},
                 {"SubShape": [2, 1, 1]})):
            with self.subTest(mode=mode, h=h, param=param):
                self._check(OFFSITE, h, mode=mode, param=param)

    def test_field_distinguishes_the_two_flip_slots(self):
        zero = self._check(KANAMORI, 0.2)
        up_dn, dn_up = (_slot(zero, s) for s in FLIP)
        self.assertGreater(np.abs(up_dn - dn_up).max(), 1e-2)

    def test_matches_the_ladder(self):
        # no PairLift: the ladder vertex has none
        for h in (0.0, 0.2):
            with self.subTest(h=h):
                _, info = _solve(self.d, KANAMORI, 0.0, h,
                                 calc_type="ring+ladder")
                np.testing.assert_allclose(
                    _slot(info["chiq"], FLIP[0]), info["chiq_pm"],
                    rtol=0, atol=1e-12)

    def test_same_spin_pairs_are_those_of_the_plain_run(self):
        _, plain = self._chiq(OFFSITE, mode="plain")
        _, zero = self._chiq(OFFSITE)
        for s, t in itertools.product((0, 1), repeat=2):
            np.testing.assert_allclose(
                _slot(zero, (s, s, t, t)), _slot(plain, (s, s, t, t)),
                rtol=0, atol=1e-13)
        # without a spin index the slots stay absent
        for slot in FLIP:
            self.assertFalse(_slot(plain, slot).any())

    def test_saved_bubble_and_reduced_are_unchanged(self):
        for h, shape in ((0.0, (NMAT, LX) + (NORB,) * 4),
                         (0.2, (2, NMAT, LX) + (NORB,) * 4)):
            _, info = _solve(self.d, KANAMORI, 0.0, h)
            self.assertEqual(np.shape(info["chi0q"]), shape)
        solver, _ = _solve(self.d, {"CoulombIntra": KANAMORI["CoulombIntra"]},
                           scheme="reduced")
        self.assertIsNone(solver.ham_info.ham_spinful_exchange)

    def test_supplied_bubble(self):
        _, ref = _solve(self.d, KANAMORI)
        _, got = _solve(self.d, KANAMORI, green={"chi0q": ref["chi0q"]})
        np.testing.assert_array_equal(got["chiq"], ref["chiq"])
        # spin-diagonal: G_up * G_down is not in the file
        _, ref = _solve(self.d, KANAMORI, 0.0, 0.2)
        with self.assertLogs("hwave", level="WARNING") as cm:
            _, got = _solve(self.d, KANAMORI, 0.0, 0.2,
                            green={"chi0q": ref["chi0q"]})
        self.assertIn("spin-flip pair components", " ".join(cm.output))
        for slot in FLIP:
            self.assertFalse(_slot(got["chiq"], slot).any())
        np.testing.assert_allclose(
            _slot(got["chiq"], (0, 0, 1, 1)), _slot(ref["chiq"], (0, 0, 1, 1)),
            rtol=0, atol=1e-13)

    def test_supplied_bubble_keeps_the_vertex(self):
        # a same-orbital Ising row: its same-spin part is cancelled by the
        # exchange crossing only, so another vertex would show here
        inter = {"Ising": [(0, 0, 0, 0.3), (0, 1, 1, 0.4)]}
        _, ref = _solve(self.d, inter, 0.0, 0.2)
        _, got = _solve(self.d, inter, 0.0, 0.2,
                        green={"chi0q": ref["chi0q"]})
        for s, t in itertools.product((0, 1), repeat=2):
            np.testing.assert_allclose(
                _slot(got["chiq"], (s, s, t, t)),
                _slot(ref["chiq"], (s, s, t, t)), rtol=0, atol=1e-13)
        self._check(inter, 0.2)

    def test_gpu(self):
        gpu_or_skip()
        for h in (0.0, 0.2):
            _, cpu = self._chiq(OFFSITE, 0.0, h)
            _, gpu = self._chiq(OFFSITE, 0.0, h, param={"gpu": True})
            np.testing.assert_allclose(gpu, cpu, rtol=0, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
