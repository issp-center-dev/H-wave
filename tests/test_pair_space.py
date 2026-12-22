"""The same-site pair space of the general-scheme FLEX (#394)."""
import os
import shutil
import tempfile
import unittest
from types import SimpleNamespace

import numpy as np
from requests.structures import CaseInsensitiveDict

from hwave.solver import pair_space as psm
from tests.test_orbital_site import NSITE, _write_chain

SUB = {"T": 0.5, "Nmat": 8}


def _ham(cell=2):
    d = tempfile.mkdtemp()
    try:
        inter = _write_chain(d, cell)
        from hwave.qlmsio.read_input_k import QLMSkInput
        return QLMSkInput({"path_to_input": d, "interaction": inter}).get_param("ham")
    finally:
        shutil.rmtree(d, ignore_errors=True)


def _interaction(cell, sub, site=None):
    from hwave.solver.rpa import Interaction, Lattice
    param = dict(SUB, CellShape=[NSITE // cell, 1, 1], SubShape=list(sub))
    if site is not None:
        param["orbital_site"] = site
    lattice = Lattice(CaseInsensitiveDict(param))
    return Interaction(lattice, _ham(cell), {"mode": "RPA", "param": param}), lattice


class TestPairSpace(unittest.TestCase):

    def test_two_sites(self):
        inter = SimpleNamespace(norb_orig=4, orbital_site=(0, 0, 1, 1))
        ps = psm.build_pair_space(inter, None, 4)
        self.assertEqual(ps.n, 8)
        self.assertEqual({tuple(p) for p in ps.pairs},
                         {(0, 0), (0, 1), (1, 0), (1, 1), (2, 2), (2, 3), (3, 2), (3, 3)})
        np.testing.assert_array_equal(ps.flat, np.sort(ps.flat))
        np.testing.assert_array_equal(ps.flat, ps.pairs[:, 0] * 4 + ps.pairs[:, 1])

    def test_one_site_is_full(self):
        inter, lat = _interaction(2, [1, 1, 1])
        ps = psm.build_pair_space(inter, lat, 2)
        self.assertTrue(ps.is_full)

    def test_folded_copies(self):
        inter, lat = _interaction(1, [2, 1, 1])
        ps = psm.build_pair_space(inter, lat, 2)
        self.assertEqual(ps.n, 2)
        self.assertEqual({tuple(p) for p in ps.pairs}, {(0, 0), (1, 1)})
        self.assertEqual(len(set(ps.site_labels.tolist())), 2)

    def test_offsite_density_inside_P(self):
        from hwave.solver.offsite import sc_matrices_from_split, split_locality
        inter, lat = _interaction(2, [2, 1, 1], site=[0, 1])
        split = split_locality(inter, lat, site=(0, 1))
        self.assertIn("CoulombInter", split.offsite_types)
        ps = psm.build_pair_space(inter, lat, 4)
        us, uc = sc_matrices_from_split(split, split.offsite_types, 4, NSITE // 4, 1, 1)[:2]
        self.assertTrue(np.any(us != 0))
        self.assertTrue(psm.support_within(us, ps))
        self.assertTrue(psm.support_within(uc, ps))

    def test_support_violation_detected(self):
        inter, lat = _interaction(2, [2, 1, 1], site=[0, 0])
        ps = psm.build_pair_space(inter, lat, 4)
        m = np.zeros((16, 16))
        m[0 * 4 + 2, 0 * 4 + 2] = 1.0
        self.assertFalse(psm.support_within(m, ps))
        m = np.zeros((3, 16, 16))
        m[1, 0, 1] = 1.0
        self.assertTrue(psm.support_within(m, ps))

    def test_restrict_embed_roundtrip(self):
        inter, lat = _interaction(2, [2, 1, 1], site=[0, 0])
        ps = psm.build_pair_space(inter, lat, 4)
        x = np.random.default_rng(0).normal(size=(3, 16, 16))
        r = psm.restrict(x, ps)
        self.assertEqual(r.shape, (3, 8, 8))
        mask = np.zeros((16, 16), bool)
        mask[np.ix_(ps.flat, ps.flat)] = True
        np.testing.assert_array_equal(psm.embed(r, ps), np.where(mask, x, 0.0))

    def test_mode_case_insensitive(self):
        self.assertEqual(psm.resolve_mode("Full"), "full")
        self.assertEqual(psm.resolve_mode("AUTO"), "auto")
        with self.assertRaises(ValueError) as cm:
            psm.resolve_mode("x")
        self.assertIn("flex_pair_space", str(cm.exception))


class TestFlexAttr(unittest.TestCase):

    def _flex(self, extra=None, mode_extra=None, so=False):
        import hwave.solver.flex as solver_flex
        param = {"T": 0.5, "CellShape": [NSITE // 2, 1, 1], "SubShape": [2, 1, 1],
                 "Nmat": 8, "mu": 0.0, "orbital_site": [0, 0]}
        param.update(extra or {})
        mode = {"mode": "FLEX", "calc_scheme": "general", "param": param}
        mode.update(mode_extra or {})
        return solver_flex.FLEX(_ham(2), {}, mode)

    def test_flex_attr(self):
        s = self._flex()
        self.assertEqual(s.flex_pair_space, "auto")
        self.assertEqual(s._pair_space.n, 8)
        s = self._flex({"Flex_Pair_Space": "full"})
        self.assertEqual(s.flex_pair_space, "full")
        self.assertIsNone(s._pair_space)

    def test_reduced_and_bad_value(self):
        s = self._flex(mode_extra={"calc_scheme": "reduced"})
        self.assertIsNone(s._pair_space)
        with self.assertRaises(ValueError):
            self._flex({"flex_pair_space": "x"})

    def test_all_pairs_is_none(self):
        s = self._flex({"orbital_site": [0, 0], "SubShape": [1, 1, 1]})
        self.assertIsNone(s._pair_space)

    def test_spin_orbital_is_none(self):
        from tests.test_orbital_site import TestKeyHandling as T
        ham = T()._ham(so=True)
        import hwave.solver.flex as solver_flex
        param = {"T": 0.5, "CellShape": [NSITE // 2, 1, 1], "SubShape": [1, 1, 1],
                 "Nmat": 8, "mu": 0.0, "flex_hartree_fock": True}
        s = solver_flex.FLEX(ham, {}, {"mode": "FLEX", "calc_scheme": "general",
                                       "enable_spin_orbital": True, "param": param})
        self.assertIsNone(s._pair_space)


if __name__ == "__main__":
    unittest.main()
