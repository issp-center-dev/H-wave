"""The particle-hole bubble restricted to a pair subset (#394).

``pairs`` selects the rows/columns of the general-scheme bubble viewed as
a ``(norb**2, norb**2)`` matrix (row pair ``(a, c)``, column pair
``(b, d)``). The restricted path must reproduce that block of the full
bubble without building the full ``norb**4`` tensor.
"""

import tracemalloc
import unittest
from unittest import mock

import numpy as np

from hwave.solver import bubble as bubble_mod
from hwave.solver.pair_space import PairSpace
from tests.bit_identity import assert_same_values


def _two_site_pairs(norb=4):
    """Orbitals 0,1 on site 0 and 2,3 on site 1: the same-site pairs."""
    labels = np.array([0, 0, 1, 1], dtype=np.int64)[:norb]
    a, b = np.meshgrid(np.arange(norb), np.arange(norb), indexing="ij")
    keep = labels[a] == labels[b]
    pairs = np.stack([a[keep], b[keep]], axis=1).astype(np.int64)
    flat = pairs[:, 0] * norb + pairs[:, 1]
    return PairSpace(norb=norb, pairs=pairs, flat=flat, site_labels=labels)


def _random_green(shape, seed):
    rng = np.random.default_rng(seed)
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def _slice_full(chi_full, ps):
    lead = chi_full.shape[:-4]
    n2 = ps.norb * ps.norb
    flat = chi_full.reshape(lead + (n2, n2))
    return flat[..., ps.flat, :][..., :, ps.flat]


class TestContractPairs(unittest.TestCase):

    def test_contract_pairs_equals_slice(self):
        ps = _two_site_pairs()
        gf = _random_green((2, 3, 4, 4), 1)
        gr = _random_green((2, 3, 4, 4), 2)
        full = bubble_mod.contract_general(gf, gr)
        got = bubble_mod.contract_general_pairs(gf, gr, ps.pairs)
        self.assertEqual(got.shape, (2, 3, ps.n, ps.n))
        assert_same_values(got, _slice_full(full, ps))

    def test_contract_pairs_rejects_bad_pairs(self):
        gf = _random_green((3, 4, 4), 1)
        with self.assertRaises(ValueError):
            bubble_mod.contract_general_pairs(gf, gf, np.array([[0, 4]]))
        with self.assertRaises(ValueError):
            bubble_mod.contract_general_pairs(gf, gf, np.array([0, 1]))


class TestBubblePairs(unittest.TestCase):

    beta = 3.0
    shape3 = (2, 2, 1)
    nmat = 8
    norb = 4

    def _green(self, nblock=1, seed=11):
        nvol = int(np.prod(self.shape3))
        return _random_green((nblock, self.nmat, nvol, self.norb, self.norb),
                             seed)

    def _tail(self, nblock=1):
        # a frequency-constant nonzero tail, so the equal-time endpoint
        # correction runs
        nvol = int(np.prod(self.shape3))
        t = _random_green((nblock, 1, nvol, self.norb, self.norb), 5)
        return np.repeat(t, self.nmat, axis=1)

    def test_dense_bubble_pairs(self):
        ps = _two_site_pairs()
        for nblock in (1, 2):
            for tail in (None, self._tail(nblock)):
                g = self._green(nblock)
                full = bubble_mod.dense_bubble(
                    g, tail, self.beta, spatial_shape=self.shape3,
                    scheme="general")
                got = bubble_mod.dense_bubble(
                    g, tail, self.beta, spatial_shape=self.shape3,
                    scheme="general", pairs=ps.pairs)
                self.assertEqual(got.shape, full.shape[:3] + (ps.n, ps.n))
                np.testing.assert_allclose(got, _slice_full(full, ps),
                                           rtol=1e-13, atol=1e-15)

    def test_dense_bubble_full_pairs_equal_full(self):
        """All norb**2 pairs reproduce the full bubble reshaped."""
        norb = self.norb
        a, b = np.meshgrid(np.arange(norb), np.arange(norb), indexing="ij")
        pairs = np.stack([a.ravel(), b.ravel()], axis=1)
        g = self._green()
        tail = self._tail()
        full = bubble_mod.dense_bubble(g, tail, self.beta,
                                       spatial_shape=self.shape3,
                                       scheme="general")
        got = bubble_mod.dense_bubble(g, tail, self.beta,
                                      spatial_shape=self.shape3,
                                      scheme="general", pairs=pairs)
        np.testing.assert_allclose(
            got, full.reshape(full.shape[:3] + (norb * norb,) * 2),
            rtol=1e-13, atol=1e-15)

    def test_static_bubble_pairs(self):
        ps = _two_site_pairs()
        for tail in (None, self._tail()):
            g = self._green()
            full = bubble_mod.dense_bubble_static(
                g, tail, self.beta, spatial_shape=self.shape3,
                scheme="general")
            got = bubble_mod.dense_bubble_static(
                g, tail, self.beta, spatial_shape=self.shape3,
                scheme="general", pairs=ps.pairs)
            self.assertEqual(got.shape, full.shape[:3] + (ps.n, ps.n))
            np.testing.assert_allclose(got, _slice_full(full, ps),
                                       rtol=1e-13, atol=1e-15)

    def test_pairs_rejected_for_reduced(self):
        ps = _two_site_pairs()
        with self.assertRaises(ValueError):
            bubble_mod.dense_bubble(self._green(), None, self.beta,
                                    spatial_shape=self.shape3,
                                    scheme="reduced", pairs=ps.pairs)

    def test_ir_bubble_pairs(self):
        try:
            import sparse_ir  # noqa: F401
        except ImportError:
            self.skipTest("sparse_ir not installed")
        from hwave.solver.ir_axis import IRAxis
        axF = IRAxis(beta=self.beta, wmax=5.0, eps=1e-8, statistics="F")
        axB = IRAxis(beta=self.beta, wmax=5.0, eps=1e-8, statistics="B")
        ps = _two_site_pairs()
        nvol = int(np.prod(self.shape3))
        g = _random_green((1, axF.n_freq, nvol, self.norb, self.norb), 3)
        full = bubble_mod.ir_bubble(g, axF, axB, spatial_shape=self.shape3,
                                    scheme="general")
        got = bubble_mod.ir_bubble(g, axF, axB, spatial_shape=self.shape3,
                                   scheme="general", pairs=ps.pairs)
        self.assertEqual(got.shape, full.shape[:3] + (ps.n, ps.n))
        np.testing.assert_allclose(got, _slice_full(full, ps),
                                   rtol=1e-13, atol=1e-15)

    @staticmethod
    def _peak(fn):
        tracemalloc.start()
        try:
            fn()
            _, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        return peak

    def test_no_n4_allocation(self):
        """The restricted path never forms the full contraction, and its
        peak memory scales with the pair block, not with norb**4.

        At norb 4 with two 2-orbital sites (|P| = 8 of 16) the result is
        a quarter of one full chi0, while the shared spatial-FFT and
        frequency transport hold a few result-sized buffers at once; so
        the absolute bound "below one full chi0" is checked on a model
        where the block is a small fraction of norb**4 (norb 8, four
        2-orbital sites), and the norb 4 case is checked against the full
        path's own peak."""
        entries = (bubble_mod.dense_bubble, bubble_mod.dense_bubble_static)

        # norb 4, nmat 64, nvol 16: restricted peak well below the full
        # path's peak (ideal ratio (8/16)**2 = 1/4), and the full general
        # contraction is never called.
        norb, nmat, shape3 = 4, 64, (4, 4, 1)
        nvol = 16
        ps = _two_site_pairs(norb)
        g = _random_green((1, nmat, nvol, norb, norb), 7)
        t = np.repeat(_random_green((1, 1, nvol, norb, norb), 8), nmat,
                      axis=1)
        for fn in entries:
            kw = dict(spatial_shape=shape3, scheme="general")
            full_peak = self._peak(lambda: fn(g, t, 2.0, **kw))
            with mock.patch.object(bubble_mod, "contract_general",
                                   side_effect=AssertionError(
                                       "full contraction formed")):
                pair_peak = self._peak(
                    lambda: fn(g, t, 2.0, pairs=ps.pairs, **kw))
            self.assertLess(pair_peak, 0.5 * full_peak, fn.__name__)

        # norb 8, four 2-orbital sites (|P| = 16 of 64): below one full
        # (nmat, nvol, norb**4) chi0.
        norb = 8
        labels = np.repeat(np.arange(4), 2)
        a, b = np.meshgrid(np.arange(norb), np.arange(norb), indexing="ij")
        keep = labels[a] == labels[b]
        pairs = np.stack([a[keep], b[keep]], axis=1)
        g = _random_green((1, nmat, nvol, norb, norb), 9)
        t = np.repeat(_random_green((1, 1, nvol, norb, norb), 10), nmat,
                      axis=1)
        n4_bytes = nmat * nvol * norb ** 4 * 16
        for fn in entries:
            peak = self._peak(lambda: fn(g, t, 2.0, spatial_shape=shape3,
                                         scheme="general", pairs=pairs))
            self.assertLess(peak, n4_bytes, fn.__name__)

if __name__ == "__main__":
    unittest.main()
