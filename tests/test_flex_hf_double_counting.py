import os
import tempfile
import unittest

import numpy as np

from hwave.solver import hartree_fock as hf
from hwave.solver import hf_double_counting as dc


def _square_h0():
    ks = [2 * np.pi * np.array([i, j]) / 2 for i in range(2) for j in range(2)]
    eps = np.array([-2 * (np.cos(k[0]) + np.cos(k[1])) for k in ks])
    return eps.reshape(4, 1, 1).astype(complex), (2, 2, 1)


class TestZeroTDensity(unittest.TestCase):
    def test_gapped_matches_low_t_reference(self):
        rng = np.random.default_rng(0)
        shape = (4, 4, 1)
        nvol = 16
        A = rng.normal(size=(nvol, 2, 2)) + 1j * rng.normal(size=(nvol, 2, 2))
        H = 0.1 * (A + A.conj().transpose(0, 2, 1))
        H[:, 0, 0] += -3.0
        H[:, 1, 1] += 3.0
        r = dc.zero_t_density(H, shape, n_target=nvol * 1.0)
        e, U = hf.heff_eigenpairs(H, 0)
        ref = hf._density_result(
            hf._reference_parts((e, U), r.mu0, 1e4, np.zeros(1, complex))[0],
            shape, None, "t")
        np.testing.assert_allclose(r.density.rho_r, ref.rho_r, atol=1e-12)
        self.assertAlmostEqual(r.density.n_per_spin, nvol * 1.0, delta=1e-12)

    def test_gapped_exact_occupations_with_roundoff(self):
        H = np.zeros((4, 2, 2), complex)
        H[:, 0, 0], H[:, 1, 1] = -1.0, 1.0
        r = dc.zero_t_density(H, (2, 2, 1), n_target=4.0 + 1e-13)
        np.testing.assert_allclose(r.density.rho_k[:, 0, 0].real, 1.0, atol=1e-15)
        np.testing.assert_allclose(r.density.rho_k[:, 1, 1].real, 0.0, atol=1e-15)
        self.assertAlmostEqual(r.mu0, 0.0)

    def test_fermi_level_degeneracy_is_shared(self):
        H, shape = _square_h0()
        r = dc.zero_t_density(H, shape, n_target=2.0)
        np.testing.assert_allclose(r.density.rho_k[:, 0, 0].real, [1, .5, .5, 0], atol=1e-14)
        self.assertEqual(r.mu0, 0.0)
        rk = r.density.rho_k
        np.testing.assert_allclose(rk, rk.conj().transpose(0, 2, 1), atol=1e-14)

    def test_fixed_mu(self):
        H, shape = _square_h0()
        a = dc.zero_t_density(H, shape, mu=0.0)
        b = dc.zero_t_density(H, shape, n_target=2.0)
        np.testing.assert_allclose(a.density.rho_r, b.density.rho_r, atol=1e-14)
        c = dc.zero_t_density(H, shape, mu=1.0)
        np.testing.assert_allclose(c.density.rho_k[:, 0, 0].real, [1, 1, 1, 0], atol=1e-14)
        self.assertEqual(c.mu0, 1.0)

    def test_partial_nondegenerate_level(self):
        H = np.zeros((1, 4, 4), complex)
        H[0] = np.diag([-2.0, -1.0, 1.0, 2.0])
        r = dc.zero_t_density(H, (1, 1, 1), n_target=1.5)
        np.testing.assert_allclose(np.diag(r.density.rho_k[0]).real, [1, .5, 0, 0], atol=1e-14)
        self.assertEqual(r.mu0, -1.0)

    def test_full_shell_below_gap(self):
        H = np.zeros((1, 4, 4), complex)
        H[0] = np.diag([-2.0, -2.0, 1.0, 3.0])
        r = dc.zero_t_density(H, (1, 1, 1), n_target=2.0)
        np.testing.assert_allclose(np.diag(r.density.rho_k[0]).real, [1, 1, 0, 0], atol=1e-14)
        self.assertEqual(r.mu0, -0.5)

    def test_edges(self):
        H, shape = _square_h0()
        z = dc.zero_t_density(H, shape, n_target=0.0)
        f = dc.zero_t_density(H, shape, n_target=4.0)
        self.assertEqual(z.density.n_per_spin, 0.0)
        self.assertAlmostEqual(f.density.n_per_spin, 4.0)
        self.assertTrue(np.isfinite(z.mu0) and np.isfinite(f.mu0))
        self.assertLess(z.mu0, -4.0)
        self.assertGreater(f.mu0, 4.0)

    def test_refusals(self):
        H, shape = _square_h0()
        with self.assertRaises(ValueError):
            dc.zero_t_density(H, shape)
        with self.assertRaises(ValueError):
            dc.zero_t_density(H, shape, n_target=2.0, mu=0.0)
        for bad in (-0.1, 4.1):
            with self.assertRaises(ValueError):
                dc.zero_t_density(H, shape, n_target=bad)
        Hn = H.copy()
        Hn[0, 0, 0] = np.nan
        with self.assertRaises(ValueError):
            dc.zero_t_density(Hn, shape, n_target=2.0)


def _record():
    H, shape = _square_h0()
    return dc.build("fll_noninteracting", H, shape,
                    lambda rho: 0.3 * rho, n_target=2.0), H, shape


class TestRecord(unittest.TestCase):
    def test_build_none_is_none(self):
        H, shape = _square_h0()
        self.assertIsNone(dc.build("none", H, shape, lambda r: r, n_target=2.0))

    def test_build_shape(self):
        rec, _, _ = _record()
        self.assertEqual(rec.sigma.shape, (1, 1, 4, 1, 1))
        self.assertEqual(rec.sigma.dtype, np.complex128)
        self.assertAlmostEqual(rec.n0, 2.0)

    def test_digest_changes_with_sigma(self):
        rec, _, _ = _record()
        s2 = rec.sigma.copy()
        s2.flat[0] += 1e-15
        rec2 = dc.DoubleCounting(rec.scheme, s2, rec.mu0, rec.n0)
        self.assertNotEqual(rec.digest(), rec2.digest())
        self.assertEqual(rec.digest(), rec.digest())

    def _save(self, **kw):
        d = tempfile.mkdtemp()
        p = os.path.join(d, "s.npz")
        np.savez(p, **kw)
        return np.load(p)  # lazy NpzFile, no pickle

    def test_read_record_round_trip(self):
        rec, _, _ = _record()
        z = self._save(hf_double_counting=rec.scheme, sigma_hf_dc=rec.sigma,
                       hf_dc_mu0=np.float64(rec.mu0), hf_dc_n0=np.float64(rec.n0))
        got = dc.read_record(z, "p", rec.sigma.shape)
        self.assertEqual(got.scheme, rec.scheme)
        self.assertEqual(got.digest(), rec.digest())
        self.assertEqual((got.mu0, got.n0), (rec.mu0, rec.n0))

    def test_read_record_refusals(self):
        rec, _, _ = _record()
        nan = rec.sigma.copy()
        nan.flat[0] = np.nan
        cases = {
            "scheme without matrix": dict(hf_double_counting="fll_noninteracting"),
            "matrix without scheme": dict(sigma_hf_dc=rec.sigma),
            "unknown scheme": dict(hf_double_counting="amf", sigma_hf_dc=rec.sigma),
            "wrong shape": dict(hf_double_counting=rec.scheme, sigma_hf_dc=rec.sigma[..., :0]),
            "nan": dict(hf_double_counting=rec.scheme, sigma_hf_dc=nan),
            "string matrix": dict(hf_double_counting=rec.scheme,
                                  sigma_hf_dc=np.full(rec.sigma.shape, "x")),
            "bool matrix": dict(hf_double_counting=rec.scheme,
                                sigma_hf_dc=np.ones(rec.sigma.shape, bool)),
            "object matrix": dict(hf_double_counting=rec.scheme,
                                  sigma_hf_dc=np.full(rec.sigma.shape, 1.0, dtype=object)),
            "numeric scheme": dict(hf_double_counting=np.float64(1.0), sigma_hf_dc=rec.sigma),
            "non-scalar mu0": dict(hf_double_counting=rec.scheme, sigma_hf_dc=rec.sigma,
                                   hf_dc_mu0=np.zeros(2)),
            "string n0": dict(hf_double_counting=rec.scheme, sigma_hf_dc=rec.sigma,
                              hf_dc_n0="a"),
            "none with matrix": dict(hf_double_counting="none", sigma_hf_dc=rec.sigma),
        }
        for name, kw in cases.items():
            with self.subTest(name):
                z = self._save(**kw)
                with self.assertRaisesRegex(ValueError, "double-counting record"):
                    dc.read_record(z, "p", rec.sigma.shape)

    def test_read_record_absent_is_none(self):
        z = self._save(x=np.zeros(1))
        self.assertIsNone(dc.read_record(z, "p", (1, 1, 4, 1, 1)))
        z = self._save(hf_double_counting="none")
        self.assertIsNone(dc.read_record(z, "p", (1, 1, 4, 1, 1)))


if __name__ == "__main__":
    unittest.main()
