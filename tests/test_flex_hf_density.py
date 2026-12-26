"""The Heff-referenced equal-time density evaluator of the Phase B design
(spec 2026-09-06 section 2.1): UHFk's density convention, exactness for a
frequency-independent self-energy at any Nmat, the O(nmat^-3) truncation
for a dynamic one, and the refusals."""
import unittest

import numpy as np


def _ring(L, norb, seed=0):
    """A complex-hopping ring: H0(k) = t e^{ik} + t^dag e^{-ik} + diag(eps)."""
    rng = np.random.default_rng(seed)
    t = rng.normal(size=(norb, norb)) + 1j * rng.normal(size=(norb, norb))
    eps = np.diag(rng.normal(size=norb))
    k = 2.0 * np.pi * np.arange(L) / L
    H0 = (t[None] * np.exp(1j * k)[:, None, None]
          + t.conj().T[None] * np.exp(-1j * k)[:, None, None] + eps[None])
    return H0                                       # (L, norb, norb)


def _green(H0, sigma_w, mu, beta, nmat):
    """G(k, iw_n) = [(iw_n + mu) - H0 - sigma(iw_n)]^-1, shape (nmat, L, norb, norb)."""
    L, norb = H0.shape[0], H0.shape[1]
    iw = 1j * (2 * np.arange(nmat) + 1 - nmat) * np.pi / beta
    eye = np.eye(norb)
    ginv = (iw[:, None, None, None] + mu) * eye - H0[None] - sigma_w
    return np.linalg.inv(ginv)


def _fermi(e, mu, beta):
    return 1.0 / (np.exp(beta * (e - mu)) + 1.0)


class TestEqualTimeDensity(unittest.TestCase):

    def setUp(self):
        self.L, self.norb, self.beta, self.mu, self.nmat = 6, 2, 4.0, 0.2, 64
        self.H0 = _ring(self.L, self.norb)
        self.shape = (self.L, 1, 1)

    def test_difference_reuses_only_the_private_reference(self):
        from hwave.solver import hartree_fock as hf

        g = np.array([1.0 + 2.0j, 3.0 + 1e-12j])
        g.flags.writeable = False
        for dtype in (np.complex64, np.complex128):
            ref = np.array([0.1j, 3.0j], dtype=dtype)
            expected = g - ref
            result = hf._reference_difference(g, ref)
            self.assertEqual(result.dtype, expected.dtype)
            self.assertEqual(result is ref, dtype == np.complex128)
            np.testing.assert_array_equal(result, expected)

    def test_reference_tiles_match_spectral_sums(self):
        """Compare both stages to the unsplit sums, including partial tiles (#354)."""
        from unittest.mock import patch
        from hwave.solver import hartree_fock as hf

        # Unevenly spaced frequencies also occur on the fermionic IR grid.
        iw = (1j * np.pi / self.beta) * np.array([-17, -7, -3, -1, 1, 3, 7, 17])
        for n in (1, 2, 3, 4, 5):
            with self.subTest(n=n):
                e, u = np.linalg.eigh(_ring(7, n, seed=n))
                e, u = e[::-1], u[::-1]   # strided input
                f = hf.masked_fermi(1.0 / self.beta, self.mu, e)
                inv = 1.0 / (iw[:, None, None] + self.mu - e)
                d_ref = np.einsum("kaj,kj,kbj->kab", u, f, u.conj())
                g_ref = np.einsum("kaj,wkj,kbj->wkab", u, inv, u.conj())
                with patch.object(hf, "_REFERENCE_BLOCK", 19):
                    d, g = hf._reference_parts((e, u), self.mu, self.beta, iw)
                np.testing.assert_allclose(d, d_ref, rtol=1e-13, atol=1e-14)
                np.testing.assert_allclose(g, g_ref, rtol=1e-13, atol=1e-14)

    def test_reference_weights_stay_within_tile(self):
        """No contraction should receive the entire frequency-by-k grid."""
        from unittest.mock import patch
        from hwave.solver import hartree_fock as hf

        heff = np.linalg.eigh(_ring(11, 3))
        iw = 1j * (2 * np.arange(13) + 1) * np.pi / self.beta
        sizes = []
        real_sum = hf._reference_sum

        def observe(u, uc, weights, out):
            sizes.append((u.size, weights.size))
            real_sum(u, uc, weights, out)

        with patch.object(hf, "_REFERENCE_BLOCK", 37), \
                patch.object(hf, "_reference_sum", observe):
            hf._reference_parts(heff, self.mu, self.beta, iw)
        self.assertGreater(len(sizes), 2)
        self.assertLessEqual(max(max(pair) for pair in sizes), 37)

    def test_bare_matches_uhfk_green_convention(self):
        from hwave.solver import hartree_fock as hf
        e, V = np.linalg.eigh(self.H0)
        f = _fermi(e, self.mu, self.beta)
        # UHFk _green: rho_ab(k) = sum_j conj(V_aj) f_j V_bj ; rho(r) = fftn(rho_k, norm="forward")
        rho_k_ref = np.einsum('kaj,kj,kbj->kab', V.conj(), f, V)
        rho_r_ref = np.fft.fftn(rho_k_ref.reshape(self.L, 1, 1, self.norb, self.norb),
                                axes=(0, 1, 2), norm="forward").reshape(self.L, self.norb, self.norb)
        G = _green(self.H0, 0.0, self.mu, self.beta, self.nmat)[None]      # (1, nmat, L, norb, norb)
        heff = hf.heff_eigenpairs(self.H0, np.zeros_like(self.H0))
        res = hf.equal_time_density(G, heff, self.mu, self.beta, self.shape)
        np.testing.assert_allclose(res.rho_r, rho_r_ref, rtol=0, atol=1e-12)
        np.testing.assert_allclose(res.rho_k, rho_k_ref, rtol=0, atol=1e-12)
        self.assertFalse(res.rho_r.flags.writeable)
        self.assertFalse(res.rho_k.flags.writeable)
        self.assertIsInstance(res.n_per_spin, float)
        self.assertAlmostEqual(res.n_per_spin, float(f.sum()), places=12)

    def test_static_seed_exact_at_finite_nmat(self):
        from hwave.solver import hartree_fock as hf
        rng = np.random.default_rng(1)
        S = rng.normal(size=(self.L, self.norb, self.norb)) + 1j * rng.normal(size=(self.L, self.norb, self.norb))
        S = 0.5 * (S + S.conj().swapaxes(-1, -2))
        heff = hf.heff_eigenpairs(self.H0, S)
        for nmat in (16, 64):
            G = _green(self.H0, S[None], self.mu, self.beta, nmat)[None]
            res = hf.equal_time_density(G, heff, self.mu, self.beta, self.shape)
            e, _ = np.linalg.eigh(self.H0 + S)
            self.assertAlmostEqual(res.n_per_spin, float(_fermi(e, self.mu, self.beta).sum()), places=12)

    def test_dynamic_tail_exponent(self):
        """Single orbital, two-pole self-energy A/(iw - E): the exact density
        is the Fermi-weighted residue sum of the two poles of G."""
        from hwave.solver import hartree_fock as hf
        L, beta, mu = 8, 3.0, 0.1
        H0 = _ring(L, 1, seed=2)
        h = H0[:, 0, 0].real
        A, E = 0.3, -0.4
        disc = np.sqrt((h - mu - E) ** 2 + 4 * A)
        wp = 0.5 * ((h - mu + E) + disc)
        wm = 0.5 * ((h - mu + E) - disc)
        rp = (wp - E) / (wp - wm)
        rm = (wm - E) / (wm - wp)
        # poles of G measured from mu: G = (iw - E) / ((iw + mu - h)(iw - E) - A); poles at iw = w_pm
        n_exact = float(np.sum(rp * _fermi(wp, 0.0, beta) + rm * _fermi(wm, 0.0, beta)))
        heff = hf.heff_eigenpairs(H0, np.zeros_like(H0))
        errs = []
        for nmat in (64, 128, 256):
            iw = 1j * (2 * np.arange(nmat) + 1 - nmat) * np.pi / beta
            sig = (A / (iw - E))[:, None, None, None] * np.ones((1, L, 1, 1))
            G = _green(H0, sig, mu, beta, nmat)[None]
            res = hf.equal_time_density(G, heff, mu, beta, (L, 1, 1))
            errs.append(abs(res.n_per_spin - n_exact))
        slope = -np.polyfit(np.log([64, 128, 256]), np.log(errs), 1)[0]
        print("tail exponent", slope, errs)
        self.assertGreaterEqual(slope, 2.5)
        self.assertLessEqual(slope, 3.5)

    def test_refusals(self):
        from hwave.solver import hartree_fock as hf
        G = _green(self.H0, 0.0, self.mu, self.beta, self.nmat)[None]
        heff = hf.heff_eigenpairs(self.H0, np.zeros_like(self.H0))
        with self.assertRaises(ValueError):                    # non-Hermitian Heff
            bad = np.zeros_like(self.H0); bad[:, 0, 1] = 1.0
            hf.heff_eigenpairs(self.H0, bad)
        with self.assertRaises(hf.NonFiniteError):
            Gn = G.copy(); Gn[0, 0, 0, 0, 0] = np.nan
            hf.equal_time_density(Gn, heff, self.mu, self.beta, self.shape)
        with self.assertRaises(ValueError):                    # symmetry violation
            Gb = G.copy(); Gb[:, :, 0, 0, 1] += 0.5
            hf.equal_time_density(Gb, heff, self.mu, self.beta, self.shape)

    def test_hermitian_deviation_is_published(self):
        """The relative Frobenius deviation of rho_ab(r) = conj(rho_ba(-r))
        is a RESULT, not only the quantity of the refusal: the warn-and-
        continue policy of GitHub issue #199 reads it per iteration."""
        from hwave.solver import hartree_fock as hf
        G = _green(self.H0, 0.0, self.mu, self.beta, self.nmat)[None]
        heff = hf.heff_eigenpairs(self.H0, np.zeros_like(self.H0))
        res = hf.equal_time_density(G, heff, self.mu, self.beta, self.shape)
        self.assertIsInstance(res.hermitian_deviation, float)
        self.assertLess(res.hermitian_deviation, 1e-8)

    def test_sym_tol_none_projects_and_reports_the_deviation(self):
        """``sym_tol=None`` disables the REFUSAL only: the same deviation is
        reported, the density is still projected, and the value matches the
        one the refusing call quotes."""
        import re
        from hwave.solver import hartree_fock as hf
        G = _green(self.H0, 0.0, self.mu, self.beta, self.nmat)[None]
        heff = hf.heff_eigenpairs(self.H0, np.zeros_like(self.H0))
        Gb = G.copy(); Gb[:, :, 0, 0, 1] += 0.5
        with self.assertRaises(ValueError) as cm:
            hf.equal_time_density(Gb, heff, self.mu, self.beta, self.shape)
        quoted = re.search(r"relative deviation ([0-9.]+e[-+][0-9]+)", str(cm.exception))
        self.assertIsNotNone(quoted)
        res = hf.equal_time_density(Gb, heff, self.mu, self.beta, self.shape, sym_tol=None)
        self.assertGreater(res.hermitian_deviation, 1e-8)
        self.assertAlmostEqual(res.hermitian_deviation / float(quoted.group(1)), 1.0, places=3)
        # the projection still happened: the returned rho_r is exactly symmetric
        rev = np.conj(np.swapaxes(res.rho_r, -1, -2)).reshape(self.L, 1, 1, self.norb, self.norb)
        for ax in (0, 1, 2):
            rev = np.flip(np.roll(rev, -1, axis=ax), axis=ax)
        np.testing.assert_allclose(res.rho_r, rev.reshape(self.L, self.norb, self.norb),
                                   rtol=0, atol=1e-14)


if __name__ == "__main__":
    unittest.main()
