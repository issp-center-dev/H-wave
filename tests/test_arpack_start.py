"""The Eliashberg leading-eigenvalue solve is reproducible (GitHub issue #255).

Without a start vector ARPACK draws a random one on every call, so the
converged eigenvalue of one input moved by ~1e-9 relative from run to run
(the in-process vs post-processing pairing comparison failed in 2 of 40
runs). Every unseeded call now starts from :func:`hwave.sc._arpack_start`.
"""
import unittest
import unittest.mock

import numpy as np
from scipy.sparse.linalg import LinearOperator

from hwave.solver.eliashberg import eigen as sc_eigen


def _random_operator(n=60, seed=3):
    rng = np.random.default_rng(seed)
    m = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    m = 0.5 * (m + m.conj().T) + 0.3j * np.diag(rng.normal(size=n))   # non-Hermitian
    return lambda: (LinearOperator((n, n), matvec=lambda v: m @ v, dtype=complex), n)


class TestArpackStart(unittest.TestCase):
    def test_start_vector_is_fixed_and_yields_to_a_seed(self):
        A, n = _random_operator()()
        v1, v2 = sc_eigen._arpack_start(A), sc_eigen._arpack_start(A)
        np.testing.assert_array_equal(v1, v2)
        self.assertAlmostEqual(float(np.linalg.norm(v1)), 1.0, places=12)
        seed = np.ones(n, dtype=complex)
        self.assertIs(sc_eigen._arpack_start(A, seed), seed)

    def test_start_vector_has_the_operator_precision(self):
        for dt in (np.float32, np.float64, np.complex64, np.complex128):
            with self.subTest(dtype=dt):
                A = LinearOperator((10, 10), matvec=lambda v: 2.0 * v, dtype=dt)
                self.assertEqual(sc_eigen._arpack_start(A).dtype, np.dtype(dt))
        # an integer operator keeps a float64 start (eigs promotes it to double)
        Ai = LinearOperator((10, 10), matvec=lambda v: 2 * v, dtype=np.int64)
        self.assertEqual(sc_eigen._arpack_start(Ai).dtype, np.dtype(np.float64))

    def test_odd_sector_leading_eigenvalue_is_found(self):
        """The reason the start is generic and not constant: on an operator
        that commutes with the reflection i -> n-1-i (a stand-in for a
        lattice symmetry), a constant start lies entirely in the EVEN
        sector, and so does the whole Krylov space it starts; the leading
        eigenvalue here sits in the ODD sector."""
        n = 40
        J = np.eye(n)[::-1]
        rng = np.random.default_rng(5)
        h = rng.normal(size=(n, n)); h = 0.5 * (h + h.T)
        P_even, P_odd = 0.5 * (np.eye(n) + J), 0.5 * (np.eye(n) - J)
        m = P_even @ h @ P_even + P_odd @ (h + 10.0 * np.eye(n)) @ P_odd
        make = lambda: (LinearOperator((n, n), matvec=lambda v: m @ v, dtype=complex), n)
        A, _ = make()
        v = sc_eigen._arpack_start(A)
        self.assertGreater(float(np.linalg.norm(P_odd @ v)), 0.1)
        self.assertGreater(float(np.linalg.norm(P_even @ v)), 0.1)
        lam = sc_eigen._solve_leading(make, n, "arnoldi", num_eigenvalues=4,
                                spectral_shift="auto")[0]
        want = float(np.max(np.linalg.eigvalsh(m)))
        self.assertAlmostEqual(float(np.real(lam)), want, places=8)
        const = np.ones(n) / np.sqrt(n)                     # the rejected alternative
        self.assertLess(float(np.linalg.norm(P_odd @ const)), 1e-12)

    def test_repeated_solves_are_bit_identical(self):
        make = _random_operator()
        cases = (("arnoldi", {}), ("arnoldi", {"spectral_shift": "auto"}),
                 ("shift-invert-bicgstab", {}), ("shift-invert-bicgstab", {"sigma_shift": 2.0}))
        for mode, kw in cases:
            with self.subTest(mode=mode, **kw):
                a = sc_eigen._solve_leading(make, 60, mode, num_eigenvalues=4, **kw)
                lam_a, vec_a = complex(a[0]), np.array(a[1], copy=True)
                b = sc_eigen._solve_leading(make, 60, mode, num_eigenvalues=4, **kw)
                self.assertEqual(lam_a, complex(b[0]))
                np.testing.assert_array_equal(vec_a, b[1])

    def test_a_seed_is_used_and_left_unchanged(self):
        make = _random_operator()
        A, n = make()
        seed = np.random.default_rng(9).normal(size=n) + 0j
        keep = seed.copy()
        sc_eigen._solve_leading(make, n, "arnoldi", num_eigenvalues=4, seed_vec=seed)
        np.testing.assert_array_equal(seed, keep)


class TestContinuationStart(unittest.TestCase):
    """Issue #392: ``_solve_leading(start_vec=...)`` uses a continuation seed
    ONLY as the ARPACK start vector -- the normalized seed plus
    ``_START_VEC_ADMIX`` times the fixed generic start, normalized."""

    N = 60

    def _expected(self, A, seed):
        g = sc_eigen._arpack_start(A)
        v = seed / np.linalg.norm(seed) + sc_eigen._START_VEC_ADMIX * g
        return v / np.linalg.norm(v)

    def _seed(self, dtype=complex):
        rng = np.random.default_rng(17)
        s = 3.0 * rng.normal(size=self.N)
        if np.issubdtype(np.dtype(dtype), np.complexfloating):
            s = s + 2j * rng.normal(size=self.N)
        return s.astype(dtype)

    def test_seed_confined_to_an_invariant_subspace_hides_nothing(self):
        """The admix's purpose: a seed lying entirely in an invariant
        subspace of the operator (here the span of 60 modes with eigenvalues
        in [-2, -1]) would confine the Krylov space to it and hide the
        largest real part (+0.5) outside it. With the continuation start
        the run (its which='LM' solve, then the largest-real re-solve) finds
        what the unseeded run finds."""
        # diagonal, so the subspace is invariant EXACTLY (no round-off leak
        # out of it that ARPACK could amplify)
        n = 100
        rng = np.random.default_rng(21)
        lam = np.zeros(n)
        lam[:60] = np.linspace(-2.0, -1.0, 60)
        lam[60] = 0.5

        def make():
            return LinearOperator((n, n), matvec=lambda v: lam * v,
                                  dtype=complex), n
        seed = np.zeros(n, dtype=complex)
        seed[:60] = rng.normal(size=60) + 1j * rng.normal(size=60)
        ref, _v, _i = sc_eigen._solve_leading(make, n, "arnoldi",
                                              num_eigenvalues=4)
        got, _v, _i = sc_eigen._solve_leading(make, n, "arnoldi",
                                              num_eigenvalues=4,
                                              start_vec=seed)
        self.assertAlmostEqual(complex(ref).real, 0.5, places=8)
        self.assertAlmostEqual(complex(got).real, 0.5, places=8)

    def test_admix_constant(self):
        self.assertEqual(sc_eigen._START_VEC_ADMIX, 1.0e-2)

    def test_exact_mixture_dtype_norm_and_seed_untouched(self):
        for dt in (np.complex128, np.float64):
            with self.subTest(dtype=dt):
                A = LinearOperator((self.N, self.N), matvec=lambda v: 2.0 * v,
                                   dtype=dt)
                seed = self._seed(dt)
                before = seed.copy()
                v0 = sc_eigen._continuation_start(A, seed)
                np.testing.assert_allclose(v0, self._expected(A, seed),
                                           rtol=0, atol=1e-15)
                self.assertEqual(v0.dtype, np.dtype(dt))
                self.assertAlmostEqual(float(np.linalg.norm(v0)), 1.0,
                                       places=14)
                np.testing.assert_array_equal(seed, before)
                self.assertIsNot(v0, seed)

    def test_fallback_to_the_generic_start(self):
        A, n = _random_operator(self.N)()
        g = sc_eigen._arpack_start(A)
        bad_nan = self._seed()
        bad_nan[3] = np.nan
        bad_inf = self._seed()
        bad_inf[0] = np.inf
        for name, seed in (("none", None), ("zero", np.zeros(n, complex)),
                           ("nan", bad_nan), ("inf", bad_inf),
                           ("short", self._seed()[:-1]),
                           ("long", np.ones(n + 1, complex))):
            with self.subTest(seed=name):
                np.testing.assert_array_equal(
                    sc_eigen._continuation_start(A, seed), g)

    def _captured_v0(self, **kw):
        from scipy.sparse.linalg import eigs as real_eigs
        calls = []

        def spy(A, *a, **k):
            calls.append((k.get("which"), np.array(k.get("v0"), copy=True)))
            return real_eigs(A, *a, **k)

        with unittest.mock.patch.object(sc_eigen, "eigs", side_effect=spy):
            sc_eigen._solve_leading(_random_operator(self.N), self.N,
                                    "arnoldi", num_eigenvalues=4, **kw)
        return calls

    def test_solve_leading_passes_the_mixture_as_v0(self):
        A, _ = _random_operator(self.N)()
        seed = self._seed()
        before = seed.copy()
        expected = self._expected(A, seed)
        # the plain which='LM' solve
        calls = self._captured_v0(start_vec=seed)
        self.assertEqual(calls[0][0], "LM")
        np.testing.assert_allclose(calls[0][1], expected, rtol=0, atol=1e-15)
        # the largest-real solve (an explicit shift: v0 on A + sigma*I, same
        # dtype, same mixture)
        calls = self._captured_v0(start_vec=seed, spectral_shift=2.0)
        lr = [v for w, v in calls if w == "LR"]
        self.assertEqual(len(lr), 1)
        np.testing.assert_allclose(lr[0], expected, rtol=0, atol=1e-15)
        np.testing.assert_array_equal(seed, before)

    def test_seed_vec_wins_over_start_vec(self):
        seed = self._seed()
        other = self._seed()[::-1].copy()
        calls = self._captured_v0(seed_vec=seed, start_vec=other)
        np.testing.assert_array_equal(calls[0][1], seed)

    def test_no_start_vec_is_the_generic_start(self):
        A, _ = _random_operator(self.N)()
        calls = self._captured_v0()
        np.testing.assert_array_equal(calls[0][1], sc_eigen._arpack_start(A))


if __name__ == "__main__":
    unittest.main()
