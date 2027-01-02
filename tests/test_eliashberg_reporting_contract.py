"""Static-solver reporting contract: the requested pairing channel, the
"both" solver mode, the default solver and the temperature sweep.

* the static non-spin-orbital eigenvalue solver reports the leader of the
  REQUESTED parity sector even when more opposite-parity eigenvalues than
  num_eigenvalues lie above it;
* solver_mode = "both": eigen_converged, the returned value and the exit
  status follow the eigenvalue analysis; the iteration's convergence is
  recorded on its own line;
* an [eliashberg] table without solver_mode runs the eigenvalue solver
  (static and spin-orbital static public entries);
* hwave_tsweep does not accept a NaN leading eigenpair as a result nor chain
  its gap as a seed.
"""
import contextlib
import os
import shutil
import tempfile
import unittest
from unittest import mock

import numpy as np

import hwave.sc as sc
from hwave.solver.eliashberg import so_solve as sc_so
from hwave.solver.eliashberg import bond as sc_bond
from hwave.solver.eliashberg import static as sc_static
from hwave.solver.eliashberg import eigen as sc_eigen


class TestStaticChannelLeader(unittest.TestCase):
    SHAPE = (1, 1, 8, 1, 1)

    def _sector_basis(self, parity):
        n = int(np.prod(self.SHAPE))
        cols = []
        for j in range(n):
            e = np.zeros(n, complex)
            e[j] = 1.0
            p = sc_eigen._project_gap_parity(e.reshape(self.SHAPE),
                                       "singlet" if parity == "even"
                                       else "triplet").ravel()
            for c in cols:
                p = p - np.vdot(c, p) * c
            if np.linalg.norm(p) > 1e-10:
                cols.append(p / np.linalg.norm(p))
        return cols

    def test_requested_sector_leader_below_many_opposite_modes(self):
        """Odd (triplet) eigenvalues 0.9, 0.8, 0.7 lie above the even
        (singlet) leader 0.5; num_eigenvalues = 2 holds odd modes only. The
        singlet request must report 0.5 (dense in-sector oracle)."""
        even, odd = self._sector_basis("even"), self._sector_basis("odd")
        lam_even = [0.5, 0.1, -0.2, 0.05, -0.1][:len(even)]
        lam_odd = [0.9, 0.8, 0.7][:len(odd)]
        n = int(np.prod(self.SHAPE))
        M = np.zeros((n, n), complex)
        for lam, v in zip(lam_even + lam_odd, even + odd):
            M += lam * np.outer(v, v.conj())
        from scipy.sparse.linalg import aslinearoperator
        A = aslinearoperator(M)
        vals, gaps = sc_eigen._solve_eigenvalue(None, None, 1, 8, 1, 1,
                                          num_eigenvalues=2,
                                          operator=(A, n))
        vals, gaps, lead, lead_gap, found, _note, _sv = sc_eigen._channel_eigenpairs(
            vals, gaps, (A, n), self.SHAPE, "singlet", 2)
        self.assertTrue(found)
        self.assertAlmostEqual(lead.real, max(lam_even), delta=1e-10)
        self.assertTrue(sc_eigen._is_gap_parity(lead_gap, "singlet"))


def _legacy(tmp, **eli):
    from tests.test_sc_legacy_golden import _run_legacy
    return _run_legacy(tmp, **eli)


class TestBothModeFollowsTheEigenvalueAnalysis(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def _run(self, name, **eli):
        from tests.test_sc_legacy_golden import GOLDEN_DIR, _load_generator
        out = os.path.join(self.tmp, name)
        os.makedirs(out)
        shutil.copy(os.path.join(GOLDEN_DIR, "chi0q.npz"),
                    os.path.join(out, "chi0q.npz"))
        inp = _load_generator().build_input(out)
        inp["eliashberg"]["g2_tail"] = False
        inp["eliashberg"].update(eli)
        lam = sc.calc_eliashberg(inp)
        with open(os.path.join(out, "eigenvalue.dat")) as fh:
            return lam, fh.read()

    def test_failed_iteration_good_eigenanalysis(self):
        # the fixture's 40 shifted steps do not converge
        lam, text = self._run("a", solver_mode="both", num_eigenvalues=6)
        self.assertAlmostEqual(lam, 0.237711293, delta=1e-8)
        self.assertIn("# iteration_converged = false", text)
        self.assertIn("# eigen_converged = true", text)

    def test_good_iteration_failed_eigenanalysis(self):
        real = sc_static._channel_eigenpairs

        def failed(*a, **k):
            vals, gaps, _lead, _gap, _found, _note, _sv = real(*a, **k)
            return vals, gaps, complex(np.nan, np.nan), None, False, None, None
        with mock.patch.object(sc_static, "_channel_eigenpairs", failed):
            lam, text = self._run("b", solver_mode="both", num_eigenvalues=6,
                                  max_iter=3000)
        self.assertTrue(np.isnan(lam))
        self.assertIn("# iteration_converged = true", text)
        self.assertIn("# eigen_converged = false", text)


class TestDefaultSolverThroughThePublicEntry(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def test_static(self):
        from tests.test_sc_legacy_golden import GOLDEN_DIR, _load_generator
        out = os.path.join(self.tmp, "s")
        os.makedirs(out)
        shutil.copy(os.path.join(GOLDEN_DIR, "chi0q.npz"),
                    os.path.join(out, "chi0q.npz"))
        inp = _load_generator().build_input(out)
        inp["eliashberg"]["g2_tail"] = False
        inp["eliashberg"].pop("solver_mode")
        with mock.patch.object(sc_static, "_solve_iteration",
                               side_effect=AssertionError("iteration ran")):
            lam = sc.calc_eliashberg(inp)
        self.assertAlmostEqual(lam, 0.237711293, delta=1e-8)
        with open(os.path.join(out, "eigenvalue.dat")) as fh:
            self.assertIn("# Eigenvalue analysis", fh.read())

    def test_spin_orbital_static(self):
        from tests import test_sc_spin_orbital as S
        files = S._write_model(self.tmp, so=True)
        inp = S._input(self.tmp, files, True, {"chi0q_mode": "calc",
                                               "num_eigenvalues": 4})
        with S._quiet(), mock.patch.object(
                sc_static, "_so_solve_iteration",
                side_effect=AssertionError("iteration ran")):
            lam = sc.calc_eliashberg(inp)
        self.assertTrue(np.isfinite(lam))
        out = inp["file"]["output"]["path_to_output"]
        with open(os.path.join(out, "eigenvalue.dat")) as fh:
            self.assertIn("# Eigenvalue analysis", fh.read())


class TestTsweepRejectsNaN(unittest.TestCase):

    def test_parse_leading_eig_rejects_nan(self):
        import hwave.tsweep as ts
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        p = os.path.join(tmp, "eigenvalue.dat")
        with open(p, "w") as fw:
            fw.write("# index Re Im |ev| match\n0 nan nan nan 1\n")
        with self.assertRaisesRegex(ValueError, "not finite"):
            ts.parse_leading_eig(p)
        with open(p, "w") as fw:
            fw.write("# eigen_converged=false\n# index Re Im |ev| match\n"
                     "0 0.5 0.0 0.5 1\n")
        with self.assertRaisesRegex(ValueError, "eigen_converged"):
            ts.parse_leading_eig(p)



class TestChannelLeaderFromTheSectorSolve(unittest.TestCase):
    """For a kernel that commutes with parity, the static
    non-spin-orbital solver obtains the reported leader from a solve on the
    requested parity sector's own coordinates, whatever the global set held.
    Through the public static entry with the kernel replaced."""

    N = (1, 1, 4, 4, 1)

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def _basis(self, pairing_type):
        n = int(np.prod(self.N))
        cols = []
        for j in range(n):
            e = np.zeros(n, complex)
            e[j] = 1.0
            p = sc_eigen._project_gap_parity(e.reshape(self.N), pairing_type).ravel()
            for c in cols:
                p = p - np.vdot(c, p) * c
            if np.linalg.norm(p) > 1e-10:
                cols.append(p / np.linalg.norm(p))
        return cols

    def _kernel(self, even_vals, odd_vals, fill=-0.01, leak=0.0):
        even, odd = self._basis("singlet"), self._basis("triplet")
        n = int(np.prod(self.N))
        M = np.zeros((n, n), complex)
        ev = list(even_vals) + [fill] * (len(even) - len(even_vals))
        ov = list(odd_vals) + [fill] * (len(odd) - len(odd_vals))
        for lam, v in zip(ev + ov, even + odd):
            M += lam * np.outer(v, v.conj())
        if leak:
            M += leak * (np.outer(even[0], odd[0].conj())
                         + np.outer(odd[0], even[0].conj()))
        return M

    def _run(self, M, **eli):
        from scipy.sparse.linalg import aslinearoperator
        from tests.test_sc_legacy_golden import GOLDEN_DIR, _load_generator
        out = os.path.join(self.tmp, "o{}".format(len(os.listdir(self.tmp))))
        os.makedirs(out)
        shutil.copy(os.path.join(GOLDEN_DIR, "chi0q.npz"),
                    os.path.join(out, "chi0q.npz"))
        inp = _load_generator().build_input(out)
        inp["eliashberg"]["g2_tail"] = False
        inp["eliashberg"].update(eli)
        n = M.shape[0]
        # calc_eliashberg builds the sector operator itself, and the global
        # solve builds its own inside hwave.solver.eliashberg.eigen:
        # both call sites see the kernel
        with mock.patch.object(sc_static, "_make_kernel_operator",
                               return_value=(aslinearoperator(M), n)), \
                mock.patch.object(sc_eigen, "_make_kernel_operator",
                                  return_value=(aslinearoperator(M), n)):
            lam = sc.calc_eliashberg(inp)
        with open(os.path.join(out, "eigenvalue.dat")) as fh:
            return lam, fh.read()

    def test_omitted_positive_channel_leader(self):
        """Global which='LM' set [+100 (odd), -10 (even)]; the even (singlet)
        leader +5 is outside it. A leader taken from that set would be -10."""
        M = self._kernel([-10.0, 5.0], [100.0])
        lam, text = self._run(M, solver_mode="eigenvalue", num_eigenvalues=2)
        self.assertAlmostEqual(lam, 5.0, delta=1e-9)
        self.assertIn("# eigen_converged = true", text)
        self.assertIn("parity sector", text)

    def test_negative_channel_spectrum(self):
        """Retained global set [-1, -2] (odd); every even eigenvalue is at or
        below -100. A complement-penalty construction scaled by that set returns NaN."""
        M = self._kernel([-100.0, -120.0, -130.0], [-1.0, -2.0], fill=-150.0)
        lam, text = self._run(M, solver_mode="eigenvalue", num_eigenvalues=2)
        self.assertAlmostEqual(lam, -100.0, delta=1e-8)

    def _mixed_parity_spectrum(self, odd=(2.0,)):
        """A real kernel with a large complex pair hiding a singlet (#405)."""
        M = self._kernel([0.1, 0.25, 0.25, 0.8], odd, leak=0.05)
        u, v = self._basis("singlet")[1:3]
        return M + 1.5 * (np.outer(u, v.conj()) - np.outer(v, u.conj()))

    def test_non_commuting_hidden_positive_channel_leader(self):
        # The global LM bound passes on the triplet (~2). The retained
        # singlets 0.25 +/- 1.5i pass a positivity test but miss 0.8.
        M = self._mixed_parity_spectrum()
        vals, vecs = np.linalg.eig(M)
        expected = max(lam.real for lam, v in zip(vals, vecs.T)
                       if sc_eigen._is_gap_parity(v.reshape(self.N), "singlet"))
        self.assertAlmostEqual(expected, 0.8)
        for count, expected_calls in ((3, ["LM", "LR"]), (5, ["LM"])):
            with self.subTest(count=count), \
                    mock.patch.object(sc_eigen, "eigs", wraps=sc_eigen.eigs) as eigs:
                lam, text = self._run(M, solver_mode="eigenvalue",
                                      num_eigenvalues=count)
                self.assertEqual([c.kwargs["which"] for c in eigs.call_args_list],
                                 expected_calls)
                self.assertAlmostEqual(lam, expected, delta=1e-8)
                self.assertIn("# eigen_converged = true", text)
                rows = [s.split() for s in text.splitlines()
                        if s.strip() and not s.startswith("#") and len(s.split()) == 5]
                self.assertEqual(len(rows), count)
                self.assertAlmostEqual(float(rows[0][1]), expected, delta=1e-8)
                self.assertEqual(rows[0][-1], "1")
                note = "# eigenvalue listing: the 'LM' set could not certify"
                (self.assertIn if "LR" in expected_calls
                 else self.assertNotIn)(note, text)

    def test_non_commuting_explicit_lr_is_not_retried(self):
        # Its real part is below the minimum modulus but this is an LR set.
        M = self._kernel([0.1, 0.25 + 0.7j, 0.2], [2.0], leak=0.05)
        with mock.patch.object(sc_eigen, "eigs", wraps=sc_eigen.eigs) as eigs:
            lam, _ = self._run(M, solver_mode="eigenvalue", num_eigenvalues=2,
                               spectral_shift=1.5)
        self.assertEqual([c.kwargs["which"] for c in eigs.call_args_list], ["LR"])
        self.assertAlmostEqual(lam, 0.25, delta=1e-8)

    def test_non_commuting_no_channel_after_retry(self):
        # All three largest real parts belong to triplets. The old LM
        # pair is not a certified substitute when the retry has no match.
        M = self._mixed_parity_spectrum(odd=(2.0, 1.4, 1.3))
        lam, text = self._run(M, solver_mode="eigenvalue", num_eigenvalues=3)
        self.assertTrue(np.isnan(lam))
        self.assertIn("# eigen_converged = false", text)

    def test_non_commuting_no_match_in_magnitude_set(self):
        M = self._kernel([0.1, 0.8], [3.0, -2.0], leak=0.05)
        lam, _ = self._run(M, solver_mode="eigenvalue", num_eigenvalues=2)
        self.assertAlmostEqual(lam, 0.8, delta=1e-8)

    def test_non_commuting_retry_failure(self):
        # Preserve the shared driver's dense fallback and failure sentinel.
        from scipy.sparse.linalg import ArpackError
        real_eigs = sc_eigen.eigs

        def fail_lr(A, k, which, **kw):
            if which == "LR":
                raise ArpackError(-1)
            return real_eigs(A, k=k, which=which, **kw)

        M = self._mixed_parity_spectrum()
        with mock.patch.object(sc_eigen, "eigs", fail_lr):
            lam, _ = self._run(M, solver_mode="eigenvalue", num_eigenvalues=3)
            self.assertAlmostEqual(lam, 0.8, delta=1e-8)
            with mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
                lam, text = self._run(M, solver_mode="eigenvalue", num_eigenvalues=3)
                self.assertTrue(np.isnan(lam))
                self.assertIn("# eigen_converged = false", text)

    UNCERTIFIED_METHODS = ("subspace", "shift-invert-bicgstab",
                           "shift-invert-gmres", "shift-invert-lgmres")

    def test_non_commuting_other_methods_report_the_channel_leader(self):
        # Neither a block power iteration nor the eigenvalues nearest a
        # target bound the real parts left out (#434). Near the target 0.24
        # the retained singlets hide 0.8.
        from tests.approx_util import _caplog
        M = self._mixed_parity_spectrum()
        largest = np.sort(np.linalg.eigvals(M).real)[::-1][:3]
        for method in self.UNCERTIFIED_METHODS:
            extra = ({"sigma_shift": 0.24} if method.startswith("shift-invert")
                     else {})
            with self.subTest(method=method), \
                    _caplog("WARNING", logger="hwave_sc") as records:
                lam, text = self._run(M, solver_mode="eigenvalue",
                                      num_eigenvalues=3,
                                      eigenvalue_method=method, **extra)
                self.assertIn("listing is replaced",
                              " ".join(r.message for r in records))
                self.assertIn(
                    "# eigenvalue listing: the '{}' set could not certify the "
                    "'singlet' channel leader; replaced by a solve for the "
                    "largest real parts (selection LR".format(method), text)
                self.assertAlmostEqual(lam, 0.8, delta=1e-8)
                self.assertIn("# eigen_converged = true", text)
                rows = [s.split() for s in text.splitlines()
                        if s.strip() and not s.startswith("#") and len(s.split()) == 5]
                self.assertEqual(len(rows), 3)
                self.assertAlmostEqual(float(rows[0][1]), 0.8, delta=1e-8)
                self.assertEqual(rows[0][-1], "1")
                # the whole table holds the largest real parts, not the
                # eigenvalues of the first solve
                np.testing.assert_allclose(
                    sorted((float(r[1]) for r in rows), reverse=True),
                    largest, atol=1e-7)

    def test_non_commuting_failed_first_solve_is_not_a_match(self):
        """Every solve fails: NaN, never described as a leader, even with
        partial vectors of the channel's parity."""
        from scipy.sparse.linalg import ArpackNoConvergence
        from tests.approx_util import _caplog
        M = self._mixed_parity_spectrum()
        failure = ArpackNoConvergence(
            "no convergence", np.ones(3),
            np.array(self._basis("singlet")[:3]).T)
        for method in ("arnoldi", "shift-invert-gmres"):
            with self.subTest(method=method), \
                    mock.patch.object(sc_eigen, "eigs", side_effect=failure), \
                    mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1), \
                    _caplog("WARNING", logger="hwave_sc") as records:
                lam, text = self._run(M, solver_mode="eigenvalue",
                                      num_eigenvalues=3,
                                      eigenvalue_method=method)
                msg = " ".join(r.message for r in records)
                self.assertTrue(np.isnan(lam))
                self.assertIn("# eigen_converged = false", text)
                self.assertIn("the eigenvalue solve failed", msg)
                self.assertNotIn("dominantly of the requested parity", msg)
                # a failed plain Arnoldi solve is not repeated
                if method == "arnoldi":
                    self.assertNotIn("# eigenvalue listing:", text)
                else:
                    self.assertIn("replaces it failed (selection not-converged)",
                                  text)

    def test_non_commuting_failed_shift_invert_is_replaced(self):
        """Only the shift-invert solve fails: Arnoldi still gives the leader."""
        from scipy.sparse.linalg import ArpackError
        M = self._mixed_parity_spectrum()
        n = M.shape[0]
        failures = {
            "raises": dict(side_effect=ArpackError(-1)),
            "non-finite": dict(return_value=(np.full(3, np.nan + 0j),
                                             np.eye(n, 3, dtype=complex)))}
        for name, failure in failures.items():
            with self.subTest(failure=name), \
                    mock.patch.object(sc_eigen, "_eigs_shift_invert", **failure), \
                    mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
                lam, text = self._run(M, solver_mode="eigenvalue",
                                      num_eigenvalues=3,
                                      eigenvalue_method="shift-invert-gmres")
                self.assertAlmostEqual(lam, 0.8, delta=1e-8)
                self.assertIn("# eigen_converged = true", text)
                self.assertIn("# eigenvalue listing: the 'shift-invert-gmres' "
                              "solve failed", text)

    def test_non_commuting_other_methods_without_a_certified_leader(self):
        from scipy.sparse.linalg import ArpackError
        hidden = self._mixed_parity_spectrum(odd=(2.0, 1.4, 1.3))
        M = self._mixed_parity_spectrum()
        real_eigs = sc_eigen.eigs

        def fail_lr(A, k, which="LM", **kw):
            if which == "LR":
                raise ArpackError(-1)
            return real_eigs(A, k=k, which=which, **kw)

        for method in self.UNCERTIFIED_METHODS:
            opts = dict(solver_mode="eigenvalue", num_eigenvalues=3,
                        eigenvalue_method=method)
            if method.startswith("shift-invert"):
                # the first solve then holds singlets, but not 0.8
                opts["sigma_shift"] = 0.24
            with self.subTest(method=method, case="no match"):
                lam, text = self._run(hidden, **opts)
                self.assertTrue(np.isnan(lam))
                self.assertIn("# eigenvalue listing: ", text)
                self.assertIn("# eigen_converged = false", text)
            with mock.patch.object(sc_eigen, "eigs", fail_lr):
                with self.subTest(method=method, case="dense fallback"):
                    lam, _ = self._run(M, **opts)
                    self.assertAlmostEqual(lam, 0.8, delta=1e-8)
                with self.subTest(method=method, case="failed"), \
                        mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
                    lam, text = self._run(M, **opts)
                    self.assertTrue(np.isnan(lam))
                    self.assertIn("# eigen_converged = false", text)
                    self.assertIn("replaces it failed (selection not-converged)",
                                  text)

    def test_commuting_kernel_keeps_the_listing_of_other_methods(self):
        """The sector solve gives the leader; no whole-kernel re-solve."""
        M = self._kernel([0.8, 0.3], [2.0])
        real = sc_eigen._solve_leading
        for method in self.UNCERTIFIED_METHODS:
            with self.subTest(method=method), \
                    mock.patch.object(sc_eigen, "_solve_leading",
                                      side_effect=real) as solve:
                lam, text = self._run(M, solver_mode="eigenvalue",
                                      num_eigenvalues=3,
                                      eigenvalue_method=method)
                self.assertAlmostEqual(lam, 0.8, delta=1e-8)
                self.assertIn("parity sector", text)
                full = [c for c in solve.call_args_list
                        if c.args[1] == M.shape[0] and c.args[2] == "arnoldi"]
                self.assertEqual(full, [])

    def test_non_commuting_kernel_is_not_solved_in_a_sector(self):
        """A kernel that couples the parities does not commute with parity:
        the sector solve is refused by the parity guard; the reported value is
        the retained eigenpair that is dominantly of the requested parity."""
        from tests.approx_util import _caplog
        M = self._kernel([0.9, 0.2], [0.5], leak=0.05)
        with _caplog("WARNING", logger="hwave_sc") as records:
            lam, text = self._run(M, solver_mode="eigenvalue",
                                  num_eigenvalues=4)
        msg = " ".join(r.message for r in records)
        self.assertIn("does not commute with parity", msg)
        self.assertNotIn("parity sector", text)
        ev, vec = np.linalg.eig(M)
        i = int(np.argmax(ev.real))
        self.assertAlmostEqual(lam, ev[i].real, delta=1e-8)


class TestLegacyModelSmallNumEigenvalues(unittest.TestCase):

    def test_singlet_leader_with_two_eigenvalues(self):
        """Legacy static model, num_eigenvalues = 2: the global set holds the
        repulsive singlet mode -2.752 and a triplet 0.2377; reporting by the
        global set gave -2.752 for the singlet. The parity-sector solve
        reports the singlet leader 0.237711293 (the num_eigenvalues = 10
        value)."""
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        got = _legacy(os.path.join(tmp, "r"), solver_mode="eigenvalue",
                      num_eigenvalues=2)
        lines = [l for l in got["eigenvalue.dat"].decode().splitlines()
                 if l.strip() and not l.startswith("#")]
        self.assertAlmostEqual(float(lines[0]), 0.237711293, delta=1e-8)


def _realistic_triplet(out, mode, **eli):
    """Two-orbital fixture with a small CoulombInter, 32x32, T = 1, Nmat 64,
    triplet: the sector leader 0.0030320961 is threefold degenerate across
    parities in the global solve, whose channel row 0 is -0.00339162472."""
    from tests.test_sc_bond import _two_orbital_input, _write_w90
    os.makedirs(out, exist_ok=True)
    ci = os.path.join(out, "ci2.dat")
    _write_w90(ci, 2, [((1, 0, 0), (0, 1), 0.3), ((-1, 0, 0), (1, 0), 0.3),
                       ((0, 1, 0), (0, 0), 0.2), ((0, -1, 0), (0, 0), 0.2)])
    eli.setdefault("num_eigenvalues", 10)
    inp = _two_orbital_input(out, ci, solver_mode=mode, pairing_type="triplet",
                             max_iter=3000, **eli)
    inp["mode"]["param"]["CellShape"] = [32, 32, 1]
    return sc.calc_eliashberg(inp)


class TestListingLeadsWithTheReportedLeader(unittest.TestCase):
    """Every reader of the static eigenvalue.dat gets the reported leader: it
    is row 0 of the table (match 1) and the "# leading_eigenvalue" line."""

    LEAD = 0.0030320961

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.out = os.path.join(cls.tmp, "eig")
        cls.lam = _realistic_triplet(cls.out, "eigenvalue")
        with open(os.path.join(cls.out, "eigenvalue.dat")) as fh:
            cls.text = fh.read()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_parse_leading_eig_returns_the_reported_value(self):
        import hwave.tsweep as ts
        self.assertAlmostEqual(self.lam, self.LEAD, delta=1e-10)
        re, im, match = ts.parse_leading_eig(
            os.path.join(self.out, "eigenvalue.dat"))
        self.assertAlmostEqual(re, self.lam, delta=1e-10)
        self.assertEqual(match, 1)
        self.assertTrue(ts._eig_parseable(self.out, "eigenvalue.dat"))
        self.assertIn("# leading_eigenvalue = ", self.text)

    def test_row_zero_is_the_leader(self):
        rows = [l.split() for l in self.text.splitlines()
                if l.strip() and not l.startswith("#") and len(l.split()) == 5]
        self.assertEqual(int(rows[0][0]), 0)
        self.assertAlmostEqual(float(rows[0][1]), self.lam, delta=1e-10)
        self.assertEqual(int(rows[0][4]), 1)
        self.assertEqual([int(r[0]) for r in rows], list(range(len(rows))))
        # the old channel row 0 is still listed, below
        self.assertTrue(any(abs(float(r[1]) + 0.00339162472) < 1e-10
                            for r in rows[1:]))

    def test_sweep_result_path(self):
        """hwave_tsweep's result path reads the reported leader from a real
        static file (the solver is replaced by a copy of it)."""
        import copy
        import hwave.tsweep as ts
        text = self.text

        def fake_flex(*, input_dict):
            out = input_dict["file"]["output"]["path_to_output"]
            os.makedirs(out, exist_ok=True)
            np.savez(os.path.join(out, "sigma.npz"), sigma=np.ones((1,)),
                     momentum_convention="e_plus_ikR")
            return {"scf_converged": True, "scf_iterations": 3}

        def fake_eli(input_dict):
            out = input_dict["file"]["output"]["path_to_output"]
            os.makedirs(out, exist_ok=True)
            np.savez(os.path.join(out, "gap_dynamic.npz"), gap=np.ones((1,)))
            with open(os.path.join(out, "eigenvalue.dat"), "w") as fw:
                fw.write(text)
        base = {"mode": {"mode": "FLEX", "calc_scheme": "general",
                         "param": {"CellShape": [2, 2, 1], "SubShape": [1, 1, 1],
                                   "Nmat": 16, "filling": 0.5}},
                "file": {"input": {"interaction": {"Geometry": "geom.dat",
                                                   "Transfer": "transfer.dat"}},
                         "output": {"green": "green"}},
                "eliashberg": {"frequency": "dynamic", "chi0q_mode": "flex",
                               "solver_mode": "eigenvalue"},
                "continuation": {"temperatures": [0.01], "output_dir": "sweep",
                                 "run_eliashberg": True, "warm_start": True,
                                 "seed_gap": True,
                                 "summary_file": "lambda_vs_T.dat"}}
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        with mock.patch("hwave.qlms.run", fake_flex), \
                mock.patch("hwave.sc.calc_eliashberg", fake_eli):
            rows = ts.run(copy.deepcopy(base), base_dir=tmp)
        self.assertEqual(rows[0]["status"], "ok")
        self.assertAlmostEqual(rows[0]["re"], self.lam, delta=1e-10)
        self.assertEqual(rows[0]["match"], 1)

    def test_old_format_is_still_read_from_row_zero(self):
        import hwave.tsweep as ts
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        p = os.path.join(tmp, "eigenvalue.dat")
        with open(p, "w") as fw:
            fw.write("# Iteration eigenvalue\n0.5\n# Eigenvalue analysis\n"
                     "# index  Re  Im  |ev|  match\n   0  0.4 0.0 0.4 1\n"
                     "   1  0.3 0.0 0.3 0\n")
        self.assertEqual(ts.parse_leading_eig(p), (0.4, 0.0, 1))


class TestBothModeThreeValues(unittest.TestCase):

    def test_iteration_leader_and_old_row_zero_differ(self):
        """"both": the iteration's scalar (0.42, mocked), the sector leader
        (+5) and the old global row 0 (-10) are three different values. The
        table and "# leading_eigenvalue" carry +5; the iteration block keeps
        0.42 with its iteration_converged line."""
        import hwave.tsweep as ts
        t = TestChannelLeaderFromTheSectorSolve()
        t.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, t.tmp, ignore_errors=True)
        M = t._kernel([-10.0, 5.0], [100.0])
        real = sc_static._solve_iteration

        def fake_iteration(*a, **k):
            gap, _ev, _conv, n = real(*a, **dict(k, max_iter=2))
            return gap, 0.42, True, 7
        with mock.patch.object(sc_static, "_solve_iteration", fake_iteration):
            lam, text = t._run(M, solver_mode="both", num_eigenvalues=2)
        self.assertAlmostEqual(lam, 5.0, delta=1e-9)
        lines = text.splitlines()
        i = lines.index("# Iteration eigenvalue")
        self.assertEqual(lines[i + 1], "# iteration_converged = true")
        values = [l for l in lines if l.strip() and not l.startswith("#")]
        self.assertAlmostEqual(float(values[0]), 0.42, delta=1e-12)
        p = os.path.join(t.tmp, sorted(os.listdir(t.tmp))[-1], "eigenvalue.dat")
        re, _im, match = ts.parse_leading_eig(p)
        self.assertAlmostEqual(re, 5.0, delta=1e-9)
        self.assertEqual(match, 1)
        rows = [l.split() for l in values[1:]]
        self.assertAlmostEqual(float(rows[0][1]), 5.0, delta=1e-9)
        self.assertTrue(any(abs(float(r[1]) + 10.0) < 1e-9 for r in rows[1:]))


class TestSectorSolveDetails(unittest.TestCase):

    def test_null_opposite_sector_is_not_refused(self):
        """A kernel whose odd sector is analytically null still commutes
        with parity; the per-sector ratio used to report leakage 1.0."""
        t = TestChannelLeaderFromTheSectorSolve()
        t.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, t.tmp, ignore_errors=True)
        M = t._kernel([-10.0, 5.0], [], fill=0.0)
        even = t._basis("singlet")
        M = sum(lam * np.outer(v, v.conj())
                for lam, v in zip([-10.0, 5.0] + [-0.01] * (len(even) - 2),
                                  even))
        lam, text = t._run(M, solver_mode="eigenvalue", num_eigenvalues=1)
        self.assertAlmostEqual(lam, 5.0, delta=1e-9)
        self.assertIn("parity sector", text)

    def test_user_spectral_shift_is_applied_to_the_sector_solve(self):
        t = TestChannelLeaderFromTheSectorSolve()
        t.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, t.tmp, ignore_errors=True)
        M = t._kernel([-10.0, 5.0], [100.0])
        lam, text = t._run(M, solver_mode="eigenvalue", num_eigenvalues=2,
                           spectral_shift=20.0)
        self.assertAlmostEqual(lam, 5.0, delta=1e-9)
        self.assertIn("selection LR", text)

    def test_no_false_opposite_channel_warning_on_the_sector_path(self):
        from tests.approx_util import _caplog
        t = TestChannelLeaderFromTheSectorSolve()
        t.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, t.tmp, ignore_errors=True)
        M = t._kernel([0.1, 0.05], [100.0, 90.0])
        with _caplog("WARNING", logger="hwave_sc") as records:
            lam, _text = t._run(M, solver_mode="eigenvalue", num_eigenvalues=2)
        self.assertAlmostEqual(lam, 0.1, delta=1e-9)
        self.assertFalse([r for r in records
                          if "belongs to the other channel" in r.message])


class TestBondDiagnosticsLeadingCluster(unittest.TestCase):

    def test_cluster_from_the_sector_spectrum(self):
        """The leading cluster is that of the reported state: with a sector
        spectrum given it is clustered there (doublet 5, 5+1e-9), not in the
        global listing (whose row 0 would describe a different state)."""
        prov = {}
        listing = np.array([5.0, 100.0, -10.0])
        kx = np.linspace(0, 2.0 * np.pi, 4, endpoint=False)
        kz = np.linspace(0, 2.0 * np.pi, 1, endpoint=False)
        sc_bond._bond_diagnostics_record(prov, None, listing, None, 1, kx, kx, kz,
                                    sector_eigenvalues=np.array(
                                        [5.0, 5.0 + 1e-9, 1.0]))
        self.assertEqual(prov["bond_diagnostics_leading_cluster_size"], 2)
        self.assertEqual(prov["bond_diagnostics_leading_cluster_source"],
                         "channel parity-sector spectrum")

    def test_unavailable_without_a_leader(self):
        prov = {}
        kx = np.linspace(0, 2.0 * np.pi, 4, endpoint=False)
        kz = np.linspace(0, 2.0 * np.pi, 1, endpoint=False)
        sc_bond._bond_diagnostics_record(prov, None, np.array([1.0, 0.5]), None, 1,
                                    kx, kx, kz, leader_available=False)
        self.assertEqual(prov["bond_diagnostics_leading_cluster"], "n/a")


def _assert_rows_are_eigenvectors(tc, M, vals, gaps, rtol=1e-8):
    """Every emitted (lambda, v) pair satisfies A v = lambda v, each judged
    on its own scale: ``||A v - lambda v|| / ||v|| <= rtol |lambda| +
    floor``, with ``floor = 10 n eps ||A||`` the round-off a backward-stable
    eigensolver leaves. A larger unrelated eigenvalue elsewhere in the set
    does not loosen the check of a small one."""
    n = M.shape[0]
    floor = 10.0 * n * np.finfo(float).eps * np.linalg.norm(M, 2)
    for lam, g in zip(vals, gaps):
        v = np.asarray(g).ravel()
        r = np.linalg.norm(M @ v - lam * v) / np.linalg.norm(v)
        tc.assertLessEqual(r, rtol * abs(lam) + floor, (lam, r))


class TestListingWithLeaderKeepsTheGlobalSet(unittest.TestCase):
    """Row 0 of the static table is the reported leader; rows 1.. are the
    global eigen-analysis set exactly as the solver returned it. Nothing is
    merged, so a state may be listed twice (once as row 0) but no vector is
    paired with an eigenvalue it does not have."""

    SHAPE = (1, 1, 4, 1, 1)

    def _check(self, M, vals, gaps, lead, lead_gap):
        out_v, out_g = sc_eigen._listing_with_leader(vals, gaps, lead, lead_gap)
        self.assertEqual(len(out_v), len(vals) + 1)
        self.assertEqual(out_v[0], lead)
        np.testing.assert_array_equal(out_g[0],
                                      np.asarray(lead_gap).reshape(self.SHAPE))
        np.testing.assert_array_equal(out_v[1:], vals)
        np.testing.assert_array_equal(out_g[1:], gaps)
        _assert_rows_are_eigenvectors(self, M, out_v, out_g)
        return out_v, out_g

    def test_exactly_degenerate_mixed_basis(self):
        """Eigenvalue 5 shared by one odd and two even states, returned by
        the global solve in a parity-mixed basis: rows 1.. keep all three."""
        rng = np.random.default_rng(3)
        P = TestStaticChannelLeader()
        P.SHAPE = self.SHAPE
        even, odd = P._sector_basis("even"), P._sector_basis("odd")
        vecs = [odd[0], even[0], even[1]]
        others = [(1.0, v) for v in even[2:]] + [(0.5, v) for v in odd[1:]]
        M = 5.0 * sum(np.outer(v, v.conj()) for v in vecs)
        for l, v in others:
            M = M + l * np.outer(v, v.conj())
        mix, _ = np.linalg.qr(rng.standard_normal((3, 3)))
        rows = np.stack(vecs, axis=1) @ mix
        gaps = np.array([rows[:, i].reshape(self.SHAPE) for i in range(3)]
                        + [v.reshape(self.SHAPE) for _l, v in others])
        vals = np.array([5.0, 5.0, 5.0] + [l for l, _v in others], complex)
        out_v, out_g = self._check(M, vals, gaps, 5.0 + 0j,
                                   odd[0].reshape(self.SHAPE))
        V5 = np.stack([g.ravel() for v, g in zip(out_v[1:], out_g[1:])
                       if abs(v - 5.0) < 1e-12], axis=1)
        self.assertEqual(np.linalg.matrix_rank(V5, tol=1e-8), 3)

    def test_non_normal_near_degenerate(self):
        """Eigenvalues 5 and 5 + 1e-9 with eigenvectors 1e-7 apart: the
        distinct state stays listed with its own eigenvalue."""
        n = 4
        S = np.eye(n, dtype=complex)
        S[1, 1] = 1e-7                       # v2 = e0 + 1e-7 e1
        S[0, 1] = 1.0
        D = np.diag([5.0, 5.0 + 1e-9, 0.3, -0.2]).astype(complex)
        M = S @ D @ np.linalg.inv(S)
        v1 = S[:, 0] / np.linalg.norm(S[:, 0])
        v2 = S[:, 1] / np.linalg.norm(S[:, 1])
        gaps = np.array([v2.reshape(self.SHAPE), S[:, 2].reshape(self.SHAPE),
                         S[:, 3].reshape(self.SHAPE)])
        vals = np.array([5.0 + 1e-9, 0.3, -0.2], complex)
        self._check(M, vals, gaps, 5.0 + 0j, v1.reshape(self.SHAPE))

    def test_high_dynamic_range(self):
        """vals = [1, 1e12, 1.5], leader 1: the orthogonal 1.5 state keeps
        eigenvalue 1.5 (an unrelated 1e12 eigenvalue does not widen any
        window), and the leader is listed again in the global rows."""
        Q, _ = np.linalg.qr(np.random.default_rng(5).standard_normal((4, 4)))
        lam = [1.0, 1.0e12, 1.5, 0.25]
        M = (Q * np.array(lam)) @ Q.T
        gaps = np.array([Q[:, i].reshape(self.SHAPE) for i in range(3)],
                        complex)
        vals = np.array(lam[:3], complex)
        out_v, _g = self._check(M, vals, gaps, 1.0 + 0j,
                                Q[:, 0].reshape(self.SHAPE))
        self.assertEqual(int(np.sum(np.abs(out_v - 1.0) < 1e-12)), 2)
        self.assertEqual(int(np.sum(np.abs(out_v - 1.5) < 1e-12)), 1)


class TestStaticTableRowCount(unittest.TestCase):
    """The static table is the reported leader followed by the global
    listing: num_eigenvalues + 1 rows, whether or not the leader's state is
    also in the global set; tsweep still parses the leader."""

    def _rows(self, text):
        return [l.split() for l in text.splitlines()
                if l.strip() and not l.startswith("#") and len(l.split()) == 5]

    def _case(self, num_eigenvalues):
        import hwave.tsweep as ts
        t = TestChannelLeaderFromTheSectorSolve()
        t.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, t.tmp, ignore_errors=True)
        M = t._kernel([-10.0, 5.0], [100.0])
        lam, text = t._run(M, solver_mode="eigenvalue",
                           num_eigenvalues=num_eigenvalues)
        self.assertAlmostEqual(lam, 5.0, delta=1e-9)
        rows = self._rows(text)
        self.assertEqual(len(rows), num_eigenvalues + 1)
        self.assertAlmostEqual(float(rows[0][1]), 5.0, delta=1e-9)
        self.assertEqual(int(rows[0][4]), 1)
        p = os.path.join(t.tmp, sorted(os.listdir(t.tmp))[-1],
                         "eigenvalue.dat")
        re, _im, match = ts.parse_leading_eig(p)
        self.assertAlmostEqual(re, 5.0, delta=1e-9)
        self.assertEqual(match, 1)
        return rows

    def test_leader_outside_the_global_set(self):
        rows = self._case(2)                 # global LM set: 100, -10
        self.assertEqual(sum(abs(float(r[1]) - 5.0) < 1e-9 for r in rows), 1)

    def test_leader_also_in_the_global_set(self):
        rows = self._case(3)                 # global LM set: 100, -10, 5
        self.assertEqual(sum(abs(float(r[1]) - 5.0) < 1e-9 for r in rows), 2)


class TestChannelLeaderAlwaysFromTheSectorSolve(unittest.TestCase):
    """Static non-SO, parity-commuting kernel: the reported leader always
    comes from the channel's parity-sector solve, whatever the global
    which='LM' set holds. Counterexamples to taking it from that set
    instead, through the public entry."""

    def _run(self, M, pairing_type, num_eigenvalues):
        t = TestChannelLeaderFromTheSectorSolve()
        t.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, t.tmp, ignore_errors=True)
        calls = []
        real = sc_eigen._parity_sector_basis

        def spy(*a, **k):
            calls.append(a)
            return real(*a, **k)
        with mock.patch.object(sc_eigen, "_parity_sector_basis", side_effect=spy):
            lam, text = t._run(M, solver_mode="eigenvalue",
                               num_eigenvalues=num_eigenvalues,
                               pairing_type=pairing_type)
        self.assertGreater(len(calls), 0)
        self.assertIn("own coordinates", text)
        self.assertNotIn("certified", text)
        return lam

    def test_omitted_leader(self):
        """The singlet leader +5 is outside the LM set [+100 (odd), -10]."""
        M = TestChannelLeaderFromTheSectorSolve()._kernel([-10.0, 5.0], [100.0])
        self.assertAlmostEqual(self._run(M, "singlet", 2), 5.0, delta=1e-9)

    def test_negative_listed_channel_pairs_below_the_bound(self):
        """Like the 64x64 triplet: the listed odd pairs are negative (-4.48)
        while the odd sector's largest real part, +4.479, is not listed."""
        M = TestChannelLeaderFromTheSectorSolve()._kernel(
            [5.4, -5.4, 4.5, -4.5], [-4.48, 4.479], fill=-0.01)
        self.assertAlmostEqual(self._run(M, "triplet", 5), 4.479, delta=1e-9)

    def test_large_unrelated_eigenvalue(self):
        """LM set [1e12 (odd), -1 (even)]; the even leader +0.9 is omitted.
        A tolerance scaled by the 1e12 mode would accept -1."""
        M = TestChannelLeaderFromTheSectorSolve()._kernel(
            [-1.0, 0.9], [1.0e12], fill=-0.01)
        # the 1e12 mode leaves ~1e-4 of round-off (1e12 x eps) in the even
        # block, so the value is checked at that level: +0.9, not -1
        self.assertAlmostEqual(self._run(M, "singlet", 2), 0.9, delta=1e-3)

    def test_leader_degenerate_across_parities(self):
        """Even {5, 3}, odd {5}: the global solve may return the degenerate
        5 pair in a parity-mixed basis, which no parity test recognises; the
        singlet leader is 5, not 3."""
        M = TestChannelLeaderFromTheSectorSolve()._kernel(
            [5.0, 3.0], [5.0], fill=-0.01)
        self.assertAlmostEqual(self._run(M, "singlet", 3), 5.0, delta=1e-9)

    def test_realistic_triplet_with_many_eigenvalues(self):
        """Two-orbital 32x32 triplet: its leader 0.0030320961 is threefold
        degenerate across parities; with num_eigenvalues = 32 the listed
        triplet pairs do not contain it."""
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        lam = _realistic_triplet(os.path.join(tmp, "o"), "eigenvalue",
                                 num_eigenvalues=32)
        self.assertAlmostEqual(lam, 0.0030320961, delta=1e-10)


class TestStaticTableAtTheDimensionCap(unittest.TestCase):
    """num_eigenvalues >= vec_size - 1: the global solve returns at most
    vec_size - 2 eigenpairs, and the sector solve's leader is prepended to
    however many were returned. The global rows keep their parity order
    (channel parity first) and are not merged."""

    def test_row_count_and_order(self):
        t = TestChannelLeaderFromTheSectorSolve()
        t.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, t.tmp, ignore_errors=True)
        M = t._kernel([-10.0, 5.0], [100.0])
        vec_size = M.shape[0]
        for num in (vec_size - 1, vec_size + 4):
            with self.subTest(num_eigenvalues=num):
                lam, text = t._run(M, solver_mode="eigenvalue",
                                   num_eigenvalues=num)
                self.assertAlmostEqual(lam, 5.0, delta=1e-9)
                rows = [l.split() for l in text.splitlines()
                        if l.strip() and not l.startswith("#")
                        and len(l.split()) == 5]
                self.assertEqual(len(rows), 1 + (vec_size - 2))
                self.assertEqual([int(r[0]) for r in rows],
                                 list(range(len(rows))))
                self.assertAlmostEqual(float(rows[0][1]), 5.0, delta=1e-9)
                self.assertEqual(int(rows[0][4]), 1)
                match = [int(r[4]) for r in rows[1:]]
                # channel-parity (even) rows first, then the opposite parity
                self.assertEqual(match, sorted(match, reverse=True))
                self.assertIn(0, match)
                values = [float(r[1]) for r in rows[1:]]
                for v in (100.0, -10.0, 5.0):
                    self.assertTrue(any(abs(x - v) < 1e-8 for x in values), v)


def _failing_first_lm(fail_lr=False):
    """Patches: the FIRST which='LM' ARPACK call of sc (the global solve) raises
    ArpackNoConvergence (later ones run), optionally every which='LR' call
    too, and the dense fallback is unavailable."""
    import scipy.sparse.linalg as spl
    real_eigs = sc_eigen.eigs
    state = {"lm": 0}

    def eigs(A, k=6, which="LM", **kw):
        if which == "LM":
            state["lm"] += 1
            if state["lm"] == 1:
                raise spl.ArpackNoConvergence("forced", np.array([]),
                                              np.array([]))
        if which == "LR" and fail_lr:
            raise spl.ArpackNoConvergence("forced", np.array([]), np.array([]))
        return real_eigs(A, k=k, which=which, **kw)
    return (mock.patch.object(sc_eigen, "eigs", eigs),
            mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1), state)


def _dyn_channel_kernel(channel_vals, other_val, shape=(1, 1, 4, 1, 1, 4)):
    """A dynamic kernel that conserves the singlet channel's even-frequency
    sector: eigenvalues ``channel_vals`` (then the last one repeated) there,
    ``other_val`` on its complement."""
    from hwave.solver.eliashberg import dynamic as ed
    n = int(np.prod(shape))
    I = np.eye(n, dtype=complex)
    P = np.column_stack([ed._project_parity_dynamic(
        I[:, j].reshape(shape), "singlet").ravel() for j in range(n)])
    U, s, _ = np.linalg.svd(P)
    r = int((s > 1e-8).sum())
    B, C = U[:, :r], U[:, r:]
    lam = list(channel_vals) + [channel_vals[-1]] * (r - len(channel_vals))
    M = B @ np.diag(lam) @ B.conj().T + other_val * (C @ C.conj().T)
    return M, shape


def _run_dynamic(M, shape, **eli):
    from hwave.solver.eliashberg import dynamic as ed
    info = {}
    phi0 = ed._project_seed_dynamic(np.ones(shape, complex), "singlet")
    eli = dict({"solver_mode": "eigenvalue", "num_eigenvalues": 2}, **eli)
    mv = M if callable(M) else (lambda x: M @ np.asarray(x).ravel())
    out = ed.run_leading_eigenproblem(
        mv, shape, eli, "singlet", phi0=phi0,
        seed_vec=None, use_ir=False, axF=None, nmat=shape[-1], info_out=info)
    return out, info


def _in_channel_sector(tc, gap, shape, pairing_type="singlet"):
    """The gap is finite, nonzero and lies in the channel's even-frequency
    sector."""
    from hwave.solver.eliashberg import dynamic as ed
    g = np.asarray(gap).ravel()
    tc.assertTrue(np.all(np.isfinite(g)))
    tc.assertGreater(np.linalg.norm(g), 0.0)
    np.testing.assert_allclose(
        ed._project_parity_dynamic(g.reshape(shape), pairing_type).ravel(),
        g, atol=1e-10 * np.linalg.norm(g))


def _all_eigs_failing(kind):
    """An ``eigs`` replacement for which every call fails: ARPACK
    non-convergence, another ARPACK error, or non-finite eigenvalues."""
    import scipy.sparse.linalg as spl

    def eigs(A, k=6, **kw):
        if kind == "no-convergence":
            raise spl.ArpackNoConvergence("forced", np.array([]),
                                          np.array([]))
        if kind == "arpack-error":
            raise spl.ArpackError(-3)
        return (np.full(k, np.nan, complex),
                np.full((A.shape[0], k), np.nan, complex))
    return eigs


class TestDynamicShiftInvertLeader(unittest.TestCase):
    """An unseeded target cannot certify a channel leader (#439)."""

    def test_largest_real_even_when_the_target_misses_it(self):
        # In both examples the complementary eigenvalues lie below the
        # channel, so the full dense maximum is also the channel leader.
        for method in ("shift-invert-gmres", "shift-invert-bicgstab",
                       "shift-invert-lgmres"):
            for vals, other, target in (([0.8, 0.3, 0.25, 0.2], -1., 0.24),
                                        ([0.8, -2.5, -3., -4.], -5., None)):
                with self.subTest(method=method, target=target):
                    M, shape = _dyn_channel_kernel(vals, other)
                    ref = np.linalg.eigvalsh(M)[-1]
                    out, info = _run_dynamic(M, shape, num_eigenvalues=3,
                                             eigenvalue_method=method, sigma_shift=target)
                    self.assertTrue(info["eigen_converged"])
                    self.assertEqual(out[8], "LR_projected")
                    self.assertAlmostEqual(out[0], ref, delta=1e-10)
                    self.assertAlmostEqual(out[2][0], ref, delta=1e-10)
                    g = out[1].ravel()
                    _in_channel_sector(self, g, shape)
                    np.testing.assert_allclose(M @ g, ref * g, atol=1e-10)

    def test_failed_largest_real_solve_reports_nan(self):
        M, shape = _dyn_channel_kernel([0.8, 0.3, 0.25, 0.2], -1.)
        with mock.patch.object(sc_eigen, "eigs", _all_eigs_failing("no-convergence")), \
                mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
            out, info = _run_dynamic(M, shape, eigenvalue_method="shift-invert-gmres",
                                     sigma_shift=0.24)
        self.assertTrue(np.isnan(out[0]))
        self.assertFalse(info["eigen_converged"])
        self.assertEqual(out[8], "not-converged")

    def test_requested_method_is_still_validated(self):
        M, shape = _dyn_channel_kernel([0.8, 0.3], -1.)
        with self.assertRaisesRegex(ValueError, "spectral_shift"):
            _run_dynamic(M, shape, eigenvalue_method="shift-invert-gmres",
                         spectral_shift="auto")
        with self.assertRaisesRegex(ValueError, "Unknown linear solver"):
            _run_dynamic(M, shape, eigenvalue_method="shift-invert-typo")


class TestProjectedSolveFailureContract(unittest.TestCase):
    """The projected dynamic solve runs the shared driver on the channel
    sector's own coordinates, with no preliminary solve of its own. When its
    ARPACK solves fail, the sector operator is diagonalized densely up to
    _DENSE_FALLBACK_MAX; above it the run reports NaN with eigen_converged =
    false, the label "not-converged" and a finite placeholder gap in the
    channel sector -- never the largest-magnitude value as the leader."""

    KINDS = ("no-convergence", "arpack-error", "non-finite")

    def test_reports_the_channel_leader(self):
        M, shape = _dyn_channel_kernel([-10.0, -12.0], 0.5)
        out, info = _run_dynamic(M, shape)
        self.assertAlmostEqual(out[0], -10.0, delta=1e-8)
        self.assertIs(info["eigen_converged"], True)
        self.assertEqual(out[8], "LR_projected")

    def test_failed_solve_is_diagonalized_densely(self):
        M, shape = _dyn_channel_kernel([-10.0, -12.0], 0.5)
        for kind in self.KINDS:
            with self.subTest(kind=kind), \
                    mock.patch.object(sc_eigen, "eigs", _all_eigs_failing(kind)):
                out, info = _run_dynamic(M, shape)
            self.assertAlmostEqual(out[0], -10.0, delta=1e-10)
            self.assertIs(info["eigen_converged"], True)
            self.assertEqual(out[8], "LR_projected")
            _in_channel_sector(self, out[1], shape)

    def test_failed_solve_above_the_dense_limit_gives_nan(self):
        for vals, other in (([-10.0, -12.0], 0.5), ([0.7, 0.3], -0.2)):
            M, shape = _dyn_channel_kernel(vals, other)
            for kind in self.KINDS:
                with self.subTest(vals=vals, kind=kind), \
                        mock.patch.object(sc_eigen, "eigs",
                                          _all_eigs_failing(kind)), \
                        mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
                    out, info = _run_dynamic(M, shape)
                self.assertTrue(np.isnan(out[0]))
                self.assertIs(info["eigen_converged"], False)
                self.assertEqual(out[8], "not-converged")
                _in_channel_sector(self, out[1], shape)

    def test_failed_largest_real_re_solve(self):
        """The which='LM' set converges but cannot contain the largest real
        part (channel {-10, -12, ..., 0.1}-like spectra put it far below), and
        the re-solve for it fails: dense up to the limit, NaN above."""
        import scipy.sparse.linalg as spl
        M, shape = _dyn_channel_kernel([0.1, -10.0, -12.0, -11.0, -13.0],
                                       0.5)
        real_eigs = sc_eigen.eigs

        def eigs(A, k=6, which="LM", **kw):
            if which == "LR":
                raise spl.ArpackNoConvergence("forced", np.array([]),
                                              np.array([]))
            return real_eigs(A, k=k, which=which, **kw)
        with mock.patch.object(sc_eigen, "eigs", eigs):
            out, info = _run_dynamic(M, shape)
        self.assertAlmostEqual(out[0], 0.1, delta=1e-10)
        self.assertEqual(out[8], "LR_projected")
        with mock.patch.object(sc_eigen, "eigs", eigs), \
                mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
            out, info = _run_dynamic(M, shape)
        self.assertTrue(np.isnan(out[0]))
        self.assertIs(info["eigen_converged"], False)
        self.assertEqual(out[8], "not-converged")
        _in_channel_sector(self, out[1], shape)

    def test_zero_kernel(self):
        """An exactly zero kernel reports lambda = 0, converged, with a
        finite gap in the channel sector -- below and above the dense limit,
        whether ARPACK returns zeros or stops with error -9 ("starting vector
        is zero"; version dependent, so it is also forced here)."""
        import scipy.sparse.linalg as spl
        shape = (1, 1, 4, 1, 1, 4)
        n = int(np.prod(shape))

        def minus_9(A, k=6, **kw):
            raise spl.ArpackError(-9)
        for forced in (False, True):
            for dense_max in (sc_eigen._DENSE_FALLBACK_MAX, 1):
                patches = [mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX",
                                             dense_max)]
                if forced:
                    patches.append(mock.patch.object(sc_eigen, "eigs", minus_9))
                with self.subTest(forced=forced, dense_max=dense_max), \
                        patches[0], (patches[1] if forced
                                     else contextlib.nullcontext()):
                    out, info = _run_dynamic(np.zeros((n, n), complex),
                                             shape)
                    self.assertEqual(out[0], 0.0)
                    self.assertIs(info["eigen_converged"], True)
                    self.assertEqual(out[8], "LR_projected")
                    _in_channel_sector(self, out[1], shape)
                    self.assertIn("the kernel is exactly zero on the "
                                  "'singlet' channel sector", out[4])


def _zero_op(n):
    from scipy.sparse.linalg import LinearOperator
    return LinearOperator((n, n), matvec=lambda v: np.zeros_like(
        np.asarray(v).ravel()), dtype=complex)


def _forced_arpack_error(code):
    import scipy.sparse.linalg as spl

    def eigs(A, k=6, **kw):
        raise spl.ArpackError(code)
    return mock.patch.object(sc_eigen, "eigs", eigs)


class TestExactlyZeroOperator(unittest.TestCase):
    """ARPACK error -9 ("starting vector is zero") or an all-zero
    largest-magnitude sample, on an operator that maps independent random
    vectors (and, up to the dense limit, every unit vector) to exactly zero,
    means the operator is zero: every eigenvalue is 0, reported with the
    selection "null-operator" and finite vectors, at any dimension. The same
    check runs before a solve with an explicit shift. Any other error, and
    -9 on an operator that is not exactly zero, keeps the dense-or-NaN
    contract."""

    def test_shared_driver_every_method(self):
        n = 40
        for method, shift in (("arnoldi", None), ("arnoldi", "auto"),
                              ("shift-invert-gmres", None)):
            kw = {} if shift is None else {"spectral_shift": shift}
            for dense_max in (sc_eigen._DENSE_FALLBACK_MAX, 1):
                with self.subTest(method=method, shift=shift,
                                  dense_max=dense_max), \
                        _forced_arpack_error(-9), \
                        mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX",
                                          dense_max):
                    lam, vec, info = sc_eigen._solve_leading(
                        lambda: (_zero_op(n), n), n, method,
                        num_eigenvalues=4, **kw)
                    self.assertEqual(lam, 0.0)
                    self.assertEqual(info["selection"], "null-operator")
                    self.assertIs(info.get("null_operator"), True)
                    vals = np.asarray(info["eigenvalues"])
                    self.assertTrue(np.all(vals == 0.0))
                    vecs = np.asarray(info["eigenvectors"])
                    self.assertEqual(vecs.shape[0], n)
                    self.assertTrue(np.all(np.isfinite(vecs)))
                    np.testing.assert_allclose(
                        np.linalg.norm(vecs, axis=0), 1.0, atol=1e-12)

    def test_successful_zero_sample_matches_error_minus_nine(self):
        """Some ARPACK builds return a zero spectrum without an error (#330)."""
        n = 40

        def zeros(A, k=6, **kw):
            return np.zeros(k, complex), np.eye(n, k, dtype=complex)

        for method, shift in (("arnoldi", None), ("arnoldi", "auto"),
                              ("shift-invert-gmres", None)):
            for limit in (1, sc_eigen._DENSE_FALLBACK_MAX):
                def solve():
                    return sc_eigen._solve_leading(
                        lambda: (_zero_op(n), n), n, method,
                        num_eigenvalues=4, spectral_shift=shift)

                with self.subTest(method=method, shift=shift, limit=limit), \
                        mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", limit):
                    with _forced_arpack_error(-9):
                        _, _, ref = solve()
                    with mock.patch.object(sc_eigen, "eigs", side_effect=zeros) as calls:
                        value, _, info = solve()
                    self.assertEqual(calls.call_count, 1)
                    self.assertEqual(value, 0.)
                    self.assertEqual(info["selection"], "null-operator")
                    self.assertTrue(info["null_operator"])
                    for key in ("lm_solve_failed", "shift_invert_failed",
                                "lr_retry_failed"):
                        self.assertNotIn(key, info)
                        self.assertNotIn(key, ref)
                    np.testing.assert_array_equal(info["eigenvectors"], ref["eigenvectors"])

    def test_nilpotent_is_not_the_zero_operator(self):
        """A nonzero matrix can have only zero eigenvalues."""
        from scipy.sparse.linalg import aslinearoperator
        M = np.zeros((16, 16), complex)
        M[0, -1] = 1.
        pairs = np.zeros(3, complex), np.eye(16, 3, dtype=complex)
        with mock.patch.object(sc_eigen, "eigs", return_value=pairs):
            _, _, info = sc_eigen._solve_leading(
                lambda: (aslinearoperator(M), 16), 16, "arnoldi", num_eigenvalues=3)
        self.assertEqual(info["selection"], "LM")
        self.assertFalse(info.get("null_operator", False))

    def test_nonzero_sample_needs_no_null_probes(self):
        from scipy.sparse.linalg import aslinearoperator
        M = np.diag(np.linspace(0.1, 0.6, 16)).astype(complex)
        with mock.patch.object(sc_eigen, "_operator_is_null") as probe:
            value, _, _ = sc_eigen._solve_leading(
                lambda: (aslinearoperator(M), 16), 16, "arnoldi", num_eigenvalues=3)
        self.assertAlmostEqual(value.real, 0.6)
        probe.assert_not_called()

    def test_smallest_nonzero_entry_is_not_null(self):
        """One smallest-subnormal entry, whose unscaled random images
        underflow to zero, is a nonzero operator at any dimension."""
        from scipy.sparse.linalg import aslinearoperator
        n = 80
        M = np.zeros((n, n), complex)
        M[6, 6] = 5e-324
        A = aslinearoperator(M)
        with mock.patch.object(sc_eigen, "_NULL_PROBE_SCALES", (1.,)):
            self.assertTrue(sc_eigen._operator_is_exactly_zero(A, n))
        self.assertFalse(sc_eigen._operator_is_exactly_zero(A, n))
        for limit in (1, sc_eigen._DENSE_FALLBACK_MAX):
            for method, kw in (("arnoldi", {"spectral_shift": 1.}),
                               ("shift-invert-gmres", {"sigma_shift": 0.1})):
                with self.subTest(limit=limit, method=method), \
                        mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", limit):
                    _, _, info = sc_eigen._solve_leading(
                        lambda: (A, n), n, method, num_eigenvalues=3, **kw)
                    self.assertNotEqual(info["selection"], "null-operator")
                    self.assertFalse(info.get("null_operator", False))

    def test_null_space_containing_the_random_vectors(self):
        """Up to the dense limit every column is checked."""
        from scipy.sparse.linalg import aslinearoperator
        M = np.zeros((12, 12), complex)
        M[3, 3] = 0.5
        with mock.patch.object(sc_eigen, "_operator_is_exactly_zero",
                               return_value=True):
            value, _, info = sc_eigen._solve_leading(
                lambda: (aslinearoperator(M), 12), 12, "arnoldi",
                num_eigenvalues=3, spectral_shift=1.)
        self.assertAlmostEqual(value.real, 0.5)
        self.assertEqual(info["selection"], "LR")

    def test_overflow_in_the_scaled_check_is_still_zero(self):
        from scipy.sparse.linalg import LinearOperator
        big = LinearOperator(
            (8, 8), matvec=lambda v: (np.asarray(v).ravel() * 1e200) * 0.,
            dtype=complex)
        self.assertTrue(sc_eigen._operator_is_exactly_zero(big, 8))

    def test_overflow_does_not_hide_an_underflow(self):
        """The largest scale overflows in every row; a smaller one shows the
        entry whose unscaled image underflows."""
        from scipy.sparse.linalg import LinearOperator
        n = 80

        def operator(factor, last=5e-324):
            def matvec(v):
                v = np.asarray(v).ravel()
                with np.errstate(all="ignore"):
                    out = (v * factor) * 0.
                out[6] += last * v[6]
                return out
            return LinearOperator((n, n), matvec=matvec, dtype=complex)
        with mock.patch.object(sc_eigen, "_NULL_PROBE_SCALES", (1.,)):
            self.assertTrue(sc_eigen._operator_is_exactly_zero(
                operator(1e200), n))
        self.assertIs(sc_eigen._operator_is_exactly_zero(
            operator(1e200), n), False)
        # at 1e300 every scale overflows: only the columns can decide
        self.assertIsNone(sc_eigen._operator_is_exactly_zero(
            operator(1e300), n))
        self.assertFalse(sc_eigen._operator_is_null(operator(1e300), n))
        zero = operator(1e300, last=0.)
        self.assertTrue(sc_eigen._operator_is_null(zero, n))
        with mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", n - 1):
            self.assertFalse(sc_eigen._operator_is_null(zero, n))

    def test_dense_fallback_labels_the_zero_operator(self):
        """An ARPACK error other than -9: the dense matrix shows the zero."""
        n = 30
        for method in ("arnoldi", "shift-invert-gmres"):
            with self.subTest(method=method), _forced_arpack_error(-9999):
                value, _, info = sc_eigen._solve_leading(
                    lambda: (_zero_op(n), n), n, method, num_eigenvalues=3)
            self.assertEqual(value, 0.)
            self.assertEqual(info["selection"], "null-operator")
            self.assertTrue(info["null_operator"])
            for key in ("lm_solve_failed", "shift_invert_failed",
                        "lr_retry_failed"):
                self.assertNotIn(key, info)

    def test_dense_branches_label_the_zero_operator(self):
        """The full-matrix branches use the label of every other dimension."""
        from scipy.sparse.linalg import aslinearoperator
        from hwave.solver.eliashberg import so_solve
        for n in (1, 2, 3):
            for scale, label in ((0., "null-operator"), (1., "dense-LR")):
                M = scale * np.eye(n, dtype=complex)
                A = aslinearoperator(M)
                if n < 3 or not scale:
                    with self.subTest(n=n, scale=scale):
                        value, _, info = sc_eigen._solve_leading(
                            lambda: (A, n), n, "arnoldi", num_eigenvalues=2)
                        self.assertEqual(value, scale)
                        self.assertEqual(info["selection"], label)
                        self.assertEqual(info.get("null_operator", False), not scale)
                basis = mock.Mock(dim=n)
                basis.reduce.return_value = A
                for shift in (None, 1.):
                    with self.subTest(so=True, n=n, scale=scale, shift=shift):
                        info = {}
                        so_solve._so_solve_eigenvalue(
                            A, basis, 2, "arnoldi", spectral_shift=shift,
                            map_back=False, info_out=info)
                        self.assertEqual(info["selection"], label)

    def test_seed_cannot_track_a_null_placeholder(self):
        """At k=10 a random placeholder can have majority singlet weight."""
        from hwave.solver.eliashberg import dynamic as ed
        shape = (1, 1, 4, 1, 1, 4)
        seed = np.ones(16, complex) / 4
        for shift in (None, 0., 0.25):
            with self.subTest(shift=shift), _forced_arpack_error(-9):
                info = {}
                out = ed.run_leading_eigenproblem(
                    lambda x: np.zeros_like(np.asarray(x).ravel()), shape,
                    {"solver_mode": "eigenvalue", "num_eigenvalues": 10,
                     "eigenvalue_method": "shift-invert-gmres", "sigma_shift": shift},
                    "singlet", phi0=seed.reshape(shape), seed_vec=seed,
                    use_ir=False, axF=None, nmat=4, info_out=info)
                self.assertTrue(np.isnan(out[0]))
                self.assertFalse(info["eigen_converged"])
                self.assertFalse(info["seed_tracked_branch"])
                self.assertFalse(out[3].any())
                self.assertEqual(out[7:], ("none", "not-converged"))

    def test_explicit_shift_checks_original_operator(self):
        for method, kw in (("arnoldi", {"spectral_shift": 1.}),
                           ("shift-invert-bicgstab", {"sigma_shift": 0.1}),
                           ("shift-invert-gmres", {"sigma_shift": 0.})):
            with self.subTest(method=method), mock.patch.object(sc_eigen, "eigs") as calls:
                _, _, info = sc_eigen._solve_leading(
                    lambda: (_zero_op(16), 16), 16, method, **kw)
                calls.assert_not_called()
                self.assertEqual(info["selection"], "null-operator")
        with self.assertRaisesRegex(ValueError, "Unknown linear solver"):
            sc_eigen._solve_leading(
                lambda: (_zero_op(16), 16), 16, "shift-invert-typo", sigma_shift=0.)

    def test_nonzero_operators_keep_the_failed_solve_contract(self):
        """-9 on a NONZERO operator that annihilates the deterministic ARPACK
        start vector, and on a tiny 1e-300 * I, is a failed solve: dense up
        to the limit, NaN "not-converged" above it."""
        from scipy.sparse.linalg import LinearOperator, aslinearoperator
        n = 30
        D = np.diag(np.linspace(-1.0, 2.0, n)).astype(complex)
        s = np.asarray(sc_eigen._arpack_start(aslinearoperator(D))).ravel()
        M = D - np.outer(D @ s, s.conj()) / np.vdot(s, s)
        self.assertLess(np.linalg.norm(M @ s), 1e-12 * np.linalg.norm(M))
        lead_M = float(np.max(np.linalg.eigvals(M).real))
        cases = (("start-annihilating", M, lead_M),
                 ("tiny", 1.0e-300 * np.eye(n, dtype=complex), 1.0e-300))
        for name, mat, lead in cases:
            for dense_max in (sc_eigen._DENSE_FALLBACK_MAX, 1):
                with self.subTest(name=name, dense_max=dense_max), \
                        _forced_arpack_error(-9), \
                        mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX",
                                          dense_max):
                    A = LinearOperator((n, n), matvec=lambda v, m=mat: m @ v,
                                       dtype=complex)
                    lam, vec, info = sc_eigen._solve_leading(
                        lambda: (A, n), n, "arnoldi", num_eigenvalues=4)
                    self.assertTrue(np.all(np.isfinite(vec)))
                    if dense_max > 1:
                        self.assertEqual(info["selection"], "dense-LR")
                        self.assertAlmostEqual(float(np.real(lam)), lead,
                                               delta=1e-12)
                    else:
                        self.assertTrue(np.isnan(lam))
                        self.assertEqual(info["selection"], "not-converged")

    def test_unseeded_shift_invert_uses_the_projected_zero_kernel(self):
        """The zero operator conserves the channel. The projected solve
        can certify its zero eigenvalue even if ARPACK raises -9."""
        shape = (1, 1, 4, 1, 1, 4)
        for forced in (False, True):
            with self.subTest(forced=forced), \
                    (_forced_arpack_error(-9) if forced
                     else contextlib.nullcontext()):
                out, info = _run_dynamic(
                    lambda x: np.zeros_like(np.asarray(x).ravel()), shape,
                    eigenvalue_method="shift-invert-gmres")
                self.assertEqual(out[0], 0.0)
                self.assertIs(info["eigen_converged"], True)
                self.assertEqual(out[7], "channel")
                self.assertEqual(out[8], "LR_projected")

    def test_empty_channel_is_not_projected(self):
        """A one-orbital triplet at a single k-point has no states: the zero
        kernel gives no leading eigenvalue for it."""
        from hwave.solver.eliashberg import dynamic as ed
        from tests.approx_util import _caplog
        shape = (1, 1, 1, 1, 1, 6)
        for method in ("arnoldi", "shift-invert-gmres"):
            with self.subTest(method=method), _caplog("WARNING") as records:
                info = {}
                out = ed.run_leading_eigenproblem(
                    lambda x: np.zeros_like(np.asarray(x).ravel()), shape,
                    {"solver_mode": "eigenvalue", "num_eigenvalues": 3,
                     "eigenvalue_method": method},
                    "triplet", phi0=np.ones(shape, complex), seed_vec=None,
                    use_ir=False, axF=None, nmat=6, info_out=info)
                self.assertTrue(np.isnan(out[0]))
                self.assertIs(info["eigen_converged"], False)
                self.assertEqual(out[8], "not-converged")
                text = "\n".join(r.message for r in records)
                self.assertIn("none of them belongs to the 'triplet' channel",
                              text)
                self.assertNotIn("Increase num_eigenvalues", text)

    def test_seeded_arnoldi_run_reports_what_the_unseeded_one_does(self):
        """Issue #392: on the arnoldi path the seed is only the start vector,
        so a seeded run on a zero kernel reports exactly the unseeded result
        (the projected channel solve: 0, converged, "LR_projected")."""
        from hwave.solver.eliashberg import dynamic as ed
        shape = (1, 1, 4, 1, 1, 4)
        phi0 = ed._project_seed_dynamic(np.ones(shape, complex), "singlet")
        seed = phi0.ravel() / np.linalg.norm(phi0)
        for forced in (False, True):
            with self.subTest(forced=forced), \
                    mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1), \
                    (_forced_arpack_error(-9) if forced
                     else contextlib.nullcontext()):
                res = []
                for s in (None, seed):
                    info = {}
                    out = ed.run_leading_eigenproblem(
                        lambda x: np.zeros_like(np.asarray(x).ravel()), shape,
                        {"solver_mode": "eigenvalue", "num_eigenvalues": 2},
                        "singlet", phi0=phi0, seed_vec=s, use_ir=False,
                        axF=None, nmat=shape[-1], info_out=info)
                    res.append((out[0], info["eigen_converged"], out[7],
                                out[8]))
                self.assertEqual(res[0], res[1])
                self.assertEqual(res[1], (0.0, True, "channel",
                                          "LR_projected"))

    def test_seeded_shift_invert_run_on_a_zero_kernel_is_the_failed_case(self):
        """A seeded shift-invert (continuation) run on a zero kernel: the
        full-space vectors are arbitrary placeholders that cannot track the
        seed's branch, so it reports NaN with eigen_converged = false,
        labelled "not-converged", never an uncertified 0 recorded as
        converged."""
        from hwave.solver.eliashberg import dynamic as ed
        from tests.approx_util import _caplog
        shape = (1, 1, 4, 1, 1, 4)
        phi0 = ed._project_seed_dynamic(np.ones(shape, complex), "singlet")
        seed = phi0.ravel() / np.linalg.norm(phi0)
        for forced in (False, True):
            with self.subTest(forced=forced), \
                    mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1), \
                    (_forced_arpack_error(-9) if forced
                     else contextlib.nullcontext()), _caplog("WARNING") as records:
                info = {}
                out = ed.run_leading_eigenproblem(
                    lambda x: np.zeros_like(np.asarray(x).ravel()), shape,
                    {"solver_mode": "eigenvalue", "num_eigenvalues": 2,
                     "eigenvalue_method": "shift-invert-gmres"},
                    "singlet", phi0=phi0, seed_vec=seed, use_ir=False,
                    axF=None, nmat=shape[-1], info_out=info)
                self.assertTrue(np.isnan(out[0]))
                self.assertIs(info["eigen_converged"], False)
                self.assertEqual(out[7], "none")
                self.assertEqual(out[8], "not-converged")
                text = "\n".join(r.message for r in records)
                self.assertIn("the seed eigenvector has no branch to track",
                              text)
                self.assertNotIn("Increase num_eigenvalues", text)

    def test_nan_operator_is_a_failed_solve(self):
        """An operator that returns NaN has no eigendecomposition: the NaN
        sentinel "not-converged" with finite vectors, below the dense limit
        (where the dense fallback cannot diagonalize it either) and above
        it, and on the tiny dense path. ARPACK's answer for such an operator
        (non-finite eigenvalues and vectors) is supplied by a stand-in, so
        LAPACK is never handed NaN and prints nothing."""
        from scipy.sparse.linalg import LinearOperator

        def nan_eigs(A, k=6, **kw):
            calls.append(1)
            return (np.full(k, np.nan + 0j),
                    np.full((A.shape[0], k), np.nan + 0j))
        calls = []
        stand_in = mock.patch.object(sc_eigen, "eigs", nan_eigs)
        stand_in.start()
        self.addCleanup(stand_in.stop)
        for n in (2, 30):
            op = LinearOperator((n, n), matvec=lambda v: np.full(
                np.asarray(v).ravel().shape, np.nan + 0j), dtype=complex)
            for dense_max in (sc_eigen._DENSE_FALLBACK_MAX, 1):
                for shift in (None, "auto"):
                    kw = {} if shift is None else {"spectral_shift": shift}
                    with self.subTest(n=n, dense_max=dense_max, shift=shift), \
                            mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX",
                                              dense_max):
                        lam, vec, info = sc_eigen._solve_leading(
                            lambda: (op, n), n, "arnoldi", num_eigenvalues=4,
                            **kw)
                        self.assertTrue(np.isnan(lam))
                        self.assertEqual(info["selection"], "not-converged")
                        self.assertTrue(np.all(np.isfinite(vec)))
                        self.assertGreater(np.linalg.norm(vec), 0.0)
        # one ARPACK pass per n = 30 solve (the which='LM' solve or the auto
        # shift's probe), none for the placeholders, none on the tiny path
        self.assertEqual(len(calls), 4)

    def test_other_error_on_a_zero_operator_is_a_failed_solve(self):
        n = 30
        with _forced_arpack_error(-3), \
                mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
            lam, vec, info = sc_eigen._solve_leading(
                lambda: (_zero_op(n), n), n, "arnoldi", num_eigenvalues=4)
        self.assertTrue(np.isnan(lam))
        self.assertEqual(info["selection"], "not-converged")

    def test_projected_dynamic_above_the_dense_limit(self):
        """Unforced, at a reduced dimension above _DENSE_FALLBACK_MAX."""
        from hwave.solver.eliashberg import dynamic as ed
        shape = (1, 1, 16, 16, 1, 32)
        _f, _r, dim = ed._channel_sector_basis(shape, "singlet")
        self.assertGreater(dim, sc_eigen._DENSE_FALLBACK_MAX)
        out, info = _run_dynamic(
            lambda x: np.zeros_like(np.asarray(x).ravel()), shape)
        self.assertEqual(out[0], 0.0)
        self.assertIs(info["eigen_converged"], True)
        self.assertEqual(out[8], "LR_projected")
        _in_channel_sector(self, out[1], shape)

    def test_static_unprojected_and_sector_above_the_dense_limit(self):
        shape = (1, 1, 64, 64, 1)
        n = int(np.prod(shape))
        op = (_zero_op(n), n)
        vals, gaps = sc_eigen._solve_eigenvalue(None, None, 1, 64, 64, 1,
                                          num_eigenvalues=4, operator=op)
        self.assertTrue(np.all(np.asarray(vals) == 0.0))
        self.assertTrue(np.all(np.isfinite(gaps)))
        _f, _r, dim = sc_eigen._parity_sector_basis(shape, "singlet")
        self.assertGreater(dim, sc_eigen._DENSE_FALLBACK_MAX)
        _v, _g, lead, lead_gap, found, _note, _sv = sc_eigen._channel_eigenpairs(
            vals, gaps, op, shape, "singlet", 4)
        self.assertTrue(found)
        self.assertEqual(lead, 0.0)
        self.assertTrue(np.all(np.isfinite(lead_gap)))
        self.assertTrue(sc_eigen._is_gap_parity(lead_gap, "singlet"))

    def test_spin_orbital_above_the_dense_limit(self):
        shape = (2, 2, 32, 32, 1)
        basis = sc_eigen._SOAntisymmetricBasis(shape)
        self.assertGreater(basis.dim, sc_eigen._DENSE_FALLBACK_MAX)
        n = int(np.prod(shape))
        for forced in (False, True):
            with self.subTest(forced=forced), \
                    (_forced_arpack_error(-9) if forced
                     else contextlib.nullcontext()):
                info = {}
                vals, gaps = sc_so._so_solve_eigenvalue(
                    _zero_op(n), basis, 4, "arnoldi", info_out=info)
                self.assertTrue(np.all(np.asarray(vals) == 0.0))
                self.assertEqual(info["selection"], "null-operator")
                for g in gaps:
                    self.assertTrue(np.all(np.isfinite(g)))
                    self.assertGreater(np.linalg.norm(g), 0.0)


class TestFirstArnoldiSolveFailure(unittest.TestCase):
    """The unshifted which='LM' solve itself can fail to converge. Above the
    dense-fallback size the run reports NaN with eigen_converged = false and
    eigenvalue_selection "not-converged" instead of raising; on the static
    non-spin-orbital path with a parity-commuting kernel the leader still
    comes from the parity-sector solve."""

    def test_static_sector_leader_survives(self):
        t = TestChannelLeaderFromTheSectorSolve()
        t.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, t.tmp, ignore_errors=True)
        M = t._kernel([-10.0, 5.0], [100.0])
        p1, p2, state = _failing_first_lm()
        with p1, p2:
            lam, text = t._run(M, solver_mode="eigenvalue", num_eigenvalues=2)
        self.assertGreaterEqual(state["lm"], 2)
        self.assertAlmostEqual(lam, 5.0, delta=1e-9)
        self.assertIn("# eigen_converged = true", text)
        rows = [l.split() for l in text.splitlines()
                if l.strip() and not l.startswith("#") and len(l.split()) == 5]
        # the failed global listing contributes no rows; the leader remains
        self.assertEqual(len(rows), 1)
        self.assertAlmostEqual(float(rows[0][1]), 5.0, delta=1e-9)

    def test_static_non_commuting_gives_nan(self):
        t = TestChannelLeaderFromTheSectorSolve()
        t.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, t.tmp, ignore_errors=True)
        M = t._kernel([0.9, 0.2], [0.5], leak=0.05)
        p1, p2, _state = _failing_first_lm()
        with p1, p2:
            lam, text = t._run(M, solver_mode="eigenvalue", num_eigenvalues=4)
        self.assertTrue(np.isnan(lam))
        self.assertIn("# eigen_converged = false", text)

    def test_dynamic_unprojected(self):
        from tests.test_eliashberg_dynamic_refactor import _run as run_dyn
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        p1, p2, _state = _failing_first_lm()
        with p1, p2:
            run_dyn(tmp, "eigenvalue", None, fixture="random")
        txt = open(os.path.join(tmp, "eigenvalue.dat")).read()
        self.assertIn("eigen_converged=false", txt.replace(" ", ""))
        z = np.load(os.path.join(tmp, "gap_dynamic.npz"))
        self.assertEqual(str(z["eigenvalue_selection"]), "not-converged")
        self.assertIs(bool(z["eigen_converged"]), False)
        self.assertTrue(np.isnan(float(z["eigenvalue"])))

    def test_static_spin_orbital(self):
        from tests.test_sc_spin_orbital import _write_model, _input, _quiet
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        files = _write_model(d, so=True)
        inp = _input(d, files, True,
                     {"chi0q_mode": "calc", "solver_mode": "eigenvalue",
                      "num_eigenvalues": 4}, out="lmfail")
        p1, p2, _state = _failing_first_lm()
        with _quiet(), p1, p2:
            lam = sc.calc_eliashberg(inp)
        self.assertTrue(np.isnan(lam))
        out = inp["file"]["output"]["path_to_output"]
        txt = open(os.path.join(out, "eigenvalue.dat")).read()
        self.assertIn("# eigen_converged = false", txt)


def _no_channel_kernel(shape=(1, 1, 4, 1, 1, 4)):
    """Singlet (combined +) leader +1 under opposite-sector modes {5, 4, 3};
    every eigenvector a generic even/odd-frequency mixture, so no eigenpair
    of the which='LM' set has the channel's (or the combined) parity."""
    from hwave.solver.eliashberg import dynamic as ed
    n = int(np.prod(shape))
    I = np.eye(n, dtype=complex)

    def basis(sign):
        P = np.column_stack([ed._project_combined_parity_dynamic(
            I[:, j].reshape(shape), sign).ravel() for j in range(n)])
        U, s, _ = np.linalg.svd(P)
        return U[:, :int((s > 1e-8).sum())]
    Bp, Bm = basis("singlet"), basis("triplet")
    rng = np.random.default_rng(1)
    Qp = Bp @ np.linalg.qr(rng.standard_normal((Bp.shape[1],) * 2))[0]
    Qm = Bm @ np.linalg.qr(rng.standard_normal((Bm.shape[1],) * 2))[0]
    lp = np.r_[1.0, np.full(Qp.shape[1] - 1, -0.5)]
    lm = np.r_[5.0, 4.0, 3.0, np.full(Qm.shape[1] - 3, -0.5)]
    return Qp @ np.diag(lp) @ Qp.conj().T + Qm @ np.diag(lm) @ Qm.conj().T


class TestDynamicNoChannelEigenpair(unittest.TestCase):
    """Dynamic eigenvalue solve whose computed set holds no eigenpair of the
    channel or combined parity (sector_selection "none"): every run, seeded
    or not, arnoldi or shift-invert, reports NaN with eigen_converged =
    false, not an opposite-channel or uncertified value (issue #392)."""

    def _run(self, seed_vec=None, **eli):
        from hwave.solver.eliashberg import dynamic as ed
        from tests.test_eliashberg_dynamic import _capture_dynamic_warnings
        shape = (1, 1, 4, 1, 1, 4)
        M = _no_channel_kernel(shape)
        info = {}
        phi0 = ed._project_seed_dynamic(
            np.random.default_rng(1).standard_normal(shape) + 0j, "singlet")
        with _capture_dynamic_warnings() as recs:
            out = ed.run_leading_eigenproblem(
                lambda x: M @ np.asarray(x).ravel(), shape,
                dict({"solver_mode": "eigenvalue", "num_eigenvalues": 2},
                     **eli), "singlet", phi0=phi0, seed_vec=seed_vec,
                use_ir=False, axF=None, nmat=4, info_out=info)
        return out, info, " ".join(r.getMessage() for r in recs), M

    def test_unseeded_reports_nan(self):
        for eli in ({}, {"spectral_shift": "auto"}):
            with self.subTest(**eli):
                out, info, msg, _M = self._run(**eli)
                self.assertEqual(out[7], "none")
                self.assertTrue(np.isnan(out[0]))
                self.assertIs(info["eigen_converged"], False)
                self.assertIn("no computed eigenpair", msg)

    def test_seeded_arnoldi_reports_nan_like_unseeded(self):
        _out, _info, _msg, M = self._run()
        ev, vec = np.linalg.eig(M)
        seed = vec[:, int(np.argmax(ev.real))]
        for eli in ({}, {"spectral_shift": "auto"}):
            with self.subTest(**eli):
                out, info, msg, _M = self._run(seed_vec=seed, **eli)
                self.assertEqual(out[7], "none")
                self.assertTrue(np.isnan(out[0]))
                self.assertIs(info["eigen_converged"], False)
                self.assertIn("no computed eigenpair", msg)
                self.assertNotIn("seeded continuation", msg)

    def test_seeded_shift_invert_reports_nan_too(self):
        # issue #392 review: a seeded shift-invert run without a channel match
        # reports NaN with eigen_converged = false, like every other path --
        # an uncertified value is never recorded as converged
        _out, _info, _msg, M = self._run()
        ev, vec = np.linalg.eig(M)
        seed = vec[:, int(np.argmax(ev.real))]
        out, info, msg, _M = self._run(
            seed_vec=seed, eigenvalue_method="shift-invert-gmres")
        self.assertEqual(out[7], "none")
        self.assertTrue(np.isnan(out[0]))
        self.assertIs(info["eigen_converged"], False)
        self.assertIn("no computed eigenpair", msg)
        self.assertEqual(out[8], "not-converged")

    def test_every_no_match_run_is_labelled_not_converged(self):
        # the NaN of a run without a channel eigenpair always travels with
        # eigenvalue_selection "not-converged", never the solve's own label
        _out, _info, _msg, M = self._run()
        ev, vec = np.linalg.eig(M)
        seed = vec[:, int(np.argmax(ev.real))]
        for kw in ({}, {"spectral_shift": "auto"}, {"seed_vec": seed},
                   {"eigenvalue_method": "shift-invert-gmres"},
                   {"seed_vec": seed,
                    "eigenvalue_method": "shift-invert-gmres"}):
            with self.subTest(**{k: (v if k != "seed_vec" else "seed")
                                 for k, v in kw.items()}):
                out, info, _msg2, _M = self._run(**kw)
                self.assertEqual(out[7], "none")
                self.assertTrue(np.isnan(out[0]))
                self.assertIs(info["eigen_converged"], False)
                self.assertEqual(out[8], "not-converged")


class TestArpackErrorsInTheSharedDriver(unittest.TestCase):
    """Every ARPACK error of the unshifted which='LM' solve and of the
    shift-invert preliminary (not only non-convergence) follows the failed-
    solve contract: dense fallback up to _DENSE_FALLBACK_MAX, else NaN with
    "not-converged"; non-finite ARPACK eigenvalues count as a failure."""

    N = 30

    def _zero(self):
        from scipy.sparse.linalg import LinearOperator
        n = self.N
        return (lambda: (LinearOperator((n, n), matvec=lambda v: 0 * v,
                                        dtype=complex), n)), n

    CASES = (("arnoldi", None), ("arnoldi", "auto"),
             ("shift-invert-gmres", None))

    def test_zero_operator(self):
        """A zero operator never raises. (ARPACK's own reaction is version
        dependent: error -9 "starting vector is zero" in recent scipy, a
        round-off or non-finite which='LM' set in older ones.) Below the
        dense limit the value is 0; above it, 0 or NaN "not-converged"."""
        mk, n = self._zero()
        for method, shift in self.CASES:
            kw = {} if shift is None else {"spectral_shift": shift}
            for dense_max in (sc_eigen._DENSE_FALLBACK_MAX, 1):
                with self.subTest(method=method, shift=shift,
                                  dense_max=dense_max), \
                        mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX",
                                          dense_max):
                    lam, vec, info = sc_eigen._solve_leading(
                        mk, n, method, num_eigenvalues=4, **kw)
                    self.assertTrue(np.all(np.isfinite(vec)))
                    if np.isnan(lam):
                        self.assertEqual(dense_max, 1)
                        self.assertEqual(info["selection"], "not-converged")
                    else:
                        self.assertLess(abs(lam), 1e-12)

    def test_arpack_error_minus_9(self):
        """ARPACK error -9 on every which='LM' call (the first solve, the
        auto shift's probe, the shift-invert preliminary) of a NONZERO
        operator: dense-LR below the limit, NaN "not-converged" above it.
        (On an exactly zero operator -9 means "zero operator", see
        TestExactlyZeroOperator.)"""
        import scipy.sparse.linalg as spl
        from scipy.sparse.linalg import aslinearoperator
        n = self.N
        M = np.diag(np.linspace(-1.0, 0.5, n)).astype(complex)

        def mk():
            return aslinearoperator(M), n
        real_eigs = sc_eigen.eigs

        def eigs(A, k=6, which="LM", **kw):
            if which == "LM":
                raise spl.ArpackError(-9)
            return real_eigs(A, k=k, which=which, **kw)
        for method, shift in self.CASES:
            kw = {} if shift is None else {"spectral_shift": shift}
            with self.subTest(method=method, shift=shift, side="dense"), \
                    mock.patch.object(sc_eigen, "eigs", eigs):
                lam, _v, info = sc_eigen._solve_leading(mk, n, method,
                                                  num_eigenvalues=4, **kw)
                self.assertAlmostEqual(float(np.real(lam)), 0.5, delta=1e-12)
                self.assertEqual(info["selection"], "dense-LR")
            with self.subTest(method=method, shift=shift, side="above"), \
                    mock.patch.object(sc_eigen, "eigs", eigs), \
                    mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
                lam, vec, info = sc_eigen._solve_leading(mk, n, method,
                                                   num_eigenvalues=4, **kw)
                self.assertTrue(np.isnan(lam))
                self.assertEqual(info["selection"], "not-converged")
                self.assertTrue(np.all(np.isfinite(vec)))

    def test_non_finite_shift_invert_and_lr_results(self):
        """A shift-invert or largest-real-part solve that returns non-finite
        eigenvalues is a failed solve, not a "shift-invert"/"LR" result."""
        from scipy.sparse.linalg import aslinearoperator
        n = self.N
        M = np.diag(np.linspace(-1.0, 1.0, n)).astype(complex)

        def mk():
            return aslinearoperator(M), n
        real_si = sc_eigen._eigs_shift_invert
        real_eigs = sc_eigen.eigs

        def si(*a, **k):
            vals, vecs = real_si(*a, **k)
            return np.full_like(vals, np.nan), vecs

        def eigs(A, k=6, which="LM", **kw):
            vals, vecs = real_eigs(A, k=k, which=which, **kw)
            if which == "LR":
                vals = np.full_like(vals, np.inf)
            return vals, vecs
        for method, kw, patch in (
                ("shift-invert-gmres", {}, mock.patch.object(
                    sc_eigen, "_eigs_shift_invert", si)),
                ("arnoldi", {"spectral_shift": "auto"}, mock.patch.object(
                    sc_eigen, "eigs", eigs))):
            with self.subTest(method=method, side="dense"), patch:
                lam, _v, info = sc_eigen._solve_leading(mk, n, method,
                                                  num_eigenvalues=4, **kw)
                self.assertAlmostEqual(lam, 1.0, delta=1e-12)
                self.assertEqual(info["selection"], "dense-LR")
            with self.subTest(method=method, side="above"), patch, \
                    mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
                lam, vec, info = sc_eigen._solve_leading(mk, n, method,
                                                   num_eigenvalues=4, **kw)
                self.assertTrue(np.isnan(lam))
                self.assertEqual(info["selection"], "not-converged")
                self.assertTrue(np.all(np.isfinite(vec)))

    def test_non_finite_eigenvalues(self):
        from scipy.sparse.linalg import aslinearoperator
        n = self.N
        M = np.diag(np.linspace(-1.0, 1.0, n)).astype(complex)

        def mk():
            return aslinearoperator(M), n
        real_eigs = sc_eigen.eigs
        for method in ("arnoldi", "shift-invert-gmres"):
            for bad in (np.nan, np.inf):
                def eigs(A, k=6, which="LM", **kw):
                    if which == "LM":
                        vals, vecs = real_eigs(A, k=k, which=which, **kw)
                        return np.full_like(vals, bad), vecs
                    return real_eigs(A, k=k, which=which, **kw)
                with self.subTest(method=method, bad=bad), \
                        mock.patch.object(sc_eigen, "eigs", eigs), \
                        mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
                    lam, vec, info = sc_eigen._solve_leading(mk, n, method,
                                                       num_eigenvalues=4)
                    self.assertTrue(np.isnan(lam))
                    self.assertEqual(info["selection"], "not-converged")
                    self.assertTrue(np.all(np.isfinite(vec)))


class TestRound15Contracts(unittest.TestCase):
    """The auto shift's radius probe returning non-finite eigenvalues is a
    failed solve."""

    def test_auto_shift_probe_non_finite(self):
        from scipy.sparse.linalg import aslinearoperator
        n = 30
        M = np.diag(np.linspace(-1.0, 1.0, n)).astype(complex)

        def mk():
            return aslinearoperator(M), n
        real_eigs = sc_eigen.eigs
        for bad in (np.nan, np.inf):
            def eigs(A, k=6, which="LM", **kw):
                vals, vecs = real_eigs(A, k=k, which=which, **kw)
                if which == "LM":
                    vals = np.full_like(vals, bad)
                return vals, vecs
            with self.subTest(bad=bad, side="dense"), \
                    mock.patch.object(sc_eigen, "eigs", eigs):
                lam, _v, info = sc_eigen._solve_leading(
                    mk, n, "arnoldi", num_eigenvalues=4,
                    spectral_shift="auto")
                self.assertAlmostEqual(lam, 1.0, delta=1e-12)
                self.assertEqual(info["selection"], "dense-LR")
            with self.subTest(bad=bad, side="above"), \
                    mock.patch.object(sc_eigen, "eigs", eigs), \
                    mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
                lam, vec, info = sc_eigen._solve_leading(
                    mk, n, "arnoldi", num_eigenvalues=4,
                    spectral_shift="auto")
                self.assertTrue(np.isnan(lam))
                self.assertEqual(info["selection"], "not-converged")
                self.assertTrue(np.all(np.isfinite(vec)))


if __name__ == "__main__":
    unittest.main()
