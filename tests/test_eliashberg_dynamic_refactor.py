"""Golden files for the eigen-driver refactor: the on-site dynamic solver's
outputs must not change (spec 5.3), stored under
tests/eliashberg_dynamic_golden/.

The ``iteration`` fixtures keep the iterate (gap) recorded from the
pre-refactor code; their eigenvalue members were re-recorded once when a
non-converged power iteration stopped reporting its iterate norm (now NaN with
``eigen_converged = false``; neither fixture converges in 50 steps); they run
on a random susceptibility archive that conserves no parity.

The ``eigenvalue`` and ``both`` no-shift fixtures run on a channel-conserving
archive (``_write_symmetric_flex_fixture``): the eigenvalue solver works on the
channel's even-frequency sector (``sector_selection = "channel"``,
``eigenvalue_selection = "LR_projected"``) and reports the channel leader
0.585817239, which a dense diagonalization on that sector confirms
(``TestGoldenFixtures``). They were recorded on the random archive before, where
no computed eigenpair passes the channel match; such a run now reports NaN
(``TestGoldenFixtures.test_random_archive_reports_nan``).

This module is their regression baseline; the token comparison ignores only the
newer ``# ...`` header lines."""
import os
import pathlib
import shutil
import tempfile
import unittest

import numpy as np

from tests.test_eliashberg_dynamic import (_write_flex_fixture,
                                           _write_symmetric_flex_fixture)

_GOLDEN = os.path.join("tests", "eliashberg_dynamic_golden")
# "none": the unshifted power iteration (an absent spectral_shift now means
# "auto" for the iteration), so the iteration fixtures keep their iterate
_CASES = (("iteration", "none"), ("iteration", 0.5), ("eigenvalue", None), ("both", None))


def _tag(mode, shift):
    return "{}_{}".format(mode, "noshift" if shift in (None, "none") else "shift")


def _run(tmp, solver_mode, spectral_shift, fixture=None):
    """One golden case. ``fixture``: "random" (a synthetic susceptibility
    archive whose kernel conserves no parity; the iteration cases) or
    "symmetric" (a channel-conserving archive with a real channel leader;
    the eigenvalue cases); by default "random" for the iteration and
    "symmetric" otherwise."""
    import hwave.sc as sc
    if fixture is None:
        fixture = "random" if solver_mode == "iteration" else "symmetric"
    # scipy's eigs()/eigsh() seed their default ARPACK start vector from a
    # fresh numpy.random.Generator built from OS entropy on every call
    # (its "rng" kwarg, default None) -- legacy np.random.seed() has no
    # effect on it. Without pinning this, two runs of the same
    # "eigenvalue"/"both" case diverge at the last bit (verified
    # empirically) and the golden comparison below is never
    # self-consistent. Route any entropy-seeded default_rng() call through
    # a fixed seed for the duration of this run only; an explicit seed
    # (e.g. this module's own fixture RNG) passes through unchanged.
    _real_default_rng = np.random.default_rng

    def _pinned_default_rng(seed=None):
        return _real_default_rng(20260918 if seed is None else seed)

    np.random.default_rng = _pinned_default_rng
    try:
        if fixture == "symmetric":
            m = _write_symmetric_flex_fixture(pathlib.Path(tmp), nmat=8)
        else:
            m = _write_flex_fixture(pathlib.Path(tmp), nmat=8, norb=1, Nx=2,
                                    Ny=2, Nz=1)
        inp = {"mode": {"param": {"T": 0.5, "CellShape": [2, 2, 1], "SubShape": [1, 1, 1],
                                  "Nmat": 8, "filling": 0.5}},
               "file": {"input": {"interaction": {"path_to_input": "tests/rpa/input",
                                                  "Geometry": "geom.dat",
                                                  "Transfer": "transfer.dat",
                                                  "CoulombIntra": "coulombintra.dat"}},
                        "output": {"path_to_output": str(tmp)}},
               "eliashberg": {"chi0q_mode": "flex", "frequency": "dynamic",
                              "pairing_type": "singlet", "solver_mode": solver_mode,
                              "max_iter": 50, "num_eigenvalues": 4}}
        if spectral_shift is not None:
            inp["eliashberg"]["spectral_shift"] = spectral_shift
        sc.calc_eliashberg(inp)
    finally:
        np.random.default_rng = _real_default_rng


#: the eigenvalue.dat lines of the static RPA pole check (issue #397)
_POLE_HEADERS = ("# rpa_past_pole=", "# rpa_pole_indicator_", "# rpa_pole_q_")


def _npz_members(path):
    with np.load(path, allow_pickle=False) as d:
        return {k: np.asarray(d[k]) for k in d.files}


def _assert_text_close(case, got, want, tag, rtol=1e-9):
    """Compare two text outputs token by token: numeric tokens to a relative
    tolerance, every other token exactly. The golden files were recorded on
    one platform; another BLAS / FFT build differs in the last bits, which
    the ``%.8e`` formatting can flip in the last printed digit."""
    punct = "()[]{},;:"

    # the static RPA pole provenance (issue #397): the synthetic archive of
    # the eigenvalue cases is no RPA resummation, and the indicator
    # recovered from it is past the pole (asserted in the test below)
    _NEW_HEADERS = ("# gap_sector_weights", "# sector_selection",
                    "# eigenvalue_selection", "# eigen_converged",
                    "# eigenvalue listing:") + _POLE_HEADERS
    # the per-eigenvalue match column is now NAMED by the sector that matched;
    # the golden files carry the old unqualified label. Map the new labels back
    # so the label may differ but every ROW must still agree.
    _MATCH_LABELS = ("match(1=channel even-frequency sector)",
                     "match(1=combined-parity sector; "
                     "no even-frequency eigenpair)")

    def _strip(text):
        # these header lines are new in this version and are not part of the
        # recorded golden files; compare everything else verbatim
        out = []
        for ln in text.splitlines():
            if ln.startswith(_NEW_HEADERS):
                continue
            for label in _MATCH_LABELS:
                ln = ln.replace(label, "match(1=channel-parity)")
            # the gap.dat header token is new too (checked on the npz)
            ln = ln.replace("  eigen_converged=true", "").replace(
                "  eigen_converged=false", "")
            out.append(ln)
        return "\n".join(out)

    ga, gb = _strip(got).split(), _strip(want).split()
    case.assertEqual(len(ga), len(gb), "{}: token count".format(tag))
    for x, y in zip(ga, gb):
        # a number may be wrapped in punctuation ("(spectral_shift=0.038),"):
        # compare the wrapping exactly and the numeric core to the tolerance
        cx, cy = x.strip(punct), y.strip(punct)
        case.assertEqual(x.replace(cx, "", 1), y.replace(cy, "", 1), tag)
        if "=" in cx or "=" in cy:                  # "spectral_shift=0.5"
            kx, _, cx = cx.partition("=")
            ky, _, cy = cy.partition("=")
            case.assertEqual(kx, ky, tag)
        try:
            fx, fy = float(cx), float(cy)
        except ValueError:
            case.assertEqual(x, y, tag)
            continue
        if np.isnan(fx) or np.isnan(fy):            # "nan" / "NaN,": both
            case.assertTrue(np.isnan(fx) and np.isnan(fy),
                            "{}: {} != {}".format(tag, x, y))
            continue
        case.assertTrue(abs(fx - fy) <= rtol * max(1.0, abs(fy)),
                        "{}: {} != {}".format(tag, x, y))


def _assert_member_close(a, b, tag):
    """Bitwise for non-float members, ``allclose`` for float / complex ones
    (round-off of the platform's BLAS / FFT, not of the refactor)."""
    if a.dtype.kind in "fc":
        np.testing.assert_allclose(a, b, rtol=1e-10, atol=1e-13, err_msg=tag,
                                   equal_nan=True)
    else:
        np.testing.assert_array_equal(a, b, err_msg=tag)


class TestDynamicGolden(unittest.TestCase):
    def test_outputs_match_golden(self):
        if not os.path.isdir(_GOLDEN):
            self.skipTest("golden directory missing; record it with RECORD_GOLDEN=1")
        for mode, shift in _CASES:
            tag = _tag(mode, shift)
            tmp = tempfile.mkdtemp()
            try:
                _run(tmp, mode, shift)
                for fn in ("eigenvalue.dat", "gap.dat"):
                    with open(os.path.join(tmp, fn)) as fa, \
                            open(os.path.join(_GOLDEN, tag, fn)) as fb:
                        _assert_text_close(self, fa.read(), fb.read(),
                                           "{} {}".format(tag, fn))
                a = _npz_members(os.path.join(tmp, "gap_dynamic.npz"))
                b = _npz_members(os.path.join(_GOLDEN, tag, "gap_dynamic.npz"))
                # the current run may carry keys the golden predates (the
                # sector weights); every golden key must still be there and
                # unchanged
                self.assertTrue(set(b) <= set(a), tag)
                # the expected false positive of the pole check on the
                # synthetic (non-RPA) archive of the symmetric fixture
                with open(os.path.join(tmp, "eigenvalue.dat")) as fa:
                    past = "# rpa_past_pole=true\n" in fa.read()
                self.assertEqual(past, mode != "iteration", tag)
                self.assertEqual("rpa_past_pole" in a, mode != "iteration", tag)
                for k in b:
                    _assert_member_close(a[k], b[k], "{} {}".format(tag, k))
                # the new keys, and the singlet gap's purity in the
                # conventional (even k, even w) sector
                self.assertIn("gap_sector_weights", a, tag)
                self.assertIn("gap_sector_labels", a, tag)
                self.assertIn("sector_selection", a, tag)
                # Every case now records which selection criterion produced the
                # leading eigenvalue (issue #202).
                self.assertIn("eigenvalue_selection", a, tag)
                # neither iteration fixture converges in 50 steps on the
                # random archive: no eigenvalue (NaN), flagged; the ARPACK
                # cases (channel-conserving archive) converge
                self.assertIn("eigen_converged", a, tag)
                self.assertEqual(bool(a["eigen_converged"]), mode != "iteration", tag)
                self.assertEqual(bool(np.isnan(float(a["eigenvalue"]))),
                                 mode == "iteration", tag)
                # The random archive conserves neither parity, so the
                # iteration cases run unprojected and select by the power
                # loop ("none"). The channel-conserving archive of the
                # eigenvalue/both cases is solved on the channel's
                # even-frequency sector (a projected largest-real-part solve,
                # "LR_projected"), and its leader is a channel eigenvalue.
                iteration = mode == "iteration"
                self.assertEqual(str(a["sector_selection"]),
                                 "none" if iteration else "channel", tag)
                self.assertEqual(
                    str(a["eigenvalue_selection"]),
                    "iteration" if iteration else "LR_projected", tag)
                with open(os.path.join(tmp, "eigenvalue.dat")) as fh:
                    ev_text = fh.read()
                if iteration:
                    # a "none" selection keeps the historical match label
                    self.assertIn("# sector_selection=none", ev_text, tag)
                    self.assertNotIn("even-frequency sector", ev_text, tag)
                    self.assertNotIn("# eigenvalue listing:", ev_text, tag)
                else:
                    # the projected listing names its set: the sector's
                    # largest-magnitude eigenvalues (no spectral_shift, and
                    # the set contains the largest real part)
                    self.assertIn("# eigenvalue listing: the 4 "
                                  "largest-magnitude eigenvalues of the "
                                  "'singlet' channel sector", ev_text, tag)
                    self.assertIn("# sector_selection=channel", ev_text, tag)
                    self.assertIn("match(1=channel even-frequency sector)",
                                  ev_text, tag)
                labels = [str(x) for x in a["gap_sector_labels"]]
                self.assertEqual(labels, ["even_k_even_w", "odd_k_even_w",
                                          "even_k_odd_w", "odd_k_odd_w"], tag)
                w = np.asarray(a["gap_sector_weights"], dtype=float)
                self.assertAlmostEqual(float(w.sum()), 1.0, places=9, msg=tag)
                # a 2x2x1 grid has no odd-k function at all, so both odd-k
                # sectors are empty. The random archive of the iteration
                # cases does not commute with the frequency reversal, so its
                # iterate keeps a sizeable odd-frequency admixture -- exactly
                # what the diagnostic is there to make visible; the channel
                # leader of the eigenvalue cases is pure even-k even-w.
                self.assertEqual(float(w[1]), 0.0, tag)
                self.assertEqual(float(w[3]), 0.0, tag)
                if not iteration:
                    self.assertAlmostEqual(float(w[0]), 1.0, places=9, msg=tag)
                # the recorded weights describe the gap stored next to them
                from hwave.solver.eliashberg import dynamic as ed
                recomputed = ed.gap_sector_weights(a["gap"])
                for i, label in enumerate(labels):
                    self.assertAlmostEqual(float(w[i]), recomputed[label],
                                           places=10, msg=tag)
            finally:
                shutil.rmtree(tmp, ignore_errors=True)



class TestGoldenFixtures(unittest.TestCase):
    """The two archives behind the golden cases. The random one has no
    channel eigenpair, so its eigenvalue run reports no eigenvalue; the
    channel-conserving one reports its channel leader, which a dense
    diagonalization of the kernel on the channel sector confirms."""

    def test_random_archive_reports_nan(self):
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        _run(tmp, "eigenvalue", None, fixture="random")
        z = np.load(os.path.join(tmp, "gap_dynamic.npz"))
        self.assertTrue(np.isnan(float(z["eigenvalue"])))
        self.assertIs(bool(z["eigen_converged"]), False)
        self.assertEqual(str(z["sector_selection"]), "none")

    def test_symmetric_archive_leader_is_the_dense_channel_leader(self):
        from unittest import mock
        from hwave.solver.eliashberg import dynamic as ed
        cap = {}
        real = ed._solve_channel_projected

        def spy(matvec, vec_size, gap_shape, *a, **k):
            cap.update(matvec=matvec, n=vec_size, shape=gap_shape)
            return real(matvec, vec_size, gap_shape, *a, **k)
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        with mock.patch.object(ed, "_solve_channel_projected", spy):
            _run(tmp, "eigenvalue", None)
        n, shape = cap["n"], cap["shape"]
        I = np.eye(n, dtype=complex)
        M = np.column_stack([np.asarray(cap["matvec"](I[:, j])).ravel()
                             for j in range(n)])
        P = np.column_stack([ed._project_parity_dynamic(
            I[:, j].reshape(shape), "singlet").ravel() for j in range(n)])
        self.assertLess(np.linalg.norm(M @ P - P @ M), 1e-12 * np.linalg.norm(M))
        U, sv, _ = np.linalg.svd(P)
        B = U[:, :int((sv > 1e-8).sum())]
        ev = np.linalg.eigvals(B.conj().T @ M @ B)
        lead = float(ev[np.argmax(ev.real)].real)
        z = np.load(os.path.join(tmp, "gap_dynamic.npz"))
        self.assertAlmostEqual(float(z["eigenvalue"]), lead, delta=1e-10)
        self.assertGreater(lead, 0.0)

class TestEigenDriverUnits(unittest.TestCase):
    """Direct unit coverage for build_seed, run_leading_eigenproblem's
    parity_leakage_policy branches, and write_eigenvalue_file -- exercised
    only indirectly (and never for a leaky, non-commuting kernel) by the
    golden end-to-end runs above."""

    def setUp(self):
        from hwave.solver.eliashberg import dynamic as ed
        self.ed = ed
        self.gap_shape = (1, 1, 2, 2, 1, 4)
        vec_size = int(np.prod(self.gap_shape))
        # A fixed, non-symmetric complex matrix: generic enough that it does
        # NOT commute with the channel's combined (k, orbital, frequency)
        # parity, so the leakage probe inside run_leading_eigenproblem is
        # exercised on a genuinely leaky kernel (not the physical, roughly-
        # parity-preserving FLEX kernel the golden runs use).
        rng = np.random.default_rng(11)
        M = rng.standard_normal((vec_size, vec_size)) + 1j * rng.standard_normal((vec_size, vec_size))

        def matvec(x):
            return M @ x

        self.matvec = matvec
        # Exercise build_seed with an empty eli_param (defaults: init_gap
        # resolved from pairing_type -> "cos" for singlet).
        kx = np.array([0.0, np.pi])
        ky = np.array([0.0, np.pi])
        kz = np.array([0.0])
        self.phi0, self.seed_vec = ed.build_seed(
            {}, "singlet", 1, kx, ky, kz, self.gap_shape, False, None, 4)

    def test_build_seed_shape_and_normalization(self):
        self.assertEqual(self.phi0.shape, self.gap_shape)
        self.assertTrue(np.iscomplexobj(self.phi0))
        self.assertAlmostEqual(np.linalg.norm(self.phi0), 1.0)
        self.assertIsNone(self.seed_vec)

    def test_refuse_raises_before_any_solve_for_iteration(self):
        eli_param = {"solver_mode": "iteration", "max_iter": 5}
        with self.assertRaisesRegex(
                ValueError, "does not commute with the combined parity"):
            self.ed.run_leading_eigenproblem(
                self.matvec, self.gap_shape, eli_param, "singlet",
                phi0=self.phi0, seed_vec=self.seed_vec, use_ir=False, axF=None,
                nmat=4, parity_leakage_policy="refuse")

    def test_refuse_raises_before_any_solve_for_eigenvalue(self):
        eli_param = {"solver_mode": "eigenvalue", "num_eigenvalues": 2}
        with self.assertRaisesRegex(
                ValueError, "does not commute with the combined parity"):
            self.ed.run_leading_eigenproblem(
                self.matvec, self.gap_shape, eli_param, "singlet",
                phi0=self.phi0, seed_vec=self.seed_vec, use_ir=False, axF=None,
                nmat=4, parity_leakage_policy="refuse")

    def test_warn_completes_and_logs_existing_message(self):
        eli_param = {"solver_mode": "iteration", "max_iter": 3}
        with self.assertLogs("qlms.eliashberg_dynamic", level="WARNING") as cm:
            lam, gap_w, eigenvalues_all, eigenvalue_match, note, leakage, \
                weights, selection, _eig_selection = \
                self.ed.run_leading_eigenproblem(
                    self.matvec, self.gap_shape, eli_param, "singlet",
                    phi0=self.phi0, seed_vec=self.seed_vec, use_ir=False,
                    axF=None, nmat=4, parity_leakage_policy="warn")
        self.assertTrue(
            any("does not commute with parity" in msg for msg in cm.output),
            cm.output)
        self.assertIsInstance(lam, float)
        self.assertEqual(gap_w.shape, self.gap_shape)
        self.assertIsNone(eigenvalues_all)
        self.assertIsNone(eigenvalue_match)
        # the driver reports the probe value it measured (the "warn" policy
        # probes on the iteration path)
        self.assertIsInstance(leakage, float)
        self.assertGreater(leakage, 1.0e-8)
        # the driver also reports the sector composition of the gap it returns
        self.assertEqual(set(weights), {"even_k_even_w", "odd_k_even_w",
                                        "even_k_odd_w", "odd_k_odd_w"})
        self.assertAlmostEqual(sum(weights.values()), 1.0, places=9)
        # a kernel that commutes with neither: no projection at all
        self.assertEqual(selection, "none")

    def test_parity_probe_runs_at_most_once_and_only_where_it_is_needed(self):
        """The probe is a full matvec pair, so a duplicate one silently
        doubles the cost of every dynamic solve. It runs exactly once on the
        paths that consume it -- the iteration path (which decides whether to
        project) and the "refuse" policy -- and not at all on the eigenvalue
        family under the default policy."""
        from unittest import mock

        real = self.ed._parity_leakage

        def run(eli_param, **kw):
            calls = []

            def counting(*a, **k):
                calls.append(1)
                return real(*a, **k)

            with mock.patch.object(self.ed, "_parity_leakage", side_effect=counting):
                try:
                    with self.assertLogs("qlms.eliashberg_dynamic", level="WARNING"):
                        self.ed.run_leading_eigenproblem(
                            self.matvec, self.gap_shape, eli_param, "singlet",
                            phi0=self.phi0, seed_vec=self.seed_vec, use_ir=False,
                            axF=None, nmat=4, **kw)
                except ValueError:
                    pass                       # the "refuse" policy, as designed
            return len(calls)

        self.assertEqual(run({"solver_mode": "iteration", "max_iter": 3}), 1)
        self.assertEqual(run({"solver_mode": "eigenvalue", "num_eigenvalues": 2}), 0)
        self.assertEqual(run({"solver_mode": "both", "num_eigenvalues": 2}), 0)
        self.assertEqual(run({"solver_mode": "eigenvalue", "num_eigenvalues": 2},
                             parity_leakage_policy="refuse"), 1)
        self.assertEqual(run({"solver_mode": "iteration", "max_iter": 3},
                             parity_leakage_policy="refuse"), 1)

    def test_both_probes_run_exactly_once_on_the_iteration_path(self):
        """The iteration path asks two questions -- is the kernel the physical
        one (``_parity_leakage``), and is the channel sector preserved
        (``_channel_leakage``) -- and each costs a matvec per probe vector. Each
        must run exactly once there. The eigenvalue family (issue #202) also
        asks the channel question once, to decide whether the projected solve is
        valid, but never the parity one under the default policy."""
        from unittest import mock

        real_parity = self.ed._parity_leakage
        real_channel = self.ed._channel_leakage

        def run(eli_param):
            parity_calls, channel_calls = [], []

            def count_parity(*a, **k):
                parity_calls.append(1)
                return real_parity(*a, **k)

            def count_channel(*a, **k):
                channel_calls.append(1)
                return real_channel(*a, **k)

            with mock.patch.object(self.ed, "_parity_leakage",
                                   side_effect=count_parity), \
                    mock.patch.object(self.ed, "_channel_leakage",
                                      side_effect=count_channel):
                self.ed.run_leading_eigenproblem(
                    self.matvec, self.gap_shape, eli_param, "singlet",
                    phi0=self.phi0, seed_vec=self.seed_vec, use_ir=False,
                    axF=None, nmat=4)
            return len(parity_calls), len(channel_calls)

        with self.assertLogs("qlms.eliashberg_dynamic", level="WARNING"):
            self.assertEqual(run({"solver_mode": "iteration", "max_iter": 3}),
                             (1, 1))
        with self.assertLogs("qlms.eliashberg_dynamic", level="WARNING"):
            self.assertEqual(
                run({"solver_mode": "eigenvalue", "num_eigenvalues": 2}), (0, 1))
        with self.assertLogs("qlms.eliashberg_dynamic", level="WARNING"):
            self.assertEqual(
                run({"solver_mode": "both", "num_eigenvalues": 2}), (0, 1))

    def test_invalid_policy_raises(self):
        eli_param = {"solver_mode": "iteration"}
        with self.assertRaisesRegex(ValueError, "parity_leakage_policy"):
            self.ed.run_leading_eigenproblem(
                self.matvec, self.gap_shape, eli_param, "singlet",
                phi0=self.phi0, seed_vec=self.seed_vec, use_ir=False, axF=None,
                nmat=4, parity_leakage_policy="bogus")

    def test_write_eigenvalue_file_header_lines(self):
        tmp = tempfile.mkdtemp()
        try:
            path = os.path.join(tmp, "eigenvalue.dat")
            self.ed.write_eigenvalue_file(
                path, 1.5, None, None, None, header_lines=["x=1"])
            with open(path) as f:
                lines = f.read().splitlines()
            self.assertEqual(lines[0], "# Dynamic Eliashberg leading eigenvalue")
            self.assertEqual(lines[1], "# x=1")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


class TestSecondaryRetryFailure(unittest.TestCase):
    """The dynamic solver's own second solve (a plain which='LM' set with no
    positive channel eigenvalue is re-solved with spectral_shift = "auto")
    can fail above the dense-fallback size: the run then reports NaN,
    eigen_converged = false and eigenvalue_selection = "not-converged", and
    no note claiming the second solve produced the values."""

    def test_failed_retry_is_not_labelled_lr_retry(self):
        from unittest import mock
        from hwave.solver.eliashberg import eigen as sc_eigen
        import scipy.sparse.linalg as spl
        real_leading = sc_eigen._solve_leading
        real_eigs = sc_eigen.eigs
        calls = []

        def leading(*a, **kw):
            calls.append(kw.get("spectral_shift"))
            lam, vec, info = real_leading(*a, **kw)
            if kw.get("spectral_shift") is None and len(calls) == 1:
                self.assertTrue(np.isfinite(lam))
                # a which='LM' set whose leading eigenvalue is negative
                info = dict(info, selection="LM",
                            eigenvalues=-np.abs(np.asarray(info["eigenvalues"])))
            return lam, vec, info

        def eigs(A, k=6, which="LM", **kw):
            # only the dynamic solver's own second solve fails
            if which == "LR" and len(calls) >= 2:
                raise spl.ArpackNoConvergence("forced", np.array([]),
                                              np.array([]))
            return real_eigs(A, k=k, which=which, **kw)
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        with mock.patch.object(sc_eigen, "_solve_leading", leading), \
                mock.patch.object(sc_eigen, "eigs", eigs), \
                mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
            _run(tmp, "eigenvalue", None, fixture="random")
        self.assertEqual(calls, [None, "auto"])
        txt = open(os.path.join(tmp, "eigenvalue.dat")).read()
        self.assertIn("eigen_converged=false", txt.replace(" ", ""))
        self.assertIn("not-converged", txt)
        self.assertNotIn("come from a second solve", txt)
        z = np.load(os.path.join(tmp, "gap_dynamic.npz"))
        self.assertEqual(str(z["eigenvalue_selection"]), "not-converged")
        self.assertIs(bool(z["eigen_converged"]), False)
        self.assertTrue(np.isnan(float(z["eigenvalue"])))


if __name__ == "__main__":
    if os.environ.get("RECORD_GOLDEN") == "1":
        for mode, shift in _CASES:
            tag = _tag(mode, shift)
            dst = os.path.join(_GOLDEN, tag)
            os.makedirs(dst, exist_ok=True)
            tmp = tempfile.mkdtemp()
            _run(tmp, mode, shift)
            for fn in ("eigenvalue.dat", "gap.dat", "gap_dynamic.npz"):
                shutil.copy(os.path.join(tmp, fn), dst)
            shutil.rmtree(tmp, ignore_errors=True)
    unittest.main()
