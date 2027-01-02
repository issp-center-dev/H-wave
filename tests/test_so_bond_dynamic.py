"""The dynamic spin-orbital Eliashberg solver with bond-resolved channels
(``[mode] enable_spin_orbital``, ``[eliashberg] bond_channels = true`` and
``frequency = "dynamic"``, issue #469).

The kernel is compared, as a linear operator, with the solvers it reduces to:

* a spin-rotation invariant FLEX run: its whole spectrum is that of the
  non-spin-orbital bond solver, each singlet eigenvalue once and each triplet
  eigenvalue three times;
* on-site interactions (B = 1): the on-site dynamic solver (issue #284);
* a vertex that does not depend on frequency: the static bond kernel;
* the S_z-packed layout: the dense layout;
* the susceptibility of a converged FLEX archive: the ladder of the bubble of
  the Green function written beside it.
"""

import os
import shutil
import tempfile
import unittest
from unittest import mock

import numpy as np

from hwave import results
from hwave.solver import fingerprint, so_bond, so_pairing
from hwave.solver.eliashberg import bond, bond_io, dynamic, dynamic_so
from hwave.solver.eliashberg import config as sc_config
from tests import so_bond_entry_fixtures as F
from tests import so_bond_flex_fixtures as X
from tests.initial_reference_capture import dump_toml
from tests.solver_checks import solver_checks_only

NMAT = 8

#: a FLEX run whose archive and Green function an hwave_sc run can read
FLEX_PARAM = {"T": 0.5, "Nmat": NMAT, "IterationMax": 200, "EPS": 11,
              "mixing_scheme": "anderson", "longitudinal_bond_output_full": True}


class _Captured(Exception):
    """Ends an entry once the operator is known."""


def _dense(matvec, n):
    eye = np.eye(n, dtype=complex)
    return np.stack([np.asarray(matvec(eye[i])).ravel()
                     for i in range(n)], axis=1)


def _so_operator(input_dict, entry=dynamic_so.solve_dynamic_so):
    """``(operator, basis, keyword arguments)`` of the eigenproblem the
    dynamic spin-orbital entry sets up for ``input_dict``."""
    got = {}

    def capture(A, basis, **kwargs):
        got.update(A=A, basis=basis, kwargs=kwargs)
        raise _Captured

    with mock.patch.object(dynamic_so, "_solve_and_write", capture):
        try:
            entry(input_dict)
        except _Captured:
            pass
    return got["A"], got["basis"], got["kwargs"]


def _so_spectrum(A, basis):
    """All eigenvalues of ``A`` on the antisymmetric space."""
    eye = np.eye(basis.dim, dtype=complex)
    K = np.stack([basis.to_reduced(A @ basis.to_full(e)) for e in eye], axis=1)
    return np.linalg.eigvals(K)


def _nonso_spectrum(input_dict, pairing_type):
    """All eigenvalues of the non-spin-orbital bond kernel on
    the gaps the Pauli principle allows: ``phi_ab(k, iw) = +phi_ba(-k, -iw)``
    for the singlet and ``-phi_ba(-k, -iw)`` for the triplet."""
    got = {}

    def capture(matvec, gap_shape, *args, **kwargs):
        got.update(K=_dense(matvec, int(np.prod(gap_shape))), shape=tuple(gap_shape))
        raise _Captured

    eli = dict(input_dict["eliashberg"], pairing_type=pairing_type)
    with mock.patch.object(dynamic, "run_leading_eigenproblem", capture):
        try:
            bond_io.solve_dynamic_bond(dict(input_dict, eliashberg=eli))
        except _Captured:
            pass
    n = got["K"].shape[0]
    rev = dynamic._reverse_kw_and_orbital(np.arange(n).reshape(got["shape"])).ravel()
    P = np.eye(n)[rev]
    w, U = np.linalg.eigh(P)
    U = U[:, w > 0] if pairing_type == "singlet" else U[:, w < 0]
    return np.linalg.eigvals(U.T @ got["K"] @ U)


def _match(tc, a, b, tol):
    """The two sets of eigenvalues agree with multiplicity."""
    from scipy.optimize import linear_sum_assignment
    a, b = np.asarray(a), np.asarray(b)
    tc.assertEqual(a.size, b.size)
    d = np.abs(a[:, None] - b[None, :])
    i, j = linear_sum_assignment(d)
    tc.assertLess(d[i, j].max(), tol)


def _flex_case(tmpdir, fixture, *, so=True, eliashberg=None):
    """Run a converged FLEX calculation of ``fixture`` and return the
    ``input_dict`` of the hwave_sc run that reads it."""
    out_keys = {"green": "green.npz"}
    inp = X.write_flex_case(tmpdir, fixture, so=so, output=out_keys,
                            param=dict(FLEX_PARAM, filling=fixture.filling))
    par = inp["mode"]["param"]
    for key in [k for k in par if k.lower() == "mu"]:
        del par[key]
    out = inp["file"]["output"]
    os.makedirs(out["path_to_output"], exist_ok=True)
    res = X.run_input(inp)
    if not res.solver.scf_converged:
        raise RuntimeError("the FLEX run of {} did not converge".format(fixture.name))
    res.solver.save_results(out, res.green_info)
    eli = {"frequency": "dynamic", "chi0q_mode": "flex", "bond_channels": True,
           "solver_mode": "eigenvalue", "num_eigenvalues": 2}
    eli.update(eliashberg or {})
    inp["file"]["input"]["path_to_flex_output"] = out["path_to_output"]
    return {"mode": {"mode": "RPA", "enable_spin_orbital": so,
                     "param": {k: par[k] for k in ("T", "CellShape", "SubShape", "Nmat",
                                                   "filling", "COEFF_EXTERN") if k in par}},
            "file": {"input": inp["file"]["input"],
                     "output": {"path_to_output": os.path.join(tmpdir, "sc")}},
            "eliashberg": eli}


def _calc_case(tmpdir, fixture, *, param=None, **eliashberg):
    eli = {"frequency": "dynamic", "chi0q_mode": "calc"}
    eli.update(eliashberg)
    par = {"Nmat": NMAT}
    par.update(param or {})
    return F.write_case(tmpdir, fixture, param=par, eliashberg=eli)


def _probe(basis, seed=3):
    r = np.random.default_rng(seed)
    return basis.to_full(r.normal(size=basis.dim) + 1j * r.normal(size=basis.dim))


def _check_reader(tc, input_dict, tmpdir, lam):
    """``hwave.results`` reads the two outputs of the run of ``input_dict``."""
    path = os.path.join(input_dict["file"]["output"]["path_to_output"], "gap_dynamic.npz")
    kind = results.detect_kind(path)
    tc.assertEqual(kind.kind, "sc_gap_dynamic")
    tc.assertIs(kind.meta["bond"], True)
    toml = os.path.join(tmpdir, "sc.toml")
    with open(toml, "w") as f:
        f.write(dump_toml(input_dict))
    gap = results.read_pairing_gap(toml, legacy=True)
    tc.assertEqual(gap.provenance.stage, "sc_so_bond_dynamic")
    tc.assertEqual(gap.gap.shape, (2, 2, 4, 4, 1, NMAT))
    ev = results.read_pairing_eigenvalues(toml, legacy=True)
    tc.assertAlmostEqual(ev.leading, lam, places=7)


class TestReductions(unittest.TestCase):

    def test_su2_spectrum(self):
        # singlet once, triplet three times; the interaction has off-site rows
        for fx in (F.SU2_4X4, X.SU2_MIXED_6):
            with self.subTest(fx.name):
                with tempfile.TemporaryDirectory() as d:
                    A, basis, kw = _so_operator(_flex_case(d, fx))
                    self.assertGreater(int(kw["extra"]["bond_n_channels"]), 1)
                    so = _so_spectrum(A, basis)
                with tempfile.TemporaryDirectory() as d:
                    inp = _flex_case(d, fx, so=False)
                    singlet = _nonso_spectrum(inp, "singlet")
                    triplet = _nonso_spectrum(inp, "triplet")
                self.assertGreater(np.abs(singlet).max(), 1e-3)
                self.assertGreater(np.abs(triplet).max(), 1e-3)
                _match(self, so, np.concatenate([singlet] + 3 * [triplet]), 1e-9)

    def test_onsite_interaction_is_the_onsite_solver(self):
        # B = 1; the same bubble (no tail term) on both paths
        with tempfile.TemporaryDirectory() as d:
            A, basis, kw = _so_operator(_calc_case(d, F.SOC_ONSITE, bond_coeff_tail=0.0))
            self.assertEqual(kw["extra"]["bond_n_channels"], "1")
            B, _, _ = _so_operator(_calc_case(d, F.SOC_ONSITE, param={"coeff_tail": 0.0},
                                              bond_channels=False))
            x = _probe(basis)
            y = B @ x
            self.assertGreater(np.abs(y).max(), 1e-3)
            np.testing.assert_allclose(A @ x, y, rtol=0, atol=1e-13)

    def test_frequency_independent_vertex_is_the_static_kernel(self):
        # the static bond vertex at every bosonic frequency: on a gap constant
        # in frequency the sum over the fermionic frequencies is the static
        # pair propagator without its tail term
        fx, nmat = F.SOC_ALL_TYPES, NMAT
        with tempfile.TemporaryDirectory() as d:
            p = F.prepare(fx, d, param={"Nmat": nmat}, eliashberg={"so_bond_layout": "dense"})
        nd = 2 * p.norb_phys
        kw = dict(cfg=p.cfg, cell=p.cell, nmat=nmat, nd=nd, shape=p.shape,
                  solver_mode="eigenvalue", num_eigenvalues=2, max_iter=10,
                  spectral_shift=None, eigenvalue_method="arnoldi",
                  log=mock.Mock())
        green = dict(norb_phys=p.norb_phys, filling=p.filling, beta=p.beta, nmat=nmat,
                     coeff_tail=0.0)
        g_s = bond._so_bond_green(p.epsilon_k, p.so_run, **green)
        static = bond._build_so_bond_operator(
            p.so_run, bond._admit_so_bond_static(p.so_run, **kw), g_s, beta=p.beta,
            nmat=nmat, g2_tail=False, norb_phys=p.norb_phys)
        g_d = bond._so_bond_green(p.epsilon_k, p.so_run, frequency="dynamic", **green)
        admission = bond._admit_so_bond_dynamic(p.so_run, **kw)
        store, _ = bond._so_bond_dynamic_vertex(p.so_run, admission, g_d, beta=p.beta,
                                                nmat=nmat)
        V0 = np.array(store.get_freq_batch("chibar", nmat // 2, nmat // 2 + 1))
        for l in range(nmat):
            store.put_freq_batch("chibar", l, l + 1, V0)
        dyn = bond._so_bond_dynamic_operator(admission, store, g_d, beta=p.beta,
                                             norb_phys=p.norb_phys, nmat=nmat)
        r = np.random.default_rng(5)
        n = static.operator.shape[0]
        x = r.normal(size=n) + 1j * r.normal(size=n)
        y = static.operator @ x
        got = (dyn.operator @ np.repeat(x, nmat)).reshape(n, nmat)
        self.assertGreater(np.abs(y).max(), 1e-3)
        np.testing.assert_allclose(got, np.repeat(y[:, None], nmat, axis=1), rtol=0,
                                   atol=1e-13)

    def test_packed_is_dense(self):
        for fx in (F.ZEEMAN_EXTERN, X.ZEEMAN_SZ_ALL):
            with self.subTest(fx.name), tempfile.TemporaryDirectory() as d:
                P, basis, kp = _so_operator(_calc_case(d, fx))
                D, _, kd = _so_operator(_calc_case(d, fx, so_bond_layout="dense"))
                self.assertEqual((kp["extra"]["so_bond_layout"],
                                  kd["extra"]["so_bond_layout"]), ("sz_packed", "dense"))
                x = _probe(basis)
                y = D @ x
                self.assertGreater(np.abs(y).max(), 1e-3)
                np.testing.assert_allclose(P @ x, y, rtol=0, atol=1e-13)

    def test_kernel_keeps_the_antisymmetry(self):
        with tempfile.TemporaryDirectory() as d:
            A, basis, _ = _so_operator(_calc_case(d, F.SOC_ALL_TYPES))
        self.assertLess(dynamic_so.pauli_leakage(A, basis), 1e-13)


class TestFlexArchive(unittest.TestCase):
    """``chi0q_mode = "flex"`` of a spin-orbit coupled model."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls._tmp.cleanup)
        cls.inp = _flex_case(cls._tmp.name, F.SOC_ALL_TYPES)
        cls.flex_dir = cls.inp["file"]["input"]["path_to_flex_output"]

    def _with(self, **eliashberg):
        return dict(self.inp, eliashberg=dict(self.inp["eliashberg"], **eliashberg))

    def test_archive_is_the_ladder_of_its_green(self):
        A, basis, _ = _so_operator(self.inp)
        B, _, kw = _so_operator(self._with(
            chi0q_mode="calc", bond_green=os.path.join(self.flex_dir, "green.npz"),
            bond_coeff_tail=0.0))
        self.assertIn("borrowed Green function", kw["extra"]["approximation"])
        x = _probe(basis)
        y = B @ x
        self.assertGreater(np.abs(y).max(), 1e-3)
        np.testing.assert_allclose(A @ x, y, rtol=0, atol=1e-9)

    def test_run_and_reader(self):
        lam = dynamic_so.solve_dynamic_so(self.inp)
        self.assertTrue(np.isfinite(lam))
        out = self.inp["file"]["output"]["path_to_output"]
        path = os.path.join(out, "gap_dynamic.npz")
        with np.load(path, allow_pickle=False) as z:
            self.assertEqual(str(z["producer_stage"]), "sc_so_bond_dynamic")
        with open(os.path.join(out, "eigenvalue.dat")) as f:
            text = f.read()
        self.assertIn("longitudinal_bond.npz", text)
        self.assertIn("FLEX bond susceptibility", text)
        _check_reader(self, self.inp, self._tmp.name, lam)

    def test_absolute_archive_name(self):
        A, basis, _ = _so_operator(self.inp)
        B, _, _ = _so_operator(self._with(
            flex_bond_archive=os.path.join(self.flex_dir, "longitudinal_bond.npz")))
        x = _probe(basis)
        np.testing.assert_array_equal(A @ x, B @ x)

    def test_other_interaction_is_refused(self):
        with tempfile.TemporaryDirectory() as d:
            other = F.SOC_ALL_TYPES._replace(interactions=tuple(
                (t, tuple((R, ab, 1.1 * v) for R, ab, v in rows) if t == "Hund" else rows)
                for t, rows in F.SOC_ALL_TYPES.interactions))
            files = F.write_case(d, other)["file"]["input"]
            inp = dict(self.inp, file=dict(self.inp["file"], input=dict(
                files, path_to_flex_output=self.flex_dir)))
            with self.assertRaisesRegex(ValueError, "nteraction"):
                dynamic_so.solve_dynamic_so(inp)

    def test_other_state_is_refused(self):
        for key, value in (("T", 0.45), ("filling", 0.35), ("Nmat", 2 * NMAT)):
            param = dict(self.inp["mode"]["param"], **{key: value})
            inp = dict(self.inp, mode=dict(self.inp["mode"], param=param))
            with self.subTest(key), self.assertRaisesRegex(ValueError, "longitudinal_bond|green"):
                dynamic_so.solve_dynamic_so(inp)

    def _marked(self, d, **members):
        """The run of the archive with ``members`` replaced or added."""
        flex_dir = os.path.join(d, "flex")
        shutil.copytree(self.flex_dir, flex_dir)
        path = os.path.join(flex_dir, "longitudinal_bond.npz")
        with np.load(path, allow_pickle=False) as z:
            data = {k: z[k] for k in z.files}
        np.savez(path, **dict(data, **members))
        files = dict(self.inp["file"]["input"], path_to_flex_output=flex_dir)
        out = {"path_to_output": os.path.join(d, "sc")}
        return dict(self.inp, file={"input": files, "output": out}), path

    def test_recorded_pole_is_reported(self):
        with tempfile.TemporaryDirectory() as d:
            inp, path = self._marked(
                d, rpa_past_pole=np.array(True),
                rpa_pole_indicator_spinful=np.array(1.25),
                rpa_pole_q_spinful=np.array([0.5, 0.0, 0.0]))
            with self.assertLogs(level="WARNING") as log:
                lam = dynamic_so.solve_dynamic_so(inp)
            pole = [m for m in log.output if "past its pole" in m]
            self.assertEqual(len(pole), 1)
            self.assertIn(path, pole[0])
            self.assertIn("1.250000", pole[0])
            out = inp["file"]["output"]["path_to_output"]
            with np.load(os.path.join(out, "gap_dynamic.npz"), allow_pickle=False) as z:
                self.assertTrue(bool(z["rpa_past_pole"]))
                self.assertEqual(float(z["rpa_pole_indicator_spinful"]), 1.25)
                np.testing.assert_array_equal(z["rpa_pole_q_spinful"], [0.5, 0.0, 0.0])
            with open(os.path.join(out, "eigenvalue.dat")) as f:
                self.assertIn("# rpa_past_pole = true", f.read())
            _check_reader(self, inp, d, lam)

    def test_unconverged_archive_is_one_warning(self):
        with tempfile.TemporaryDirectory() as d:
            inp, path = self._marked(d, scf_converged=np.array(False))
            green = os.path.join(os.path.dirname(path), "green.npz")
            with np.load(green, allow_pickle=False) as z:
                data = {k: z[k] for k in z.files}
            self.assertIn("scf_converged", data)
            np.savez(green, **dict(data, scf_converged=np.array(False)))
            with self.assertLogs(level="WARNING") as log:
                dynamic_so.solve_dynamic_so(inp)
        self.assertEqual([m for m in log.output if "scf_converged" in m],
                         ["WARNING:{}:{}".format(dynamic_so.logger.name,
                                                 dynamic_so._SO_BOND_ARCHIVE_UNCONVERGED % path)])

    @solver_checks_only()
    def test_unused_values_are_not_read(self):
        A, basis, _ = _so_operator(self.inp)
        with self.assertLogs(level="INFO") as log:
            B, _, _ = _so_operator(self._with(bond_coeff_tail="x", g2_tail="x"))
        self.assertTrue(any("bond_coeff_tail, g2_tail" in m for m in log.output))
        self.assertFalse(any("applied to the" in m for m in log.output))
        x = _probe(basis)
        np.testing.assert_array_equal(A @ x, B @ x)

    def test_inline_archive_member_is_in_the_memory_plan(self):
        got = []
        plan = so_bond.plan_so_bond

        def spy(**kwargs):
            got.append(kwargs)
            return plan(**kwargs)

        with mock.patch.object(so_bond, "plan_so_bond", spy):
            _so_operator(self.inp)
        with np.load(os.path.join(self.flex_dir, "longitudinal_bond.npz"),
                     allow_pickle=False) as z:
            size = max(z[k].nbytes for k in z.files if k.startswith("chi_w"))
        self.assertIn(("chi_dynamic", "archive_member", size), got[-1]["extra_rows"])

    def test_memory_is_refused_before_the_green_function_is_read(self):
        with mock.patch.object(fingerprint, "green_digest",
                               side_effect=AssertionError("green was read")):
            with self.assertRaisesRegex(ValueError, "bond_memory_cap_gb"):
                dynamic_so.solve_dynamic_so(self._with(bond_memory_cap_gb=1e-6))

    def test_replaced_green_function_is_refused(self):
        with tempfile.TemporaryDirectory() as d:
            inp, path = self._marked(d)
            green = os.path.join(os.path.dirname(path), "green.npz")
            with np.load(green, allow_pickle=False) as z:
                data = {k: z[k] for k in z.files}
            G = 1.01 * data["green"]
            np.savez(green, **dict(data, green=G))
            with self.assertRaisesRegex(ValueError, "green.npz.*fp_green mismatch"):
                dynamic_so.solve_dynamic_so(inp)
            # consistent in itself, but not the Green function of the archive
            np.savez(green, **dict(data, green=G, fp_green=np.array(
                fingerprint.green_digest(G, fingerprint.GREEN_LAYOUT))))
            with self.assertRaisesRegex(ValueError, "longitudinal_bond.npz.*fp_green mismatch"):
                dynamic_so.solve_dynamic_so(inp)

    def test_direct_call_without_frequency(self):
        eli = {k: v for k, v in self.inp["eliashberg"].items() if k != "frequency"}
        self.assertNotEqual(eli, self.inp["eliashberg"])
        A, basis, _ = _so_operator(self.inp)
        B, _, _ = _so_operator(dict(self.inp, eliashberg=eli), dynamic.solve_dynamic)
        x = _probe(basis)
        np.testing.assert_array_equal(A @ x, B @ x)

    def test_missing_archive(self):
        with self.assertRaises((ValueError, FileNotFoundError)) as cm:
            dynamic_so.solve_dynamic_so(self._with(flex_bond_archive="absent.npz"))
        self.assertIn("absent.npz", str(cm.exception))


class TestEntry(unittest.TestCase):

    def test_calc_run_and_reader(self):
        with tempfile.TemporaryDirectory() as d:
            inp = _calc_case(d, F.SOC_ALL_TYPES)
            with self.assertLogs("qlms", "WARNING") as log:
                lam = dynamic_so.solve_dynamic_so(inp)
            self.assertTrue(any("ladder" in m for m in log.output))
            A, basis, _ = _so_operator(inp)
            w = _so_spectrum(A, basis)
            self.assertAlmostEqual(lam, w.real.max(), delta=1e-9)
            _check_reader(self, inp, d, lam)

    def test_iteration_mode(self):
        with tempfile.TemporaryDirectory() as d:
            inp = _calc_case(d, F.SU2_4X4, max_iter=5000)
            lam = dynamic_so.solve_dynamic_so(inp)
            eli = {key: value for key, value in inp["eliashberg"].items()
                   if key.lower() != "solver_mode"}
            eli["solver_mode"] = "iteration"
            it = dynamic_so.solve_dynamic_so(dict(inp, eliashberg=eli))
        self.assertGreater(abs(lam), 1e-3)
        self.assertAlmostEqual(it, lam, delta=1e-6)

    @solver_checks_only()
    def test_max_iter_zero(self):
        # not used by the eigenvalue solver
        with tempfile.TemporaryDirectory() as d:
            inp = _calc_case(d, F.SOC_ALL_TYPES, max_iter=0)
            self.assertTrue(np.isfinite(dynamic_so.solve_dynamic_so(inp)))

    def test_refusals(self):
        with tempfile.TemporaryDirectory() as d:
            for eli, text in (
                    ({"matsubara_basis": "ir"}, so_pairing._SO_DYNAMIC_BOND_IR_REFUSAL),
                    ({"chi0q_mode": "flex", "bond_green": "green.npz"},
                     sc_config._SO_BOND_DYNAMIC_GREEN_REFUSAL)):
                with self.subTest(eli), self.assertRaises(ValueError) as cm:
                    dynamic_so.solve_dynamic_so(_calc_case(d, F.SOC_ALL_TYPES, **eli))
                self.assertEqual(str(cm.exception), text)

    def test_memory_is_refused_before_the_bubble(self):
        with tempfile.TemporaryDirectory() as d, \
                mock.patch.object(so_bond, "so_bond_bubble") as bubble:
            with self.assertRaisesRegex(ValueError, "bond_memory_cap_gb"):
                dynamic_so.solve_dynamic_so(_calc_case(d, F.SOC_ALL_TYPES,
                                                       bond_memory_cap_gb=1e-6))
            bubble.assert_not_called()

    @solver_checks_only()
    def test_unused_fft_workers_is_not_checked(self):
        with tempfile.TemporaryDirectory() as d:
            inp = _calc_case(d, F.SOC_ALL_TYPES, fft_workers="many")
            with self.assertLogs(level="WARNING") as log:
                A, _, _ = _so_operator(inp)
        self.assertTrue(any("fft_workers" in m for m in log.output))

    def test_unused_keys_warning(self):
        given = {"g2_tail": True, "mem_limit_gb": 10.0, "gpu": True,
                 "flex_bond_archive": "x.npz", "Flex_Sigma": "sigma.npz"}
        log = mock.Mock()
        sc_config._so_bond_entry_warnings(
            dict(given, frequency="dynamic", chi0q_mode="calc"), log)
        self.assertEqual(
            [c.args for c in log.warning.call_args_list],
            [(sc_config._SO_BOND_DYNAMIC_KEYS_UNUSED,
              "Flex_Sigma, flex_bond_archive, g2_tail, mem_limit_gb", "calc"),
             (sc_config._SO_BOND_GPU_IGNORED,)])


if __name__ == "__main__":
    unittest.main()
