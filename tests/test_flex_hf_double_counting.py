import contextlib
import io
import logging
import os
import shutil
import tempfile
import unittest
from unittest import mock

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
        self.addCleanup(shutil.rmtree, d, True)
        p = os.path.join(d, "s.npz")
        np.savez(p, **kw)
        z = np.load(p)      # lazy NpzFile, no pickle
        self.addCleanup(z.close)
        return z

    def test_read_record_round_trip(self):
        rec, _, _ = _record()
        z = self._save(**dc.record_members(rec))
        got = dc.read_record(z, "p", rec.sigma.shape)
        self.assertEqual(got.scheme, rec.scheme)
        self.assertEqual(got.digest(), rec.digest())
        self.assertEqual((got.mu0, got.n0), (rec.mu0, rec.n0))

    def test_read_record_byte_string_scheme(self):
        rec, _, _ = _record()
        full = dc.record_members(rec)
        z = self._save(**dict(full, hf_double_counting=np.bytes_(b"FLL_noninteracting ")))
        got = dc.read_record(z, "p", rec.sigma.shape)
        self.assertEqual((got.scheme, got.digest()), (rec.scheme, rec.digest()))
        z = self._save(hf_double_counting=np.bytes_(b"none"))
        self.assertIsNone(dc.read_record(z, "p", rec.sigma.shape))

    def test_read_record_refusals(self):
        rec, _, _ = _record()
        full = dc.record_members(rec)
        nan = rec.sigma.copy()
        nan.flat[0] = np.nan
        # label: (replaced members, dropped members, named member, reason)
        cases = {
            "no matrix": ({}, ("sigma_hf_dc",), "sigma_hf_dc", "missing"),
            "no scheme": ({}, ("hf_double_counting",), "hf_double_counting",
                          "missing although sigma_hf_dc is present"),
            "scheme alone": ({}, _DC_MEMBERS - {"hf_double_counting"}, "sigma_hf_dc", "missing"),
            "mu0 alone": ({}, _DC_MEMBERS - {"hf_dc_mu0"}, "hf_double_counting",
                          "missing although hf_dc_mu0 is present"),
            "n0 alone": ({}, _DC_MEMBERS - {"hf_dc_n0"}, "hf_double_counting",
                         "missing although hf_dc_n0 is present"),
            "unknown scheme": (dict(hf_double_counting="amf"), (), "hf_double_counting",
                               "unknown scheme 'amf'"),
            "unknown byte scheme": (dict(hf_double_counting=np.bytes_(b"amf")), (),
                                    "hf_double_counting", "unknown scheme 'amf'"),
            "undecodable scheme": (dict(hf_double_counting=np.bytes_(b"fll\xff")), (),
                                   "hf_double_counting", "not ASCII"),
            "numeric scheme": (dict(hf_double_counting=np.float64(1.0)), (),
                               "hf_double_counting", "not a scalar string"),
            "length-1 scheme": (dict(hf_double_counting=np.array([rec.scheme])), (),
                                "hf_double_counting", "not a scalar string"),
            "wrong shape": (dict(sigma_hf_dc=rec.sigma[..., :0]), (), "sigma_hf_dc", "shape"),
            "nan matrix": (dict(sigma_hf_dc=nan), (), "sigma_hf_dc", "non-finite"),
            "string matrix": (dict(sigma_hf_dc=np.full(rec.sigma.shape, "x")), (),
                              "sigma_hf_dc", "not numeric"),
            "bool matrix": (dict(sigma_hf_dc=np.ones(rec.sigma.shape, bool)), (),
                            "sigma_hf_dc", "not numeric"),
            "object matrix": (dict(sigma_hf_dc=np.full(rec.sigma.shape, 1.0, dtype=object)), (),
                              "sigma_hf_dc", "cannot be read"),
        }
        for name in ("hf_dc_mu0", "hf_dc_n0"):
            cases["no " + name] = ({}, (name,), name, "missing")
            for label, value, why in (
                    ("nan", np.nan, "non-finite"), ("inf", -np.inf, "non-finite"),
                    ("length-1", np.zeros(1), "not a real scalar"),
                    ("length-2", np.zeros(2), "not a real scalar"),
                    ("complex", 1.0 + 0.0j, "not a real scalar"),
                    ("string", "a", "not a real scalar"),
                    ("bool", True, "not a real scalar")):
                cases[label + " " + name] = ({name: value}, (), name, why)
        for name in sorted(_DC_MEMBERS - {"hf_double_counting"}):
            cases["none with " + name] = (
                dict(hf_double_counting="none"), _DC_MEMBERS - {"hf_double_counting", name},
                "hf_double_counting", "scheme 'none' together with " + name)
        for label, (replace, drop, member, why) in cases.items():
            with self.subTest(label):
                z = self._save(**{k: v for k, v in dict(full, **replace).items()
                                  if k not in drop})
                with self.assertRaises(ValueError) as cm:
                    dc.read_record(z, "p", rec.sigma.shape)
                self.assertIn("p: the double-counting record (member {}) is malformed: "
                              .format(member), str(cm.exception))
                self.assertIn(why, str(cm.exception))

    @unittest.skipUnless(np.finfo(np.longdouble).max > np.finfo(np.float64).max,
                         "long double has the range of float64 here")
    def test_read_record_refuses_values_beyond_double_precision(self):
        rec, _, _ = _record()
        big = np.longdouble(np.finfo(np.float64).max) * 4
        for name, value in (("sigma_hf_dc", np.full(rec.sigma.shape, big, np.clongdouble)),
                            ("hf_dc_mu0", big), ("hf_dc_n0", big)):
            with self.subTest(name):
                data = dict(dc.record_members(rec), **{name: value})
                with self.assertRaisesRegex(ValueError, name + ".*non-finite"):
                    dc.read_record(data, "p", rec.sigma.shape)

    def test_read_record_absent_is_none(self):
        z = self._save(x=np.zeros(1))
        self.assertIsNone(dc.read_record(z, "p", (1, 1, 4, 1, 1)))
        z = self._save(hf_double_counting="none")
        self.assertIsNone(dc.read_record(z, "p", (1, 1, 4, 1, 1)))


class TestConfig(unittest.TestCase):
    """``flex_hf_double_counting``: parsed, validated and stored."""

    def _flex(self, **extra):
        from tests import test_flex_hf_ir as ir
        return ir._build(extra)

    def test_default_none(self):
        for extra in ({}, {"flex_hartree_fock": True, "longitudinal_bond_channels": False}):
            self.assertEqual(self._flex(**extra).flex_hf_double_counting, "none")

    def test_reduced_scheme_has_attribute(self):
        from tests import test_flex_hf_ir as ir
        s = ir._build(info_extra={"calc_scheme": "reduced"})
        self.assertEqual(s.flex_hf_double_counting, "none")

    def test_case_insensitive(self):
        s = self._flex(FLEX_HARTREE_FOCK=True, LONGITUDINAL_BOND_CHANNELS=False,
                       FLEX_HF_Double_Counting=" FLL_NonInteracting ")
        self.assertEqual(s.flex_hf_double_counting, "fll_noninteracting")
        self.assertIn(s.flex_hf_double_counting, dc.SCHEMES)

    def test_case_insensitive_through_run(self):
        import copy
        import hwave.qlms as qlms
        from tests import test_flex_hf_ir as ir
        d = tempfile.mkdtemp(prefix="flex_hf_dc_")
        self.addCleanup(shutil.rmtree, d, True)
        for f in ("geom.dat", "transfer.dat", "coulombintra.dat", "coulombinter.dat"):
            shutil.copy(os.path.join(ir._IN, f), os.path.join(d, f))
        par = {"T": 0.5, "filling": 0.5, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
               "Nmat": 32, "IterationMax": 1, "Flex_Hartree_Fock": True,
               "Longitudinal_Bond_Channels": False,
               "FLEX_HF_Double_Counting": " FLL_NonInteracting "}
        inp = ir._run_input(d, par, {"Geometry": "geom.dat", "Transfer": "transfer.dat",
                                     "CoulombIntra": "coulombintra.dat",
                                     "CoulombInter": "coulombinter.dat"})
        seen = []
        import hwave.solver.flex as flex_mod
        orig = flex_mod.FLEX._install_phase_b_keys

        def spy(self_):
            orig(self_)
            seen.append(self_.flex_hf_double_counting)
        flex_mod.FLEX._install_phase_b_keys = spy
        try:
            with ir._quiet():
                qlms.run(input_dict=copy.deepcopy(inp))
        finally:
            flex_mod.FLEX._install_phase_b_keys = orig
        self.assertEqual(seen, ["fll_noninteracting"])

    def test_requires_hartree_fock(self):
        with self.assertRaises(ValueError) as cm:
            self._flex(flex_hartree_fock=False, flex_hf_double_counting="fll_noninteracting")
        self.assertIn("flex_hf_double_counting", str(cm.exception))
        self.assertIn("flex_hartree_fock", str(cm.exception))
        with self.assertRaises(ValueError):
            self._flex(flex_hf_double_counting="fll_noninteracting")
        for gate in ({}, {"longitudinal_bond_channels": True}):
            with self.subTest(gate=gate):
                with self.assertRaisesRegex(ValueError, "flex_hf_double_counting = "
                                            "'fll_noninteracting' .*: set "
                                            "flex_hartree_fock = true"):
                    self._flex(flex_hf_double_counting="fll_noninteracting", **gate)
        s = self._flex(flex_hartree_fock=False, flex_hf_double_counting="none")
        self.assertEqual(s.flex_hf_double_counting, "none")

    def test_unknown_and_non_string_refused(self):
        hf = {"flex_hartree_fock": True, "longitudinal_bond_channels": False}
        for bad in ("amf", 1, True):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError) as cm:
                    self._flex(flex_hf_double_counting=bad, **hf)
                self.assertIn("flex_hf_double_counting", str(cm.exception))
                if bad == "amf":
                    self.assertIn("none, fll_noninteracting", str(cm.exception))


_DC = {"flex_hf_double_counting": "fll_noninteracting"}
_DC_MEMBERS = {"hf_double_counting", "sigma_hf_dc", "hf_dc_mu0", "hf_dc_n0"}


def _load(path):
    with np.load(path) as z:
        return {k: z[k] for k in z.files}


class _KanamoriCase(unittest.TestCase):
    """Runs of the two-orbital Kanamori model of ``tests/test_flex_hf_ir.py``
    (4 x 4, T = 0.2), converged to 1e-12."""

    #: the warnings of the IR run only: the tail estimate at ir_wmax 10, and
    #: its early iterations passing a Stoner factor of 1 before it converges
    _IR_WARNINGS = ("IR coefficient tail of", "looks divergent")

    @classmethod
    def setUpClass(cls):
        from tests import test_flex_hf_ir as ir
        cls.tmp = tempfile.TemporaryDirectory(prefix="flex_hf_dc_")
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.model = cls._dir("model")
        ir._write_kanamori(cls.model)

    @classmethod
    def _dir(cls, name):
        d = os.path.join(cls.tmp.name, name)
        os.mkdir(d)
        return d

    @classmethod
    def _finish(cls, solver, out, gi=None, known=()):
        """Solve and save; ``(solver, sigma.npz, green.npz)``. ``known``: the
        warnings this run may give."""
        gi = {} if gi is None else gi
        with cls().assertLogs(level="INFO") as cm:
            solver.solve(gi, out)
        solver.run_log = [r.getMessage() for r in cm.records]
        # a run cut after one or two iterations reports its state
        if solver.max_iter <= 2:
            known = tuple(known) + ("FLEX did not converge", "past its pole",
                                    "self-energy is not causal")
        for r in cm.records:
            if r.levelno >= logging.WARNING and not any(
                    m in r.getMessage() for m in known):
                raise AssertionError("unexpected warning: " + r.getMessage())
        solver.save_results({"path_to_output": out, "sigma": "sigma.npz",
                             "green": "green.npz"}, gi)
        return (solver, _load(os.path.join(out, "sigma.npz")),
                _load(os.path.join(out, "green.npz")))

    @classmethod
    def _run(cls, name, model=None, seed=None, gi=None, known=(), **extra):
        """``seed``: the path of a ``sigma_init`` archive; ``gi``: the
        ``green_info`` of the solve."""
        import hwave.qlmsio.read_input_k as read_input_k
        import hwave.solver.flex as flex_mod
        model = model or cls.model
        r = read_input_k.QLMSkInput({"path_to_input": model, "interaction": {
            "path_to_input": model, "Geometry": "geom.dat", "Transfer": "transfer.dat",
            "CoulombIntra": "intra.dat", "CoulombInter": "inter.dat", "Hund": "hund.dat",
            "Exchange": "exch.dat", "PairHop": "ph.dat"}})
        par = {"T": 0.2, "filling": 0.4, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
               "Nmat": 256, "IterationMax": 80, "Mix": 0.5, "EPS": 12,
               "mixing_scheme": "anderson", "flex_hartree_fock": True,
               "orbital_site": [1, 1]}
        par.update(extra)
        if "mu" in par:
            del par["filling"]             # a fixed chemical potential
        s = flex_mod.FLEX(r.get_param("ham"), {}, {
            "mode": "FLEX", "param": par, "enable_spin_orbital": False,
            "calc_scheme": "general"})
        if seed is not None:
            gi = dict(gi or {}, **s.read_init({"path_to_input": "", "sigma_init": seed}))
            # the 1/Nmat remainder of sigma_fluct at Nmat 256, with and
            # without the correction
            known = tuple(known) + ("sigma_fluct carries a frequency-independent remainder",)
        return cls._finish(s, cls._dir(name), gi,
                           tuple(known) + (cls._IR_WARNINGS if s.use_ir else ()))

    @staticmethod
    def _hf_of(solver, rho_r):
        from hwave.solver import flex_hf
        shape = tuple(int(x) for x in solver.lattice.shape)
        tables = flex_hf.build_flex_hf_tables(solver.ham_info.param_ham, solver.norb, shape)
        return flex_hf.hf_map(rho_r, tables, shape, solver.norb)

    def _reference(self, solver, **kw):
        """``Sigma_HF[rho0]`` built outside the solver from the Transfer term."""
        shape = tuple(int(x) for x in solver.lattice.shape)
        H0 = np.asarray(solver.ham_info.ham_trans_q).reshape(-1, solver.norb, solver.norb)
        return dc.build("fll_noninteracting", H0, shape,
                        lambda rho: self._hf_of(solver, rho), **kw)


class TestPhaseB(_KanamoriCase):
    """The correction inside the Hartree-Fock FLEX loop: the written static
    part is ``Sigma_HF[rho] - Sigma_HF[rho0]``, with ``Sigma_HF[rho0]``
    recorded next to it."""

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.base = cls._run("base", **_DC)

    def _check_reconstruction(self, run, atol):
        s, sigma, green = run
        self.assertTrue(s.scf_converged)
        shape = tuple(int(x) for x in s.lattice.shape)
        heff = hf.heff_eigenpairs(
            np.asarray(s.ham_info.ham_trans_q).reshape(-1, s.norb, s.norb),
            sigma["sigma_static"][0, 0])
        dens = hf.equal_time_density(green["green"], heff, s.mu, 1.0 / s.T, shape)
        full = self._hf_of(s, dens.rho_r)
        np.testing.assert_allclose(
            (sigma["sigma_static"] + sigma["sigma_hf_dc"])[0, 0], full, rtol=0, atol=atol)
        # the correction is of the size of the Hartree-Fock term itself
        self.assertGreater(np.max(np.abs(sigma["sigma_hf_dc"])), 0.1)
        self.assertGreater(np.max(np.abs(sigma["sigma_static"])), 100 * atol)
        # sigma is the corrected total, and G was made from it
        np.testing.assert_allclose(sigma["sigma"], sigma["sigma_static"] + sigma["sigma_fluct"],
                                   rtol=0, atol=1e-14)
        return dens

    def test_reconstruction(self):
        s, sigma, _ = self.base
        dens = self._check_reconstruction(self.base, 1e-10)
        self.assertEqual(str(sigma["hf_double_counting"]), "fll_noninteracting")
        # the count of the reference is the one the run's own density has
        self.assertAlmostEqual(dens.n_per_spin, s.Ncond / 2, delta=1e-9)
        self.assertAlmostEqual(float(sigma["hf_dc_n0"]), s.Ncond / 2, delta=1e-12)
        ref = self._reference(s, n_target=s.Ncond / 2)
        self.assertEqual(sigma["sigma_hf_dc"].dtype, np.complex128)
        np.testing.assert_allclose(sigma["sigma_hf_dc"], ref.sigma, rtol=0, atol=1e-14)
        for name in ("hf_dc_mu0", "hf_dc_n0"):
            self.assertEqual((sigma[name].shape, sigma[name].dtype), ((), np.float64))
        self.assertAlmostEqual(float(sigma["hf_dc_mu0"]), ref.mu0, delta=1e-13)
        rec = dc.read_record(sigma, "sigma.npz", sigma["sigma_static"].shape)
        self.assertEqual(rec.digest(), s._hf_dc.digest())

    def test_zero_interaction_static_is_zero(self):
        from tests import test_flex_hf_ir as ir
        model = self._dir("model0")
        with mock.patch.multiple(ir, _KAN_U=0.0, _KAN_UP=0.0, _KAN_J=0.0, _KAN_JP=0.0):
            ir._write_kanamori(model)
        _, sigma, _ = self._run("zero", model=model, **_DC)
        self.assertEqual(str(sigma["hf_double_counting"]), "fll_noninteracting")
        self.assertFalse(np.any(sigma["sigma_static"]))
        self.assertFalse(np.any(sigma["sigma_hf_dc"]))

    def test_rho0_is_temperature_independent(self):
        _, sigma, _ = self._run("t03", T=0.3, IterationMax=1, EPS=1, **_DC)
        np.testing.assert_array_equal(sigma["sigma_hf_dc"], self.base[1]["sigma_hf_dc"])
        self.assertEqual(sigma["hf_dc_mu0"], self.base[1]["hf_dc_mu0"])

    def test_fixed_mu(self):
        run = self._run("mu", mu=0.3, **_DC)
        self._check_reconstruction(run, 1e-10)
        ref = self._reference(run[0], mu=0.3)
        np.testing.assert_allclose(run[1]["sigma_hf_dc"], ref.sigma, rtol=0, atol=1e-14)
        self.assertEqual(float(run[1]["hf_dc_mu0"]), 0.3)
        self.assertAlmostEqual(float(run[1]["hf_dc_n0"]), ref.n0, delta=1e-12)

    def test_none_writes_nothing_new(self):
        """``"none"`` is the run without the key. Two identical runs are
        bitwise equal with numpy 2, but differ by up to 2.2e-15 with numpy
        1.26 / OpenBLAS (without this feature too), hence the 1e-13."""
        s_absent, absent, green_a = self._run("absent")
        s_none, none, green_n = self._run("none", flex_hf_double_counting="none")
        self.assertEqual(set(none), set(absent))
        self.assertFalse(_DC_MEMBERS & set(none))
        self.assertEqual(set(self.base[1]) - set(none), _DC_MEMBERS)
        self.assertEqual(set(green_n), set(self.base[2]))
        for a, b in ((none, absent), (green_n, green_a)):
            for name in a:
                if a[name].dtype.kind in "fc":
                    np.testing.assert_allclose(a[name], b[name], rtol=0, atol=1e-13,
                                               err_msg=name)
                else:
                    np.testing.assert_array_equal(a[name], b[name], err_msg=name)
        for solver in (s_absent, s_none):
            self.assertIsNone(solver._hf_dc)
            self.assertFalse([m for m in solver.run_log if "double_counting" in m])

    def test_reported_once_and_rebuilt_by_a_second_solve(self):
        s, sigma, _ = self._run("log", IterationMax=2, EPS=1, **_DC)
        lines = [m for m in s.run_log if "flex_hf_double_counting" in m]
        self.assertEqual(len(lines), 1)
        self.assertIn("flex_hf_double_counting = fll_noninteracting: T = 0 reference mu0 = "
                      "{:.10g}, N0 = 12.8, ".format(float(sigma["hf_dc_mu0"])), lines[0])
        # the same instance at another filling: the record is the new one's
        first, n_first = s._hf_dc, s.Ncond
        s.Ncond = 0.75 * n_first
        _, again, _ = self._finish(s, self._dir("log2"))
        ref = self._reference(s, n_target=0.375 * n_first)
        np.testing.assert_allclose(again["sigma_hf_dc"], ref.sigma, rtol=0, atol=1e-14)
        self.assertAlmostEqual(float(again["hf_dc_n0"]), 9.6, delta=1e-12)
        self.assertNotEqual(s._hf_dc.digest(), first.digest())
        np.testing.assert_array_equal(first.sigma, sigma["sigma_hf_dc"])
        # and without the correction there is none
        s.flex_hf_double_counting = "none"
        _, off, _ = self._finish(s, self._dir("log3"))
        self.assertIsNone(s._hf_dc)
        self.assertFalse(_DC_MEMBERS & set(off))

    def test_uniform_and_ir_agree(self):
        """The uniform mesh carries a 1/Nmat cutoff error: against the IR run
        ``|d mu|`` is 1.6e-3, 8.2e-4, 4.1e-4 and ``max |d sigma_static|``
        6.3e-5, 3.2e-5, 1.6e-5 at Nmat 512, 1024, 2048 (the 8.2e-4 of
        ``tests/test_flex_hf_ir.py`` without the correction). The bounds at
        1024 are three times the measured gaps; the extrapolation
        ``2 x(1024) - x(512)`` removes the 1/Nmat term."""
        try:
            import sparse_ir  # noqa: F401
        except ImportError:
            self.skipTest("sparse-ir not installed")
        s5, uni5, _ = self._run("nmat512", Nmat=512, **_DC)
        su, uni, _ = self._run("nmat1024", Nmat=1024, **_DC)
        si, nodes, _ = self._run("ir", matsubara_basis="ir", ir_wmax=10.0, ir_tol=1e-10, **_DC)
        self.assertTrue(si.use_ir)
        self.assertTrue(si.scf_converged and su.scf_converged and s5.scf_converged)
        np.testing.assert_array_equal(nodes["sigma_hf_dc"], uni["sigma_hf_dc"])

        def gap(x):
            return float(np.max(np.abs(x - nodes["sigma_static"])))
        self.assertLess(gap(uni["sigma_static"]), 1e-4)
        self.assertLess(abs(su.mu - si.mu), 2.5e-3)
        # measured 3.8e-7 and 1.9e-6
        self.assertLess(gap(2 * uni["sigma_static"] - uni5["sigma_static"]), 1.2e-6)
        self.assertLess(abs(2 * su.mu - s5.mu - si.mu), 6e-6)

    def test_bond_gate_reconstruction(self):
        from tests import test_flex_bond_gate as bg
        s, _ = bg._flex(dict(_DC, IterationMax=80, EPS=12, Nmat=32), mixing="anderson")
        self.assertTrue(s.longitudinal_bond_channels)
        run = self._finish(s, self._dir("bond"))
        self._check_reconstruction(run, 1e-10)
        ref = self._reference(s, n_target=s.Ncond / 2)
        np.testing.assert_allclose(run[1]["sigma_hf_dc"], ref.sigma, rtol=0, atol=1e-14)
        # the off-site Fock term of the reference is momentum dependent
        dk = run[1]["sigma_hf_dc"][0, 0]
        self.assertGreater(np.max(np.abs(dk - dk[:1])), 1e-3)

    def _so_case(self, name, fixture, gate, so=True, **param):
        """A spin-orbital fixture at its filling (not at a fixed mu)."""
        from tests import so_bond_flex_fixtures as sf
        inp = sf.write_flex_case(self._dir(name + "_in"), fixture, gate=gate, so=so,
                                 param=dict(_DC, filling=fixture.filling,
                                            mixing_scheme="anderson",
                                            longitudinal_bond_memory_cap_gb=4.0, **param))
        del inp["mode"]["param"]["mu"]
        s, _ = sf.build_solver(inp)
        return self._finish(s, self._dir(name))

    def test_spin_orbital_zeeman(self):
        """In spin-orbital mode the band is the full spinful H0(k), the
        Extern field included: the reference is the field-polarized state,
        and its count is that of both spins."""
        from hwave.solver import flex_hf
        from tests import so_bond_entry_fixtures as F, so_bond_flex_fixtures as sf
        fx = sf.ZEEMAN_EXTERN_ONSITE
        s, sigma, green = self._so_case("zeeman", fx, False, IterationMax=80)
        self.assertTrue(s.scf_converged)
        shape = fx.shape
        H0 = F._band(fx).reshape(-1, 2, 2)       # one orbital: both index orders agree
        tables = flex_hf.build_flex_hf_tables(s.ham_info.param_ham, 1, shape)

        def hf_of(rho):
            return flex_hf.hf_map_spin_orbital(rho, tables, shape, 1)
        ref = dc.build("fll_noninteracting", H0, shape, hf_of, n_target=s.Ncond)
        np.testing.assert_allclose(sigma["sigma_hf_dc"], ref.sigma, rtol=0, atol=1e-13)
        self.assertAlmostEqual(float(sigma["hf_dc_n0"]), s.Ncond, delta=1e-12)
        self.assertGreater(abs(ref.sigma[0, 0, 0, 0, 0] - ref.sigma[0, 0, 0, 1, 1]), 1e-3)
        dens = hf.equal_time_density(
            green["green"], hf.heff_eigenpairs(H0, sigma["sigma_static"][0, 0]),
            s.mu, 1.0 / s.T, shape)
        np.testing.assert_allclose((sigma["sigma_static"] + sigma["sigma_hf_dc"])[0, 0],
                                   hf_of(dens.rho_r), rtol=0, atol=1e-10)

    def test_spin_orbital_equals_spin_free(self):
        """A spin-independent two-orbital band with bond channels: the
        spin-orbital reference is the spin-free one on both spins, in the
        spin-block order of the archive."""
        from tests import so_bond_flex_fixtures as sf
        _, so, _ = self._so_case("so2", sf.SU2_MIXED_6, True)
        _, free, _ = self._so_case("free2", sf.SU2_MIXED_6, True, so=False)
        self.assertEqual(str(so["index_convention"]), "spin_block")
        for name in ("sigma_hf_dc", "sigma_static"):
            self.assertGreater(np.max(np.abs(free[name])), 1e-3)
            np.testing.assert_allclose(
                so[name][0, 0], [np.kron(np.eye(2), m) for m in free[name][0, 0]],
                rtol=0, atol=1e-12, err_msg=name)
        self.assertAlmostEqual(float(so["hf_dc_n0"]), 2 * float(free["hf_dc_n0"]), delta=1e-12)
        self.assertAlmostEqual(float(so["hf_dc_mu0"]), float(free["hf_dc_mu0"]), delta=1e-12)


class TestSeeds(_KanamoriCase):
    """The static part of a seed is measured from the reference of the run
    that wrote it: a run with another double-counting setting moves it to its
    own reference, ``static + old - new``, once, before the first iteration.
    ``IterationMax = 0`` returns the state the loop starts from."""

    _LINE = "seed: static part re-referenced from double counting "

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.off = cls._run("off")[1]
        cls.on = cls._run("on", **_DC)[1]

    @classmethod
    def _path(cls, name):
        return os.path.join(cls.tmp.name, name, "sigma.npz")

    def _start(self, name, seed=None, **kw):
        return self._run(name, seed=None if seed is None else self._path(seed),
                         IterationMax=0, **kw)

    def _lines(self, solver):
        return [m[len(self._LINE):] for m in solver.run_log if m.startswith(self._LINE)]

    def _new(self, run):
        """The reference of ``run``, checked against one built here."""
        s, sigma, _ = run
        ref = self._reference(s, n_target=s.Ncond / 2)
        np.testing.assert_allclose(sigma["sigma_hf_dc"], ref.sigma, rtol=0, atol=1e-14)
        self.assertGreater(np.max(np.abs(ref.sigma)), 0.1)
        return sigma["sigma_hf_dc"]

    def test_off_to_on(self):
        s, sigma, _ = run = self._start("off_on", "off", **_DC)
        np.testing.assert_array_equal(sigma["sigma_static"],
                                      self.off["sigma_static"] - self._new(run))
        np.testing.assert_array_equal(sigma["sigma_fluct"], self.off["sigma_fluct"])
        self.assertEqual(s.sigma_static.dtype, np.complex128)
        self.assertEqual(self._lines(s), ["'none' to 'fll_noninteracting'"])

    def test_on_to_off(self):
        s, sigma, _ = self._start("on_off", "on")
        np.testing.assert_array_equal(sigma["sigma_static"],
                                      self.on["sigma_static"] + self.on["sigma_hf_dc"])
        np.testing.assert_array_equal(sigma["sigma_fluct"], self.on["sigma_fluct"])
        self.assertFalse(_DC_MEMBERS & set(sigma))
        self.assertEqual(self._lines(s), ["'fll_noninteracting' to 'none'"])

    def test_same_setting_keeps_the_seed(self):
        for name, seed, extra in (("on_on", self.on, _DC), ("off_off", self.off, {})):
            with self.subTest(name):
                s, sigma, _ = self._start(name, name.split("_")[0], **extra)
                for part in ("sigma_static", "sigma_fluct"):
                    np.testing.assert_array_equal(sigma[part], seed[part])
                self.assertEqual(self._lines(s), [])

    def test_on_to_on_other_filling(self):
        old = self._run("on45", filling=0.45, IterationMax=2, **_DC)[1]
        s, sigma, _ = run = self._start("on45_on40", "on45", **_DC)
        new = self._new(run)
        self.assertGreater(np.max(np.abs(old["sigma_hf_dc"] - new)), 1e-2)
        np.testing.assert_allclose(sigma["sigma_static"],
                                   old["sigma_static"] + old["sigma_hf_dc"] - new,
                                   rtol=0, atol=1e-15)
        self.assertEqual(self._lines(s), ["'fll_noninteracting' to 'fll_noninteracting'"])

    def test_the_converged_state_does_not_depend_on_the_seed(self):
        s, sigma, _ = self._run("off_on_full", seed=self._path("off"), **_DC)
        self.assertTrue(s.scf_converged)
        for part in ("sigma_static", "sigma_fluct"):
            np.testing.assert_allclose(sigma[part], self.on[part], rtol=0, atol=1e-10)

    def _mean_field(self, s):
        """``(Delta H (nvol, n, n), H0 + Delta H (nvol, 2 n, 2 n), the
        real-space density of Delta H (nvol, 2 n, 2 n))``."""
        nvol, n = s.lattice.nvol, s.norb
        h0 = np.asarray(s.ham_info.ham_trans_q).reshape(nvol, n, n)
        rho = dc.zero_t_density(h0, tuple(s.lattice.shape), n_target=6.0).density.rho_r
        delta = self._hf_of(s, rho)
        return (delta,) + tuple(np.array([np.kron(np.eye(2), m) for m in a])
                                for a in (h0 + delta, rho))

    def test_mean_field_seed_under_dc(self):
        model = self._start("mf_model")[0]
        delta, h_mod, rho = self._mean_field(model)
        self.assertGreater(np.max(np.abs(delta)), 0.1)
        for key, value in (("trans_mod", h_mod), ("green_init", rho)):
            with self.subTest(key):
                s, sigma, _ = run = self._start("mf_" + key, gi={key: value}, **_DC)
                np.testing.assert_allclose(sigma["sigma_static"][0, 0],
                                           delta - self._new(run)[0, 0], rtol=0, atol=1e-14)
                self.assertEqual(self._lines(s), ["'none' to 'fll_noninteracting'"])
        # without the correction the seed is Delta H, as before
        s, sigma, _ = self._start("mf_none", gi={"trans_mod": h_mod})
        np.testing.assert_allclose(sigma["sigma_static"][0, 0], delta, rtol=0, atol=1e-14)
        self.assertEqual(self._lines(s), [])
        # the same mean field folded into an archive by hwave_sigma_split
        from hwave.sigma_split import main
        self._run("total", flex_hartree_fock=False, longitudinal_bond_channels=False,
                  IterationMax=1, known=("looks divergent",))
        d = self._dir("split")
        shape = tuple(int(x) for x in s.lattice.shape)
        np.savez(os.path.join(d, "tm.npz"), trans_mod=np.fft.fftn(
            h_mod.reshape(shape + h_mod.shape[1:]), axes=(0, 1, 2)
        ).reshape(h_mod.shape) / len(h_mod))
        self.assertEqual(main([self._path("total"), self._path("split"), "--uhfk-trans-mod",
                               os.path.join(d, "tm.npz"), "--bare-transfer",
                               os.path.join(self.model, "transfer.dat")]), 0)
        seed = _load(self._path("split"))
        self.assertFalse(_DC_MEMBERS & set(seed))
        np.testing.assert_allclose(seed["sigma_static"][0, 0], delta, rtol=0, atol=1e-13)
        s, sigma, _ = run = self._start("mf_split", "split", **_DC)
        np.testing.assert_array_equal(sigma["sigma_static"],
                                      seed["sigma_static"] - self._new(run))

    def test_sigma_split_static_keeps_the_record(self):
        """``--static`` from a corrected archive: the record goes with the
        static part it belongs to; one that has no such place is refused."""
        from hwave.sigma_split import main
        d = self._dir("cli")

        def convert(total, static, name):
            out = os.path.join(d, name)
            return main([total, out, "--static", static]), out

        def save(name, members):
            path = os.path.join(d, name)
            np.savez(path, **members)
            return path
        total = {k: v for k, v in self.on.items() if k not in
                 _DC_MEMBERS | {"sigma_convention", "sigma_static", "sigma_fluct"}}
        help_text = io.StringIO()
        with contextlib.redirect_stdout(help_text):
            self.assertEqual(main(["--help"]), 0)
        self.assertIn("double-counting record, if any, is kept",
                      " ".join(help_text.getvalue().split()))
        plain = save("total.npz", total)
        code, out = convert(plain, self._path("on"), "ok.npz")
        self.assertEqual(code, 0)
        got = _load(out)
        for name in sorted(_DC_MEMBERS) + ["sigma_static"]:
            np.testing.assert_array_equal(got[name], self.on[name], err_msg=name)
        code, out = convert(plain, self._path("off"), "off.npz")
        self.assertEqual(code, 0)
        self.assertFalse(_DC_MEMBERS & set(_load(out)))
        record = {k: self.on[k] for k in _DC_MEMBERS}
        half = dict(self.on)
        del half["hf_double_counting"]
        only_total = "a total-form archive cannot carry a double-counting record"
        for name, tot, static, text in (
                ("record in the total archive", save("t2.npz", dict(total, **record)),
                 self._path("off"), only_total),
                ("record and sigma_static in the total archive",
                 save("t3.npz", dict(total, sigma_static=self.on["sigma_static"], **record)),
                 self._path("off"), only_total),
                ("record without sigma_static", plain, save("s2.npz", dict(
                    total, sigma=self.on["sigma_static"], **record)),
                 "without the sigma_static it belongs to"),
                ("incomplete record", plain, save("s3.npz", half), "is malformed")):
            with self.subTest(name):
                with self.assertLogs(level="ERROR") as cm:
                    code, out = convert(tot, static, "refused.npz")
                self.assertEqual(code, 1)
                self.assertFalse(os.path.exists(out))
                self.assertIn("double-counting record", "".join(cm.output))
                self.assertIn(text, "".join(cm.output))

    def test_ir_seed_carries_rereferenced_static(self):
        try:
            import sparse_ir  # noqa: F401
        except ImportError:
            self.skipTest("sparse-ir not installed")
        ir = dict(matsubara_basis="ir", ir_wmax=10.0, ir_tol=1e-10, write_densified=False)
        for name, extra in (("ir_on", _DC), ("ir_off", {})):
            with self.subTest(name):
                seed = self._run(name, **ir, **extra)[1]
                s, sigma, _ = run = self._start(name + "_t03", name, T=0.3, **ir, **_DC)
                self.assertNotEqual(list(seed["ir_freq_n"]), list(s._ir_axF.freq_n))
                new = self._new(run)
                np.testing.assert_array_equal(
                    sigma["sigma_static"],
                    seed["sigma_static"] - (0 if extra else new))
                self.assertEqual(len(self._lines(s)), 0 if extra else 1)

    def test_bond_gate_seed(self):
        from tests import test_flex_bond_gate as bg

        def run(name, seed=None, **param):
            s, _ = bg._flex(dict(param, Nmat=32), mixing="anderson")
            self.assertTrue(s.longitudinal_bond_channels)
            gi = {} if seed is None else s.read_init(
                {"path_to_input": "", "sigma_init": self._path(seed)})
            before = {k: np.array(v) for k, v in vars(
                gi.get("sigma_init_envelope", object)).items() if k.startswith("sigma")}
            out = self._finish(s, self._dir(name), gi)
            for k, v in before.items():       # the loaded seed is not modified
                np.testing.assert_array_equal(getattr(gi["sigma_init_envelope"], k), v)
            return out
        seed = run("bond_off", IterationMax=2, EPS=12)[1]
        s, sigma, _ = started = run("bond_on", "bond_off", IterationMax=0, EPS=12, **_DC)
        np.testing.assert_array_equal(sigma["sigma_static"],
                                      seed["sigma_static"] - self._new(started))
        np.testing.assert_array_equal(sigma["sigma_fluct"], seed["sigma_fluct"])
        self.assertEqual(self._lines(s), ["'none' to 'fll_noninteracting'"])

    def test_malformed_record_refused(self):
        path = os.path.join(self.tmp.name, "bad.npz")
        no_scheme = {k: v for k, v in self.on.items() if k != "hf_double_counting"}
        no_static = {k: v for k, v in self.on.items() if k != "sigma_static"}
        shape = dict(self.on, sigma_hf_dc=self.on["sigma_hf_dc"][:, :, :-1])
        cases = [(no_scheme, "hf_double_counting"), (shape, "sigma_hf_dc"),
                 (no_static, "sigma_static"),
                 (dict(self.on, hf_double_counting=np.bytes_(b"fll\xff")), "not ASCII"),
                 (dict({k: v for k, v in self.on.items() if k != "sigma_hf_dc"},
                       hf_double_counting="none"), "together with hf_dc_mu0")]
        for name in ("hf_dc_mu0", "hf_dc_n0"):
            cases += [({k: v for k, v in self.on.items() if k != name}, name),
                      (dict(self.on, **{name: np.nan}), name),
                      (dict(self.on, **{name: self.on[name].reshape(1)}), name)]
        for members, member in cases:
            np.savez(path, **members)
            for tag, extra in (("on", _DC), ("off", {})):
                with self.subTest(member, setting=tag):
                    with mock.patch("hwave.solver.flex.FLEX.solve",
                                    side_effect=AssertionError("solved")):
                        with self.assertRaises(ValueError) as cm:
                            self._run("bad_{}_{}".format(tag, member), seed=path, **extra)
                    self.assertIn(path, str(cm.exception))
                    self.assertIn(member, str(cm.exception))

    def test_byte_string_scheme_in_a_seed(self):
        path = self._path("on")
        d = self._dir("bytes")
        np.savez(os.path.join(d, "sigma.npz"), **dict(
            _load(path), hf_double_counting=np.bytes_(b"fll_noninteracting")))
        s, sigma, _ = self._start("bytes_off", "bytes")
        np.testing.assert_array_equal(sigma["sigma_static"],
                                      self.on["sigma_static"] + self.on["sigma_hf_dc"])
        self.assertEqual(self._lines(s), ["'fll_noninteracting' to 'none'"])

    def test_no_seed_unchanged(self):
        s, sigma, _ = self._start("no_seed", **_DC)
        self.assertFalse(np.any(sigma["sigma_static"]))
        self.assertEqual(self._lines(s), [])

    def test_a_second_solve_does_not_reuse_the_seed(self):
        s, _, _ = self._start("first", "off", **_DC)
        self.assertEqual(len(self._lines(s)), 1)
        _, sigma, _ = self._finish(s, self._dir("second"))
        self.assertFalse(np.any(sigma["sigma_static"]))
        self.assertEqual(self._lines(s), [])


_SO_RECORD = _DC_MEMBERS | {"fp_hf_dc"}
_MISMATCH = "fp_hf_dc does not match the double-counting record"
_SO_KINDS = {"chi0q": "chi0q", "chiq": "chiq", "green": "green", "sigma": "sigma",
             "longitudinal_bond": "bond"}


class TestSpinOrbital(unittest.TestCase):
    """Spin-orbital runs: the identity of the static part, and the record in
    the provenance of every archive, which ``fp_hf_dc`` (the digest of the
    scheme and the matrix) ties together for the readers."""

    @classmethod
    def setUpClass(cls):
        from tests import test_sc_spin_orbital as sc
        cls.tmp = tempfile.TemporaryDirectory(prefix="flex_hf_dc_so_")
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.d = cls.tmp.name
        cls.files = sc._write_model(cls.d, so=True, soc=0.3)
        cls.on = sc._run_flex(cls.d, cls.files, "on", param=_DC)
        cls.off = sc._run_flex(cls.d, cls.files, "off")

    def _dir(self, name):
        d = os.path.join(self.d, name)
        os.mkdir(d)
        return d

    def _solve(self, solver, gi, name, output):
        out = self._dir(name)
        info = dict({k: k + ".npz" for k in output}, path_to_output=out)
        solver.validate_output_paths(info, out)
        with self.assertLogs(level="INFO"):
            solver.solve(gi, out)
        solver.save_results(info, gi)
        return {k: _load(os.path.join(out, k + ".npz")) for k in output}

    def _check(self, solver, arch, atol=1e-10, field=0.0):
        """``sigma_static + sigma_hf_dc = Sigma_HF[rho[G]]``; ``field``: the
        Extern term, which ``ham_trans_q`` does not hold."""
        from hwave.solver import flex_hf
        s, sigma = solver, arch["sigma"]
        self.assertTrue(s.scf_converged)
        shape = tuple(int(x) for x in s.lattice.shape)
        nd = 2 * s.norb
        H0 = np.asarray(s.ham_info.ham_trans_q).reshape(-1, nd, nd) + field
        # the band mixes the spins
        self.assertGreater(np.max(np.abs(H0[:, :s.norb, s.norb:])), 0.05)
        tables = flex_hf.build_flex_hf_tables(s.ham_info.param_ham, s.norb, shape)
        dens = hf.equal_time_density(
            arch["green"]["green"], hf.heff_eigenpairs(H0, sigma["sigma_static"][0, 0]),
            s.mu, 1.0 / s.T, shape)
        full = flex_hf.hf_map_spin_orbital(dens.rho_r, tables, shape, s.norb)
        np.testing.assert_allclose((sigma["sigma_static"] + sigma["sigma_hf_dc"])[0, 0], full,
                                   rtol=0, atol=atol)
        self.assertGreater(np.max(np.abs(sigma["sigma_hf_dc"])), 0.1)
        self.assertGreater(np.max(np.abs(sigma["sigma_static"])), 100 * atol)
        self.assertAlmostEqual(float(sigma["hf_dc_n0"]), s.Ncond, delta=1e-11)

    def _check_members(self, paths, record):
        """``paths``: output key -> archive; the structure check passes."""
        from hwave.solver import fingerprint
        for key, path in paths.items():
            with self.subTest(key), np.load(path) as z:
                names = set(z.files)
                fingerprint.validate_structure(z, path, kind=_SO_KINDS[key],
                                               sidecar_dir=os.path.dirname(path))
                if record is None:
                    self.assertFalse(_SO_RECORD & names)
                    continue
                self.assertLessEqual(_SO_RECORD, names)
                rec = dc.read_record(z, path, record.sigma.shape)
                self.assertEqual(str(z["fp_hf_dc"]), record.digest())
                self.assertEqual(rec.digest(), record.digest())
                self.assertEqual((rec.mu0, rec.n0), (record.mu0, record.n0))

    def test_spinful_reconstruction(self):
        from tests import test_flex_spin_orbital as so
        d = self._dir("onsite_in")
        s, gi = so._build(d, so._write_model(d, True, soc=0.2), **_DC)
        arch = self._solve(s, gi, "onsite", ("sigma", "green"))
        self._check(s, arch)
        # the reference itself, from the eigenvectors of the band alone:
        # rho0_ab(k) = <c+_a c_b> = sum_j U_bj f_j conj(U_aj)
        from hwave.solver import flex_hf
        shape = tuple(int(x) for x in s.lattice.shape)
        nd = 2 * s.norb
        H0 = np.asarray(s.ham_info.ham_trans_q).reshape(-1, nd, nd)
        nvol = H0.shape[0]
        e, U = np.linalg.eigh(H0)
        order = np.argsort(e, axis=None)
        n_full = int(s.Ncond)
        levels = e.ravel()[order]
        # no level is degenerate with the partially filled one
        self.assertGreater(np.min(np.diff(levels[n_full - 1:n_full + 2])), 1e-3)
        f = np.zeros(e.size)
        f[order[:n_full]] = 1.0
        f[order[n_full]] = s.Ncond - n_full
        rho_k = np.einsum("kbj,kj,kaj->kab", U, f.reshape(e.shape), U.conj())
        rho_r = np.fft.fftn(rho_k.reshape(shape + (nd, nd)), axes=(0, 1, 2)) / nvol
        ref = flex_hf.hf_map_spin_orbital(
            rho_r.reshape(nvol, nd, nd),
            flex_hf.build_flex_hf_tables(s.ham_info.param_ham, s.norb, shape), shape, s.norb)
        self.assertGreater(np.max(np.abs(ref.imag)), 1e-2)      # not equal to its transpose
        np.testing.assert_allclose(arch["sigma"]["sigma_hf_dc"][0, 0], ref, rtol=0, atol=1e-12)

    def test_spinful_zero_interaction(self):
        from tests import test_flex_spin_orbital as so
        d = self._dir("zero_in")
        files = so._write_model(d, True, soc=0.2, types=("CoulombIntra",))
        so._wfile(os.path.join(d, files["CoulombIntra"]), "CoulombIntra", so.NP,
                  [(0, 0, 0, a + 1, a + 1, 0.0, 0.0) for a in range(so.NP)])
        s, gi = so._build(d, files, **_DC)
        sigma = self._solve(s, gi, "zero", ("sigma",))["sigma"]
        self.assertFalse(np.any(sigma["sigma_static"]))
        self.assertFalse(np.any(sigma["sigma_hf_dc"]))
        self.assertEqual(str(sigma["hf_double_counting"]), "fll_noninteracting")

    def test_nine_column_transfer_equals_spin_orbital_mode(self):
        """A spin-dependent 9-column Transfer with an Extern field gives the
        correction of the spin-orbital run of the same model, both spins
        counted; its archive has no ``fp_hf_dc``."""
        import hwave.solver.flex as flex_mod
        from tests import test_w90_spin_columns_rpa as w90
        case = w90._Fixture()
        case.setUp()
        self.addCleanup(case.tearDown)
        field = ["0 0 0 1 1 0.3 0.0", "0 0 0 2 2 0.3 0.0"]
        got = {}
        for name, so, d in (
                ("nine", False, case._dir(w90._soc_entries(), extern_rows=field)),
                ("so", True, case._dir(interleaved=w90._soc_entries(), geom_norb=4,
                                       extern_rows=field))):
            ham, gi = w90._ham(d, extern=True)
            s = flex_mod.FLEX(ham, {}, {
                "mode": "FLEX", "calc_scheme": "general", "enable_spin_orbital": so,
                "param": dict(_DC, T=0.5, filling=0.3, CellShape=[4, 1, 1],
                              SubShape=[1, 1, 1], Nmat=128, IterationMax=80, EPS=12,
                              mixing_scheme="anderson", flex_hartree_fock=True,
                              coeff_extern=1.0)})
            arch = self._solve(s, gi, "col_" + name, ("sigma", "green"))
            self._check(s, arch, field=np.diag([0.3, 0.3, -0.3, -0.3]))
            got[name] = arch["sigma"]
        nine, so = got["nine"], got["so"]
        self.assertIn("fp_hf_dc", so)
        self.assertNotIn("fp_hf_dc", nine)
        for name in ("sigma", "sigma_static", "sigma_hf_dc", "hf_dc_mu0", "hf_dc_n0"):
            np.testing.assert_allclose(nine[name], so[name], rtol=0, atol=1e-9, err_msg=name)
        # the field polarizes the reference
        ref = nine["sigma_hf_dc"][0, 0, 0]
        self.assertGreater(abs(ref[0, 0] - ref[2, 2]), 1e-3)

    def _bond(self, name, **param):
        from tests import so_bond_entry_fixtures as F, so_bond_flex_fixtures as sf
        fx = F.SOC_ALL_TYPES
        inp = sf.write_flex_case(self._dir(name + "_in"), fx, param=dict(
            filling=fx.filling, mixing_scheme="anderson", IterationMax=80,
            longitudinal_bond_memory_cap_gb=4.0, longitudinal_bond_output_full=True, **param))
        del inp["mode"]["param"]["mu"]
        s, gi = sf.build_solver(inp)
        arch = self._solve(s, gi, name, tuple(_SO_KINDS))
        return s, arch, {k: os.path.join(self.d, name, k + ".npz") for k in _SO_KINDS}

    def test_so_bond_reconstruction(self):
        from hwave.solver import so_bond_archive
        from tests import so_bond_flex_fixtures as sf
        s, arch, paths = self._bond("bond", **_DC)
        self._check(s, arch)
        self._check_members(paths, s._hf_dc)
        so_bond_archive.load_so_bond_archive(paths["longitudinal_bond"], **sf.run_inputs(s))

    def _paths(self, d):
        return {k: os.path.join(d, k + ".npz") for k in ("chi0q", "chiq", "green", "sigma")}

    def test_every_archive_carries_the_record(self):
        paths = self._paths(self.on)
        sigma = _load(paths["sigma"])
        self._check_members(paths, dc.read_record(sigma, "sigma", sigma["sigma_static"].shape))

    def test_none_so_archives_unchanged(self):
        self._check_members(self._paths(self.off), None)
        for key, path in self._paths(self.off).items():
            with self.subTest(key):
                self.assertEqual(set(_load(self._paths(self.on)[key])) - set(_load(path)),
                                 _SO_RECORD)
        _, _, paths = self._bond("bond_none")
        self._check_members(paths, None)

    def test_so_bond_archive_refuses_tampered_record(self):
        from hwave.solver import fingerprint, so_bond_archive
        from tests import so_bond_flex_fixtures as sf
        s, _, paths = self._bond("bond_tampered", **_DC)
        path = paths["longitudinal_bond"]
        members = _load(path)
        members["sigma_hf_dc"].flat[0] += 1e-13
        np.savez(path, **members)
        with self.assertRaises(fingerprint.SOArchiveError) as cm:
            so_bond_archive.load_so_bond_archive(path, **sf.run_inputs(s))
        self.assertIn(path, str(cm.exception))
        self.assertIn(_MISMATCH, str(cm.exception))

    def _sc(self, flex_dir, out, **eli):
        from tests import test_sc_spin_orbital as sc
        return sc._run(sc._flex_input(self.d, self.files, flex_dir, eli=eli, out=out))

    def test_hwave_sc_accepts_dc_archive(self):
        for name, eli, gap in (("static", {}, "gap.npz"),
                               ("dynamic", {"frequency": "dynamic", "num_eigenvalues": 1},
                                "gap_dynamic.npz")):
            with self.subTest(name):
                self._sc(self.on, "sc_" + name, **eli)
                gap = _load(os.path.join(self.d, "sc_" + name, gap))
                self.assertEqual(str(gap["producer_stage"]), "sc_so_" + name)
                self.assertGreater(np.max(np.abs(gap["gap"])), 0)
                self.assertFalse(_SO_RECORD & set(gap))

    def _edited(self, name, key, drop=(), **replace):
        """A copy of the corrected run with one archive edited."""
        d = os.path.join(self.d, name)
        shutil.copytree(self.on, d)
        path = os.path.join(d, key + ".npz")
        members = _load(path)
        members.update(replace)
        np.savez(path, **{k: v for k, v in members.items() if k not in drop})
        return d, path

    def _assert_refused(self, d, path, *texts, **eli):
        from hwave.solver import fingerprint
        with self.assertRaises(fingerprint.SOArchiveError) as cm:
            self._sc(d, "refused", **eli)
        for text in (path,) + texts:
            self.assertIn(text, str(cm.exception))
        self.assertNotIn("\n", str(cm.exception))

    def test_hwave_sc_refuses_tampered_record(self):
        for key in ("chi0q", "chiq", "green", "sigma"):
            bad = _load(self._paths(self.on)[key])["sigma_hf_dc"]
            bad.flat[0] += 1e-13
            d, path = self._edited("tampered_" + key, key, sigma_hf_dc=bad)
            for frequency in ("static", "dynamic"):
                with self.subTest(key, frequency=frequency):
                    self._assert_refused(d, path, _MISMATCH, frequency=frequency,
                                         num_eigenvalues=1)

    def test_hwave_sc_load_mode_refuses_tampered_record(self):
        bad = _load(self._paths(self.on)["chi0q"])["sigma_hf_dc"]
        bad.flat[0] += 1e-13
        d, path = self._edited("tampered_load", "chi0q", sigma_hf_dc=bad)
        from hwave.solver import fingerprint
        from tests import test_sc_spin_orbital as sc
        inp = sc._input(self.d, self.files, True,
                        {"chi0q_mode": "load", "solver_mode": "eigenvalue"},
                        nmat=32, out=os.path.basename(d))
        with self.assertRaises(fingerprint.SOArchiveError) as cm:
            sc._run(inp)
        self.assertIn(path, str(cm.exception))
        self.assertIn(_MISMATCH, str(cm.exception))

    def test_hwave_sc_refuses_incomplete_record(self):
        sigma = _load(self._paths(self.on)["sigma"])["sigma_hf_dc"]

        def other(matrix):      # with its own, matching digest
            return {"sigma_hf_dc": matrix, "fp_hf_dc": dc.DoubleCounting(
                "fll_noninteracting", matrix, 0.0, 0.0).digest()}

        cases = {
            "no_digest": (("fp_hf_dc",), {}, "fp_hf_dc"),
            "no_scheme": (("hf_double_counting",), {}, "hf_double_counting"),
            "no_matrix": (("sigma_hf_dc",), {}, "sigma_hf_dc"),
            "digest_only": (tuple(_DC_MEMBERS), {}, "fp_hf_dc"),
            "scheme_none": (("sigma_hf_dc",), {"hf_double_counting": "none"}, "fp_hf_dc"),
            "other_mesh": ((), other(sigma[:, :, :-1]), "sigma_hf_dc"),
            "other_orbitals": ((), other(sigma[..., :-1, :-1]), "sigma_hf_dc"),
            "no_mu0": (("hf_dc_mu0",), {}, "member hf_dc_mu0"),
            "no_n0": (("hf_dc_n0",), {}, "member hf_dc_n0"),
            "bad_mu0": ((), {"hf_dc_mu0": np.zeros(2)}, "hf_dc_mu0"),
            "length_1_mu0": ((), {"hf_dc_mu0": np.zeros(1)}, "member hf_dc_mu0"),
            "nan_n0": ((), {"hf_dc_n0": np.nan}, "member hf_dc_n0"),
            "bad_bytes": ((), {"hf_double_counting": np.bytes_(b"fll\xff")}, "not ASCII"),
            "not_a_digest": ((), {"fp_hf_dc": "x"}, "lowercase hex digest"),
        }
        for name, (drop, replace, text) in cases.items():
            with self.subTest(name):
                self._assert_refused(*self._edited(name, "green", drop, **replace),
                                     text, "fp_hf_dc")

    def test_byte_string_scheme_accepted(self):
        d, path = self._edited("bytes", "green",
                               hf_double_counting=np.bytes_(b"fll_noninteracting"))
        sigma = _load(self._paths(self.on)["sigma"])
        self._check_members({"green": path}, dc.read_record(
            sigma, "sigma", sigma["sigma_static"].shape))

    def test_results_reader(self):
        """``hwave.results`` reads the provenance through the same check."""
        from hwave.results.errors import UnsupportedLayoutError
        from hwave.results.provenance import read_provenance
        path = self._paths(self.on)["green"]
        with np.load(path) as z:
            self.assertEqual(read_provenance(z, path, kind="green").stage, "flex_so_onsite")
        bad = _load(path)
        bad["sigma_hf_dc"].flat[0] += 1.0
        with self.assertRaisesRegex(UnsupportedLayoutError, "fp_hf_dc"):
            read_provenance(bad, path, kind="green")


if __name__ == "__main__":
    unittest.main()
