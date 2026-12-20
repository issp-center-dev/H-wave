"""The self-consistent Hartree-Fock FLEX (``flex_hartree_fock = true``) on
the sparse-ir Matsubara basis (``matsubara_basis = "ir"``, issue #400):
the configuration surface. The combination is accepted for the spin-free,
non-bond-gate general FLEX; every combination outside that scope is refused
with a message that names ``matsubara_basis`` and the combination."""
import contextlib
import copy
import logging
import os
import shutil
import tempfile
import unittest

import hwave.qlmsio.read_input_k as read_input_k

_HERE = os.path.dirname(os.path.abspath(__file__))
_IN = os.path.join(_HERE, "rpa", "input_2orb")
_SPIN_DIR = os.path.join(_HERE, "equivalence_input", "spin")

try:
    import sparse_ir  # noqa: F401
    _HAVE_SPARSE_IR = True
except ImportError:      # pragma: no cover - CI installs it
    _HAVE_SPARSE_IR = False

#: the snippet of issue #400
_ISSUE_PARAM = {"flex_hartree_fock": True, "longitudinal_bond_channels": False,
                "matsubara_basis": "ir"}


@contextlib.contextmanager
def _quiet():
    prev = logging.root.manager.disable
    logging.disable(logging.WARNING)
    try:
        yield
    finally:
        logging.disable(prev)


def _build(param_extra=None, interactions=None, info_extra=None, path=_IN):
    idict = {"path_to_input": path, "Geometry": "geom.dat", "Transfer": "transfer.dat"}
    idict.update({"CoulombIntra": "coulombintra.dat", "CoulombInter": "coulombinter.dat"}
                 if interactions is None else interactions)
    r = read_input_k.QLMSkInput({"path_to_input": path, "interaction": idict})
    par = {"T": 0.5, "filling": 0.5, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
           "Nmat": 32, "IterationMax": 2, "Mix": 0.5, "EPS": 8, "ir_wmax": 10.0}
    par.update(param_extra or {})
    info = {"mode": "FLEX", "param": par, "enable_spin_orbital": False,
            "calc_scheme": "general"}
    info.update(info_extra or {})
    import hwave.solver.flex as flex_mod
    with _quiet():
        return flex_mod.FLEX(r.get_param("ham"), {}, info)


def _run_input(d, param, interaction, enable_spin_orbital=False):
    """The ``hwave.qlms.run`` input of a general FLEX run on ``d``."""
    inter = {"path_to_input": d}
    inter.update(interaction)
    return {"log": {"print_level": 0},
            "mode": {"mode": "FLEX", "calc_scheme": "general",
                     "enable_spin_orbital": enable_spin_orbital, "param": dict(param)},
            "file": {"input": {"path_to_input": d, "interaction": inter},
                     "output": {"path_to_output": os.path.join(d, "output"),
                                "sigma": "sigma.npz"}}}


@unittest.skipUnless(_HAVE_SPARSE_IR, "sparse-ir not installed")
class TestIrHfAccepted(unittest.TestCase):

    def test_ir_hf_accepted(self):
        import hwave.solver.flex as flex_mod
        out = flex_mod.FLEX._parse_phase_b_keys(
            {"calc_scheme": "general", "param": dict(_ISSUE_PARAM)})
        self.assertTrue(out["phase_b_ir"])
        # mixed-case keys and value, through the solver construction
        s = _build({"Flex_Hartree_Fock": True, "LONGITUDINAL_BOND_CHANNELS": False,
                    "Matsubara_Basis": "IR"})
        self.assertTrue(s.flex_hartree_fock)
        self.assertFalse(s.longitudinal_bond_channels)
        self.assertTrue(s.use_ir)
        self.assertTrue(s._phase_b_active)
        self.assertTrue(s._phase_b_ir)

    def test_flag_false_elsewhere(self):
        # uniform Phase B, plain IR FLEX and plain uniform FLEX
        for extra in ({"flex_hartree_fock": True}, {"matsubara_basis": "ir"}, {}):
            with self.subTest(extra=extra):
                self.assertFalse(_build(extra)._phase_b_ir)

    def test_offsite_density_terms_accepted(self):
        # off-site CoulombInter (the default fixture) and off-site Hund pass
        # the interaction admissibility of the IR Hartree-Fock FLEX
        for inter in ({"CoulombIntra": "coulombintra.dat",
                       "CoulombInter": "coulombinter.dat"},
                      {"CoulombIntra": "coulombintra.dat", "Hund": "offsite_hund.dat"}):
            with self.subTest(inter=sorted(inter)):
                s = _build(_ISSUE_PARAM, interactions=inter)
                split = s._validate_phase_b_interactions()
                self.assertTrue(split.offsite_types)

    def test_offsite_exchange_still_refused(self):
        s = _build(_ISSUE_PARAM, interactions={"CoulombIntra": "coulombintra.dat",
                                               "Exchange": "offsite_hund.dat"})
        with self.assertRaises(ValueError) as cm:
            s._validate_phase_b_interactions()
        self.assertIn("off-site 'Exchange'", str(cm.exception))

    def test_accepted_run_does_not_fall_back_to_uniform(self):
        # until the IR Phase B loop exists, an accepted run stops with a
        # NotImplementedError instead of silently running the uniform loop
        import hwave.qlms as qlms
        d = tempfile.mkdtemp(prefix="flex_hf_ir_")
        self.addCleanup(shutil.rmtree, d, True)
        for f in ("geom.dat", "transfer.dat", "coulombintra.dat", "coulombinter.dat"):
            shutil.copy(os.path.join(_IN, f), os.path.join(d, f))
        par = {"T": 0.5, "filling": 0.5, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
               "Nmat": 32, "IterationMax": 2, "ir_wmax": 10.0,
               "Flex_Hartree_Fock": True, "Matsubara_Basis": "Ir"}
        inp = _run_input(d, par, {"Geometry": "geom.dat", "Transfer": "transfer.dat",
                                  "CoulombIntra": "coulombintra.dat",
                                  "CoulombInter": "coulombinter.dat"})
        with _quiet():
            with self.assertRaises(NotImplementedError) as cm:
                qlms.run(input_dict=copy.deepcopy(inp))
        self.assertIn("matsubara_basis", str(cm.exception))
        self.assertFalse(os.path.exists(os.path.join(d, "output", "sigma.npz")))


@unittest.skipUnless(_HAVE_SPARSE_IR, "sparse-ir not installed")
class TestIrHfRefusals(unittest.TestCase):

    def _assert_refused(self, fn, *fragments):
        with self.assertRaises(ValueError) as cm:
            fn()
        msg = str(cm.exception)
        self.assertIn("matsubara_basis", msg)
        for frag in fragments:
            self.assertIn(frag, msg)

    def test_ir_hf_refusals(self):
        # the bond gate
        self._assert_refused(
            lambda: _build(dict(_ISSUE_PARAM, Longitudinal_Bond_Channels=True)),
            "longitudinal_bond_channels")
        # spin-orbital mode
        self._assert_refused(
            lambda: _build(_ISSUE_PARAM, info_extra={"enable_spin_orbital": True}),
            "enable_spin_orbital")
        # a sublattice
        self._assert_refused(lambda: _build(dict(_ISSUE_PARAM, SubShape=[2, 1, 1])),
                             "SubShape")
        # the GPU backend
        self._assert_refused(lambda: _build(dict(_ISSUE_PARAM, GPU=True)), "gpu")
        # an unknown basis
        self._assert_refused(lambda: _build(dict(_ISSUE_PARAM, matsubara_basis="dense")),
                             "dense")

    def test_ir_hf_refuses_spin_resolved_transfer(self):
        # a spin-dependent 9-column Transfer takes the spinful route without
        # enable_spin_orbital; the uniform Phase B accepts it, IR refuses it
        d = tempfile.mkdtemp(prefix="flex_hf_ir_")
        self.addCleanup(shutil.rmtree, d, True)
        with open(os.path.join(d, "geom.dat"), "w") as f:
            f.write("1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n1\n0.0 0.0 0.0\n")
        with open(os.path.join(d, "transfer.dat"), "w") as f:
            f.write("\n".join([
                "Transfer in wannier90-like format for uhfk w90spin/1", "1", "3", "1 1 1",
                " 1 0 0  1 1  0 0  -1.0 0.0", "-1 0 0  1 1  0 0  -1.0 0.0",
                " 1 0 0  1 1  1 1  -1.0 0.0", "-1 0 0  1 1  1 1  -1.0 0.0",
                " 0 0 0  1 1  0 1   0.2 0.0", " 0 0 0  1 1  1 0   0.2 0.0"]) + "\n")
        with open(os.path.join(d, "coulombintra.dat"), "w") as f:
            f.write("CoulombIntra\n1\n1\n1\n 0 0 0 1 1 1.0 0.0\n")
        inter = {"CoulombIntra": "coulombintra.dat"}
        par = {"CellShape": [4, 1, 1], "Nmat": 16}
        s = _build(dict(_ISSUE_PARAM, matsubara_basis="uniform", **par),
                   interactions=inter, path=d)
        self.assertTrue(s._so_spinful)
        self._assert_refused(lambda: _build(dict(_ISSUE_PARAM, **par), interactions=inter,
                                            path=d), "spin-resolved")

    def test_ir_hf_refuses_spin_free_extern(self):
        import hwave.qlms as qlms
        d = tempfile.mkdtemp(prefix="flex_hf_ir_")
        self.addCleanup(shutil.rmtree, d, True)
        for f in ("geom.dat", "transfer.dat", "extern_zeeman.dat", "coulombintra.dat"):
            shutil.copy(os.path.join(_SPIN_DIR, f), os.path.join(d, f))
        par = {"T": 1.0, "filling": 0.4, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
               "Nmat": 16, "coeff_extern": 1.0, "IterationMax": 1, "ir_wmax": 10.0,
               "flex_hartree_fock": True, "matsubara_basis": "ir"}
        inp = _run_input(d, par, {"Geometry": "geom.dat", "Transfer": "transfer.dat",
                                  "Extern": "extern_zeeman.dat",
                                  "CoulombIntra": "coulombintra.dat"})
        with _quiet():
            self._assert_refused(lambda: qlms.run(input_dict=copy.deepcopy(inp)),
                                 "external field")


# ---------------------------------------------------------------------------
# The equal-time density matrix on the IR basis
# ---------------------------------------------------------------------------

def _ring(L, norb, seed=0):
    """A complex-hopping ring: H0(k) = t e^{ik} + t^dag e^{-ik} + diag(eps)."""
    import numpy as np
    rng = np.random.default_rng(seed)
    t = 0.5 * (rng.normal(size=(norb, norb)) + 1j * rng.normal(size=(norb, norb)))
    eps = np.diag(rng.normal(size=norb))
    k = 2.0 * np.pi * np.arange(L) / L
    return (t[None] * np.exp(1j * k)[:, None, None]
            + t.conj().T[None] * np.exp(-1j * k)[:, None, None] + eps[None])


def _sigma_fn(L, norb, seed=3, amp=0.4):
    """A causal, k-dependent two-pole self-energy plus a Hermitian static
    part: sigma(k, iw) = S(k) + sum_j B_j(k) B_j(k)^dag / (iw - E_j).
    Returns ``(S, f)`` with ``f(iw) -> (nw, L, norb, norb)``."""
    import numpy as np
    rng = np.random.default_rng(seed)
    S = rng.normal(size=(L, norb, norb)) + 1j * rng.normal(size=(L, norb, norb))
    S = 0.25 * (S + S.conj().swapaxes(-1, -2))
    Bs = [amp * (rng.normal(size=(L, norb, norb)) + 1j * rng.normal(size=(L, norb, norb)))
          for _ in range(2)]
    Es = (-0.7, 0.9)

    def f(iw):
        out = np.broadcast_to(S, (iw.size,) + S.shape).astype(complex)
        for B, E in zip(Bs, Es):
            BB = B @ B.conj().swapaxes(-1, -2)
            out = out + BB[None] / (iw[:, None, None, None] - E)
        return out
    return S, f


def _green_at(H0, sigma_fn, mu, iw):
    import numpy as np
    norb = H0.shape[-1]
    ginv = (iw[:, None, None, None] + mu) * np.eye(norb) - H0[None] - sigma_fn(iw)
    return np.linalg.inv(ginv)[None]                 # (1, nw, L, norb, norb)


@unittest.skipUnless(_HAVE_SPARSE_IR, "sparse-ir not installed")
class TestEqualTimeDensityIr(unittest.TestCase):

    L, norb, beta, mu, wmax, ir_tol = 8, 2, 4.0, 0.15, 30.0, 1.0e-8

    def setUp(self):
        import numpy as np
        from hwave.solver.ir_axis import IRAxis
        self.H0 = _ring(self.L, self.norb)
        self.shape = (self.L, 1, 1)
        self.ax = IRAxis(beta=self.beta, wmax=self.wmax, eps=self.ir_tol, statistics="F")
        self.iw_ir = 1j * np.asarray(self.ax.freq_n) * np.pi / self.beta

    def _uniform_iw(self, nmat):
        import numpy as np
        return 1j * (2 * np.arange(nmat) + 1 - nmat) * np.pi / self.beta

    def test_density_ir_free(self):
        import numpy as np
        from hwave.solver import hartree_fock as hf
        heff = hf.heff_eigenpairs(self.H0, np.zeros_like(self.H0))
        G = _green_at(self.H0, lambda iw: np.zeros((iw.size,) + self.H0.shape), self.mu,
                      self.iw_ir)
        res = hf.equal_time_density_ir(G, self.ax, heff, self.mu, self.beta, self.shape)
        e, U = heff
        f = hf.masked_fermi(1.0 / self.beta, self.mu, e)
        D_ref = np.einsum('kaj,kj,kbj->kab', U, f, U.conj())
        rho_k_ref = np.swapaxes(D_ref, -1, -2)
        np.testing.assert_allclose(res.rho_k, rho_k_ref, rtol=0, atol=1e-12)
        rho_r_ref = np.fft.fftn(rho_k_ref.reshape(self.L, 1, 1, self.norb, self.norb),
                                axes=(0, 1, 2), norm="forward").reshape(self.L, self.norb, self.norb)
        np.testing.assert_allclose(res.rho_r, rho_r_ref, rtol=0, atol=1e-12)
        self.assertAlmostEqual(res.n_per_spin, float(f.sum()), places=12)
        self.assertFalse(res.rho_r.flags.writeable)
        self.assertFalse(res.rho_k.flags.writeable)

    def test_density_ir_matches_uniform(self):
        import numpy as np
        from hwave.solver import hartree_fock as hf
        S, sig = _sigma_fn(self.L, self.norb)
        heff = hf.heff_eigenpairs(self.H0, S)
        res_ir = hf.equal_time_density_ir(_green_at(self.H0, sig, self.mu, self.iw_ir),
                                          self.ax, heff, self.mu, self.beta, self.shape)
        nmat = 4096
        res_u = hf.equal_time_density(_green_at(self.H0, sig, self.mu, self._uniform_iw(nmat)),
                                      heff, self.mu, self.beta, self.shape)
        dev = float(np.max(np.abs(res_ir.rho_r - res_u.rho_r)))
        print("IR vs uniform(Nmat=4096) max|d rho_r| =", dev)
        self.assertLess(dev, 10 * self.ir_tol)
        # the dynamic part is not negligible: the result differs from D_ref
        res_ref = hf.equal_time_density_ir(
            _green_at(self.H0, lambda iw: np.broadcast_to(S, (iw.size,) + S.shape), self.mu,
                      self.iw_ir), self.ax, heff, self.mu, self.beta, self.shape)
        self.assertGreater(float(np.max(np.abs(res_ir.rho_r - res_ref.rho_r))), 1e-3)

    def test_density_ir_exact_single_orbital_poles(self):
        """Single orbital, sigma = A/(iw - E): the exact density is the
        Fermi-weighted residue sum of the two poles of G."""
        import numpy as np
        from hwave.solver import hartree_fock as hf
        L, mu = 8, 0.1
        H0 = _ring(L, 1, seed=2)
        h = H0[:, 0, 0].real
        A, E = 0.3, -0.4
        disc = np.sqrt((h - mu - E) ** 2 + 4 * A)
        wp = 0.5 * ((h - mu + E) + disc)
        wm = 0.5 * ((h - mu + E) - disc)
        rp, rm = (wp - E) / (wp - wm), (wm - E) / (wm - wp)
        n_exact = float(np.sum(rp * hf.masked_fermi(1.0 / self.beta, 0.0, wp)
                               + rm * hf.masked_fermi(1.0 / self.beta, 0.0, wm)))
        heff = hf.heff_eigenpairs(H0, np.zeros_like(H0))
        sig = lambda iw: (A / (iw - E))[:, None, None, None] * np.ones((1, L, 1, 1))
        res = hf.equal_time_density_ir(_green_at(H0, sig, mu, self.iw_ir), self.ax, heff,
                                       mu, self.beta, (L, 1, 1))
        print("IR vs exact pole sum |dn| =", abs(res.n_per_spin - n_exact))
        self.assertLess(abs(res.n_per_spin - n_exact), 10 * self.ir_tol * L)

    def test_density_ir_closure_hermitian(self):
        import numpy as np
        from hwave.solver import hartree_fock as hf
        # a frequency-independent self-energy: N is the Fermi sum of Heff exactly
        S, sig = _sigma_fn(self.L, self.norb)
        heff = hf.heff_eigenpairs(self.H0, S)
        static = lambda iw: np.broadcast_to(S, (iw.size,) + S.shape)
        res = hf.equal_time_density_ir(_green_at(self.H0, static, self.mu, self.iw_ir),
                                       self.ax, heff, self.mu, self.beta, self.shape)
        n_exact = float(hf.masked_fermi(1.0 / self.beta, self.mu, heff[0]).sum())
        self.assertAlmostEqual(res.n_per_spin, n_exact, delta=1e-10)
        # dynamic self-energy: Tr rho closes on n_per_spin and rho is Hermitian
        res = hf.equal_time_density_ir(_green_at(self.H0, sig, self.mu, self.iw_ir),
                                       self.ax, heff, self.mu, self.beta, self.shape)
        self.assertAlmostEqual(float(np.real(np.trace(res.rho_k, axis1=1, axis2=2).sum())),
                               res.n_per_spin, delta=1e-10)
        np.testing.assert_allclose(res.rho_k, np.conj(np.swapaxes(res.rho_k, -1, -2)),
                                   rtol=0, atol=1e-13)
        self.assertLess(res.hermitian_deviation, 1e-8)

    def test_density_ir_refusals(self):
        import numpy as np
        from hwave.solver import hartree_fock as hf
        from hwave.solver.hartree_fock import NonFiniteError
        heff = hf.heff_eigenpairs(self.H0, np.zeros_like(self.H0))
        G = _green_at(self.H0, lambda iw: np.zeros((iw.size,) + self.H0.shape), self.mu,
                      self.iw_ir)
        with self.assertRaises(ValueError):        # wrong node count
            hf.equal_time_density_ir(G[:, :-1], self.ax, heff, self.mu, self.beta, self.shape)
        with self.assertRaises(ValueError):        # beta of another axis
            hf.equal_time_density_ir(G, self.ax, heff, self.mu, 2 * self.beta, self.shape)
        Gn = G.copy()
        Gn[0, 0, 0, 0, 0] = np.nan
        with self.assertRaises(NonFiniteError):
            hf.equal_time_density_ir(Gn, self.ax, heff, self.mu, self.beta, self.shape)


if __name__ == "__main__":
    unittest.main()
