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

    def test_accepted_run_writes_outputs(self):
        # the IR loop runs through hwave.qlms.run and writes its outputs
        import numpy as np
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
            qlms.run(input_dict=copy.deepcopy(inp))
        out = os.path.join(d, "output")
        self.assertIn("sigma.npz", os.listdir(out))
        self.assertIn("scf_status.dat", os.listdir(out))
        with np.load(os.path.join(out, "sigma.npz")) as data:
            self.assertEqual(str(data["sigma_convention"]), "split")
            self.assertEqual(data["sigma"].shape[1], 32)         # densified by default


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
        from hwave.solver.ir_axis import IRAxis
        axB = IRAxis(beta=self.beta, wmax=self.wmax, eps=self.ir_tol, statistics="B")
        with self.assertRaisesRegex(ValueError, "fermionic"):     # a bosonic axis
            hf.equal_time_density_ir(G, axB, heff, self.mu, self.beta, self.shape)
        with self.assertRaisesRegex(ValueError, "prod"):          # prod(shape) != nvol
            hf.equal_time_density_ir(G, self.ax, heff, self.mu, self.beta, (self.L, 2, 1))


# ---------------------------------------------------------------------------
# The Hartree-Fock FLEX loop on the IR nodes
# ---------------------------------------------------------------------------

#: the on-site Kanamori couplings of the two-orbital model below: U
#: (CoulombIntra), U' (on-site CoulombInter), J (on-site Hund and Exchange)
#: and J' (on-site PairHop)
_KAN_U, _KAN_UP, _KAN_J, _KAN_JP = 2.4, 1.0, 0.3, 0.2
#: the off-site density term of the second model (nearest-neighbour
#: CoulombInter, intra-orbital)
_KAN_V = 0.3


def _write_kanamori(d, offsite=False):
    """A two-orbital square lattice (one site per cell, both orbitals at the
    origin): real nearest-neighbour hoppings -1.0 and -0.8, a crystal field
    -/+0.2 and a real on-site hybridization 0.3, so the on-site density
    matrix is real symmetric with a non-zero inter-orbital element. The
    on-site Kanamori interaction U, U', J (Hund and Exchange), J' (PairHop);
    with ``offsite`` an intra-orbital nearest-neighbour CoulombInter V."""
    def table(name, head, rows):
        with open(os.path.join(d, name), "w") as f:
            f.write("{}\n2\n{}\n{}\n".format(head, len({r[:3] for r in rows}),
                                           " ".join(["1"] * len({r[:3] for r in rows}))))
            for r in rows:
                f.write(" ".join(str(x) for x in r) + " 0.0\n")
    with open(os.path.join(d, "geom.dat"), "w") as f:
        f.write("1 0 0\n0 1 0\n0 0 1\n2\n0 0 0\n0 0 0\n")
    nn = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0))
    hop = [R + (1, 1, -1.0) for R in nn] + [R + (2, 2, -0.8) for R in nn]
    hop += [(0, 0, 0, 1, 1, -0.2), (0, 0, 0, 2, 2, 0.2),
            (0, 0, 0, 1, 2, 0.3), (0, 0, 0, 2, 1, 0.3)]
    table("transfer.dat", "Transfer", hop)
    table("intra.dat", "CoulombIntra", [(0, 0, 0, 1, 1, _KAN_U), (0, 0, 0, 2, 2, _KAN_U)])
    inter = [(0, 0, 0, 1, 2, _KAN_UP), (0, 0, 0, 2, 1, _KAN_UP)]
    if offsite:
        inter += [R + (a, a, _KAN_V) for R in nn for a in (1, 2)]
    table("inter.dat", "CoulombInter", inter)
    for name, head, val in (("hund.dat", "Hund", _KAN_J), ("exch.dat", "Exchange", _KAN_J),
                            ("ph.dat", "PairHop", _KAN_JP)):
        table(name, head, [(0, 0, 0, 1, 2, val), (0, 0, 0, 2, 1, val)])


def _kanamori_run(d, extra):
    """A converged Hartree-Fock FLEX run of the model in ``d`` (T = 0.2,
    4 x 4); returns ``(solver, equal-time density of the final state)``."""
    import numpy as np
    import hwave.solver.flex as flex_mod
    from hwave.solver import hartree_fock as hf
    idict = {"path_to_input": d, "Geometry": "geom.dat", "Transfer": "transfer.dat",
             "CoulombIntra": "intra.dat", "CoulombInter": "inter.dat", "Hund": "hund.dat",
             "Exchange": "exch.dat", "PairHop": "ph.dat"}
    r = read_input_k.QLMSkInput({"path_to_input": d, "interaction": idict})
    par = {"T": 0.2, "filling": 0.4, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
           "Nmat": 1024, "IterationMax": 80, "Mix": 0.5, "EPS": 12,
           "mixing_scheme": "anderson", "flex_hartree_fock": True}
    par.update(extra)
    if "mu" in par:
        del par["filling"]             # a fixed chemical potential
    info = {"mode": "FLEX", "param": par, "enable_spin_orbital": False,
            "calc_scheme": "general"}
    with _quiet():
        s = flex_mod.FLEX(r.get_param("ham"), {}, info)
        s.solve({}, d)
    shape = tuple(int(x) for x in s.lattice.shape)
    heff = hf.heff_eigenpairs(np.asarray(s.H0_k)[0], s.sigma_static[0, 0])
    if s.use_ir:
        dens = hf.equal_time_density_ir(s.green_kw, s._ir_axF, heff, s.mu, 1.0 / s.T, shape)
    else:
        dens = hf.equal_time_density(s.green_kw, heff, s.mu, 1.0 / s.T, shape)
    return s, dens


def _summary(s, dens):
    """``(sigma_static at k = 0 (n, n), mu, per-spin occupations
    rho_aa(r = 0), sigma_static(k) (nvol, n, n))`` of a run."""
    import numpy as np
    return (np.array(s.sigma_static[0, 0, 0]), float(s.mu),
            np.real(np.diag(dens.rho_r[0])).copy(), np.array(s.sigma_static[0, 0]))


def _richardson(lo, hi):
    """The uniform reference: ``2 hi - lo`` of two uniform runs at Nmat and
    2 Nmat (the self-energy's Matsubara truncation is O(1/Nmat))."""
    return tuple(2 * b - a for a, b in zip(lo, hi))


#: the IR basis of the comparisons
_IR_PARAM = {"matsubara_basis": "ir", "ir_wmax": 12.0, "ir_tol": 1.0e-10}


@unittest.skipUnless(_HAVE_SPARSE_IR, "sparse-ir not installed")
class TestIrHfLoop(unittest.TestCase):
    """Phase B on the IR nodes against Phase B on the uniform grid.

    Measured uniform convergence (this model, calc_mu, EPS 1e-12, Anderson)
    -- the fluctuation self-energy's Matsubara truncation is O(1/Nmat):

    ======  =================  ======================  ===================
    Nmat    mu                 n_1, n_2 (both spins)   max |d sigma_static|
    ======  =================  ======================  ===================
    512     1.0867898750       0.86875964 0.73124036
    1024    1.0859716854       0.86868180 0.73131820  2.7e-5 (vs 512)
    2048    1.0855620485       0.86864258 0.73135742  1.4e-5 (vs 1024)
    4096    1.0853571305       0.86862288 0.73137712  6.9e-6 (vs 2048)
    ======  =================  ======================  ===================

    |d mu| halves with Nmat (8.2e-4, 4.1e-4, 2.0e-4), so a single uniform
    run at Nmat 1024 is 2.7e-4 from the Nmat -> infinity limit in mu (the
    IR run differs from it by 8.2e-4 in mu, 3.9e-5 in the occupations and
    2.8e-5 in sigma_static). The reference is therefore the Richardson
    value 2 X(1024) - X(512): it agrees with 2 X(4096) - X(2048) to 1.3e-6
    in mu, 3.9e-7 in the occupations and 2.7e-7 in sigma_static (off-site
    model: 2.0e-7, 2.0e-7, 7.1e-6). The IR run (ir_wmax 12, ir_tol 1e-10)
    agrees with the 2048/4096 Richardson value to 4e-8 in all three (off-site
    model: sigma_static 6.7e-7), so the measured IR-vs-reference deviation
    is the residual of the 512/1024 Richardson value. The tolerances (mu
    and the per-spin occupations 1e-5, sigma_static 2e-5) sit above it.
    """

    @classmethod
    def setUpClass(cls):
        cls.dirs = {}
        cls.cache = {}
        for off in (False, True):
            d = tempfile.mkdtemp(prefix="flex_hf_ir_kan_")
            _write_kanamori(d, offsite=off)
            cls.dirs[off] = d

    @classmethod
    def tearDownClass(cls):
        for d in cls.dirs.values():
            shutil.rmtree(d, True)

    def _get(self, offsite, extra):
        key = (offsite, tuple(sorted(extra.items())))
        if key not in self.cache:
            self.cache[key] = _kanamori_run(self.dirs[offsite], extra)
        return self.cache[key]

    def _uniform_ref(self, offsite=False, extra=None):
        extra = dict(extra or {})
        lo = _summary(*self._get(offsite, dict(extra, Nmat=512)))
        hi = _summary(*self._get(offsite, dict(extra, Nmat=1024)))
        return _richardson(lo, hi)

    def _compare(self, offsite=False, extra=None, check_mu=True):
        import numpy as np
        ref = self._uniform_ref(offsite, extra)
        s, dens = self._get(offsite, dict(extra or {}, **_IR_PARAM))
        self.assertTrue(s.use_ir and s._phase_b_ir)
        self.assertTrue(s.scf_converged)
        ir = _summary(s, dens)
        d_sigma = float(np.max(np.abs(ir[3] - ref[3])))
        d_mu = abs(ir[1] - ref[1])
        d_n = float(np.max(np.abs(ir[2] - ref[2])))
        print("IR vs uniform (Richardson 512/1024){}: max|d sigma_static| {:.2e}, "
              "|d mu| {:.2e}, max|d n| {:.2e}".format(
                  " off-site" if offsite else "", d_sigma, d_mu, d_n))
        self.assertLess(d_sigma, 2e-5)
        if check_mu:
            self.assertLess(d_mu, 1e-5)
        self.assertLess(d_n, 1e-5)
        return s, dens

    def test_ir_hf_matches_uniform(self):
        import numpy as np
        s, dens = self._compare()
        # the IR-node layout of the final state
        nF, nvol, n = s._ir_axF.n_freq, s.lattice.nvol, 2
        self.assertEqual(s.sigma_static.shape, (1, 1, nvol, n, n))
        self.assertEqual(s.sigma_fluct.shape, (1, nF, nvol, n, n))
        self.assertEqual(s.sigma.shape, (1, nF, nvol, n, n))
        np.testing.assert_allclose(s.sigma, s.sigma_static + s.sigma_fluct, rtol=0, atol=1e-14)
        self.assertEqual(s.green_kw.shape, (1, nF, nvol, n, n))
        # the density closes on the target filling (N/2 per spin)
        self.assertAlmostEqual(dens.n_per_spin, s.Ncond / 2, delta=1e-10)
        self.assertAlmostEqual(s.physics["NCond"], s.Ncond, delta=1e-9)

    def test_ir_hf_paramagnetic_formula(self):
        """The on-site static self-energy of the paramagnetic Kanamori model
        from the converged occupations (#400):
        sigma_xx = U n_x / 2 + (U' - J/2) n_z, and the orbital exchange
        sigma_xz = (-U' + J + J_Ex + J') rho_xz (Hund, spin flip, pair
        hopping), with n_x = 2 rho_xx the occupation of both spins."""
        import numpy as np
        s, dens = self._get(False, dict(_IR_PARAM))
        self.assertTrue(s.scf_converged)
        rho = np.array(dens.rho_r[0])
        self.assertGreater(abs(rho[0, 1]), 1e-2)        # the exchange is not trivial
        n = 2.0 * np.real(np.diag(rho))
        U, Up, J, Jp = _KAN_U, _KAN_UP, _KAN_J, _KAN_JP
        sig = np.array(s.sigma_static[0, 0, 0])
        for x, z in ((0, 1), (1, 0)):
            self.assertAlmostEqual(sig[x, x].real, U * n[x] / 2 + (Up - J / 2) * n[z],
                                   delta=1e-10)
            self.assertAlmostEqual(sig[x, z].real, (-Up + J + J + Jp) * rho[x, z].real,
                                   delta=1e-10)
        self.assertLess(float(np.max(np.abs(sig.imag))), 1e-12)
        # on-site interactions only: sigma_static(k) does not depend on k
        self.assertLess(float(np.max(np.abs(s.sigma_static[0, 0] - sig[None]))), 1e-12)

    def test_ir_hf_fixed_mu(self):
        mu = 1.0855
        s, dens = self._compare(extra={"mu": mu}, check_mu=False)
        self.assertEqual(s.mu, mu)
        self.assertFalse(s.calc_mu)

    def test_ir_hf_offsite_density(self):
        import numpy as np
        s, dens = self._compare(offsite=True)
        # the off-site Fock term is present: sigma_static(k) depends on k
        st = s.sigma_static[0, 0]
        self.assertGreater(float(np.max(np.abs(st - st[:1]))), 1e-3)



# ---------------------------------------------------------------------------
# The IR split self-energy archive and the restarts
# ---------------------------------------------------------------------------

#: a converging Hartree-Fock FLEX run of the two-orbital fixture on the IR basis
_CONV = dict(_ISSUE_PARAM, IterationMax=60, EPS=10, mixing_scheme="anderson")
#: the IR-native outputs
_NATIVE = {"write_densified": False}
#: the members of the IR-native frequency metadata (FLEX.save_results)
_IR_META_KEYS = ("matsubara_basis", "frequency_grid", "ir_freq_n", "ir_beta", "ir_wmax",
                 "ir_tol", "ir_L", "ir_statistics")


def _hf_solver(extra=None, seed=None, info_extra=None):
    """``(solver, green_info)`` of the two-orbital fixture, with ``seed``
    (a sigma.npz path) read as ``sigma_init`` through ``read_init``."""
    par = dict(_CONV)
    par.update(extra or {})
    s = _build(par, info_extra=info_extra)
    gi = {}
    if seed is not None:
        with _quiet():
            gi = s.read_init({"path_to_input": os.path.dirname(seed),
                              "sigma_init": os.path.basename(seed)})
    return s, gi


def _solve_save(s, gi, d, name="sigma.npz", **outputs):
    """Solve, write ``sigma`` (and ``outputs``) into ``d``; the sigma path."""
    out = {"path_to_output": d, "sigma": name}
    out.update(outputs)
    with _quiet():
        s.solve(gi, d)
        s.save_results(out, gi)
    return os.path.join(d, name)


def _load(path):
    import numpy as np
    with np.load(path) as data:
        return {k: np.array(data[k]) for k in data.files}


class TestMuClosureTolerance(unittest.TestCase):
    """The density-closure checks allow what the mu search left.

    On Linux CI an intermediate iterate of the U-V model of
    TestIrHfThenEliashberg had a near-pole of G at a Matsubara frequency
    (|G^-1| ~ 1e-3), so the IR particle number had dN/dmu ~ 2.9e6 at the
    root: the density matched the search's own N(mu) to round-off, but a
    one-ulp step of mu (~9e-16 at mu ~ 7.2) moves N by ~3e-9 and the search
    left N/2 = 7.2 off by 7.0e-9, above the old fixed tolerance 7.2e-10."""

    def test_the_density_must_reproduce_the_signed_search_residual(self):
        from hwave.solver.flex import _mu_closure_error as err
        # the CI case: the search left +7.0e-9, the density agrees to 4e-11
        self.assertIsNone(err(7.2, 7.2 + 7.04e-9, 7.0e-9, "search", "N/2"))
        # an ordinary root: the old fixed tolerance
        self.assertIsNone(err(7.2, 7.2 + 7.0e-10, 0.0, "search", "N/2"))
        self.assertIn("residual", err(7.2, 7.2 + 7.3e-10, 0.0, "search", "N/2"))
        # opposite signs: the evaluators differ by 1.4e-8
        self.assertIn("residual", err(7.2, 7.2 - 7.0e-9, 7.0e-9, "search", "N/2"))

    def test_an_unclosed_search_is_refused(self):
        from hwave.solver.flex import _mu_closure_error as err
        # e.g. a bisection that ended on a pole of N(mu), even when the
        # density happens to sit on the target
        for delta in (1e-3, float("nan"), float("inf")):
            with self.subTest(delta=delta):
                self.assertIn("did not close", err(7.2, 7.2, delta, "search", "N/2"))

    def test_search_records_its_residual_at_the_returned_mu(self):
        import numpy as np
        from hwave.solver.flex import FLEX
        s = object.__new__(FLEX)
        s.H0_eigenvalue = np.linspace(-4.0, 4.0, 16)
        s._ir_axF = None
        s.use_ir = False
        # N(mu) = 8 + 8 tanh(a (mu - m0)): slope 2.88e6 at m0, which is not
        # the midpoint of the initial bracket
        a, m0 = 3.6e5, 1.234567

        def number(lam, ew, mu, beta, with_deriv=False):
            t = np.tanh(a * (mu - m0))
            n, dn = 8.0 + 8.0 * t, 8.0 * a * (1.0 - t * t)
            return (n, dn) if with_deriv else n
        s._matsubara_number_operator = lambda sigma, beta: (None, s.H0_eigenvalue)
        s._number_from_eigs = number
        mu = s._find_mu_dressed(np.zeros((1, 1, 1, 1), complex), 2.0, 8.0)
        self.assertAlmostEqual(mu, m0, delta=1e-9)
        self.assertEqual(s._mu_search_delta, number(None, None, mu, 2.0) - 8.0)

    def _closure(self, delta, n_density):
        """_phase_b_density_and_hf with a stubbed density of particle number
        ``n_density`` (target 7.2) after a search that left ``delta``."""
        import types
        from unittest import mock
        import numpy as np
        from hwave.solver import flex_hf, hartree_fock
        from hwave.solver.flex import FLEX
        s = object.__new__(FLEX)
        s.lattice = types.SimpleNamespace(shape=(1, 1, 1))
        s.H0_k = np.zeros((1, 1, 1, 1))
        s.flex_guard_policy, s.flex_hf_density_tol = "refuse", 1e-8
        s.calc_mu, s._so_spinful, s._hf_tables, s.norb = True, False, None, 1
        s._mu_search_delta = delta
        dens = types.SimpleNamespace(n_per_spin=n_density, hermitian_deviation=0.0, rho_r=None)
        s._phase_b_equal_time_density = lambda *a, **k: dens
        with mock.patch.object(hartree_fock, "heff_eigenpairs", lambda *a: None), \
                mock.patch.object(flex_hf, "hf_map", lambda *a: np.zeros((1,))):
            return s._phase_b_density_and_hf(None, np.zeros((1, 1)), 0.0, 2.0, 7.2)

    def test_the_closure_check_uses_the_search_residual(self):
        # the CI case: the search left 7.0e-9, the density is 7.04e-9 off
        self._closure(7.0e-9, 7.2 + 7.04e-9)
        with self.assertRaisesRegex(ValueError, "search closed on N/2"):
            self._closure(0.0, 7.2 + 7.04e-9)
        with self.assertRaisesRegex(ValueError, "search closed on N/2"):
            self._closure(7.0e-9, 7.2 - 7.0e-9)
        with self.assertRaisesRegex(ValueError, "did not close on N/2"):
            self._closure(1e-3, 7.2)


@unittest.skipUnless(_HAVE_SPARSE_IR, "sparse-ir not installed")
class TestIrHfArchive(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.d = tempfile.mkdtemp(prefix="flex_hf_ir_arch_")
        # the converged IR-native archive at T = 0.5, the seed of the restarts
        cls.s0, gi = _hf_solver(_NATIVE)
        cls.native = _solve_save(cls.s0, gi, cls.d, "native.npz", green="green_native.npz",
                                 chi0q="chi0q_native.npz", chiq="chiq_native.npz")
        # a converged uniform Phase B archive of the same model (Nmat 32)
        s_u, gi = _hf_solver({"matsubara_basis": "uniform"})
        cls.uniform = _solve_save(s_u, gi, cls.d, "uniform.npz")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.d, True)

    def test_ir_split_archive(self):
        import numpy as np
        s = self.s0
        self.assertTrue(s.scf_converged)
        f = _load(self.native)
        nF, nvol, n = s._ir_axF.n_freq, s.lattice.nvol, 2
        self.assertEqual(str(f["sigma_convention"]), "split")
        self.assertEqual(f["sigma_static"].shape, (1, 1, nvol, n, n))
        self.assertEqual(f["sigma_fluct"].shape, (1, nF, nvol, n, n))
        self.assertEqual(f["sigma"].shape, (1, nF, nvol, n, n))
        np.testing.assert_allclose(f["sigma"], f["sigma_static"] + f["sigma_fluct"],
                                   rtol=0, atol=1e-14)
        # the solved state, as stored
        np.testing.assert_array_equal(f["sigma_static"], s.sigma_static)
        np.testing.assert_array_equal(f["sigma_fluct"], s.sigma_fluct)
        # the IR-native frequency metadata, no uniform-grid freq_index
        for key in _IR_META_KEYS:
            self.assertIn(key, f)
        self.assertNotIn("freq_index", f)
        self.assertEqual(str(f["frequency_grid"]), "sparse_ir_nodes")
        self.assertEqual(str(f["ir_statistics"]), "F")
        np.testing.assert_array_equal(f["ir_freq_n"], s._ir_axF.freq_n)
        self.assertEqual(float(f["ir_beta"]), 1.0 / s.T)
        # the provenance block of a Hartree-Fock FLEX archive
        self.assertTrue(bool(f["scf_converged"]))
        self.assertEqual(str(f["payload_kind"]), "final_state")
        g = _load(os.path.join(self.d, "green_native.npz"))
        self.assertEqual(g["green"].shape, (1, nF, nvol, n, n))
        np.testing.assert_array_equal(g["ir_freq_n"], s._ir_axF.freq_n)
        chi = _load(os.path.join(self.d, "chiq_native.npz"))
        self.assertEqual(chi["chiq_s"].shape[0], s._ir_axB.n_freq)
        np.testing.assert_array_equal(chi["ir_freq_n"], s._ir_axB.freq_n)

    def test_ir_split_archive_densified(self):
        import numpy as np
        d = tempfile.mkdtemp(prefix="flex_hf_ir_dense_")
        self.addCleanup(shutil.rmtree, d, True)
        s, gi = _hf_solver()
        path = _solve_save(s, gi, d, green="green.npz", chi0q="chi0q.npz", chiq="chiq.npz")
        f = _load(path)
        nmat, nvol, n = s.nmat, s.lattice.nvol, 2
        self.assertEqual(str(f["sigma_convention"]), "split")
        np.testing.assert_array_equal(f["freq_index"], np.arange(nmat))
        for key in _IR_META_KEYS:
            self.assertNotIn(key, f)
        # sigma_static is carried as is; only sigma_fluct is densified
        np.testing.assert_array_equal(f["sigma_static"], s.sigma_static)
        np.testing.assert_array_equal(f["sigma_fluct"],
                                      s._ir_densify(s.sigma_fluct, s._ir_axF, 1))
        self.assertEqual(f["sigma"].shape, (1, nmat, nvol, n, n))
        np.testing.assert_allclose(f["sigma"], f["sigma_static"] + f["sigma_fluct"],
                                   rtol=0, atol=1e-14)
        # densifying the total would refit the constant into the basis
        dense_total = s._ir_densify(s.sigma, s._ir_axF, 1)
        self.assertGreater(float(np.max(np.abs(dense_total - f["sigma"]))), 1e-6)
        g = _load(os.path.join(d, "green.npz"))
        np.testing.assert_array_equal(g["green"], s._ir_densify(s.green_kw, s._ir_axF, 1))
        np.testing.assert_array_equal(g["freq_index"], np.arange(nmat))
        chi = _load(os.path.join(d, "chiq.npz"))
        self.assertEqual(chi["chiq_s"].shape[0], nmat)
        np.testing.assert_array_equal(
            chi["chiq_s"], s._ir_densify_chi(s.chi_s, s._ir_axB))
        self.assertEqual(_load(os.path.join(d, "chi0q.npz"))["chi0q"].shape[0], nmat)
        # the solver keeps the node-resolved state
        self.assertEqual(s.sigma_fluct.shape[1], s._ir_axF.n_freq)

    def test_restart_same_nodes(self):
        import numpy as np
        f = _load(self.native)
        # IterationMax = 0: the final state is the seed state
        s, gi = _hf_solver(dict(_NATIVE, IterationMax=0), seed=self.native)
        with _quiet():
            s.solve(gi, self.d)
        np.testing.assert_array_equal(s.sigma_static, f["sigma_static"])
        np.testing.assert_array_equal(s.sigma_fluct, f["sigma_fluct"])
        # and the converged loop restarts at its fixed point
        s, gi = _hf_solver(_NATIVE, seed=self.native)
        with _quiet():
            s.solve(gi, self.d)
        self.assertTrue(s.scf_converged)
        self.assertLessEqual(s.scf_iterations, 3)
        np.testing.assert_allclose(s.sigma_static, f["sigma_static"], rtol=0, atol=1e-8)

    def test_restart_other_T(self):
        """A node-set-changing restart (T 0.5 -> 0.4) carries sigma_static
        bitwise -- a constant c I planted into it included -- and refits
        only sigma_fluct in the writer's basis. Fitting the total instead
        loses the constant: it is not in the span of the IR basis."""
        import numpy as np
        from hwave.solver.ir_axis import IRAxis
        f = _load(self.native)
        c = 0.37
        planted = f["sigma_static"] + c * np.eye(2)[None, None, None]
        seed = os.path.join(self.d, "planted.npz")
        np.savez(seed, **dict(f, sigma_static=planted, sigma=planted + f["sigma_fluct"]))
        s, gi = _hf_solver(dict(_NATIVE, T=0.4, IterationMax=0), seed=seed)
        with self.assertLogs("hwave.solver.flex", level="INFO") as logs:
            s.solve(gi, self.d)
        np.testing.assert_array_equal(s.sigma_static, planted)
        self.assertFalse(np.array_equal(s._ir_axF.freq_n, f["ir_freq_n"]))
        # the writer-basis fit of sigma_fluct, evaluated at the run's nodes
        ax_file = IRAxis(beta=float(f["ir_beta"]), wmax=float(f["ir_wmax"]),
                         eps=float(f["ir_tol"]), statistics="F")
        a = np.moveaxis(f["sigma_fluct"], 1, -1)
        coeffs = ax_file.fit_from_freq_points(a, f["ir_freq_n"])
        expected = np.moveaxis(ax_file.eval_to_freq_points(coeffs, s._ir_axF.freq_n), -1, 1)
        self.assertEqual(s.sigma_fluct.shape, expected.shape)
        np.testing.assert_allclose(s.sigma_fluct, expected, rtol=0, atol=1e-13)
        fit_lines = [m for m in logs.output if "writer basis" in m]
        self.assertTrue(fit_lines)
        print("restart T 0.5 -> 0.4:", fit_lines[0].split(":", 2)[-1].strip())
        # the control: the total fitted on the nodes and moved to T = 0.4
        tot = np.moveaxis(planted + f["sigma_fluct"], 1, -1)
        ct = ax_file.fit_from_freq_points(tot, f["ir_freq_n"])
        moved = np.moveaxis(ax_file.eval_to_freq_points(ct, s._ir_axF.freq_n), -1, 1)
        err_total = float(np.max(np.abs(moved - (planted + expected))))
        print("total-fit control: max |error| at the new nodes {:.3e} (c = {})".format(
            err_total, c))
        self.assertGreater(err_total, 1e-3)

    def test_plain_ir_from_split_seed(self):
        """A FLEX run without flex_hartree_fock seeded from an IR-native
        split archive on other nodes: the total seed is sigma_static plus
        the refitted sigma_fluct, not a fit of the total."""
        import numpy as np
        from hwave.solver.ir_axis import IRAxis
        f = _load(self.native)
        s, gi = _hf_solver(dict(_NATIVE, T=0.4, IterationMax=1, flex_hartree_fock=False),
                           seed=self.native)
        with _quiet():
            s.solve(gi, self.d)                   # builds the run's IR axis
        seed = s._ir_native_total_seed(gi["sigma_init"], gi["sigma_init_envelope"],
                                       gi["sigma_init_ir"], 1.0 / 0.4)
        ax_file = IRAxis(beta=float(f["ir_beta"]), wmax=float(f["ir_wmax"]),
                         eps=float(f["ir_tol"]), statistics="F")
        coeffs = ax_file.fit_from_freq_points(np.moveaxis(f["sigma_fluct"], 1, -1),
                                              f["ir_freq_n"])
        fl = np.moveaxis(ax_file.eval_to_freq_points(coeffs, s._ir_axF.freq_n), -1, 1)
        np.testing.assert_allclose(seed, f["sigma_static"] + fl, rtol=0, atol=1e-13)
        # on the writer's nodes the stored total passes through
        s2, gi2 = _hf_solver(dict(_NATIVE, IterationMax=1, flex_hartree_fock=False),
                             seed=self.native)
        with _quiet():
            s2.solve(gi2, self.d)
        same = s2._ir_native_total_seed(gi2["sigma_init"], gi2["sigma_init_envelope"],
                                        gi2["sigma_init_ir"], 2.0)
        np.testing.assert_array_equal(same, f["sigma"])

    def test_plain_ir_from_uniform_split_seed(self):
        """A FLEX run without flex_hartree_fock on the IR basis seeded from
        a uniform split archive: sigma_static (a planted c I included) is
        kept exactly and only sigma_fluct is fitted from the uniform grid;
        a fit of the total misses the constant."""
        import numpy as np
        f = _load(self.uniform)
        c = 0.37
        planted = f["sigma_static"] + c * np.eye(2)[None, None, None]
        seed = os.path.join(self.d, "uniform_planted.npz")
        np.savez(seed, **dict(f, sigma_static=planted, sigma=planted + f["sigma_fluct"]))
        s, gi = _hf_solver({"IterationMax": 1, "flex_hartree_fock": False}, seed=seed)
        with _quiet():
            s.solve(gi, self.d)                   # builds the run's IR axis
        got = s._ir_uniform_total_seed(gi["sigma_init"], gi["sigma_init_envelope"])
        axF = s._ir_axF
        fl = np.moveaxis(axF.eval_to_freq(axF.fit_from_uniform(
            np.moveaxis(f["sigma_fluct"], 1, -1), s.nmat)), -1, 1)
        np.testing.assert_array_equal(got, planted + fl)
        # the control: the total fitted from the uniform grid
        with _quiet():
            old = s._ir_sigma_init(np.array(gi["sigma_init"]))
        err = float(np.max(np.abs(old - (planted + fl))))
        print("uniform total-fit control: max |error| on the nodes {:.3e}".format(err))
        self.assertGreater(err, 1e-3)
        # a total (non-split) uniform seed is fitted as before, bitwise
        from hwave.solver import flex_hf
        env = flex_hf.SigmaSeedEnvelope(sigma=gi["sigma_init"], sigma_static=None,
                                        sigma_fluct=None, marker=None, ir_meta=None,
                                        file_name="x")
        with _quiet():
            np.testing.assert_array_equal(
                s._ir_uniform_total_seed(gi["sigma_init"], env),
                s._ir_sigma_init(np.array(gi["sigma_init"], dtype=complex)))

    def test_plain_ir_split_seed_zero_policy(self):
        """sigma_init_on_error = 'zero' on a plain IR run from a split seed
        (uniform, or IR-native on other nodes): sigma_fluct starts from zero
        and sigma_static is kept on every node, as on the Hartree-Fock run."""
        import numpy as np
        from unittest import mock
        for path, extra in ((self.uniform, {}), (self.native, dict(_NATIVE, T=0.4))):
            with self.subTest(seed=os.path.basename(path)):
                f = _load(path)
                s, gi = _hf_solver(dict(extra, IterationMax=1, flex_hartree_fock=False,
                                        sigma_init_on_error="zero"), seed=path)
                with _quiet():
                    s.solve(gi, self.d)
                with mock.patch.object(s, "_sigma_seed_residual_ok", return_value=False), \
                        self.assertLogs("hwave.solver.flex", level="WARNING") as logs:
                    if "ir_freq_n" in f:
                        got = s._ir_native_total_seed(gi["sigma_init"],
                                                      gi["sigma_init_envelope"],
                                                      gi["sigma_init_ir"], 1.0 / 0.4)
                    else:
                        got = s._ir_uniform_total_seed(gi["sigma_init"],
                                                       gi["sigma_init_envelope"])
                self.assertEqual(got.shape[1], s._ir_axF.n_freq)
                np.testing.assert_array_equal(
                    got, np.broadcast_to(f["sigma_static"], got.shape))
                self.assertTrue(any("static part (sigma_static) of the split seed is kept"
                                    in m for m in logs.output))

    def test_uniform_split_seed_on_ir(self):
        """A uniform split archive (a uniform Phase B run) seeds an IR run:
        the fluctuation part is fitted from the uniform grid, the static
        part is carried."""
        import numpy as np
        f = _load(self.uniform)
        self.assertIn("freq_index", f)
        s, gi = _hf_solver({"IterationMax": 0}, seed=self.uniform)
        with _quiet():
            s.solve(gi, self.d)
        np.testing.assert_array_equal(s.sigma_static, f["sigma_static"])
        axF = s._ir_axF
        a = np.moveaxis(f["sigma_fluct"], 1, -1)
        expected = np.moveaxis(axF.eval_to_freq(axF.fit_from_uniform(a, s.nmat)), -1, 1)
        np.testing.assert_allclose(s.sigma_fluct, expected, rtol=0, atol=1e-13)

    def test_total_seed_refused(self):
        """A total-form seed (no split) is refused on the IR Hartree-Fock
        FLEX, as on the uniform one: an IR-native and a uniform one."""
        for extra in (_NATIVE, {}):
            with self.subTest(extra=extra):
                s_p, gi = _hf_solver(dict(extra, flex_hartree_fock=False, IterationMax=3))
                path = _solve_save(s_p, gi, self.d, "total{}.npz".format(len(extra)))
                s, gi = _hf_solver(seed=path)
                with self.assertRaises(ValueError) as cm:
                    with _quiet():
                        s.solve(gi, self.d)
                self.assertIn("hwave_sigma_split", str(cm.exception))

    def test_ir_native_seed_needs_ir(self):
        # an IR-native split seed on a uniform run is refused at read_init
        s = _build(dict(_CONV, matsubara_basis="uniform"))
        with self.assertRaisesRegex(ValueError, "matsubara_basis = 'ir'"):
            with _quiet():
                s.read_init({"path_to_input": self.d, "sigma_init": "native.npz"})

    def test_failed_fit_policy(self):
        """sigma_init_on_error applies to the fit of sigma_fluct: a
        frequency-independent remainder left in the fluctuation part of a
        uniform seed is outside the IR basis. Under 'zero' the fluctuation
        part starts from zero and sigma_static is kept."""
        import numpy as np
        f = _load(self.uniform)
        bad = os.path.join(self.d, "bad_fluct.npz")
        fl = f["sigma_fluct"] + 0.5 * np.eye(2)[None, None, None]
        np.savez(bad, **dict(f, sigma_fluct=fl, sigma=f["sigma_static"] + fl))
        s, gi = _hf_solver({"IterationMax": 0, "sigma_init_on_error": "abort"}, seed=bad)
        with self.assertRaisesRegex(ValueError, "residual"):
            with _quiet():
                s.solve(gi, self.d)
        s, gi = _hf_solver({"IterationMax": 0, "sigma_init_on_error": "zero"}, seed=bad)
        with _quiet():
            s.solve(gi, self.d)
        np.testing.assert_array_equal(s.sigma_static, f["sigma_static"])
        self.assertEqual(float(np.abs(s.sigma_fluct).max()), 0.0)
        self.assertEqual(s.sigma_fluct.shape[1], s._ir_axF.n_freq)

    def test_mean_field_seed(self):
        """A mean field (trans_mod) seeds sigma_static of the IR run; the
        loop reaches the fixed point of the zero start."""
        import numpy as np
        s, gi = _hf_solver()
        nvol, norb = s.lattice.nvol, s.norb
        base = np.asarray(s.ham_info.ham_trans_q).reshape(nvol, norb, norb)
        shift = 0.5 * np.asarray(self.s0.sigma_static[0, 0])
        H = np.zeros((nvol, 2, norb, 2, norb), complex)
        H[:, 0, :, 0, :] = base + shift
        H[:, 1, :, 1, :] = base + shift
        gi["trans_mod"] = H.reshape(nvol, 2 * norb, 2 * norb)
        with _quiet():
            s.solve(gi, self.d)
        self.assertTrue(s.scf_converged)
        np.testing.assert_allclose(s.sigma_static, self.s0.sigma_static, rtol=0, atol=1e-8)
        np.testing.assert_allclose(s.mu, self.s0.mu, rtol=0, atol=1e-8)

    def test_sigma_split_cli_ir(self):
        """hwave_sigma_split converts an IR-native total archive: the split
        is taken node by node and the IR metadata is kept; the result seeds
        an IR Hartree-Fock run on the same nodes unchanged."""
        import numpy as np
        from hwave import sigma_split
        d = tempfile.mkdtemp(prefix="flex_hf_ir_cli_")
        self.addCleanup(shutil.rmtree, d, True)
        s_p, gi = _hf_solver(dict(_NATIVE, flex_hartree_fock=False, IterationMax=3))
        total = _solve_save(s_p, gi, d, "total.npz")
        out = os.path.join(d, "split.npz")
        with _quiet():
            self.assertEqual(sigma_split.main([total, out, "--zero-static"]), 0)
        t, f = _load(total), _load(out)
        self.assertEqual(str(f["sigma_convention"]), "split")
        for key in _IR_META_KEYS:
            np.testing.assert_array_equal(f[key], t[key])
        self.assertNotIn("freq_index", f)
        np.testing.assert_array_equal(f["sigma_static"], np.zeros_like(f["sigma_static"]))
        s, gi = _hf_solver(dict(_NATIVE, IterationMax=0), seed=out)
        with _quiet():
            s.solve(gi, d)
        np.testing.assert_array_equal(s.sigma_static, f["sigma_static"])
        np.testing.assert_array_equal(s.sigma_fluct, f["sigma_fluct"])
        # a split archive is not converted again
        with _quiet():
            self.assertEqual(sigma_split.main([self.native, os.path.join(d, "x.npz"),
                                               "--zero-static"]), 1)


@unittest.skipUnless(_HAVE_SPARSE_IR, "sparse-ir not installed")
class TestIrHfTsweep(unittest.TestCase):
    """hwave_tsweep chains IR Hartree-Fock FLEX rungs through their split
    archives (IR-native or densified) and resumes such a sweep."""

    def _base(self, d, extra):
        for f in ("geom.dat", "transfer.dat", "coulombintra.dat", "coulombinter.dat"):
            shutil.copy(os.path.join(_IN, f), os.path.join(d, f))
        par = {"T": 0.5, "filling": 0.5, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
               "Nmat": 32, "IterationMax": 60, "EPS": 8, "ir_wmax": 10.0,
               "mixing_scheme": "anderson", "Flex_Hartree_Fock": True,
               "Matsubara_Basis": "IR"}
        par.update(extra)
        base = _run_input(d, par, {"Geometry": "geom.dat", "Transfer": "transfer.dat",
                                   "CoulombIntra": "coulombintra.dat",
                                   "CoulombInter": "coulombinter.dat"})
        base["continuation"] = {"temperatures": [0.5, 0.4], "output_dir": "sweep",
                                "run_eliashberg": False, "warm_start": True,
                                "seed_gap": False, "summary_file": "summary.dat"}
        return base

    def test_tsweep_ir_hf_resume(self):
        import numpy as np
        import hwave.tsweep as ts
        for extra in (_NATIVE, {}):
            with self.subTest(extra=extra):
                d = tempfile.mkdtemp(prefix="flex_hf_ir_ts_")
                self.addCleanup(shutil.rmtree, d, True)
                base = self._base(d, extra)
                with self.assertLogs("hwave.solver.flex", level="INFO") as logs:
                    rows = ts.run(copy.deepcopy(base), base_dir=d)
                self.assertEqual([r["status"] for r in rows], ["ok", "ok"])
                self.assertEqual(sum("warm-starting the Phase B loop" in m
                                     for m in logs.output), 1)
                rung1 = os.path.join(d, "sweep", "001_T0.4", "output", "sigma.npz")
                first = _load(rung1)
                self.assertEqual(str(first["sigma_convention"]), "split")
                self.assertEqual("ir_freq_n" in first, bool(extra))
                # an interrupted sweep: rung 1's archive is lost; the resume
                # reruns rung 1 from rung 0's archive and reaches the same state
                os.remove(rung1)
                with self.assertLogs("hwave.solver.flex", level="INFO") as logs:
                    rows = ts.run(copy.deepcopy(base), base_dir=d, resume=True)
                self.assertEqual([r["status"] for r in rows], ["ok", "ok"])
                self.assertEqual(sum("warm-starting the Phase B loop" in m
                                     for m in logs.output), 1)
                again = _load(rung1)
                np.testing.assert_allclose(again["sigma_static"], first["sigma_static"],
                                           rtol=0, atol=1e-12)


_RPA_IN = os.path.join(_HERE, "rpa", "input")
#: the one-orbital Hubbard model with a nearest-neighbour V (U = 4, V = 1)
_UV_INTER = {"Geometry": "geom.dat", "Transfer": "transfer.dat",
             "CoulombIntra": "coulombintra.dat", "CoulombInter": "coulombinter.dat"}
_E2E_T, _E2E_FILLING, _E2E_NMAT = 0.5, 0.45, 128
_E2E_IR = {"matsubara_basis": "ir", "ir_wmax": 10.0, "ir_tol": 1.0e-10}


def _e2e_flex(out, extra):
    """A converged Hartree-Fock FLEX run of the U-V model written to ``out``."""
    import hwave.solver.flex as flex_mod
    inter = dict(_UV_INTER, path_to_input=_RPA_IN)
    r = read_input_k.QLMSkInput({"path_to_input": _RPA_IN, "interaction": inter})
    gi = r.get_param("green")
    par = {"T": _E2E_T, "filling": _E2E_FILLING, "CellShape": [4, 4, 1],
           "SubShape": [1, 1, 1], "Nmat": _E2E_NMAT, "IterationMax": 400, "Mix": 0.3,
           "EPS": 10, "mixing_scheme": "linear", "flex_hartree_fock": True,
           "longitudinal_bond_channels": False}
    par.update(extra)
    info = {"mode": "FLEX", "param": par, "enable_spin_orbital": False,
            "calc_scheme": "general"}
    os.makedirs(out, exist_ok=True)
    with _quiet():
        s = flex_mod.FLEX(r.get_param("ham"), {}, info)
        s.solve(gi, out)
        s.save_results({"path_to_output": out, "chiq_s": "chiq_s.npz",
                        "chiq_c": "chiq_c.npz", "green": "green.npz",
                        "sigma": "sigma.npz"}, gi)
    return s


def _e2e_sc(out, nmat, eli_extra):
    """The leading eigenvalue of dynamic hwave_sc (chi0q_mode = "flex") on
    the FLEX outputs in ``out``."""
    from hwave.solver.eliashberg import dynamic as ed
    eli = {"chi0q_mode": "flex", "frequency": "dynamic", "solver_mode": "eigenvalue",
           "num_eigenvalues": 4}
    eli.update(eli_extra)
    inp = {"mode": {"param": {"T": _E2E_T, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
                              "Nmat": nmat, "filling": _E2E_FILLING}},
           "file": {"input": {"interaction": dict(_UV_INTER, path_to_input=_RPA_IN)},
                    "output": {"path_to_output": out}},
           "eliashberg": eli}
    with _quiet():
        return float(ed.solve_dynamic(inp))


@unittest.skipUnless(_HAVE_SPARSE_IR, "sparse-ir not installed")
class TestIrHfThenEliashberg(unittest.TestCase):
    """The chain FLEX (Phase B on the IR basis) -> dynamic hwave_sc.

    Model: one-orbital square lattice 4 x 4, U = 4, nearest-neighbour V = 1,
    T = 0.5, filling 0.45 (so sigma_static carries a k-dependent Fock part).
    Measured leading eigenvalues (linear mixing, EPS 1e-10):

    ==========================================  =================
    chain                                       lambda
    ==========================================  =================
    IR Phase B (wmax 10, tol 1e-10) -> sc IR    0.0401672736
    same, densified files -> sc uniform         0.0401672722
    same, IR-native files -> sc IR (same basis) 0.0401672722
    uniform Phase B Nmat 128 -> sc uniform      0.0395873322
    uniform Phase B Nmat 256 -> sc uniform      0.0398876670
    uniform Phase B Nmat 512 -> sc uniform      0.0400306409
    Richardson 2 X(512) - X(256)                0.0401736148
    ==========================================  =================

    The uniform chain converges as O(1/Nmat) (differences to the IR chain
    5.8e-4, 2.8e-4, 1.4e-4); its Richardson value is 6.3e-6 from the IR
    chain. The tolerance (5e-5) sits above that residual and well below
    the single-Nmat gaps.

    The IR-native files need the FLEX run's ir_wmax and ir_tol in
    [eliashberg]: hwave_sc's own default basis has more coefficients than
    the stored nodes.
    """

    def test_ir_hf_then_hwave_sc_dynamic(self):
        import math
        d = tempfile.mkdtemp(prefix="flex_hf_ir_sc_")
        self.addCleanup(shutil.rmtree, d, True)
        out_ir = os.path.join(d, "ir")
        s = _e2e_flex(out_ir, _E2E_IR)
        self.assertTrue(s.scf_converged and s._phase_b_ir)
        lam_ir = _e2e_sc(out_ir, _E2E_NMAT, {"matsubara_basis": "ir"})
        self.assertTrue(math.isfinite(lam_ir))
        self.assertGreater(lam_ir, 0.0)
        # the densified files also feed the uniform-grid kernel
        lam_ir_u = _e2e_sc(out_ir, _E2E_NMAT, {})
        self.assertAlmostEqual(lam_ir_u, lam_ir, delta=1e-7)
        # the IR-native files (write_densified = false) give the same answer
        out_nat = os.path.join(d, "native")
        _e2e_flex(out_nat, dict(_E2E_IR, write_densified=False))
        lam_nat = _e2e_sc(out_nat, _E2E_NMAT, {"matsubara_basis": "ir", "ir_wmax": 10.0,
                                              "ir_tol": 1.0e-10})
        self.assertAlmostEqual(lam_nat, lam_ir, delta=1e-7)
        # the uniform Phase B chain at Nmat 256 and 512, extrapolated
        lam_u = []
        for nmat in (2 * _E2E_NMAT, 4 * _E2E_NMAT):
            out = os.path.join(d, "u{}".format(nmat))
            su = _e2e_flex(out, {"Nmat": nmat})
            self.assertTrue(su.scf_converged)
            lam_u.append(_e2e_sc(out, nmat, {}))
        lam_rich = 2 * lam_u[1] - lam_u[0]
        print("IR Phase B -> hwave_sc: lambda {:.10f}; uniform chain 256/512 "
              "{:.10f} {:.10f}, Richardson {:.10f} (diff {:.2e})".format(
                  lam_ir, lam_u[0], lam_u[1], lam_rich, lam_ir - lam_rich))
        self.assertLess(abs(lam_ir - lam_rich), 5e-5)
        # the single uniform runs approach the IR value from one side
        self.assertLess(abs(lam_ir - lam_u[1]), abs(lam_ir - lam_u[0]))


if __name__ == "__main__":
    unittest.main()
