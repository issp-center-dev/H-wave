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

    def test_accepted_run_solves_and_refuses_to_save(self):
        # the IR loop runs through hwave.qlms.run; until the IR split archive
        # exists, saving the result is refused before any file is written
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
        msg = str(cm.exception)
        self.assertIn("matsubara_basis", msg)
        self.assertIn("output", msg)
        out = os.path.join(d, "output")
        self.assertEqual(os.listdir(out) if os.path.isdir(out) else [], [])

    def test_sigma_init_refused(self):
        # restarting an IR Hartree-Fock FLEX run from a sigma_init file is
        # not available yet: refused before the loop, not silently misread
        s = _build(_ISSUE_PARAM)
        gi = {"sigma_init": None}
        import numpy as np
        gi["sigma_init"] = np.zeros((1, 32, 16, 2, 2), dtype=complex)
        with _quiet():
            with self.assertRaises(NotImplementedError) as cm:
                s.solve(gi, tempfile.gettempdir())
        self.assertIn("sigma_init", str(cm.exception))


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
    and the per-spin occupations 1e-5, sigma_static 1e-4) sit above it.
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
        self.assertLess(d_sigma, 1e-4)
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


if __name__ == "__main__":
    unittest.main()
