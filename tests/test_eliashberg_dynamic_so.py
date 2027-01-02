"""The spin-orbital dynamic Eliashberg solver (``[mode] enable_spin_orbital``
with ``[eliashberg] frequency = "dynamic"``, issue #284).

The gap ``Delta_AB(k, i w_n)`` is solved on the fermion-antisymmetric space
``Delta_AB(k, i w_n) = -Delta_BA(-k, -i w_n)`` (``-i w_n`` is the index
``Nmat - 1 - n``) as ``E^dagger K E``, with ``K`` the frequency-resolved
kernel of the non-spin-orbital dynamic solver at ``nd = 2 N`` spin-orbitals
and the spin-orbital pairing vertex at every bosonic frequency.

* ``TestKernelAgainstValidatedKernel``: the production operator equals the
  ``BondPairKernel`` application that ``tests/test_so_pairing_ed.py``
  validates against exact diagonalization with spin-orbit coupling, on the
  ``L = 3`` model of that test (free Green function in the fast gate; the
  exact interacting one in the heavy test).
* ``TestSU2Limit``: with spin-independent hopping and a rotation-invariant
  interaction the spectrum on the antisymmetric space is every non-spin-orbital
  dynamic singlet eigenvalue once and every triplet eigenvalue three times
  (both in their combined-parity sectors, i.e. even and odd frequency), and
  nothing else.
* ``TestStaticLimit``: a frequency-independent vertex reproduces the
  spectrum of the static spin-orbital solver (#269, ``g2_tail = false``), with
  frequency-flat gaps.
* ``TestFlexMode`` / ``TestCalcMode``: the public entry reads the archives
  of a spin-orbital FLEX run (every bosonic frequency, the vertex
  consistency checked at every one of them) or computes the spinful bubble,
  and its eigenvalues equal an independent dense construction.
* ``TestIRBasis``: ``matsubara_basis = "ir"`` against the uniform grid and the
  non-spin-orbital IR kernel; seeds, outputs and memory estimate.
* ``TestOutputs``: every output gap is fermion-antisymmetric to round-off;
  the eigenvalue.dat / gap.dat / gap_dynamic.npz schema and weights.
* ``TestRefusals``: each unsupported combination is refused through the
  public entry, with the key named, before any output.
* ``TestGPU``: host and device operators agree (skipped without CuPy).
"""
import contextlib
import logging
import os
import re
import shutil
import tempfile
import types
import unittest
from unittest import mock

import numpy as np

import hwave.sc as sc
from hwave.solver.eliashberg import vertex as sc_vertex
from hwave.solver.eliashberg import kernel as sc_kernel
from hwave.solver.eliashberg import bond as sc_bond
from hwave.solver.eliashberg import so_solve as sc_so
from hwave.solver.eliashberg import io as sc_io
from hwave.solver.eliashberg import eigen as sc_eigen
from hwave.solver import bubble, so_pairing
from hwave.solver.eliashberg import dynamic as dyn
from hwave.solver.eliashberg import dynamic_so as dso
from hwave.solver.so_pairing import so_pairing_vertex, so_pairing_vertex_parts
from tests.gpu_requirement import skip_unless_gpu
from tests.heavy_tests import heavy
from tests.solver_checks import solver_checks_only
import tests.test_sc_spin_orbital as S
import tests.test_so_pairing_ed as E
import tests.test_so_pairing_vertex as T

try:
    import sparse_ir  # noqa: F401
    _HAVE_SPARSE_IR = True
except ImportError:
    _HAVE_SPARSE_IR = False


@contextlib.contextmanager
def _quiet():
    prev = logging.root.manager.disable
    logging.disable(logging.WARNING)
    try:
        yield
    finally:
        logging.disable(prev)


def _dense(A, n):
    return np.asarray(A.matmat(np.eye(n, dtype=complex)))


def _reduced_dense(A, basis):
    return _dense(basis.reduce(A), basis.dim)


def _multiset_match(want, got, atol):
    """Largest distance of a greedy one-to-one matching of ``got`` onto
    ``want`` (``inf`` when the sizes differ)."""
    want, got = list(np.asarray(want)), list(np.asarray(got))
    if len(want) != len(got):
        return float("inf")
    worst = 0.0
    for w in sorted(want, key=lambda z: (-z.real, z.imag)):
        j = int(np.argmin([abs(w - g) for g in got]))
        worst = max(worst, abs(w - got[j]))
        got.pop(j)
    return worst


def _bubble_w(g, beta):
    """The general bubble at every bosonic frequency, ``(nmat, nvol, nd^2,
    nd^2)``, of a Green function in the sc layout."""
    nd = g.shape[0]
    shape = g.shape[2:5]
    nvol = int(np.prod(shape))
    gk = g.reshape(nd, nd, nvol, g.shape[-1]).transpose(3, 2, 0, 1)[None].copy()
    c = bubble.dense_bubble(gk, None, beta, spatial_shape=shape, scheme="general")[0]
    return c.reshape(c.shape[0], nvol, nd * nd, nd * nd)


def _rpa(chi0_w, gam):
    nd2 = gam.shape[-1]
    eye = np.eye(nd2)[None]
    return np.stack([np.linalg.solve(eye + c @ gam, c) for c in chi0_w])


# ---------------------------------------------------------------------------
# the production operator against the ED-validated kernel
# ---------------------------------------------------------------------------

def _free_green_ed_model(nmat):
    """The free Green function of the ``L = 3`` spin-mixing chain of
    ``tests/test_so_pairing_ed.py`` (its ``TRANSFER`` and ``SOC`` rows), in
    the sc layout ``(ND, ND, L, 1, 1, nmat)``."""
    L, NP_, ND_ = E.L, E.NP, E.ND
    k = 2 * np.pi * np.arange(L) / L
    h = np.zeros((L, ND_, ND_), complex)
    for (r, a, b), t in E.TRANSFER.items():
        for s in range(2):
            h[:, s * NP_ + a, s * NP_ + b] += t * np.exp(1j * k * r)
    for (r, a, b), v in E.SOC.items():
        h[:, a, NP_ + b] += v * np.exp(1j * k * r)
        h[:, NP_ + b, a] += np.conj(v) * np.exp(-1j * k * r)
    wn = (2 * np.arange(nmat) + 1 - nmat) * np.pi / E.BETA
    g = np.empty((ND_, ND_, L, 1, 1, nmat), complex)
    for i, w in enumerate(wn):
        g[:, :, :, 0, 0, i] = np.linalg.inv(
            (1j * w + E.MU) * np.eye(ND_)[None] - h).transpose(1, 2, 0)
    return g


class TestKernelAgainstValidatedKernel(unittest.TestCase):
    """``tests/test_so_pairing_ed.py`` validates ``_kernel`` (the
    ``BondPairKernel`` fed with ``so_pairing_vertex_parts`` at every bosonic
    frequency, read at ``+q`` and ``+nu``) against exact diagonalization with
    spin-orbit coupling at first and second order. The production operator of
    the spin-orbital dynamic solver applied to the same inputs is that kernel
    to round-off -- on general gaps and on the antisymmetric space the
    solver iterates."""

    NMAT = 16

    def _compare(self, g, lam):
        nmat = g.shape[-1]
        gam = lam * E._gamma_onsite()
        chi_w = _bubble_w(g, E.BETA)
        A, basis = dso.build_operator(gam, chi_w, g, E.BETA)
        K = E._kernel(g, lam, nmat)
        # non-vacuity: spin mixing in G and a sizeable fluctuation term
        self.assertGreater(np.linalg.norm(g[:E.NP, E.NP:]), 1e-1 * np.linalg.norm(g))
        _, V_fl = so_pairing_vertex_parts(gam, chi_w[nmat // 2 + 1], E.ND,
                                          (E.L, 1, 1))
        V_b, _ = so_pairing_vertex_parts(gam, chi_w[0], E.ND, (E.L, 1, 1))
        # V_fluct / V_bare grows as lam (measured 0.14 for the free G at lam = 1)
        self.assertGreater(np.abs(V_fl).max(), 1e-3 * lam * np.abs(V_b).max())
        rng = np.random.default_rng(5)
        for _ in range(3):
            x = rng.standard_normal(basis.n) + 1j * rng.standard_normal(basis.n)
            want = K.matvec(x)
            got = A.matvec(x)
            self.assertLess(np.linalg.norm(got - want), 1e-13 * np.linalg.norm(want))
            # what the solver iterates: E^dagger K E, mapped back = P K on range(P)
            c = basis.to_reduced(x)
            red = basis.to_full(basis.reduce(A).matvec(c)).reshape(basis.shape)
            y = K.matvec(basis.to_full(c)).reshape(basis.shape)
            ref = dso.antisymmetrize(y)
            self.assertLess(np.linalg.norm(red - ref), 1e-13 * np.linalg.norm(ref))
            # the ED test's own projection is the same map
            ref_ed = E._antisym(y[:, :, :, 0, 0, :])
            np.testing.assert_allclose(ref[:, :, :, 0, 0, :], ref_ed, rtol=0,
                                       atol=1e-15 * np.abs(ref_ed).max())

    def test_free_green_function(self):
        self._compare(_free_green_ed_model(self.NMAT), 1.0)

    @heavy
    def test_exact_interacting_green_function(self):
        g = E._green_sc(E._ed(E.H)[1], self.NMAT)
        self._compare(g, E.H)


# ---------------------------------------------------------------------------
# SU(2) limit and static limit (dense, on the chain of test_so_pairing_vertex)
# ---------------------------------------------------------------------------

_NMAT_DENSE = 16
_WN_DENSE = (2 * np.arange(_NMAT_DENSE) + 1 - _NMAT_DENSE) * np.pi / T.BETA
_SU2_DECL_TYPES = (("CoulombIntra", 1.2), ("CoulombInter", 0.6), ("Hund", 0.25),
                   ("Exchange", 0.25), ("PairHop", 0.2))


def _green_chain(h):
    n = h.shape[1]
    g = np.empty((n, n, T.NX, 1, 1, _NMAT_DENSE), complex)
    for i, w in enumerate(_WN_DENSE):
        g[:, :, :, 0, 0, i] = np.linalg.inv(
            (1j * w + T.MU) * np.eye(n)[None] - h).transpose(1, 2, 0)
    return g


def _su2_decl():
    decl = {}
    for t, v in _SU2_DECL_TYPES:
        decl.update(T._onsite_decl(t, v))
    return decl


class TestSU2Limit(unittest.TestCase):
    """Spin-independent hopping, a rotation-invariant interaction set: the
    spectrum of ``E^dagger K E`` is the non-spin-orbital dynamic singlet
    spectrum once and the triplet spectrum three times, each restricted to its
    combined-parity sector ``Delta_ab(k, w_n) = +/- Delta_ba(-k, -w_n)``
    (which contains both frequency parities), and no extra mode."""

    def test_spectrum_is_singlet_once_and_triplet_three_times(self):
        decl = _su2_decl()
        gam = T._gamma(decl)
        h = T._h_orbital()
        g = _green_chain(h)
        np_, nd = T.NP, T.ND
        hso = np.zeros((T.NX, nd, nd), complex)
        hso[:, :np_, :np_] = h
        hso[:, np_:, np_:] = h
        gso = _green_chain(hso)
        # non-spin-orbital side: the general RPA vertex per bosonic index
        chi0 = _bubble_w(g, T.BETA).reshape(_NMAT_DENSE, T.NX, np_, np_, np_, np_)
        chi0q = np.ascontiguousarray(chi0.transpose(2, 3, 4, 5, 1, 0)).reshape(
            np_, np_, np_, np_, T.NX, 1, 1, _NMAT_DENSE)
        kx = 2 * np.pi * np.arange(T.NX) / T.NX
        inter_k = sc_vertex._build_interaction_k(kx, np.zeros(1), np.zeros(1), decl, np_)
        G2n = dyn.calc_g2_dynamic(g, T.BETA)
        nshape = (np_, np_, T.NX, 1, 1, _NMAT_DENSE)
        nn = int(np.prod(nshape))
        want = []
        for eta, s, mult in (("singlet", 1.0, 1), ("triplet", -1.0, 3)):
            with _quiet():
                Vn = np.stack([sc_vertex._compute_vertices_general(
                    chi0q, inter_k, np_, T.NX, 1, 1, _NMAT_DENSE, pairing_type=eta,
                    static_index=m) for m in range(_NMAT_DENSE)], axis=-1)
            I = np.eye(nn, dtype=complex)
            Kn = np.stack([dyn.eliashberg_kernel_dynamic(
                Vn, G2n, I[:, j].reshape(nshape), np_, T.BETA).ravel()
                for j in range(nn)], axis=1)
            Pn = np.stack([dyn._project_combined_parity_dynamic(
                I[:, j].reshape(nshape), s).ravel() for j in range(nn)], axis=1)
            w, U = np.linalg.eigh(0.5 * (Pn + Pn.conj().T))
            Q = U[:, w > 0.5]
            self.assertLess(np.linalg.norm(Kn @ Pn - Pn @ Kn), 1e-12 * np.linalg.norm(Kn))
            want += [np.linalg.eigvals(Q.conj().T @ Kn @ Q)] * mult
        want = np.concatenate(want)
        # spin-orbital side: the production operator
        chi_w = _rpa(_bubble_w(gso, T.BETA), gam[0])
        A, basis = dso.build_operator(gam, chi_w, gso, T.BETA)
        self.assertEqual(basis.n_self, 0)
        got = np.linalg.eigvals(_reduced_dense(A, basis))
        scale = np.abs(want).max()
        self.assertGreater(scale, 1e-2)
        self.assertEqual(len(got), len(want))
        self.assertLess(_multiset_match(want, got, 0), 1e-11 * scale)
        # the leading SO eigenvalue is a (threefold) triplet here
        lead = got[np.argmax(got.real)]
        self.assertEqual(int(np.sum(np.abs(got - lead) < 1e-10 * scale)), 3)


class TestStaticLimit(unittest.TestCase):
    """A frequency-independent susceptibility (the zero-frequency one at every
    bosonic index) gives a frequency-flat vertex, ``V(tau) = V delta(tau)``:
    the nonzero spectrum on the dynamic antisymmetric space is the spectrum of
    the static spin-orbital solver (#269) with ``g2_tail = false``, and those
    eigenvectors are frequency-flat (pure even frequency)."""

    def test_static_spectrum(self):
        decl = _su2_decl()
        gam = T._gamma(decl)
        gso = _green_chain(T._h_spin_orbital(0.3))
        nd = T.ND
        chi_s = _rpa(_bubble_w(gso, T.BETA)[_NMAT_DENSE // 2][None], gam[0])[0]
        chi_flat = np.broadcast_to(chi_s, (_NMAT_DENSE,) + chi_s.shape).copy()
        A, basis = dso.build_operator(gam, chi_flat, gso, T.BETA)
        vals, vecs = np.linalg.eig(_reduced_dense(A, basis))
        # static spin-orbital solver (production operator, #269)
        Vs = so_pairing_vertex(gam, chi_s, nd, (T.NX, 1, 1))
        G2s = sc_kernel._calc_g2(gso, T.BETA, tail=False)
        Ks, _ = sc_kernel._make_kernel_operator(Vs, G2s, nd, T.NX, 1, 1)
        sbasis = sc_eigen._SOAntisymmetricBasis((nd, nd, T.NX, 1, 1))
        with _quiet():
            svals, _ = sc_so._so_solve_eigenvalue(Ks, sbasis, sbasis.dim, "arnoldi")
        scale = np.abs(svals).max()
        snz = svals[np.abs(svals) > 1e-10 * scale]
        dnz = np.abs(vals) > 1e-10 * scale
        self.assertGreater(len(snz), 10)
        self.assertLess(_multiset_match(snz, vals[dnz], 0), 1e-12 * scale)
        for i in np.where(dnz)[0]:
            gap = basis.to_full(vecs[:, i]).reshape(basis.shape)
            w = dso.gap_weights(gap, T.NP)
            self.assertLess(w["parity"][1], 1e-18)
            self.assertLess(np.abs(gap - gap[..., :1]).max(), 1e-10)


# ---------------------------------------------------------------------------
# the public entry
# ---------------------------------------------------------------------------

_NMAT_E2E = 8


def _failing_largest_real():
    """Patches making ARPACK's which='LR' solve fail and the dense fallback
    unavailable (its size limit below every operator), so the eigenvalue
    solver must report its NaN sentinel."""
    import scipy.sparse.linalg as spl
    real_eigs = sc_eigen.eigs

    def eigs(A, k=6, which="LM", **kw):
        if which == "LR":
            raise spl.ArpackNoConvergence("forced", np.array([]), np.array([]))
        return real_eigs(A, k=k, which=which, **kw)
    return (mock.patch.object(sc_eigen, "eigs", eigs),
            mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1))


def _run(inp, spy_solve=True):
    """``calc_eliashberg`` with the operator, basis and eigenpairs captured."""
    cap = {}
    real_solve = sc_so._so_solve_eigenvalue
    real_green = sc_bond._build_bond_green

    def solve(A, basis, *a, **kw):
        cap["A"], cap["basis"] = A, basis
        out = real_solve(A, basis, *a, **kw)
        cap["vals"], cap["vecs"] = out
        return out

    def green(*a, **kw):
        out = real_green(*a, **kw)
        cap["green"] = np.array(out.full_sc)
        return out

    with _quiet(), mock.patch.object(sc_so, "_so_solve_eigenvalue", side_effect=solve), \
            mock.patch.object(sc_bond, "_build_bond_green", side_effect=green):
        cap["lam"] = sc.calc_eliashberg(inp)
    return cap


def _dyn_eli(**kw):
    eli = {"frequency": "dynamic", "solver_mode": "eigenvalue", "num_eigenvalues": 6}
    eli.update(kw)
    return eli


def _read_table(path):
    rows = [ln.split() for ln in open(path) if ln.strip() and not ln.startswith("#")]
    return rows[0], np.array([[float(x) for x in r] for r in rows[1:]])


class _FlexFixture(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.d = tempfile.mkdtemp(prefix="sc_so_dyn_")
        cls.files = S._write_model(cls.d, so=True, soc=0.3)
        cls.flex = S._run_flex(cls.d, cls.files, "flex", nmat=_NMAT_E2E)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.d, True)

    def _out(self, name):
        out = os.path.join(self.d, name)
        self.addCleanup(shutil.rmtree, out, True)
        return out

    def _flex_input(self, out, flex=None, files=None, **eli):
        inp = S._flex_input(self.d, files or self.files, flex or self.flex,
                            _dyn_eli(**eli), out=out)
        inp["mode"]["param"]["Nmat"] = _NMAT_E2E
        return inp


class TestFlexMode(_FlexFixture):
    """``chi0q_mode = "flex"``: the stored chiq and chi0q at every bosonic
    frequency and the stored green of a spin-orbital FLEX run."""

    def _stored(self):
        with np.load(os.path.join(self.flex, "chiq.npz")) as z:
            chiq = z["chiq"]
        with np.load(os.path.join(self.flex, "chi0q.npz")) as z:
            chi0q = z["chi0q"]
        with np.load(os.path.join(self.flex, "green.npz")) as z:
            green = z["green"][0]
        nmat, nvol = chiq.shape[:2]
        nd2 = S.ND * S.ND
        Nx, Ny, Nz = S.CELL
        g = green.reshape(nmat, Nx, Ny, Nz, S.ND, S.ND).transpose(4, 5, 1, 2, 3, 0)
        return (chiq.reshape(nmat, nvol, nd2, nd2), chi0q.reshape(nmat, nvol, nd2, nd2),
                np.ascontiguousarray(g))

    def test_uses_stored_chi_at_every_frequency(self):
        inp = self._flex_input(self._out("o1"))
        cap = _run(inp)
        chi, chi0, g = self._stored()
        # the dressed chi is far from the bubble at finite frequency too
        m = _NMAT_E2E // 2 + 2
        self.assertGreater(np.linalg.norm(chi[m] - chi0[m]) / np.linalg.norm(chi0[m]), 1e-2)
        with _quiet():
            gam = sc_so._so_rpa_vertex(inp)
        A, basis = dso.build_operator(gam, chi, g, 4.0)
        dense = np.linalg.eigvals(_reduced_dense(A, basis))
        for lam in cap["vals"]:
            k = np.argmin(np.abs(dense - lam))
            self.assertLess(abs(dense[k] - lam), 1e-10 * np.abs(dense).max())
        # the frequency dependence of chi is load bearing: chi(nu = 0) at every
        # frequency gives a different leading eigenvalue
        flat = np.broadcast_to(chi[_NMAT_E2E // 2], chi.shape).copy()
        A0, _ = dso.build_operator(gam, flat, g, 4.0)
        d0 = np.linalg.eigvals(_reduced_dense(A0, basis))
        lead = cap["vals"][0]
        self.assertGreater(np.min(np.abs(d0 - lead)), 1e-4 * abs(lead))
        prov = open(os.path.join(inp["file"]["output"]["path_to_output"],
                                 "eigenvalue.dat")).read()
        self.assertIn("flex_vertex_backward_error_max", prov)

    def test_unmarked_chi0q_companion_is_refused(self):
        """A chi0q companion that a spin-orbital FLEX run did not mark is
        refused before the green is read, as by the static solver; the marked
        original gets past the check (the green mock fires)."""
        boom = AssertionError("green read before the check")
        src = os.path.join(self.flex, "chi0q.npz")
        for tag, drop, replace, pattern in (
                ("unmarked", ("spin_orbital",), {},
                 r"chi0q\.npz' has no spin_orbital marker"),
                ("false", (), {"spin_orbital": False},
                 r"records spin_orbital = False: it was not written by a "
                 r"spin-orbital FLEX run"),
                ("malformed", (), {"spin_orbital": np.array([True])},
                 r"malformed spin_orbital")):
            bad = self._out("flex_chi0q_" + tag)
            shutil.copytree(self.flex, bad)
            S._resave(src, os.path.join(bad, "chi0q.npz"), drop, **replace)
            with self.subTest(marker=tag), _quiet(), \
                    mock.patch.object(sc_io, "_load_flex_green", side_effect=boom), \
                    self.assertRaisesRegex(ValueError, pattern):
                sc.calc_eliashberg(self._flex_input(self._out("o_" + tag), flex=bad))
        with _quiet(), mock.patch.object(sc_io, "_load_flex_green", side_effect=boom), \
                self.assertRaisesRegex(AssertionError, "green read"):
            sc.calc_eliashberg(self._flex_input(self._out("o_marked")))

    def test_zero_frequency_slice_equals_static_reader(self):
        with _quiet():
            full = sc_io._load_flex_so(self._flex_input("x"), S.ND, *S.CELL, full=True)
            stat = sc_io._load_flex_so(self._flex_input("x"), S.ND, *S.CELL)
        m0 = _NMAT_E2E // 2
        np.testing.assert_array_equal(full[0][m0], stat[0])
        np.testing.assert_array_equal(full[2][m0], stat[2])
        np.testing.assert_array_equal(full[1], stat[1])

    def test_vertex_mismatch_is_refused(self):
        """Interaction files that differ from the FLEX run's are refused (by
        the interaction fingerprint of its archives)."""
        d = tempfile.mkdtemp(prefix="sc_so_dyn_mm_")
        self.addCleanup(shutil.rmtree, d, True)
        for f in os.listdir(self.d):
            if f.endswith(".dat"):
                shutil.copy(os.path.join(self.d, f), d)
        with open(os.path.join(d, "coulombinter.dat")) as f:
            txt = f.read()
        with open(os.path.join(d, "coulombinter.dat"), "w") as f:
            f.write(txt.replace("0.500000000000", "0.550000000000"))
        inp = S._flex_input(d, self.files, self.flex, _dyn_eli(), out="o")
        inp["mode"]["param"]["Nmat"] = _NMAT_E2E
        with self.assertRaisesRegex(ValueError, "does not match this run: interaction "
                                                "differs: "):
            with _quiet():
                sc.calc_eliashberg(inp)
        self.assertFalse(os.path.exists(os.path.join(d, "o")))

    def test_mismatch_at_one_finite_frequency_is_refused(self):
        """A chiq whose zero-frequency slice is right but one finite-frequency
        slice is not (the static check alone would pass): refused, naming
        that bosonic index."""
        d = tempfile.mkdtemp(prefix="sc_so_dyn_f_")
        self.addCleanup(shutil.rmtree, d, True)
        for f in os.listdir(self.flex):
            shutil.copy(os.path.join(self.flex, f), d)
        with np.load(os.path.join(self.flex, "chiq.npz")) as z:
            chiq = np.array(z["chiq"])
        m = _NMAT_E2E // 2 + 2
        chiq[m] = chiq[m + 1]
        S._resave(os.path.join(self.flex, "chiq.npz"), os.path.join(d, "chiq.npz"),
                  chiq=chiq)
        out = self._out("o_f")
        with self.assertRaisesRegex(ValueError, r"bosonic index {}\b".format(m)):
            with _quiet():
                sc.calc_eliashberg(self._flex_input(out, flex=d))
        self.assertFalse(os.path.exists(out) and os.listdir(out))
        # the static entry on the same archive does not see it
        with _quiet():
            sc.calc_eliashberg(S._flex_input(self.d, self.files, d,
                                             {"num_eigenvalues": 2},
                                             out=self._out("o_static"),
                                             Nmat=_NMAT_E2E))

    def test_frequency_grid_mismatch_is_refused(self):
        out = self._out("o_g")
        inp = self._flex_input(out)
        inp["mode"]["param"]["Nmat"] = 2 * _NMAT_E2E
        with self.assertRaisesRegex(ValueError, "Nmat"):
            with _quiet(), mock.patch.object(
                    sc_io, "_load_flex_so", side_effect=AssertionError("loaded")):
                sc.calc_eliashberg(inp)
        self.assertFalse(os.path.exists(out) and os.listdir(out))


class TestCalcMode(_FlexFixture):
    """``chi0q_mode = "calc"``: the spinful bubble of the bare Green function
    at every bosonic frequency, resummed with Gamma."""

    def test_matches_an_independent_bubble(self):
        inp = S._input(self.d, self.files, True, _dyn_eli(chi0q_mode="calc"),
                       nmat=_NMAT_E2E, out=self._out("c1"))
        cap = _run(inp)
        g = cap["green"]
        with _quiet():
            gam = sc_so._so_rpa_vertex(inp)
        chi = _rpa(_bubble_w(g, 4.0), gam[0])
        A, basis = dso.build_operator(gam, chi, g, 4.0)
        dense = np.linalg.eigvals(_reduced_dense(A, basis))
        scale = np.abs(dense).max()
        for lam in cap["vals"]:
            self.assertLess(np.min(np.abs(dense - lam)), 1e-10 * scale)
        lead = dense[np.argmax(np.abs(dense))]
        self.assertLess(np.min(np.abs(cap["vals"] - lead)), 1e-10 * scale)

    def test_iteration_default_seed_is_random_over_frequency(self):
        out = self._out("c2")
        inp = S._input(self.d, self.files, True,
                       _dyn_eli(chi0q_mode="calc", solver_mode="iteration",
                                spectral_shift="auto", max_iter=3000,
                                convergence_tol=1e-10),
                       nmat=_NMAT_E2E, out=out)
        seen = {}
        real = sc_so._so_solve_iteration

        def spy(A, basis, sigma_init, *a, **kw):
            seen["init"] = np.array(sigma_init)
            seen["A"], seen["basis"] = A, basis
            return real(A, basis, sigma_init, *a, **kw)

        with _quiet(), mock.patch.object(sc_so, "_so_solve_iteration", side_effect=spy):
            lam = sc.calc_eliashberg(inp)
        w = dso.gap_weights(seen["init"], S.NP)
        self.assertGreater(min(w["parity"]), 0.1)        # both frequency parities
        self.assertLess(dso.antisymmetry_residual(seen["init"]), 1e-14)
        dense = np.linalg.eigvals(_reduced_dense(seen["A"], seen["basis"]))
        self.assertLess(abs(lam - dense.real.max()), 1e-6 * np.abs(dense).max())
        txt = open(os.path.join(out, "eigenvalue.dat")).read()
        self.assertIn("# init_gap = random", txt)
        self.assertIn("# eigenvalue_selection: iteration", txt)

    @solver_checks_only()
    def test_iteration_with_max_iter_zero_reports_that_no_step_ran(self):
        out = self._out("no_step")
        inp = S._input(self.d, self.files, True,
                       _dyn_eli(chi0q_mode="calc", solver_mode="iteration",
                                spectral_shift="auto", max_iter=0),
                       nmat=_NMAT_E2E, out=out)
        with self.assertLogs("qlms.eliashberg_dynamic_so", "WARNING") as log:
            self.assertTrue(np.isnan(sc.calc_eliashberg(inp)))
        text, = [m for m in log.output if "ower iteration" in m]
        self.assertIn("no power iteration ran (max_iter = 0)", text)
        self.assertIn("the gap is the initial one", text)
        self.assertNotIn("spectral_shift", text)
        txt = open(os.path.join(out, "eigenvalue.dat")).read()
        self.assertIn("no power iteration ran", txt)
        self.assertNotIn("last iterate", txt)


class TestLargestRealFailureSentinel(_FlexFixture):
    """The NaN sentinel of a failed largest-real-part solve (above the dense
    fallback size) reaches the public entry: outputs written, NaN,
    eigen_converged = false, no exception from the antisymmetry check."""

    def test_nan_and_flag_written(self):
        for shift in (5.0, "auto"):
            with self.subTest(spectral_shift=shift):
                out = self._out("lrfail_{}".format(shift))
                inp = S._input(self.d, self.files, True,
                               _dyn_eli(chi0q_mode="calc", spectral_shift=shift),
                               nmat=_NMAT_E2E, out=out)
                p1, p2 = _failing_largest_real()
                with _quiet(), p1, p2:
                    lam = sc.calc_eliashberg(inp)
                self.assertTrue(np.isnan(lam))
                txt = open(os.path.join(out, "eigenvalue.dat")).read()
                self.assertIn("# eigen_converged=false", txt)
                self.assertIn("# eigenvalue_selection: not-converged", txt)
                z = np.load(os.path.join(out, "gap_dynamic.npz"))
                self.assertEqual(str(z["eigenvalue_selection"]), "not-converged")
                self.assertIs(bool(z["eigen_converged"]), False)
                self.assertTrue(np.all(np.isfinite(z["gap"])))
                self.assertLess(dso.antisymmetry_residual(z["gap"]), 1e-12)


class TestTsweepParserOnSpinOrbitalFiles(_FlexFixture):

    def test_parsed_value_is_the_returned_leader(self):
        from hwave import tsweep
        out = self._out("tsweep_so")
        inp = S._input(self.d, self.files, True,
                       _dyn_eli(chi0q_mode="calc", spectral_shift="auto"),
                       nmat=_NMAT_E2E, out=out)
        with _quiet():
            lam = sc.calc_eliashberg(inp)
        path = os.path.join(out, "eigenvalue.dat")
        re, _im, match = tsweep.parse_leading_eig(path)
        self.assertAlmostEqual(re, lam, delta=1e-7 * max(1.0, abs(lam)))
        rows = [l.split() for l in open(path)
                if l.strip() and not l.startswith("#") and len(l.split()) >= 4]
        self.assertEqual(int(rows[0][0]), 0)
        self.assertAlmostEqual(float(rows[0][1]), lam,
                               delta=1e-7 * max(1.0, abs(lam)))
        self.assertEqual(match, 1)


class TestSeededFailureLabel(_FlexFixture):

    def test_seeded_failed_solve_is_labelled_not_converged(self):
        """A seeded run whose largest-real-part solve fails reports
        eigenvalue_selection exactly "not-converged" (not with the seed
        suffix), in eigenvalue.dat and in gap_dynamic.npz."""
        out1 = self._out("seedsrc")
        S_in = S._input(self.d, self.files, True,
                        _dyn_eli(chi0q_mode="calc", spectral_shift="auto"),
                        nmat=_NMAT_E2E, out=out1)
        with _quiet():
            sc.calc_eliashberg(S_in)
        seed = os.path.join(out1, "gap_dynamic.npz")
        out = self._out("seedfail")
        inp = S._input(self.d, self.files, True,
                       _dyn_eli(chi0q_mode="calc", spectral_shift=5.0,
                                seed_eigenvector=seed),
                       nmat=_NMAT_E2E, out=out)
        p1, p2 = _failing_largest_real()
        with _quiet(), p1, p2:
            lam = sc.calc_eliashberg(inp)
        self.assertTrue(np.isnan(lam))
        txt = open(os.path.join(out, "eigenvalue.dat")).read()
        self.assertIn("# eigenvalue_selection: not-converged\n", txt)
        z = np.load(os.path.join(out, "gap_dynamic.npz"))
        self.assertEqual(str(z["eigenvalue_selection"]), "not-converged")


class TestLMRetry(_FlexFixture):
    """which='LM' without a shift can miss the physical leading eigenvalue
    when large repulsive eigenvalues (which grow with Nmat) fill the
    num_eigenvalues largest-|lambda| set. On this model at Nmat = 32 the four
    largest |lambda| are all negative; as the non-spin-orbital dynamic solver
    does, the run re-solves once with spectral_shift = "auto" and reports the
    positive leading eigenvalue."""

    NMAT = 32

    def _run32(self, out):
        inp = S._input(self.d, self.files, True,
                       _dyn_eli(chi0q_mode="calc", num_eigenvalues=4),
                       nmat=self.NMAT, out=out)
        return _run(inp)

    def _check(self, cap, out, ref):
        self.assertGreater(ref, 0.0)
        self.assertGreater(cap["lam"], 0.0)
        self.assertLess(abs(cap["lam"] - ref), 1e-8 * abs(ref))
        txt = open(os.path.join(out, "eigenvalue.dat")).read()
        self.assertIn("# eigenvalue_selection: LR_retry", txt)
        self.assertIn("second solve with spectral_shift='auto'", txt)

    def test_retry_finds_the_positive_leading_eigenvalue(self):
        from scipy.sparse.linalg import eigs
        out = self._out("lm32")
        cap = self._run32(out)
        red = cap["basis"].reduce(cap["A"])
        # independent of the solver path: the 4 largest |lambda| are negative,
        # the largest real part is positive
        lm = eigs(red, k=4, which="LM", return_eigenvectors=False, tol=1e-12)
        self.assertTrue(np.all(lm.real < 0))
        lr = eigs(red, k=6, which="LR", return_eigenvectors=False, tol=1e-12)
        self._check(cap, out, float(lr.real.max()))

    def test_seeded_run_reports_the_same_positive_leader(self):
        """Issue #392: a seeded run (seed_eigenvector) gets the same
        largest-real re-solve; the seed is only the ARPACK start vector and
        does not select the eigenvalue. The seed is a negative which='LM'
        eigenvector of this model, so ordering by its overlap would report a
        negative leader."""
        out = self._out("lm32ref")
        ref = self._run32(out)
        from scipy.sparse.linalg import eigs
        red = ref["basis"].reduce(ref["A"])
        lm_vals, lm_vecs = eigs(red, k=4, which="LM", tol=1e-12)
        self.assertTrue(np.all(lm_vals.real < 0))
        seed_gap = ref["basis"].to_full(lm_vecs[:, 0]).reshape(ref["basis"].shape)
        z = dict(np.load(os.path.join(out, "gap_dynamic.npz")))
        z["gap"] = seed_gap
        seed_dir = self._out("lm32seed")
        os.makedirs(seed_dir, exist_ok=True)
        seed = os.path.join(seed_dir, "seed.npz")
        np.savez(seed, **z)
        out2 = self._out("lm32seeded")
        inp = S._input(self.d, self.files, True,
                       _dyn_eli(chi0q_mode="calc", num_eigenvalues=4,
                                seed_eigenvector=seed),
                       nmat=self.NMAT, out=out2)
        cap = _run(inp)
        self._check(cap, out2, ref["lam"])

    def test_retry_at_num_eigenvalues_dim_minus_one(self):
        """At num_eigenvalues = dim - 1 the dense branch used to keep only the
        dim - 1 largest-magnitude eigenpairs: spectrum [-10, -9, -8, +1]
        (dim = 4, num_eigenvalues = 3) returned only negative values. It now
        keeps the dim - 1 largest REAL parts of the complete dense spectrum,
        so +1 is reported directly, labelled dense-LR (no retry needed)."""
        from scipy.sparse.linalg import LinearOperator
        rng = np.random.default_rng(8)
        Q, _ = np.linalg.qr(rng.standard_normal((4, 4)))
        M = Q @ np.diag([-10.0, -9.0, -8.0, 1.0]) @ Q.T
        red = LinearOperator((4, 4), matvec=lambda c: M @ np.asarray(c).ravel(),
                             matmat=lambda C: M @ np.asarray(C), dtype=complex)
        out = self._out("dimm1")
        inp = S._input(self.d, self.files, True,
                       _dyn_eli(chi0q_mode="calc", num_eigenvalues=3),
                       nmat=_NMAT_E2E, out=out)
        real_init = sc_eigen._SOAntisymmetricBasis.__init__

        def init(self_, shape, reverse=None):
            real_init(self_, shape, reverse=reverse)
            if reverse is not None:      # the dynamic basis: a 4-dim stand-in
                self_.dim = 4
                self_.rep, self_.rep_partner = self_.rep[:4], self_.rep_partner[:4]

        with mock.patch.object(sc_eigen._SOAntisymmetricBasis, "__init__", init), \
                mock.patch.object(sc_eigen._SOAntisymmetricBasis, "reduce",
                                  lambda self_, A: red):
            with _quiet():
                lam = sc.calc_eliashberg(inp)
        self.assertAlmostEqual(lam, 1.0, places=10)
        txt = open(os.path.join(out, "eigenvalue.dat")).read()
        self.assertIn("# eigenvalue_selection: dense-LR", txt)

    @heavy
    def test_retry_matches_the_dense_reduced_spectrum(self):
        out = self._out("lm32d")
        cap = self._run32(out)
        dense = np.linalg.eigvals(_reduced_dense(cap["A"], cap["basis"]))
        lead = dense[np.argmax(dense.real)]
        # not among the num_eigenvalues = 4 largest in magnitude
        self.assertGreaterEqual(int(np.sum(np.abs(dense) > abs(lead) * (1 + 1e-9))), 4)
        self._check(cap, out, float(lead.real))


class TestOutputs(_FlexFixture):

    def test_schema_weights_and_antisymmetry(self):
        out = self._out("w")
        inp = self._flex_input(out, num_eigenvalues=8)
        gaps = []
        real = dso.gap_weights

        def spy(gap, n):
            gaps.append(np.array(gap))
            return real(gap, n)

        with mock.patch.object(dso, "gap_weights", side_effect=spy):
            cap = _run(inp)
        # every gap the solver produced (8 eigenvectors + the written one)
        self.assertGreaterEqual(len(gaps), 9)
        for g in gaps:
            R = dyn._reverse_kw_and_orbital(g)
            self.assertLess(np.linalg.norm(g + R), 1e-13 * np.linalg.norm(g))
        z = np.load(os.path.join(out, "gap_dynamic.npz"))
        gap = z["gap"]
        nd, (Nx, Ny, Nz) = S.ND, S.CELL
        self.assertEqual(gap.shape, (nd, nd, Nx, Ny, Nz, _NMAT_E2E))
        self.assertLess(np.linalg.norm(gap + dyn._reverse_kw_and_orbital(gap)),
                        1e-13 * np.linalg.norm(gap))
        self.assertAlmostEqual(float(np.linalg.norm(gap)), 1.0, places=12)
        for key in ("spin_orbital", "index_convention", "norb_phys", "spin_components",
                    "gap_spin_weights", "gap_spin_weights_w",
                    "gap_frequency_parity_weights", "gap_spin_frequency_weights",
                    "eigenvalues", "eigenvector_spin_weights",
                    "eigenvector_frequency_parity_weights", "eigenvalue_match",
                    "iomega", "momentum_convention", "pauli_leakage"):
            self.assertIn(key, z.files)
        for key in ("pairing_type", "eigenvectors", "gap_sector_weights"):
            self.assertNotIn(key, z.files)
        self.assertTrue(bool(z["spin_orbital"]))
        self.assertEqual(str(z["index_convention"]), "spin_block")
        self.assertEqual(z["gap_spin_weights_w"].shape, (_NMAT_E2E, 4))
        self.assertAlmostEqual(float(z["gap_spin_weights_w"].sum()), 1.0, places=12)
        np.testing.assert_allclose(z["gap_spin_weights_w"].sum(0), z["gap_spin_weights"],
                                   atol=1e-14)
        self.assertAlmostEqual(float(z["gap_frequency_parity_weights"].sum()), 1.0,
                               places=12)
        tab = z["gap_spin_frequency_weights"]
        self.assertEqual(tab.shape, (4, 2))
        np.testing.assert_allclose(tab.sum(1), z["gap_spin_weights"], atol=1e-12)
        np.testing.assert_allclose(tab.sum(0), z["gap_frequency_parity_weights"],
                                   atol=1e-12)
        self.assertLess(float(z["pauli_leakage"]), 1e-12)
        # eigenvalue.dat: tsweep's reader works; columns
        from hwave.tsweep import parse_leading_eig
        re_, im_, match = parse_leading_eig(os.path.join(out, "eigenvalue.dat"))
        self.assertEqual(match, 1)
        self.assertAlmostEqual(re_, float(np.real(cap["vals"][0])), places=7)
        txt = open(os.path.join(out, "eigenvalue.dat")).read()
        self.assertTrue(txt.startswith("# Dynamic Eliashberg leading eigenvalue\n"))
        self.assertIn("# spin_orbital = true", txt)
        self.assertIn("match(1=fermion-antisymmetric)  w_psi  w_dx  w_dy  w_dz  "
                      "w_even_w  w_odd_w", txt)
        lam_row, tabl = _read_table(os.path.join(out, "eigenvalue.dat"))
        self.assertEqual(tabl.shape, (8, 11))
        np.testing.assert_allclose(tabl[:, 5:9].sum(1), 1.0, atol=1e-7)
        np.testing.assert_allclose(tabl[:, 9:11].sum(1), 1.0, atol=1e-7)
        self.assertTrue(np.all(tabl[:, 4] == 1))
        np.testing.assert_allclose(tabl[0, 5:9], z["gap_spin_weights"], atol=1e-8)
        # gap.dat: the n0 = Nmat // 2 slice of the archive
        lines = open(os.path.join(out, "gap.dat")).read().splitlines()
        self.assertTrue(lines[0].startswith("# frequency=dynamic"))
        self.assertIn("# spin_orbital = true", lines)
        data = np.loadtxt(os.path.join(out, "gap.dat"))
        sl = gap[..., _NMAT_E2E // 2].reshape(nd * nd, Nx * Ny * Nz).T
        np.testing.assert_allclose(data[:, 3::2], sl.real, atol=1e-8)
        np.testing.assert_allclose(data[:, 4::2], sl.imag, atol=1e-8)

    def test_seed_continuation(self):
        """A spin-orbital gap_dynamic.npz seeds a spin-orbital run (the
        leading eigenpair is kept); it is refused by a non-spin-orbital run."""
        # largest real part in both runs up front (a seeded run would get the
        # same automatic re-solve otherwise, issue #392)
        out1 = self._out("s1")
        cap1 = _run(self._flex_input(out1, spectral_shift="auto"))
        seed = os.path.join(out1, "gap_dynamic.npz")
        cap2 = _run(self._flex_input(self._out("s2"), seed_eigenvector=seed,
                                     spectral_shift="auto"))
        self.assertAlmostEqual(complex(cap2["vals"][0]), complex(cap1["vals"][0]),
                               places=10)
        with self.assertRaisesRegex(ValueError, "spin_orbital"):
            dyn._load_seed_gap({"seed_eigenvector": seed},
                               (S.ND, S.ND) + tuple(S.CELL) + (_NMAT_E2E,), False,
                               None, _NMAT_E2E)

    def test_seed_role_is_logged(self):
        """The spin-orbital dynamic solver says at INFO what a
        seed_eigenvector does: only the ARPACK start vector (arnoldi),
        ignored on the dense branch, ignored by the power iteration. No such
        line without a seed."""
        import logging
        out1 = self._out("lg1")
        cap1 = _run(self._flex_input(out1))
        seed = os.path.join(out1, "gap_dynamic.npz")
        dim = int(cap1["basis"].dim)
        cases = (
            ({"num_eigenvalues": 8}, "only as the ARPACK start vector"),
            ({"num_eigenvalues": dim - 1}, "ignored on the dense branch"),
            ({"solver_mode": "iteration"}, "ignores seed_eigenvector"))
        for i, (kw, needle) in enumerate(cases):
            for seeded in (True, False):
                with self.subTest(needle=needle, seeded=seeded):
                    extra = dict(kw, seed_eigenvector=seed) if seeded else kw
                    with self.assertLogs("qlms.eliashberg_dynamic_so",
                                         level=logging.INFO) as cm:
                        sc.calc_eliashberg(self._flex_input(
                            self._out("lg%d%d" % (i, seeded)), **extra))
                    hit = any(needle in m for m in cm.output)
                    self.assertIs(hit, seeded)

    def test_seeded_run_without_retry_keeps_a_plain_label(self):
        """Issue #392: a seeded run that needs no largest-real re-solve
        writes the plain label -- "LM" unshifted, "LR" with a spectral_shift
        -- with no "_seed_overlap" suffix, in eigenvalue.dat and
        gap_dynamic.npz, and the unseeded run's value."""
        # num_eigenvalues = 8: the which='LM' set of this fixture then holds
        # the largest real part (at the default 6 it is re-solved, LR_retry)
        K = 8
        out1 = self._out("p1")
        cap1 = _run(self._flex_input(out1, num_eigenvalues=K))
        seed = os.path.join(out1, "gap_dynamic.npz")
        with np.load(seed) as z:
            self.assertEqual(str(z["eigenvalue_selection"]), "LM")
        for shift, label in ((None, "LM"), ("auto", "LR")):
            with self.subTest(spectral_shift=shift):
                kw = {} if shift is None else {"spectral_shift": shift}
                out = self._out("p2" + label)
                cap = _run(self._flex_input(out, seed_eigenvector=seed,
                                            num_eigenvalues=K, **kw))
                txt = open(os.path.join(out, "eigenvalue.dat")).read()
                self.assertIn("# eigenvalue_selection: {}\n".format(label), txt)
                self.assertNotIn("_seed_overlap", txt)
                with np.load(os.path.join(out, "gap_dynamic.npz")) as z:
                    self.assertEqual(str(z["eigenvalue_selection"]), label)
                self.assertAlmostEqual(cap["lam"], cap1["lam"],
                                       delta=1e-8 * max(1.0, abs(cap1["lam"])))

    def test_seed_without_index_convention_is_refused(self):
        """A marked seed without the index_convention tag (an interleaved gap
        has the same shape) is refused, as is one with another tag."""
        out1 = self._out("s6")
        _run(self._flex_input(out1))
        d = self._out("s7")
        os.makedirs(d)
        for name, kw in (("untagged.npz", {"drop": ("index_convention",)}),
                         ("interleaved.npz", {"index_convention": np.array("interleaved")})):
            bad = os.path.join(d, name)
            S._resave(os.path.join(out1, "gap_dynamic.npz"), bad, **kw)
            with self.subTest(seed=name):
                with self.assertRaisesRegex(ValueError, "index_convention"):
                    with _quiet(), mock.patch.object(
                            sc_eigen._SOAntisymmetricBasis, "to_reduced",
                            side_effect=AssertionError("reduced before the check")):
                        dso.load_seed(bad, (S.ND, S.ND) + tuple(S.CELL) + (_NMAT_E2E,))
                out = self._out("s8_" + name)
                with self.assertRaisesRegex(ValueError, "index_convention"):
                    with _quiet():
                        sc.calc_eliashberg(self._flex_input(out, seed_eigenvector=bad))
                self.assertFalse(os.path.exists(out) and os.listdir(out))

    def test_unmarked_seed_is_refused(self):
        out1 = self._out("s3")
        _run(self._flex_input(out1))
        bad = os.path.join(self._out("s4"), "seed.npz")
        os.makedirs(os.path.dirname(bad))
        S._resave(os.path.join(out1, "gap_dynamic.npz"), bad, drop=("spin_orbital",))
        out = self._out("s5")
        with self.assertRaisesRegex(ValueError, "spin_orbital = True marker"):
            with _quiet():
                sc.calc_eliashberg(self._flex_input(out, seed_eigenvector=bad))
        self.assertFalse(os.path.exists(out) and os.listdir(out))


def _chain_green(h, nmat):
    """``_green_chain`` on ``nmat`` frequencies."""
    n = h.shape[1]
    wn = (2 * np.arange(nmat) + 1 - nmat) * np.pi / T.BETA
    g = np.empty((n, n, T.NX, 1, 1, nmat), complex)
    for i, w in enumerate(wn):
        g[:, :, :, 0, 0, i] = np.linalg.inv(
            (1j * w + T.MU) * np.eye(n)[None] - h).transpose(1, 2, 0)
    return g


@unittest.skipUnless(_HAVE_SPARSE_IR, "needs sparse_ir")
class TestIRKernel(unittest.TestCase):
    """The operator on the IR nodes (``build_operator(..., axes=...)``)."""

    def _axes(self, tol=1e-8):
        return dyn._ir_axes_for_run({"ir_wmax": 10.0, "ir_tol": tol}, T.BETA,
                                    None, None, None)

    def _solve(self, A, basis, k=6):
        with _quiet():
            return sc_so._so_solve_eigenvalue(A, basis, k, "arnoldi",
                                              spectral_shift="auto", map_back=False)

    def test_uniform_grid_converges_to_ir(self):
        """With spin-orbit coupling: the eigenvalues approach each other with
        Nmat, the expanded leading gap approaches the leading eigenspace of
        the uniform grid, and the Pauli map commutes to round-off."""
        gam = T._gamma(_su2_decl())
        h = T._h_spin_orbital(0.3)
        axes = self._axes()
        dist, gap_dist = [], []
        for nmat in (64, 256):
            g = _chain_green(h, nmat)
            chi = _rpa(_bubble_w(g, T.BETA), gam[0])
            A, basis = dso.build_operator(gam, chi, g, T.BETA)
            with _quiet():
                Ai, ibasis = dso.build_operator(gam, chi, g, T.BETA, axes=axes)
            self.assertEqual(ibasis.shape[-1], axes[0].n_freq)
            self.assertEqual(ibasis.n_self, 0)
            self.assertLess(dso.pauli_leakage(Ai, ibasis), 1e-12)
            v, u = self._solve(A, basis)
            vi, ui = self._solve(Ai, ibasis)
            dist.append(np.abs(vi - v).max() / np.abs(v).max())
            lead = np.where(np.abs(v - v[0]) < 1e-6 * abs(v[0]))[0]
            Q = np.linalg.qr(np.stack([np.ravel(basis.to_full(u[:, i]))
                                       for i in lead], axis=1))[0]
            y = dso.expand_gap(np.reshape(ibasis.to_full(ui[:, 0]), ibasis.shape),
                               axes[0], nmat)
            self.assertLess(dso.antisymmetry_residual(y), 1e-13)
            y = y.ravel() / np.linalg.norm(y)
            gap_dist.append(np.linalg.norm(y - Q @ (Q.conj().T @ y)))
        self.assertLess(dist[1], 5e-4)
        self.assertLess(dist[1], 0.5 * dist[0])
        # an expansion without the constant is off by 0.3 and 0.6 here
        self.assertLess(gap_dist[1], 0.02)
        self.assertLess(gap_dist[1], 0.5 * gap_dist[0])

    def test_su2_limit(self):
        """The spectrum on the nodes is the non-spin-orbital IR spectrum:
        singlet once, triplet three times."""
        nmat, np_, nd = 64, T.NP, T.ND
        decl = _su2_decl()
        gam = T._gamma(decl)
        axF, axB = axes = self._axes(1e-6)
        h = T._h_orbital()
        hso = np.zeros((T.NX, nd, nd), complex)
        hso[:, :np_, :np_] = h
        hso[:, np_:, np_:] = h
        g, gso = _chain_green(h, nmat), _chain_green(hso, nmat)
        chi0 = _bubble_w(g, T.BETA).reshape(nmat, T.NX, np_, np_, np_, np_)
        chi0q = np.ascontiguousarray(chi0.transpose(2, 3, 4, 5, 1, 0)).reshape(
            np_, np_, np_, np_, T.NX, 1, 1, nmat)
        kx = 2 * np.pi * np.arange(T.NX) / T.NX
        inter_k = sc_vertex._build_interaction_k(kx, np.zeros(1), np.zeros(1), decl, np_)
        zero = np.zeros_like(chi0q[..., :1])
        with _quiet():
            G2n = dyn.calc_g2_dynamic(dyn._ir_compress(g, axF, nmat, "green"), T.BETA)
        nshape = (np_, np_, T.NX, 1, 1, axF.n_freq)
        nn = int(np.prod(nshape))
        I = np.eye(nn, dtype=complex)
        want = []
        for eta, s, mult in (("singlet", 1.0, 1), ("triplet", -1.0, 3)):
            with _quiet():
                Vn = np.stack([sc_vertex._compute_vertices_general(
                    chi0q, inter_k, np_, T.NX, 1, 1, nmat, pairing_type=eta,
                    static_index=m) for m in range(nmat)], axis=-1)
                bare = sc_vertex._compute_vertices_general(
                    zero, inter_k, np_, T.NX, 1, 1, 1, pairing_type=eta,
                    static_index=0)
                nodes = dyn._ir_compress(
                    np.ascontiguousarray(Vn - bare[..., None]), axB, nmat, "V",
                    drop_constant=True, reversal_symmetric=True)
            Vrt = dyn._ir_vertex_to_rtau(nodes, axB, axF)
            Vinst = np.fft.ifftn(bare, axes=(-3, -2, -1))
            Kn = np.stack([dyn.eliashberg_kernel_ir(
                Vrt, G2n, I[:, j].reshape(nshape), axF, T.BETA,
                V_inst_rt=Vinst).ravel() for j in range(nn)], axis=1)
            Pn = np.stack([dyn._project_combined_parity_dynamic(
                I[:, j].reshape(nshape), s).ravel() for j in range(nn)], axis=1)
            w, U = np.linalg.eigh(0.5 * (Pn + Pn.conj().T))
            Q = U[:, w > 0.5]
            want += [np.linalg.eigvals(Q.conj().T @ Kn @ Q)] * mult
        want = np.concatenate(want)
        with _quiet():
            A, basis = dso.build_operator(
                gam, _rpa(_bubble_w(gso, T.BETA), gam[0]), gso, T.BETA, axes=axes)
        got = np.linalg.eigvals(_reduced_dense(A, basis))
        scale = np.abs(want).max()
        self.assertGreater(scale, 1e-2)
        # the vertex is fitted here, the susceptibility there: equal up to the
        # cut of the fit (ir_tol), not to round-off
        self.assertLess(_multiset_match(want, got, 0), 1e-5 * scale)

    def test_kept_static_constant(self):
        """A constant added to the susceptibility is dropped by default and
        contracted as a delta(tau) with ``keep_static``: the operator then
        changes by the frequency-independent vertex of that constant."""
        nmat = 64
        gam = T._gamma(_su2_decl())
        g = _chain_green(T._h_spin_orbital(0.3), nmat)
        chi = _rpa(_bubble_w(g, T.BETA), gam[0])
        shift = 0.1 * chi[nmat // 2]
        axes = self._axes()
        rng = np.random.default_rng(5)
        with _quiet():
            ops = {(c, keep): dso.build_operator(
                gam, chi + c * shift, g, T.BETA, axes=axes, keep_static=keep)[0]
                for c in (0, 1) for keep in (False, True)}
        n = ops[0, False].shape[0]
        x = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        y = {k: op.matvec(x) for k, op in ops.items()}
        ref = np.linalg.norm(y[0, False])
        self.assertLess(np.linalg.norm(y[1, False] - y[0, False]), 1e-10 * ref)
        # only the fluctuation part -Gamma shift Gamma, frequency-flat
        d = (y[1, True] - y[0, True]).reshape((T.ND, T.ND, T.NX, 1, 1, -1))
        self.assertGreater(np.linalg.norm(d), 1e-3 * ref)
        self.assertLess(np.abs(d - d[..., :1]).max(), 1e-10 * np.abs(d).max())


@unittest.skipUnless(_HAVE_SPARSE_IR, "needs sparse_ir")
class TestIRBasis(unittest.TestCase):
    """``matsubara_basis = "ir"`` through the public entry."""

    NMAT = 64
    IR = {"matsubara_basis": "ir", "ir_wmax": 12.0, "ir_tol": 1e-6}

    @classmethod
    def setUpClass(cls):
        cls.d = tempfile.mkdtemp(prefix="sc_so_ir_")
        cls.files = S._write_model(cls.d, so=True, soc=0.3)
        cls.flex = S._run_flex(cls.d, cls.files, "flex", nmat=cls.NMAT)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.d, True)

    def _input(self, name, **eli):
        eli = _dyn_eli(**eli)
        if eli.get("chi0q_mode") == "calc":
            inp = S._input(self.d, self.files, True, eli, nmat=self.NMAT,
                           out=os.path.join(self.d, name))
        else:
            inp = S._flex_input(self.d, self.files, self.flex, eli,
                                out=os.path.join(self.d, name))
            inp["mode"]["param"]["Nmat"] = self.NMAT
        return inp

    def _npz(self, name):
        with np.load(os.path.join(self.d, name, "gap_dynamic.npz")) as z:
            return {k: z[k] for k in z.files}

    def test_undecayed_gap_is_reported_once(self):
        """Nmat = 64 leaves an error of 3 % in the gap. It is said for the
        written gap only, not for each of the eigenvectors."""
        inp = self._input("once", chi0q_mode="flex", spectral_shift="auto", **self.IR)
        with self.assertLogs("hwave.solver.ir_axis", level="WARNING") as cm:
            sc.calc_eliashberg(inp)
        hits = [m for m in cm.output if "have not decayed" in m]
        self.assertEqual(len(hits), 1, cm.output)
        self.assertIn("Nmat", hits[0])

    def test_flex_and_calc_against_uniform(self):
        for mode in ("flex", "calc"):
            with self.subTest(chi0q_mode=mode):
                kw = dict(chi0q_mode=mode, spectral_shift="auto")
                uni = _run(self._input(mode + "_u", **kw))
                ir = _run(self._input(mode + "_i", **dict(kw, **self.IR)))
                self.assertLess(ir["basis"].dim, uni["basis"].dim)
                self.assertLess(abs(ir["lam"] - uni["lam"]), 1e-2 * abs(uni["lam"]))
                z, zu = self._npz(mode + "_i"), self._npz(mode + "_u")
                # both files hold the gap on the uniform grid
                self.assertEqual(z["gap"].shape, zu["gap"].shape)
                np.testing.assert_array_equal(z["iomega"], zu["iomega"])
                self.assertLess(dso.antisymmetry_residual(z["gap"]), 1e-13)
                self.assertAlmostEqual(float(np.linalg.norm(z["gap"])), 1.0, places=12)
                # the leading eigenvalue is a pair: only the weights of the
                # singlet and of the S_z = 0 triplet component, and the sum of
                # the other two, do not depend on the vector returned
                w, wu = z["gap_spin_weights"], zu["gap_spin_weights"]
                np.testing.assert_allclose([w[0], w[1] + w[2], w[3]],
                                           [wu[0], wu[1] + wu[2], wu[3]], atol=1e-3)
                self.assertEqual(str(z["matsubara_basis"]), "ir")
                self.assertEqual(float(z["ir_wmax"]), 12.0)
                self.assertEqual(float(z["ir_tol"]), 1e-6)
                self.assertGreater(int(z["ir_L"]), 0)
                self.assertNotIn("matsubara_basis", zu)
                self.assertLess(float(z["pauli_leakage"]), 1e-10)
                txt = open(os.path.join(self.d, mode + "_i", "eigenvalue.dat")).read()
                self.assertIn("# matsubara_basis = ir\n", txt)

    def test_kept_static_part_is_recorded(self):
        """The two settings are different operators; both output files tell
        them apart."""
        lam = {}
        for name, keep in (("default", {}), ("off", {"ir_keep_static_chi": False}),
                           ("on", {"ir_keep_static_chi": True})):
            with self.subTest(name):
                lam[name] = _run(self._input(name, spectral_shift="auto",
                                             **dict(self.IR, **keep)))["lam"]
                want = name == "on"
                self.assertEqual(bool(self._npz(name)["ir_keep_static_chi"]), want)
                with open(os.path.join(self.d, name, "eigenvalue.dat")) as fh:
                    self.assertIn("# ir_keep_static_chi = %s\n" % str(want).lower(),
                                  fh.read())
        self.assertEqual(lam["default"], lam["off"])
        self.assertGreater(abs(lam["on"] - lam["off"]), 1e-8 * abs(lam["off"]))
        _run(self._input("grid", spectral_shift="auto"))
        self.assertNotIn("ir_keep_static_chi", self._npz("grid"))

    def test_iteration_and_automatic_wmax(self):
        inp = self._input("it", Matsubara_Basis="IR", ir_tol=1e-6,
                          solver_mode="iteration", spectral_shift="auto",
                          max_iter=3000, convergence_tol=1e-10)
        with self.assertLogs("qlms", "INFO") as cm:
            lam = sc.calc_eliashberg(inp)
        self.assertTrue(any("auto ir_wmax" in m for m in cm.output))
        self.assertFalse(any("matsubara_basis" in m and "gnored" in m
                             for m in cm.output))
        z = self._npz("it")
        ref = _run(self._input("it_ref", spectral_shift="auto", matsubara_basis="ir",
                               ir_tol=1e-6, ir_wmax=float(z["ir_wmax"])))
        self.assertAlmostEqual(lam, ref["lam"], delta=1e-6 * abs(ref["lam"]))

    def test_seed_from_either_basis(self):
        """A seed on the uniform grid is brought to the nodes with its
        frequency-independent part, and the expanded gap comes back."""
        _run(self._input("seed", spectral_shift="auto", **self.IR))
        path = os.path.join(self.d, "seed", "gap_dynamic.npz")
        gap = self._npz("seed")["gap"]
        axF, _ = dyn._ir_axes_for_run(self.IR, 4.0, None, None, None)
        nodes = dso.load_seed(path, gap.shape, axF).reshape(gap.shape[:-1] + (-1,))
        self.assertEqual(nodes.shape[-1], axF.n_freq)
        self.assertLess(dso.antisymmetry_residual(nodes), 1e-14)
        back = dso.expand_gap(nodes, axF, self.NMAT)
        # values that the basis functions cannot carry are reported
        rough = nodes + np.abs(nodes).max() / (
            1j * axF.freq_n * np.pi / axF.beta - 5.0 * axF.wmax)
        with self.assertLogs("hwave.solver.ir_axis", "WARNING") as cm:
            dso.expand_gap(rough, axF, self.NMAT, label="gap")
        self.assertIn("gap: its IR coefficients", cm.output[0])
        self.assertLess(np.abs(back - gap).max(), 1e-4 * np.abs(gap).max())
        ref = _run(self._input("seeded_ref", spectral_shift="auto", **self.IR))
        got = _run(self._input("seeded", spectral_shift="auto",
                               seed_eigenvector=path, **self.IR))
        self.assertAlmostEqual(got["lam"], ref["lam"], places=10)

    def test_seed_across_the_bases(self):
        """The gap of either basis seeds the other one: the converted seed is
        in the leading eigenspace there (the leading eigenvalue is a pair, so
        no single vector can be compared), and the eigenvalue is the unseeded
        one."""
        axF, _ = dyn._ir_axes_for_run(self.IR, 4.0, None, None, None)
        cap = {name: _run(self._input(name, spectral_shift="auto", **kw))
               for name, kw in (("uni", {}), ("ir", self.IR))}
        path = {name: os.path.join(self.d, name, "gap_dynamic.npz") for name in cap}
        shape = self._npz("uni")["gap"].shape
        # at the ends of the uniform grid its own gap is off by the grid's
        # discretization error, which the expanded IR gap does not have
        for src, dst, kw, ax, least in (("uni", "ir", self.IR, axF, 0.999),
                                        ("ir", "uni", {}, None, 0.99)):
            with self.subTest(seed=src):
                seed = dso.load_seed(path[src], shape, ax)
                lam = cap[dst]["lam"]
                pair = np.abs(cap[dst]["vals"] - lam) < 1e-6 * abs(lam)
                self.assertEqual(int(pair.sum()), 2)
                q, _ = np.linalg.qr(cap[dst]["vecs"][:, pair])
                seed = cap[dst]["basis"].to_reduced(seed)
                self.assertGreater(np.linalg.norm(q.conj().T @ seed),
                                   least * np.linalg.norm(seed))
                got = _run(self._input(src + "_to_" + dst, spectral_shift="auto",
                                       seed_eigenvector=path[src], **kw))
                self.assertAlmostEqual(got["lam"], lam, places=10)

    def test_bad_ir_input_is_refused_before_the_inputs(self):
        for bad, message in (
                (dict(ir_wmax=2000.0, ir_tol=1e-10), "Nmat"),
                (dict(ir_keep_static_chi="maybe"), "ir_keep_static_chi")):
            inp = self._input("coarse", chi0q_mode="calc",
                              matsubara_basis="ir", **bad)
            with self.subTest(message), _quiet(), mock.patch.object(
                    sc_io, "_calc_chi0q_internal",
                    side_effect=AssertionError("chi0q computed before the check")):
                with self.assertRaisesRegex(ValueError, message):
                    sc.calc_eliashberg(inp)

    def test_memory_estimate_counts_nodes(self):
        axes = dyn._ir_axes_for_run(self.IR, 4.0, None, None, None)
        args = (4, 32 * 32, 1024, "eigenvalue", 10, "flex")
        need = dso.estimate_memory_bytes(*args, axes=axes)
        self.assertLess(need, dso.estimate_memory_bytes(*args))
        # the susceptibility is still read on the uniform grid
        self.assertGreater(need, 2 * 16 * 4 ** 4 * 32 * 32 * 1024)


class TestRefusals(unittest.TestCase):
    """Every unsupported combination is refused through the public entry,
    before any output, with the key named."""

    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="sc_so_dyn_r_")
        self.addCleanup(shutil.rmtree, self.d, True)

    def _refused(self, pattern, eli, files=None, exc=ValueError, **kw):
        files = files if files is not None else S._write_model(self.d, so=True, soc=0.3)
        base = {"frequency": "dynamic", "chi0q_mode": "calc",
                "solver_mode": "eigenvalue"}
        base.update(eli)
        base = {k: v for k, v in base.items() if v is not None}
        inp = S._input(self.d, files, True, base, nmat=_NMAT_E2E, **kw)
        with self.assertRaisesRegex(exc, pattern):
            with _quiet(), mock.patch.object(
                    sc_io, "_calc_chi0q_internal",
                    side_effect=AssertionError("chi0q computed before the check")):
                sc.calc_eliashberg(inp)
        out = inp["file"]["output"]["path_to_output"]
        self.assertFalse(os.path.exists(out) and os.listdir(out))

    def test_bond_channels_on_the_ir_axis(self):
        self._refused("^" + re.escape(so_pairing._SO_DYNAMIC_BOND_IR_REFUSAL) + "$",
                      {"bond_channels": True, "matsubara_basis": "ir"})

    def test_offsite_row(self):
        files = S._write_model(self.d, so=True, extra_rows={
            "CoulombInter": [(1, 0, 0, 0.2), (-1, 0, 0, 0.2)]})
        self._refused("^" + re.escape(S.OFFSITE_TEXT.format(
            R=(1, 0, 0), orbs=(1, 1), src="the CoulombInter file")) + "$", {}, files=files)

    def test_cross_site_row_under_orbital_site(self):
        # spin-orbital mode treats every R = 0 row exactly and ignores
        # orbital_site: the run is accepted and equals the run without it
        # (a consistency check only: the treatment of the R = 0 rows itself
        # is the one validated against exact diagonalization elsewhere)
        files = S._write_model(self.d, so=True, types=("CoulombIntra", "CoulombInter"))
        eli = _dyn_eli(chi0q_mode="calc", num_eigenvalues=4)
        small = {"CellShape": [2, 2, 1]}
        ref = _run(S._input(self.d, files, True, eli, nmat=16, out="ref", **small))
        with S._count_warnings() as warned:
            got = _run(S._input(self.d, files, True, eli, nmat=16, out="site",
                                orbital_site=[0, 1], **small))
        self.assertEqual(warned.count(S.ORBITAL_SITE_WARNING), 1)
        # equal up to the run-to-run rounding of the eigensolver
        # (tests.so_run_compare)
        from tests.so_run_compare import eigenvalues_close
        self.assertTrue(eigenvalues_close(got["vals"], ref["vals"]))
        self.assertTrue(eigenvalues_close(got["lam"], ref["lam"]))

    def test_unknown_basis(self):
        self._refused("matsubara_basis", {"matsubara_basis": "dlr"})
        self._refused("matsubara_basis", {"Matsubara_Basis": "DLR"})

    def test_load_mode(self):
        self._refused("chi0q_mode", {"chi0q_mode": "load"})
        self._refused("chi0q_mode", {"chi0q_mode": None})         # default "load"
        self._refused("chi0q_mode", {"chi0q_mode": None, "Chi0q_Mode": "load"})

    def test_zero_chi(self):
        for key, val in (("zero_chi_s", True), ("zero_chi_c", "true"),
                         ("Zero_Chi_S", True), ("zero_chi_s", "ture")):
            with self.subTest(key=key, value=val):
                self._refused("(?i)" + key, {key: val})

    def test_zero_chi_false_is_accepted(self):
        """``false`` is not refused: the run proceeds past the configuration
        checks (stopped here at the chi0q computation)."""
        files = S._write_model(self.d, so=True, soc=0.3)
        for key in ("zero_chi_s", "Zero_Chi_C"):
            inp = S._input(self.d, files, True,
                           {"frequency": "dynamic", "chi0q_mode": "calc",
                            "solver_mode": "eigenvalue", key: False},
                           nmat=_NMAT_E2E)
            with self.subTest(key=key):
                with self.assertRaisesRegex(AssertionError, "reached"):
                    with _quiet(), mock.patch.object(
                            sc_io, "_calc_chi0q_internal",
                            side_effect=AssertionError("reached")):
                        sc.calc_eliashberg(inp)

    def test_pairing_type(self):
        self._refused("pairing_type", {"pairing_type": "singlet"})

    def test_eigenvalue_method(self):
        for m in ("subspace", "shift-invert-gmres"):
            with self.subTest(method=m):
                self._refused("eigenvalue_method", {"eigenvalue_method": m})

    def test_bond_path_keys(self):
        self._refused("parity_leakage_policy", {"parity_leakage_policy": "refuse"})

    def test_odd_nmat(self):
        self._refused("Nmat", {}, Nmat=15)

    def test_output_name_collisions(self):
        """output_gap, output_eigenvalue and gap_dynamic.npz are compared as
        resolved paths: exact names, absolute paths and ../ aliases."""
        out = os.path.join(self.d, "out")
        cases = (
            {"output_gap": "gap_dynamic.npz"},
            {"output_eigenvalue": "gap_dynamic.npz"},
            {"output_gap": "same.dat", "output_eigenvalue": "same.dat"},
            {"output_gap": "same.dat", "output_eigenvalue": "Same.dat"},
            {"output_gap": os.path.join(out, "gap_dynamic.npz")},
            {"output_gap": "x.dat",
             "output_eigenvalue": os.path.join(out, "x.dat")},
            {"output_eigenvalue": os.path.join("..", "out", "gap_dynamic.npz")},
            {"output_gap": "e.dat",
             "output_eigenvalue": os.path.join("sub", "..", "e.dat")},
        )
        files = S._write_model(self.d, so=True, soc=0.3)
        for eli in cases:
            with self.subTest(**eli):
                with mock.patch.object(
                        sc_io, "_read_interaction_files",
                        side_effect=AssertionError("model read before the check")):
                    self._refused("resolve to the same file", eli, files=files)

    def test_memory_cap(self):
        self._refused("mem_limit_gb", {"mem_limit_gb": 1e-6}, exc=MemoryError)

    def test_case_insensitive_frequency_dispatch(self):
        """``Frequency = "dynamic"`` reaches the spin-orbital dynamic solver
        (the configuration checks read it case-insensitively)."""
        self._refused("matsubara_basis", {"frequency": None, "Frequency": "dynamic",
                                          "matsubara_basis": "dlr"})

    def test_tsweep(self):
        import hwave.tsweep as ts
        base = {"mode": {"mode": "FLEX", "calc_scheme": "general",
                         "enable_spin_orbital": True,
                         "param": {"CellShape": [2, 2, 1], "SubShape": [1, 1, 1],
                                   "Nmat": 8, "filling": 0.5,
                                   "flex_hartree_fock": True}},
                "eliashberg": {"solver_mode": "eigenvalue", "frequency": "dynamic"},
                "file": {"input": {"interaction": {"Geometry": "geom.dat",
                                                   "Transfer": "transfer.dat"}},
                         "output": {}}}
        # the default chi0q_mode = "load"; the supported sweeps are in
        # test_sc_spin_orbital_guard.py
        with self.assertRaisesRegex(ValueError, "chi0q_mode"):
            ts.preflight(base, {"run_eliashberg": True, "warm_start": False})

    @solver_checks_only()
    def test_direct_solve_dynamic_call_is_checked_first(self):
        with self.assertRaisesRegex(ValueError, "chi0q_mode"):
            dyn.solve_dynamic({"mode": {"enable_spin_orbital": True},
                               "eliashberg": {"frequency": "dynamic"}})


class TestPairBubbleDtype(unittest.TestCase):
    """``calc_g2_dynamic`` scales in place only when that keeps the dtype of
    ``G2 / beta``; the result has the dtype and, to rounding, the values of
    ``G2 / beta`` for every input dtype.

    Bit identity is not portable: with numpy 1.26 on macOS/arm64 the same
    broadcast complex product computed twice in one process can differ in the
    last bits (#335).  The relative tolerance of 4 eps covers the rounding of
    one complex product and one division on each side."""

    def test_equal_to_out_of_place_division(self):
        rng = np.random.default_rng(4)
        shape = (2, 2, 3, 1, 1, 4)
        raw = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
        for dt, beta in ((np.complex64, 3.7), (np.complex128, 3.7),
                         (np.float32, 3.7), (np.float64, 3.7), (np.int64, 3.7),
                         (np.bool_, 3.7), (np.int64, 3), (np.bool_, 3),
                         (np.float32, 3), (np.complex64, 3),
                         # numpy 2 promotes these two to double precision
                         (np.float32, np.float64(3.7)),
                         (np.complex64, np.float64(3.7))):
            g = (raw.real > 0 if dt is np.bool_ else
                 (np.round(3 * raw.real) if dt is np.int64 else
                  (raw if np.dtype(dt).kind == "c" else raw.real))).astype(dt)
            with self.subTest(dtype=np.dtype(dt).name, beta=beta):
                gi = dyn.reverse_fft_axes(g[..., ::-1], (2, 3, 4))
                want = (g.reshape(4, 3, 4)[:, None] * gi.reshape(4, 3, 4)[None]
                        ).reshape(2, 2, 2, 2, 3, 1, 1, 4) / beta
                got = dyn.calc_g2_dynamic(g, beta)
                self.assertEqual(got.dtype, want.dtype)
                self.assertEqual(got.shape, want.shape)
                np.testing.assert_allclose(
                    got, want, rtol=4 * np.finfo(want.dtype).eps, atol=0)


class TestMemoryEstimate(unittest.TestCase):

    def test_counts_chi_chi0_and_the_arpack_basis(self):
        nd, Nk, nmat = 4, 32 * 32, 512
        T_ = 16 * nd ** 4 * Nk * nmat
        need = dso.estimate_memory_bytes(nd, Nk, nmat, "eigenvalue", 10, "flex")
        self.assertGreaterEqual(need, 3 * T_)
        n = nd * nd * Nk * nmat
        self.assertGreater(need - dso.estimate_memory_bytes(
            nd, Nk, nmat, "iteration", 10, "flex"), 0)
        self.assertGreaterEqual(
            dso.estimate_memory_bytes(nd, Nk, nmat, "eigenvalue", 10, "flex"),
            2 * T_ + 16 * 25 * (n // 2))
        # at the same tensor size, below the on-site (non-spin-orbital)
        # estimate: this path transforms the vertex slab by slab, the on-site
        # one holds three full transform buffers (issue #393)
        self.assertLess(need, dyn.estimate_memory_bytes(nd, Nk, nmat))
        with self.assertRaises(MemoryError):
            dso.check_memory(need, 1.0)
        dso.check_memory(need, 0)


@skip_unless_gpu(reason="needs CuPy with a CUDA device")
class TestGPU(unittest.TestCase):
    """The device operator equals the host one (matvec to 1e-12, leading
    eigenvalue), on the complex-SOC chain."""

    def test_host_equals_device(self):
        import cupy
        decl = _su2_decl()
        gam = T._gamma(decl)
        g = _green_chain(T._h_spin_orbital(0.3))
        chi = _rpa(_bubble_w(g, T.BETA), gam[0])
        A, basis = dso.build_operator(gam, chi, g, T.BETA)
        Ad, _ = dso.build_operator(gam, chi, g, T.BETA, xp=cupy)
        rng = np.random.default_rng(2)
        for _ in range(3):
            x = rng.standard_normal(basis.n) + 1j * rng.standard_normal(basis.n)
            a, b = A.matvec(x), Ad.matvec(x)
            self.assertIsInstance(b, np.ndarray)
            self.assertLess(np.linalg.norm(a - b), 1e-12 * np.linalg.norm(a))
        with _quiet():
            va, _ = sc_so._so_solve_eigenvalue(A, basis, 4, "arnoldi", map_back=False)
            vb, _ = sc_so._so_solve_eigenvalue(Ad, basis, 4, "arnoldi", map_back=False)
        self.assertLess(abs(va[0] - vb[0]), 1e-10 * abs(va[0]))

    @unittest.skipUnless(_HAVE_SPARSE_IR, "needs sparse_ir")
    def test_ir_host_equals_device(self):
        import cupy
        gam = T._gamma(_su2_decl())
        g = _chain_green(T._h_spin_orbital(0.3), 64)
        chi = _rpa(_bubble_w(g, T.BETA), gam[0])
        axes = dyn._ir_axes_for_run({"ir_wmax": 10.0, "ir_tol": 1e-6}, T.BETA,
                                    None, None, None)
        with _quiet():
            A, basis = dso.build_operator(gam, chi, g, T.BETA, axes=axes)
            Ad, _ = dso.build_operator(gam, chi, g, T.BETA, xp=cupy, axes=axes)
        rng = np.random.default_rng(2)
        x = rng.standard_normal(basis.n) + 1j * rng.standard_normal(basis.n)
        a, b = A.matvec(x), Ad.matvec(x)
        self.assertIsInstance(b, np.ndarray)
        self.assertLess(np.linalg.norm(a - b), 1e-12 * np.linalg.norm(a))

    @unittest.skipUnless(_HAVE_SPARSE_IR, "needs sparse_ir")
    def test_ir_entry_gpu_equals_cpu(self):
        d = tempfile.mkdtemp(prefix="sc_so_ir_gpu_")
        self.addCleanup(shutil.rmtree, d, True)
        files = S._write_model(d, so=True, soc=0.3)
        lam = {}
        for gpu in (False, True):
            inp = S._input(d, files, True,
                           _dyn_eli(chi0q_mode="calc", gpu=gpu, gpu_required=gpu,
                                    matsubara_basis="ir", ir_wmax=12.0, ir_tol=1e-6),
                           nmat=64, out="o_{}".format(gpu))
            lam[gpu] = _run(inp)["vals"]
        np.testing.assert_allclose(lam[True], lam[False], rtol=1e-9)

    def test_entry_gpu_equals_cpu(self):
        d = tempfile.mkdtemp(prefix="sc_so_dyn_gpu_")
        self.addCleanup(shutil.rmtree, d, True)
        files = S._write_model(d, so=True, soc=0.3)
        lam = {}
        for gpu in (False, True):
            inp = S._input(d, files, True,
                           _dyn_eli(chi0q_mode="calc", gpu=gpu, gpu_required=gpu),
                           nmat=_NMAT_E2E, out="o_{}".format(gpu))
            lam[gpu] = _run(inp)["vals"]
        np.testing.assert_allclose(lam[True], lam[False], rtol=1e-10)


class TestSecondaryRetryFailure(_FlexFixture):
    """The spin-orbital dynamic solver's own second solve (spectral_shift =
    "auto" after a which='LM' set with a negative leading eigenvalue) fails
    above the dense-fallback size: NaN, eigen_converged = false and
    eigenvalue_selection = "not-converged", in the text and the npz."""

    def test_failed_retry_is_not_labelled_lr_retry(self):
        import scipy.sparse.linalg as spl
        real_solve = sc_so._so_solve_eigenvalue
        real_eigs = sc_eigen.eigs
        calls = []

        def solve(A, basis, *a, **kw):
            calls.append(kw.get("spectral_shift"))
            vals, vecs = real_solve(A, basis, *a, **kw)
            if len(calls) == 1:
                self.assertTrue(np.all(np.isfinite(vals)))
                if kw.get("info_out") is not None:
                    kw["info_out"]["selection"] = "LM"
                vals = -np.abs(np.asarray(vals))
            return vals, vecs

        def eigs(A, k=6, which="LM", **kw):
            if which == "LR" and len(calls) >= 2:
                raise spl.ArpackNoConvergence("forced", np.array([]),
                                              np.array([]))
            return real_eigs(A, k=k, which=which, **kw)
        out = self._out("retryfail")
        inp = S._input(self.d, self.files, True, _dyn_eli(chi0q_mode="calc"),
                       nmat=_NMAT_E2E, out=out)
        with _quiet(), mock.patch.object(sc_so, "_so_solve_eigenvalue", solve), \
                mock.patch.object(sc_eigen, "eigs", eigs), \
                mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
            lam = sc.calc_eliashberg(inp)
        # the shift of the second solve is sized from the first set (#298)
        self.assertEqual(len(calls), 2)
        self.assertIsNone(calls[0])
        self.assertIsInstance(calls[1], float)
        self.assertTrue(np.isnan(lam))
        txt = open(os.path.join(out, "eigenvalue.dat")).read()
        self.assertIn("# eigen_converged=false", txt)
        self.assertIn("# eigenvalue_selection: not-converged", txt)
        self.assertNotIn("come from a second solve", txt)
        z = np.load(os.path.join(out, "gap_dynamic.npz"))
        self.assertEqual(str(z["eigenvalue_selection"]), "not-converged")
        self.assertIs(bool(z["eigen_converged"]), False)


class TestNullOperatorLabel(_FlexFixture):
    """An exactly zero spin-orbital dynamic kernel (ARPACK error -9 confirmed
    on independent random vectors) reports lambda = 0, converged, with
    eigenvalue_selection = "null-operator", above the dense limit."""

    def test_zero_kernel(self):
        from scipy.sparse.linalg import LinearOperator
        from tests.test_eliashberg_reporting_contract import \
            _forced_arpack_error
        real_make = dso.make_operator

        def zero_make(*a, **kw):
            A, basis = real_make(*a, **kw)
            n = A.shape[0]
            Z = LinearOperator((n, n), matvec=lambda v: np.zeros_like(
                np.asarray(v).ravel()), dtype=complex)
            return Z, basis
        out = self._out("null")
        inp = S._input(self.d, self.files, True, _dyn_eli(chi0q_mode="calc"),
                       nmat=_NMAT_E2E, out=out)
        with _quiet(), mock.patch.object(dso, "make_operator", zero_make), \
                _forced_arpack_error(-9), \
                mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
            lam = sc.calc_eliashberg(inp)
        self.assertEqual(lam, 0.0)
        txt = open(os.path.join(out, "eigenvalue.dat")).read()
        self.assertIn("# eigen_converged=true", txt)
        self.assertIn("# eigenvalue_selection: null-operator", txt)
        z = np.load(os.path.join(out, "gap_dynamic.npz"))
        self.assertEqual(str(z["eigenvalue_selection"]), "null-operator")
        self.assertIs(bool(z["eigen_converged"]), True)
        self.assertTrue(np.all(np.isfinite(z["gap"])))
        self.assertLess(dso.antisymmetry_residual(z["gap"]), 1e-12)


class TestFirstArnoldiSolveFailure(_FlexFixture):
    """The unshifted which='LM' solve of the spin-orbital dynamic entry fails
    above the dense-fallback size: NaN, eigen_converged = false and
    eigenvalue_selection = "not-converged", without an exception."""

    def test_nan_and_label(self):
        from tests.test_eliashberg_reporting_contract import _failing_first_lm
        out = self._out("lmfail")
        inp = S._input(self.d, self.files, True, _dyn_eli(chi0q_mode="calc"),
                       nmat=_NMAT_E2E, out=out)
        p1, p2, _state = _failing_first_lm()
        with _quiet(), p1, p2:
            lam = sc.calc_eliashberg(inp)
        self.assertTrue(np.isnan(lam))
        txt = open(os.path.join(out, "eigenvalue.dat")).read()
        self.assertIn("# eigen_converged=false", txt)
        self.assertIn("# eigenvalue_selection: not-converged", txt)
        z = np.load(os.path.join(out, "gap_dynamic.npz"))
        self.assertEqual(str(z["eigenvalue_selection"]), "not-converged")
        self.assertIs(bool(z["eigen_converged"]), False)


if __name__ == "__main__":
    unittest.main()
