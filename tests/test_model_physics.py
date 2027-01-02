"""Models written by ``hwave.model`` and run by the solvers (GitHub issue
#359), against references that do not use the package's own tables.

The Hamiltonian of ``hwave.model.lattice`` is written out here a second time
as a list of operator products, with the bonds found from the positions. Its
expectation value in a Slater-type state follows from Wick's theorem and is
compared with the energies UHFk reports for the files the package wrote.
"""
import contextlib
import itertools
import os
import tempfile
import unittest

import numpy as np

import hwave.qlms as qlms
from hwave.model import both_directions, from_tables, lattice, write_input
from hwave.results import read_chiq, read_energy, read_scf_status

_SC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "docs", "tutorial", "Hubbard", "SC")


def run(written):
    """Run H-wave inside the input directory, as a user does."""
    with _chdir(written.toml.parent):
        qlms.run(input_file=written.toml.name)
    return written.toml


@contextlib.contextmanager
def _chdir(path):
    old = os.getcwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(old)


# ---- the Hamiltonian written out a second time -------------------------------

def product(coef, *ops):
    """``coef c+_i c_j c+_k c_l`` with ``ops = (i, j, k, l)``."""
    return (coef,) + ops


def onsite_terms(mode, U, Up, J, Jp, orbitals):
    """The local terms of one site by type; ``mode(a, s)`` is the index of
    orbital ``a`` with spin ``s`` (0 up, 1 down)."""
    out = {"CoulombIntra": [], "CoulombInter": [], "Hund": [], "Exchange": [], "PairHop": []}
    for a in range(orbitals):
        up, dn = mode(a, 0), mode(a, 1)
        out["CoulombIntra"].append(product(U, up, up, dn, dn))
    for a, b in itertools.combinations(range(orbitals), 2):
        au, ad, bu, bd = mode(a, 0), mode(a, 1), mode(b, 0), mode(b, 1)
        for p, q in itertools.product((au, ad), (bu, bd)):
            out["CoulombInter"].append(product(Up, p, p, q, q))
        out["Hund"] += [product(-J, au, au, bu, bu), product(-J, ad, ad, bd, bd)]
        # and the hermitian conjugate, (c+_i c_j c+_k c_l)^+ = c+_l c_k c+_j c_i
        out["Exchange"] += [product(J, au, bu, bd, ad), product(J, ad, bd, bu, au)]
        out["PairHop"] += [product(Jp, au, bu, ad, bd), product(Jp, bd, ad, bu, au)]
    return out


def wick(terms, rho):
    """``<H>`` for ``rho[i, j] = <c+_i c_j>``."""
    hole = np.eye(len(rho)) - rho.T            # <c_j c+_k>
    return sum(c * (rho[i, j] * rho[k, l] + rho[i, l] * hole[j, k])
               for c, i, j, k, l in terms)


def fock_matrix(terms, nmode):
    """The operator in the space of all occupations (Jordan-Wigner)."""
    ann = []
    for i in range(nmode):
        m = np.array([[1.0]])
        for j in range(nmode):
            m = np.kron(m, np.diag([1.0, -1.0]) if j < i else
                        np.array([[0.0, 1.0], [0.0, 0.0]]) if j == i else np.eye(2))
        ann.append(m)
    out = sum(c * ann[i].T @ ann[j] @ ann[k].T @ ann[l] for c, i, j, k, l in terms)
    return out, sum(a.T @ a for a in ann)


def lattice_cells(m):
    """The cells in the order of the Green function file, and their index."""
    cellvecs = list(itertools.product(*(range(s) for s in m.size)))
    return cellvecs, {c: i for i, c in enumerate(cellvecs)}


def density_matrix(m, green):
    """``rho[i, j] = <c+_i c_j>`` of the whole lattice, with the mode ``2 *
    (cell * norb + orbital) + spin``, from ``green[r, s, a, t, b]``, in which
    the first operator is displaced by ``r`` from the second. (The occupied
    states of :class:`TestHopping` confirm this reading of the file.)"""
    cellvecs, index = lattice_cells(m)
    dim = 2 * m.norb
    rho = np.zeros((len(cellvecs) * dim,) * 2, complex)
    for i, c1 in enumerate(cellvecs):
        for j, c2 in enumerate(cellvecs):
            r = index[tuple((x - y) % s for x, y, s in zip(c1, c2, m.size))]
            rho[i * dim:(i + 1) * dim, j * dim:(j + 1) * dim] = (
                green[r].transpose(1, 0, 3, 2).reshape(dim, dim))
    return rho


class TestReferenceHamiltonian(unittest.TestCase):
    """The local terms used below are the textbook ones: two electrons on
    two equal orbitals with U' = U - 2J, J' = J have the levels U - 3J (spin
    triplet, three states), U - J (two) and U + J (one)."""

    def test_two_electron_levels(self):
        U, J = 4.0, 0.7
        terms = onsite_terms(lambda a, s: 2 * a + s, U, U - 2 * J, J, J, 2)
        h, number = fock_matrix([t for v in terms.values() for t in v], 4)
        np.testing.assert_allclose(h, h.T, atol=1e-14)
        two = np.isclose(np.diag(number), 2)
        np.testing.assert_allclose(
            np.linalg.eigvalsh(h[np.ix_(two, two)]),
            [U - 3 * J] * 3 + [U - J] * 2 + [U + J], atol=1e-12)


class TestHopping(unittest.TestCase):
    """Without interaction UHFk fills the levels of the hopping matrix of the
    whole lattice, which is set up here in real space."""

    T1 = np.array([[1.0, 0.4 + 0.3j], [-0.2j, 0.6]])

    def check(self, name, size, bonds):
        """``bonds``: pairs ``(R, i, j)`` with the amplitude matrix."""
        levels = (0.3, -0.2)
        m = lattice(name, size=size, n=1.5, T=0.3, orbitals=2, t=self.T1, tp=0.3,
                    levels=levels)
        cellvecs, index = lattice_cells(m)
        h = np.zeros((len(cellvecs) * m.norb,) * 2, complex)
        for c in cellvecs:
            for p in range(m.norb):
                h[index[c] * m.norb + p, index[c] * m.norb + p] += levels[p % 2]
            for rvec, i, j, amp in bonds:
                d = tuple((x + y) % s for x, y, s in zip(c, rvec, m.size))
                for a, b in itertools.product((0, 1), (0, 1)):
                    p = index[c] * m.norb + 2 * i + a
                    q = index[d] * m.norb + 2 * j + b
                    h[p, q] -= amp[a][b]
                    h[q, p] -= np.conj(amp[a][b])
        w, v = np.linalg.eigh(h)
        lo, hi = w[0] - 10, w[-1] + 10
        for _ in range(200):
            mu = (lo + hi) / 2
            f = 1 / (np.exp((w - mu) / 0.3) + 1)
            lo, hi = (mu, hi) if 2 * f.sum() < m.n_electrons else (lo, mu)
        want = np.conj(v) @ np.diag(f) @ v.T            # <c+_p c_q> of one spin
        with tempfile.TemporaryDirectory() as tmp:
            toml = run(write_input(m, tmp, "UHFk"))
            self.assertAlmostEqual(read_energy(toml).total, 2 * (w * f).sum(), places=7)
            with np.load(os.path.join(tmp, "output", "green.npz")) as g:
                rho = density_matrix(m, g["green"])
        for s in (0, 1):
            np.testing.assert_allclose(rho[s::2, s::2], want, atol=1e-8)

    def test_chain(self):
        self.check("chain", 6, [((1, 0, 0), 0, 0, self.T1),
                                ((2, 0, 0), 0, 0, 0.3 * np.eye(2))])

    def test_honeycomb(self):
        second = [(r, i, i, 0.3 * np.eye(2)) for i in (0, 1)
                  for r in ((1, 0, 0), (0, 1, 0), (1, -1, 0))]
        self.check("honeycomb", (3, 4), second + [
            (r, 0, 1, self.T1) for r in ((0, 0, 0), (-1, 0, 0), (0, -1, 0))])


class TestInteractionEnergies(unittest.TestCase):
    """One iteration from a random state without any symmetry gives a state
    with complex, spin-mixing correlations between all orbitals, in which
    every term of the Hamiltonian has its own expectation value."""

    PARAM = dict(U=4.0, Up=2.3, J=0.7, Jp=0.45)
    REPULSION = dict(V=0.5, Vp=0.3, Vpp=0.2)
    HOP = dict(t=np.array([[1.0, 0.4 + 0.3j], [-0.2j, 0.6]]), tp=0.3, tpp=0.2)

    #: the lengths of the first three shells
    LENGTHS = {"honeycomb": (3 ** -0.5, 1.0, 2 * 3 ** -0.5), "chain": (1.0, 2.0, 3.0),
               "triangular": (1.0, 3 ** 0.5, 2.0)}

    def reference(self, name, m, rho):
        """``<H_X>`` of the whole lattice by type."""
        cellvecs, index = lattice_cells(m)
        orb = m.norb // m.sites_per_cell

        def mode(c, site, a, s):
            return 2 * (index[c] * m.norb + site * orb + a) + s

        total = {}
        for c in cellvecs:
            for site in range(m.sites_per_cell):
                terms = onsite_terms(lambda a, s: mode(c, site, a, s), orbitals=orb,
                                     **self.PARAM)
                for k, v in terms.items():
                    total.setdefault(k, []).extend(v)
        # bonds: every pair of sites, over the periodic images, by length
        vec, pos = np.array(m.vectors), np.array(m.positions)[::orb]
        sites = [(c, s) for c in cellvecs for s in range(m.sites_per_cell)]
        nbond = 0
        for (c1, s1), (c2, s2) in itertools.combinations(sites, 2):
            for w in itertools.product(*((-1, 0, 1) if s > 1 else (0,) for s in m.size)):
                d = np.array(c2) + np.array(w) * m.size - np.array(c1) + pos[s2] - pos[s1]
                length = np.linalg.norm(d @ vec)
                for v, l in zip(self.REPULSION.values(), self.LENGTHS[name]):
                    if abs(length - l) < 1e-9:
                        nbond += 1
                        for a, b, s, t in itertools.product(range(orb), range(orb), (0, 1),
                                                            (0, 1)):
                            p, q = mode(c1, s1, a, s), mode(c2, s2, b, t)
                            total["CoulombInter"].append(product(v, p, p, q, q))
        return {k: wick(v, rho) for k, v in total.items()}, nbond

    def random_state(self, m):
        """The density matrix and the energies of one iteration."""
        nvol, dim = int(np.prod(m.size)), 2 * m.norb
        rng = np.random.default_rng(3)
        g = rng.normal(size=(nvol, dim, dim)) + 1j * rng.normal(size=(nvol, dim, dim))
        g = (0.15 * (g + g.conj().transpose(0, 2, 1))).reshape(*m.size, dim, dim)
        g = np.fft.ifftn(g, axes=(0, 1, 2)).reshape(nvol, 2, m.norb, 2, m.norb)
        with tempfile.TemporaryDirectory() as tmp:
            w = write_input(m, os.path.join(tmp, "in"), "UHFk", overrides={
                "mode.param": {"IterationMax": 1, "Mix": 1.0},
                "file.input": {"initial": "start.npz"}})
            np.savez(w.toml.parent / "start.npz", green=g)
            toml = run(w)
            terms = {k[len("Energy_"):]: v for k, v in read_energy(toml).values.items()
                     if k.startswith("Energy_")}
            with np.load(w.toml.parent / "output" / "green.npz") as f:
                green = f["green"]
        rho = density_matrix(m, green)
        np.testing.assert_allclose(rho, rho.conj().T, atol=1e-12)
        self.assertAlmostEqual(np.trace(rho).real, m.n_electrons, places=8)
        return rho, terms

    def check(self, name, size, bonds_per_cell):
        m = lattice(name, size=size, n=2.0, T=0.3, orbitals=2, **self.PARAM,
                    **self.REPULSION, **self.HOP)
        nvol = int(np.prod(m.size))
        rho, terms = self.random_state(m)
        want, nbond = self.reference(name, m, rho)
        self.assertEqual(nbond, bonds_per_cell * nvol)
        self.assertEqual(set(terms) - {"Band", "Total"}, set(want))
        for k, v in want.items():
            with self.subTest(lattice=name, term=k):
                self.assertGreater(abs(v), 0.01)
                # the solver lists -<H_X>, the double-counting correction
                self.assertAlmostEqual(-terms[k], v, delta=1e-9 * max(1, abs(v)))
                self.assertLess(abs(v.imag), 1e-10)

    def test_honeycomb(self):
        self.check("honeycomb", (3, 3), 12)

    def test_ising_table(self):
        """An Ising row is ``J (n_up - n_dn)_i (n_up - n_dn)_j`` per bond."""
        bond = {((1, 0, 0), 1, 0): 0.7}
        m = from_tables(vectors=np.eye(3), positions=[(0, 0, 0), (0.4, 0, 0)], size=(5,),
                        n=1.0, T=0.3, interactions={"Ising": both_directions(bond)},
                        hopping=both_directions({((0, 0, 0), 0, 1): 0.5 + 0.2j, **{
                            k: -1.0 for k in bond}}))
        rho, terms = self.random_state(m)
        ops = []
        for c in range(5):
            for s, t in itertools.product((0, 1), (0, 1)):
                p, q = 4 * c + 2 + s, 4 * ((c + 1) % 5) + t
                ops.append(product(0.7 * (-1) ** (s + t), p, p, q, q))
        want = wick(ops, rho).real
        self.assertGreater(abs(want), 0.01)
        self.assertAlmostEqual(-terms["Ising"], want, places=9)

    def test_triangular(self):
        self.check("triangular", (5, 5), 9)

    def test_chain(self):
        self.check("chain", 7, 3)


class TestOrbitalRotation(unittest.TestCase):
    """The default U' and J' make the energy independent of the choice of the
    two equal orbitals; other values do not."""

    def energy(self, angle, **kw):
        c, s = np.cos(angle), np.sin(angle)
        rot = np.array([[c, -s], [s, c]])
        t = rot @ np.diag([1.0, 0.5]) @ rot.T
        m = lattice("chain", size=5, n=1.6, T=0.5, orbitals=2, t=t, U=2.0, J=0.4, **kw)
        with tempfile.TemporaryDirectory() as tmp:
            toml = run(write_input(m, tmp, "UHFk"))
            self.assertTrue(read_scf_status(toml).converged)
            return read_energy(toml).total

    def test_invariance(self):
        start = self.energy(0.0)
        for angle in (0.3, 0.7):
            self.assertAlmostEqual(self.energy(angle), start, delta=1e-9)

    def test_other_values_are_not_invariant(self):
        for kw in ({"Jp": 0.0}, {"Up": 2.0 - 0.4}):
            with self.subTest(**kw):
                self.assertGreater(abs(self.energy(0.7, **kw) - self.energy(0.0, **kw)), 1e-3)


class TestAntiferromagnet(unittest.TestCase):
    """The half-filled Hubbard model on the square lattice, U = 4, 8 x 8."""

    def gap_equation(self, size, U):
        """Energy and staggered moment ``m = <n_up - n_dn>`` of the
        antiferromagnetic mean field: 1/U = 1/(2N) sum_k 1/E_k, E_k =
        sqrt(e_k^2 + D^2), D = U m / 2 (k over the whole zone, T = 0)."""
        k = 2 * np.pi * np.arange(size) / size
        e = -2 * (np.cos(k)[:, None] + np.cos(k)).ravel()
        lo, hi = 1e-6, U
        for _ in range(200):
            mid = (lo + hi) / 2
            if np.mean(1 / np.sqrt(e ** 2 + mid ** 2)) / 2 > 1 / U:
                lo = mid
            else:
                hi = mid
        gap, n = lo, size ** 2
        moment = 2 * gap / U
        # both spins fill the lower band of n/2 k points; the constant is
        # U sum_i (n/2 - <n_up><n_dn>), <n_up><n_dn> = (1 - m^2)/4
        energy = -np.sum(np.sqrt(e ** 2 + gap ** 2)) + U * n / 2 - U * n * (1 - moment ** 2) / 4
        return energy, moment

    def test_energy_and_moment(self):
        energy, moment = self.gap_equation(8, 4.0)
        self.assertAlmostEqual(energy, -50.99788, places=5)
        self.assertAlmostEqual(moment, 0.692, places=3)
        m = lattice("square", size=(8, 8), n=1.0, t=1.0, U=4.0)
        with tempfile.TemporaryDirectory() as tmp:
            toml = run(write_input(m, tmp, "UHFk", magnetic_cell=(2, 2),
                                   overrides={"mode.param": {"2Sz": 0}}))
            self.assertTrue(read_scf_status(toml).converged)
            self.assertAlmostEqual(read_energy(toml).total, energy, places=6)
            with np.load(os.path.join(tmp, "output", "green.npz")) as f:
                rho = f["green_sublattice"][0]
        got = [(rho[0, a, 0, a] - rho[1, a, 1, a]).real for a in range(4)]
        # orbitals of the 2 x 2 cell in the order (0,0) (1,0) (0,1) (1,1)
        np.testing.assert_allclose(np.array(got) * np.sign(got[0]),
                                   moment * np.array([1, -1, -1, 1]), atol=1e-6)


class TestRPA(unittest.TestCase):
    def model(self, size=(32, 32)):
        """The two-orbital model of docs/tutorial/Hubbard/SC."""
        hop = both_directions({
            ((0, 1, 0), 0, 1): -0.0824, ((0, 0, 0), 0, 1): -0.226,
            ((1, 0, 0), 0, 0): 0.0475, ((1, 0, 0), 1, 1): 0.0475,
            ((-1, 0, 0), 0, 1): -0.0438, ((1, 1, 0), 0, 1): -0.115})
        rep = both_directions({
            ((0, 1, 0), 0, 1): 0.096, ((0, 0, 0), 0, 1): 0.32,
            ((1, 0, 0), 0, 0): 0.2048, ((1, 0, 0), 1, 1): 0.2048,
            ((-1, 0, 0), 0, 1): 0.096, ((1, 1, 0), 0, 1): 0.2048})
        return from_tables(
            vectors=[(1, 0, 0), (0, 1, 0), (0, 0, 1)], positions=[(0, 0, 0), (0, 0.5, 0)],
            size=size, n=1.5, T=0.1, hopping=hop,
            interactions={"CoulombIntra": {((0, 0, 0), a, a): 0.4 for a in (0, 1)},
                          "CoulombInter": rep})

    def test_same_susceptibility_as_the_tutorial_files(self):
        m = self.model((8, 8))
        self.assertEqual((m.filling, m.site_of), (0.75, (0, 1)))
        with tempfile.TemporaryDirectory() as tmp:
            w = write_input(m, os.path.join(tmp, "a"), "RPA",
                            overrides={"mode.param": {"Nmat": 64}})
            chi = read_chiq(run(w))
            # the same input file with the definition files of the tutorial
            other = os.path.join(tmp, "b")
            os.mkdir(other)
            for name in ("geom.dat", "transfer.dat", "coulombintra.dat", "coulombinter.dat"):
                with open(os.path.join(_SC, name)) as f, \
                        open(os.path.join(other, name), "w") as g:
                    g.write(f.read())
            with open(w.toml) as f, open(os.path.join(other, "input.toml"), "w") as g:
                g.write(f.read())
            with _chdir(other):
                qlms.run(input_file="input.toml")
            ref = read_chiq(os.path.join(other, "input.toml"))
        self.assertGreater(float(np.max(abs(ref.values))), 0.1)
        np.testing.assert_allclose(chi.values, ref.values, atol=1e-12)

    def test_without_interaction(self):
        m = lattice("honeycomb", size=(4, 4), n=0.9, T=0.4, t=1.0)
        with tempfile.TemporaryDirectory() as tmp:
            run(write_input(m, tmp, "RPA", overrides={"mode.param": {"Nmat": 32}}))
            self.assertTrue(os.path.exists(os.path.join(tmp, "output", "chi0q.npz")))

    def test_every_local_term_is_accepted(self):
        m = lattice("square", size=(4, 4), n=1.6, T=0.5, orbitals=2, U=1.0, J=0.2, V=0.1)
        with tempfile.TemporaryDirectory() as tmp:
            toml = run(write_input(m, tmp, "RPA", overrides={"mode.param": {"Nmat": 32}}))
            self.assertTrue(np.all(np.isfinite(read_chiq(toml).values)))


if __name__ == "__main__":
    unittest.main()
