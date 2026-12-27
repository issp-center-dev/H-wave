#!/usr/bin/env python3

"""Spinful RPA antisymmetrized interaction vertex (issue #137).

The spinful (enable_spin_orbital) general solve resums a single vertex
tensor; ring-only content left every spin-flip pair slot of chiq at the
bare bubble. The vertex is now the antisymmetrized bare particle-hole
vertex Gamma = D + crossed(D)|on-site.

Ground truths used here, in decreasing independence:
  1. exact diagonalization of a genuinely spinful interacting lattice
     model (2 sites x 2 orbitals, dim 256): dchi/dV at V -> 0 must
     equal the RPA first order once the Hartree-Fock self-energy
     insertion (computed from the same free model) is removed;
  2. the vertex EXTRACTED from the solver itself,
     W = chi0^-1 (dchi/dU) chi0^-1, against the analytic D + X slots;
  3. the spin-conserving limit: density slots must match the spin-free
     (non-spin-orbital ring) solve, spin-flip slots the adjudicated
     ring+ladder transverse series, as the spin flip eps -> 0.

Tests must run from the repository root.
"""

import os
import tempfile
import unittest

import numpy as np

import hwave.qlmsio.read_input_k as read_input_k
import hwave.solver.rpa as solver_rpa
from tests.gpu_requirement import gpu_or_skip
from tests.bit_identity import assert_same_values


T = 0.5
BETA = 1.0 / T
MU = 0.2
THOP = 0.7 + 0.3j
LSO = 0.35 + 0.15j


def _write_geom(d, nd):
    with open(os.path.join(d, "geom.dat"), "w") as f:
        f.write("1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n%d\n" % nd)
        for _ in range(nd):
            f.write("0.0 0.0 0.0\n")


def _run_rpa(d, inter, lx, nmat, so=True, scheme="general",
             calc_type="ring", exchange=None, gpu=False):
    param = {"T": T, "mu": MU, "CellShape": [lx, 1, 1],
             "SubShape": [1, 1, 1], "Nmat": nmat,
             "matsubara_frequency": "all", "coeff_tail": 1.0,
             "gpu": gpu}
    if exchange is not None:
        param["spinful_vertex_exchange"] = exchange
    info_mode = {"mode": "RPA", "param": param,
                 "enable_spin_orbital": so, "calc_scheme": scheme,
                 "calc_type": calc_type}
    io = read_input_k.QLMSkInput({"path_to_input": d, "interaction": inter})
    solver = solver_rpa.RPA(io.get_param("ham"), {}, info_mode)
    gi = io.get_param("green")
    out = os.path.join(d, "out")
    os.makedirs(out, exist_ok=True)
    solver.solve(gi, out)
    return solver, gi


class TestVertexExtraction(unittest.TestCase):
    """Extract W = chi0^-1 (dchi/dU) chi0^-1 from the solver on a
    1-orbital spinful chain with CoulombIntra U: it must be the
    antisymmetrized vertex D + X (in units of U: -1 on the density
    slots (uu),(dd)+(dd),(uu); +1 on the spin-flip pair diagonal
    (ud),(ud)+(du),(du)), q-independent. With
    spinful_vertex_exchange = false only D must remain (the pre-#137
    ring-only content)."""

    LX = 4
    NMAT = 256

    def _write(self, d, u):
        _write_geom(d, 2)
        with open(os.path.join(d, "transfer.dat"), "w") as f:
            f.write("hdr\n2\n3\n1 1 1\n")
            for i in (1, 2):
                f.write(" 1 0 0 %d %d %.12f %.12f\n"
                        % (i, i, THOP.real, THOP.imag))
                f.write("-1 0 0 %d %d %.12f %.12f\n"
                        % (i, i, np.conj(THOP).real, np.conj(THOP).imag))
            f.write(" 0 0 0 1 2 %.12f %.12f\n" % (LSO.real, LSO.imag))
            f.write(" 0 0 0 2 1 %.12f %.12f\n" % (LSO.real, -LSO.imag))
            f.write(" 0 0 0 1 1 0.10 0.0\n")
            f.write(" 0 0 0 2 2 -0.10 0.0\n")
        inter = {"path_to_input": d, "Geometry": "geom.dat",
                 "Transfer": "transfer.dat"}
        if u != 0.0:
            with open(os.path.join(d, "coulombintra.dat"), "w") as f:
                f.write("hdr\n1\n1\n1\n")
                f.write(" 0 0 0 1 1 %.12f 0.0\n" % u)
            inter["CoulombIntra"] = "coulombintra.dat"
        return inter

    def _chiq(self, u, exchange):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        inter = self._write(tmp.name, u)
        _, gi = _run_rpa(tmp.name, inter, self.LX, self.NMAT,
                         exchange=exchange)
        key = "chi0q" if u == 0.0 else "chiq"
        arr = np.asarray(gi[key])
        nf = arr.shape[0]
        return arr.reshape(nf, self.LX, 4, 4)[nf // 2]

    def _extract(self, exchange):
        U1, U2 = 0.02, 0.04
        chi0 = self._chiq(0.0, exchange)
        d1 = (self._chiq(U1, exchange) - chi0) / U1
        d2 = (self._chiq(U2, exchange) - chi0) / U2
        dchi = 2 * d1 - d2                       # Richardson
        W = np.zeros((self.LX, 4, 4), dtype=complex)
        for q in range(self.LX):
            inv = np.linalg.inv(chi0[q])
            W[q] = inv @ dchi[q] @ inv
        return W

    def test_antisymmetrized_vertex(self):
        D = np.zeros((4, 4))
        D[0, 3] = D[3, 0] = -1.0                 # (uu),(dd) direct
        X = np.zeros((4, 4))
        X[1, 1] = X[2, 2] = +1.0                 # (ud),(ud) exchange
        W = self._extract(True)
        for q in range(self.LX):
            self.assertLess(np.abs(W[q] - D - X).max(), 2e-3)

    def test_ring_only_optout(self):
        D = np.zeros((4, 4))
        D[0, 3] = D[3, 0] = -1.0
        W = self._extract(False)
        for q in range(self.LX):
            self.assertLess(np.abs(W[q] - D).max(), 2e-3)

    def test_flag_rejects_non_bool(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        inter = self._write(tmp.name, 0.1)
        with self.assertRaises(ValueError):
            _run_rpa(tmp.name, inter, self.LX, 16, exchange="true")


class TestSpinConservingLimits(unittest.TestCase):
    """As the spin flip eps -> 0, for EVERY interaction type: the
    density slots of the spinful chiq must converge to the spin-free
    (non-spin-orbital ring) result, and the spin-flip slots to the
    adjudicated ring+ladder transverse series. PairLift is the
    documented exception on the transverse side: the spin-free
    ring+ladder path's ham_pm table has -- correctly, and permanently --
    a zero PairLift entry ('outside both used blocks',
    RPA._assemble_transverse_vertex), while the antisymmetrized general
    solve's own chiq keeps PairLift's content, mediated by the spin-flip
    (t_so-like) hop -- exact diagonalization sides with the spinful
    result (TestFirstOrderAgainstED).

    AGREEMENT PIN (flipped from a loose bound, #110 campaign Phase S
    Task 4): pre-Phase-S, ``RPA._build_transverse_channel``'s spinful
    branch sliced chi0 BEFORE solving (issue #110), so there was no
    reliable PRODUCTION ``chiq_pm`` for a genuinely spinful (so=True)
    ring+ladder PairLift run to compare against directly -- this test
    used to fall back to a loose bound (``1e-4 < dev < 2e-2``) on the gap
    between the KNOWN-CORRECT general-chiq slice (unaffected by #110,
    since it never used ``calc_type="ring+ladder"``) and the spin-free
    ring+ladder ``chiq_pm`` (which structurally, and still correctly,
    excludes PairLift's content entirely). Now that
    ``RPA._extract_transverse_from_dressed`` (Phase S) computes the
    spinful ring+ladder ``chiq_pm`` correctly, that same general-chiq
    slice and PRODUCTION's own spinful ``chiq_pm`` are the IDENTICAL
    quantity (both are ``chi_dressed[..., :norb, norb:, :norb, norb:]``
    on the SAME antisymmetrized general solve -- ``calc_type="ring+
    ladder"`` adds the ladder/``chiq_pm`` output on top of the
    longitudinal solve, without altering it), so they must now agree
    EXACTLY rather than merely within a bound.
    DERIVATION-RECORDED EXPECTED-VALUE CHANGE (measured, this campaign):
    at eps=1e-4, ``max|pm1 - production_chiq_pm| == 0.0`` (bit-for-bit),
    replacing the old loose-bound comparison entirely (the spin-free
    ``chiq_pm`` reference the old bound used remains PairLift-blind by
    construction -- an unrelated, permanent structural fact about
    ring+ladder's ham_pm table, not a #110 symptom, and is not reused for
    the new assertion so the two are not conflated -- see the
    ``tests/test_spinful_transverse_ed.py::TestTask4GranuleCampaign``
    docstring for the independent TotalNED confirmation that PairLift's
    transverse content is genuinely nonzero once a Sz-breaking one-body
    term is present, matching the finding here)."""

    LX = 4
    NORB = 2
    NMAT = 256
    EPS = 1e-4
    T00, T11, T01 = 0.7 + 0.3j, 0.5 - 0.2j, 0.25 + 0.15j
    E0, E1 = 0.10, -0.05

    V = 0.3
    # PairHop declared as a complex Hermitian pair (P, conj P): its
    # symmetrisation conjugates (#100) and the crossing must preserve
    # the complex phase -- a real-only fixture cannot see either
    # PairHop is declared COMPLEX (P, conj P). In solver storage the
    # spinful spin-flip slice and chiq_pm are already in the same
    # pair frame, so the relation between them is DIRECT equality -- an
    # earlier revision compared them through a conjugation, which holds
    # only for real declarations and pushed the transverse vertex into
    # the wrong orientation before exact diagonalization caught it.
    PHV = 0.3 * np.exp(0.4j)
    TYPES = {
        "CoulombIntra": [(0, 0, 0.3)],
        "CoulombInter": [(0, 1, 0.3), (1, 0, 0.3)],
        "Hund": [(0, 1, 0.3), (1, 0, 0.3)],
        "Ising": [(0, 1, 0.3), (1, 0, 0.3)],
        "Exchange": [(0, 1, 0.3), (1, 0, 0.3)],
        "PairLift": [(0, 1, 0.3), (1, 0, 0.3)],
        "PairHop": [(0, 1, PHV), (1, 0, np.conj(PHV))],
    }

    def _write(self, d, so, eps, tname):
        nd = 2 * self.NORB if so else self.NORB
        _write_geom(d, nd)
        hop = {(0, 0): self.T00, (1, 1): self.T11,
               (0, 1): self.T01, (1, 0): self.T01}
        def idx(o, s):
            return (2 * o + s if so else o) + 1
        smax = 2 if so else 1
        with open(os.path.join(d, "transfer.dat"), "w") as f:
            f.write("hdr\n%d\n3\n1 1 1\n" % nd)
            for (a, b), t in hop.items():
                for s in range(smax):
                    f.write(" 1 0 0 %d %d %.12f %.12f\n"
                            % (idx(a, s), idx(b, s), t.real, t.imag))
                    f.write("-1 0 0 %d %d %.12f %.12f\n"
                            % (idx(a, s), idx(b, s),
                               np.conj(hop[(b, a)]).real,
                               np.conj(hop[(b, a)]).imag))
            for o, e in ((0, self.E0), (1, self.E1)):
                for s in range(smax):
                    f.write(" 0 0 0 %d %d %.12f 0.0\n"
                            % (idx(o, s), idx(o, s), e))
            if so and eps != 0.0:
                z = eps * (1.0 + 0.5j)
                for o in range(self.NORB):
                    f.write(" 0 0 0 %d %d %.12g %.12g\n"
                            % (idx(o, 0), idx(o, 1), z.real, z.imag))
                    f.write(" 0 0 0 %d %d %.12g %.12g\n"
                            % (idx(o, 1), idx(o, 0), z.real, -z.imag))
        fn = tname.lower() + ".dat"
        ents = self.TYPES[tname]
        with open(os.path.join(d, fn), "w") as f:
            f.write("hdr\n%d\n%d\n%s\n" % (self.NORB, len(ents),
                                           " ".join("1" * len(ents))))
            for a, b, v in ents:
                v = complex(v)
                f.write(" 0 0 0 %d %d %.12f %.12f\n"
                        % (a + 1, b + 1, v.real, v.imag))
        return {"path_to_input": d, "Geometry": "geom.dat",
                "Transfer": "transfer.dat", tname: fn}

    def _run(self, so, eps, tname, calc_type="ring"):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        inter = self._write(tmp.name, so, eps, tname)
        return _run_rpa(tmp.name, inter, self.LX, self.NMAT, so=so,
                        calc_type=calc_type)

    def test_all_types(self):
        LX, NORB = self.LX, self.NORB
        ND = 2 * NORB
        for tname in self.TYPES:
            with self.subTest(type=tname):
                # the density oracle is the genuinely NON-spin-orbital
                # ring solve (round-1 review: an eps=0 spin-orbital run
                # shares the spin-orbital interaction reshaping with the
                # eps!=0 run, so a Fierz-replacement defect could cancel
                # between them; the non-SO reader path cannot share it)
                _, g0 = self._run(False, 0.0, tname)
                s1, g1 = self._run(True, self.EPS, tname)
                self.assertEqual(s1.spin_mode, "spinful")
                c0 = np.asarray(g0["chiq"])
                c1 = np.asarray(g1["chiq"])
                nf = c0.shape[0]
                r0 = c0.reshape(nf, LX, ND, ND, ND, ND)[nf // 2]
                r1 = c1.reshape(nf, LX, ND, ND, ND, ND)[nf // 2]
                mask = np.abs(r0) > 1e-12
                self.assertLess(np.abs((r1 - r0)[mask]).max(), 1e-7)
                _, gpm = self._run(False, 0.0, tname,
                                   calc_type="ring+ladder")
                pm_ref = np.asarray(gpm["chiq_pm"])
                nfp = pm_ref.shape[0]
                pm_ref = pm_ref.reshape(nfp, LX, NORB, NORB, NORB,
                                        NORB)[nfp // 2]
                up, dn = slice(0, NORB), slice(NORB, ND)
                # both objects are stored in the same pair frame, so
                # they must agree elementwise (verified against exact
                # diagonalization; a conjugation here would only hold
                # for real declarations)
                pm1 = r1[:, up, dn, up, dn]
                if tname == "PairLift":
                    # AGREEMENT PIN (see class docstring for the flip's
                    # derivation): production's OWN spinful ring+ladder
                    # chiq_pm must now equal pm1 exactly, not merely
                    # within the old loose bound against the (still
                    # correctly PairLift-blind) spin-free reference.
                    s2, g2 = self._run(True, self.EPS, tname,
                                       calc_type="ring+ladder")
                    self.assertEqual(s2.spin_mode, "spinful")
                    pm_prod = np.asarray(g2["chiq_pm"])
                    nfp2 = pm_prod.shape[0]
                    pm_prod = pm_prod.reshape(
                        nfp2, LX, NORB, NORB, NORB, NORB)[nfp2 // 2]
                    dev_prod = np.abs(pm1 - pm_prod).max()
                    self.assertLess(dev_prod, 1e-10, dev_prod)
                else:
                    dev = np.abs(pm1 - pm_ref).max()
                    self.assertLess(dev, 1e-7)


class TestExchangeTensorStructure(unittest.TestCase):
    """Structural pins on ham_spinful_exchange itself (round-1 review):
    the crossing must be built from PRE-fold on-site declarations only,
    and its density-pair projection must vanish for every type.

    The third pin used to be "non-spin-orbital runs must not construct
    it at all"; issue #174 falsified that premise (the npz routes reach
    the spinful solve with the flag off), so it is now a pin on the
    SOLVE instead -- see
    ``test_non_spinful_solve_does_not_consume_exchange``.

    The tensor is materialized lazily, so the pins below call
    ``ham_info.spinful_exchange()`` explicitly rather than reading the
    ``ham_spinful_exchange`` cache, which construction alone leaves at
    ``None`` for every mode."""

    LX = 4

    def _solver(self, so, subshape, tname, ents, norb_phys=1):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        d = tmp.name
        nd = (2 * norb_phys) if so else norb_phys
        _write_geom(d, nd)
        with open(os.path.join(d, "transfer.dat"), "w") as f:
            f.write("hdr\n%d\n2\n1 1\n" % nd)
            for i in range(1, nd + 1):
                f.write(" 1 0 0 %d %d %.12f %.12f\n"
                        % (i, i, THOP.real, THOP.imag))
                f.write("-1 0 0 %d %d %.12f %.12f\n"
                        % (i, i, np.conj(THOP).real, np.conj(THOP).imag))
            if so:
                for o in range(norb_phys):
                    f.write(" 0 0 0 %d %d %.12f %.12f\n"
                            % (2 * o + 1, 2 * o + 2, LSO.real, LSO.imag))
                    f.write(" 0 0 0 %d %d %.12f %.12f\n"
                            % (2 * o + 2, 2 * o + 1, LSO.real, -LSO.imag))
        fn = tname.lower() + ".dat"
        with open(os.path.join(d, fn), "w") as f:
            f.write("hdr\n%d\n%d\n%s\n" % (norb_phys, len(ents),
                                           " ".join("1" * len(ents))))
            for r, a, b, v in ents:
                v = complex(v)
                f.write("%3d 0 0 %d %d %.12f %.12f\n"
                        % (r, a + 1, b + 1, v.real, v.imag))
        inter = {"path_to_input": d, "Geometry": "geom.dat",
                 "Transfer": "transfer.dat", tname: fn}
        param = {"T": T, "mu": MU, "CellShape": [self.LX, 1, 1],
                 "SubShape": list(subshape), "Nmat": 16, "matsubara_frequency": "all",
                 "coeff_tail": 1.0}
        info_mode = {"mode": "RPA", "param": param,
                     "enable_spin_orbital": so,
                     "calc_scheme": "general"}
        io = read_input_k.QLMSkInput(
            {"path_to_input": d, "interaction": inter})
        return solver_rpa.RPA(io.get_param("ham"), {}, info_mode)

    def test_folded_offsite_is_not_crossed(self):
        """SubShape folding maps an off-site bond to r = 0 between
        supercell orbitals; the crossing must stay empty (the direct
        folded interaction itself must remain)."""
        solver = self._solver(True, (2, 1, 1), "CoulombInter",
                              [(1, 0, 0, 0.3), (-1, 0, 0, 0.3)])
        self.assertIsNone(solver.ham_info.spinful_exchange())
        self.assertTrue(np.any(np.abs(solver.ham_info.ham_inter_q) > 1e-12))

    def test_cell_aliased_offsite_is_not_crossed(self):
        """A declared displacement equal to the cell length aliases onto
        grid index zero; it is off-site by declaration and must not be
        crossed."""
        solver = self._solver(True, (1, 1, 1), "CoulombInter",
                              [(self.LX, 0, 0, 0.3),
                               (-self.LX, 0, 0, 0.3)])
        self.assertIsNone(solver.ham_info.spinful_exchange())

    def test_non_spinful_solve_does_not_consume_exchange(self):
        """RESTATED for issue #174 (was
        ``test_non_spin_orbital_builds_no_exchange``).

        FALSIFIED PREMISE. The old pin asserted that a
        non-``enable_spin_orbital`` run builds no crossing at all,
        encoding ``_make_ham_inter``'s comment that "no other mode
        consumes it". That is false: ``RPA._calc_epsilon_k`` takes the
        spin-orbital branch UNCONDITIONALLY for the ``trans_mod`` /
        ``green_init`` npz routes, so a spin-mixing H0 supplied through
        an npz reaches ``spin_mode == 'spinful'`` -- and therefore the
        one solve branch that DOES consume the crossing -- with
        ``enable_spin_orbital = False``. Gating construction on the flag
        silently downgraded that solve to the pre-#137 ring-only vertex
        (measured 1.7e-02, 12.2% relative in ``chiq``; issue #174,
        regression-tested in ``tests/test_rpa_spinful_npz_general.py``).
        The crossing is now built for every run.

        WHAT REPLACES IT. The invariant is about the SOLVE, not the
        build: only the ``spin_mode == 'spinful'`` branch of
        ``RPA._solve_impl`` reads the crossing; the ``spin-free`` and
        ``spin-diag`` branches take ``_fierz_long()``, except when the
        one-body term is declared with a spin index (#335; see
        ``tests/test_rpa_zero_soc_spin_flip.py``), which this run's is not.
        Since the crossing is materialized lazily by
        ``Interaction.spinful_exchange()`` (the round-2 review's memory
        fix -- the tensor is (ns*norb)^4 complex128, 1.6 GB at norb=50,
        so it must not be pinned by solves that never read it), "does
        not consume" is now DIRECTLY observable: a non-spinful solve
        leaves the ``ham_spinful_exchange`` cache at ``None``.

        Pinned here in three ways: the output ``chiq`` is bitwise
        independent of ``spinful_vertex_exchange`` (the switch that
        selects between consuming the crossing and taking the
        ``_fierz_long()`` fallback); the cache is still ``None`` after
        the solve; and an explicit ``spinful_exchange()`` call does
        produce a tensor, so its absence is laziness, not emptiness.
        """
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        d = tmp.name
        _write_geom(d, 1)
        with open(os.path.join(d, "transfer.dat"), "w") as f:
            f.write("hdr\n1\n2\n1 1\n")
            f.write(" 1 0 0 1 1 %.12f %.12f\n" % (THOP.real, THOP.imag))
            f.write("-1 0 0 1 1 %.12f %.12f\n"
                    % (np.conj(THOP).real, np.conj(THOP).imag))
        with open(os.path.join(d, "coulombintra.dat"), "w") as f:
            f.write("hdr\n1\n1\n1\n")
            f.write(" 0 0 0 1 1 0.300000 0.0\n")
        inter = {"path_to_input": d, "Geometry": "geom.dat",
                 "Transfer": "transfer.dat",
                 "CoulombIntra": "coulombintra.dat"}

        s_on, g_on = _run_rpa(d, inter, self.LX, 16, so=False,
                              exchange=True)
        s_off, g_off = _run_rpa(d, inter, self.LX, 16, so=False,
                                exchange=False)
        # the run really is non-spinful (else the pin would be vacuous)
        self.assertNotEqual(s_on.spin_mode, "spinful")
        assert_same_values(np.asarray(g_on["chiq"]),
                           np.asarray(g_off["chiq"]))
        # the solve never touched the crossing: the cache is untouched
        self.assertIsNone(s_on.ham_info.ham_spinful_exchange)
        self.assertFalse(s_on.ham_info._spinful_exchange_built)
        # ... and that is laziness, not emptiness -- this input DOES
        # source a crossing, as an explicit materialization shows
        self.assertIsNotNone(s_on.ham_info.spinful_exchange())

    def test_aggregate_coulomb_mixed_sources_onsite_only(self):
        """The aggregate Coulomb input (split into intra + inter parts)
        with mixed on-site AND off-site content, under sublattice
        folding: the exchange tensor must equal that of a run given ONLY
        the on-site declarations, while the direct interaction keeps the
        folded off-site part (round-2 review: the aggregate split is the
        one sourcing branch the other structural pins do not reach)."""
        mixed = [(0, 0, 0, 0.3), (1, 0, 0, 0.2), (-1, 0, 0, 0.2)]
        onsite = [(0, 0, 0, 0.3)]
        s_mixed = self._solver(True, (2, 1, 1), "Coulomb", mixed)
        s_onsite = self._solver(True, (2, 1, 1), "Coulomb", onsite)
        Xm = s_mixed.ham_info.spinful_exchange()
        Xo = s_onsite.ham_info.spinful_exchange()
        self.assertIsNotNone(Xm)
        assert_same_values(Xm, Xo)
        # the folded off-site direct part must survive in ham_inter_q
        self.assertGreater(
            np.abs(np.asarray(s_mixed.ham_info.ham_inter_q)
                   - np.asarray(s_onsite.ham_info.ham_inter_q)).max(),
            1e-12)

    def test_pairhop_mixed_folded_sources_onsite_only(self):
        """Complex Hermitian PairHop with an off-site pair alongside the
        on-site pair, under folding: pins the PairHop slot layout, the
        conjugating symmetrisation's phase preservation AND the pre-fold
        exclusion together."""
        P = 0.3 * np.exp(0.4j)
        mixed = [(0, 0, 1, P), (0, 1, 0, np.conj(P)),
                 (1, 0, 1, 0.2), (-1, 1, 0, 0.2)]
        onsite = [(0, 0, 1, P), (0, 1, 0, np.conj(P))]
        s_mixed = self._solver(True, (2, 1, 1), "PairHop", mixed,
                               norb_phys=2)
        s_onsite = self._solver(True, (2, 1, 1), "PairHop", onsite,
                                norb_phys=2)
        Xm = s_mixed.ham_info.spinful_exchange()
        Xo = s_onsite.ham_info.spinful_exchange()
        self.assertIsNotNone(Xm)
        assert_same_values(Xm, Xo)
        # the complex phase must survive into the crossing
        self.assertGreater(np.abs(Xm.imag).max(), 1e-3)

    def test_density_projection_vanishes_all_types(self):
        """project_density_pairs(X) == 0 structurally: the reduced spinful
        scheme must be unaffected by the crossing."""
        from hwave.solver.density_projection import project_density_pairs
        cases = TestSpinConservingLimits.TYPES
        for tname, ents in cases.items():
            with self.subTest(type=tname):
                solver = self._solver(
                    True, (1, 1, 1), tname,
                    [(0, a, b, v) for (a, b, v) in ents], norb_phys=2)
                X = solver.ham_info.spinful_exchange()
                self.assertIsNotNone(X)
                nd = X.shape[0]
                proj = project_density_pairs(
                    np.tile(X, (1, 1, 1, 1, 1)).reshape(1, *(nd,) * 4),
                    1, nd, np)
                self.assertLess(np.abs(proj).max(), 1e-14)


class TestOptOutWithActiveFierz(unittest.TestCase):
    """spinful_vertex_exchange = false must reproduce the pre-#137
    vertex ham_inter + fierz (round-2 review: the one-orbital
    CoulombIntra opt-out fixture has fierz = 0, so the lazy closure's
    fierz path was unexercised). On-site CoulombInter carries a nonzero
    Fierz tensor; in the spin-conserving limit the ring-only density
    slots must match the non-spin-orbital ring solve (which uses
    ham_inter + fierz), and the spin-flip slots must remain the BARE
    bubble."""

    def test_ring_only_matches_fierz_path(self):
        h = TestSpinConservingLimits
        t = h("test_all_types")
        LX, NORB = h.LX, h.NORB
        ND = 2 * NORB
        tname = "CoulombInter"
        # non-SO ring reference (ham_inter + fierz path by construction)
        tmp1 = tempfile.TemporaryDirectory()
        self.addCleanup(tmp1.cleanup)
        inter1 = t._write(tmp1.name, False, 0.0, tname)
        _, g0 = _run_rpa(tmp1.name, inter1, LX, h.NMAT, so=False)
        # spinful run at small eps with the exchange DISABLED
        tmp2 = tempfile.TemporaryDirectory()
        self.addCleanup(tmp2.cleanup)
        inter2 = t._write(tmp2.name, True, h.EPS, tname)
        s1, g1 = _run_rpa(tmp2.name, inter2, LX, h.NMAT, so=True,
                          exchange=False)
        self.assertEqual(s1.spin_mode, "spinful")
        c0 = np.asarray(g0["chiq"])
        c1 = np.asarray(g1["chiq"])
        nf = c0.shape[0]
        r0 = c0.reshape(nf, LX, ND, ND, ND, ND)[nf // 2]
        r1 = c1.reshape(nf, LX, ND, ND, ND, ND)[nf // 2]
        mask = np.abs(r0) > 1e-12
        self.assertLess(np.abs((r1 - r0)[mask]).max(), 1e-7)
        # ring-only spin-flip slots: bare bubble (no interaction
        # correction) -- compare against the spinful chi0q
        b1 = np.asarray(g1["chi0q"]).reshape(nf, LX, ND, ND, ND, ND)[
            nf // 2]
        up, dn = slice(0, NORB), slice(NORB, ND)
        self.assertLess(
            np.abs(r1[:, up, dn, up, dn]
                   - b1[:, up, dn, up, dn]).max(), 1e-7)


class TestNonSpinfulUnaffected(unittest.TestCase):
    """The flag and the exchange machinery must be invisible outside
    spinful mode: a non-spin-orbital run gives bitwise identical chiq
    for both flag values."""

    def test_bitwise(self):
        results = []
        for flag in (True, False):
            tmp = tempfile.TemporaryDirectory()
            self.addCleanup(tmp.cleanup)
            d = tmp.name
            _write_geom(d, 1)
            with open(os.path.join(d, "transfer.dat"), "w") as f:
                f.write("hdr\n1\n2\n1 1\n")
                f.write(" 1 0 0 1 1 %.12f %.12f\n"
                        % (THOP.real, THOP.imag))
                f.write("-1 0 0 1 1 %.12f %.12f\n"
                        % (np.conj(THOP).real, np.conj(THOP).imag))
            with open(os.path.join(d, "coulombintra.dat"), "w") as f:
                f.write("hdr\n1\n1\n1\n")
                f.write(" 0 0 0 1 1 0.3 0.0\n")
            inter = {"path_to_input": d, "Geometry": "geom.dat",
                     "Transfer": "transfer.dat",
                     "CoulombIntra": "coulombintra.dat"}
            _, gi = _run_rpa(d, inter, 4, 32, so=False, exchange=flag)
            results.append(np.asarray(gi["chiq"]))
        assert_same_values(results[0], results[1])


class TestSpinfulGpuEquivalence(unittest.TestCase):
    """CPU/CuPy equivalence of the spinful solve with BOTH the exchange
    and Fierz tensors active, for both flag values (round-2 review:
    the committed GPU tests cover only non-spin-orbital CoulombIntra).
    Skips without a usable CUDA device."""

    def test_cpu_gpu_match(self):
        gpu_or_skip()
        h = TestSpinConservingLimits
        t = h("test_all_types")
        for flag in (True, False):
            with self.subTest(flag=flag):
                out = {}
                for gpu in (False, True):
                    tmp = tempfile.TemporaryDirectory()
                    self.addCleanup(tmp.cleanup)
                    inter = t._write(tmp.name, True, h.EPS,
                                     "CoulombInter")
                    _, gi = _run_rpa(tmp.name, inter, h.LX, 64,
                                     so=True, exchange=flag, gpu=gpu)
                    out[gpu] = np.asarray(gi["chiq"])
                np.testing.assert_allclose(out[True], out[False],
                                           atol=1e-10)


class TestFirstOrderAgainstED(unittest.TestCase):
    """Exact diagonalization oracle on a genuinely spinful interacting
    model: 2 sites x 2 orbitals x 2 spins (dim 256), complex hoppings,
    orbital mixing and a LARGE spin flip. dchi/dV at V -> 0 minus the
    Hartree-Fock self-energy-insertion piece must equal the RPA first
    order. This pins the crossing construction for a same-orbital
    density type (CoulombIntra), a spin-exchange type (Exchange) and
    the type ring+ladder cannot represent (PairLift)."""

    LX = 2
    NORB = 2
    NSO = 4
    NMODE = 8
    DIM = 256
    NMAT = 512
    T00, T11, T01 = 0.7 + 0.3j, 0.5 - 0.2j, 0.25 + 0.15j
    E0, E1 = 0.10, -0.05

    @classmethod
    def _mode(cls, j, o, s):
        return cls.NSO * j + 2 * o + s

    @classmethod
    def setUpClass(cls):
        H1 = np.zeros((cls.NMODE, cls.NMODE), dtype=complex)
        hop = {(0, 0): cls.T00, (1, 1): cls.T11,
               (0, 1): cls.T01, (1, 0): cls.T01}
        for j in range(cls.LX):
            jp = (j + 1) % cls.LX
            for (a, b), t in hop.items():
                for s in range(2):
                    H1[cls._mode(jp, a, s), cls._mode(j, b, s)] += t
                    H1[cls._mode(j, a, s), cls._mode(jp, b, s)] += \
                        np.conj(hop[(b, a)])
            for o, e in ((0, cls.E0), (1, cls.E1)):
                for s in range(2):
                    H1[cls._mode(j, o, s), cls._mode(j, o, s)] += e
            for o in range(cls.NORB):
                H1[cls._mode(j, o, 0), cls._mode(j, o, 1)] += LSO
                H1[cls._mode(j, o, 1), cls._mode(j, o, 0)] += np.conj(LSO)
        cls.H1 = H1
        ops = []
        for p in range(cls.NMODE):
            c = np.zeros((cls.DIM, cls.DIM))
            for st in range(cls.DIM):
                if (st >> p) & 1:
                    sign = (-1) ** bin(st & ((1 << p) - 1)).count("1")
                    c[st ^ (1 << p), st] = sign
            ops.append(c.astype(complex))
        cls.C = ops
        cls.CD = [c.conj().T for c in ops]
        cls.hop = hop

    # Complex Hermitian-closed PairHop pair (P, conj P). Since the
    # bubble-pair convention fix (issue #139) the longitudinal ring
    # response follows the DOCUMENTED Hamiltonian, so the ED model
    # below uses the documented orientation. Real declarations are
    # orientation-blind.
    PHV = 0.3 * np.exp(0.4j)

    def _h_int(self, tname, v):
        C, CD, mode = self.C, self.CD, self._mode
        H = np.zeros((self.DIM, self.DIM), dtype=complex)
        for j in range(self.LX):
            if tname == "PairHop":
                A = (CD[mode(j, 0, 0)] @ C[mode(j, 1, 0)]
                     @ CD[mode(j, 0, 1)] @ C[mode(j, 1, 1)])
                coef = v * self.PHV / 0.3
                H = H + coef * A + np.conj(coef) * A.conj().T
            elif tname == "CoulombIntra":
                H += v * (CD[mode(j, 0, 0)] @ C[mode(j, 0, 0)]
                          @ CD[mode(j, 0, 1)] @ C[mode(j, 0, 1)])
            elif tname == "Exchange":
                for a, b in ((0, 1), (1, 0)):
                    H += v * (CD[mode(j, a, 0)] @ C[mode(j, b, 0)]
                              @ CD[mode(j, b, 1)] @ C[mode(j, a, 1)])
            elif tname == "PairLift":
                A = (CD[mode(j, 0, 0)] @ C[mode(j, 0, 1)]
                     @ CD[mode(j, 1, 0)] @ C[mode(j, 1, 1)])
                H += v * (A + A.conj().T)
            else:
                raise ValueError(tname)
        return H

    def _chi_ed(self, tname, v, h1=None):
        C, CD = self.C, self.CD
        if h1 is None:
            h1 = self.H1
            Hint = self._h_int(tname, v)
        else:
            Hint = 0.0
        with np.errstate(all="ignore"):
            H = np.zeros((self.DIM, self.DIM), dtype=complex)
            for p in range(self.NMODE):
                for q in range(self.NMODE):
                    if h1[p, q] != 0:
                        H += h1[p, q] * (CD[p] @ C[q])
            H = H + Hint
            N = sum(CD[p] @ C[p] for p in range(self.NMODE))
            E, V = np.linalg.eigh(H - MU * N)
        E = E - E.min()
        w = np.exp(-BETA * E)
        w /= w.sum()
        ND = self.NSO
        O = {}
        with np.errstate(all="ignore"):
            for qi in range(self.LX):
                for a in range(ND):
                    for c in range(ND):
                        op = np.zeros((self.DIM, self.DIM), dtype=complex)
                        for j in range(self.LX):
                            ph = np.exp(2j * np.pi * qi * j / self.LX)
                            op += ph * (CD[self.NSO * j + a]
                                        @ C[self.NSO * j + c])
                        O[(qi, a, c)] = V.conj().T @ op @ V
        dE = E[None, :] - E[:, None]
        dw = w[:, None] - w[None, :]
        with np.errstate(divide="ignore", invalid="ignore"):
            K = np.where(np.abs(dE) > 1e-10, dw / dE, BETA * w[:, None])
        out = np.zeros((self.LX, ND, ND, ND, ND), dtype=complex)
        for qi in range(self.LX):
            qneg = (-qi) % self.LX
            for a in range(ND):
                for c in range(ND):
                    A = O[(qi, a, c)]
                    for b in range(ND):
                        for d in range(ND):
                            B = O[(qneg, d, b)]
                            val = (K * A * B.T).sum()
                            if qi == 0:
                                val -= BETA * (w * np.diag(A)).sum() \
                                    * (w * np.diag(B)).sum()
                            out[qi, a, c, b, d] = val
        return out / self.LX

    def _hf_h1(self, tname, v):
        """H1 + first-order Hartree-Fock self-energy of the interaction
        (Wick with the free density matrix)."""
        E, W = np.linalg.eigh(self.H1 - MU * np.eye(self.NMODE))
        f = 1.0 / (np.exp(np.clip(BETA * E, -500, 500)) + 1.0)
        rho = ((W * f) @ W.conj().T).T
        S = np.zeros((self.NMODE, self.NMODE), dtype=complex)
        mode = self._mode

        def add(p, q, r, s, v_):
            # E = v [rho_pq rho_rs + rho_ps (d_qr - rho_rq)];
            # H_MF = sum (dE/d rho_xy) c^+_x c_y
            S[p, q] += v_ * rho[r, s]
            S[r, s] += v_ * rho[p, q]
            S[p, s] += v_ * ((1.0 if q == r else 0.0) - rho[r, q])
            S[r, q] += -v_ * rho[p, s]

        for j in range(self.LX):
            if tname == "PairHop":
                coef = v * self.PHV / 0.3
                add(mode(j, 0, 0), mode(j, 1, 0),
                    mode(j, 0, 1), mode(j, 1, 1), coef)
                add(mode(j, 1, 0), mode(j, 0, 0),
                    mode(j, 1, 1), mode(j, 0, 1), np.conj(coef))
            elif tname == "CoulombIntra":
                add(mode(j, 0, 0), mode(j, 0, 0),
                    mode(j, 0, 1), mode(j, 0, 1), v)
            elif tname == "Exchange":
                for a, b in ((0, 1), (1, 0)):
                    add(mode(j, a, 0), mode(j, b, 0),
                        mode(j, b, 1), mode(j, a, 1), v)
            elif tname == "PairLift":
                add(mode(j, 0, 0), mode(j, 0, 1),
                    mode(j, 1, 0), mode(j, 1, 1), v)
                add(mode(j, 1, 1), mode(j, 1, 0),
                    mode(j, 0, 1), mode(j, 0, 0), v)
        S = 0.5 * (S + S.conj().T)
        return self.H1 + S

    def _run_rpa(self, tname, v):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        d = tmp.name
        _write_geom(d, self.NSO)
        with open(os.path.join(d, "transfer.dat"), "w") as f:
            f.write("hdr\n%d\n3\n1 1 1\n" % self.NSO)
            def idx(o, s):
                return 2 * o + s + 1
            for (a, b), t in self.hop.items():
                for s in range(2):
                    f.write(" 1 0 0 %d %d %.12f %.12f\n"
                            % (idx(a, s), idx(b, s), t.real, t.imag))
                    f.write("-1 0 0 %d %d %.12f %.12f\n"
                            % (idx(a, s), idx(b, s),
                               np.conj(self.hop[(b, a)]).real,
                               np.conj(self.hop[(b, a)]).imag))
            for o, e in ((0, self.E0), (1, self.E1)):
                for s in range(2):
                    f.write(" 0 0 0 %d %d %.12f 0.0\n"
                            % (idx(o, s), idx(o, s), e))
            for o in range(self.NORB):
                f.write(" 0 0 0 %d %d %.12f %.12f\n"
                        % (idx(o, 0), idx(o, 1), LSO.real, LSO.imag))
                f.write(" 0 0 0 %d %d %.12f %.12f\n"
                        % (idx(o, 1), idx(o, 0), LSO.real, -LSO.imag))
        inter = {"path_to_input": d, "Geometry": "geom.dat",
                 "Transfer": "transfer.dat"}
        if v != 0.0:
            fn = tname.lower() + ".dat"
            with open(os.path.join(d, fn), "w") as f:
                if tname == "CoulombIntra":
                    f.write("hdr\n%d\n1\n1\n" % self.NORB)
                    f.write(" 0 0 0 1 1 %.12f 0.0\n" % v)
                elif tname == "PairHop":
                    pv = v * self.PHV / 0.3
                    f.write("hdr\n%d\n2\n1 1\n" % self.NORB)
                    f.write(" 0 0 0 1 2 %.12f %.12f\n"
                            % (pv.real, pv.imag))
                    f.write(" 0 0 0 2 1 %.12f %.12f\n"
                            % (pv.real, -pv.imag))
                else:
                    f.write("hdr\n%d\n2\n1 1\n" % self.NORB)
                    f.write(" 0 0 0 1 2 %.12f 0.0\n" % v)
                    f.write(" 0 0 0 2 1 %.12f 0.0\n" % v)
            inter[tname] = fn
        _, gi = _run_rpa(d, inter, self.LX, self.NMAT)
        key = "chi0q" if v == 0.0 else "chiq"
        arr = np.asarray(gi[key])
        nf = arr.shape[0]
        return arr.reshape(nf, self.LX, self.NSO, self.NSO, self.NSO,
                           self.NSO)[nf // 2]

    def _to_rpa_layout(self, x):
        """ED (interleaved 2*o+s) -> solver layout (spin-block combined
        index, conj, q-reversal); the mapping is pinned by the V = 0
        calibration assert in test_first_order."""
        i2sb = [None] * self.NSO
        for o in range(self.NORB):
            for s in range(2):
                i2sb[s * self.NORB + o] = 2 * o + s
        y = x[:, i2sb][:, :, i2sb][:, :, :, i2sb][:, :, :, :, i2sb]
        return y.conj()[[(-q) % self.LX for q in range(self.LX)]]

    def test_first_order(self):
        V1, V2 = 0.02, 0.04
        chi0_rpa = self._run_rpa("CoulombIntra", 0.0)
        chi0_ed = self._chi_ed("CoulombIntra", 0.0)
        cal = np.abs(self._to_rpa_layout(chi0_ed) - chi0_rpa).max()
        self.assertLess(cal, 1e-5)          # layout + free-model pin
        for tname in ("PairLift", "Exchange", "CoulombIntra", "PairHop"):
            with self.subTest(type=tname):
                d_ed = self._to_rpa_layout(
                    2 * (self._chi_ed(tname, V1) - chi0_ed) / V1
                    - (self._chi_ed(tname, V2) - chi0_ed) / V2)
                d_se = self._to_rpa_layout(
                    2 * (self._chi_ed(tname, 0.0,
                                      h1=self._hf_h1(tname, V1))
                         - chi0_ed) / V1
                    - (self._chi_ed(tname, 0.0,
                                    h1=self._hf_h1(tname, V2))
                       - chi0_ed) / V2)
                d_rpa = (2 * (self._run_rpa(tname, V1) - chi0_rpa) / V1
                         - (self._run_rpa(tname, V2) - chi0_rpa) / V2)
                dev = np.abs((d_ed - d_se) - d_rpa).max()
                scale = np.abs(d_ed - d_se).max()
                self.assertGreater(scale, 0.05)   # oracle is nontrivial
                # measured worst case 2e-5 (CoulombIntra; finite-difference
                # + Nmat-truncation floor); 2.5x headroom
                self.assertLess(dev, 5e-5)


if __name__ == "__main__":
    unittest.main()
