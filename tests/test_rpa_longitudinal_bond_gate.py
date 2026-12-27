"""The experimental bond-resolved longitudinal channel of the RPA solver
(``[mode.param] longitudinal_bond_channels = true``; GitHub issue #181,
Tier 3 Phase A): configuration, prerequisites, memory preflight, wiring,
and the ``longitudinal_bond_*`` outputs (spec gates G0 and G4).
"""
import logging
import os
import unittest
from unittest import mock

import numpy as np

import hwave.qlmsio.read_input_k as read_input_k
import hwave.solver.rpa as rpa_mod
from tests.isolated_trace import run_isolated, start_tracing
from tests.bit_identity import assert_same_values, same_values

_IN = "tests/rpa/input_2orb"


def _build(param_extra=None, interactions=None, calc_type="ring",
           mode="RPA", nmat=32, path=_IN, cell=(4, 4, 1)):
    idict = {"path_to_input": path, "Geometry": "geom.dat",
             "Transfer": "transfer.dat"}
    idict.update({"CoulombInter": "coulombinter.dat"}
                 if interactions is None else interactions)
    r = read_input_k.QLMSkInput({"path_to_input": path, "interaction": idict})
    par = {"T": 2.0, "filling": 0.5, "CellShape": list(cell),
           "SubShape": [1, 1, 1], "Nmat": nmat, "matsubara_frequency": "all"}
    par.update(param_extra or {})
    info = {"mode": mode, "param": par, "enable_spin_orbital": False,
            "calc_scheme": "general", "calc_type": calc_type}
    if mode == "FLEX":
        import hwave.solver.flex as flex_mod
        par.update({"IterationMax": 1, "Mix": 1.0, "EPS": 1})
        del info["calc_type"]
        return flex_mod.FLEX(r.get_param("ham"), {}, info), r
    return rpa_mod.RPA(r.get_param("ham"), {}, info), r


class TestGateConfig(unittest.TestCase):

    def test_defaults_off(self):
        s, _ = _build()
        self.assertFalse(s.longitudinal_bond_channels)
        self.assertIsNone(s.longitudinal_bond_max_shells)
        self.assertEqual(s.longitudinal_bond_memory_cap_gb,
                         rpa_mod.LONGITUDINAL_BOND_MEMORY_CAP_GB_DEFAULT)
        self.assertEqual(rpa_mod.LONGITUDINAL_BOND_MEMORY_CAP_GB_DEFAULT, 8.0)

    def test_on_and_options(self):
        s, _ = _build({"longitudinal_bond_channels": True,
                       "longitudinal_bond_max_shells": 2,
                       "longitudinal_bond_memory_cap_gb": 1.5})
        self.assertTrue(s.longitudinal_bond_channels)
        self.assertEqual(s.longitudinal_bond_max_shells, 2)
        self.assertEqual(s.longitudinal_bond_memory_cap_gb, 1.5)
        s, _ = _build({"Longitudinal_Bond_Channels": True})   # case-insensitive
        self.assertTrue(s.longitudinal_bond_channels)

    def test_bounds_and_types(self):
        for bad in ({"longitudinal_bond_channels": "yes"},
                    {"longitudinal_bond_channels": 1},
                    {"longitudinal_bond_channels": True,
                     "longitudinal_bond_max_shells": 0},
                    {"longitudinal_bond_channels": True,
                     "longitudinal_bond_max_shells": 1.5},
                    {"longitudinal_bond_channels": True,
                     "longitudinal_bond_max_shells": True},
                    {"longitudinal_bond_channels": True,
                     "longitudinal_bond_memory_cap_gb": 0.0},
                    {"longitudinal_bond_channels": True,
                     "longitudinal_bond_memory_cap_gb": float("nan")},
                    {"longitudinal_bond_channels": True,
                     "longitudinal_bond_memory_cap_gb": "8"}):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError) as cm:
                    _build(bad)
                self.assertIn("longitudinal_bond", str(cm.exception))

    def test_dependent_keys_warn_when_off_or_wrong_calc_type(self):
        with self.assertLogs("hwave.solver.rpa", level="WARNING") as cm:
            _build({"longitudinal_bond_max_shells": 1})
        self.assertTrue(any("longitudinal_bond_max_shells" in m
                            for m in cm.output), cm.output)
        with self.assertLogs("hwave.solver.rpa", level="WARNING") as cm:
            s, _ = _build({"longitudinal_bond_channels": True},
                          calc_type="ring+ladder")
        self.assertFalse(s.longitudinal_bond_channels)
        self.assertTrue(any("calc_type" in m for m in cm.output), cm.output)

    def test_both_gates_true_is_rejected_at_construction(self):
        for ct in ("ring", "ring+ladder"):
            with self.subTest(calc_type=ct):
                with self.assertRaises(ValueError) as cm:
                    _build({"longitudinal_bond_channels": True,
                            "transverse_bond_channels": True}, calc_type=ct)
                self.assertIn("calc_type", str(cm.exception))
        # an explicit false next to a true is fine
        s, _ = _build({"longitudinal_bond_channels": True,
                       "transverse_bond_channels": False})
        self.assertTrue(s.longitudinal_bond_channels)

    def test_info_line_logged(self):
        with self.assertLogs("hwave.solver.rpa", level="INFO") as cm:
            _build({"longitudinal_bond_channels": True})
        self.assertTrue(any("longitudinal_bond_channels = True" in m
                            for m in cm.output))

    def test_flex_rejects_only_a_true_key(self):
        with self.assertRaises(ValueError) as cm:
            _build({"longitudinal_bond_channels": True}, mode="FLEX")
        self.assertIn("flex_hartree_fock", str(cm.exception))   # Phase B: gate needs HF
        _build({"longitudinal_bond_channels": False}, mode="FLEX")
        with self.assertRaises(ValueError):
            _build({"longitudinal_bond_channels": "true"}, mode="FLEX")

    def test_flex_rejects_a_case_varied_true_key_under_ring_ladder(self):
        """The RAW value is inspected before the RPA base parser can turn
        it stale under calc_type='ring+ladder'."""
        import hwave.solver.flex as flex_mod
        idict = {"path_to_input": _IN, "Geometry": "geom.dat",
                 "Transfer": "transfer.dat", "CoulombInter": "coulombinter.dat"}
        r = read_input_k.QLMSkInput({"path_to_input": _IN, "interaction": idict})
        par = {"T": 2.0, "filling": 0.5, "CellShape": [4, 4, 1],
               "SubShape": [1, 1, 1], "Nmat": 32, "IterationMax": 1,
               "Mix": 1.0, "EPS": 1, "Longitudinal_Bond_CHANNELS": True}
        info = {"mode": "FLEX", "param": par, "enable_spin_orbital": False,
                "calc_scheme": "general", "calc_type": "ring+ladder"}
        with self.assertRaises(ValueError) as cm:
            flex_mod.FLEX(r.get_param("ham"), {}, info)
        self.assertIn("flex_hartree_fock", str(cm.exception))


_EQ2 = "tests/equivalence_input/orb2"


class TestGatePrerequisites(unittest.TestCase):

    def _gate(self, param_extra=None, interactions=None, path=_IN):
        s, _ = _build(dict({"longitudinal_bond_channels": True},
                           **(param_extra or {})), interactions, path=path)
        s.spin_mode = "spin-free"          # what solve() sets before the check
        return s

    def test_refusals(self):
        cases = [
            ({}, {"CoulombInter": "onsite_inter.dat"}, _IN, "declared off-site"),
            ({"SubShape": [2, 1, 1]}, None, _IN, "sublattice"),
            ({"SubShape": [2, 1, 1]}, None, _IN, "SubShape = [1, 1, 1]"),
        ]
        for extra, inter, path, fragment in cases:
            with self.subTest(fragment=fragment):
                s = self._gate(extra, inter, path)
                with self.assertRaises(ValueError) as cm:
                    s._validate_longitudinal_bond_prereqs()
                self.assertIn("longitudinal_bond_channels", str(cm.exception))
                self.assertIn(fragment, str(cm.exception))

    def test_no_interaction_is_refused_not_a_silent_chi0_run(self):
        """A gate-on run without any interaction has calc_chiq=False; it
        must still reach the 'no declared off-site shell' refusal."""
        s, r = _build({"longitudinal_bond_channels": True}, interactions={})
        self.assertFalse(s.calc_chiq)
        gi = r.get_param("green")
        os.makedirs("tests/rpa/output", exist_ok=True)
        with self.assertRaises(ValueError) as cm:
            s.solve(gi, "tests/rpa/output")
        self.assertIn("declared off-site", str(cm.exception))
        self.assertNotIn("chi0q", gi)

    def test_refusals_fire_before_the_green_function(self):
        """Nothing expensive runs before a gate refusal: the chemical
        potential search, the Green's function and the bubble all trip."""
        for extra, inter, fragment in (
                ({"longitudinal_bond_memory_cap_gb": 1e-9}, None, "memory"),
                ({}, {"CoulombInter": "onsite_inter.dat"}, "declared off-site")):
            with self.subTest(fragment=fragment):
                s, r = _build(dict({"longitudinal_bond_channels": True}, **extra), inter)

                def _boom(*a, **k):
                    raise AssertionError("expensive work ran before the gate check")
                s._calc_epsilon_k = _boom          # the H0 diagonalization
                s._find_mu = _boom
                s._calc_green = _boom
                s._calc_chi0q = _boom
                gi = r.get_param("green")
                with self.assertRaises(ValueError) as cm:
                    s.solve(gi, "tests/rpa/output")
                self.assertIn(fragment, str(cm.exception))

    def test_external_chi0q_is_refused_before_inspection(self):
        """A supplied chi0q is refused by the gate before its dtype, shape
        or provenance are inspected (a string tensor still gets the
        gate-owned message)."""
        s, r = _build({"longitudinal_bond_channels": True})
        gi = r.get_param("green")
        gi["chi0q"] = np.array(["not", "a", "bubble"])
        real_backend = rpa_mod._bk.get_backend

        def _boom(*a, **k):
            raise AssertionError("the backend was resolved before the gate refusal")
        rpa_mod._bk.get_backend = _boom
        try:
            with self.assertRaises(ValueError) as cm:
                s.solve(gi, "tests/rpa/output")
        finally:
            rpa_mod._bk.get_backend = real_backend
        self.assertIn("longitudinal_bond_channels", str(cm.exception))
        self.assertIn("chi0q", str(cm.exception))

    def test_resolved_backend_state_reaches_the_preflight(self):
        s, r = _build({"longitudinal_bond_channels": True})
        seen = {}
        real = s._longitudinal_bond_resource_preflight

        def _spy(topo, gpu_active=None):
            seen["gpu_active"] = gpu_active
            return real(topo, gpu_active=gpu_active)
        s._longitudinal_bond_resource_preflight = _spy
        gi = r.get_param("green")
        os.makedirs("tests/rpa/output", exist_ok=True)
        s.solve(gi, "tests/rpa/output")
        self.assertIs(seen["gpu_active"], False)      # CPU run: resolved, not None

    def test_spin_mode_is_checked_right_after_the_h0_diagonalization(self):
        """The spin-mode prerequisite cannot run before H0 is classified;
        it runs immediately after, before the chemical potential search."""
        s, r = _build({"longitudinal_bond_channels": True})
        real = s._calc_epsilon_k

        def _spinful(green_info):
            real(green_info)
            s.spin_mode = "spinful"
        s._calc_epsilon_k = _spinful

        def _boom(*a, **k):
            raise AssertionError("_find_mu ran before the spin-mode check")
        s._find_mu = _boom
        gi = r.get_param("green")
        with self.assertRaises(ValueError) as cm:
            s.solve(gi, "tests/rpa/output")
        self.assertIn("spin-free", str(cm.exception))

    def test_case_varied_companion_keys(self):
        s, _ = _build({"LONGITUDINAL_BOND_CHANNELS": True,
                       "Longitudinal_Bond_Max_Shells": 2,
                       "longitudinal_bond_MEMORY_cap_gb": 3.0})
        self.assertTrue(s.longitudinal_bond_channels)
        self.assertEqual(s.longitudinal_bond_max_shells, 2)
        self.assertEqual(s.longitudinal_bond_memory_cap_gb, 3.0)

    def test_pipeline_direct_guards(self):
        """The test-invocable pipeline refuses an odd Nmat and a topology
        that aliases on the mesh, at its own entry."""
        from hwave.solver import bond_channels as bc
        s, r = _build({"longitudinal_bond_channels": True})
        gi = r.get_param("green")
        os.makedirs("tests/rpa/output", exist_ok=True)
        s.solve(gi, "tests/rpa/output")
        topo, _ = s._validate_longitudinal_bond_prereqs()
        nd = s.norb ** 2
        z = np.zeros((s.lattice.nvol, nd, nd), complex)
        s.nmat = 31
        with self.assertRaises(ValueError) as cm:
            s._run_longitudinal_bond_pipeline(s.green0, s.green0_tail, 0.5, topo, z, z)
        self.assertIn("even", str(cm.exception))
        s.nmat = 32
        alias = bc.resolve_bond_topology(
            {"CoulombInter": {((4, 0, 0), (0, 0)): 0.1, ((-4, 0, 0), (0, 0)): 0.1}},
            np.eye(3), s.norb, active_types=bc._LONGITUDINAL_ACTIVE_TYPES)
        with self.assertRaises(ValueError):            # R=4 aliases R=0 on a 4-point axis
            s._run_longitudinal_bond_pipeline(s.green0, s.green0_tail, 0.5, alias, z, z)

    def test_non_general_scheme_is_refused(self):
        s = self._gate()
        s.calc_scheme = "reduced"
        with self.assertRaises(ValueError) as cm:
            s._validate_longitudinal_bond_prereqs()
        self.assertIn("general", str(cm.exception))

    def test_spin_orbital_flag_is_read_from_the_interaction(self):
        s = self._gate()
        s.ham_info.enable_spin_orbital = True
        with self.assertRaises(ValueError) as cm:
            s._validate_longitudinal_bond_prereqs()
        self.assertIn("enable_spin_orbital", str(cm.exception))

    def test_odd_nmat_is_the_constructor_exit(self):
        """The documented exception to 'every refusal is a ValueError':
        an odd Nmat is refused by the constructor (sys.exit) before the
        gate is ever reached; the gate's own even-Nmat guard is a
        belt-and-braces check for programmatic callers."""
        with self.assertRaises(SystemExit):
            _build({"longitudinal_bond_channels": True, "Nmat": 31})
        s = self._gate()
        s.nmat = 31
        with self.assertRaises(ValueError) as cm:
            s._validate_longitudinal_bond_prereqs()
        self.assertIn("even", str(cm.exception))

    def test_spin_mode_and_external_chi0q_refused(self):
        s = self._gate()
        s.spin_mode = "spinful"
        with self.assertRaises(ValueError) as cm:
            s._validate_longitudinal_bond_prereqs()
        self.assertIn("spin", str(cm.exception))
        s = self._gate()
        s._chi0q_external = True
        with self.assertRaises(ValueError) as cm:
            s._validate_longitudinal_bond_prereqs()
        self.assertIn("chi0q", str(cm.exception))

    def test_accepts_and_returns_topology_and_split(self):
        s = self._gate()
        topo, split = s._validate_longitudinal_bond_prereqs()
        self.assertEqual(tuple(topo.coeffs), ("CoulombInter", "Hund", "Ising"))
        self.assertGreater(topo.delta_r.shape[0], 1)
        self.assertEqual(split.offsite_types, ("CoulombInter",))
        self.assertFalse(split.has_fold)

    def test_declared_but_zero_shell_is_active(self):
        s = self._gate()
        topo, _ = s._validate_longitudinal_bond_prereqs()
        s2 = self._gate()
        for k in list(s2.ham_info.param_ham["CoulombInter"]):
            s2.ham_info.param_ham["CoulombInter"][k] = 0.0
        topo2, _ = s2._validate_longitudinal_bond_prereqs()
        self.assertEqual(topo2.delta_r.shape, topo.delta_r.shape)
        self.assertTrue(all(np.all(a == 0) for a in topo2.coeffs.values()))

    def test_hund_and_ising_shells_count_and_pairlift_is_inert(self):
        s = self._gate({}, {"Hund": "offsite_hund.dat"})
        topo, split = s._validate_longitudinal_bond_prereqs()
        self.assertEqual(topo.delta_r.shape[0], 3)
        self.assertEqual(split.offsite_types, ("Hund",))
        s = self._gate({}, {"Hund": "offsite_hund.dat"})
        s.ham_info.param_ham["PairLift"] = {((1, 0, 0), (0, 1)): 0.1,
                                            ((-1, 0, 0), (1, 0)): 0.1}
        with self.assertLogs("hwave.solver.rpa", level="INFO") as cm:
            topo, split = s._validate_longitudinal_bond_prereqs()
        self.assertTrue(any("PairLift" in m for m in cm.output))
        self.assertEqual(topo.delta_r.shape[0], 3)

    def test_max_shells_truncation_of_a_declared_nonzero_shell_refused(self):
        s = self._gate({"longitudinal_bond_max_shells": 1})
        s.ham_info.param_ham["CoulombInter"][((2, 0, 0), (0, 0))] = 0.05
        s.ham_info.param_ham["CoulombInter"][((-2, 0, 0), (0, 0))] = 0.05
        with self.assertRaises(ValueError):
            s._validate_longitudinal_bond_prereqs()
        s.ham_info.param_ham["CoulombInter"][((2, 0, 0), (0, 0))] = 0.0
        s.ham_info.param_ham["CoulombInter"][((-2, 0, 0), (0, 0))] = 0.0
        topo, _ = s._validate_longitudinal_bond_prereqs()   # zero shell dropped
        self.assertEqual(topo.delta_r.shape[0], 5)          # 4x4: +-x, +-y

    def test_complex_coefficient_refused(self):
        s = self._gate()
        s.ham_info.param_ham["CoulombInter"][((1, 0, 0), (0, 1))] = 0.1 + 0.2j
        s.ham_info.param_ham["CoulombInter"][((-1, 0, 0), (1, 0))] = 0.1 - 0.2j
        with self.assertRaises(ValueError) as cm:
            s._validate_longitudinal_bond_prereqs()
        self.assertIn("complex", str(cm.exception).lower())

    def test_aggregate_coulomb_feeds_the_topology(self):
        s = self._gate({}, {"CoulombInter": "onsite_inter.dat"})
        del s.ham_info.param_ham["CoulombInter"]
        s.ham_info.param_ham["Coulomb"] = {((0, 0, 0), (0, 0)): 1.0,
                                           ((1, 0, 0), (0, 0)): 0.2,
                                           ((-1, 0, 0), (0, 0)): 0.2}
        topo, split = s._validate_longitudinal_bond_prereqs()
        self.assertEqual(topo.delta_r.shape[0], 3)
        self.assertEqual(split.offsite_types, ("CoulombInter",))


class TestGatePreflight(unittest.TestCase):

    def test_estimate_families_and_cap(self):
        s, _ = _build({"longitudinal_bond_channels": True,
                       "longitudinal_bond_memory_cap_gb": 1e6})
        s.spin_mode = "spin-free"
        topo, _ = s._validate_longitudinal_bond_prereqs()
        est = s._longitudinal_bond_resource_preflight(topo)
        nvol, P, nmat = s.lattice.nvol, s.norb ** 2, s.nmat
        ND = topo.delta_r.shape[0] * P
        U = nvol * ND * ND * 16
        self.assertEqual(est["ND"], ND)
        # held in both phases: the Green function and its tail, chi0q, its copy
        # with the spin indices (16 times as large) and the ring chiq
        held = 16 * nvol * nmat * (2 * P + 33 * P ** 2)
        sc = 2 * 16 * nvol * P ** 2         # the spin and charge matrices in q
        # building the Green function; then the bubble (nmat fits one chunk)
        green = 1.25 * 16 * nvol * 4 * P * nmat
        pair = 16 * nvol * (ND ** 2 + 5 * nmat * P + 4 * P ** 2 + 8 * P)
        solve = 1.25 * (5 + 2) * U + sc + held
        self.assertAlmostEqual(est["peak"], max(green, 1.25 * pair + sc + held, solve))
        self.assertEqual(est["held_bytes"], held)
        self.assertAlmostEqual(est["peak_solve"], solve)
        self.assertAlmostEqual(est["green_bytes"], green)
        self.assertAlmostEqual(est["bubble_bytes"], 1.25 * pair + sc + held)
        self.assertEqual(est["restore_bytes"], 0)
        self.assertEqual(est["cap_bytes"], 1e6 * 1024 ** 3)

    def test_estimate_above_the_chunk_length(self):
        """#345: with Nmat above the chunk length the bubble workspace is that
        of one chunk, and only the kept frequencies of chi0q and chiq count."""
        from hwave.solver import bubble
        nmat, chunk = 256, 64
        # an index list longer than Nmat leaves the axis unfiltered
        for kept, nf in ((None, nmat), ([100, 131], 32), ([0, nmat + 9], nmat)):
            extra = {"longitudinal_bond_channels": True,
                     "longitudinal_bond_memory_cap_gb": 1e6}
            if kept is not None:
                extra["matsubara_frequency"] = kept
            with self.subTest(kept=nf), \
                    mock.patch.object(bubble, "STATIC_BUBBLE_CHUNK_BYTES", 1):
                s, _ = _build(extra, nmat=nmat)
                s.spin_mode = "spin-free"
                topo, _ = s._validate_longitudinal_bond_prereqs()
                est = s._longitudinal_bond_resource_preflight(topo, gpu_active=False)
                nvol, P, ND = s.lattice.nvol, s.norb ** 2, est["ND"]
                chi = 16 * nvol * nf * P ** 2
                held = 2 * 16 * nvol * nmat * P + 33 * chi
                sc = 2 * 16 * nvol * P ** 2
                bubble_bytes = sc + held + 1.25 * 16 * nvol * (
                    ND ** 2 + 5 * chunk * P + 4 * P ** 2 + 8 * P)
                self.assertAlmostEqual(est["peak"], max(
                    1.25 * 16 * nvol * 4 * P * nmat, bubble_bytes,
                    1.25 * 7 * 16 * nvol * ND ** 2 + sc + held))
                self.assertEqual(est["nf"], nf)
                self.assertEqual(est["held_bytes"], held)
                self.assertAlmostEqual(est["bubble_bytes"], bubble_bytes)
                # on a device the Green function and the copy of chi0q with
                # the spin indices are not in host memory
                dev = s._longitudinal_bond_resource_preflight(topo, gpu_active=True)
                self.assertEqual(dev["held_bytes"], 17 * chi)

    def test_cap_refusal_names_the_shapes(self):
        s, _ = _build({"longitudinal_bond_channels": True,
                       "longitudinal_bond_memory_cap_gb": 1e-9})
        s.spin_mode = "spin-free"
        topo, _ = s._validate_longitudinal_bond_prereqs()
        with self.assertRaises(ValueError) as cm:
            s._longitudinal_bond_resource_preflight(topo)
        msg = str(cm.exception)
        self.assertIn("longitudinal_bond_memory_cap_gb", msg)
        self.assertIn("ND", msg)
        self.assertIn("GiB", msg)
        self.assertIn("32 kept frequencies", msg)
        self.assertIn("matsubara_frequency", msg)

    def _preflight(self, gpu, nmat, kept, cap=1e6):
        s, _ = _build({"longitudinal_bond_channels": True,
                       "longitudinal_bond_memory_cap_gb": cap,
                       "matsubara_frequency": kept}, nmat=nmat)
        s.spin_mode = "spin-free"
        topo, _ = s._validate_longitudinal_bond_prereqs()
        return s, s._longitudinal_bond_resource_preflight(topo, gpu_active=gpu)

    def test_device_phases(self):
        """#345: on a device the Green function is in host memory only at the
        end of solve(), when it is copied back beside every result."""
        for kept in ("all", "center"):
            with self.subTest(kept=kept):
                s, est = self._preflight(True, 4096, kept)
                nvol, P, nmat, U = s.lattice.nvol, s.norb ** 2, s.nmat, est["U"]
                held = 17 * 16 * nvol * est["nf"] * P ** 2
                green = 16 * nvol * nmat * P
                sc = 2 * 16 * nvol * P ** 2
                restore = held + 2 * green + 1.25 * 2 * (U + 16 * nvol * P ** 2)
                self.assertAlmostEqual(est["peak"], restore)
                self.assertEqual(est["held_bytes"], held)
                self.assertEqual(est["green_bytes"], 0)
                self.assertAlmostEqual(est["bubble_bytes"], 1.25 * U + sc + held)
                self.assertAlmostEqual(est["peak_solve"], 1.25 * 7 * U + sc + held)
                self.assertAlmostEqual(est["restore_bytes"], restore)
                self.assertIn("copying the Green", est["phase"])

    def test_cap_boundary(self):
        """The run is refused just above the cap and accepted at it, with the
        phase that sets the peak and the arrays of the backend in the text."""
        from hwave.solver import bubble
        green = "the Green function and its tail at all"
        for gpu, nmat, kept, phase in (
                (False, 32, "all", "dressing the bond channels"),
                (False, 4096, "center", "building " + green),
                (True, 32, "all", "dressing the bond channels"),
                (True, 4096, "center", "copying " + green)):
            with self.subTest(gpu=gpu, nmat=nmat), \
                    mock.patch.object(bubble, "STATIC_BUBBLE_CHUNK_BYTES", 1):
                _, est = self._preflight(gpu, nmat, kept)
                self.assertIn(phase, est["phase"])
                gib = est["peak"] / 1024.0 ** 3
                self._preflight(gpu, nmat, kept, cap=gib * (1 + 1e-9))
                with self.assertRaises(ValueError) as cm:
                    self._preflight(gpu, nmat, kept, cap=gib * (1 - 1e-9))
                msg = str(cm.exception)
                self.assertIn("The largest estimated phase is " + phase, msg)
                self.assertIn("ring calculation itself is not in this estimate", msg)
                held = msg.split("held by the plain RPA: ")[1].split(". ")[0]
                self.assertIn("chi0q and the ring chiq at", held)
                self.assertEqual("Green function" in held, not gpu)
                self.assertEqual("chi0q twice" in held, not gpu)

    def test_documented_sizes_reach_the_default_cap(self):
        """The two-orbital 64 x 64 examples of the manual, with 5 channels."""
        cap = rpa_mod.LONGITUDINAL_BOND_MEMORY_CAP_GB_DEFAULT
        for gpu, nmat, kept, refused in (
                (False, 256, "all", True), (False, 128, "all", False),
                (True, 512, "all", True), (True, 256, "all", False),
                (False, 256, "center", False), (True, 512, "center", False)):
            with self.subTest(gpu=gpu, nmat=nmat, kept=kept):
                s, _ = _build({"longitudinal_bond_channels": True,
                               "matsubara_frequency": kept}, nmat=nmat)
                s.spin_mode = "spin-free"
                topo, _ = s._validate_longitudinal_bond_prereqs()
                self.assertEqual((s.norb, len(topo.delta_r)), (2, 5))
                s.lattice.nvol = 64 * 64
                s.longitudinal_bond_memory_cap_gb = 1e6
                est = s._longitudinal_bond_resource_preflight(topo, gpu_active=gpu)
                self.assertEqual(est["peak"] > cap * 1024 ** 3, refused)

    def test_gpu_fallback_uses_the_resolved_backend_state(self):
        s, _ = _build({"longitudinal_bond_channels": True,
                       "longitudinal_bond_memory_cap_gb": 1e6})
        s.spin_mode = "spin-free"
        topo, _ = s._validate_longitudinal_bond_prereqs()
        s.use_gpu = True
        host = s._longitudinal_bond_resource_preflight(topo, gpu_active=False)
        device = s._longitudinal_bond_resource_preflight(topo, gpu_active=True)
        U, sc = host["U"], 2 * 16 * host["nvol"] * s.norb ** 4
        # the dressing runs on the host with either backend
        for est in (host, device):
            self.assertAlmostEqual(est["peak_solve"] - est["held_bytes"],
                                   1.25 * (5 + 2) * U + sc)
        self.assertNotEqual(host, device)
        self.assertEqual(s._longitudinal_bond_resource_preflight(topo),
                         device)                         # falls back to use_gpu

    def test_op_count_warning(self):
        s, _ = _build({"longitudinal_bond_channels": True,
                       "longitudinal_bond_memory_cap_gb": 1e9})
        s.spin_mode = "spin-free"
        topo, _ = s._validate_longitudinal_bond_prereqs()
        s.lattice.nvol = 10 ** 9                    # synthetic: force the warning
        with self.assertLogs("hwave.solver.rpa", level="WARNING") as cm:
            s._longitudinal_bond_resource_preflight(topo)
        self.assertTrue(any("SVD" in m for m in cm.output), cm.output)


def _lb_keys(gi):
    return sorted(k for k in gi if str(k).startswith("longitudinal_bond_"))


def _inject_zero_shell(solver):
    """A declared-but-ZERO off-site shell (+-x, orbital pair (0,1)) on top
    of an on-site-only declaration: identical physics to the plain solve,
    but the gate's topology has B=3 (spec G0)."""
    tbl = solver.ham_info.param_ham.setdefault("CoulombInter", {})
    tbl[((1, 0, 0), (0, 1))] = 0.0
    tbl[((-1, 0, 0), (1, 0))] = 0.0


class TestGatePipelineAndOutputs(unittest.TestCase):

    _OUT = "tests/rpa/output"

    def _run(self, param_extra=None, interactions=None):
        s, r = _build(dict({"longitudinal_bond_channels": True},
                           **(param_extra or {})), interactions)
        gi = r.get_param("green")
        os.makedirs(self._OUT, exist_ok=True)
        s.solve(gi, self._OUT)
        return s, gi

    def test_g0_parity_declared_but_zero_topology(self):
        """G0: with every off-site coefficient zero the collapse equals the
        plain general path's static S/C channels (FLEX general at one
        iteration, the primary reference) and the ring's same +- diff
        combination (cross-check), the bond-enlarged bubble's channel-0
        block is the plain static chi0, and the bare vertex has no
        content outside its channel-0 block."""
        s, r = _build({"longitudinal_bond_channels": True},
                      {"CoulombInter": "onsite_inter.dat"})
        _inject_zero_shell(s)
        gi = r.get_param("green")
        os.makedirs(self._OUT, exist_ok=True)
        s.solve(gi, self._OUT)
        cs = np.asarray(gi["longitudinal_bond_chiq_s_static"])
        cc = np.asarray(gi["longitudinal_bond_chiq_c_static"])
        w0 = int(s.nmat) // 2
        norb = s.norb
        chiq = np.asarray(gi["chiq"])[w0]
        same = chiq[:, :norb, :norb, :norb, :norb]
        diff = chiq[:, :norb, :norb, norb:, norb:]
        np.testing.assert_allclose(cc, same + diff, rtol=0, atol=1e-12)
        np.testing.assert_allclose(cs, same - diff, rtol=0, atol=1e-12)

        f, r2 = _build({}, {"CoulombInter": "onsite_inter.dat"}, mode="FLEX")
        _inject_zero_shell(f)
        gf = r2.get_param("green")
        f.solve(gf, self._OUT)
        np.testing.assert_allclose(cs, np.asarray(gf["chiq_s"])[w0], rtol=0, atol=1e-12)
        np.testing.assert_allclose(cc, np.asarray(gf["chiq_c"])[w0], rtol=0, atol=1e-12)

        from hwave.solver import bond_channels as bc, bubble
        topo, _ = s._validate_longitudinal_bond_prereqs()
        chi_bar = np.asarray(bubble.bond_bubble_static(
            s.green0, s.green0_tail, 1.0 / 2.0, bc.BondSetView(topo),
            spatial_shape=tuple(s.lattice.shape)))
        nd = norb * norb
        chi_s = np.asarray(gi["longitudinal_bond_chi_s"])
        self.assertEqual(chi_s.shape, chi_bar.shape)
        self.assertEqual(chi_s.shape[1], 3 * nd)
        # the plain chi0 static slice is chi_bar's channel-0 block
        np.testing.assert_allclose(
            chi_bar[:, :nd, :nd].reshape(-1, norb, norb, norb, norb),
            np.asarray(gi["chi0q"])[w0], rtol=0, atol=1e-13)
        # and the vertex has NO content outside the channel-0 block
        from hwave.solver.offsite import sc_matrices_from_split
        _, split = s._validate_longitudinal_bond_prereqs()
        S0, C0 = sc_matrices_from_split(split, bc._LONGITUDINAL_ACTIVE_TYPES, norb,
                                        *s.lattice.shape)
        for ch, W0 in (("S", S0), ("C", C0)):
            W = bc.build_sc_bond_channel(topo, W0.reshape(-1, nd, nd), ch)
            mask = np.ones(W.shape[1:], bool)
            mask[:nd, :nd] = False
            self.assertEqual(np.abs(W[:, mask]).max(), 0.0)

    def test_keys_present_when_on_absent_when_off_and_saved(self):
        s, gi = self._run()
        keys = _lb_keys(gi)
        self.assertEqual(len(keys), 16, keys)
        B = int(gi["longitudinal_bond_delta_r"].shape[0])
        nd = s.norb ** 2
        nvol = s.lattice.nvol
        self.assertEqual(gi["longitudinal_bond_chi_s"].shape, (nvol, B * nd, B * nd))
        self.assertEqual(gi["longitudinal_bond_chi_c"].shape, (nvol, B * nd, B * nd))
        self.assertEqual(gi["longitudinal_bond_chiq_s_static"].shape, (nvol,) + (s.norb,) * 4)
        self.assertEqual(gi["longitudinal_bond_reverse"].shape, (B,))
        self.assertEqual(list(gi["longitudinal_bond_types"]), ["CoulombInter", "Hund", "Ising"])
        self.assertEqual(int(gi["longitudinal_bond_schema"]), 2)
        self.assertEqual(int(gi["longitudinal_bond_max_shells"]), -1)
        self.assertEqual(tuple(gi["longitudinal_bond_spatial_shape"]), (4, 4, 1))
        self.assertEqual(str(gi["longitudinal_bond_spin_mode"]), "spin-free")
        exact = {
            "longitudinal_bond_index_order": "I = m*norb**2 + l1*norb + l2",
            "longitudinal_bond_q_convention":
                "q = 2*pi*(n_x/N_x, n_y/N_y, n_z/N_z), C-order flattened",
            "longitudinal_bond_normalization": "chi_bar = -(T/N) sum_k G G, per site",
        }
        for k, v in exact.items():
            self.assertEqual(str(gi[k]), v)
            self.assertEqual(np.asarray(gi[k]).dtype.kind, "U")
        for k in ("longitudinal_bond_delta_r", "longitudinal_bond_reverse",
                  "longitudinal_bond_spatial_shape", "longitudinal_bond_max_shells",
                  "longitudinal_bond_schema"):
            self.assertEqual(np.asarray(gi[k]).dtype, np.int64, k)
        for k in ("longitudinal_bond_cond_min_s", "longitudinal_bond_cond_min_c"):
            self.assertEqual(np.asarray(gi[k]).dtype, np.float64, k)
        for k in ("longitudinal_bond_chi_s", "longitudinal_bond_chi_c",
                  "longitudinal_bond_chiq_s_static", "longitudinal_bond_chiq_c_static"):
            self.assertEqual(np.asarray(gi[k]).dtype, np.complex128, k)
        self.assertGreater(float(gi["longitudinal_bond_cond_min_s"]), 1e-3)
        self.assertGreater(float(gi["longitudinal_bond_cond_min_c"]), 1e-3)
        s.save_results({"path_to_output": self._OUT, "chiq": "chiq_lb.npz"}, gi)
        data = np.load(os.path.join(self._OUT, "chiq_lb.npz"), allow_pickle=True)
        self.assertEqual(sorted(k for k in data.files
                                if k.startswith("longitudinal_bond_")), keys)
        self.assertIn("chiq", data.files)
        for k, v in exact.items():
            self.assertEqual(str(data[k]), v)
        for k in keys:
            np.testing.assert_array_equal(np.asarray(data[k]), np.asarray(gi[k]))

        s_off, r = _build({})
        gi2 = r.get_param("green")
        s_off.solve(gi2, self._OUT)
        self.assertEqual(_lb_keys(gi2), [])
        s_off.save_results({"path_to_output": self._OUT, "chiq": "chiq_off.npz"}, gi2)
        data = np.load(os.path.join(self._OUT, "chiq_off.npz"), allow_pickle=True)
        self.assertFalse([k for k in data.files if k.startswith("longitudinal_bond_")])

    def test_reused_green_info_carries_no_stale_keys(self):
        s, gi = self._run()
        self.assertEqual(len(_lb_keys(gi)), 16)
        s_off, _ = _build({})
        s_off.solve(gi, self._OUT)                    # gate off, same container
        self.assertEqual(_lb_keys(gi), [])
        # a container carrying a previous chi0q is the in-memory reuse
        # route (an EXTERNAL chi0q), which the gate refuses like chi0q_init
        s2, _ = _build({"longitudinal_bond_channels": True})
        with self.assertRaises(ValueError) as cm:
            s2.solve(gi, self._OUT)
        self.assertIn("chi0q", str(cm.exception))
        self.assertEqual(_lb_keys(gi), [])
        gi.pop("chi0q")
        s2.solve(gi, self._OUT)
        self.assertEqual(len(_lb_keys(gi)), 16)
        gi.pop("chi0q")
        s_bad, _ = _build({"longitudinal_bond_channels": True},
                          {"CoulombInter": "onsite_inter.dat"})
        with self.assertRaises(ValueError):           # prerequisite refusal
            s_bad.solve(gi, self._OUT)
        self.assertEqual(_lb_keys(gi), [])
        self.assertNotIn("chiq", gi)                  # dropped at entry too

    def test_nonzero_end_to_end_matches_direct_evaluation(self):
        from hwave.solver import bond_channels as bc, bubble
        from hwave.solver.offsite import sc_matrices_from_split
        s, gi = self._run({}, {"CoulombInter": "coulombinter.dat",
                               "Hund": "offsite_hund.dat"})
        topo, split = s._validate_longitudinal_bond_prereqs()
        nx, ny, nz = s.lattice.shape
        nvol, nd = s.lattice.nvol, s.norb ** 2
        S0, C0 = sc_matrices_from_split(split, bc._LONGITUDINAL_ACTIVE_TYPES,
                                        s.norb, nx, ny, nz)
        S0 = S0.reshape(nvol, nd, nd)
        C0 = C0.reshape(nvol, nd, nd)
        chi_bar = np.asarray(bubble.bond_bubble_static(
            s.green0, s.green0_tail, 1.0 / 2.0, bc.BondSetView(topo),
            spatial_shape=(nx, ny, nz)))
        chi_s, cond_s = bc.dress_channel(
            chi_bar, bc.build_sc_bond_channel(topo, S0, "S"), "spin",
            spatial_shape=(nx, ny, nz))
        chi_c, cond_c = bc.dress_channel(
            chi_bar, bc.build_sc_bond_channel(topo, C0, "C"), "charge",
            spatial_shape=(nx, ny, nz))
        np.testing.assert_allclose(np.asarray(gi["longitudinal_bond_chi_s"]), chi_s, rtol=0, atol=1e-12)
        np.testing.assert_allclose(np.asarray(gi["longitudinal_bond_chi_c"]), chi_c, rtol=0, atol=1e-12)
        np.testing.assert_allclose(
            np.asarray(gi["longitudinal_bond_chiq_s_static"]),
            chi_s[:, :nd, :nd].reshape(nvol, s.norb, s.norb, s.norb, s.norb), rtol=0, atol=1e-13)
        np.testing.assert_allclose(
            np.asarray(gi["longitudinal_bond_chiq_c_static"]),
            chi_c[:, :nd, :nd].reshape(nvol, s.norb, s.norb, s.norb, s.norb), rtol=0, atol=1e-13)
        self.assertTrue(same_values(gi["longitudinal_bond_cond_min_s"], cond_s))
        self.assertTrue(same_values(gi["longitudinal_bond_cond_min_c"], cond_c))
        # the Hund bond blocks make the collapse DIFFER from the plain ring
        w0 = int(s.nmat) // 2
        norb = s.norb
        chiq = np.asarray(gi["chiq"])[w0]
        same = chiq[:, :norb, :norb, :norb, :norb]
        diff = chiq[:, :norb, :norb, norb:, norb:]
        self.assertGreater(np.abs(np.asarray(gi["longitudinal_bond_chiq_s_static"]) - (same - diff)).max(), 1e-6)
        # chiq itself is the plain ring result (untouched by the gate)
        s_off, r = _build({}, {"CoulombInter": "coulombinter.dat", "Hund": "offsite_hund.dat"})
        gi2 = r.get_param("green")
        s_off.solve(gi2, self._OUT)
        assert_same_values(np.asarray(gi["chiq"]), np.asarray(gi2["chiq"]))

    def test_offsite_exchange_is_a_bond_source(self):
        """An off-site Exchange (#181): accepted, alone on its shell; its bond
        blocks are the ``cross`` (+1, +1) Fock crossing and it adds nothing
        to the channel-0 (Hartree) block; the gate's outputs equal the direct
        evaluation, and differ from the declared-zero topology."""
        from hwave.solver import bond_channels as bc, bubble
        from hwave.solver.offsite import sc_matrices_from_split
        outs = {}
        for scale in (1.0, 0.0):
            s, r = _build({"longitudinal_bond_channels": True},
                          {"Exchange": "offsite_exchange.dat"}, path=_EQ2)
            if scale == 0.0:
                for key in list(s.ham_info.param_ham["Exchange"]):
                    s.ham_info.param_ham["Exchange"][key] = 0.0
            gi = r.get_param("green")
            os.makedirs(self._OUT, exist_ok=True)
            s.solve(gi, self._OUT)
            outs[scale] = (s, gi)
        s, gi = outs[1.0]
        topo, split = s._validate_longitudinal_bond_prereqs()
        self.assertEqual(tuple(topo.coeffs), ("CoulombInter", "Hund", "Ising", "Exchange"))
        self.assertEqual(list(gi["longitudinal_bond_types"]),
                         ["CoulombInter", "Hund", "Ising", "Exchange"])
        self.assertEqual(int(np.asarray(topo.delta_r).shape[0]), 3)
        nx, ny, nz = s.lattice.shape
        nvol, nd = s.lattice.nvol, s.norb ** 2
        S0, C0 = sc_matrices_from_split(split, bc._LONGITUDINAL_ACTIVE_TYPES,
                                        s.norb, nx, ny, nz)
        S0 = S0.reshape(nvol, nd, nd)
        C0 = C0.reshape(nvol, nd, nd)
        np.testing.assert_array_equal(S0, 0.0)       # no Hartree content
        np.testing.assert_array_equal(C0, 0.0)
        S = bc.build_sc_bond_channel(topo, S0, "S")
        C = bc.build_sc_bond_channel(topo, C0, "C")
        # the bond-diagonal (+1, +1) entries: J = 0.2 on (m, 0, 1) and its reverse
        self.assertAlmostEqual(np.abs(S).max(), 0.2, delta=1e-15)
        np.testing.assert_array_equal(S, C)
        chi_bar = np.asarray(bubble.bond_bubble_static(
            s.green0, s.green0_tail, 1.0 / 2.0, bc.BondSetView(topo),
            spatial_shape=(nx, ny, nz)))
        chi_s, _ = bc.dress_channel(chi_bar, S, "spin", spatial_shape=(nx, ny, nz))
        chi_c, _ = bc.dress_channel(chi_bar, C, "charge", spatial_shape=(nx, ny, nz))
        np.testing.assert_allclose(np.asarray(gi["longitudinal_bond_chi_s"]), chi_s,
                                   rtol=0, atol=1e-12)
        np.testing.assert_allclose(np.asarray(gi["longitudinal_bond_chi_c"]), chi_c,
                                   rtol=0, atol=1e-12)
        zero = outs[0.0][1]
        for k in ("longitudinal_bond_chi_s", "longitudinal_bond_chi_c"):
            a, b = np.asarray(gi[k]), np.asarray(zero[k])
            self.assertGreater(np.abs(a - b).max(), 1e-3 * np.abs(b).max(), k)

    def test_offsite_pairhop_is_a_bond_source(self):
        """An off-site PairHop (#181 Phase C): accepted; its bond entries couple
        (m, a, b) to (reverse[m], b, a) with J e^{-i q.delta_r[m]} in both
        channels, no channel-0 content; the gate's outputs equal the direct
        evaluation and differ from the declared-zero topology."""
        from hwave.solver import bond_channels as bc, bubble
        from hwave.solver.offsite import sc_matrices_from_split
        outs = {}
        for scale in (1.0, 0.0):
            s, r = _build({"longitudinal_bond_channels": True},
                          {"PairHop": "offsite_pairhop.dat"}, path=_EQ2)
            if scale == 0.0:
                for key in list(s.ham_info.param_ham["PairHop"]):
                    s.ham_info.param_ham["PairHop"][key] = 0.0
            gi = r.get_param("green")
            os.makedirs(self._OUT, exist_ok=True)
            s.solve(gi, self._OUT)
            outs[scale] = (s, gi)
        s, gi = outs[1.0]
        topo, split = s._validate_longitudinal_bond_prereqs()
        self.assertEqual(tuple(topo.coeffs), ("CoulombInter", "Hund", "Ising", "PairHop"))
        nx, ny, nz = s.lattice.shape
        nvol, nd = s.lattice.nvol, s.norb ** 2
        S0, C0 = sc_matrices_from_split(split, bc._LONGITUDINAL_ACTIVE_TYPES,
                                        s.norb, nx, ny, nz)
        S0, C0 = S0.reshape(nvol, nd, nd), C0.reshape(nvol, nd, nd)
        np.testing.assert_array_equal(S0, 0.0)
        S = bc.build_sc_bond_channel(topo, S0, "S", spatial_shape=(nx, ny, nz))
        C = bc.build_sc_bond_channel(topo, C0, "C", spatial_shape=(nx, ny, nz))
        np.testing.assert_array_equal(S, C)
        # Hermitian at every q, and W(-q) = W(q)^T (real coefficients)
        np.testing.assert_allclose(S, S.conj().swapaxes(1, 2), rtol=0, atol=1e-14)
        Sq = S.reshape(nx, ny, nz, *S.shape[1:])
        Smq = np.roll(Sq[::-1, ::-1, ::-1], 1, axis=(0, 1, 2)).reshape(S.shape)
        np.testing.assert_allclose(Smq, S.swapaxes(1, 2), rtol=0, atol=1e-14)
        # the value: J e^{-i q.delta_r[m]} with the declared J
        kgrid = np.stack(np.meshgrid(2 * np.pi * np.arange(nx) / nx, 2 * np.pi * np.arange(ny) / ny,
                                     2 * np.pi * np.arange(nz) / nz, indexing="ij"), -1).reshape(nvol, 3)
        for m in range(1, len(topo.delta_r)):
            for a in range(s.norb):
                for b in range(s.norb):
                    J = complex(topo.coeffs["PairHop"][m, a, b]).real
                    I = m * nd + a * s.norb + b
                    K = int(topo.reverse[m]) * nd + b * s.norb + a
                    want = J * np.exp(-1j * kgrid @ np.asarray(topo.delta_r[m], float))
                    np.testing.assert_allclose(S[:, I, K], want, rtol=0, atol=1e-14)
        self.assertGreater(np.abs(S).max(), 0.1)
        # every nonzero entry sits between a channel and its reverse, orbitals swapped
        B = S.shape[-1] // nd
        rev = np.asarray(topo.reverse)
        for I, J in np.argwhere(np.abs(S).max(axis=0) > 0):
            (m, ab), (mp, cd) = divmod(int(I), nd), divmod(int(J), nd)
            self.assertEqual(mp, rev[m])
            self.assertEqual((cd // s.norb, cd % s.norb), (ab % s.norb, ab // s.norb))
        chi_bar = np.asarray(bubble.bond_bubble_static(
            s.green0, s.green0_tail, 1.0 / 2.0, bc.BondSetView(topo),
            spatial_shape=(nx, ny, nz)))
        chi_s, _ = bc.dress_channel(chi_bar, S, "spin", spatial_shape=(nx, ny, nz))
        chi_c, _ = bc.dress_channel(chi_bar, C, "charge", spatial_shape=(nx, ny, nz))
        np.testing.assert_allclose(np.asarray(gi["longitudinal_bond_chi_s"]), chi_s,
                                   rtol=0, atol=1e-12)
        np.testing.assert_allclose(np.asarray(gi["longitudinal_bond_chi_c"]), chi_c,
                                   rtol=0, atol=1e-12)
        zero = outs[0.0][1]
        a, b = np.asarray(gi["longitudinal_bond_chi_s"]), np.asarray(zero["longitudinal_bond_chi_s"])
        self.assertGreater(np.abs(a - b).max(), 1e-3 * np.abs(b).max())

    def test_build_sc_bond_channel_needs_the_shape_for_pairhop(self):
        from hwave.solver import bond_channels as bc
        s, _ = _build({"longitudinal_bond_channels": True},
                      {"PairHop": "offsite_pairhop.dat"}, path=_EQ2)
        s.spin_mode = "spin-free"
        topo, _ = s._validate_longitudinal_bond_prereqs()
        nvol, nd = s.lattice.nvol, s.norb ** 2
        with self.assertRaisesRegex(ValueError, "spatial_shape"):
            bc.build_sc_bond_channel(topo, np.zeros((nvol, nd, nd)), "S")

    def test_exchange_free_input_keeps_the_previous_bond_vertices(self):
        """Adding Exchange to the longitudinal bond types changes nothing for
        an input without one: the same shells, and bit-identical S/C."""
        from hwave.solver import bond_channels as bc
        from hwave.solver.offsite import sc_matrices_from_split
        s, _ = _build({"longitudinal_bond_channels": True},
                      {"CoulombInter": "coulombinter.dat", "Hund": "offsite_hund.dat"})
        s.spin_mode = "spin-free"
        topo, split = s._validate_longitudinal_bond_prereqs()
        from requests.structures import CaseInsensitiveDict
        old = bc.resolve_bond_topology(
            CaseInsensitiveDict(split.whole_tbl), np.eye(3), s.norb,
            max_shells=s.longitudinal_bond_max_shells,
            active_types=bc._LONGITUDINAL_ACTIVE_TYPES)
        np.testing.assert_array_equal(np.asarray(topo.delta_r), np.asarray(old.delta_r))
        nx, ny, nz = s.lattice.shape
        nvol, nd = s.lattice.nvol, s.norb ** 2
        S0, C0 = sc_matrices_from_split(split, bc._LONGITUDINAL_ACTIVE_TYPES,
                                        s.norb, nx, ny, nz)
        S0, C0 = S0.reshape(nvol, nd, nd), C0.reshape(nvol, nd, nd)
        for ch, W0 in (("S", S0), ("C", C0)):
            np.testing.assert_array_equal(bc.build_sc_bond_channel(topo, W0, ch),
                                          bc.build_sc_bond_channel(old, W0, ch))

    def test_gate_absent_and_explicit_false_are_bitwise_identical(self):
        s1, r1 = _build({})
        s2, r2 = _build({"longitudinal_bond_channels": False})
        g1 = r1.get_param("green")
        g2 = r2.get_param("green")
        os.makedirs(self._OUT, exist_ok=True)
        s1.solve(g1, self._OUT)
        s2.solve(g2, self._OUT)
        for k in ("chi0q", "chiq"):
            assert_same_values(np.asarray(g1[k]), np.asarray(g2[k]))
        self.assertEqual(_lb_keys(g1), [])
        self.assertEqual(_lb_keys(g2), [])

    def test_charge_conditioning_failure_publishes_nothing(self):
        """Atomic publication: a refusal in the SECOND dressing leaves no
        longitudinal_bond_* key behind, while chiq (stored earlier) stays."""
        from hwave.solver import bond_channels as bc
        s, r = _build({"longitudinal_bond_channels": True})
        gi = r.get_param("green")
        os.makedirs(self._OUT, exist_ok=True)
        real = bc.dress_channel

        def _fail_charge(chi_bar, W, channel, **kw):
            if channel == "charge":
                raise ValueError("dress_bond: the charge RPA denominator is singular (forced)")
            return real(chi_bar, W, channel, **kw)
        bc.dress_channel = _fail_charge
        try:
            with self.assertRaises(ValueError) as cm:
                s.solve(gi, self._OUT)
        finally:
            bc.dress_channel = real
        self.assertIn("charge", str(cm.exception))
        self.assertEqual(_lb_keys(gi), [])
        self.assertIn("chiq", gi)
        # the same refusal on a REUSED container that already carried the
        # sixteen keys leaves none of them behind either
        s_ok, r2 = _build({"longitudinal_bond_channels": True})
        gi2 = r2.get_param("green")
        s_ok.solve(gi2, self._OUT)
        self.assertEqual(len(_lb_keys(gi2)), 16)
        gi2.pop("chi0q")
        bc.dress_channel = _fail_charge
        try:
            with self.assertRaises(ValueError):
                s_ok.solve(gi2, self._OUT)
        finally:
            bc.dress_channel = real
        self.assertEqual(_lb_keys(gi2), [])

    def test_info_line_names_the_gate_outputs(self):
        with self.assertLogs("hwave.solver.rpa", level="INFO") as cm:
            self._run()
        self.assertTrue(any("chiq is the plain" in m for m in cm.output), cm.output[-5:])

    def test_measured_peak_below_preflight_estimate(self):
        # measured in a fresh process (issue #266): state left by earlier
        # tests -- a logger level lowered and not restored, whose records
        # pytest's log capture then keeps, or a coverage tracer -- would
        # otherwise count as pipeline memory
        res = run_isolated("tests.test_rpa_longitudinal_bond_gate", "_traced_bond_pipeline",
                           TestGatePipelineAndOutputs._OUT)
        # the arrays of the plain RPA exist before the tracing starts, so their
        # share of the estimate is left out
        self.assertTrue(res["is_results"])
        self.assertLess(res["peak"], res["est_peak"])

    def test_preflight_covers_the_arrays_held_by_the_plain_rpa(self):
        """#345: traced over a whole solve, the arrays the plain RPA leaves
        alive are in the estimate of the bubble and of the dressing."""
        res = run_isolated("tests.test_rpa_longitudinal_bond_gate", "_traced_gate_phases",
                           TestGatePipelineAndOutputs._OUT)
        est, fixed = res["est"], res["before"]
        for name, bound in (("bubble", "bubble_bytes"), ("dress", "peak_solve")):
            with self.subTest(phase=name):
                entry, peak = res[name]
                self.assertLess(peak - fixed, est[bound])
                # what is alive when the phase starts: the held arrays, and
                # little beside them
                self.assertGreater(entry - fixed, est["held_bytes"])
                self.assertLess(entry - fixed, 1.03 * est["held_bytes"])


def _traced_gate_phases(out_dir):
    """Traced bytes over one gated solve on 8 x 8 with Nmat 256: ``before``
    building the Green function, and ``[at entry, peak]`` of the bubble and of
    the first dressing, with the preflight's estimate."""
    import tracemalloc
    from hwave.solver import bond_channels, bubble
    out = {}

    def traced(name, f):
        def g(*a, **kw):
            tracemalloc.reset_peak()
            entry = tracemalloc.get_traced_memory()[0]
            res = f(*a, **kw)
            out.setdefault(name, [entry, tracemalloc.get_traced_memory()[1]])
            return res
        return g

    os.makedirs(out_dir, exist_ok=True)
    start_tracing()
    try:
        s, r = _build({"longitudinal_bond_channels": True,
                       "longitudinal_bond_memory_cap_gb": 1e6},
                      nmat=256, cell=(8, 8, 1))
        gi = r.get_param("green")
        preflight = s._longitudinal_bond_resource_preflight

        def spy(*a, **kw):
            est = preflight(*a, **kw)
            out["est"] = {k: float(est[k]) for k in
                          ("held_bytes", "bubble_bytes", "peak_solve")}
            return est
        s._longitudinal_bond_resource_preflight = spy
        s._calc_green = traced("green", s._calc_green)
        with mock.patch.object(bubble, "bond_bubble_static",
                               traced("bubble", bubble.bond_bubble_static)), \
                mock.patch.object(bond_channels, "dress_channel",
                                  traced("dress", bond_channels.dress_channel)):
            s.solve(gi, out_dir)
    finally:
        tracemalloc.stop()
    out["before"] = out.pop("green")[0]
    return out


def _traced_bond_pipeline(out_dir):
    """The tracemalloc measurement behind
    ``TestGatePipelineAndOutputs.test_measured_peak_below_preflight_estimate``
    (run through :func:`tests.isolated_trace.run_isolated`)."""
    import tracemalloc
    from hwave.solver import bond_channels as bc
    from hwave.solver.offsite import sc_matrices_from_split
    s, r = _build({"longitudinal_bond_channels": True})
    gi = r.get_param("green")
    os.makedirs(out_dir, exist_ok=True)
    s.solve(gi, out_dir)
    topo, split = s._validate_longitudinal_bond_prereqs()
    est = s._longitudinal_bond_resource_preflight(topo)
    nx, ny, nz = s.lattice.shape
    nvol, nd = s.lattice.nvol, s.norb ** 2
    S0, C0 = sc_matrices_from_split(split, bc._LONGITUDINAL_ACTIVE_TYPES,
                                    s.norb, nx, ny, nz)
    S0 = S0.reshape(nvol, nd, nd)
    C0 = C0.reshape(nvol, nd, nd)
    start_tracing()
    try:
        res = s._run_longitudinal_bond_pipeline(s.green0, s.green0_tail, 0.5, topo, S0, C0)
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    return {"peak": peak, "est_peak": float(est["peak"] - est["held_bytes"]),
            "is_results": isinstance(res, rpa_mod.LongitudinalBondResults)}

if __name__ == "__main__":
    unittest.main()
