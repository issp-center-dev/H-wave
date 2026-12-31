"""Tests of ``hwave.results.chi``: the RPA susceptibilities, the spin and
charge convention, the static peak, q paths and the q grid."""
import dataclasses
import logging
import math
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import tomli

import hwave.results as results
from hwave.results import (
    ChiPeak, MissingOutputError, QPath, SpinCharge, Susceptibility,
    UnsupportedLayoutError, chi_peak, density_block, on_grid, open_run, q_path,
    read_chi0q, read_chiq, read_spin_charge)
from hwave.solver import fingerprint, rpa
from tests.results_fixtures import (
    _write_toml, assert_deep_frozen, copy_fixture, fixture, run_input)
from tests.rpa_lindhard_oracle import SAMPLE_RPA_EPS, truncated_bubble

U = 4.0
#: the oracle's own static bubble of the rpa_1orb_* model (T 0.6, mu 0,
#: 8 x 8, Nmat 64) at (pi, pi) and at q = 0
CHI0_PIPI = 0.23262283228023792
CHI0_GAMMA = 0.1484934174845722


def rewrite_npz(path, drop=(), **changes):
    path = Path(path)
    with np.load(path, allow_pickle=False) as data:
        members = {k: data[k] for k in data.files if k not in drop}
    members.update(changes)
    np.savez(path, **members)


def edit_toml(toml, edit):
    with open(toml, "rb") as f:
        config = tomli.load(f)
    edit(config)
    _write_toml(toml, config)
    return toml


def setUpModule():
    for name in ("rpa_1orb_reduced", "rpa_1orb_general", "rpa_1orb_window_nostatic",
                 "rpa_1orb_sublattice", "rpa_1orb_chi0_only", "rpa_1orb_from_init",
                 "rpa_zeeman", "so_rpa", "so_rpa_2orb"):
        fixture(name)


class TestOracle(unittest.TestCase):

    def test_oracle_self_check(self):
        self.assertAlmostEqual(
            truncated_bubble(SAMPLE_RPA_EPS, 8, 0.6, 64, 0.0, (math.pi, math.pi)).real,
            CHI0_PIPI, delta=1e-13)
        self.assertAlmostEqual(
            truncated_bubble(SAMPLE_RPA_EPS, 8, 0.6, 64, 0.0, (0.0, 0.0)).real,
            CHI0_GAMMA, delta=1e-13)


class TestChi0(unittest.TestCase):

    def test_chi0_matches_oracle(self):
        sus = read_chi0q(fixture("rpa_1orb_reduced"))
        self.assertIsInstance(sus, Susceptibility)
        self.assertEqual(sus.kind, "chi0q")
        self.assertEqual(sus.producer, "RPA")
        self.assertEqual(sus.spin_layout, "spin_free")
        self.assertEqual(sus.scheme, "reduced")
        self.assertEqual((sus.norb, sus.nd), (1, 1))
        self.assertIsNone(sus.chi_convention)
        self.assertIsNone(sus.provenance)
        self.assertFalse(sus.spin_orbital)
        block = density_block(sus, 0, 0)
        self.assertEqual(block.shape, (64, 64, 1, 1))
        st = sus.freq.static_position
        for frac, q, expected in (((0.5, 0.5, 0.0), (math.pi, math.pi), CHI0_PIPI),
                                  ((0.0, 0.0, 0.0), (0.0, 0.0), CHI0_GAMMA)):
            with self.subTest(frac):
                value = block[st, sus.q.position(frac), 0, 0]
                oracle = truncated_bubble(SAMPLE_RPA_EPS, 8, 0.6, 64, 0.0, q)
                self.assertAlmostEqual(value.real, oracle.real, delta=1e-12)
                self.assertAlmostEqual(value.real, expected, delta=1e-12)
                self.assertLess(abs(value.imag), 1e-12)
        np.testing.assert_array_equal(density_block(sus, 0, 1), 0.0)
        np.testing.assert_array_equal(density_block(sus, 1, 1), block)

    def test_density_block_arguments(self):
        sus = read_chi0q(fixture("rpa_1orb_reduced"))
        for s, t in ((2, 0), (0, -1), (True, 0), (0.0, 0)):
            with self.subTest((s, t)):
                with self.assertRaises(ValueError):
                    density_block(sus, s, t)
        channel = dataclasses.replace(sus, spin_layout="channel", kind="chiq_s")
        with self.assertRaises(ValueError):
            density_block(channel, 0, 0)

    def test_general_density_slots(self):
        reduced = read_chi0q(fixture("rpa_1orb_reduced"))
        general = read_chi0q(fixture("rpa_1orb_general"))
        self.assertEqual(general.scheme, "general")
        self.assertEqual(general.values.ndim, 6)
        np.testing.assert_allclose(density_block(general, 0, 0),
                                   density_block(reduced, 0, 0), rtol=0, atol=1e-12)

    def test_chiq_layouts(self):
        for name, rank in (("rpa_1orb_reduced", 4), ("rpa_1orb_general", 6)):
            with self.subTest(name):
                sus = read_chiq(fixture(name))
                self.assertEqual(sus.kind, "chiq")
                self.assertEqual(sus.spin_layout, "spin_block")
                self.assertEqual((sus.norb, sus.nd), (1, 2))
                self.assertEqual(sus.values.ndim, rank)


class TestSpinCharge(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.reduced = read_spin_charge(fixture("rpa_1orb_reduced"))
        cls.chi0 = density_block(read_chi0q(fixture("rpa_1orb_reduced")), 0, 0)[..., 0, 0]

    def test_rpa_identities(self):
        sc = self.reduced
        self.assertIsInstance(sc, SpinCharge)
        self.assertEqual(sc.convention, "spin_up_row")
        self.assertEqual(sc.chi_s.shape, (64, 64, 1, 1))
        self.assertEqual(sc.chi_s_total.shape, (64, 64))
        x0 = self.chi0
        np.testing.assert_allclose(sc.chi_s_total, x0 / (1 - U * x0), rtol=0, atol=1e-12)
        np.testing.assert_allclose(sc.chi_c_total, x0 / (1 + U * x0), rtol=0, atol=1e-12)
        np.testing.assert_allclose(sc.chi_s_total, sc.chi_s.sum(axis=(-2, -1)),
                                   rtol=0, atol=1e-15)

    def test_reduced_equals_general(self):
        general = read_spin_charge(fixture("rpa_1orb_general"))
        for name in ("chi_s", "chi_c", "chi_s_total", "chi_c_total"):
            with self.subTest(name):
                np.testing.assert_allclose(getattr(general, name),
                                           getattr(self.reduced, name), rtol=0, atol=1e-12)

    def test_chi_peak(self):
        sc = self.reduced
        peak = chi_peak(sc)
        self.assertIsInstance(peak, ChiPeak)
        self.assertEqual(peak.channel, "s")
        self.assertEqual(peak.q_fractional, (-0.5, -0.5, 0.0))
        self.assertEqual(peak.q_fractional, tuple(sc.q.fractional[peak.q_index]))
        oracle = truncated_bubble(SAMPLE_RPA_EPS, 8, 0.6, 64, 0.0, (math.pi, math.pi)).real
        self.assertAlmostEqual(peak.value, oracle / (1 - U * oracle), delta=1e-10 * 3.35)
        self.assertAlmostEqual(peak.value, 3.346673578106869, delta=1e-10 * 3.35)
        self.assertLess(abs(peak.imag), 1e-12)
        self.assertEqual(peak.ties, 1)
        self.assertGreater(peak.meta["min_static_real"], 0)
        self.assertAlmostEqual(peak.meta["min_static_real"], 0.36572361566306044,
                               delta=1e-8 * 0.366)
        self.assertNotIn("note", peak.meta)
        charge = chi_peak(sc, channel="c")
        self.assertEqual(charge.channel, "c")
        static = sc.chi_c_total[sc.freq.static_position].real
        self.assertEqual(charge.value, static.max())
        with self.assertRaises(ValueError):
            chi_peak(sc, channel="x")

    def test_chi_peak_negative_note(self):
        sc = self.reduced
        st = sc.freq.static_position
        total = np.array(sc.chi_s_total)
        total[st, 5] = -abs(total[st, 5])
        peak = chi_peak(dataclasses.replace(sc, chi_s_total=total))
        self.assertLess(peak.meta["min_static_real"], 0)
        self.assertIn("Stoner", peak.meta["note"])
        total[st, 7] = np.nan
        with self.assertRaises(UnsupportedLayoutError) as cm:
            chi_peak(dataclasses.replace(sc, chi_s_total=total))
        self.assertIn(str(tuple(float(x) for x in sc.q.fractional[7])), str(cm.exception))

    def test_chi_peak_ties(self):
        sc = self.reduced
        st = sc.freq.static_position
        total = np.array(sc.chi_s_total)
        i = chi_peak(sc).q_index
        total[st, 3] = total[st, i] * (1 - 1e-13)
        peak = chi_peak(dataclasses.replace(sc, chi_s_total=total))
        self.assertEqual(peak.ties, 2)
        self.assertEqual(peak.q_index, min(3, i))

    def test_chi_peak_requires_static(self):
        sc = read_spin_charge(fixture("rpa_1orb_window_nostatic"))
        self.assertIsNone(sc.freq.static_position)
        with self.assertRaises(ValueError):
            chi_peak(sc)
        with self.assertRaises(ValueError):
            q_path(sc, [(0, 0, 0), (0.5, 0, 0)])

    def test_q_path(self):
        sc = self.reduced
        path = q_path(sc, [(0, 0, 0), (0.5, 0, 0), (0.5, 0.5, 0), (0, 0, 0)])
        self.assertIsInstance(path, QPath)
        self.assertEqual(path.fractional.shape, (13, 3))
        self.assertEqual(path.q_index.shape, (13,))
        self.assertEqual(path.values[-1], path.values[0])
        np.testing.assert_allclose(path.fractional[4], (0.5, 0, 0))
        np.testing.assert_allclose(path.fractional[8], (0.5, 0.5, 0))
        st = sc.freq.static_position
        for j in range(13):
            self.assertEqual(path.q_index[j], sc.q.position(path.fractional[j]))
            self.assertEqual(path.values[j], sc.chi_s_total[st, path.q_index[j]])
        self.assertAlmostEqual(path.distance[0], 0.0)
        self.assertAlmostEqual(path.distance[4], 0.5)
        self.assertAlmostEqual(path.distance[8], 1.0)
        self.assertAlmostEqual(path.distance[-1], 1.0 + math.sqrt(0.5))
        crossing = q_path(sc, [(-0.5, 0, 0), (0.5, 0, 0)])
        self.assertEqual(crossing.fractional.shape, (9, 3))
        self.assertEqual(crossing.q_index[0], crossing.q_index[-1])
        np.testing.assert_allclose(crossing.fractional[-1], (0.5, 0, 0))
        charge = q_path(sc, [(0, 0, 0), (0.5, 0, 0)], channel="c")
        self.assertEqual(charge.values[0], sc.chi_c_total[st, sc.q.position((0, 0, 0))])
        for corners in ([(0.1, 0, 0), (0.5, 0, 0)], [(0, 0, 0)],
                        [(0, 0, 0), (0, 0, 0)], [(0, 0), (0.5, 0)]):
            with self.subTest(corners):
                with self.assertRaises(ValueError):
                    q_path(sc, corners)
        with self.assertRaises(ValueError):
            q_path(sc, [(0, 0, 0), (0.5, 0, 0)], channel="x")

    def test_on_grid(self):
        sc = self.reduced
        grid = on_grid(sc)
        self.assertEqual(grid.shape, (64, 8, 8, 1))
        self.assertEqual(grid[32, 4, 4, 0], complex(sc.chi_s_total[32, chi_peak(sc).q_index]))
        self.assertEqual(grid[32, 4, 4, 0].real, chi_peak(sc).value)
        np.testing.assert_array_equal(on_grid(sc, channel="c")[:, 0, 0, 0],
                                      sc.chi_c_total[:, sc.q.position((0, 0, 0))])
        with self.assertRaises(ValueError):
            on_grid(sc, channel="x")

    def test_su2_residual(self):
        self.assertLessEqual(self.reduced.su2_residual, 1e-14)
        self.assertNotIn("su2_note", self.reduced.meta)
        toml = fixture("rpa_zeeman")
        out = toml.parent / "output"
        ref = Path(__file__).resolve().parent / "so_provenance_ref" / "run_rpa_non_so"
        for name in ("chi0q", "chiq"):
            with np.load(out / (name + ".npz")) as a, np.load(ref / (name + ".npz")) as b:
                self.assertEqual(sorted(a.files), sorted(b.files))
                np.testing.assert_allclose(a[name], b[name], rtol=0, atol=1e-12)
        self.assertEqual(read_chi0q(toml).spin_layout, "spin_diag")
        with self.assertLogs("hwave.results", level="WARNING") as logs:
            sc = read_spin_charge(toml)
        self.assertTrue(any("2chi_zz" in line or "2χ_zz" in line for line in logs.output))
        self.assertAlmostEqual(sc.su2_residual, 0.04277395292781591,
                               delta=1e-8 * 0.0428)
        self.assertIn("density_block", sc.meta["su2_note"])

    def test_spin_diag_blocks(self):
        sus = read_chi0q(fixture("rpa_zeeman"))
        self.assertEqual((sus.norb, sus.nd, sus.scheme), (2, 2, "general"))
        up, dn = density_block(sus, 0, 0), density_block(sus, 1, 1)
        self.assertEqual(up.shape, (8, 4, 2, 2))
        a = np.arange(2)
        np.testing.assert_array_equal(
            dn, sus.values[1][:, :, a[:, None], a[:, None], a[None, :], a[None, :]])
        self.assertGreater(np.abs(up - dn).max(), 1e-3)
        np.testing.assert_array_equal(density_block(sus, 1, 0), 0.0)


    def test_spin_block_slots(self):
        # the spin-up row read with explicit indices from the stored general
        # chiq of two orbitals (A = s * norb + a)
        toml = fixture("rpa_zeeman")
        with np.load(open_run(toml).path("chiq")) as data:
            chiq = data["chiq"]
        a = np.arange(2)
        up = a[:, None]
        dn = 2 + a[None, :]
        uu = chiq[:, :, up, up, a[None, :], a[None, :]]
        ud = chiq[:, :, up, up, dn, dn]
        du = chiq[:, :, (2 + a)[:, None], (2 + a)[:, None], a[None, :], a[None, :]]
        self.assertGreater(np.abs(ud).max(), 1e-3)
        sc = read_spin_charge(toml)
        np.testing.assert_array_equal(sc.chi_s, uu - ud)
        np.testing.assert_array_equal(sc.chi_c, uu + ud)
        np.testing.assert_array_equal(density_block(read_chiq(toml), 1, 0), du)


class TestSpinOrbital(unittest.TestCase):

    def test_so_rpa(self):
        """The on-site spin-flip term of this model lies in the transverse
        plane, so the reflection z -> -z keeps chi^{up,up} = chi^{dn,dn}: the
        residual is at round-off although spin is not conserved."""
        toml = fixture("so_rpa")
        chi0 = read_chi0q(toml)
        self.assertEqual(chi0.spin_layout, "spin_block")
        self.assertEqual((chi0.nd, chi0.norb), (2, 1))
        self.assertTrue(chi0.spin_orbital)
        self.assertEqual(chi0.provenance.stage, "rpa_so")
        sc = read_spin_charge(toml)
        self.assertEqual(sc.convention, "spin_up_row")
        value = sc.chi_s_total[sc.freq.static_position, sc.q.position((0, 0, 0))]
        self.assertAlmostEqual(value.real, 0.36470276606869756, delta=1e-10 * 0.365)
        self.assertLessEqual(sc.su2_residual, 1e-14)
        self.assertNotIn("su2_note", sc.meta)

    def test_so_two_orbital_slots(self):
        """Two physical orbitals: the spin-block index A = s * norb + a differs
        from the interleaved 2 a + s of the input files."""
        toml = fixture("so_rpa_2orb")
        sus = read_chiq(toml)
        self.assertEqual((sus.norb, sus.nd, sus.spin_layout), (2, 4, "spin_block"))
        with np.load(open_run(toml).path("chiq")) as data:
            chiq = data["chiq"]
        a = np.arange(2)

        def block(rows, cols):
            return chiq[:, :, rows[:, None], rows[:, None], cols[None, :], cols[None, :]]

        uu, ud, du = block(a, a), block(a, 2 + a), block(2 + a, a)
        inter_uu, inter_ud = block(2 * a, 2 * a), block(2 * a, 2 * a + 1)
        self.assertGreater(np.abs(ud - du).max(), 1e-3)
        sc = read_spin_charge(toml)
        np.testing.assert_array_equal(sc.chi_s, uu - ud)
        np.testing.assert_array_equal(sc.chi_c, uu + ud)
        np.testing.assert_array_equal(density_block(sus, 1, 0), du)
        self.assertGreater(np.abs(sc.chi_s - (inter_uu - inter_ud)).max(), 1e-3)
        self.assertGreater(sc.su2_residual, 1e-3)
        chi0 = read_chi0q(toml)
        self.assertEqual(chi0.spin_layout, "spin_block")
        self.assertEqual(chi0.provenance.stage, "rpa_so")

    def test_flex_pair_order(self):
        # FLEX stamps chi_orbital_layout = "acbd" on its general chiq
        for change in ({"chi_orbital_layout": "abcd"}, None):
            with self.subTest(change):
                toml = copy_fixture("so_flex")
                path = open_run(toml).path("chiq")
                if change is None:
                    rewrite_npz(path, drop=["chi_orbital_layout"])
                else:
                    rewrite_npz(path, **change)
                with self.assertRaises(UnsupportedLayoutError) as cm:
                    read_chiq(toml)
                self.assertIn("chi_orbital_layout", str(cm.exception))
        self.assertEqual(read_chiq(fixture("so_flex")).chi_convention, "spin_orbital")
        toml = copy_fixture("rpa_1orb_general")
        rewrite_npz(open_run(toml).path("chiq"), chi_orbital_layout="acbd")
        with self.assertRaises(UnsupportedLayoutError):
            read_chiq(toml)

    def test_block_layout_context(self):
        toml = fixture("flex_so_bond_chi")
        for reader in (read_chi0q, read_chiq):
            with self.subTest(reader.__name__):
                sus = reader(toml)
                self.assertEqual(sus.spin_layout, "spin_block")
                self.assertEqual(sus.provenance.stage, "flex_so_bond")
                layout = sus.meta["block_layout"]
                self.assertEqual(layout["value"], "sz_packed")
                self.assertEqual(layout["file"], str(sus.source))
                self.assertIn("longitudinal_bond", layout["describes"])
                self.assertIn("dense", layout["note"])
        self.assertNotIn("block_layout", read_chiq(fixture("so_rpa")).meta)
        copy = copy_fixture("rpa_1orb_reduced")
        rewrite_npz(open_run(copy).path("chiq"), block_layout="dense")
        with self.assertRaises(UnsupportedLayoutError):
            read_chiq(copy)

    def test_so_marker_required(self):
        toml = copy_fixture("so_rpa")
        rewrite_npz(open_run(toml).path("chiq"),
                    drop=[k for k in fingerprint.SO_PROVENANCE_MEMBERS] + ["spin_orbital"])
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_chiq(toml)
        self.assertIn("spin_orbital", str(cm.exception))

    def test_so_file_in_non_so_run(self):
        toml = copy_fixture("rpa_1orb_reduced")
        rewrite_npz(open_run(toml).path("chiq"), spin_orbital=True)
        with self.assertRaises(UnsupportedLayoutError):
            read_chiq(toml)

    def test_so_temperature_checked(self):
        toml = edit_toml(copy_fixture("so_rpa"),
                         lambda c: c["mode"]["param"].update(T=0.6))
        with self.assertRaises(UnsupportedLayoutError):
            read_chi0q(toml)


class TestRuns(unittest.TestCase):

    def test_sublattice(self):
        toml = fixture("rpa_1orb_sublattice")
        sus = read_chi0q(toml)
        self.assertEqual(sus.norb, 4)
        self.assertEqual(sus.q.shape, (4, 4, 1))
        self.assertEqual(sus.meta["supercell"], (2, 2, 1))
        whole = read_chi0q(fixture("rpa_1orb_reduced"))
        value = density_block(sus, 0, 0)[sus.freq.static_position,
                                         sus.q.position((0, 0, 0))].sum()
        ref = density_block(whole, 0, 0)[whole.freq.static_position,
                                         whole.q.position((0, 0, 0)), 0, 0]
        self.assertAlmostEqual(value.real, 4 * ref.real, delta=1e-12)
        sc = read_spin_charge(toml)
        self.assertEqual(sc.chi_s.shape[-2:], (4, 4))
        self.assertEqual(sc.meta["supercell"], (2, 2, 1))

    def test_chiq_absent(self):
        toml = fixture("rpa_1orb_chi0_only")
        with self.assertRaises(MissingOutputError) as cm:
            read_chiq(toml)
        self.assertIn("two-body", cm.exception.hint)
        with self.assertRaises(MissingOutputError):
            read_spin_charge(toml)
        self.assertEqual(read_chi0q(toml).kind, "chi0q")

    def test_not_configured(self):
        toml = edit_toml(copy_fixture("rpa_1orb_reduced"),
                         lambda c: c["file"]["output"].pop("chiq"))
        with self.assertRaises(MissingOutputError):
            read_chiq(toml)

    def test_mode_refused(self):
        with self.assertRaises(UnsupportedLayoutError):
            read_chi0q(fixture("uhfk_cdw"))

    def test_layout_refused(self):
        toml = copy_fixture("rpa_1orb_general")
        path = open_run(toml).path("chiq")
        with np.load(path) as data:
            chiq = data["chiq"]
        rewrite_npz(path, chiq=chiq.reshape(chiq.shape + (1, 1)))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_chiq(toml)
        text = str(cm.exception)
        self.assertIn(str(chiq.shape + (1, 1)), text)
        self.assertIn("(nfreq, 64, 2, 2, 2, 2)", text)
        self.assertIn("(nfreq, 64, 2, 2)", text)

    def test_scheme_marker_disagrees(self):
        toml = copy_fixture("rpa_1orb_general")
        rewrite_npz(open_run(toml).path("chiq"), calc_scheme="reduced")
        with self.assertRaises(UnsupportedLayoutError):
            read_chiq(toml)

    def test_extra_members_listed(self):
        toml = copy_fixture("rpa_1orb_reduced")
        rewrite_npz(open_run(toml).path("chiq"), chiq_pm=np.zeros(3))
        self.assertEqual(read_chiq(toml).meta["extra_members"], ["chiq_pm"])
        sc = read_spin_charge(toml)
        self.assertEqual(dict(sc.meta["extra_members"]),
                         {str(open_run(toml).path("chiq")): ["chiq_pm"]})
        self.assertEqual(read_chiq(fixture("rpa_1orb_reduced")).meta["extra_members"], [])

    def test_solver_errors_translated(self):
        cases = (
            (rpa, "validate_momentum_convention", ValueError("momentum refused"),
             "momentum_convention", lambda: read_chiq(fixture("rpa_1orb_reduced"))),
            (rpa, "validate_momentum_convention", ValueError("momentum refused"),
             "momentum_convention", lambda: read_spin_charge(fixture("rpa_1orb_reduced"))),
            (fingerprint, "validate_structure",
             fingerprint.SOArchiveError("structure refused", check="state"), "state",
             lambda: read_chi0q(fixture("so_rpa"))),
            (fingerprint, "validate_structure",
             fingerprint.SOArchiveError("structure refused", check="state"), "state",
             lambda: read_spin_charge(fixture("so_rpa"))),
        )
        for module, name, exc, check, call in cases:
            with self.subTest(name):
                with mock.patch.object(module, name, side_effect=exc):
                    with self.assertRaises(UnsupportedLayoutError) as cm:
                        call()
                self.assertIsInstance(cm.exception, results.ResultsError)
                self.assertIn(str(exc), str(cm.exception))
                self.assertEqual(cm.exception.meta["check"], check)

    def test_chi0q_init_downstream(self):
        sc = read_spin_charge(fixture("rpa_1orb_from_init"))
        self.assertIsNone(sc.freq.values)
        self.assertIsNone(sc.freq.T)
        self.assertIs(sc.meta["temperature_unverified"], True)
        self.assertIn("chi0q_init", sc.meta["temperature_note"])
        # chiq = [1 + chi0 W]^-1 chi0 does not involve T, so the run from the
        # source bubble (written at T 0.6) reproduces the source run's chiq;
        # compared with that run read directly, on its full frequency axis
        full = read_spin_charge(fixture("rpa_1orb_reduced"))
        self.assertIsNotNone(full.freq.values)
        corners = [(0, 0, 0), (0.5, 0, 0), (0.5, 0.5, 0), (0, 0, 0)]
        pa, pb = chi_peak(sc), chi_peak(full)
        self.assertEqual(pa.q_index, pb.q_index)
        self.assertAlmostEqual(pa.value, pb.value, delta=1e-14)
        self.assertAlmostEqual(pa.value, 3.346673578106869, delta=1e-10 * 3.35)
        np.testing.assert_allclose(q_path(sc, corners).values, q_path(full, corners).values,
                                   rtol=0, atol=1e-14)
        np.testing.assert_allclose(on_grid(sc), on_grid(full), rtol=0, atol=1e-14)
        np.testing.assert_allclose(on_grid(sc, channel="c"), on_grid(full, channel="c"),
                                   rtol=0, atol=1e-14)
        # the configured T (0.3) does not enter any number of this run
        patched = edit_toml(copy_fixture("rpa_1orb_from_init"),
                            lambda c: c["mode"]["param"].update(T=0.9))
        other = read_spin_charge(patched)
        np.testing.assert_array_equal(other.chi_s_total, sc.chi_s_total)
        self.assertEqual(chi_peak(other).value, chi_peak(sc).value)
        np.testing.assert_array_equal(on_grid(other), on_grid(sc))
        np.testing.assert_array_equal(q_path(other, corners).values,
                                      q_path(sc, corners).values)


class TestLegacy(unittest.TestCase):
    """A file written before the q-grid members (tests/sc/legacy_golden)."""

    def test_refused_without_legacy(self):
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_chi0q(fixture("rpa_legacy"))
        self.assertIn("legacy=True", str(cm.exception))

    def test_q_grid_assumed(self):
        toml = fixture("rpa_legacy")
        sus = read_chi0q(toml, legacy=True)
        notes = {n["marker"]: n for n in sus.meta["legacy_notes"]}
        self.assertIn("wavevector_index", notes)
        for marker in ("freq_index", "index_convention", "calc_scheme",
                       "momentum_convention"):
            self.assertIn(marker, notes)
        self.assertEqual(sus.spin_layout, "spin_free")
        # the grid the writer stores today, from a fresh run of the same input
        fresh = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, fresh, ignore_errors=True)
        run_dir = fresh / "run"
        shutil.copytree(toml.parent, run_dir)
        (run_dir / "output" / "chi0q.npz").unlink()
        run_input(run_dir / toml.name)
        with np.load(run_dir / "output" / "chi0q.npz") as data:
            np.testing.assert_array_equal(sus.q.index, data["wavevector_index"])
            np.testing.assert_allclose(sus.q.unit, data["wavevector_unit"], rtol=0,
                                       atol=1e-15)

    def test_synthesized_grid_matches_writer(self):
        for name, key in (("rpa_1orb_sublattice", "chi0q"), ("rpa_zeeman", "chiq")):
            with self.subTest(name):
                stored = read_chi0q(fixture(name)) if key == "chi0q" else read_chiq(
                    fixture(name))
                toml = copy_fixture(name)
                rewrite_npz(open_run(toml).path(key),
                            drop=["wavevector_index", "wavevector_unit"])
                reader = read_chi0q if key == "chi0q" else read_chiq
                with self.assertRaises(UnsupportedLayoutError):
                    reader(toml)
                legacy = reader(toml, legacy=True)
                np.testing.assert_array_equal(legacy.q.index, stored.q.index)
                np.testing.assert_allclose(legacy.q.unit, stored.q.unit, rtol=0,
                                           atol=1e-15)
                self.assertEqual([n["marker"] for n in legacy.meta["legacy_notes"]],
                                 ["wavevector_index"])

    def test_partial_q_members_refused(self):
        toml = copy_fixture("rpa_1orb_reduced")
        rewrite_npz(open_run(toml).path("chi0q"), drop=["wavevector_unit"])
        for legacy in (False, True):
            with self.subTest(legacy=legacy):
                with self.assertRaises(UnsupportedLayoutError) as cm:
                    read_chi0q(toml, legacy=legacy)
                self.assertNotIn("legacy=True", str(cm.exception))


class TestFrozen(unittest.TestCase):

    def test_frozen(self):
        sc = read_spin_charge(fixture("rpa_1orb_reduced"))
        for obj in (read_chi0q(fixture("rpa_1orb_reduced")), read_chiq(fixture("so_rpa")),
                    sc, chi_peak(sc), q_path(sc, [(0, 0, 0), (0.5, 0.5, 0)]),
                    read_spin_charge(fixture("so_rpa"))):
            with self.subTest(type(obj).__name__):
                assert_deep_frozen(obj)
        with self.assertRaises(ValueError):
            sc.chi_s[0, 0, 0, 0] = 1.0

    def test_exports(self):
        for name in ("Susceptibility", "SpinCharge", "ChiPeak", "QPath", "read_chi0q",
                     "read_chiq", "density_block", "read_spin_charge", "chi_peak",
                     "q_path", "on_grid"):
            self.assertIn(name, results.__all__)
            self.assertTrue(hasattr(results, name))


class TestChiPeakWarnings(unittest.TestCase):
    """A negative static value alone does not locate an RPA pole."""

    @staticmethod
    def _atom(field, mu, tail):
        # One site, zero hopping, U = 1, levels +field and -field.
        toml = copy_fixture("rpa_1orb_reduced")
        config = tomli.loads(toml.read_text())
        config["mode"]["param"].update(
            CellShape=[1, 1, 1], Nmat=512, T=0.2, mu=mu, coeff_tail=tail,
            coeff_extern=field, matsubara_frequency="center")
        config["file"]["input"]["interaction"]["Extern"] = "extern.dat"
        for key, value in (("Transfer", 0), ("CoulombIntra", 1), ("Extern", 1)):
            (toml.parent / (key.lower() + ".dat")).write_text(
                f"{key}\n1\n1\n1\n0 0 0 1 1 {value} 0.0\n")
        _write_toml(toml, config)
        run_input(toml)
        return toml

    def test_negative_charge_row_in_field(self):
        toml = self._atom(0.5, -0.5, 1.0)
        # The static density response is positive definite. Its up row
        # sums to a negative value. The physical charge response sums both
        # rows. Check against the one-site RPA matrix at U = 1.
        bare, dressed = read_chi0q(toml), read_chiq(toml)
        a, b = (density_block(bare, s, s)[0, 0, 0, 0].real for s in (0, 1))
        self.assertTrue(0 < a * b < 1 < b)
        matrix = np.array([[density_block(dressed, s, t)[0, 0, 0, 0]
                            for t in (0, 1)] for s in (0, 1)])
        expected = np.array([[a, -a * b], [-a * b, b]]) / (1 - a * b)
        np.testing.assert_allclose(matrix, expected, atol=1e-12, rtol=0)
        self.assertGreater(np.linalg.eigvalsh(matrix).min(), 0)
        self.assertGreater(matrix.sum().real, 0)
        peak = chi_peak(read_spin_charge(toml), channel="c")
        self.assertAlmostEqual(peak.value, matrix[0].sum().real, delta=1e-12)
        self.assertLess(peak.value, 0)
        self.assertIn("spin-up row", peak.meta["note"])
        self.assertIn("density_block", peak.meta["note"])
        table = results.scan([toml], observables=["chi_c_min_static"])
        warning, = (p for p in table.problems if p.kind == "instability")
        self.assertIn(peak.meta["note"], warning.message)
        self.assertEqual(table.row(0)["chi_c_min_static"], peak.value)

        # Reversing the field swaps the two spin rows. This leaves the
        # total charge response unchanged and makes the first row positive.
        flipped = self._atom(-0.5, -0.5, 1.0)
        other = chi_peak(read_spin_charge(flipped), channel="c")
        self.assertAlmostEqual(other.value + peak.value, matrix.sum().real, delta=1e-12)
        self.assertGreater(other.value, 0)
        self.assertNotIn("note", other.meta)

    def test_negative_bubble_from_cutoff(self):
        # At zero field chi_c = chi0/(1 + chi0). Both denominators are
        # positive. Only the Matsubara tail treatment changes.
        for tail in (0.0, 1.0):
            with self.subTest(tail=tail):
                toml = self._atom(0.0, -2.5, tail)
                x = density_block(read_chi0q(toml), 0, 0)[0, 0, 0, 0].real
                self.assertLess(abs(x), 1)
                peak = chi_peak(read_spin_charge(toml), channel="c")
                self.assertAlmostEqual(peak.value, x / (1 + x), delta=1e-12)
                if tail:
                    self.assertGreater(peak.value, 0)
                    self.assertNotIn("note", peak.meta)
                else:
                    self.assertLess(peak.value, 0)
                    self.assertIn("Matsubara", peak.meta["note"])


class TestChiPeakUnstable(unittest.TestCase):
    """``chi_peak`` past the Stoner instability (U = 6)."""

    @classmethod
    def setUpClass(cls):
        cls.sc = read_spin_charge(fixture("rpa_1orb_unstable"))

    def test_chi_peak_min_static_q(self):
        sc = self.sc
        static = np.asarray(sc.chi_s_total[sc.freq.static_position]).real
        argmin = int(np.argmin(static))
        peak = chi_peak(sc)
        self.assertEqual(peak.meta["min_static_index"], argmin)
        self.assertIsInstance(peak.meta["min_static_index"], int)
        self.assertEqual(peak.meta["min_static_q"],
                         tuple(float(x) for x in sc.q.fractional[argmin]))
        self.assertEqual(peak.meta["min_static_real"], float(static[argmin]))
        self.assertAlmostEqual(peak.meta["min_static_real"], -6.0016, delta=1e-4)
        self.assertEqual(peak.meta["min_static_q"], (0.0, 0.375, 0.0))
        self.assertTrue(all(-0.5 <= x < 0.5 for x in peak.meta["min_static_q"]))
        self.assertIn("Stoner", peak.meta["note"])
        # the first q of the minimum, in stored order, when it is tied
        total = np.array(sc.chi_s_total)
        later = argmin + 1 + int(np.argmax(static[argmin + 1:] > static[argmin]))
        total[sc.freq.static_position, later] = static[argmin]
        tied = chi_peak(dataclasses.replace(sc, chi_s_total=total))
        self.assertEqual(tied.meta["min_static_index"], argmin)
        assert_deep_frozen(peak)


class TestFlexEntry(unittest.TestCase):

    def test_read_chiq_non_so_flex_refused(self):
        with self.assertRaises(MissingOutputError) as cm:
            read_chiq(fixture("flex_2orb_reduced"))
        self.assertIn("read_spin_charge", cm.exception.hint)


if __name__ == "__main__":
    unittest.main()
