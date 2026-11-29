"""Tests of the hwave_sc readers of ``hwave.results``: the eigenvalue file
(the reported leading eigenvalue and its convergence verdict) and the gap
(``gap.dat``, the spin-orbital ``gap.npz`` and ``gap_dynamic.npz``)."""
import dataclasses
import math
import unittest

import numpy as np
import tomli

from hwave.results import (
    FrequencyAxis, PairingEigenvalues, PairingGap, UnsupportedLayoutError, open_run,
    read_flex_green, read_pairing_eigenvalues, read_pairing_gap, read_spin_charge)
from tests.results_fixtures import (
    _write_toml, assert_deep_frozen, copy_fixture, fixture)

#: measured on the fixtures (numpy 2.4.6 and 1.26.4 agree to the digits);
#: the text values are the 8-digit numbers hwave_sc writes
SINGLET_LEADING = 7.22338557e-01      # sc_static eigenvalue.dat, leading_eigenvalue
SINGLET_ITERATION = 7.22338520e-01    # its "# Iteration eigenvalue" scalar
SINGLET_ROW6 = 7.34891070e-01         # its table row 6 (other parity, match 0)
TRIPLET_LEADING = 7.31468156e-01      # eigenvalue_triplet.dat
DYNAMIC_LEADING = 6.59471866e-02      # flex_1orb_dynamic eigenvalue.dat
DYNAMIC_NPZ = 0.06594718662674671     # its gap_dynamic.npz eigenvalue
SO_RPA_LEADING = 1.81905258e-02       # so_rpa eigenvalue.dat
SO_FLEX_LEADING = 1.27997004e-02      # so_flex eigenvalue.dat
SO_DYNAMIC_LEADING = 3.78431532e-02   # so_flex_dynamic eigenvalue_dynamic.dat
SO_SZ_RESIDUAL = 0.23631828154499981  # so_rpa gap.npz sz_conservation_residual
LEGACY_VALUE = 9.17482619e-01         # tests/sc/legacy_golden/eigenvalue.dat


def _rel(a, b):
    return abs(a - b) / abs(b)


def _edit_text(path, old, new, count=1):
    text = path.read_text()
    assert text.count(old) >= 1, (old, path)
    path.write_text(text.replace(old, new, count))


def _replace_line(path, old, new):
    lines = path.read_text().splitlines()
    hits = [i for i, line in enumerate(lines) if line == old]
    assert len(hits) == 1, (old, hits)
    lines[hits[0]] = new
    path.write_text("\n".join(lines) + "\n")


def _rewrite_npz(path, **changes):
    with np.load(path) as data:
        members = {k: data[k] for k in data.files}
    members.update(changes)
    np.savez(path, **members)


def _edit_toml(toml, edit):
    with open(toml, "rb") as f:
        config = tomli.load(f)
    edit(config)
    _write_toml(toml, config)
    return toml


def _gap_norm(gap):
    return float(np.sqrt(np.sum(np.abs(gap) ** 2)))


#: the fixtures of this module, built once per process
_FIXTURES = ("sc_static", "sc_static_not_converged", "sc_legacy", "flex_1orb_dynamic",
             "so_rpa", "so_flex", "so_flex_dynamic")


class TestEigenvalues(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        for name in _FIXTURES:
            fixture(name)

    def test_leading_not_iteration_scalar_nor_table_max(self):
        ev = read_pairing_eigenvalues(fixture("sc_static"))
        self.assertIsInstance(ev, PairingEigenvalues)
        self.assertLess(_rel(ev.leading, SINGLET_LEADING), 1e-8)
        self.assertLess(_rel(ev.iteration_value, SINGLET_ITERATION), 1e-8)
        self.assertLess(abs(ev.leading_imag), 1e-10)
        self.assertIs(ev.converged, True)
        self.assertEqual(ev.status, "converged")
        self.assertIs(ev.iteration_converged, True)
        self.assertEqual(ev.frequency, "static")
        self.assertEqual(ev.channel, "singlet")
        self.assertFalse(ev.spin_orbital)
        self.assertLess(_rel(ev.table["re"][6], SINGLET_ROW6), 1e-8)
        self.assertEqual(int(ev.table["match"][6]), 0)
        # the table maximum is a row of the other parity, never promoted
        self.assertGreater(float(np.max(ev.table["re"])), ev.leading)
        self.assertEqual(list(ev.table["index"]), list(range(11)))
        self.assertEqual(sorted(ev.table), ["abs", "im", "index", "match", "re"])
        self.assertIn("leading_eigenvalue", ev.header)
        self.assertEqual(ev.source.resolve(), (fixture("sc_static").parent / "output" /
                                               "eigenvalue.dat").resolve())

    def test_triplet(self):
        toml = fixture("sc_static_triplet")
        self.assertEqual(toml.parent, fixture("sc_static").parent)
        ev = read_pairing_eigenvalues(toml)
        self.assertLess(_rel(ev.leading, TRIPLET_LEADING), 1e-8)
        self.assertEqual(ev.channel, "triplet")
        self.assertEqual(ev.source.name, "eigenvalue_triplet.dat")

    def test_not_converged(self):
        ev = read_pairing_eigenvalues(fixture("sc_static_not_converged"))
        self.assertTrue(math.isnan(ev.leading))
        self.assertIs(ev.converged, False)
        self.assertEqual(ev.status, "not_converged")
        self.assertTrue(any("NaN" in note for note in ev.notes))
        self.assertTrue(math.isnan(ev.iteration_value))
        self.assertEqual(dict(ev.table), {})
        self.assertIsNone(ev.iteration_converged)

    def test_contract_violation(self):
        toml = copy_fixture("sc_static_not_converged")
        path = toml.parent / "output" / "eigenvalue_nc.dat"
        _replace_line(path, "# eigen_converged = false", "# eigen_converged = true")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_eigenvalues(toml)
        self.assertIn("eigen_converged", str(cm.exception))
        self.assertEqual(cm.exception.path.resolve(), path.resolve())

        toml = copy_fixture("sc_static_not_converged")
        path = toml.parent / "output" / "eigenvalue_nc.dat"
        _replace_line(path, "nan", "7.0e-01")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_eigenvalues(toml)
        self.assertIn("NaN", str(cm.exception))

    def test_iteration_converged_separate(self):
        toml = copy_fixture("sc_static")
        path = toml.parent / "output" / "eigenvalue.dat"
        _replace_line(path, "# iteration_converged = true",
                      "# iteration_converged = false")
        ev = read_pairing_eigenvalues(toml)
        self.assertIs(ev.converged, True)
        self.assertIs(ev.iteration_converged, False)
        self.assertLess(_rel(ev.leading, SINGLET_LEADING), 1e-8)

    def test_conflicting_converged_lines(self):
        toml = copy_fixture("sc_static")
        path = toml.parent / "output" / "eigenvalue.dat"
        _edit_text(path, "# Eigenvalue analysis\n",
                   "# eigen_converged = false\n# Eigenvalue analysis\n")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_eigenvalues(toml)
        self.assertIn("eigen_converged", str(cm.exception))

    def test_analysis_without_leading_line_refused(self):
        # neither the table maximum nor the iteration value is promoted
        for legacy in (False, True):
            toml = copy_fixture("sc_static")
            path = toml.parent / "output" / "eigenvalue.dat"
            lines = [line for line in path.read_text().splitlines()
                     if not line.startswith("# leading_eigenvalue")]
            if legacy:
                lines = [line for line in lines if "eigen_converged" not in line]
            path.write_text("\n".join(lines) + "\n")
            with self.assertRaises(UnsupportedLayoutError) as cm:
                read_pairing_eigenvalues(toml, legacy=legacy)
            self.assertIn("leading_eigenvalue", str(cm.exception))

    def test_table_row_column_count(self):
        toml = copy_fixture("sc_static")
        path = toml.parent / "output" / "eigenvalue.dat"
        lines = path.read_text().splitlines()
        row = next(i for i, line in enumerate(lines) if line.startswith("   3 "))
        lines[row] = lines[row].rsplit(" ", 1)[0]
        path.write_text("\n".join(lines) + "\n")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_eigenvalues(toml)
        self.assertIn("line {}".format(row + 1), str(cm.exception))

    def test_dynamic_header_grammars(self):
        ev = read_pairing_eigenvalues(fixture("flex_1orb_dynamic"))
        self.assertEqual(ev.header["eigenvalue_selection"], "LR_projected")
        self.assertEqual(ev.header["sector_selection"], "channel")
        self.assertEqual(ev.header["eigen_converged"], "true")
        for label, value in (("even_k_even_w", 1.0), ("odd_k_even_w", 0.0),
                             ("even_k_odd_w", 0.0), ("odd_k_odd_w", 0.0)):
            self.assertAlmostEqual(float(ev.header[label]), value, places=6)
        self.assertIn("gap_sector_weights", ev.header)

    def test_dynamic(self):
        ev = read_pairing_eigenvalues(fixture("flex_1orb_dynamic"))
        self.assertEqual(ev.frequency, "dynamic")
        self.assertLess(_rel(ev.leading, DYNAMIC_LEADING), 1e-8)
        self.assertIs(ev.converged, True)
        self.assertIsNone(ev.iteration_value)
        self.assertEqual(ev.header["sector_selection"], "channel")
        self.assertEqual(len(ev.table["re"]), 4)

    def test_so_eigenvalues(self):
        for name, value in (("so_rpa", SO_RPA_LEADING), ("so_flex", SO_FLEX_LEADING)):
            ev = read_pairing_eigenvalues(fixture(name))
            self.assertLess(_rel(ev.leading, value), 1e-8, name)
            self.assertTrue(ev.spin_orbital)
            self.assertIsNone(ev.channel)
            self.assertAlmostEqual(float(ev.table["w_psi"][0]), 1.0, delta=1e-12)
            for column in ("w_dx", "w_dy", "w_dz", "match"):
                self.assertIn(column, ev.table)

    def test_so_eigenvalues_temperature(self):
        toml = _edit_toml(copy_fixture("so_rpa"),
                          lambda c: c["mode"]["param"].update(T=0.6))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_eigenvalues(toml)
        self.assertIn("state_beta", str(cm.exception))

    def test_frequency_mismatch_refused(self):
        # a static input next to a dynamic eigenvalue file
        toml = _edit_toml(copy_fixture("flex_1orb_dynamic"),
                          lambda c: c["eliashberg"].pop("frequency"))
        with self.assertRaises(UnsupportedLayoutError):
            read_pairing_eigenvalues(toml)

    def test_legacy_eigenvalue(self):
        toml = fixture("sc_legacy")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_eigenvalues(toml)
        self.assertIn("legacy=True", str(cm.exception))
        ev = read_pairing_eigenvalues(toml, legacy=True)
        self.assertLess(_rel(ev.leading, LEGACY_VALUE), 1e-8)
        self.assertIsNone(ev.converged)
        self.assertEqual(ev.status, "unknown")
        notes = ev.meta["legacy_notes"]
        self.assertEqual(len(notes), 1)
        self.assertEqual(notes[0]["marker"], "eigen_converged")
        self.assertIn("eigen reporting contract", notes[0]["text"])
        self.assertIn(notes[0]["text"], ev.notes)


class TestGap(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        for name in _FIXTURES:
            fixture(name)

    def test_gap_static_parity(self):
        gap = read_pairing_gap(fixture("sc_static"))
        self.assertIsInstance(gap, PairingGap)
        self.assertEqual(gap.gap.shape, (2, 2, 8, 8, 1))
        self.assertLessEqual(gap.parity_residual, 1e-12)
        self.assertLess(abs(_gap_norm(gap.gap) - 1.0), 1e-8)
        self.assertEqual(gap.pairing_type, "singlet")
        self.assertEqual(gap.channel_model, "singlet")
        self.assertEqual(gap.frequency, "static")
        self.assertIs(gap.converged, True)
        self.assertIsNone(gap.freq)
        self.assertIsNone(gap.provenance)
        np.testing.assert_array_equal(gap.k_fractional[0], np.arange(8) / 8)
        np.testing.assert_array_equal(gap.k_fractional[2], [0.0])
        triplet = read_pairing_gap(fixture("sc_static_triplet"))
        self.assertEqual(triplet.channel_model, "triplet")
        self.assertLessEqual(triplet.parity_residual, 1e-12)
        # p = -1: the triplet gap is odd, so the singlet relation fails
        swapped = np.swapaxes(triplet.gap, 0, 1)
        neg = swapped[:, :, (-np.arange(8)) % 8][:, :, :, (-np.arange(8)) % 8]
        self.assertGreater(np.max(np.abs(triplet.gap - neg)), 0.1)

    def test_gap_dat_matches_file(self):
        gap = read_pairing_gap(fixture("sc_static"))
        path = fixture("sc_static").parent / "output" / "gap.dat"
        rows = [line.split() for line in path.read_text().splitlines()
                if not line.startswith("#")]
        # row 3 of the file: kx = 0, ky = 3 pi / 4
        row = [float(x) for x in rows[3]]
        self.assertAlmostEqual(row[1], 3 * math.pi / 4, places=7)
        self.assertEqual(gap.gap[0, 1, 0, 3, 0], complex(row[5], row[6]))
        # a row written shifted by -2 pi (ky = -pi/4) maps back to iy = 7
        row = [float(x) for x in rows[7]]
        self.assertLess(row[1], 0)
        self.assertEqual(gap.gap[1, 0, 0, 7, 0], complex(row[7], row[8]))

    def test_gap_dat_duplicate_row(self):
        toml = copy_fixture("sc_static")
        path = toml.parent / "output" / "gap.dat"
        lines = path.read_text().splitlines()
        lines.insert(5, lines[3])
        path.write_text("\n".join(lines) + "\n")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("line 6", str(cm.exception))
        self.assertEqual(cm.exception.path.resolve(), path.resolve())

    def test_gap_dat_off_mesh(self):
        toml = copy_fixture("sc_static")
        path = toml.parent / "output" / "gap.dat"
        lines = path.read_text().splitlines()
        parts = lines[10].split()
        parts[0] = "{:.8f}".format(float(parts[0]) + 0.01)
        lines[10] = " ".join(parts)
        path.write_text("\n".join(lines) + "\n")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("line 11", str(cm.exception))

    def test_gap_dat_of_dynamic_run_refused(self):
        # a static input reading the gap.dat slice of a dynamic run
        toml = _edit_toml(copy_fixture("flex_1orb_dynamic"),
                          lambda c: c["eliashberg"].pop("frequency"))
        (toml.parent / "output" / "eigenvalue.dat").unlink()
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("dynamic", str(cm.exception))

    def test_gap_not_converged(self):
        gap = read_pairing_gap(fixture("sc_static_not_converged"))
        self.assertIs(gap.converged, False)
        self.assertTrue(any("last iterate" in note for note in gap.meta["notes"]))
        self.assertEqual(gap.sources[0].name, "gap_nc.dat")

    def test_gap_eigenvalue_file_missing(self):
        toml = copy_fixture("sc_static")
        (toml.parent / "output" / "eigenvalue.dat").unlink()
        gap = read_pairing_gap(toml)
        self.assertIsNone(gap.converged)
        self.assertIs(gap.meta["eigenvalue_file_unchecked"], True)

    def test_gap_so(self):
        gap = read_pairing_gap(fixture("so_rpa"))
        self.assertIsNone(gap.pairing_type)
        self.assertEqual(gap.channel_model, "fermion_antisymmetric")
        self.assertTrue(gap.spin_orbital)
        self.assertEqual(gap.index_convention, "spin_block")
        self.assertEqual(gap.gap.shape, (2, 2, 4, 1, 1))
        self.assertIs(gap.sz_report["conserved"], False)
        self.assertLess(_rel(gap.sz_report["residual"], SO_SZ_RESIDUAL), 1e-8)
        self.assertEqual(gap.provenance.stage, "sc_so_static")
        self.assertIsNone(gap.parity_residual)
        self.assertIsNone(gap.eigenvectors)
        self.assertIs(gap.converged, True)
        self.assertAlmostEqual(gap.spin_weights["psi"], 1.0, delta=1e-12)
        self.assertEqual(gap.sources[0].name, "gap.npz")
        with_vectors = read_pairing_gap(fixture("so_rpa"), with_vectors=True)
        self.assertEqual(with_vectors.eigenvectors.shape, (4, 2, 2, 4, 1, 1))

    def test_gap_so_k_mesh_refused(self):
        toml = copy_fixture("so_rpa")
        path = toml.parent / "output" / "gap.npz"
        _rewrite_npz(path, kx=np.array([0.0, 1.6, math.pi, 1.5 * math.pi]))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("kx", str(cm.exception))
        self.assertEqual(cm.exception.path.resolve(), path.resolve())

    def test_gap_converged_flag_mismatch_refused(self):
        toml = copy_fixture("so_rpa")
        path = toml.parent / "output" / "eigenvalue.dat"
        _replace_line(path, "# eigen_converged = true", "# eigen_converged = false")
        _replace_line(path, "1.81905258e-02", "nan")
        lines = path.read_text().splitlines()
        lines = ["# leading_eigenvalue = nan nan"
                 if line.startswith("# leading_eigenvalue = ") else line
                 for line in lines]
        path.write_text("\n".join(lines) + "\n")
        self.assertIs(read_pairing_eigenvalues(toml).converged, False)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        message = str(cm.exception)
        self.assertIn("different hwave_sc runs", message)
        self.assertIn("eigenvalue.dat", message)
        self.assertIn("gap.npz", message)

    def test_gap_so_temperature_mismatch(self):
        for name, gap_name in (("so_rpa", "gap.npz"),
                               ("so_flex_dynamic", "gap_dynamic.npz")):
            toml = _edit_toml(copy_fixture(name),
                              lambda c: c["mode"]["param"].update(T=0.6))
            with self.assertRaises(UnsupportedLayoutError) as cm:
                read_pairing_gap(toml)
            self.assertEqual(cm.exception.path.name, gap_name, name)
        toml = _edit_toml(copy_fixture("so_rpa"),
                          lambda c: c["mode"]["param"].update(T=0.0))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("T > 0", str(cm.exception))
        self.assertEqual(cm.exception.path.name, "gap.npz")

    def test_gap_dynamic(self):
        gap = read_pairing_gap(fixture("flex_1orb_dynamic"))
        self.assertEqual(gap.gap.shape, (1, 1, 4, 4, 1, 32))
        self.assertIsInstance(gap.freq, FrequencyAxis)
        self.assertEqual(gap.freq.statistics, "fermion")
        self.assertIsNone(gap.freq.static_position)
        self.assertLess(_rel(gap.freq.values[16], math.pi * 0.5), 1e-15)
        self.assertEqual(gap.freq.nmat, 32)
        self.assertIn("even_k_even_w", gap.sector_weights)
        self.assertEqual(gap.sector_weights["sector_selection"], "channel")
        self.assertLess(_rel(gap.eigenvalue, DYNAMIC_NPZ), 1e-8)
        self.assertLessEqual(gap.parity_residual, 1e-12)
        self.assertLess(abs(_gap_norm(gap.gap) - 1.0), 1e-12)
        self.assertEqual(gap.pairing_type, "singlet")
        self.assertEqual(gap.frequency, "dynamic")
        self.assertIs(gap.converged, True)
        self.assertEqual([p.name for p in gap.sources],
                         ["gap_dynamic.npz", "eigenvalue.dat"])

    def test_parity_residual_none_branches(self):
        toml = copy_fixture("flex_1orb_dynamic")
        path = toml.parent / "output" / "gap_dynamic.npz"
        _rewrite_npz(path, sector_selection=np.array("combined_parity"))
        gap = read_pairing_gap(toml)
        self.assertIsNone(gap.parity_residual)
        self.assertTrue(any("sector_weights" in note for note in gap.meta["notes"]))

        toml = copy_fixture("flex_1orb_dynamic")
        path = toml.parent / "output" / "gap_dynamic.npz"
        with np.load(path) as data:
            zero = np.zeros_like(data["gap"])
        _rewrite_npz(path, gap=zero)
        gap = read_pairing_gap(toml)
        self.assertIsNone(gap.parity_residual)
        self.assertTrue(any("zero" in note for note in gap.meta["notes"]))

    def test_gap_dynamic_markers(self):
        cases = (("T", np.array(float("nan")), "T"),
                 ("pairing_type", np.array("triplet"), "pairing_type"),
                 ("axis_order", np.array("(orb2, orb1, kx, ky, kz, iomega)"),
                  "axis_order"),
                 ("momentum_convention", np.array("e_minus_ikR"),
                  "momentum_convention"),
                 ("frequency", np.array("static"), "frequency"))
        for member, value, word in cases:
            toml = copy_fixture("flex_1orb_dynamic")
            path = toml.parent / "output" / "gap_dynamic.npz"
            _rewrite_npz(path, **{member: value})
            with self.assertRaises(UnsupportedLayoutError, msg=member) as cm:
                read_pairing_gap(toml)
            self.assertIn(word, str(cm.exception), member)
            self.assertEqual(cm.exception.path.resolve(), path.resolve(), member)

    def test_gap_dynamic_temperature_mismatch(self):
        # the stored T is checked before the iomega grid
        toml = _edit_toml(copy_fixture("flex_1orb_dynamic"),
                          lambda c: c["mode"]["param"].update(T=0.6))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("computed at T = 0.5", str(cm.exception))
        self.assertEqual(cm.exception.path.name, "gap_dynamic.npz")

    def test_gap_dynamic_iomega_refused(self):
        toml = copy_fixture("flex_1orb_dynamic")
        path = toml.parent / "output" / "gap_dynamic.npz"
        with np.load(path) as data:
            iomega = data["iomega"] * (1 + 1e-9)
        _rewrite_npz(path, iomega=iomega)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("iomega", str(cm.exception))

    def test_gap_dynamic_legacy_markers(self):
        toml = copy_fixture("flex_1orb_dynamic")
        path = toml.parent / "output" / "gap_dynamic.npz"
        with np.load(path) as data:
            members = {k: data[k] for k in data.files
                       if k not in ("axis_order", "normalization", "momentum_convention")}
        np.savez(path, **members)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("legacy=True", str(cm.exception))
        gap = read_pairing_gap(toml, legacy=True)
        markers = sorted(n["marker"] for n in gap.meta["legacy_notes"])
        self.assertEqual(markers, ["axis_order", "momentum_convention", "normalization"])

    def test_gap_dynamic_shape_refused(self):
        toml = _edit_toml(copy_fixture("flex_1orb_dynamic"),
                          lambda c: c["mode"]["param"].update(Nmat=16))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("shape", str(cm.exception))

    def test_gap_eigenvalue_mismatch_refused(self):
        toml = copy_fixture("flex_1orb_dynamic")
        path = toml.parent / "output" / "eigenvalue.dat"
        _replace_line(path, "6.59471866e-02", "7.0e-02")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        message = str(cm.exception)
        self.assertIn("different hwave_sc runs", message)
        self.assertIn("eigenvalue.dat", message)
        self.assertIn("gap_dynamic.npz", message)

    def test_gap_so_dynamic(self):
        toml = fixture("so_flex_dynamic")
        gap = read_pairing_gap(toml)
        self.assertIsNone(gap.pairing_type)
        self.assertEqual(gap.channel_model, "fermion_antisymmetric")
        self.assertIsNone(gap.parity_residual)
        self.assertEqual(gap.freq.statistics, "fermion")
        self.assertEqual(len(gap.freq.values), 16)
        self.assertEqual(gap.provenance.stage, "sc_so_dynamic")
        self.assertIsInstance(gap.pauli_leakage, float)
        self.assertEqual(sorted(gap.frequency_parity_weights), ["even_w", "odd_w"])
        self.assertIs(gap.converged, True)
        self.assertEqual(gap.gap.shape, (2, 2, 4, 1, 1, 16))
        self.assertIsNone(gap.eigenvectors)
        self.assertIsNotNone(gap.sz_report)
        ev = read_pairing_eigenvalues(toml)
        self.assertEqual(ev.source.name, "eigenvalue_dynamic.dat")
        self.assertTrue(math.isfinite(ev.leading))
        self.assertLess(_rel(ev.leading, SO_DYNAMIC_LEADING), 1e-8)
        self.assertIs(ev.converged, True)
        self.assertIn("w_even_w", ev.table)
        self.assertLess(_rel(gap.eigenvalue, ev.leading), 1e-7)

    def test_sc_mode_readers(self):
        toml = _edit_toml(copy_fixture("sc_static"),
                          lambda c: c["mode"].update(mode="SC"))
        ev = read_pairing_eigenvalues(toml)
        self.assertLess(_rel(ev.leading, SINGLET_LEADING), 1e-8)
        gap = read_pairing_gap(toml)
        reference = read_pairing_gap(fixture("sc_static"))
        np.testing.assert_array_equal(gap.gap, reference.gap)
        self.assertEqual(gap.parity_residual, reference.parity_residual)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_spin_charge(toml)
        self.assertIn("hwave_sc", str(cm.exception))

    def test_flex_then_sc_one_run(self):
        run = open_run(fixture("flex_1orb_dynamic"))
        sc = read_spin_charge(run)
        green = read_flex_green(run)
        ev = read_pairing_eigenvalues(run)
        gap = read_pairing_gap(run)
        self.assertEqual(sc.freq.T, green.freq.T)
        self.assertEqual(gap.freq.T, green.freq.T)
        self.assertEqual(sc.freq.nmat, gap.freq.nmat)
        self.assertEqual(green.freq.nmat, gap.freq.nmat)
        np.testing.assert_allclose(gap.freq.values, green.freq.values, rtol=1e-12)
        self.assertLess(_rel(gap.eigenvalue, ev.leading), 1e-7)

    def test_no_eliashberg_table(self):
        with self.assertRaises(Exception) as cm:
            read_pairing_gap(fixture("rpa_1orb_reduced"))
        self.assertIn("[eliashberg]", str(cm.exception))

    def test_frozen(self):
        objs = [read_pairing_eigenvalues(fixture("sc_static")),
                read_pairing_gap(fixture("sc_static")),
                read_pairing_gap(fixture("so_rpa"), with_vectors=True),
                read_pairing_gap(fixture("flex_1orb_dynamic")),
                read_pairing_gap(fixture("so_flex_dynamic"))]
        for obj in objs:
            assert_deep_frozen(obj)
            with self.assertRaises(dataclasses.FrozenInstanceError):
                obj.meta = {}
        with self.assertRaises(TypeError):
            objs[0].header["leading_eigenvalue"] = "0"


if __name__ == "__main__":
    unittest.main()
