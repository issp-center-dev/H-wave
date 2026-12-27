"""Tests of the hwave_sc readers of ``hwave.results``: the eigenvalue file
(the reported leading eigenvalue and its convergence verdict) and the gap
(``gap.dat``, the spin-orbital ``gap.npz`` and ``gap_dynamic.npz``)."""
import dataclasses
import math
import unittest

import numpy as np
import tomli

from hwave.results import (
    FrequencyAxis, MissingOutputError, PairingEigenvalues, PairingGap,
    UnsupportedLayoutError, open_run,
    read_flex_green, read_pairing_eigenvalues, read_pairing_gap, read_spin_charge)
from hwave.results import pairing as results_pairing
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


def _pre_contract_file(toml, mode):
    """Rewrite the eigenvalue file of an ``sc_static`` copy in the format of
    the writer before the eigen reporting contract (sc.py ``_save_results``
    at 53440a74^, sc.py:7776-7814): ``# Iteration eigenvalue``, optional
    note lines, the value, ``# Eigenvalue analysis`` and the table; no
    ``eigen_converged``, no ``iteration_converged`` and no
    ``# leading_eigenvalue`` line. In ``solver_mode = "eigenvalue"`` the
    value was table row 0 (``eigenvalues_eig[0].real``, sc.py:9500-9503); in
    ``"both"`` it was the power iteration's."""
    path = toml.parent / "output" / "eigenvalue.dat"
    lines = path.read_text().splitlines()
    start = lines.index("# Eigenvalue analysis")
    table = lines[start:]
    row0 = float(table[2].split()[1])
    head = ["# Iteration eigenvalue"]
    if mode == "eigenvalue":
        head.append("{:.8e}".format(row0))
    else:
        head.append("{:.8e}".format(SINGLET_ITERATION))
    path.write_text("\n".join(head + table) + "\n")
    return path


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
        # a file with eigen_converged (a current writer) always has the line:
        # neither the table maximum nor the iteration value is promoted, and
        # legacy=True does not apply
        for legacy in (False, True):
            toml = copy_fixture("sc_static")
            path = toml.parent / "output" / "eigenvalue.dat"
            lines = [line for line in path.read_text().splitlines()
                     if not line.startswith("# leading_eigenvalue")]
            path.write_text("\n".join(lines) + "\n")
            with self.assertRaises(UnsupportedLayoutError) as cm:
                read_pairing_eigenvalues(toml, legacy=legacy)
            self.assertIn("leading_eigenvalue", str(cm.exception))
            self.assertNotIn("pass legacy=True", str(cm.exception))

    def test_legacy_analysis_files(self):
        # the pre-contract "eigenvalue" and "both" files: refused without
        # legacy=True, read with it from the value line, with two notes
        for mode, value in (("eigenvalue", SINGLET_LEADING),
                            ("both", SINGLET_ITERATION)):
            toml = copy_fixture("sc_static")
            _pre_contract_file(toml, mode)
            with self.assertRaises(UnsupportedLayoutError) as cm:
                read_pairing_eigenvalues(toml)
            self.assertIn("legacy=True", str(cm.exception))
            ev = read_pairing_eigenvalues(toml, legacy=True)
            self.assertLess(_rel(ev.leading, value), 1e-8, mode)
            self.assertIsNone(ev.converged)
            self.assertEqual(ev.status, "unknown")
            self.assertIsNone(ev.iteration_value)
            self.assertEqual(ev.meta["layout"], "legacy_analysis")
            self.assertEqual([n["marker"] for n in ev.meta["legacy_notes"]],
                             ["eigen_converged", "leading_eigenvalue"])
            self.assertLess(_rel(ev.table["re"][6], SINGLET_ROW6), 1e-8)
            gap = read_pairing_gap(toml, legacy=True)
            self.assertIsNone(gap.converged)

    def test_layouts(self):
        # "both" keeps the iteration value; the default "eigenvalue" mode
        # writes the analysis' leader under the iteration title and is an
        # analysis layout without an iteration value
        ev = read_pairing_eigenvalues(fixture("sc_static"))
        self.assertEqual(ev.meta["layout"], "iteration+analysis")
        ev = read_pairing_eigenvalues(fixture("so_rpa"))
        self.assertEqual(ev.meta["layout"], "analysis")
        self.assertIsNone(ev.iteration_value)
        self.assertIsNone(ev.iteration_converged)
        ev = read_pairing_eigenvalues(fixture("sc_static_not_converged"))
        self.assertEqual(ev.meta["layout"], "iteration")

    def test_token_only_header_line(self):
        # dynamic.py writes "# zero_chi_s=...  zero_chi_c=..." as one line
        toml = copy_fixture("flex_1orb_dynamic")
        path = toml.parent / "output" / "eigenvalue.dat"
        _edit_text(path, "# eigen_converged=true\n",
                   "# eigen_converged=true\n# zero_chi_s=true  zero_chi_c=false\n")
        ev = read_pairing_eigenvalues(toml)
        self.assertEqual(ev.header["zero_chi_s"], "true")
        self.assertEqual(ev.header["zero_chi_c"], "false")
        self.assertFalse(any("zero_chi" in note for note in ev.notes))

    def test_mode_param_exact_case(self):
        # hwave_sc reads [mode.param] with its exact case (a plain dict)
        def rename(old, new):
            def edit(c):
                c["mode"]["param"][new] = c["mode"]["param"].pop(old)
            return edit

        toml = _edit_toml(copy_fixture("so_rpa"), rename("T", "t"))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("exact case", str(cm.exception))
        self.assertIn("'t'", str(cm.exception))
        with self.assertRaises(UnsupportedLayoutError):
            read_pairing_eigenvalues(toml)
        # CellShape / SubShape are the exception: hwave_sc reads them
        # case-insensitively, and so does the reader (#306)
        ref = read_pairing_gap(copy_fixture("sc_static"))
        toml = _edit_toml(copy_fixture("sc_static"), rename("CellShape", "cellshape"))
        got = read_pairing_gap(toml)
        self.assertEqual(got.gap.shape, ref.gap.shape)
        self.assertEqual(read_pairing_eigenvalues(toml).leading,
                         read_pairing_eigenvalues(copy_fixture("sc_static")).leading)

        # a TOML with two spellings of one key: hwave_sc refuses it, and so
        # do the readers, with the layout error naming the input
        from hwave.results._lattice import sc_mesh
        for mode in ("SC", "RPA"):
            for key, extra in (("CellShape", "cellshape"), ("CellShape", "CELLSHAPE"),
                               ("SubShape", "subshape"), ("SubShape", "SUBSHAPE")):
                def both(c, mode=mode, key=key, extra=extra):
                    c["mode"]["mode"] = mode
                    c["mode"]["param"][extra] = c["mode"]["param"][key]
                toml = _edit_toml(copy_fixture("sc_static"), both)
                run = open_run(toml)
                calls = [lambda: sc_mesh(run), lambda: read_pairing_gap(toml),
                         lambda: read_pairing_eigenvalues(toml),
                         lambda: read_pairing_eigenvalues(run)]
                if mode == "SC":
                    calls.append(lambda: run.param(key))
                for call in calls:
                    with self.subTest(mode=mode, key=key, extra=extra):
                        with self.assertRaises(UnsupportedLayoutError) as cm:
                            call()
                        self.assertIn("more than once", str(cm.exception))
                        self.assertIn(str(toml.name), str(cm.exception))

        # the same for a key of [eliashberg]
        def both(c):
            c["eliashberg"]["Output_Gap"] = "other.dat"
            c["eliashberg"].setdefault("output_gap", "gap.dat")
        toml = _edit_toml(copy_fixture("sc_static"), both)
        for call in (read_pairing_gap, read_pairing_eigenvalues):
            with self.subTest(call=call.__name__):
                with self.assertRaisesRegex(
                        UnsupportedLayoutError, "output_gap is given more than once"):
                    call(toml)

        def drop(c):
            del c["mode"]["param"]["CellShape"]
        toml = _edit_toml(copy_fixture("sc_static"), drop)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("CellShape is not set", str(cm.exception))
        self.assertNotIn("exact case", str(cm.exception))
        # hwave_sc takes Nmat = 1024 for "nmat": the stored gap does not fit
        toml = _edit_toml(copy_fixture("flex_1orb_dynamic"), rename("Nmat", "nmat"))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("1024", str(cm.exception))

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

    def test_converged_infinite_refused(self):
        toml = copy_fixture("sc_static")
        path = toml.parent / "output" / "eigenvalue.dat"
        # the imaginary part is BLAS-dependent: match the line by its key
        lines = path.read_text().splitlines()
        hits = [i for i, line in enumerate(lines)
                if line.startswith("# leading_eigenvalue = ")]
        self.assertEqual(len(hits), 1)
        lines[hits[0]] = "# leading_eigenvalue = inf 0.0"
        path.write_text("\n".join(lines) + "\n")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_eigenvalues(toml)
        self.assertIn("eigen_converged = true with the eigenvalue inf", str(cm.exception))

    def test_integer_column_text(self):
        # "--1" passed the old digit test and raised a bare ValueError
        for bad in ("--1", "1.5", "\u0661"):
            with self.subTest(bad=bad):
                toml = copy_fixture("sc_static")
                path = toml.parent / "output" / "eigenvalue.dat"
                lines = path.read_text().splitlines()
                row = lines.index("# Eigenvalue analysis") + 2     # table row 0
                parts = lines[row].split()
                self.assertEqual(parts[0], "0")
                lines[row] = "   " + "  ".join([bad] + parts[1:])
                path.write_text("\n".join(lines) + "\n")
                with self.assertRaises(UnsupportedLayoutError):
                    read_pairing_eigenvalues(toml)

    def test_so_state_beta_rules(self):
        for value in ("nan", "inf", "-2.0", "0.0"):
            with self.subTest(state_beta=value):
                toml = copy_fixture("so_rpa")
                path = toml.parent / "output" / "eigenvalue.dat"
                _replace_line(path, "# state_beta = 2.0", "# state_beta = " + value)
                with self.assertRaises(UnsupportedLayoutError) as cm:
                    read_pairing_eigenvalues(toml)
                self.assertIn("state_beta", str(cm.exception))
        # every spin-orbital writer records it: absent needs legacy=True
        toml = copy_fixture("so_rpa")
        path = toml.parent / "output" / "eigenvalue.dat"
        lines = [line for line in path.read_text().splitlines()
                 if not line.startswith("# state_beta")]
        path.write_text("\n".join(lines) + "\n")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_eigenvalues(toml)
        self.assertIn("legacy=True", str(cm.exception))
        ev = read_pairing_eigenvalues(toml, legacy=True)
        self.assertEqual([n["marker"] for n in ev.meta["legacy_notes"]], ["state_beta"])
        self.assertIn(results_pairing.LEGACY_STATE_NOTE, ev.notes)
        for name in ("so_flex", "so_flex_dynamic"):
            ev = read_pairing_eigenvalues(fixture(name))
            self.assertIn("state_beta", ev.header, name)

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

    def test_gap_both_analysis_failed(self):
        # "both": the iteration converged, the analysis did not; the gap
        # written is the iteration's (static.py:1166-1172)
        toml = copy_fixture("sc_static")
        path = toml.parent / "output" / "eigenvalue.dat"
        _replace_line(path, "# eigen_converged = true", "# eigen_converged = false")
        lines = ["# leading_eigenvalue = nan nan"
                 if line.startswith("# leading_eigenvalue = ") else line
                 for line in path.read_text().splitlines()]
        path.write_text("\n".join(lines) + "\n")
        gap = read_pairing_gap(toml)
        self.assertIs(gap.converged, False)
        self.assertTrue(any("converged power iteration" in n for n in gap.meta["notes"]))
        self.assertFalse(any("last iterate" in n for n in gap.meta["notes"]))

    def _dynamic_not_converged(self, selection, drop_selection=False):
        toml = copy_fixture("flex_1orb_dynamic")
        out = toml.parent / "output"
        changes = {"eigen_converged": np.array(False),
                   "eigenvalue": np.array(float("nan")),
                   "eigenvalue_selection": np.array(selection)}
        _rewrite_npz(out / "gap_dynamic.npz", **changes)
        if drop_selection:
            path = out / "gap_dynamic.npz"
            with np.load(path) as data:
                members = {k: data[k] for k in data.files
                           if k != "eigenvalue_selection"}
            np.savez(path, **members)
        ev = out / "eigenvalue.dat"
        _replace_line(ev, "# eigen_converged=true", "# eigen_converged=false")
        _replace_line(ev, "# eigenvalue_selection: LR_projected",
                      "# eigenvalue_selection: {}".format(selection))
        _replace_line(ev, "6.59471866e-02", "nan")
        return toml

    def test_dynamic_gap_note_follows_the_selection(self):
        # only a power iteration's gap is "the last iterate"; a NaN of the
        # eigenvalue solver (no certified leader) or an unknown/legacy
        # selection gets the neutral note
        for selection, drop, note in (
                ("iteration", False, results_pairing.LAST_ITERATE_NOTE),
                ("not-converged", False, results_pairing.NOT_EIGENVECTOR_NOTE),
                ("not-converged", True, results_pairing.NOT_EIGENVECTOR_NOTE)):
            with self.subTest(selection=selection, legacy_npz=drop):
                gap = read_pairing_gap(self._dynamic_not_converged(selection, drop))
                self.assertIs(gap.converged, False)
                self.assertIn(note, gap.meta["notes"])
                other = ({results_pairing.LAST_ITERATE_NOTE,
                          results_pairing.NOT_EIGENVECTOR_NOTE} - {note}).pop()
                self.assertNotIn(other, gap.meta["notes"])
                self.assertEqual(gap.meta["eigenvalue_selection"],
                                 None if drop else selection)

    def test_dynamic_seed_tracked_branch_is_a_field(self):
        # a seeded shift-invert run: the seed-tracked branch is exposed as
        # meta["seed_tracked_branch"] by both readers, not only as a note
        from hwave.solver.eliashberg.dynamic import SEED_BRANCH_NOTE
        toml = fixture("flex_1orb_dynamic")
        self.assertIs(read_pairing_gap(toml).meta["seed_tracked_branch"], False)
        self.assertIs(read_pairing_eigenvalues(toml).meta["seed_tracked_branch"],
                      False)
        toml = copy_fixture("flex_1orb_dynamic")
        out = toml.parent / "output"
        _rewrite_npz(out / "gap_dynamic.npz",
                     eigenvalue_selection=np.array("shift-invert"),
                     eigenvalue_seed_branch=np.array(SEED_BRANCH_NOTE))
        ev = out / "eigenvalue.dat"
        _replace_line(ev, "# eigenvalue_selection: LR_projected",
                      "# eigenvalue_selection: shift-invert\n# " + SEED_BRANCH_NOTE)
        gap = read_pairing_gap(toml)
        self.assertIs(gap.meta["seed_tracked_branch"], True)
        self.assertEqual(gap.meta["eigenvalue_selection"], "shift-invert")
        evs = read_pairing_eigenvalues(toml)
        self.assertIs(evs.meta["seed_tracked_branch"], True)
        self.assertTrue(evs.converged)

    def _seed_branch_case(self, marker, selection="shift-invert",
                          ev_note=True, ev_selection=None):
        from hwave.solver.eliashberg.dynamic import SEED_BRANCH_NOTE
        toml = copy_fixture("flex_1orb_dynamic")
        out = toml.parent / "output"
        changes = {"eigenvalue_selection": np.array(selection)}
        if marker is not None:
            changes["eigenvalue_seed_branch"] = marker
        _rewrite_npz(out / "gap_dynamic.npz", **changes)
        ev_sel = selection if ev_selection is None else ev_selection
        _replace_line(out / "eigenvalue.dat", "# eigenvalue_selection: LR_projected",
                      "# eigenvalue_selection: {}".format(ev_sel)
                      + ("\n# " + SEED_BRANCH_NOTE if ev_note else ""))
        return toml

    def test_seed_branch_marker_is_validated(self):
        from hwave.solver.eliashberg.dynamic import SEED_BRANCH_NOTE
        note = np.array(SEED_BRANCH_NOTE)
        for name, kw, needle in (
                ("non-scalar", dict(marker=np.array([SEED_BRANCH_NOTE] * 2)),
                 "single value"),
                ("wrong text", dict(marker=np.array("some other text")),
                 "eigenvalue_seed_branch"),
                ("selection", dict(marker=note, selection="LR_projected"),
                 "shift-invert"),
                ("files disagree on the marker",
                 dict(marker=note, ev_note=False), "different hwave_sc runs"),
                ("files disagree on the selection",
                 dict(marker=None, selection="LR_projected", ev_note=False,
                      ev_selection="LM"), "different hwave_sc runs")):
            with self.subTest(name):
                toml = self._seed_branch_case(**kw)
                with self.assertRaises(UnsupportedLayoutError) as cm:
                    read_pairing_gap(toml)
                self.assertIn(needle, str(cm.exception))

    def test_eigenvalue_file_seed_note_is_validated(self):
        # read_pairing_eigenvalues alone: the seed-branch note is accepted
        # only in a converged dynamic file with eigenvalue_selection =
        # "shift-invert"
        from hwave.solver.eliashberg.dynamic import SEED_BRANCH_NOTE
        for name, selection, converged in (("LM", "LM", True),
                                           ("not converged", "shift-invert", False)):
            with self.subTest(name):
                toml = copy_fixture("flex_1orb_dynamic")
                ev = toml.parent / "output" / "eigenvalue.dat"
                _replace_line(ev, "# eigenvalue_selection: LR_projected",
                              "# eigenvalue_selection: {}\n# {}".format(
                                  selection, SEED_BRANCH_NOTE))
                if not converged:
                    _replace_line(ev, "# eigen_converged=true",
                                  "# eigen_converged=false")
                    _replace_line(ev, "6.59471866e-02", "nan")
                with self.assertRaises(UnsupportedLayoutError) as cm:
                    read_pairing_eigenvalues(toml)
                self.assertIn("seed-tracked-branch note", str(cm.exception))
        # the accepted case
        toml = copy_fixture("flex_1orb_dynamic")
        ev = toml.parent / "output" / "eigenvalue.dat"
        _replace_line(ev, "# eigenvalue_selection: LR_projected",
                      "# eigenvalue_selection: shift-invert\n# " + SEED_BRANCH_NOTE)
        self.assertIs(read_pairing_eigenvalues(toml).meta["seed_tracked_branch"], True)

    def test_seed_branch_marker_requires_convergence(self):
        from hwave.solver.eliashberg.dynamic import SEED_BRANCH_NOTE
        toml = copy_fixture("flex_1orb_dynamic")
        out = toml.parent / "output"
        _rewrite_npz(out / "gap_dynamic.npz",
                     eigen_converged=np.array(False),
                     eigenvalue=np.array(float("nan")),
                     eigenvalue_selection=np.array("shift-invert"),
                     eigenvalue_seed_branch=np.array(SEED_BRANCH_NOTE))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml, legacy=True)
        self.assertIn("eigenvalue_seed_branch", str(cm.exception))

    def test_gap_npz_contract(self):
        for changes in ({"eigen_converged": np.array(False)},
                        {"eigenvalue": np.array(float("nan"))}):
            toml = copy_fixture("flex_1orb_dynamic")
            path = toml.parent / "output" / "gap_dynamic.npz"
            _rewrite_npz(path, **changes)
            with self.assertRaises(UnsupportedLayoutError) as cm:
                read_pairing_gap(toml)
            self.assertIn("contract", str(cm.exception))
            self.assertEqual(cm.exception.path.resolve(), path.resolve())

    def test_gap_npz_without_converged_follows_eigenvalue_file(self):
        toml = copy_fixture("flex_1orb_dynamic")
        path = toml.parent / "output" / "gap_dynamic.npz"
        with np.load(path) as data:
            members = {k: data[k] for k in data.files if k != "eigen_converged"}
        np.savez(path, **members)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("legacy=True", str(cm.exception))
        gap = read_pairing_gap(toml, legacy=True)
        self.assertIs(gap.converged, True)
        self.assertEqual([n["marker"] for n in gap.meta["legacy_notes"]],
                         ["eigen_converged"])

    def test_gap_carries_eigenvalue_file_legacy_notes(self):
        toml = copy_fixture("sc_static")
        _pre_contract_file(toml, "both")
        gap = read_pairing_gap(toml, legacy=True)
        self.assertIsNone(gap.converged)
        self.assertIn("eigen_converged", [n["marker"] for n in gap.meta["legacy_notes"]])
        self.assertIn(results_pairing.LEGACY_EIGEN_NOTE, gap.meta["notes"])

    def test_gap_infinite_eigenvalue_refused(self):
        toml = copy_fixture("flex_1orb_dynamic")
        path = toml.parent / "output" / "gap_dynamic.npz"
        _rewrite_npz(path, eigenvalue=np.array(float("inf")))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_pairing_gap(toml)
        self.assertIn("contract", str(cm.exception))

    def test_gap_so_partial_sz_report_refused(self):
        for drop in ("sz_conserved", "sz_weight_upup", "sz_conservation_residual"):
            with self.subTest(drop=drop):
                toml = copy_fixture("so_rpa")
                path = toml.parent / "output" / "gap.npz"
                with np.load(path) as data:
                    members = {k: data[k] for k in data.files if k != drop}
                np.savez(path, **members)
                with self.assertRaises(UnsupportedLayoutError) as cm:
                    read_pairing_gap(toml)
                self.assertIn("S_z report is incomplete", str(cm.exception))
                self.assertIn(drop, str(cm.exception))

    def test_pairing_type_bond_dynamic_route(self):
        # hwave_sc lowercases pairing_type on the bond-resolved dynamic route
        # only (bond_io.py solve_dynamic_bond)
        import tempfile, shutil
        from pathlib import Path
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        head = '[mode]\nmode = "SC"\n[eliashberg]\npairing_type = "Singlet"\n'
        for extra, expected in (('frequency = "dynamic"\nbond_channels = true\n', "singlet"),
                                ('frequency = "dynamic"\nbond_channels = "yes"\n',
                                 "singlet"),
                                ('frequency = "dynamic"\n', None),
                                ('bond_channels = true\n', None)):
            with self.subTest(extra=extra):
                toml = tmp / "input.toml"
                toml.write_text(head + extra)
                run = open_run(toml)
                if expected is None:
                    with self.assertRaises(UnsupportedLayoutError):
                        results_pairing._pairing_type(run)
                else:
                    self.assertEqual(results_pairing._pairing_type(run), expected)
        toml.write_text(head + 'frequency = "dynamic"\nbond_channels = "maybe"\n')
        with self.assertRaisesRegex(UnsupportedLayoutError, "bond_channels"):
            results_pairing._pairing_type(open_run(toml))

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
        # numbers only; the selection is in meta
        self.assertNotIn("sector_selection", gap.sector_weights)
        self.assertTrue(all(isinstance(v, float) for v in gap.sector_weights.values()))
        self.assertEqual(gap.meta["sector_selection"], "channel")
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
        with self.assertRaises(MissingOutputError) as cm:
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
