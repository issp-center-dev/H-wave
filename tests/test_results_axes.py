"""Tests of ``hwave.results.axes`` (frequency and momentum axes, the legacy
table of the susceptibility markers) and ``hwave.results.provenance``."""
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
    FrequencyAxis, Provenance, QGrid, UnsupportedLayoutError, check_same_run,
    open_run, read_provenance)
from hwave.results import _io, axes
from hwave.results.axes import (
    TEMPERATURE_UNVERIFIED_NOTE, check_chi_markers, config_lattice,
    file_frequency_axis, frequency_axis, q_grid, rpa_frequency_source,
    temperature_meta)
from hwave.solver import fingerprint, rpa
from tests.results_fixtures import (
    _write_toml, assert_deep_frozen, copy_fixture, fixture, run_input)


def rewrite_npz(path, drop=(), **changes):
    """Rewrite the archive ``path`` in place without the members ``drop``
    and with ``changes`` applied."""
    path = Path(path)
    with np.load(path, allow_pickle=False) as data:
        members = {k: data[k] for k in data.files if k not in drop}
    members.update(changes)
    np.savez(path, **members)


def edit_toml(toml, edit):
    """Apply ``edit`` to the parsed input ``toml`` and write it back."""
    with open(toml, "rb") as f:
        config = tomli.load(f)
    edit(config)
    _write_toml(toml, config)
    return toml


def set_param(toml, **param):
    return edit_toml(toml, lambda c: c["mode"]["param"].update(param))


def axis_of(toml, key, member, statistics, legacy=False):
    run = open_run(toml)
    return file_frequency_axis(run, run.path(key), member=member,
                               statistics=statistics, legacy=legacy)


def grid_of(toml, key, member):
    run = open_run(toml)
    path = run.path(key)
    cell, sub = config_lattice(run)
    shapes = _io.member_shapes(path)
    _, q_ax = axes.payload_axes(member, shapes[member])
    with _io.open_npz(path) as data:
        return q_grid(data, cell_shape=cell, sub_shape=sub, path=path,
                      payload_q_len=shapes[member][q_ax])


class _Tmp(unittest.TestCase):

    def tmpdir(self):
        d = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        return d


class TestFrequencyAxis(_Tmp):

    @classmethod
    def setUpClass(cls):
        for name in ("rpa_1orb_reduced", "rpa_1orb_window", "rpa_1orb_window_nostatic",
                     "rpa_1orb_from_init", "flex_2orb_reduced"):
            fixture(name)

    def test_boson_axis_full(self):
        freq, notes = axis_of(fixture("rpa_1orb_reduced"), "chiq", "chiq", "boson")
        np.testing.assert_array_equal(freq.index, np.arange(64))
        self.assertEqual(freq.nmat, 64)
        self.assertEqual(freq.T, 0.6)
        self.assertEqual(freq.values[32], 0.0)
        # nu_n = (2n - Nmat) pi T: n = 33 is 2 pi T
        self.assertAlmostEqual(freq.values[33] / (2 * math.pi * 0.6), 1.0, delta=1e-15)
        self.assertEqual(freq.static_position, 32)
        self.assertEqual(freq.matsubara[32], 0)
        self.assertEqual(notes, [])
        assert_deep_frozen(freq)

    def test_filtered_axis_static_position(self):
        freq, _ = axis_of(fixture("rpa_1orb_window"), "chiq", "chiq", "boson")
        np.testing.assert_array_equal(freq.index, [30, 31, 32, 33, 34])
        self.assertEqual(freq.static_position, 2)
        np.testing.assert_array_equal(freq.matsubara, [-2, -1, 0, 1, 2])

    def test_no_static_window(self):
        freq, _ = axis_of(fixture("rpa_1orb_window_nostatic"), "chiq", "chiq", "boson")
        np.testing.assert_array_equal(freq.index, [0, 1, 2, 3])
        self.assertIsNone(freq.static_position)

    def test_fermion_axis(self):
        freq, _ = axis_of(fixture("flex_2orb_reduced"), "green", "green", "fermion")
        # omega_j = (2j + 1 - Nmat) pi T with T = 1
        self.assertAlmostEqual(freq.values[0] / (-63 * math.pi), 1.0, delta=1e-15)
        self.assertAlmostEqual(freq.values[32] / math.pi, 1.0, delta=1e-15)
        self.assertEqual(freq.matsubara[32], 0)
        self.assertIsNone(freq.static_position)
        self.assertEqual(freq.statistics, "fermion")

    def synthetic(self, freq_index=None, nmat=None, nfreq=None, **extra):
        """A file with a payload of ``nfreq`` frequencies and the given
        markers; returns ``(scalars, shapes, path, nfreq)``."""
        members = dict(extra)
        if freq_index is not None:
            members["freq_index"] = np.asarray(freq_index)
        if nmat is not None:
            members["nmat"] = nmat
        nfreq = nfreq if nfreq is not None else len(freq_index)
        members["chiq"] = np.zeros((nfreq, 1))
        path = self.tmpdir() / "synthetic_chiq.npz"
        np.savez(path, **members)
        return _io.scalar_members(path), _io.member_shapes(path), path, nfreq

    def call(self, scalars, shapes, path, nfreq, T=1.0, config_nmat=64, legacy=False,
             source="config", statistics="boson"):
        return frequency_axis(scalars, shapes, statistics=statistics, T=T,
                              frequency_source=source, config_nmat=config_nmat,
                              legacy=legacy, path=path, payload_axis_len=nfreq)

    def assert_refused(self, *args, **kwargs):
        with self.assertRaises(UnsupportedLayoutError) as cm:
            self.call(*args, **kwargs)
        self.assertIn("synthetic_chiq.npz", str(cm.exception))
        return cm.exception

    def test_axis_invalid(self):
        good = self.synthetic([0, 1, 2, 3], nmat=64)
        self.call(*good)
        for label, index in (("duplicate", [0, 1, 1, 2]), ("unsorted", [0, 2, 1, 3]),
                             ("out of range", [0, 1, 2, 64]), ("negative", [-1, 0, 1, 2]),
                             ("float", [0.0, 1.0, 2.0, 3.0]),
                             ("2-d", [[0, 1], [2, 3]])):
            with self.subTest(label):
                f = self.synthetic(index, nmat=64, nfreq=4)
                self.assert_refused(*f)
        with self.subTest("odd nmat"):
            self.assert_refused(*self.synthetic([0, 1], nmat=63), config_nmat=63)
        with self.subTest("non-scalar nmat"):
            self.assert_refused(*self.synthetic([0, 1], nmat=np.array([64])))
        with self.subTest("stored nmat differs from the config"):
            self.assert_refused(*self.synthetic([0, 1], nmat=64), config_nmat=32)
        with self.subTest("length differs from the payload"):
            scalars, shapes, path, _ = good
            self.assert_refused(scalars, shapes, path, 5)
        for T in (0.0, float("nan"), -1.0, float("inf"), None, True):
            with self.subTest(T=T):
                err = self.assert_refused(*good, T=T)
                self.assertIn("T > 0", str(err))

    def test_external_unverified_validates_the_rest(self):
        freq, _ = self.call(*self.synthetic([30, 31, 32], nmat=64),
                            T=None, source="external_unverified")
        self.assertIsNone(freq.values)
        self.assertIsNone(freq.T)
        self.assertEqual(freq.static_position, 2)
        self.assert_refused(*self.synthetic([0, 2, 1], nmat=64), T=None,
                            source="external_unverified")
        scalars, shapes, path, _ = self.synthetic([0, 1, 2], nmat=64)
        self.assert_refused(scalars, shapes, path, 4, T=None,
                            source="external_unverified")
        with self.assertRaises(ValueError):
            self.call(*self.synthetic([0], nmat=64), source="guess")

    def test_ir_native_refused(self):
        scalars, shapes, path, nfreq = self.synthetic(
            nfreq=8, matsubara_basis="ir", ir_freq_n=np.arange(8))
        err = self.assert_refused(scalars, shapes, path, nfreq)
        self.assertIn("write_densified = true", str(err))

    def test_chi0q_init_temperature_unverified(self):
        toml = fixture("rpa_1orb_from_init")
        run = open_run(toml)
        self.assertEqual(rpa_frequency_source(run), "external_unverified")
        self.assertEqual(rpa_frequency_source(open_run(fixture("rpa_1orb_reduced"))),
                         "config")
        freq, _ = axis_of(toml, "chiq", "chiq", "boson")
        self.assertIsNone(freq.values)
        self.assertIsNone(freq.T)
        self.assertEqual(freq.static_position, 32)
        np.testing.assert_array_equal(freq.index, np.arange(64))
        meta = temperature_meta(freq)
        self.assertIs(meta["temperature_unverified"], True)
        self.assertEqual(meta["temperature_note"], TEMPERATURE_UNVERIFIED_NOTE)
        self.assertEqual(temperature_meta(axis_of(fixture("rpa_1orb_reduced"), "chiq",
                                                  "chiq", "boson")[0]), {})

    def test_chi0q_init_case_variants(self):
        for spelling in ("Chi0Q_Init", "CHI0Q_INIT"):
            with self.subTest(spelling):
                toml = copy_fixture("rpa_1orb_from_init")
                toml.write_text(toml.read_text().replace("chi0q_init", spelling))
                self.assertIn(spelling, toml.read_text())
                freq, _ = axis_of(toml, "chiq", "chiq", "boson")
                self.assertIsNone(freq.values)
                self.assertIsNone(freq.T)
                self.assertEqual(freq.static_position, 32)
        toml = copy_fixture("rpa_1orb_from_init")
        toml.write_text(toml.read_text().replace(
            '  chi0q_init = "chi0q_source.npz"',
            '  chi0q_init = "chi0q_source.npz"\n  Chi0q_init = "chi0q_source.npz"'))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            axis_of(toml, "chiq", "chiq", "boson")
        self.assertIn("Chi0q_init", str(cm.exception))
        with self.assertRaises(UnsupportedLayoutError):
            self.call(*self.synthetic([0, 1], nmat=64), T=None, source="config")

    def test_effective_nmat(self):
        freq, _ = axis_of(fixture("flex_2orb_reduced"), "green", "green", "fermion")
        self.assertEqual(freq.nmat, 64)
        self.assertNotIn("nmat", _io.member_shapes(open_run(
            fixture("flex_2orb_reduced")).path("green")))
        toml = set_param(copy_fixture("flex_2orb_reduced"), Nmat=32)
        for key, statistics in (("chiq_s", "boson"), ("green", "fermion")):
            with self.subTest(key):
                with self.assertRaises(UnsupportedLayoutError) as cm:
                    axis_of(toml, key, key, statistics)
                self.assertIn(key, str(cm.exception))
        toml = set_param(copy_fixture("rpa_1orb_reduced"), Nmat=32)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            axis_of(toml, "chiq", "chiq", "boson")
        self.assertIn("Nmat = 32", str(cm.exception))

    def test_chi0q_init_without_nmat(self):
        # a real run from chi0q_init with Nmat unset (default 1024): the solver
        # writes the source's nmat 64 and freq_index, and the reader follows it
        toml = edit_toml(copy_fixture("rpa_1orb_from_init"),
                         lambda c: c["mode"]["param"].pop("Nmat"))
        (toml.parent / "output" / "chiq.npz").unlink()
        run_input(toml)
        self.assertIsNone(open_run(toml).config["mode"]["param"].get("Nmat"))
        self.assertEqual(_io.scalar_members(open_run(toml).path("chiq"))["nmat"], 64)
        for key in ("chi0q", "chiq"):
            with self.subTest(key):
                freq, notes = axis_of(toml, key, key, "boson")
                self.assertEqual(freq.nmat, 64)
                np.testing.assert_array_equal(freq.index, np.arange(64))
                self.assertEqual(freq.static_position, 32)
                self.assertIsNone(freq.values)
                self.assertEqual(notes, [])

    def test_chi0q_init_source_without_nmat(self):
        # a chi0q_init source that records no nmat: RPA writes freq_index =
        # arange(nfreq) without nmat. The axis is read only when nfreq is the
        # configured Nmat; with Nmat unset (1024) it was read on a 1024-point
        # grid (no static frequency, matsubara -512..-449)
        for drop in (("nmat",), ("nmat", "freq_index")):
            with self.subTest(drop=drop):
                toml = copy_fixture("rpa_1orb_from_init")
                rewrite_npz(toml.parent / "chi0q_source.npz", drop=drop)
                (toml.parent / "output" / "chiq.npz").unlink()
                run_input(toml)
                path = open_run(toml).path("chiq")
                self.assertNotIn("nmat", _io.member_shapes(path))
                np.testing.assert_array_equal(np.load(path)["freq_index"],
                                              np.arange(64))
                for key in ("chi0q", "chiq"):
                    freq, _ = axis_of(toml, key, key, "boson")
                    self.assertEqual(freq.nmat, 64)
                    self.assertEqual(freq.static_position, 32)
                edit_toml(toml, lambda c: c["mode"]["param"].pop("Nmat"))
                for key in ("chi0q", "chiq"):
                    for legacy in (False, True):
                        with self.assertRaises(UnsupportedLayoutError) as cm:
                            axis_of(toml, key, key, "boson", legacy=legacy)
                        self.assertIn("records no nmat", str(cm.exception))
                        self.assertIn("Nmat = 1024", str(cm.exception))
        # a stored index that is not arange(nfreq) is refused even when the
        # counts agree
        self.assert_refused(*self.synthetic([30, 31, 32]), T=None,
                            source="external_unverified", config_nmat=3 * 2)

    def test_short_freq_index_full_payload(self):
        # FLEX before it recorded the full grid: every frequency stored, the
        # index only the matsubara_frequency subset (hwave_sc reads it so)
        toml = copy_fixture("flex_2orb_reduced")
        path = open_run(toml).path("green")
        rewrite_npz(path, freq_index=np.arange(30, 35))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            axis_of(toml, "green", "green", "fermion")
        self.assertIn("legacy=True", str(cm.exception))
        freq, notes = axis_of(toml, "green", "green", "fermion", legacy=True)
        np.testing.assert_array_equal(freq.index, np.arange(64))
        self.assertEqual([n["marker"] for n in notes], ["freq_index"])
        self.assertEqual(notes[0]["assumed"], "arange(64)")
        # an index past the grid, or a payload that is not the full grid,
        # stays refused
        for index, nfreq in (([30, 64], 64), ([0, 1], 8)):
            with self.subTest(index=index, nfreq=nfreq):
                self.assert_refused(*self.synthetic(index, nfreq=nfreq), legacy=True)

    def test_descending_window(self):
        # matsubara_frequency = [max, min, -step] is accepted by RPA, which
        # writes the frequencies in that order, down to and including min
        toml = set_param(copy_fixture("rpa_1orb_window"), matsubara_frequency=[34, 30, -1])
        run_input(toml)
        freq, _ = axis_of(toml, "chiq", "chiq", "boson")
        np.testing.assert_array_equal(freq.index, [34, 33, 32, 31, 30])
        self.assertEqual(freq.static_position, 2)
        np.testing.assert_array_equal(freq.matsubara, [2, 1, 0, -1, -2])
        self.assertAlmostEqual(freq.values[0] / (4 * math.pi * 0.6), 1.0, delta=1e-15)
        with np.load(open_run(toml).path("chiq")) as a, \
                np.load(open_run(fixture("rpa_1orb_reduced")).path("chiq")) as b:
            np.testing.assert_allclose(a["chiq"], b["chiq"][[34, 33, 32, 31, 30]], atol=1e-12)


class TestQGrid(_Tmp):

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("rpa_1orb_reduced")

    def test_qgrid(self):
        q = grid_of(self.toml, "chiq", "chiq")
        self.assertEqual(q.shape, (8, 8, 1))
        np.testing.assert_array_equal(q.index[36], (-4, -4, 0))
        np.testing.assert_array_equal(q.fractional[36], (-0.5, -0.5, 0.0))
        self.assertTrue(np.all(q.fractional >= -0.5) and np.all(q.fractional < 0.5))
        self.assertEqual(q.position((0.5, 0.5, 0)), 36)
        self.assertEqual(q.position((-0.5, 0.5, 0)), 36)
        self.assertEqual(q.position((0.0, 0.0, 0.0)), 0)
        self.assertEqual(q.position((1.125, 0.0, 1.0)), 8)
        for bad in ((0.1, 0, 0), (0.5, 0.5), (math.nan, 0, 0)):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    q.position(bad)
        assert_deep_frozen(q)

    def test_qgrid_malformed(self):
        run = open_run(self.toml)
        path = run.path("chiq")
        with np.load(path, allow_pickle=False) as data:
            base = {k: data[k] for k in ("wavevector_index", "wavevector_unit")}

        def refused(label, payload_q_len=64, **changes):
            with self.subTest(label):
                data = {k: v for k, v in dict(base, **changes).items() if v is not None}
                with self.assertRaises(UnsupportedLayoutError) as cm:
                    q_grid(data, cell_shape=(8, 8, 1), sub_shape=(1, 1, 1), path=path,
                           payload_q_len=payload_q_len)
                self.assertIn("chiq.npz", str(cm.exception))

        index = base["wavevector_index"]
        dup = index.copy()
        dup[1] = dup[0]
        refused("duplicated row", wavevector_index=dup)
        refused("missing row", payload_q_len=63, wavevector_index=index[:-1])
        refused("float index", wavevector_index=index.astype(float))
        refused("(3, 2) unit", wavevector_unit=base["wavevector_unit"][:, :2])
        refused("payload length", payload_q_len=63)
        refused("absent member", wavevector_index=None)
        swapped = index.copy()
        swapped[[1, 2]] = swapped[[2, 1]]
        q = q_grid(dict(base, wavevector_index=swapped), cell_shape=(8, 8, 1),
                   sub_shape=(1, 1, 1), path=path, payload_q_len=64)
        # rows are x slowest: row 1 held (0, 1, 0), now (0, 2, 0)
        self.assertEqual(q.position((0, 2 / 8, 0)), 1)
        self.assertEqual(q.position((0, 1 / 8, 0)), 2)

    def test_config_lattice(self):
        run = open_run(self.toml)
        self.assertEqual(config_lattice(run), ((8, 8, 1), (1, 1, 1)))
        toml = edit_toml(copy_fixture("rpa_1orb_reduced"),
                         lambda c: c["mode"]["param"].pop("SubShape"))
        # RPA's SubShape defaults to CellShape (rpa.py Lattice)
        self.assertEqual(config_lattice(open_run(toml)), ((8, 8, 1), (8, 8, 1)))
        toml = set_param(copy_fixture("rpa_1orb_reduced"), SubShape=[3, 1, 1])
        with self.assertRaises(UnsupportedLayoutError):
            config_lattice(open_run(toml))


class TestChiMarkers(_Tmp):

    @classmethod
    def setUpClass(cls):
        for name in ("rpa_1orb_reduced", "rpa_1orb_window", "rpa_legacy",
                     "flex_2orb_reduced", "flex_2orb_general", "so_rpa", "so_flex"):
            fixture(name)

    def markers(self, toml, key, kind, legacy=False):
        run = open_run(toml)
        return check_chi_markers(run.path(key), kind, run, legacy=legacy)

    def test_current_files_have_no_notes(self):
        for name, key, kind in (
                ("rpa_1orb_reduced", "chi0q", "rpa_chi0q"),
                ("rpa_1orb_reduced", "chiq", "rpa_chiq"),
                ("flex_2orb_reduced", "chi0q", "flex_chi0q"),
                ("flex_2orb_reduced", "green", "flex_green"),
                ("flex_2orb_reduced", "sigma", "flex_sigma"),
                ("so_rpa", "chi0q", "rpa_chi0q"), ("so_rpa", "chiq", "rpa_chiq"),
                ("so_flex", "chiq", "flex_chiq"), ("so_flex", "green", "flex_green")):
            with self.subTest(name=name, key=key):
                self.assertEqual(self.markers(fixture(name), key, kind), [])

    def test_payload_read_once(self):
        run = open_run(fixture("rpa_1orb_reduced"))
        path = run.path("chiq")
        with np.load(path) as data:
            chiq = data["chiq"]
        with mock.patch.object(_io, "npz_member", side_effect=AssertionError("reloaded")):
            self.assertEqual(check_chi_markers(path, "rpa_chiq", run, legacy=False,
                                               payloads={"chiq": chiq}), [])
        self.assertIs(axes.MOMENTUM_CONVENTION, rpa.MOMENTUM_CONVENTION)
        self.assertIs(_io.MOMENTUM_CONVENTION, rpa.MOMENTUM_CONVENTION)

    def test_flex_channel_no_index_convention(self):
        for name in ("flex_2orb_reduced", "flex_2orb_general"):
            for key in ("chiq_s", "chiq_c"):
                with self.subTest(name=name, key=key):
                    path = open_run(fixture(name)).path(key)
                    self.assertNotIn("index_convention", _io.scalar_members(path))
                    self.assertEqual(self.markers(fixture(name), key, "flex_channel"), [])

    def assert_row(self, name, key, kind, marker, assumed, drop=None):
        """The copy of ``name`` without ``drop`` (default: ``marker``) is
        refused without legacy, with a message that mentions legacy=True, and
        read with the note with it."""
        toml = copy_fixture(name)
        rewrite_npz(open_run(toml).path(key), drop=drop or (marker,))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            self.markers(toml, key, kind)
        self.assertIn("legacy=True", str(cm.exception))
        self.assertIn(marker, str(cm.exception))
        notes = self.markers(toml, key, kind, legacy=True)
        found = [n for n in notes if n["marker"] == marker]
        self.assertEqual(len(found), 1, notes)
        self.assertEqual(found[0]["assumed"], assumed)
        self.assertTrue(found[0]["text"])

    def assert_never(self, name, key, kind, drop, legacy_values=(False, True)):
        toml = copy_fixture(name)
        rewrite_npz(open_run(toml).path(key), drop=drop)
        for legacy in legacy_values:
            with self.assertRaises(UnsupportedLayoutError) as cm:
                self.markers(toml, key, kind, legacy=legacy)
            self.assertNotIn("legacy=True", str(cm.exception))
        return cm.exception

    def test_marker_rows(self):
        with self.subTest("momentum_convention"):
            self.assert_row("rpa_1orb_reduced", "chiq", "rpa_chiq",
                            "momentum_convention", "e_plus_ikR")
        with self.subTest("index_convention"):
            self.assert_row("rpa_1orb_reduced", "chi0q", "rpa_chi0q",
                            "index_convention", "spin_block")
        with self.subTest("index_convention, spin-orbital"):
            self.assert_never("so_rpa", "chi0q", "rpa_chi0q", ("index_convention",))
        with self.subTest("calc_scheme"):
            self.assert_row("rpa_1orb_reduced", "chiq", "rpa_chiq", "calc_scheme",
                            "reduced")
            self.assert_row("flex_2orb_general", "chiq_s", "flex_channel",
                            "calc_scheme", "general")
        with self.subTest("chi_convention, rank 4"):
            self.assert_row("flex_2orb_reduced", "chiq_s", "flex_channel",
                            "chi_convention", "kuroki")
        with self.subTest("chi_convention, rank 6"):
            self.assert_never("flex_2orb_general", "chiq_s", "flex_channel",
                              ("chi_convention",))
            self.assert_never("flex_2orb_general", "chiq_s", "flex_channel",
                              ("chi_orbital_layout",))
        with self.subTest("freq_index"):
            toml = copy_fixture("rpa_1orb_reduced")
            rewrite_npz(open_run(toml).path("chiq"), drop=("freq_index",))
            with self.assertRaises(UnsupportedLayoutError) as cm:
                axis_of(toml, "chiq", "chiq", "boson")
            self.assertIn("legacy=True", str(cm.exception))
            freq, notes = axis_of(toml, "chiq", "chiq", "boson", legacy=True)
            np.testing.assert_array_equal(freq.index, np.arange(64))
            self.assertEqual([n["marker"] for n in notes], ["freq_index"])
            self.assertEqual(notes[0]["assumed"], "arange(64)")
        with self.subTest("freq_index, a partial grid"):
            toml = copy_fixture("rpa_1orb_window")
            rewrite_npz(open_run(toml).path("chiq"), drop=("freq_index",))
            for legacy in (False, True):
                with self.assertRaises(UnsupportedLayoutError) as cm:
                    axis_of(toml, "chiq", "chiq", "boson", legacy=legacy)
                self.assertNotIn("legacy=True", str(cm.exception))

    def test_marker_values_refused(self):
        for member, value in (("momentum_convention", "e_minus_ikR"),
                              ("index_convention", "interleaved"),
                              ("calc_scheme", "squashed"),
                              ("momentum_convention", np.array(["e_plus_ikR"] * 2))):
            with self.subTest(member=member):
                toml = copy_fixture("rpa_1orb_reduced")
                rewrite_npz(open_run(toml).path("chiq"), **{member: value})
                for legacy in (False, True):
                    with self.assertRaises(UnsupportedLayoutError):
                        self.markers(toml, "chiq", "rpa_chiq", legacy=legacy)
        toml = copy_fixture("flex_2orb_reduced")
        rewrite_npz(open_run(toml).path("chiq_s"), chi_convention="myo")
        with self.assertRaises(UnsupportedLayoutError):
            self.markers(toml, "chiq_s", "flex_channel", legacy=True)
        with self.assertRaises(ValueError):
            self.markers(fixture("rpa_1orb_reduced"), "chiq", "uhfk_green")

    def test_non_finite_payload_refused(self):
        toml = copy_fixture("rpa_1orb_reduced")
        path = open_run(toml).path("chiq")
        with np.load(path) as data:
            chiq = data["chiq"].copy()
        chiq[3, 5, 0, 0] = np.nan
        rewrite_npz(path, chiq=chiq)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            self.markers(toml, "chiq", "rpa_chiq")
        self.assertEqual(cm.exception.meta["check"], "momentum_convention")

    def test_legacy_q_even(self):
        toml = fixture("rpa_legacy")
        with self.assertRaises(UnsupportedLayoutError):
            self.markers(toml, "chi0q", "rpa_chi0q")
        notes = self.markers(toml, "chi0q", "rpa_chi0q", legacy=True)
        self.assertEqual(sorted(n["marker"] for n in notes),
                         ["calc_scheme", "index_convention", "momentum_convention"])
        freq, fnotes = axis_of(toml, "chi0q", "chi0q", "boson", legacy=True)
        self.assertEqual(freq.nmat, 128)
        self.assertEqual([n["marker"] for n in fnotes], ["freq_index"])
        # q-odd at one q: (1, 0, 0) and its partner (-1, 0, 0) differ
        toml = copy_fixture("rpa_legacy")
        path = open_run(toml).path("chi0q")
        with np.load(path) as data:
            chi0q = data["chi0q"].copy()
        chi0q[:, 4] += 0.25
        rewrite_npz(path, chi0q=chi0q)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            self.markers(toml, "chi0q", "rpa_chi0q", legacy=True)
        self.assertNotIn("legacy=True", str(cm.exception))
        self.assertIn("cannot be verified", str(cm.exception))
        self.assertEqual(cm.exception.meta["check"], "momentum_convention")


class TestProvenance(_Tmp):

    @classmethod
    def setUpClass(cls):
        for name in ("so_rpa", "so_flex", "flex_so_bond", "rpa_1orb_reduced"):
            fixture(name)

    def prov(self, toml, key, kind, sidecar=False):
        path = open_run(toml).path(key)
        with _io.open_npz(path) as data:
            return read_provenance(data, path, kind=kind,
                                   sidecar_dir=path.parent if sidecar else None)

    def test_provenance_ok(self):
        p = self.prov(fixture("so_rpa"), "chi0q", "chi0q")
        self.assertIsInstance(p, Provenance)
        self.assertEqual((p.stage, p.version, p.kind), ("rpa_so", 2, "chi0q"))
        self.assertEqual(p.family, "RPA")
        self.assertEqual(p.state["beta"], 2.0)
        self.assertEqual(p.state["nmat"], 16)
        self.assertNotIn("iteration", p.state)
        assert_deep_frozen(p)
        self.assertEqual(self.prov(fixture("so_flex"), "green", "green").stage,
                         "flex_so_onsite")
        self.assertEqual(self.prov(fixture("so_flex"), "sigma", "sigma").stage,
                         "flex_so_onsite")
        # the FLEX green archive also carries state_iteration, not a state member
        self.assertNotIn("iteration", self.prov(fixture("so_flex"), "green", "green").state)
        self.assertEqual(self.prov(fixture("so_rpa"), "eliashberg:gap_npz", "gap").stage,
                         "sc_so_static")
        self.assertEqual(self.prov(fixture("flex_so_bond"), "longitudinal_bond", "bond",
                                   sidecar=True).stage, "flex_so_bond")
        self.assertIsNone(self.prov(fixture("rpa_1orb_reduced"), "chi0q", "chi0q"))

    def test_provenance_version_refused(self):
        toml = copy_fixture("so_rpa")
        rewrite_npz(open_run(toml).path("chi0q"), fingerprint_version=np.int64(1))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            self.prov(toml, "chi0q", "chi0q")
        self.assertIn("rerun the producing step", str(cm.exception))
        self.assertEqual(cm.exception.meta["check"], "fingerprint_version")

    def test_sidecar_refused(self):
        # a sidecar block without its sidecar directory
        toml = copy_fixture("flex_so_bond")
        path = open_run(toml).path("longitudinal_bond")
        with np.load(path, allow_pickle=False) as data:
            slot = "chi_w@0"
            shape = data[slot].shape
        rewrite_npz(path, drop=(slot,), **{slot + "_file": "missing.npy",
                                           slot + "_nbytes": np.int64(16)})
        self.assertTrue(shape)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            self.prov(toml, "longitudinal_bond", "bond", sidecar=True)
        self.assertIn("sidecar file must sit next to the archive", str(cm.exception))
        self.assertEqual(cm.exception.meta["check"], "sidecar")
        # a malformed sidecar member whose file exists: regenerate, not "move"
        np.save(path.parent / "present.npy", np.zeros(2))
        rewrite_npz(path, **{slot + "_file": "present.npy",
                             slot + "_nbytes": np.float64(16.0)})
        with self.assertRaises(UnsupportedLayoutError) as cm:
            self.prov(toml, "longitudinal_bond", "bond", sidecar=True)
        self.assertIn("sidecar", str(cm.exception))
        self.assertNotIn("must sit next to", str(cm.exception))
        self.assertNotEqual(cm.exception.meta["check"], "sidecar")

    def test_unversioned_refused(self):
        toml = copy_fixture("so_rpa")
        rewrite_npz(open_run(toml).path("chi0q"), drop=("fingerprint_version",))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            self.prov(toml, "chi0q", "chi0q")
        self.assertIn("rerun the producing step", str(cm.exception))
        self.assertEqual(cm.exception.meta["check"], "fingerprint_version")

    def test_state_read_only(self):
        p = self.prov(fixture("so_rpa"), "chi0q", "chi0q")
        with self.assertRaises(TypeError):
            p.state["beta"] = 1 / 0.6
        with self.assertRaises(UnsupportedLayoutError):
            check_same_run(p, T=0.6)

    def test_provenance_band_mismatch(self):
        a = self.prov(fixture("so_rpa"), "chi0q", "chi0q")
        toml = copy_fixture("so_rpa")
        rewrite_npz(open_run(toml).path("chiq"), fp_band=np.str_("0" * 64))
        b = self.prov(toml, "chiq", "chiq")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            check_same_run([a, b], T=0.5)
        self.assertIn(str(a.source), str(cm.exception))
        self.assertIn(str(b.source), str(cm.exception))
        self.assertEqual(cm.exception.meta["check"], "band")

    def test_provenance_temperature_mismatch(self):
        p = self.prov(fixture("so_rpa"), "chi0q", "chi0q")
        check_same_run(p, T=0.5)
        check_same_run([p], T=0.5)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            check_same_run([p], T=0.6)
        self.assertIn(str(p.source), str(cm.exception))
        for T in (0.0, -0.5, float("nan"), float("inf"), None):
            with self.subTest(T=T):
                with self.assertRaises(UnsupportedLayoutError):
                    check_same_run([], T=T)

    def test_provenance_interaction_mismatch(self):
        # every spin-orbital archive carries fp_interaction (a required member
        # of the provenance schema)
        rpa_files = [self.prov(fixture("so_rpa"), k, k) for k in ("chi0q", "chiq")]
        flex_files = [self.prov(fixture("so_flex"), k, k)
                      for k in ("chi0q", "chiq", "green", "sigma")]
        for p in rpa_files + flex_files:
            self.assertEqual(len(p.fp_interaction), 64)
        check_same_run(rpa_files, T=0.5)
        check_same_run(flex_files, T=0.5)
        gap = self.prov(fixture("so_rpa"), "eliashberg:gap_npz", "gap")
        check_same_run(rpa_files + [gap, None], T=0.5)
        toml = copy_fixture("so_rpa")
        rewrite_npz(open_run(toml).path("chiq"), fp_interaction=np.str_("a" * 64))
        changed = self.prov(toml, "chiq", "chiq")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            check_same_run([rpa_files[0], changed], T=0.5)
        self.assertIn(str(changed.source), str(cm.exception))
        self.assertEqual(cm.exception.meta["check"], "interaction")
        # another producer family is not compared for fp_interaction
        flex_changed = dataclass_replace(flex_files[0], fp_interaction="b" * 64,
                                         fp_band=rpa_files[0].fp_band)
        check_same_run([rpa_files[0], flex_changed], T=0.5)

    def test_solver_errors_translated(self):
        cases = (
            (fingerprint, "validate_structure",
             fingerprint.SOArchiveError("structure refused", check="state"), "state",
             lambda: self.prov(fixture("so_rpa"), "chi0q", "chi0q")),
            (fingerprint, "check_green_digest",
             fingerprint.SOArchiveError("digest refused", check="green"), "green",
             lambda: self.prov(fixture("so_flex"), "green", "green")),
            (rpa, "validate_momentum_convention", ValueError("momentum refused"),
             "momentum_convention",
             lambda: check_chi_markers(open_run(fixture("so_rpa")).path("chiq"),
                                       "rpa_chiq", open_run(fixture("so_rpa")),
                                       legacy=False)),
        )
        for module, name, exc, check, call in cases:
            with self.subTest(name):
                with mock.patch.object(module, name, side_effect=exc):
                    with self.assertRaises(UnsupportedLayoutError) as cm:
                        call()
                self.assertIsInstance(cm.exception, results.ResultsError)
                self.assertIn(str(exc), str(cm.exception))
                self.assertEqual(cm.exception.meta["check"], check)
                self.assertIsNotNone(cm.exception.path)

    def test_green_digest_checked(self):
        toml = copy_fixture("so_flex")
        path = open_run(toml).path("green")
        with np.load(path) as data:
            green = data["green"].copy()
        green[0, 0, 0, 0, 0] += 1e-3
        rewrite_npz(path, green=green)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            self.prov(toml, "green", "green")
        self.assertEqual(cm.exception.meta["check"], "green")


def dataclass_replace(obj, **changes):
    import dataclasses
    return dataclasses.replace(obj, **changes)


class TestExports(unittest.TestCase):

    def test_exports(self):
        for name in ("FrequencyAxis", "QGrid", "Provenance", "read_provenance",
                     "check_same_run"):
            self.assertIn(name, results.__all__)
            self.assertTrue(hasattr(results, name))
        for name in ("frequency_axis", "q_grid", "check_chi_markers"):
            self.assertNotIn(name, results.__all__)
        self.assertIs(results.FrequencyAxis, FrequencyAxis)
        self.assertIs(results.QGrid, QGrid)


if __name__ == "__main__":
    unittest.main()
