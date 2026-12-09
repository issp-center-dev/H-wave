"""Tests of the export of a scan table (``hwave.results._scan_export``):
the columns as arrays with missing-value masks or as metadata values, the
array names, the units of the columns, and :func:`hwave.results.export_scan`
itself (metadata, arrays, paths, limits, validation and cleanup)."""
import dataclasses
import errno
import hashlib
import importlib.metadata
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import textwrap
import unittest
import warnings
from datetime import date, datetime, time, timedelta, timezone
from fractions import Fraction
from pathlib import Path, PurePosixPath
from unittest import mock

import numpy as np

import hwave.results as hr
from hwave.results import OBSERVABLES, Problem, ScanTable, scan
from hwave.results import _export
from hwave.results import _export_registry as reg
from hwave.results import _netcdf
from hwave.results import _scan_export as se
from tests.results_extras import need
from tests.results_fixtures import REPO, fixture


def _table(columns, meta=None, problems=(), undefined=None):
    """A :class:`ScanTable` from ``[(name, type, values), ...]``."""
    names = tuple(c[0] for c in columns)
    arrays, types = {}, {}
    for name, type_, values in columns:
        types[name] = type_
        if type_ == "float":
            arrays[name] = np.array([np.nan if v is None else v for v in values],
                                    dtype=np.float64).reshape(len(values))
        else:
            array = np.empty(len(values), dtype=object)
            for i, value in enumerate(values):
                array[i] = value
            arrays[name] = array
    return ScanTable(names=names, columns=arrays, types=types, problems=tuple(problems),
                     undefined=undefined or {}, meta=meta or {})


def _by_name(table, units=None):
    return {c.name: c for c in se._columns(table, se.scan_units(table, units))}


def _json(value):
    return _export._Json(_export._PathMap(None)).convert(value, "")


class TestColumns(unittest.TestCase):
    """Columns to arrays and metadata values."""

    def test_column_arrays(self):
        t = _table([("f", "float", [1.5, None, -2.0]),
                    ("i", "int", [3, None, 5]),
                    ("b", "bool", [True, None, False]),
                    ("q", "q", [(0.5, 0, 0), None, (0.0, -0.25, 0.5)])])
        cols = _by_name(t)
        f = cols["f"]
        self.assertEqual(f.storage, "array")
        self.assertIsNone(f.values)
        self.assertEqual(len(f.rows), 1)
        name, array, spec, component, original = f.rows[0]
        self.assertEqual(name, "scan__f")
        self.assertEqual(array.dtype, np.float64)
        self.assertTrue(np.array_equal(array, t.columns["f"], equal_nan=True))
        self.assertEqual((spec.field, spec.dims, spec.role), ("f", ("row",), "data"))
        self.assertEqual(spec.description, "column f (float)")
        self.assertIsNone(component)
        self.assertIsNone(original)

        i = cols["i"]
        self.assertEqual([r[0] for r in i.rows], ["scan__i", "scan__i__missing"])
        self.assertEqual(i.rows[0][1].dtype, np.int64)
        self.assertEqual(i.rows[0][1].tolist(), [3, 0, 5])
        self.assertEqual(i.rows[1][1].dtype, np.bool_)
        self.assertEqual(i.rows[1][1].tolist(), [False, True, False])
        mask_spec = i.rows[1][2]
        self.assertEqual((mask_spec.field, mask_spec.dims, mask_spec.units,
                          mask_spec.role), ("i__missing", ("row",), "dimensionless",
                                            reg.ROLE_MASK))
        self.assertEqual(i.rows[0][2].description, "column i (int)")

        b = cols["b"]
        self.assertEqual(b.rows[0][1].dtype, np.bool_)
        self.assertEqual(b.rows[0][1].tolist(), [True, False, False])
        self.assertEqual(b.rows[1][1].tolist(), [False, True, False])
        self.assertIsNone(b.rows[0][2].units)

        q = cols["q"]
        self.assertEqual(len(q.rows), 1)
        qa = q.rows[0][1]
        self.assertEqual((qa.dtype, qa.shape), (np.float64, (3, 3)))
        self.assertEqual(q.rows[0][2].dims, ("row", "basis"))
        self.assertEqual(qa[0].tolist(), [0.5, 0.0, 0.0])
        self.assertTrue(np.isnan(qa[1]).all())
        self.assertEqual(qa[2].tolist(), [0.0, -0.25, 0.5])

    def test_missing_cells(self):
        values = {"int": [None, 1, None, -4], "bool": [None, True, False, None]}
        t = _table([("f", "float", [math.nan, 1.0, None, math.inf]),
                    ("q", "q", [None, (0, 0, 0), None, (1, 2, 3)])]
                   + [(k, k, v) for k, v in values.items()])
        cols = _by_name(t)
        for name, cells in values.items():
            mask = cols[name].rows[1][1]
            self.assertEqual(mask.tolist(), [v is None for v in cells])
            self.assertEqual(cols[name].rows[1][0], "scan__{}__missing".format(name))
        for name in ("f", "q"):
            self.assertEqual(len(cols[name].rows), 1)
            self.assertNotEqual(cols[name].rows[0][2].role, reg.ROLE_MASK)
        f = cols["f"].rows[0][1]
        self.assertTrue(np.isnan(f[0]) and np.isnan(f[2]))
        self.assertEqual(f[3], math.inf)
        q = cols["q"].rows[0][1]
        self.assertEqual(np.isnan(q).all(axis=1).tolist(), [True, False, True, False])

    def test_object_and_datetime(self):
        values = [Fraction(1, 3), date(2026, 1, 2), (1, (date(2026, 1, 3), "a")),
                  datetime(2026, 1, 2, 3, 4, tzinfo=timezone.utc),
                  datetime(2026, 1, 2, tzinfo=timezone(timedelta(hours=9))),
                  time(1, 2), None]
        t = _table([("o", "object", values), ("s", "str", ["x", None, "", "é", "a",
                                                            "b", "c"])])
        cols = _by_name(t)
        o = cols["o"]
        self.assertEqual((o.storage, o.rows), ("metadata", ()))
        self.assertEqual(_json(list(o.values)), [
            "1/3", {"isoformat": "2026-01-02", "type": "date"},
            [1, [{"isoformat": "2026-01-03", "type": "date"}, "a"]],
            {"isoformat": "2026-01-02T03:04:00+00:00", "type": "datetime"},
            {"isoformat": "2026-01-02T00:00:00+09:00", "type": "datetime"},
            {"isoformat": "01:02:00", "type": "time"}, None])
        s = cols["s"]
        self.assertEqual((s.storage, s.rows), ("metadata", ()))
        self.assertEqual(list(s.values), ["x", None, "", "é", "a", "b", "c"])
        # the datetime check comes before the date check
        self.assertEqual(se._cell_json(datetime(2026, 1, 2))["type"], "datetime")

    def test_big_ints_tagged(self):
        t = _table([("i", "int", [2 ** 63, None, -2 ** 70, 1])])
        i = _by_name(t)["i"]
        self.assertEqual((i.storage, i.rows), ("metadata", ()))
        self.assertEqual(_json(list(i.values)), [
            {"integer": "9223372036854775808"}, None,
            {"integer": "-1180591620717411303424"}, {"integer": "1"}])
        self.assertIsNotNone(i.note)
        self.assertIn("int64", i.note)
        # the int64 bounds stay in an array
        edge = _by_name(_table([("edge", "int", [2 ** 63 - 1, -2 ** 63])]))["edge"]
        self.assertEqual(edge.storage, "array")
        self.assertIsNone(edge.note)
        self.assertEqual(edge.rows[0][1].tolist(), [2 ** 63 - 1, -2 ** 63])
        # inside an object value only the ints outside int64 are tagged
        o = _by_name(_table([("o", "object",
                              [(2 ** 64, 2 ** 63 - 1, -2 ** 63 - 1), 1])]))["o"]
        self.assertEqual(_json(list(o.values)), [
            [{"integer": "18446744073709551616"}, 2 ** 63 - 1,
             {"integer": "-9223372036854775809"}], 1])
        self.assertIsNone(o.note)

    def test_column_names(self):
        names = ["path", "U", "u", "dim_row", "missing", "real", "é", "a b",
                 "x_dim_row"]
        t = _table([(n, "int", [1]) for n in names])
        cols = se._columns(t, se.scan_units(t))
        self.assertEqual([c.part for c in cols], [
            "path", "u", "u_2", "x_dim_row", "missing_2", "real_2", "x", "a_b",
            "x_dim_row_2"])
        for c in cols:
            self.assertEqual(c.column_original, None if c.part == c.name else c.name)
            self.assertEqual([r[0] for r in c.rows],
                             ["scan__" + c.part, "scan__{}__missing".format(c.part)])
        all_names = [r[0] for c in cols for r in c.rows]
        self.assertEqual(len(all_names), len(set(all_names)))
        # numbering continues past a taken numbered part
        t = _table([(n, "float", [1.0]) for n in ("a", "A", "a_2", "a-2", "imag")])
        self.assertEqual([c.part for c in se._columns(t, se.scan_units(t))],
                         ["a", "a_2", "a_2_2", "a_2_3", "imag_2"])

    def test_column_names_netcdf_safe(self):
        names = ["path", "U", "u", "dim_row", "dim_basis", "missing", "real", "imag",
                 "é", "a b", "x_dim_row", "__", "row", "basis", "scan", "q"]
        types = ["int", "float", "bool", "q"]
        t = _table([(n, types[k % 4], [None]) for k, n in enumerate(names)])
        cols = se._columns(t, se.scan_units(t))
        rows = [r for c in cols for r in c.rows]
        for name, _, spec, _, _ in rows:
            _netcdf._check_name(name, mask=spec.role == reg.ROLE_MASK)
            self.assertNotIn(name, ("scan__dim_row", "scan__dim_basis"))
            if spec.role != reg.ROLE_MASK:
                self.assertEqual(reg.array_name("scan", spec.field), name)
            else:
                self.assertEqual(reg.missing_name(name[:-len("__missing")]), name)
        # the NetCDF file of the export takes every name (no clash)
        need(self, "export")
        tmp = Path(tempfile.mkdtemp(prefix="hwave-export-scan-test-"))
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        dest = hr.export_scan(t, tmp / "out", fmt="netcdf")
        import h5netcdf
        with h5netcdf.File(dest / "arrays.nc", "r") as f:
            self.assertEqual(sorted(f.variables), sorted(r[0] for r in rows))
            self.assertEqual(sorted(f.dimensions), ["scan__dim_basis", "scan__dim_row"])

    def test_column_original(self):
        t = _table([("energy_total", "float", [1.0]), ("U", "float", [1.0]),
                     ("u", "float", [2.0])])
        cols = se._columns(t, se.scan_units(t))
        self.assertEqual([(c.part, c.column_original) for c in cols], [
            ("energy_total", None), ("u", "U"), ("u_2", "u")])
        self.assertEqual(se._column_part("U", set()), ("u", "U"))
        taken = {"u"}
        self.assertEqual(se._column_part("u", taken), ("u_2", "u"))
        self.assertEqual(taken, {"u", "u_2"})

    def test_column_record_fields(self):
        t = _table([("i", "int", [2 ** 63])])
        c = se._columns(t, se.scan_units(t))[0]
        self.assertEqual(tuple(f.name for f in dataclasses.fields(c)), (
            "name", "type", "part", "column_original", "storage", "rows", "values",
            "note"))
        with self.assertRaises(Exception):
            c.name = "x"

    def test_empty_tables(self):
        t = _table([("f", "float", []), ("i", "int", []), ("b", "bool", []),
                    ("q", "q", []), ("s", "str", []), ("o", "object", [])])
        cols = _by_name(t)
        self.assertEqual(cols["f"].rows[0][1].shape, (0,))
        self.assertEqual([r[1].shape for r in cols["i"].rows], [(0,), (0,)])
        self.assertEqual(cols["i"].rows[0][1].dtype, np.int64)
        self.assertEqual([r[1].shape for r in cols["b"].rows], [(0,), (0,)])
        self.assertEqual(cols["q"].rows[0][1].shape, (0, 3))
        self.assertEqual((cols["s"].values, cols["o"].values), ((), ()))
        empty = _table([])
        self.assertEqual(se._columns(empty, se.scan_units(empty)), ())
        self.assertEqual(se.scan_units(empty), {})


class TestUnits(unittest.TestCase):
    """The units of the columns: built-in by provenance, or given."""

    @classmethod
    def setUpClass(cls):
        cls.uhfk = fixture("uhfk_u8")
        cls.scanned = scan([cls.uhfk], params=["T"])

    def test_units_from_provenance(self):
        self.assertEqual(set(se._BUILTIN_UNITS), set(OBSERVABLES))
        units = se.scan_units(self.scanned)
        self.assertEqual(list(units), list(self.scanned.names))
        self.assertEqual(units["mu"], ("energy", "builtin", None))
        self.assertEqual(units["m_ordering_q"],
                         ("reciprocal_fractional", "builtin", "(-1/2, 1/2]"))
        self.assertEqual(units["charge_order_q"],
                         ("reciprocal_fractional", "builtin", "(-1/2, 1/2]"))
        self.assertEqual(units["chi_s_max_q"],
                         ("reciprocal_fractional", "builtin", "[-1/2, 1/2)"))
        self.assertEqual(units["scf_iterations"], ("dimensionless", "builtin", None))
        self.assertEqual(units["scf_status"], (None, "builtin", None))
        for name in ("path", "mode", "T"):
            self.assertEqual(units[name], (None, None, None))
        for name, (unit, range_) in se._BUILTIN_UNITS.items():
            self.assertTrue(unit is None or unit in reg.UNITS, name)
            if OBSERVABLES[name] == "q":
                self.assertEqual(unit, "reciprocal_fractional")
                self.assertIsNotNone(range_)
            else:
                self.assertIsNone(range_)
        # the built-in unit reaches the array spec
        cols = _by_name(self.scanned)
        self.assertEqual(cols["mu"].rows[0][2].units, "energy")
        self.assertEqual(cols["m_ordering_q"].rows[0][2].units, "reciprocal_fractional")
        self.assertIsNone(cols["T"].rows[0][2].units)
        # a custom column named like a built-in gets no unit
        custom = scan([self.uhfk], observables=[("mu", "float", lambda run: 1.0)])
        self.assertEqual(se.scan_units(custom)["mu"], (None, None, None))
        # a hand-made table records no built-in columns
        hand = _table([("mu", "float", [1.0])])
        self.assertEqual(se.scan_units(hand)["mu"], (None, None, None))
        self.assertEqual(se._check_builtin_columns(hand), ())
        self.assertEqual(se._check_builtin_columns(self.scanned),
                         tuple(self.scanned.meta["builtin_columns"]))

    def test_builtin_columns_malformed(self):
        cases = [
            ("nope",),                          # not a column
            ("T",),                             # a column, not a built-in
            ("mu", "mu"),                       # repeated
            (1,),                               # not a str
            "mu",                               # not a tuple
            frozenset({"mu"}),                  # not a tuple
            None,
        ]
        for value in cases:
            t = _table([("T", "float", [1.0]), ("mu", "float", [1.0])],
                       meta={"builtin_columns": value})
            with self.subTest(value=value):
                with self.assertRaisesRegex(ValueError,
                                            r"table\.meta\['builtin_columns'\]"):
                    se.scan_units(t)
        # a built-in name with another type than the built-in's
        t = _table([("mu", "str", ["a"])], meta={"builtin_columns": ("mu",)})
        with self.assertRaisesRegex(ValueError, r"table\.meta\['builtin_columns'\]"):
            se._check_builtin_columns(t)
        with self.assertRaises(TypeError):
            se.scan_units([1, 2])

    def test_units_override(self):
        units = se.scan_units(self.scanned, {"T": "energy", "mu": None})
        self.assertEqual(units["T"], ("energy", "argument", None))
        self.assertEqual(units["mu"], (None, "argument", None))
        self.assertEqual(units["ncond"], ("electrons", "builtin", None))
        units = se.scan_units(self.scanned, {"m_ordering_q": "inverse_length",
                                             "chi_s_max_q": "reciprocal_fractional"})
        self.assertEqual(units["m_ordering_q"], ("inverse_length", "argument", None))
        self.assertEqual(units["chi_s_max_q"],
                         ("reciprocal_fractional", "argument", "[-1/2, 1/2)"))
        self.assertEqual(se.scan_units(self.scanned, {}), se.scan_units(self.scanned))
        self.assertEqual(_by_name(self.scanned, {"T": "energy"})["T"].rows[0][2].units,
                         "energy")
        # an int column takes any unit
        self.assertEqual(se.scan_units(self.scanned, {"scf_iterations": "index"})[
            "scf_iterations"], ("index", "argument", None))
        errors = [
            ({"nope": "energy"}, ValueError, "nope"),
            ({"T": "eV"}, ValueError, "inverse_length"),
            ({"mode": "energy"}, ValueError, r"'mode'.*str"),
            ({"scf_converged": "dimensionless"}, ValueError, r"'scf_converged'.*bool"),
            ({"chi_s_max_q": "energy"}, ValueError, r"'chi_s_max_q'.*q"),
            ({"T": 1}, ValueError, "inverse_length"),
            (["T"], TypeError, "mapping"),
            ("T", TypeError, "mapping"),
        ]
        for value, exc, text in errors:
            with self.subTest(units=value):
                with self.assertRaisesRegex(exc, text):
                    se.scan_units(self.scanned, value)
                with self.assertRaisesRegex(exc, text):
                    se._check_units(self.scanned, value)



SCAN_KEYS = ["format", "format_version", "content", "reader_version", "hwave_version",
             "created", "deterministic", "options", "paths", "files", "conventions",
             "scan", "arrays", "truncation_notes", "environment"]
SCAN_BLOCK_KEYS = ["rows", "row_path_column", "row_paths", "builtin_columns", "columns",
                   "problems", "meta"]
COLUMN_KEYS = ["name", "type", "part", "column_original", "storage", "array",
               "missing_array", "units", "units_source", "q_range", "values",
               "undefined_rows", "note"]
PROBLEM_KEYS = ["row", "column", "columns", "kind", "severity", "message", "exception"]
CONVENTION_KEYS = ["units", "names", "bool_netcdf", "roles", "missing", "paths", "json"]
ROLES_TEXT = ("data; mask: True where the cell of the masked array is missing; in "
              "metadata.json a column's mask is the array named by its "
              "scan.columns[*].missing_array; mask_of (the masked array name, e.g. "
              "scan__u) is an attribute of the mask variable in arrays.nc only")


def _no_constant(name):
    raise AssertionError("metadata.json holds the constant {}".format(name))


def _load_meta(dest):
    text = (Path(dest) / "metadata.json").read_text(encoding="utf-8")
    return json.loads(text, parse_constant=_no_constant)


def _walk_json(value, pointer=""):
    """Every ``(pointer, value)`` of a JSON document."""
    yield pointer, value
    if isinstance(value, dict):
        for key, item in value.items():
            yield from _walk_json(item, _export._pointer(pointer, key))
    elif isinstance(value, list):
        for i, item in enumerate(value):
            yield from _walk_json(item, _export._pointer(pointer, i))


def _quiet_scan(targets, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return scan(targets, **kwargs)


class _ScanExportCase(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.mkdtemp(prefix="hwave-export-scan-test-")
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        self.tmp = Path(tmp)

    def export(self, table, dest=None, **kwargs):
        """``export_scan`` with no warning allowed: ``(dest, metadata)``."""
        dest = self.tmp / "out" if dest is None else dest
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            out = hr.export_scan(table, dest, **kwargs)
        self.assertEqual(caught, [])
        self.assertEqual(out, Path(dest).absolute())
        return out, _load_meta(out)

    def assert_nothing_left(self, dest):
        self.assertFalse(os.path.lexists(dest))
        left = [p.name for p in Path(dest).parent.iterdir()
                if p.name.startswith(_export.STAGE_PREFIX)]
        self.assertEqual(left, [])

    def records(self, meta):
        return {c["name"]: c for c in meta["scan"]["columns"]}


def _mixed_table(**kwargs):
    """A hand-made table with a column of every kind of storage."""
    return _table([("f", "float", [1.5, None, math.inf]),
                   ("i", "int", [3, None, -4]),
                   ("b", "bool", [True, False, None]),
                   ("q", "q", [(0.5, 0.0, 0.0), None, (0.0, -0.25, 0.5)]),
                   ("s", "str", ["x", None, "é"]),
                   ("big", "int", [2 ** 63, None, 1]),
                   ("o", "object", [Fraction(1, 3), math.nan,
                                    (date(2026, 1, 2), -math.inf)])], **kwargs)


class TestExportScan(_ScanExportCase):
    """The metadata and arrays of an export of a scan table."""

    @classmethod
    def setUpClass(cls):
        cls.tomls = [fixture(n) for n in ("uhfk_u8", "rpa_1orb_reduced",
                                          "uhfr_tutorial")]
        cls.table = _quiet_scan(cls.tomls, params=["T"])

    def test_scan_roundtrip(self):
        table = self.table
        dest, meta = self.export(table)
        self.assertEqual(list(meta), SCAN_KEYS)
        self.assertEqual((meta["format"], meta["format_version"], meta["content"],
                          meta["reader_version"]),
                         ("hwave-results-export", 1, "scan", "1"))
        self.assertIsNotNone(meta["created"])
        self.assertFalse(meta["deterministic"])
        self.assertEqual(meta["environment"]["numpy"], np.__version__)
        self.assertEqual(meta["options"], {"fmt": "npz", "units": None})
        self.assertEqual(list(meta["paths"]), ["source_root", "source_root_absolute",
                                               "files"])
        self.assertIsNone(meta["paths"]["source_root"])
        self.assertIsNone(meta["paths"]["source_root_absolute"])
        self.assertEqual(list(meta["conventions"]), CONVENTION_KEYS)
        conv = meta["conventions"]
        self.assertEqual(conv["units"], dict(reg.UNITS))
        self.assertEqual(conv["roles"], ROLES_TEXT)
        self.assertEqual(conv["bool_netcdf"], _export._BOOL_NETCDF_TEXT)
        # one value outside int64 tags every value of its column
        self.assertIn("every present value of that column", conv["missing"])
        self.assertIn("NaN", conv["missing"])
        self.assertIn("{\"isoformat\", \"type\"}", conv["json"])
        self.assertIn("scan.meta follows the general rule", conv["json"])
        self.assertIn("scan__dim_row", conv["names"])
        # an array is found through its column record, not by building its name
        self.assertIn("match the record of scan.columns by its name and read its "
                      "array and missing_array fields", conv["names"])
        self.assertEqual(meta["truncation_notes"], [])

        block = meta["scan"]
        self.assertEqual(list(block), SCAN_BLOCK_KEYS)
        self.assertEqual(block["rows"], 3)
        self.assertEqual(block["row_path_column"], "path")
        self.assertEqual(block["builtin_columns"], list(table.meta["builtin_columns"]))
        self.assertEqual([c["name"] for c in block["columns"]], list(table.names))
        self.assertEqual(block["meta"]["builtin_columns"],
                         list(table.meta["builtin_columns"]))
        self.assertEqual(block["meta"]["reader_version"], "1")
        self.assertIs(block["meta"]["legacy"], False)

        # problems equal, in order, with their keys in order
        self.assertEqual([list(p) for p in block["problems"]],
                         [PROBLEM_KEYS] * len(table.problems))
        self.assertEqual([list(p.values()) for p in block["problems"]],
                         [[p.row, p.column, list(p.columns), p.kind, p.severity,
                           p.message, p.exception] for p in table.problems])
        self.assertGreater(len(table.problems), 0)

        # the npz members are the arrays of the metadata, with equal values
        units = se.scan_units(table)
        with np.load(dest / "arrays.npz", allow_pickle=False) as z:
            self.assertEqual(sorted(z.files), sorted(meta["arrays"]))
            self.assertEqual(meta["files"], {"arrays.npz": {"members": len(z.files)}})
            arrays = {name: z[name] for name in z.files}
        for name, record in meta["arrays"].items():
            self.assertEqual(record["entry"], "scan")
            self.assertEqual(record["sha256"], hashlib.sha256(
                np.ascontiguousarray(arrays[name]).tobytes()).hexdigest())
        for rec in block["columns"]:
            name, type_ = rec["name"], rec["type"]
            column = table.columns[name]
            self.assertEqual(rec["units"], units[name][0], name)
            self.assertEqual(rec["units_source"], units[name][1], name)
            self.assertEqual(rec["q_range"], units[name][2], name)
            self.assertEqual(rec["undefined_rows"], list(table.undefined.get(name, ())))
            if rec["storage"] == "metadata":
                self.assertEqual(rec["values"], list(column), name)
                self.assertIsNone(rec["array"])
                continue
            array = arrays[rec["array"]]
            self.assertEqual(meta["arrays"][rec["array"]]["units"], rec["units"])
            self.assertEqual(meta["arrays"][rec["array"]]["role"], "data")
            if type_ == "float":
                self.assertTrue(np.array_equal(array, column, equal_nan=True), name)
                self.assertIsNone(rec["missing_array"])
            elif type_ == "q":
                self.assertEqual(array.shape, (3, 3))
                for i, value in enumerate(column):
                    if value is None:
                        self.assertTrue(np.isnan(array[i]).all())
                    else:
                        self.assertEqual(tuple(array[i]), value)
            else:
                mask = arrays[rec["missing_array"]]
                self.assertEqual(meta["arrays"][rec["missing_array"]]["role"], "mask")
                self.assertEqual(mask.tolist(), [v is None for v in column])
                self.assertEqual([None if m else v.item() for v, m in zip(array, mask)],
                                 list(column), name)
        self.assertEqual(self.records(meta)["T"]["units"], None)
        self.assertEqual(self.records(meta)["mu"]["units"], "energy")
        self.assertEqual(self.records(meta)["chi_s_max_q"]["q_range"], "[-1/2, 1/2)")

    def test_columns_record_keys(self):
        table = _mixed_table(undefined={"f": (1,)})
        dest, meta = self.export(table, units={"f": "energy"})
        self.assertEqual(meta["options"], {"fmt": "npz", "units": {"f": "energy"}})
        recs = meta["scan"]["columns"]
        for rec in recs:
            self.assertEqual(list(rec), COLUMN_KEYS, rec["name"])
        recs = self.records(meta)
        self.assertEqual(recs["f"], {
            "name": "f", "type": "float", "part": "f", "column_original": None,
            "storage": "array", "array": "scan__f", "missing_array": None,
            "units": "energy", "units_source": "argument", "q_range": None,
            "values": None, "undefined_rows": [1], "note": None})
        self.assertEqual(recs["i"]["missing_array"], "scan__i__missing")
        self.assertEqual(recs["b"]["missing_array"], "scan__b__missing")
        self.assertEqual((recs["q"]["array"], recs["q"]["missing_array"]),
                         ("scan__q", None))
        self.assertEqual(recs["s"], {
            "name": "s", "type": "str", "part": "s", "column_original": None,
            "storage": "metadata", "array": None, "missing_array": None,
            "units": None, "units_source": None, "q_range": None,
            "values": ["x", None, "é"], "undefined_rows": [], "note": None})
        big = recs["big"]
        self.assertEqual((big["storage"], big["array"], big["missing_array"]),
                         ("metadata", None, None))
        self.assertEqual(big["values"], [{"integer": "9223372036854775808"}, None,
                                         {"integer": "1"}])
        self.assertIn("int64", big["note"])
        # the values of an object column pass through the JSON rule
        self.assertEqual(recs["o"]["values"], [
            "1/3", {"nonfinite": "nan"},
            [{"isoformat": "2026-01-02", "type": "date"}, {"nonfinite": "-inf"}]])
        self.assertEqual(meta["scan"]["row_path_column"], None)
        self.assertEqual(meta["scan"]["row_paths"], [None, None, None])
        self.assertEqual(meta["scan"]["builtin_columns"], [])
        self.assertEqual(sorted(meta["arrays"]), sorted([
            "scan__f", "scan__i", "scan__i__missing", "scan__b", "scan__b__missing",
            "scan__q"]))
        self.assertIsNone(meta["arrays"]["scan__b"]["units"])
        self.assertEqual(meta["arrays"]["scan__i__missing"]["units"], "dimensionless")
        # every key is written, a null one included
        text = (dest / "metadata.json").read_text(encoding="utf-8")
        self.assertEqual(text.count('"column_original": null'), len(recs))

    def test_row_paths(self):
        gone = self.tmp / "gone" / "input.toml"
        table = _quiet_scan([self.tomls[0], "no/such/input.toml", str(gone)])
        self.assertEqual(table.columns["path"][1], "no/such/input.toml")
        (self.tmp / "exports").mkdir()
        dest, meta = self.export(table, self.tmp / "exports" / "out")
        block, files = meta["scan"], meta["paths"]["files"]
        self.assertEqual(block["row_path_column"], "path")
        row_paths = block["row_paths"]
        self.assertIsNone(row_paths[1])
        self.assertEqual(row_paths[0], Path(table.columns["path"][0]).as_posix())
        self.assertEqual(row_paths[2], Path(os.path.normpath(gone)).as_posix())
        for key in (row_paths[0], row_paths[2]):
            self.assertTrue(PurePosixPath(key).is_absolute())
            self.assertIn(key, files)
            self.assertIsNone(files[key]["outside_root"])
        self.assertEqual((dest / files[row_paths[0]]["export_relative"]).resolve(),
                         Path(row_paths[0]).resolve())
        self.assertEqual(os.path.realpath(dest / files[row_paths[2]]["export_relative"]),
                         os.path.realpath(gone))
        self.assertEqual(sorted(files), sorted([row_paths[0], row_paths[2]]))
        # a missing cell, and no path column (or one that is not str)
        hand = _table([("path", "str", ["/a/input.toml", None])])
        _, meta = self.export(hand, self.tmp / "hand")
        self.assertEqual(meta["scan"]["row_paths"], ["/a/input.toml", None])
        for columns in ([("T", "float", [1.0, 2.0])],
                        [("path", "int", [1, 2])]):
            name = "none{}".format(len(columns[0][0]))
            _, meta = self.export(_table(columns), self.tmp / name)
            self.assertIsNone(meta["scan"]["row_path_column"])
            self.assertEqual(meta["scan"]["row_paths"], [None, None])
            self.assertEqual(meta["paths"]["files"], {})

    def test_meta_purepath(self):
        table = _table([("T", "float", [1.0])],
                       meta={"source": Path("/x/y/input.toml"), "n": 2 ** 70})
        dest, meta = self.export(table)
        self.assertEqual(meta["scan"]["meta"]["source"], "/x/y/input.toml")
        # scan.meta follows the general rule: no integer tag there
        self.assertEqual(meta["scan"]["meta"]["n"], 2 ** 70)
        files = meta["paths"]["files"]
        self.assertEqual(list(files), ["/x/y/input.toml"])
        self.assertEqual(files["/x/y/input.toml"], {
            "export_relative": Path(os.path.relpath(
                "/x/y/input.toml", os.path.realpath(self.tmp) + "/out")).as_posix(),
            "outside_root": None})

    def test_path_roles_scan(self):
        stages = []
        real_stage = _export._stage

        def stage(dest):
            stages.append(real_stage(dest))
            return stages[-1]

        table = _quiet_scan(self.tomls + ["no/such/input.toml"], params=["T"])
        with mock.patch.object(_export, "_stage", stage):
            dest, meta = self.export(table)
        self.assertEqual(len(stages), 1)
        texts = (str(dest), str(stages[0]), os.path.realpath(stages[0]))
        files = meta["paths"]["files"]
        for key, info in files.items():
            self.assertTrue(PurePosixPath(key).is_absolute(), key)
            self.assertIsNone(info["outside_root"])
            self.assertFalse(PurePosixPath(info["export_relative"]).is_absolute())
        for key in meta["files"]:
            self.assertFalse(PurePosixPath(key).is_absolute())
        for key in meta["scan"]["row_paths"]:
            if key is not None:
                self.assertIn(key, files)
        for pointer, value in _walk_json(meta):
            if isinstance(value, str):
                for text in texts:
                    self.assertNotIn(text, value, pointer)
            if isinstance(value, str) and value in files:
                self.assertTrue(pointer.startswith(("/scan/row_paths/", "/scan/meta",
                                                    "/scan/columns/")), pointer)

    def test_deterministic_bytes(self):
        for name in ("a", "b"):
            (self.tmp / name).mkdir()
        a, meta = self.export(self.table, self.tmp / "a" / "out", deterministic=True)
        b, _ = self.export(self.table, self.tmp / "b" / "out", deterministic=True)
        for name in ("metadata.json", "arrays.npz"):
            self.assertEqual((a / name).read_bytes(), (b / name).read_bytes(), name)
        self.assertIsNone(meta["created"])
        self.assertIsNone(meta["environment"])
        self.assertTrue(meta["deterministic"])

    def test_no_list_truncation(self):
        n = 5
        names = ["c{}".format(k) for k in range(n)]
        columns = [("path", "str", ["/r/{}/input.toml".format(k) for k in range(n)]),
                   ("s", "str", ["v{}".format(k) for k in range(n)])]
        columns += [(name, "int", list(range(n))) for name in names]
        problems = [Problem(row=k, column="c0", columns=tuple(names), kind="error",
                            severity="error", message="m", exception=None)
                    for k in range(n)]
        table = _table(columns, problems=problems, undefined={"s": tuple(range(n))},
                       meta={"long": tuple(range(10)), "short": (1, 2)})
        with mock.patch.object(_export, "_MAX_LIST", 3):
            _, meta = self.export(table)
        block = meta["scan"]
        self.assertEqual(len(block["columns"]), n + 2)
        self.assertEqual(len(block["row_paths"]), n)
        self.assertEqual(self.records(meta)["s"]["values"],
                         ["v{}".format(k) for k in range(n)])
        self.assertEqual(self.records(meta)["s"]["undefined_rows"], list(range(n)))
        self.assertEqual(len(block["problems"]), n)
        self.assertEqual(block["problems"][0]["columns"], names)
        self.assertEqual(block["meta"]["long"],
                         {"truncated": {"kind": "list", "length": 10}})
        self.assertEqual(block["meta"]["short"], [1, 2])
        self.assertEqual(meta["truncation_notes"], [
            {"json_path": "/scan/meta/long", "kind": "list", "entry": None}])

    def test_size_limit_fails_cleanly(self):
        table = _table([("T", "float", [1.0, 2.0])], meta={"text": "y" * 4000})
        for name in ("a", "b", "c"):
            (self.tmp / name).mkdir()
        dest, _ = self.export(table, self.tmp / "a" / "out", deterministic=True)
        size = (dest / "metadata.json").stat().st_size
        # scan.meta is replaced when that is enough
        with mock.patch.object(_export, "_MAX_TOTAL", size - 100):
            _, meta = self.export(table, self.tmp / "b" / "out", deterministic=True)
        self.assertEqual(list(meta["scan"]["meta"]), ["truncated"])
        self.assertEqual(meta["scan"]["meta"]["truncated"]["kind"], "size")
        self.assertEqual(meta["truncation_notes"], [
            {"json_path": "/scan/meta", "kind": "size", "entry": None}])
        # otherwise the export fails and leaves nothing behind
        out = self.tmp / "c" / "out"
        with mock.patch.object(_export, "_MAX_TOTAL", 1), \
                self.assertRaisesRegex(ValueError,
                                       r"scan\.meta.*export fewer rows or columns$"):
            hr.export_scan(table, out)
        self.assert_nothing_left(out)


class TestExportScanErrors(_ScanExportCase):
    """Validation before anything is created, and cleanup on every error."""

    @classmethod
    def setUpClass(cls):
        cls.table = _quiet_scan([fixture("uhfk_u8")], params=["T"])

    def test_argument_validation(self):
        (self.tmp / "exists").mkdir()
        bad_builtin = _table([("mu", "float", [1.0])], meta={"builtin_columns": ("T",)})
        bad = [
            (TypeError, dict(table=[1]), "export_scan exports a ScanTable"),
            (TypeError, dict(table=None), "got NoneType"),
            (ValueError, dict(table=bad_builtin), "builtin_columns"),
            (ValueError, dict(fmt="hdf5"), "fmt"),
            (TypeError, dict(deterministic="no"), "deterministic"),
            (TypeError, dict(deterministic=1), "deterministic"),
            (TypeError, dict(units=["T"]), "mapping"),
            (ValueError, dict(units={"nope": "energy"}), "nope"),
            (ValueError, dict(units={"T": "eV"}), "eV"),
            (ValueError, dict(units={"mode": "energy"}), "mode"),
            (ValueError, dict(units={"m_ordering_q": "energy"}), "q column"),
            (TypeError, dict(dest=3), "dest must be a path"),
            (FileExistsError, dict(dest=self.tmp / "exists"), ""),
            (FileNotFoundError, dict(dest=self.tmp / "no" / "out"), ""),
            # the order: the table, fmt, deterministic, units, then dest
            (TypeError, dict(table=[1], fmt="hdf5"), "ScanTable"),
            (ValueError, dict(fmt="hdf5", deterministic=1), "fmt"),
            (TypeError, dict(deterministic=1, units={"nope": "x"}), "deterministic"),
            (ValueError, dict(units={"nope": "x"}, dest=self.tmp / "exists"), "nope"),
        ]

        def fail(dest):
            raise AssertionError("the staging directory was created")

        with mock.patch.object(_export, "_stage", fail):
            for error, kwargs, text in bad:
                kwargs = dict(kwargs)
                table = kwargs.pop("table", self.table)
                dest = kwargs.pop("dest", self.tmp / "out")
                with self.subTest(kwargs=kwargs, table=type(table).__name__):
                    with self.assertRaisesRegex(error, text):
                        hr.export_scan(table, dest, **kwargs)
                    self.assertFalse(os.path.lexists(self.tmp / "out"))
        self.assertEqual(sorted(os.listdir(self.tmp)), ["exists"])

    def test_write_error_cleans(self):
        dest = self.tmp / "out"
        with mock.patch.object(_export._NpzWriter, "write",
                               side_effect=OSError(errno.ENOSPC, "full")):
            with self.assertRaises(OSError) as cm:
                hr.export_scan(self.table, dest)
        self.assertEqual(cm.exception.errno, errno.ENOSPC)
        self.assert_nothing_left(dest)
        # a value the JSON rule refuses
        table = _table([("T", "float", [1.0])], meta={"bad": object()})
        with self.assertRaisesRegex(TypeError, "/scan/meta/bad"):
            hr.export_scan(table, dest)
        self.assert_nothing_left(dest)

    def test_interrupt_cleans(self):
        dest = self.tmp / "out"
        for target in ((_export._NpzWriter, "write"), (_export, "_fit")):
            with self.subTest(target=target[1]):
                with mock.patch.object(*target, side_effect=KeyboardInterrupt()):
                    with self.assertRaises(KeyboardInterrupt):
                        hr.export_scan(self.table, dest)
                self.assert_nothing_left(dest)

    def test_dest_created_during_export(self):
        dest = self.tmp / "out"
        real = _export._NpzWriter.write

        def write(writer, name, array):
            if not dest.exists():
                dest.mkdir()
                (dest / "theirs").write_text("keep")
            return real(writer, name, array)

        with mock.patch.object(_export._NpzWriter, "write", write):
            with self.assertRaises(FileExistsError) as cm:
                hr.export_scan(self.table, dest)
        self.assertIsInstance(cm.exception.__cause__, OSError)
        self.assertEqual(os.listdir(dest), ["theirs"])
        self.assertEqual([p for p in os.listdir(self.tmp)
                          if p.startswith(_export.STAGE_PREFIX)], [])


class TestExportScanNetcdf(_ScanExportCase):
    """``fmt="netcdf"``: the arrays also in ``arrays.nc``."""

    def test_netcdf_scan(self):
        need(self, "export")
        import h5netcdf
        import xarray as xr
        table = _mixed_table()
        dest, meta = self.export(table, fmt="netcdf", units={"f": "energy"})
        self.assertEqual(meta["options"]["fmt"], "netcdf")
        self.assertEqual(list(meta["files"]), ["arrays.npz", "arrays.nc"])
        self.assertIn("h5netcdf", meta["environment"])
        with h5netcdf.File(dest / "arrays.nc", "r") as f:
            self.assertEqual(f.attrs["content"], "scan")
            self.assertEqual(dict(f.dimensions.items()).keys(),
                             {"scan__dim_row", "scan__dim_basis"})
            self.assertEqual(f.variables["scan__f"].attrs["units"], "energy")
            self.assertNotIn("units", f.variables["scan__b"].attrs)
            self.assertNotIn("units", f.variables["scan__q"].attrs)
            mask = f.variables["scan__i__missing"]
            self.assertEqual(mask.dtype, np.int8)
            self.assertEqual((mask.attrs["dtype"], mask.attrs["mask_of"],
                              mask.attrs["units"]),
                             ("bool", "scan__i", "dimensionless"))
            self.assertNotIn("mask_of", f.variables["scan__i"].attrs)
            self.assertEqual(f.variables["scan__q"].dimensions,
                             ("scan__dim_row", "scan__dim_basis"))
            self.assertEqual(f.variables["scan__f"].dimensions, ("scan__dim_row",))
            self.assertEqual(sorted(f.variables), sorted(meta["arrays"]))
        for name, record in meta["arrays"].items():
            self.assertEqual(record["netcdf"], {"name": name})
            self.assertIsNone(record["netcdf_coordinate"])
        ds = xr.open_dataset(dest / "arrays.nc", engine="h5netcdf")
        self.addCleanup(ds.close)
        with np.load(dest / "arrays.npz") as z:
            for name in z.files:
                self.assertEqual(ds[name].dtype, z[name].dtype, name)
                self.assertTrue(np.array_equal(ds[name].values, z[name], equal_nan=True),
                                name)
        self.assertEqual(ds["scan__i__missing"].values.tolist(), [False, True, False])
        # no q column: no basis dimension
        dest, _ = self.export(_table([("T", "float", [1.0])]), self.tmp / "noq",
                              fmt="netcdf")
        with h5netcdf.File(dest / "arrays.nc", "r") as f:
            self.assertEqual(set(f.dimensions), {"scan__dim_row"})

    def test_netcdf_failure_cleans(self):
        need(self, "export")
        import h5netcdf
        dest = self.tmp / "out"
        with mock.patch.object(h5netcdf.File, "create_variable",
                               side_effect=OSError(errno.ENOSPC, "full")):
            with self.assertRaises(OSError) as cm:
                hr.export_scan(_mixed_table(), dest, fmt="netcdf")
        self.assertEqual(cm.exception.errno, errno.ENOSPC)
        self.assert_nothing_left(dest)

    def test_netcdf_missing_extra(self):
        real = importlib.metadata.version

        def version(name):
            if name == "h5netcdf":
                raise importlib.metadata.PackageNotFoundError(name)
            return real(name)

        def fail(dest):
            raise AssertionError("the staging directory was created")

        dest = self.tmp / "out"
        with mock.patch.object(importlib.metadata, "version", version), \
                mock.patch.object(_export, "_stage", fail):
            with self.assertRaises(ImportError) as cm:
                hr.export_scan(_mixed_table(), dest, fmt="netcdf")
        self.assertIn("export_scan(fmt='netcdf')", str(cm.exception))
        self.assertIn("hwave[export]", str(cm.exception))
        self.assert_nothing_left(dest)


class TestExportScanPublic(unittest.TestCase):

    def test_public_exports(self):
        self.assertIn("export_scan", hr.__all__)
        self.assertIs(hr.export_scan, se.export_scan)
        self.assertEqual(hr.EXPORT_CONTENTS, ("run", "scan"))

    def test_export_scan_npz_without_extras(self):
        dest = Path(tempfile.mkdtemp(prefix="hwave-export-scan-test-"))
        self.addCleanup(shutil.rmtree, dest, ignore_errors=True)
        src = (REPO / "src").resolve()
        code = textwrap.dedent("""
            import importlib.abc, sys
            SRC = {src!r}
            BLOCKED = ("xarray", "pandas", "h5netcdf", "h5py", "matplotlib")
            sys.path.insert(0, SRC)

            class Blocker(importlib.abc.MetaPathFinder):
                def find_spec(self, fullname, path=None, target=None):
                    if fullname.split(".")[0] in BLOCKED:
                        raise ImportError("blocked: " + fullname)
                    return None

            sys.meta_path.insert(0, Blocker())
            import numpy as np
            import hwave
            import hwave.results as hr
            assert hwave.__file__.startswith(SRC + "/"), hwave.__file__
            table = hr.ScanTable(
                names=("T", "n"), columns={{"T": np.array([1.0]),
                                            "n": np.array([1], dtype=object)}},
                types={{"T": "float", "n": "int"}}, problems=(), undefined={{}})
            out = hr.export_scan(table, {dest!r}, fmt="npz")
            assert (out / "metadata.json").is_file()
            print(sorted(n for n in sys.modules if n.split(".")[0] in BLOCKED))
            """).format(src=str(src), dest=str(dest / "out"))
        proc = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True,
                              text=True, timeout=60)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(proc.stdout.strip().splitlines()[-1], "[]")


if __name__ == "__main__":
    unittest.main()
