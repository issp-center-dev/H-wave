"""Tests of the export of a scan table (``hwave.results._scan_export``):
the columns as arrays with missing-value masks or as metadata values, the
array names and the units of the columns."""
import dataclasses
import math
import unittest
from datetime import date, datetime, time, timedelta, timezone
from fractions import Fraction
from types import SimpleNamespace

import numpy as np

from hwave.results import OBSERVABLES, ScanTable, scan
from hwave.results import _export
from hwave.results import _export_registry as reg
from hwave.results import _netcdf
from hwave.results import _scan_export as se
from tests.results_fixtures import fixture


def _table(columns, meta=None):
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
    return ScanTable(names=names, columns=arrays, types=types, problems=(),
                     undefined={}, meta=meta or {})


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
        # the NetCDF plan of the entry accepts every name and finds no clash
        plan = _netcdf.NetcdfWriter._plan(SimpleNamespace(_names=set()), "scan", rows)
        self.assertEqual(len(plan), len(rows))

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


if __name__ == "__main__":
    unittest.main()
