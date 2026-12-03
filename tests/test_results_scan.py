"""Tests of ``hwave.results.scan``: the table of observables across runs
(:class:`hwave.results.ScanTable`, :class:`hwave.results.Problem`) and
:func:`hwave.results.scan`."""
import datetime
import math
import unittest
from fractions import Fraction
from types import MappingProxyType

import numpy as np

from hwave.results.scan import (
    COLUMN_TYPES, PROBLEM_KINDS, Problem, ScanTable, _build_table, _check_value,
    _TypeMismatch)
from tests.results_fixtures import assert_deep_frozen


def _problem(row=None, columns=(), kind="error", severity="error", message="m",
             exception=None):
    return Problem(row=row, column=columns[0] if columns else None,
                   columns=tuple(columns), kind=kind, severity=severity,
                   message=message, exception=exception)


def _records_equal(a, b):
    """``a == b`` for two records, with NaN equal to NaN."""
    if a.keys() != b.keys():
        return False
    for key in a:
        x, y = a[key], b[key]
        if isinstance(x, float) and isinstance(y, float) and math.isnan(x):
            if not math.isnan(y):
                return False
        elif x != y:
            return False
    return True


def _small_table(problems=(), undefined=None):
    return _build_table(
        ("path", "x", "q"), {"path": "str", "x": "float", "q": "q"},
        {"path": ["a.toml", "b.toml"], "x": [1.5, None],
         "q": [(0.5, 0.5, 0.0), None]},
        problems, undefined or {}, {"legacy": False})


class TestScanTableType(unittest.TestCase):
    """The table type, built without any run."""

    def test_exports(self):
        import hwave.results as results
        for name in ("Problem", "ScanTable"):
            self.assertIn(name, results.__all__)
            self.assertIs(getattr(results, name), globals()[name])

    def test_constants(self):
        self.assertEqual(COLUMN_TYPES, ("str", "int", "float", "bool", "q", "object"))
        self.assertEqual(PROBLEM_KINDS, (
            "needs_option", "needs_input", "missing_output", "error",
            "not_converged", "instability", "legacy", "su2_broken", "no_q_in_cell",
            "multi_valued", "unavailable"))

    def test_check_value_types(self):
        for args in (("int", True), ("float", True), ("q", (1, 2)),
                     ("q", (True, 0, 0)), ("q", (float("nan"), 0, 0)),
                     ("q", (float("inf"), 0, 0)), ("q", "abc"), ("str", 1),
                     ("bool", 1), ("int", 1.0), ("float", "1")):
            with self.subTest(args=args):
                with self.assertRaises(_TypeMismatch):
                    _check_value(*args)
        value = _check_value("int", np.int64(3))
        self.assertEqual(value, 3)
        self.assertIs(type(value), int)
        value = _check_value("float", 2)
        self.assertEqual(value, 2.0)
        self.assertIs(type(value), float)
        self.assertTrue(math.isnan(_check_value("float", float("nan"))))
        self.assertEqual(_check_value("float", float("inf")), float("inf"))
        self.assertIs(_check_value("bool", np.bool_(True)), True)
        self.assertEqual(_check_value("q", (0.5, Fraction(1, 2), 0)), (0.5, 0.5, 0.0))
        self.assertEqual(_check_value("q", [0, 0, np.float64(0.25)]), (0.0, 0.0, 0.25))
        self.assertIs(type(_check_value("str", np.str_("a"))), str)
        for type_ in COLUMN_TYPES:
            with self.subTest(type_=type_):
                self.assertIsNone(_check_value(type_, None))
        with self.assertRaises(ValueError):
            _check_value("complex", 1)

    def test_object_cells_frozen(self):
        self.assertEqual(_check_value("object", [1, [2, 3]]), (1, (2, 3)))
        self.assertEqual(_check_value("object", (Fraction(1, 3), "a", None, True)),
                         (Fraction(1, 3), "a", None, True))
        self.assertIs(type(_check_value("object", np.float64(0.5))), float)
        self.assertIs(type(_check_value("object", np.int32(2))), int)
        day = datetime.date(2026, 1, 1)
        self.assertIs(_check_value("object", day), day)
        moment = datetime.datetime(2026, 1, 1, 12, 0)
        self.assertIs(_check_value("object", moment), moment)
        for value in ({"a": 1}, {1}, np.zeros(2), object(), [1, {"a": 1}],
                      MappingProxyType({}), 1j):
            with self.subTest(value=value):
                with self.assertRaisesRegex(_TypeMismatch, "cannot be stored frozen"):
                    _check_value("object", value)

    def test_build_and_records(self):
        t = _small_table()
        self.assertEqual(len(t), 2)
        self.assertEqual(t.names, ("path", "x", "q"))
        self.assertEqual(t.columns["x"].dtype, np.float64)
        self.assertTrue(np.isnan(t.columns["x"][1]))
        self.assertEqual(t.columns["path"].dtype, object)
        records = t.to_records()
        self.assertTrue(math.isnan(records[1]["x"]))
        self.assertIs(type(records[0]["x"]), float)
        self.assertIsNone(records[1]["q"])
        self.assertEqual(records[0]["q"], (0.5, 0.5, 0.0))
        self.assertEqual(list(records[0]), ["path", "x", "q"])
        for i in range(2):
            self.assertTrue(_records_equal(t.row(i), records[i]))
        self.assertTrue(_records_equal(t.row(-1), records[1]))
        with self.assertRaises(IndexError):
            t.row(2)
        self.assertEqual(t.meta["legacy"], False)

    def test_empty_table(self):
        t = _build_table(("path", "x", "o"), {"path": "str", "x": "float", "o": "object"},
                         {"path": [], "x": [], "o": []}, (), {}, {})
        self.assertEqual(len(t), 0)
        self.assertEqual(t.columns["x"].dtype, np.float64)
        self.assertEqual(t.columns["x"].shape, (0,))
        self.assertEqual(t.columns["o"].dtype, object)
        self.assertEqual(t.columns["o"].shape, (0,))
        self.assertEqual(t.to_records(), [])
        html = t._repr_html_()
        self.assertIn("no rows", html)
        self.assertIn("x (float)", html)

    def test_frozen(self):
        t = _small_table(undefined={"x": (1,)})
        assert_deep_frozen(t)
        with self.assertRaises(ValueError):
            t.columns["x"][0] = 2.0
        with self.assertRaises(TypeError):
            t.columns["y"] = np.zeros(2)
        with self.assertRaises(TypeError):
            t.types["x"] = "int"
        with self.assertRaises(TypeError):
            t.meta["legacy"] = True
        with self.assertRaises(TypeError):
            t.undefined["q"] = (0,)
        with self.assertRaises(AttributeError):
            t.names = ("a",)
        self.assertIsInstance(t.problems, tuple)

    def test_problem_validation(self):
        good = dict(row=0, column="a", columns=("a",), kind="error", severity="error",
                    message="m", exception=None)
        Problem(**good)
        Problem(**dict(good, row=None, column=None, columns=()))
        Problem(**dict(good, exception="builtins.ValueError"))
        for change in (dict(kind="unknown"), dict(severity="fatal"),
                       dict(column="b"), dict(column=None),
                       dict(column="a", columns=()), dict(row=True), dict(row=-1),
                       dict(row=1.0), dict(columns=["a"]), dict(column="a", columns=("a", 1)),
                       dict(message=None), dict(exception=ValueError),
                       dict(kind=None), dict(severity=None), dict(column=1, columns=(1,))):
            with self.subTest(change=change):
                with self.assertRaises(ValueError):
                    Problem(**dict(good, **change))

    def test_problem_columns_in_names(self):
        for problem in (_problem(0, ("zz",)), _problem(0, ("x", "zz"))):
            with self.subTest(problem=problem):
                with self.assertRaisesRegex(ValueError, "zz"):
                    _small_table(problems=(problem,))
        with self.assertRaisesRegex(ValueError, "row"):
            _small_table(problems=(_problem(2, ("x",)),))
        t = _small_table()
        with self.assertRaises(ValueError):
            ScanTable(names=t.names, columns=t.columns, types=t.types,
                      problems=[_problem(0, ("x",))], undefined={})
        with self.assertRaises(ValueError):
            _small_table(problems=("not a problem",))

    def test_problems_sorted(self):
        p = [_problem(1, ("q",), message="p0"), _problem(None, (), message="p1"),
             _problem(1, ("x",), message="p2"), _problem(0, (), message="p3"),
             _problem(1, ("x",), message="p4"), _problem(None, ("x",), message="p5")]
        t = _small_table(problems=tuple(p))
        self.assertEqual([q.message for q in t.problems],
                         ["p1", "p5", "p3", "p2", "p4", "p0"])

    def test_direct_construction_validated_and_frozen(self):
        x = np.array([1.0, 2.0])
        obj = np.empty(2, dtype=object)
        obj[:] = ["a", "b"]
        good = dict(names=("path", "x"), columns={"path": obj, "x": x},
                    types={"path": "str", "x": "float"}, problems=(),
                    undefined={"x": (1,)})
        t = ScanTable(**good)
        self.assertTrue(x.flags.writeable)
        self.assertFalse(t.columns["x"].flags.writeable)
        self.assertIsNot(t.columns["x"], x)
        self.assertIsInstance(t.columns, MappingProxyType)
        self.assertIsInstance(t.types, MappingProxyType)
        self.assertIsInstance(t.undefined, MappingProxyType)
        self.assertIsInstance(t.meta, MappingProxyType)
        self.assertEqual(dict(t.meta), {})
        assert_deep_frozen(t)
        x[0] = 9.0
        self.assertEqual(t.columns["x"][0], 1.0)
        bad_obj = np.empty(2, dtype=object)
        bad_obj[:] = [{"a": 1}, None]
        listed = np.empty(2, dtype=object)
        listed[:] = [None, None]
        listed[0] = [1, 2]
        for change in (
                dict(names=["path", "x"]),
                dict(names=("path", "x", "x")),
                dict(names=("path", 1)),
                dict(columns={"path": obj}),
                dict(columns={"path": obj, "x": x, "y": x}),
                dict(columns={"path": obj, "x": np.zeros((2, 1))}),
                dict(columns={"path": obj, "x": np.zeros(3)}),
                dict(columns={"path": obj, "x": np.array([1, 2], dtype=np.int64)}),
                dict(columns={"path": obj, "x": [1.0, 2.0]}),
                dict(columns={"path": np.array(["a", "b"]), "x": x}),
                dict(columns={"path": bad_obj, "x": x}),
                dict(types={"path": "str"}),
                dict(types={"path": "str", "x": "complex"}),
                dict(types={"path": "object", "x": "float"},
                     columns={"path": bad_obj, "x": x}),
                dict(undefined={"x": (2,)}),
                dict(undefined={"x": (1, 0)}),
                dict(undefined={"x": (0, 0)}),
                dict(undefined={"x": (True,)}),
                dict(undefined={"x": [0]}),
                dict(undefined={"y": (0,)}),
                dict(meta=[1])):
            with self.subTest(change=sorted(change)):
                with self.assertRaises(ValueError):
                    ScanTable(**dict(good, **change))
        # an object cell is stored in its frozen form
        t = ScanTable(**dict(good, types={"path": "object", "x": "float"},
                             columns={"path": listed, "x": x}))
        self.assertEqual(t.columns["path"][0], (1, 2))
        self.assertEqual(listed[0], [1, 2])

    def test_repr(self):
        t = _small_table(problems=(_problem(0, ("x",)),
                                   _problem(1, ("x",), kind="missing_output",
                                            severity="warning"),
                                   _problem(1, ("x",), kind="needs_input",
                                            severity="info")))
        text = repr(t)
        self.assertNotIn("\n", text)
        self.assertEqual(text, "ScanTable(2 rows × 3 columns; problems: 1 error, "
                               "1 warning, 1 info)")
        self.assertNotIn("a.toml", text)

    def test_repr_html(self):
        n = 501
        names = ("path", "a", "b", "c")
        types = {"path": "str", "a": "float", "b": "int", "c": "float"}
        cells = {"path": ["<b>&"] + ["p{}".format(i) for i in range(1, n)],
                 "a": [0.123456789] * n, "b": [None] * n, "c": [1.0] * n}
        problems = (
            _problem(2, ("a", "b"), kind="not_converged", severity="warning",
                     message="same"),
            _problem(1, ("a", "b"), kind="not_converged", severity="warning",
                     message="same"),
            _problem(1, ("c",), kind="not_converged", severity="warning",
                     message="same"),
            _problem(3, ("a",), kind="needs_input", severity="info",
                     message="an info line"),
            _problem(None, (), kind="error", severity="error", message="first <x>"),
        )
        t = _build_table(names, types, cells, problems,
                         {"c": tuple(range(200))}, {})
        html = t._repr_html_()
        self.assertIn("&lt;b&gt;&amp;", html)
        self.assertNotIn("<b>&", html)
        self.assertIn("first &lt;x&gt;", html)
        self.assertNotIn("an info line", html)
        self.assertEqual(html.count("same"), 2)
        self.assertIn("same — rows 1, 2 (columns a, b)", html)
        self.assertIn("same — row 1 (column c)", html)
        self.assertLess(html.index("first &lt;x&gt;"), html.index("same"))
        self.assertIn("undefined for rows 0–199", html)
        self.assertIn("1 more row", html)
        self.assertNotIn("1 more rows", html)
        self.assertEqual(html.count("<tr>"), 501)       # header + 500 data rows
        self.assertIn("0.123457", html)
        self.assertIn("a (float)", html)
        self.assertIn('class="missing"', html)
        # short runs are listed, long runs written as ranges
        short = _build_table(("path",), {"path": "str"},
                             {"path": ["p"] * 30},
                             tuple(_problem(i, ("path",), severity="warning",
                                            kind="error", message="w")
                                   for i in (0, 1, 2, *range(5, 20), 25)), {}, {})
        self.assertIn("w — rows 0, 1, 2, 5–19, 25 (column path)",
                      short._repr_html_())

    def test_undefined_lines_by_mode(self):
        t = _build_table(("path", "mode", "x"),
                         {"path": "str", "mode": "str", "x": "float"},
                         {"path": ["a", "b", "c"], "mode": ["UHFk", "RPA", "UHFk"],
                          "x": [None, 1.0, None]},
                         (), {"x": (0, 2)}, {})
        html = t._repr_html_()
        self.assertIn("undefined for rows 0, 2 (mode UHFk)", html)


if __name__ == "__main__":
    unittest.main()
