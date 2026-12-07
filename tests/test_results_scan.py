"""Tests of ``hwave.results.scan``: the table of observables across runs
(:class:`hwave.results.ScanTable`, :class:`hwave.results.Problem`) and
:func:`hwave.results.scan`."""
import dataclasses
import datetime
import math
import os
import shutil
import tempfile
import unittest
from collections.abc import Mapping
from fractions import Fraction
from pathlib import Path
from types import MappingProxyType
from unittest import mock

import numpy as np

from hwave.results import (
    MissingConfigError, MissingOutputError, ResultsError, UnsupportedLayoutError,
    find_runs, open_output, open_run, scan)
import hwave.results._scan as scan_module
from hwave.results._scan import (
    COLUMN_TYPES, PROBLEM_KINDS, Problem, ScanTable, _build_table, _BuiltIn,
    _Cell, _check_value, _TypeMismatch)
from tests.results_fixtures import (
    _load_toml, _write_toml, assert_deep_frozen, copy_fixture, fixture)

#: raised by a custom observable in test_strict_reraises_same_object
STRICT_EXC = ValueError("x")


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

    def test_problem_columns_distinct_and_in_table_order(self):
        _small_table(problems=(_problem(0, ("x", "q")),))
        for columns in (("q", "x"), ("x", "x"), ("x", "q", "x")):
            with self.subTest(columns=columns):
                with self.assertRaisesRegex(ValueError, "distinct and in table order"):
                    _small_table(problems=(_problem(0, columns),))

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
        t = ScanTable(**dict(good, meta={"s": {1, 2}, "n": {"t": {3}}}))
        self.assertEqual(t.meta["s"], frozenset({1, 2}))
        self.assertIsInstance(t.meta["s"], frozenset)
        self.assertIsInstance(t.meta["n"]["t"], frozenset)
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

    def test_repr_html_problem_lines_capped(self):
        n = 60
        problems = tuple(_problem(i, ("path",), kind="missing_output",
                                  severity="warning", message="gone {}".format(i))
                         for i in range(n))
        t = _build_table(("path",), {"path": "str"}, {"path": ["p"] * n},
                         problems, {}, {})
        html = t._repr_html_()
        cap = scan_module._HTML_MAX_PROBLEMS
        self.assertEqual(cap, 50)
        self.assertEqual(html.count("<li>"), cap + 1)
        self.assertIn("gone {} ".format(cap - 1), html)
        self.assertNotIn("gone {} ".format(cap), html)
        self.assertIn("<li>… and {} more</li>".format(n - cap), html)
        t = _build_table(("path",), {"path": "str"}, {"path": ["p"] * cap},
                         problems[:cap], {}, {})
        self.assertNotIn("more</li>", t._repr_html_())

    def test_undefined_lines_by_mode(self):
        t = _build_table(("path", "mode", "x"),
                         {"path": "str", "mode": "str", "x": "float"},
                         {"path": ["a", "b", "c"], "mode": ["UHFk", "RPA", "UHFk"],
                          "x": [None, 1.0, None]},
                         (), {"x": (0, 2)}, {})
        html = t._repr_html_()
        self.assertIn("undefined for rows 0, 2 (mode UHFk)", html)


def _fixed(value):
    def read(row):
        return value
    return read


def _builtin(name, type_="float", keys=(), config_free_ok=False,
             defined=lambda run: True, read=None):
    return _BuiltIn(name=name, type=type_, group="test", keys=keys,
                    config_free_ok=config_free_ok, defined=defined,
                    read=read or (lambda row: _Cell(1.0)))


class TestScanDriver(unittest.TestCase):
    """``scan`` with parameters and custom observables only."""

    @classmethod
    def setUpClass(cls):
        cls.uhfk = fixture("uhfk_u8")
        cls.rpa = fixture("rpa_1orb_reduced")
        cls.tmp = Path(tempfile.mkdtemp(prefix="hwave-scan-"))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_exports(self):
        import hwave.results as results
        self.assertIn("scan", results.__all__)
        self.assertIs(results.scan, scan)
        self.assertTrue(callable(results.scan))
        self.assertIs(scan_module.scan, scan)
        for name in ("COLUMN_TYPES", "PROBLEM_KINDS", "SEVERITIES", "ORDER_OPTION_KEYS",
                     "Problem", "ScanTable", "OBSERVABLES", "DEFAULT_OBSERVABLES"):
            self.assertIn(name, results.__all__)
            self.assertIs(getattr(results, name), getattr(scan_module, name))

    def test_builtin_columns_recorded(self):
        from hwave.results import DEFAULT_OBSERVABLES
        t = scan([self.uhfk], params=["T"],
                 observables=["mu", ("custom", "float", _fixed(1.0))])
        self.assertEqual(t.meta["builtin_columns"], ("mu",))
        self.assertIsInstance(t.meta["builtin_columns"], tuple)
        # a custom column named like a built-in is not recorded
        t = scan([self.uhfk], observables=[("mu", "float", _fixed(1.0)), "ncond"])
        self.assertEqual(t.meta["builtin_columns"], ("ncond",))
        t = scan([self.uhfk], observables=[("custom", "float", _fixed(1.0))])
        self.assertEqual(t.meta["builtin_columns"], ())
        t = scan([self.uhfk], params=["T"])
        self.assertEqual(t.meta["builtin_columns"], DEFAULT_OBSERVABLES)

    def test_huge_int_values(self):
        huge = 2 ** 1100
        t = scan([self.uhfk], observables=[("f", "float", _fixed(huge)),
                                            ("q", "q", _fixed((huge, 0, 0)))])
        self.assertTrue(math.isnan(t.row(0)["f"]))
        self.assertIsNone(t.row(0)["q"])
        self.assertEqual([(p.column, p.kind, p.severity, p.exception)
                          for p in t.problems],
                         [("f", "error", "error", None), ("q", "error", "error", None)])
        self.assertIn("does not fit in a float", t.problems[0].message)
        obj = np.empty(1, dtype=object)
        obj[0] = (huge, 0, 0)
        with self.assertRaises(ValueError):
            ScanTable(names=("q",), columns={"q": obj}, types={"q": "q"},
                      problems=(), undefined={})

    def test_custom_missing_config_is_info(self):
        free = open_output(self.uhfk.parent / "output" / "energy.dat")
        t = scan([free], observables=[("mu_param", "float",
                                       lambda run: run.param("mu"))], strict=True)
        self.assertTrue(math.isnan(t.row(0)["mu_param"]))
        self.assertEqual([(p.columns, p.kind, p.severity, p.exception)
                          for p in t.problems],
                         [(("mu_param",), "needs_input", "info",
                           "hwave.results.errors.MissingConfigError")])

    def test_single_target_refused(self):
        run = open_run(self.uhfk)
        for target in ("x.toml", Path("x"), b"x.toml", run):
            with self.subTest(target=target):
                with self.assertRaisesRegex(TypeError, "wrap"):
                    scan(target, observables=[])
        with self.assertRaisesRegex(TypeError, r"targets\[0\]"):
            scan([3], observables=[])
        with self.assertRaisesRegex(TypeError, r"targets\[1\]"):
            scan([self.uhfk, None], observables=[])

    def test_bytes_targets(self):
        # plain bytes are refused; an os.PathLike that gives bytes is opened
        # and its path column holds the decoded str
        with self.assertRaisesRegex(TypeError, r"targets\[0\]"):
            scan([os.fsencode(self.uhfk)], observables=[])

        class BytesPath:
            def __init__(self, path):
                self.path = os.fsencode(path)

            def __fspath__(self):
                return self.path

        for target in (self.uhfk, self.uhfk.parent / "missing.toml"):
            with self.subTest(target=target):
                t = scan([BytesPath(target)], observables=["ncond"])
                self.assertIsInstance(t.row(0)["path"], str)
                self.assertEqual(Path(t.row(0)["path"]).resolve(), target.resolve())

    def test_string_observables_refused(self):
        for kwargs in (dict(observables="m_uniform"), dict(params="T"),
                       dict(params={"T": 1}), dict(params=b"T")):
            with self.subTest(kwargs=kwargs):
                with self.assertRaises(TypeError):
                    scan([self.uhfk], **dict(dict(observables=[]), **kwargs))
        with self.assertRaises(TypeError):
            scan([self.uhfk], observables=[], legacy=1)
        with self.assertRaises(TypeError):
            scan([self.uhfk], observables=[], strict="yes")

    def test_generators_accepted(self):
        t = scan(iter([self.uhfk]),
                 observables=(o for o in [("mode_x", "str", lambda run: run.mode)]),
                 params=(p for p in ["T"]))
        self.assertEqual(len(t), 1)
        self.assertEqual(t.names, ("path", "mode", "T", "mode_x"))
        self.assertEqual(t.row(0)["mode_x"], "UHFk")

    def test_duplicate_columns_before_open(self):
        f = _fixed(1)
        with self.assertRaisesRegex(ValueError, "duplicate column name 'path'"):
            scan(["/nonexistent/a.toml"], observables=[("path", "str", f)])
        with self.assertRaisesRegex(ValueError, "duplicate column name 'T'"):
            scan(["/nonexistent/a.toml"], observables=[], params=["T", ("T", "float")])
        with self.assertRaisesRegex(ValueError, "mu_param"):
            scan(["/nonexistent/a.toml"], params=["mu"],
                 observables=[("mu", "float", f)])
        with self.assertRaisesRegex(ValueError, "duplicate column name 'c'"):
            scan(["/nonexistent/a.toml"],
                 observables=[("c", "int", f), ("c", "float", f)])
        with mock.patch.dict(scan_module._BUILTINS, {"fake": _builtin("fake")}):
            with self.assertRaisesRegex(ValueError, "duplicate column name 'fake'"):
                scan(["/nonexistent/a.toml"], params=["fake"], observables=["fake"])
            with self.assertRaisesRegex(ValueError, "duplicate column name 'fake'"):
                scan(["/nonexistent/a.toml"], observables=["fake", "fake"])

    def test_unknown_name_and_bad_triple(self):
        f = _fixed(1)
        with self.assertRaisesRegex(ValueError, "nope"):
            scan([self.uhfk], observables=["nope"])
        for item in (("x", "complex", f), ("x", "object", f), ("x", "int"),
                     ("x", "int", 3), (1, "int", f), 3, ["x", "int", f]):
            with self.subTest(item=item):
                with self.assertRaises(TypeError):
                    scan([self.uhfk], observables=[item])
        for item in (("T", "complex"), ("T",), 3, ("T", "int", "x")):
            with self.subTest(param=item):
                with self.assertRaises(TypeError):
                    scan([self.uhfk], observables=[], params=[item])
        with self.assertRaisesRegex(ValueError, "sites"):
            scan([self.uhfk], observables=[], order_options={"sites": 1})
        with self.assertRaises(TypeError):
            scan([self.uhfk], observables=[], order_options=[("site_positions", 1)])

    def test_paths_modes_and_order(self):
        t = scan([self.uhfk, self.rpa, self.uhfk.parent], observables=[])
        self.assertEqual(t.names, ("path", "mode"))
        self.assertEqual(t.types["path"], "str")
        self.assertEqual(t.types["mode"], "str")
        expected = [str(open_run(p).input_path) for p in (self.uhfk, self.rpa, self.uhfk)]
        self.assertEqual(list(t.columns["path"]), expected)
        self.assertEqual(tuple(t.columns["mode"]), ("UHFk", "RPA", "UHFk"))
        self.assertEqual(t.problems, ())
        run = open_run(self.rpa)
        t = scan([run], observables=[])
        self.assertEqual(t.row(0)["path"], str(run.input_path))

    def test_find_runs_input(self):
        root = Path(tempfile.mkdtemp(dir=self.tmp))
        for name in ("b", "a"):
            shutil.copytree(self.uhfk.parent, root / name)
        found = find_runs(root)
        self.assertEqual(len(found), 2)
        t = scan(find_runs(root), observables=[])
        self.assertEqual(len(t), 2)
        self.assertEqual(list(t.columns["path"]),
                         [str(open_run(p).input_path) for p in found])

    def test_empty_scan(self):
        t = scan([], params=["T"], observables=[("c", "int", _fixed(1))])
        self.assertEqual(len(t), 0)
        self.assertEqual(t.types["T"], "object")
        self.assertEqual(t.types["c"], "int")
        self.assertEqual(t.columns["T"].shape, (0,))
        self.assertIn("no rows", t._repr_html_())
        self.assertEqual(t.to_records(), [])

    def test_unopenable_target_row(self):
        missing = self.tmp / "missing" / "input.toml"
        broken = self.tmp / "broken.toml"
        broken.write_text("[mode\nmode = 1\n")
        t = scan([missing, os.fspath(broken), self.uhfk], params=["T"],
                 observables=[("c", "int", _fixed(1))])
        self.assertEqual(len(t), 3)
        self.assertEqual(t.row(0)["path"], os.fspath(missing))
        self.assertEqual(t.row(1)["path"], os.fspath(broken))
        for i, (path, cls) in enumerate(((missing, MissingConfigError),
                                         (broken, UnsupportedLayoutError))):
            row = t.row(i)
            self.assertIsNone(row["mode"])
            self.assertTrue(math.isnan(row["T"]))       # a float column
            self.assertIsNone(row["c"])
            problems = [p for p in t.problems if p.row == i]
            self.assertEqual(len(problems), 1)
            p = problems[0]
            self.assertEqual((p.column, p.columns, p.kind, p.severity),
                             (None, (), "error", "error"))
            self.assertIn(str(path), p.message)
            self.assertTrue(p.message.startswith(cls.__name__ + ": "))
            self.assertEqual(p.exception, "{}.{}".format(cls.__module__, cls.__name__))
        self.assertEqual(t.row(2)["mode"], "UHFk")
        self.assertEqual(t.row(2)["c"], 1)
        self.assertEqual(t.types["T"], "float")
        self.assertEqual([p for p in t.problems if p.row == 2], [])

    def test_params(self):
        t = scan([self.rpa], observables=[],
                 params=["T", "CellShape", ("Nmat", "int"), "NotAKey"])
        self.assertEqual(dict(t.types), {"path": "str", "mode": "str", "T": "float",
                                         "CellShape": "object", "Nmat": "int",
                                         "NotAKey": "object"})
        row = t.row(0)
        self.assertEqual(row["T"], 0.6)
        self.assertEqual(row["CellShape"], (8, 8, 1))
        self.assertIsInstance(row["CellShape"], tuple)
        self.assertEqual(row["Nmat"], 64)
        self.assertIsNone(row["NotAKey"])
        self.assertEqual(t.problems, ())
        t = scan([self.rpa], observables=[], params=[("T", "int")])
        self.assertIsNone(t.row(0)["T"])
        self.assertEqual(len(t.problems), 1)
        p = t.problems[0]
        self.assertEqual((p.row, p.columns, p.kind, p.severity, p.exception),
                         (0, ("T",), "error", "error", None))
        # inferred types across rows: int and float give float
        t = scan([self.rpa, self.uhfk], observables=[], params=["T", "Nmat"])
        self.assertEqual(t.types["T"], "float")
        self.assertEqual(t.types["Nmat"], "int")

    def test_table_param_refused(self):
        toml = copy_fixture("rpa_1orb_reduced")
        config = _load_toml(toml)
        config["mode"]["param"]["extra"] = {"a": 1}
        _write_toml(toml, config)
        t = scan([toml], observables=[], params=["extra"])
        self.assertEqual(t.types["extra"], "object")
        self.assertIsNone(t.row(0)["extra"])
        self.assertEqual(len(t.problems), 1)
        p = t.problems[0]
        self.assertEqual((p.row, p.column, p.kind, p.severity, p.exception),
                         (0, "extra", "error", "error", None))
        self.assertIn("cannot be stored frozen", p.message)
        self.assertIn("custom observable", p.message)

    def test_custom_observable_contract(self):
        def raise_(exc):
            def fn(run):
                raise exc
            return fn
        cases = [
            (("i", "int", _fixed(True)), "error", "error", None),
            (("q", "q", _fixed((0.5, 0.5))), "error", "error", None),
            (("v", "float", raise_(ValueError("v"))), "error", "error",
             "builtins.ValueError"),
            (("m", "float", raise_(MissingOutputError("gone", path="x"))),
             "missing_output", "warning", "hwave.results.errors.MissingOutputError"),
            (("r", "float", raise_(ResultsError("bad"))), "error", "error",
             "hwave.results.errors.ResultsError"),
        ]
        t = scan([self.uhfk], observables=[c[0] for c in cases] + [
            ("ok", "q", _fixed([0, 0.5, Fraction(1, 4)])), ("none", "str", _fixed(None))])
        self.assertEqual(len(t.problems), len(cases))
        for (item, kind, severity, exception), p in zip(cases, t.problems):
            with self.subTest(column=item[0]):
                self.assertEqual((p.row, p.column, p.columns, p.kind, p.severity,
                                  p.exception),
                                 (0, item[0], (item[0],), kind, severity, exception))
                value = t.row(0)[item[0]]
                if item[1] == "float":
                    self.assertTrue(math.isnan(value))
                else:
                    self.assertIsNone(value)
        self.assertIn("v", t.problems[2].message)
        self.assertEqual(t.row(0)["ok"], (0.0, 0.5, 0.25))
        self.assertIsNone(t.row(0)["none"])
        for exc in (TypeError("t"), KeyError("k"), RuntimeError("r")):
            with self.subTest(exc=exc):
                with self.assertRaises(type(exc)) as cm:
                    scan([self.uhfk], observables=[("c", "float", raise_(exc))])
                self.assertIs(cm.exception, exc)

    def test_strict_reraises_same_object(self):
        def fn(run):
            raise STRICT_EXC
        with self.assertRaises(ValueError) as cm:
            scan([self.uhfk], observables=[("c", "float", fn)], strict=True)
        self.assertIs(cm.exception, STRICT_EXC)
        missing = self.tmp / "strict-missing.toml"
        with self.assertRaises(ResultsError) as cm:
            open_run(missing)
        e1 = cm.exception
        with self.assertRaises(ResultsError) as cm:
            scan([missing], observables=[], strict=True)
        e2 = cm.exception
        self.assertIs(type(e2), type(e1))
        self.assertEqual(str(e2), str(e1))
        # info problems and problems without an exception never raise
        free = open_output(self.uhfk.parent / "output" / "energy.dat")
        t = scan([free], params=["T"], observables=[("i", "int", _fixed(True))],
                 strict=True)
        self.assertEqual(sorted(p.kind for p in t.problems), ["error", "needs_input"])
        # a recorded warning raises
        gone = MissingOutputError("gone", path="x")
        with self.assertRaises(MissingOutputError) as cm:
            scan([self.uhfk], observables=[("m", "float", lambda run: _raise(gone))],
                 strict=True)
        self.assertIs(cm.exception, gone)

    def test_config_free_row(self):
        free = self.uhfk.parent / "output" / "energy.dat"
        t = scan([open_output(free)], params=["T"],
                 observables=[("c", "int", lambda r: 1)])
        row = t.row(0)
        self.assertIsNone(row["mode"])
        self.assertEqual(row["path"], str(open_output(free).root))
        self.assertIsNone(row["T"])
        self.assertEqual(row["c"], 1)
        self.assertEqual(len(t.problems), 1)
        p = t.problems[0]
        self.assertEqual((p.row, p.columns, p.kind, p.severity),
                         (0, ("T",), "needs_input", "info"))

    def test_builtin_precedence(self):
        """Config-free first, then defined(run), then the read."""
        fakes = {
            "free_ok": _builtin("free_ok", config_free_ok=True,
                                defined=lambda run: False),
            "needs_cfg": _builtin("needs_cfg", defined=lambda run: _raise(
                AssertionError("defined() called on a config-free run"))
                if run.config_free else True),
            "rpa_only": _builtin("rpa_only", type_="str",
                                 defined=lambda run: run.mode == "RPA",
                                 read=lambda row: _Cell(row.run.mode)),
        }
        free = open_output(self.uhfk.parent / "output" / "energy.dat")
        with mock.patch.dict(scan_module._BUILTINS, fakes):
            t = scan([free, self.uhfk, self.rpa], params=["T"],
                     observables=["needs_cfg", "rpa_only", "free_ok"])
        self.assertEqual(t.types["rpa_only"], "str")
        self.assertTrue(math.isnan(t.row(0)["needs_cfg"]))
        self.assertIsNone(t.row(0)["rpa_only"])
        self.assertEqual(t.row(1)["needs_cfg"], 1.0)
        self.assertEqual(t.row(2)["rpa_only"], "RPA")
        self.assertEqual(t.row(0)["free_ok"], 1.0)      # read before defined()
        self.assertEqual(dict(t.undefined), {"rpa_only": (1,), "free_ok": (1, 2)})
        self.assertEqual(len(t.problems), 1)
        p = t.problems[0]
        self.assertEqual((p.row, p.columns, p.kind, p.severity, p.exception),
                         (0, ("T", "needs_cfg", "rpa_only"), "needs_input", "info", None))

    def test_config_free_failure_columns(self):
        """A failed read of a run without its input file lists only the
        columns read for such runs."""
        def fail():
            raise ValueError("unreadable")
        fakes = {
            "fa": _builtin("fa", keys=("e",), config_free_ok=True,
                           read=lambda row: _Cell(row.get("e", fail))),
            "fb": _builtin("fb", keys=("e",),
                           read=lambda row: _Cell(row.get("e", fail))),
        }
        free = open_output(self.uhfk.parent / "output" / "energy.dat")
        with mock.patch.dict(scan_module._BUILTINS, fakes):
            t = scan([free], observables=["fb", "fa"])
        self.assertEqual([(p.columns, p.kind) for p in t.problems],
                         [(("fb",), "needs_input"), (("fa",), "error")])

    def test_row_cache(self):
        calls = []

        def count():
            calls.append("count")
            return 5.0

        def fail():
            calls.append("fail")
            raise MissingOutputError("file gone", path="x")

        def peek_then_get(row):
            for _ in range(2):
                value, exc = row.peek("bad", fail)
                assert value is None and isinstance(exc, MissingOutputError)
            return _Cell(row.get("bad", fail))

        fakes = {
            "a": _builtin("a", keys=("k",), read=lambda row: _Cell(row.get("k", count))),
            "b": _builtin("b", keys=("k",),
                          read=lambda row: _Cell(2 * row.get("k", count))),
            "c": _builtin("c", keys=("bad",), read=peek_then_get),
            "d": _builtin("d", keys=("bad",), read=lambda row: _Cell(row.get("bad", fail))),
            "e": _builtin("e", keys=("bad",), read=lambda row: _Cell(row.get("bad", fail))),
            "u": _builtin("u", keys=("bad",), defined=lambda run: run.mode != "UHFk",
                          read=lambda row: _Cell(row.get("bad", fail))),
        }
        with mock.patch.dict(scan_module._BUILTINS, fakes):
            t = scan([self.uhfk], observables=["b", "a", "u", "d", "c"])
            self.assertEqual(dict(t.undefined), {"u": (0,)})
            self.assertEqual(calls, ["count", "fail"])
            self.assertEqual(t.row(0)["a"], 5.0)
            self.assertEqual(t.row(0)["b"], 10.0)
            self.assertEqual(len(t.problems), 1)
            p = t.problems[0]
            # the requested dependents of the key, in table order
            self.assertEqual((p.columns, p.kind, p.severity, p.exception),
                             (("d", "c"), "missing_output", "warning",
                              "hwave.results.errors.MissingOutputError"))
            self.assertIn("file gone", p.message)
            self.assertTrue(math.isnan(t.row(0)["c"]))
            self.assertTrue(math.isnan(t.row(0)["d"]))
            # one read per row: two rows read twice
            calls.clear()
            scan([self.uhfk, self.uhfk], observables=["a", "b"])
            self.assertEqual(calls, ["count", "count"])
            # peek alone records nothing
            fakes_peek = {"p": _builtin("p", keys=("bad",), read=lambda row: _Cell(
                0.0 if row.peek("bad", fail)[1] is not None else 1.0))}
            with mock.patch.dict(scan_module._BUILTINS, fakes_peek):
                t = scan([self.uhfk], observables=["p"], strict=True)
            self.assertEqual(t.problems, ())
            self.assertEqual(t.row(0)["p"], 0.0)
            # strict: the recorded failure is raised as the same object
            boom = ValueError("boom")
            strict_fakes = {"s": _builtin("s", keys=("x",), read=lambda row: _Cell(
                row.get("x", lambda: _raise(boom))))}
            with mock.patch.dict(scan_module._BUILTINS, strict_fakes), \
                    mock.patch.object(scan_module._Row, "fail", autospec=True,
                                      side_effect=scan_module._Row.fail) as fail_spy:
                with self.assertRaises(ValueError) as cm:
                    scan([self.uhfk], observables=["s"], strict=True)
            self.assertIs(cm.exception, boom)
            self.assertEqual(fail_spy.call_count, 1)
            # MissingConfigError is needs_input/info; TypeError propagates
            cfg_fakes = {
                "n": _builtin("n", keys=("y",), read=lambda row: _Cell(row.get(
                    "y", lambda: _raise(MissingConfigError("no input"))))),
                "t": _builtin("t", keys=("z",), read=lambda row: _Cell(row.get(
                    "z", lambda: _raise(TypeError("bug"))))),
            }
            with mock.patch.dict(scan_module._BUILTINS, cfg_fakes):
                t = scan([self.uhfk], observables=["n"], strict=True)
                self.assertEqual([(p.kind, p.severity) for p in t.problems],
                                 [("needs_input", "info")])
                with self.assertRaisesRegex(TypeError, "bug"):
                    scan([self.uhfk], observables=["t"])

    def test_meta_and_frozen(self):
        t = scan([self.uhfk, self.rpa], params=["T"],
                 observables=[("c", "q", _fixed((0, 0, 0)))],
                 order_options={"site_positions": [[0, 0, 0]]})
        self.assertIs(t.meta["legacy"], False)
        self.assertEqual(t.meta["reader_version"], "1")
        self.assertEqual(t.meta["order_options"], {"site_positions": ((0, 0, 0),)})
        self.assertEqual(dict(t.meta["order_options_ignored"]),
                         {"RPA": ("site_positions",)})
        assert_deep_frozen(t)
        with self.assertRaises(TypeError):
            t.meta["order_options"]["x"] = 1
        t = scan([self.uhfk], observables=[], legacy=True)
        self.assertIs(t.meta["legacy"], True)
        self.assertIsNone(t.meta["order_options"])
        self.assertEqual(dict(t.meta["order_options_ignored"]), {})


#: the convergence and energy columns, in table order
S3_COLUMNS = ("scf_status", "scf_converged", "scf_residual", "scf_iterations",
              "energy_total", "ncond", "mu")


def _parse_text(path):
    """``{key.lower(): text}`` of a ``key = value`` or ``key value`` file
    (the oracle of the status and energy files)."""
    out = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        if "=" in line:
            key, value = line.split("=", 1)
        else:
            key, value = line.split(None, 1)
        out[key.strip().lower()] = value.strip()
    return out


def _outputs(toml):
    out = Path(toml).parent / "output"
    return _parse_text(out / "scf_status.dat"), _parse_text(out / "energy.dat")


def _of_kind(table, kind):
    return [p for p in table.problems if p.kind == kind]


class TestScanConvergence(unittest.TestCase):
    """The convergence and energy columns of UHFk runs, and the SCF row
    warning."""

    @classmethod
    def setUpClass(cls):
        cls.uhfk = fixture("uhfk_u8")
        cls.uhfk_nc = fixture("uhfk_u8_not_converged")

    def test_uhfk_converged(self):
        status, energy = _outputs(self.uhfk)
        t = scan([self.uhfk], observables=S3_COLUMNS)
        r = t.row(0)
        self.assertEqual(status["converged"], "true")
        self.assertEqual(r["scf_status"], "converged")
        self.assertIs(r["scf_converged"], True)
        self.assertEqual(r["scf_iterations"], int(status["iterations"]))
        self.assertAlmostEqual(r["scf_residual"] / float(status["residual"]), 1.0,
                               delta=1e-12)
        self.assertEqual(r["energy_total"], float(energy["energy_total"]))
        self.assertEqual(r["ncond"], float(energy["ncond"]))
        self.assertEqual(r["mu"], float(energy["chemicalpotential"]))
        self.assertEqual(dict(t.types), {"path": "str", "mode": "str",
                                         "scf_status": "str", "scf_converged": "bool",
                                         "scf_residual": "float",
                                         "scf_iterations": "int",
                                         "energy_total": "float", "ncond": "float",
                                         "mu": "float"})
        self.assertEqual(t.problems, ())
        self.assertEqual(dict(t.undefined), {})

    def test_not_converged_row_warning(self):
        status, energy = _outputs(self.uhfk_nc)
        self.assertEqual(status["converged"], "false")
        t = scan([self.uhfk_nc], observables=S3_COLUMNS + S4_COLUMNS)
        r = t.row(0)
        self.assertIs(r["scf_converged"], False)
        self.assertEqual(r["scf_status"], "not_converged")
        self.assertEqual(r["energy_total"], float(energy["energy_total"]))
        warnings = _of_kind(t, "not_converged")
        self.assertEqual(len(warnings), 1)
        # the last iterate's density is not Hermitian: the order reader
        # refuses it, once, for every order column
        (error,) = [p for p in t.problems if p.kind == "error"]
        self.assertEqual(error.columns, S4_COLUMNS)
        self.assertIn("Hermitian", error.message)
        self.assertEqual(len(t.problems), 2)
        p = warnings[0]
        self.assertEqual((p.column, p.columns, p.severity, p.exception),
                         ("scf_status", S3_COLUMNS + S4_COLUMNS, "warning", None))
        self.assertEqual(p.message, "SCF not_converged after {} steps: the other "
                         "values of this row are of the last iterate".format(
                             int(status["iterations"])))

    def test_scf_warning_iterations_unknown(self):
        from hwave.results.status import ScfStatus
        fake = ScfStatus(status="failed", converged=None, residual=None, eps=None,
                         iterations=None, iteration_max=None,
                         residual_definition=None, source_kind="print_check",
                         note="", source=None, meta={})
        with mock.patch.object(scan_module, "read_scf_status", return_value=fake):
            t = scan([self.uhfk], observables=["ncond", "scf_status"])
        (p,) = t.problems
        self.assertEqual((p.kind, p.column, p.columns),
                         ("not_converged", "ncond", ("ncond", "scf_status")))
        self.assertTrue(p.message.startswith(
            "SCF failed (number of steps unknown): "), p.message)

    def test_scf_read_failure_not_attributed(self):
        """A status read that fails is reported once, on the scf_* columns
        only; the row warning's own read records nothing."""
        boom = UnsupportedLayoutError("status file unreadable", path="x")
        with mock.patch.object(scan_module, "read_scf_status", side_effect=boom):
            t = scan([self.uhfk], observables=["m_staggered", "m_uniform", "ncond"])
            self.assertEqual(t.problems, ())
            for name in ("m_staggered", "m_uniform", "ncond"):
                self.assertFalse(math.isnan(t.row(0)[name]), name)
            t = scan([self.uhfk], observables=["scf_status", "m_staggered"])
            self.assertEqual([(p.kind, p.severity, p.columns) for p in t.problems],
                             [("error", "error", ("scf_status",))])
            self.assertFalse(math.isnan(t.row(0)["m_staggered"]))
            t = scan([self.uhfk], observables=["scf_status", "scf_iterations"])
            self.assertEqual([p.columns for p in t.problems],
                             [("scf_status", "scf_iterations")])
        # a real unreadable status file: every reader of the run refuses it
        # (they all check the status file); each failed read reports itself
        toml = copy_fixture("uhfk_u8")
        (toml.parent / "output" / "scf_status.dat").write_text("format_version = 99\n")
        t = scan([toml], observables=["scf_status", "ncond", "m_staggered"])
        self.assertEqual([(p.kind, p.columns) for p in t.problems],
                         [("error", ("scf_status",)), ("error", ("ncond",)),
                          ("error", ("m_staggered",))])
        self.assertTrue(all("format_version" in p.message for p in t.problems))

    def test_scf_warning_without_status_column(self):
        t = scan([self.uhfk_nc], observables=["m_staggered"])
        (p,) = _of_kind(t, "not_converged")
        self.assertEqual((p.kind, p.severity, p.column, p.columns),
                         ("not_converged", "warning", "m_staggered", ("m_staggered",)))
        self.assertEqual([q.columns for q in _of_kind(t, "error")], [("m_staggered",)])
        t = scan([self.uhfk_nc], observables=["ncond"])
        (p,) = t.problems
        self.assertEqual((p.kind, p.column, p.columns),
                         ("not_converged", "ncond", ("ncond",)))

    def test_columns_in_table_order(self):
        """Every kind of problem lists its columns in table order (the order
        of ``observables=``), and ``column`` is the first of them, in both
        request orders: a shared reader failure, the SCF row warning and a
        finding noted once for several columns."""
        toml = copy_fixture("uhfk_u8")
        (toml.parent / "output" / "energy.dat").unlink()
        free = open_output(self.uhfk.parent / "output" / "energy.dat")
        cases = (
            (toml, ["energy_total", "ncond", "mu"], "missing_output"),
            (self.uhfk_nc, ["scf_status", "ncond", "m_uniform"], "not_converged"),
            (free, ["m_uniform", "charge_order"], "needs_input"),
        )
        for target, names, kind in cases:
            for order in (names, names[::-1]):
                with self.subTest(kind=kind, order=order):
                    t = scan([target], observables=order)
                    (p,) = _of_kind(t, kind)
                    self.assertEqual((p.column, p.columns), (order[0], tuple(order)))
                    for q in t.problems:
                        self.assertEqual(list(q.columns),
                                         sorted(q.columns, key=t.names.index))

    def test_missing_energy_file(self):
        toml = copy_fixture("uhfk_u8")
        (toml.parent / "output" / "energy.dat").unlink()
        t = scan([toml], observables=S3_COLUMNS)
        r = t.row(0)
        self.assertEqual(r["scf_status"], "converged")
        for name in ("energy_total", "ncond", "mu"):
            self.assertTrue(math.isnan(r[name]), name)
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns, p.exception),
                         ("missing_output", "warning", ("energy_total", "ncond", "mu"),
                          "hwave.results.errors.MissingOutputError"))
        self.assertIn("energy.dat", p.message)

    def test_config_free_energy(self):
        status, energy = _outputs(self.uhfk)
        free = open_output(self.uhfk.parent / "output" / "energy.dat")
        t = scan([free], observables=S3_COLUMNS)
        r = t.row(0)
        self.assertIsNone(r["mode"])
        self.assertEqual(r["energy_total"], float(energy["energy_total"]))
        self.assertEqual(r["ncond"], float(energy["ncond"]))
        self.assertEqual(r["mu"], float(energy["chemicalpotential"]))
        self.assertEqual(r["scf_iterations"], int(status["iterations"]))
        self.assertEqual(t.problems, ())
        self.assertEqual(dict(t.undefined), {})


class TestScanEnergy(unittest.TestCase):
    """Several chemical potentials, and FLEX runs."""

    @classmethod
    def setUpClass(cls):
        cls.two_mu = fixture("uhfk_2sz_fixed")
        cls.flex = fixture("flex_1orb_dynamic")

    def test_two_mu_groups(self):
        _, energy = _outputs(self.two_mu)
        suffixes = sorted(k[len("chemicalpotential_"):] for k in energy
                          if k.startswith("chemicalpotential_"))
        self.assertEqual(len(suffixes), 2)
        t = scan([self.two_mu], observables=["mu", "ncond"])
        self.assertTrue(math.isnan(t.row(0)["mu"]))
        self.assertEqual(t.row(0)["ncond"], float(energy["ncond"]))
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns, p.exception),
                         ("multi_valued", "info", ("mu",), None))
        for suffix in suffixes:
            self.assertIn("ChemicalPotential_" + suffix, p.message)

    def test_flex_rows(self):
        status, energy = _outputs(self.flex)
        t = scan([self.flex], observables=S3_COLUMNS)
        r = t.row(0)
        self.assertEqual(r["mode"], "FLEX")
        self.assertEqual(r["scf_status"],
                         "converged" if status["converged"] == "true"
                         else "not_converged")
        self.assertEqual(r["scf_iterations"], int(status["iterations"]))
        self.assertAlmostEqual(r["scf_residual"] / float(status["residual"]), 1.0,
                               delta=1e-12)
        self.assertEqual(dict(t.undefined), {"energy_total": (0,)})
        self.assertTrue(math.isnan(r["energy_total"]))
        self.assertAlmostEqual(r["ncond"], 16.0, delta=1e-10)
        self.assertEqual(r["ncond"], float(energy["ncond"]))
        self.assertEqual(r["mu"], float(energy["chemicalpotential"]))
        self.assertEqual(t.problems, ())

    def test_config_free_flex_energy(self):
        """The one column decided after its read: the energy file of a FLEX
        run has no total energy."""
        _, energy = _outputs(self.flex)
        free = open_output(self.flex.parent / "output" / "energy.dat")
        t = scan([free], observables=["energy_total", "ncond", "scf_status"])
        self.assertIsNone(t.row(0)["mode"])
        self.assertEqual(dict(t.undefined), {"energy_total": (0,)})
        self.assertEqual(t.row(0)["ncond"], float(energy["ncond"]))
        self.assertEqual(t.problems, ())


class TestScanScfMore(unittest.TestCase):
    """A non-finite residual, and RPA runs (no SCF)."""

    @classmethod
    def setUpClass(cls):
        cls.nan = fixture("uhfk_u8_nan_residual")
        cls.rpa = fixture("rpa_1orb_reduced")

    def test_nan_residual(self):
        status, _ = _outputs(self.nan)
        self.assertEqual(status["residual"], "nan")
        t = scan([self.nan], observables=["scf_residual", "scf_status"])
        self.assertTrue(math.isnan(t.row(0)["scf_residual"]))
        infos = [p for p in t.problems if p.severity == "info"]
        self.assertEqual([(p.kind, p.columns) for p in infos],
                         [("not_converged", ("scf_residual",))])
        self.assertIn("residual not finite", infos[0].message)
        # and the row warning, since the run did not converge
        self.assertEqual([p.columns for p in t.problems if p.severity == "warning"],
                         [("scf_residual", "scf_status")])

    def test_rpa_undefined(self):
        never = mock.Mock(side_effect=AssertionError("read"))
        with mock.patch.object(scan_module, "read_scf_status", never), \
                mock.patch.object(scan_module, "read_energy", never):
            t = scan([self.rpa], observables=S3_COLUMNS)
        never.assert_not_called()
        self.assertEqual(t.problems, ())
        self.assertEqual(dict(t.undefined), {name: (0,) for name in S3_COLUMNS})


#: the order-parameter columns, in table order
S4_COLUMNS = ("m_uniform", "m_staggered", "m_ordering_q", "mean_local_moment",
              "charge_order", "charge_order_q")
#: the columns that need wave vectors
FOURIER_COLUMNS = ("m_staggered", "m_ordering_q", "charge_order", "charge_order_q")
#: the 4 x 4 cluster of uhfr_u8 (as tests/test_results_uhfr.py)
U8_POSITIONS = [(i % 4, i // 4, 0) for i in range(16)]
U8_LATTICE = (4, 4, 1)


def _spin(rho):
    """``(S^x, S^y, S^z)`` of the 2 x 2 matrices ``rho[..., s, t] =
    <c^dag_s c_t>``."""
    rho = np.asarray(rho)
    sx = 0.5 * np.real(rho[..., 0, 1] + rho[..., 1, 0])
    sy = 0.5 * np.real(-1j * (rho[..., 0, 1] - rho[..., 1, 0]))
    sz = 0.5 * np.real(rho[..., 0, 0] - rho[..., 1, 1])
    return np.stack([sx, sy, sz], axis=-1)


def _uhfr_rho(toml, nsite):
    """``rho[i, s, t] = G[(i, s), (i, t)]`` parsed from the UHFr green text
    (``i s j t re im`` per line); absent entries are 0."""
    rho = np.zeros((nsite, 2, 2), dtype=complex)
    for line in (Path(toml).parent / "output" / "green.dat").read_text().splitlines():
        if not line.strip():
            continue
        i, s, j, t, re, im = line.split()
        if int(i) == int(j):
            rho[int(i), int(s), int(t)] = float(re) + 1j * float(im)
    return rho


def _uhfk_rho(toml):
    """``rho[j, s, t] = G[0, s, j, t, j]`` of ``green_sublattice`` (one
    orbital, SubShape [2, 2, 1]: ``R_j = (j % 2, j // 2, 0)``)."""
    out = Path(toml).parent / "output"
    path = next(out.glob("green*.npz"))
    with np.load(path) as data:
        g = np.asarray(data["green_sublattice"])
    j = np.arange(g.shape[2])
    return g[0][:, j, :, j]          # (j, s, t)


def _fourier(values, positions, q):
    phase = np.exp(-2j * np.pi * (np.asarray(positions, float) @ np.asarray(q, float)))
    return np.tensordot(phase, values, axes=(0, 0)) / len(positions)


def _energy_spin(toml):
    _, energy = _outputs(toml)
    return tuple(float(energy.get(k, 0.0)) for k in ("sx", "sy", "sz"))


class TestScanOrderUHFr(unittest.TestCase):
    """The order-parameter columns of UHFr runs, against the green text."""

    @classmethod
    def setUpClass(cls):
        cls.u8 = fixture("uhfr_u8")
        cls.tutorial = fixture("uhfr_tutorial")

    def test_uhfr_neel_oracle(self):
        spin = _spin(_uhfr_rho(self.u8, 16))
        signs = np.array([(-1) ** (x + y) for x, y, _ in U8_POSITIONS])
        staggered = np.linalg.norm(signs @ spin / 16)
        t = scan([self.u8], observables=S4_COLUMNS,
                 order_options={"site_positions": U8_POSITIONS,
                                "lattice_shape": U8_LATTICE})
        r = t.row(0)
        self.assertGreater(staggered, 0.4)
        self.assertAlmostEqual(r["m_staggered"], staggered, delta=1e-10)
        self.assertAlmostEqual(r["mean_local_moment"],
                               np.mean(np.linalg.norm(spin, axis=1)), delta=1e-10)
        self.assertAlmostEqual(r["m_uniform"], np.linalg.norm(spin.mean(axis=0)),
                               delta=1e-10)
        self.assertLessEqual(r["m_uniform"], 1e-8)
        self.assertEqual(r["m_ordering_q"], (0.5, 0.5, 0.0))
        # no charge order: every |dn(Q)| at the floor, so no vector
        charge = np.real(_uhfr_rho(self.u8, 16)[:, 0, 0] + _uhfr_rho(self.u8, 16)[:, 1, 1])
        self.assertAlmostEqual(r["charge_order"], max(
            abs(_fourier(charge - charge.mean(), U8_POSITIONS, (qx, qy, 0)))
            for qx in (0, 0.25, 0.5, 0.75) for qy in (0, 0.25, 0.5, 0.75)
            if (qx, qy) != (0, 0)), delta=1e-10)
        self.assertEqual(t.types["m_ordering_q"], "q")
        self.assertEqual(t.problems, ())

    def test_uhfr_without_options(self):
        spin = _spin(_uhfr_rho(self.u8, 16))
        t = scan([self.u8], observables=S4_COLUMNS)
        r = t.row(0)
        for name in ("m_staggered", "charge_order"):
            self.assertTrue(math.isnan(r[name]), name)
        for name in ("m_ordering_q", "charge_order_q"):
            self.assertIsNone(r[name], name)
        self.assertAlmostEqual(r["m_uniform"], np.linalg.norm(spin.mean(axis=0)),
                               delta=1e-10)
        self.assertAlmostEqual(r["mean_local_moment"],
                               np.mean(np.linalg.norm(spin, axis=1)), delta=1e-10)
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns, p.exception),
                         ("needs_option", "info", FOURIER_COLUMNS, None))
        self.assertIn("pass order_options={'site_positions': ..., "
                      "'lattice_shape': ...}", p.message)
        # one option given: the message names only the other one
        t = scan([self.u8], observables=["charge_order", "m_staggered"],
                 order_options={"lattice_shape": U8_LATTICE})
        (p,) = t.problems
        self.assertEqual(p.columns, ("charge_order", "m_staggered"))
        self.assertIn("pass order_options={'site_positions': ...}", p.message)
        self.assertNotIn("lattice_shape", p.message)

    def test_uhfr_fixed_2sz_oracle(self):
        """The tutorial run fixes 2Sz: only S^z, from the diagonal entries."""
        rho = _uhfr_rho(self.tutorial, 8)
        sz = 0.5 * np.real(rho[:, 0, 0] - rho[:, 1, 1])
        t = scan([self.tutorial], observables=["m_uniform", "mean_local_moment"])
        self.assertAlmostEqual(t.row(0)["mean_local_moment"], np.mean(np.abs(sz)),
                               delta=1e-10)
        self.assertAlmostEqual(t.row(0)["m_uniform"], abs(sz.mean()), delta=1e-10)
        self.assertGreater(np.mean(np.abs(sz)), 0.1)
        self.assertEqual(t.problems, ())


class TestScanOrderUHFk(unittest.TestCase):
    """The order-parameter columns of UHFk runs, against ``green.npz``."""

    @classmethod
    def setUpClass(cls):
        cls.u8 = fixture("uhfk_u8")
        cls.cdw = fixture("uhfk_cdw")

    def test_uhfk_af_oracle(self):
        spin = _spin(_uhfk_rho(self.u8))
        positions = [(j % 2, j // 2, 0) for j in range(4)]
        t = scan([self.u8], observables=S4_COLUMNS)
        r = t.row(0)
        staggered = np.linalg.norm(_fourier(spin, positions, (0.5, 0.5, 0)))
        self.assertGreater(staggered, 0.4)
        self.assertAlmostEqual(r["m_staggered"], staggered, delta=1e-10)
        self.assertAlmostEqual(r["m_uniform"], np.linalg.norm(spin.mean(axis=0)),
                               delta=1e-10)
        self.assertAlmostEqual(r["mean_local_moment"],
                               np.mean(np.linalg.norm(spin, axis=1)), delta=1e-10)
        self.assertEqual(r["m_ordering_q"], (0.5, 0.5, 0.0))
        self.assertEqual(t.problems, ())

    def test_uhfk_cdw_oracle(self):
        rho = _uhfk_rho(self.cdw)
        charge = np.real(rho[:, 0, 0] + rho[:, 1, 1])
        positions = [(j % 2, j // 2, 0) for j in range(4)]
        amplitude = {q: abs(_fourier(charge - charge.mean(), positions, q))
                     for q in ((0.5, 0.0, 0.0), (0.0, 0.5, 0.0), (0.5, 0.5, 0.0))}
        best = max(amplitude, key=amplitude.get)
        self.assertEqual(best, (0.5, 0.5, 0.0))
        self.assertGreater(amplitude[best], 0.9)
        t = scan([self.cdw], observables=S4_COLUMNS)
        r = t.row(0)
        self.assertAlmostEqual(r["charge_order"], amplitude[best], delta=1e-10)
        self.assertEqual(r["charge_order_q"], best)
        self.assertLessEqual(r["m_staggered"], 1e-8)
        # no magnetic order: |M(Q)| is SCF noise near the reader's absolute
        # floor ORDER_FLOOR = 1e-10 (order.py:122, applied in _ordering_vector,
        # order.py:310): None with numpy 2, (0, 0, 0) with numpy 1.26/OpenBLAS
        self.assertIn(r["m_ordering_q"], (None, (0.0, 0.0, 0.0)))
        self.assertLess(r["mean_local_moment"], 1e-8)
        self.assertEqual(t.problems, ())

    def test_q_ranges(self):
        """The order columns keep the readers' range (-1/2, 1/2]: the
        antiferromagnetic point is +1/2 here."""
        t = scan([self.u8, self.cdw], observables=["m_ordering_q", "charge_order_q"])
        seen = [q for name in ("m_ordering_q", "charge_order_q")
                for q in t.columns[name] if q is not None]
        self.assertGreaterEqual(len(seen), 2)
        for q in seen:
            self.assertTrue(all(-0.5 < x <= 0.5 for x in q), q)
        self.assertEqual(t.row(0)["m_ordering_q"], (0.5, 0.5, 0.0))
        self.assertEqual(t.row(1)["charge_order_q"], (0.5, 0.5, 0.0))


class TestScanOrderMore(unittest.TestCase):
    """A one-site cell, and a spin-orbital FLEX run."""

    @classmethod
    def setUpClass(cls):
        cls.fm = fixture("uhfk_fm_axis")
        cls.so_flex = fixture("so_flex")

    def test_uhfk_one_site_cell(self):
        t = scan([self.fm], observables=S4_COLUMNS)
        r = t.row(0)
        self.assertTrue(math.isnan(r["charge_order"]))
        self.assertIsNone(r["charge_order_q"])
        self.assertTrue(math.isnan(r["m_staggered"]))
        self.assertEqual(r["m_ordering_q"], (0.0, 0.0, 0.0))
        sx, sy, sz = _energy_spin(self.fm)
        self.assertAlmostEqual(math.hypot(sx, sy, sz), 2.5, delta=1e-6)
        self.assertAlmostEqual(r["m_uniform"], math.hypot(sx, sy, sz) / 16, delta=1e-6)
        self.assertEqual([(p.kind, p.severity, p.columns) for p in t.problems],
                         [("unavailable", "info", ("m_staggered",)),
                          ("no_q_in_cell", "info", ("charge_order", "charge_order_q"))])
        self.assertIn("cell_shape (1, 1, 1)", t.problems[0].message)

    def test_staggered_severity(self):
        severity = scan_module._staggered_severity
        self.assertEqual(severity((1, 1, 1), (4, 4, 1)), "info")
        self.assertEqual(severity((1, 1, 1), (1, 1, 1)), "info")
        self.assertEqual(severity((2, 2, 1), (1, 1, 1)), "info")
        self.assertEqual(severity((1, 3, 1), (4, 3, 1)), "warning")
        self.assertEqual(severity((3, 3, 1), (3, 3, 1)), "warning")

    def test_flex_m_uniform_oracle(self):
        sx, sy, sz = _energy_spin(self.so_flex)
        self.assertGreater(math.hypot(sx, sy), 0.1)       # a transverse moment
        config = _load_toml(self.so_flex)
        cells = math.prod(config["mode"]["param"]["CellShape"])
        self.assertEqual(cells, 4)
        t = scan([self.so_flex], observables=S4_COLUMNS)
        self.assertAlmostEqual(t.row(0)["m_uniform"], math.hypot(sx, sy, sz) / (1 * cells),
                               delta=1e-12)
        self.assertEqual(dict(t.undefined), {name: (0,) for name in S4_COLUMNS[1:]})
        self.assertEqual(t.problems, ())


class TestScanOrderFlexSpinResolved(unittest.TestCase):
    """FLEX ``m_uniform`` of a run with a spin-resolved (9-column) Transfer:
    not spin-orbital, yet its energy file carries Sx and Sy."""

    @classmethod
    def setUpClass(cls):
        cls.spin9 = fixture("flex_spin9")
        cls.so_flex = fixture("so_flex")

    def test_transverse_moment_used(self):
        from hwave.results import open_run, read_energy
        self.assertFalse(open_run(self.spin9).spin_orbital)
        energy = read_energy(self.spin9)
        self.assertGreater(math.hypot(energy.sx, energy.sy), 0.1)
        cells = math.prod(_load_toml(self.spin9)["mode"]["param"]["CellShape"])
        t = scan([self.spin9, self.so_flex], observables=["m_uniform"])
        self.assertEqual(t.problems, ())
        self.assertAlmostEqual(
            t.row(0)["m_uniform"],
            math.hypot(energy.sx, energy.sy, energy.sz) / (1 * cells), delta=1e-12)
        # the same model as the spin-orbital run: the same moment
        self.assertAlmostEqual(t.row(0)["m_uniform"], t.row(1)["m_uniform"],
                               delta=1e-10)

    def test_one_transverse_component_is_an_error(self):
        import dataclasses as dc
        from hwave.results import read_energy
        real = read_energy(self.spin9)
        with mock.patch.object(scan_module, "read_energy",
                               return_value=dc.replace(real, sy=None)):
            t = scan([self.spin9], observables=["m_uniform"])
        self.assertTrue(math.isnan(t.row(0)["m_uniform"]))
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity), ("error", "error"))
        self.assertTrue(p.message.endswith("has no Sy"), p.message)
        with mock.patch.object(scan_module, "read_energy",
                               return_value=dc.replace(real, sx=None)):
            t = scan([self.spin9], observables=["m_uniform"])
        self.assertTrue(t.problems[0].message.endswith("has no Sx"))
        with mock.patch.object(scan_module, "read_energy",
                               return_value=dc.replace(real, sx=None, sy=None)):
            t = scan([self.so_flex], observables=["m_uniform"])
        self.assertTrue(t.problems[0].message.endswith("has no Sx and Sy"))


class TestScanOrderFlex2(unittest.TestCase):
    """FLEX ``m_uniform`` with two orbitals per cell (a nonzero Sz patched
    into the real energy file's values)."""

    @classmethod
    def setUpClass(cls):
        cls.flex = fixture("flex_2orb_reduced")

    def _scan(self, **kwargs):
        import dataclasses as dc
        from hwave.results import read_energy
        real = read_energy(self.flex)
        self.assertEqual(real.sz, 0.0)
        with mock.patch.object(scan_module, "read_energy",
                               return_value=dc.replace(real, sz=2.0)):
            return scan([self.flex], observables=["m_uniform"], **kwargs)

    def test_flex_site_of_orbital(self):
        cells = math.prod(_load_toml(self.flex)["mode"]["param"]["CellShape"])
        self.assertEqual(cells, 64)
        t = self._scan()
        self.assertAlmostEqual(t.row(0)["m_uniform"], 2.0 / (2 * cells), delta=1e-15)
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns),
                         ("needs_option", "info", ("m_uniform",)))
        self.assertIn("one site per orbital assumed; pass "
                      "order_options={'site_of_orbital': ...}", p.message)
        t = self._scan(order_options={"site_of_orbital": [0, 0]})
        self.assertAlmostEqual(t.row(0)["m_uniform"], 2.0 / (1 * cells), delta=1e-15)
        self.assertEqual(t.problems, ())
        t = self._scan(order_options={"site_of_orbital": [0, 2]})
        self.assertTrue(math.isnan(t.row(0)["m_uniform"]))
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns, p.exception),
                         ("error", "error", ("m_uniform",), "builtins.ValueError"))
        self.assertIn("site_of_orbital", p.message)

    def test_flex_missing_sz(self):
        import dataclasses as dc
        from hwave.results import read_energy
        real = read_energy(self.flex)
        with mock.patch.object(scan_module, "read_energy",
                               return_value=dc.replace(real, sz=None)):
            t = scan([self.flex], observables=["m_uniform", "ncond"])
        self.assertTrue(math.isnan(t.row(0)["m_uniform"]))
        self.assertEqual(t.row(0)["ncond"], real.ncond)
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns), ("error", "error", ("m_uniform",)))
        self.assertIn("Sz", p.message)


class TestScanOrderOptions(unittest.TestCase):
    """``order_options`` routed per mode."""

    @classmethod
    def setUpClass(cls):
        cls.uhfr = fixture("uhfr_u8")
        cls.uhfk = fixture("uhfk_u8")

    def test_order_options_ignored_meta(self):
        t = scan([self.uhfr, self.uhfk], observables=["m_uniform", "m_staggered"],
                 order_options={"lattice_shape": U8_LATTICE, "site_of_orbital": [0]})
        self.assertEqual(dict(t.meta["order_options_ignored"]),
                         {"UHFr": ("site_of_orbital",), "UHFk": ("lattice_shape",)})
        # UHFr took lattice_shape (only site_positions is asked for), UHFk
        # took site_of_orbital (a valid one-site map)
        self.assertEqual([(p.row, p.kind) for p in t.problems], [(0, "needs_option")])
        self.assertNotIn("'lattice_shape'", t.problems[0].message)
        self.assertGreater(t.row(1)["m_staggered"], 0.4)
        # a value a reader refuses is an error of that row's read
        t = scan([self.uhfk], observables=["m_uniform", "m_staggered"],
                 order_options={"site_of_orbital": [1]})
        (p,) = t.problems
        self.assertEqual((p.kind, p.columns), ("error", ("m_uniform", "m_staggered")))


#: the susceptibility columns, in table order
CHI_S_COLUMNS = ("chi_s_max", "chi_s_max_q", "chi_s_min_static")
CHI_C_COLUMNS = ("chi_c_max", "chi_c_max_q", "chi_c_min_static")
CHI_COLUMNS = CHI_S_COLUMNS + CHI_C_COLUMNS
#: the point-group columns of the gap (opt-in; need point_group=)
GAP_COLUMNS = ("gap_symmetry", "gap_symmetry_weight")

#: the 20 documented default columns
DEFAULTS_LITERAL = (
    "scf_status", "scf_converged", "scf_residual", "scf_iterations", "energy_total",
    "ncond", "mu", "m_uniform", "m_staggered", "m_ordering_q", "mean_local_moment",
    "charge_order", "charge_order_q", "lambda", "chi_s_max", "chi_s_max_q",
    "chi_s_min_static", "chi_c_max", "chi_c_max_q", "chi_c_min_static")

#: the reader-cache keys and their dependent columns
CACHE_KEY_TABLE = {
    "scf": ("scf_status", "scf_converged", "scf_residual", "scf_iterations"),
    "energy": ("energy_total", "ncond", "mu", "m_uniform"),
    "flex_sites": ("m_uniform",),
    "order": S4_COLUMNS,
    "spin_charge": CHI_COLUMNS,
    "peak_s": CHI_S_COLUMNS,
    "peak_c": CHI_C_COLUMNS,
    "eigen": ("lambda",),
    "gap": GAP_COLUMNS,
}


def _static_closed_form(toml, U):
    """The static ``chi0 / (1 -+ U chi0)`` of a one-orbital run from its own
    ``chi0q`` (a different reader than the one under test, plus the closed
    formula): ``(spin, charge, q_fractional)``."""
    from hwave.results import density_block, read_chi0q
    sus = read_chi0q(toml)
    x0 = density_block(sus, 0, 0)[sus.freq.static_position].sum(axis=(-2, -1))
    return ((x0 / (1 - U * x0)).real, (x0 / (1 + U * x0)).real,
            np.asarray(sus.q.fractional))


def _assert_chi_oracle(case, row, toml, U):
    spin, charge, q = _static_closed_form(toml, U)
    i, j = int(np.argmax(spin)), int(np.argmax(charge))
    case.assertAlmostEqual(row["chi_s_max"], spin[i], delta=1e-10)
    case.assertEqual(row["chi_s_max_q"], tuple(float(x) for x in q[i]))
    case.assertAlmostEqual(row["chi_s_min_static"], spin.min(), delta=1e-10)
    case.assertAlmostEqual(row["chi_c_max"], charge[j], delta=1e-10)
    case.assertEqual(row["chi_c_max_q"], tuple(float(x) for x in q[j]))
    case.assertAlmostEqual(row["chi_c_min_static"], charge.min(), delta=1e-10)
    for name in ("chi_s_max_q", "chi_c_max_q"):
        case.assertTrue(all(-0.5 <= x < 0.5 for x in row[name]), row[name])
    return spin, charge, q


def _eigen_text(toml, name="eigenvalue.dat"):
    return (Path(toml).parent / "output" / name).read_text()


def _leading_line(text):
    """``float`` of the ``# leading_eigenvalue = <re> <im>`` line."""
    import re
    (match,) = re.findall(r"^# leading_eigenvalue = (\S+)", text, re.M)
    return float(match)


def _value_after(text, title):
    """``float`` of the first line that is not a comment after ``title``."""
    lines = text.splitlines()
    start = lines.index(title)
    for line in lines[start + 1:]:
        if line.strip() and not line.startswith("#"):
            return float(line.split()[0])
    raise AssertionError("no value after " + title)


class TestScanChi(unittest.TestCase):
    """The susceptibility columns of RPA runs below and past the Stoner
    instability."""

    @classmethod
    def setUpClass(cls):
        cls.rpa = fixture("rpa_1orb_reduced")
        cls.unstable = fixture("rpa_1orb_unstable")

    def test_rpa_chi_oracle(self):
        t = scan([self.rpa], observables=CHI_COLUMNS)
        r = t.row(0)
        spin, _, _ = _assert_chi_oracle(self, r, self.rpa, 4.0)
        self.assertGreater(spin.min(), 0)
        self.assertEqual(t.problems, ())
        self.assertEqual(dict(t.undefined), {})
        self.assertEqual({t.types[c] for c in CHI_COLUMNS}, {"float", "q"})
        self.assertEqual(t.types["chi_s_max_q"], "q")

    def test_instability_warning_names_min_q(self):
        t = scan([self.unstable], observables=CHI_COLUMNS)
        r = t.row(0)
        spin, _, q = _assert_chi_oracle(self, r, self.unstable, 6.0)
        self.assertAlmostEqual(r["chi_s_min_static"], -6.0016, delta=1e-4)
        self.assertTrue(math.isfinite(r["chi_s_max"]))
        self.assertAlmostEqual(r["chi_s_max"], 9.019, delta=1e-3)
        (p,) = t.problems
        q_min = tuple(float(x) for x in q[int(np.argmin(spin))])
        self.assertEqual(q_min, (0.0, 0.375, 0.0))
        self.assertEqual((p.row, p.kind, p.severity, p.column, p.columns, p.exception),
                         (0, "instability", "warning", "chi_s_max", CHI_S_COLUMNS, None))
        self.assertIn("q = {}".format(q_min), p.message)
        self.assertIn("static χ_s < 0", p.message)
        self.assertIn("-6.0016", p.message)
        self.assertIn("not a physical peak", p.message)
        html_text = t._repr_html_()
        self.assertIn("instability", html_text)
        self.assertIn("0.375", html_text)

    def test_instability_on_q_column(self):
        t = scan([self.unstable], observables=["chi_s_max_q"])
        (p,) = t.problems
        self.assertEqual((p.kind, p.column, p.columns),
                         ("instability", "chi_s_max_q", ("chi_s_max_q",)))
        self.assertIn("instability", t._repr_html_())
        # the charge channel alone: no instability
        self.assertEqual(scan([self.unstable], observables=CHI_C_COLUMNS).problems, ())

    def test_instability_rule_is_negative_minimum(self):
        """The warning follows chi_peak's rule exactly: a minimum below zero
        (no tolerance), here a charge minimum of -1e-300 patched in."""
        import dataclasses as dc
        from hwave.results import read_spin_charge
        sc = read_spin_charge(self.rpa)
        st = sc.freq.static_position
        for value, expected in ((-1e-300, 1), (0.0, 0)):
            total = np.array(sc.chi_c_total)
            total[st, 3] = value
            with mock.patch.object(scan_module, "read_spin_charge",
                                   return_value=dc.replace(sc, chi_c_total=total)):
                t = scan([self.rpa], observables=["chi_c_min_static"])
            self.assertEqual(len(_of_kind(t, "instability")), expected, value)
            self.assertEqual(t.row(0)["chi_c_min_static"], value)

    def test_chi_legacy_info(self):
        import dataclasses as dc
        from hwave.results import read_spin_charge
        sc = read_spin_charge(self.rpa)
        meta = dict(sc.meta, legacy_notes=[{"marker": "m", "assumed": "a",
                                            "text": "assumed the writer's order"}])
        with mock.patch.object(scan_module, "read_spin_charge",
                               return_value=dc.replace(sc, meta=meta)) as reader:
            t = scan([self.rpa], observables=["chi_c_max", "chi_s_max"], legacy=True)
        reader.assert_called_once_with(mock.ANY, legacy=True)
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns),
                         ("legacy", "info", ("chi_c_max", "chi_s_max")))
        self.assertIn("assumed the writer's order", p.message)

    def test_default_scan_rpa(self):
        t = scan([self.rpa])
        self.assertEqual(t.names, ("path", "mode") + DEFAULTS_LITERAL)
        self.assertEqual(t.row(0)["mode"], "RPA")
        _assert_chi_oracle(self, t.row(0), self.rpa, 4.0)
        self.assertEqual(set(t.undefined), set(DEFAULTS_LITERAL) - set(CHI_COLUMNS))
        self.assertEqual(t.problems, ())


class TestScanChiMore(unittest.TestCase):
    """No static frequency stored, and chiq not written."""

    @classmethod
    def setUpClass(cls):
        cls.nostatic = fixture("rpa_1orb_window_nostatic")
        cls.chi0_only = fixture("rpa_1orb_chi0_only")

    def test_no_static_frequency(self):
        t = scan([self.nostatic], observables=CHI_COLUMNS)
        for name in CHI_COLUMNS:
            value = t.row(0)[name]
            if t.types[name] == "q":
                self.assertIsNone(value)
            else:
                self.assertTrue(math.isnan(value))
        self.assertEqual([(p.kind, p.severity, p.columns, p.exception)
                          for p in t.problems],
                         [("error", "error", CHI_S_COLUMNS, "builtins.ValueError"),
                          ("error", "error", CHI_C_COLUMNS, "builtins.ValueError")])
        self.assertIn("static frequency", t.problems[0].message)

    def test_chiq_not_written(self):
        t = scan([self.chi0_only], observables=CHI_COLUMNS)
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns),
                         ("missing_output", "warning", CHI_COLUMNS))
        self.assertEqual(p.exception, "hwave.results.errors.MissingOutputError")


class TestScanChiFlex(unittest.TestCase):
    """The susceptibility columns of a FLEX run; UHF runs have none."""

    @classmethod
    def setUpClass(cls):
        cls.flex = fixture("flex_1orb_dynamic")
        cls.uhfk = fixture("uhfk_u8")

    def test_flex_chi_oracle(self):
        t = scan([self.flex], observables=CHI_COLUMNS)
        _assert_chi_oracle(self, t.row(0), self.flex, 4.0)
        self.assertEqual(t.problems, ())

    def test_flex_scf_warning_lists_chi(self):
        """The susceptibilities of FLEX, and the pairing eigenvalue solved on
        that FLEX run, come from its loop: the SCF row warning lists them
        (group names lambda, chi_s, chi_c)."""
        from hwave.results.status import ScfStatus
        fake = ScfStatus(status="not_converged", converged=False, residual=1.0,
                         eps=None, iterations=7, iteration_max=7,
                         residual_definition=None, source_kind="print_check",
                         note="", source=None, meta={})
        with mock.patch.object(scan_module, "read_scf_status", return_value=fake):
            t = scan([self.flex], observables=["lambda", "chi_c_max_q", "chi_s_max"])
        (p,) = t.problems
        self.assertEqual((p.kind, p.column, p.columns),
                         ("not_converged", "lambda",
                          ("lambda", "chi_c_max_q", "chi_s_max")))
        self.assertEqual(t.row(0)["lambda"], scan([self.flex],
                                                  observables=["lambda"]).row(0)["lambda"])
        self.assertEqual(scan_module._BUILTINS["lambda"].group, "lambda")
        self.assertEqual(scan_module._BUILTINS["chi_s_max"].group, "chi_s")
        self.assertEqual(scan_module._BUILTINS["chi_c_min_static"].group, "chi_c")

    def test_default_scan_flex(self):
        t = scan([self.flex])
        self.assertEqual(t.names, ("path", "mode") + DEFAULTS_LITERAL)
        r = t.row(0)
        self.assertEqual(r["mode"], "FLEX")
        _assert_chi_oracle(self, r, self.flex, 4.0)
        self.assertTrue(math.isfinite(r["lambda"]))
        self.assertEqual(r["scf_status"], "converged")

    def test_uhf_undefined(self):
        never = mock.Mock(side_effect=AssertionError("read"))
        with mock.patch.object(scan_module, "read_spin_charge", never):
            t = scan([self.uhfk], observables=CHI_COLUMNS)
        never.assert_not_called()
        self.assertEqual(dict(t.undefined), {name: (0,) for name in CHI_COLUMNS})
        self.assertEqual(t.problems, ())


class TestScanChiSu2(unittest.TestCase):
    """The ``su2_broken`` info: a spin-diagonal bubble with a Zeeman field
    (``rpa_zeeman``), none in a spin-orbital run (``so_rpa``)."""

    @classmethod
    def setUpClass(cls):
        cls.zeeman = fixture("rpa_zeeman")
        cls.so_rpa = fixture("so_rpa")

    def test_su2_broken_info(self):
        with self.assertLogs("hwave.results", "WARNING"):
            t = scan([self.zeeman], observables=["chi_c_max"] + list(CHI_S_COLUMNS))
        (p,) = _of_kind(t, "su2_broken")
        self.assertEqual((p.row, p.severity, p.column, p.columns, p.exception),
                         (0, "info", "chi_c_max", ("chi_c_max",) + CHI_S_COLUMNS, None))
        self.assertIn("density_block", p.message)
        self.assertIn("su2_residual = 0.04277", p.message)
        self.assertTrue(math.isfinite(t.row(0)["chi_s_max"]))

    def test_su2_broken_info_reversed_request(self):
        # the same finding, noted once, with the request order reversed
        with self.assertLogs("hwave.results", "WARNING"):
            t = scan([self.zeeman], observables=list(CHI_S_COLUMNS) + ["chi_c_max"])
        (p,) = _of_kind(t, "su2_broken")
        self.assertEqual((p.column, p.columns),
                         ("chi_s_max", CHI_S_COLUMNS + ("chi_c_max",)))

    def test_su2_absent(self):
        t = scan([self.so_rpa], observables=CHI_COLUMNS)
        self.assertEqual(_of_kind(t, "su2_broken"), [])
        self.assertTrue(math.isfinite(t.row(0)["chi_s_max"]))


class TestScanLambda(unittest.TestCase):
    """The leading pairing eigenvalue of static hwave_sc runs."""

    @classmethod
    def setUpClass(cls):
        cls.sc = fixture("sc_static")
        cls.nc = fixture("sc_static_not_converged")

    def test_lambda_oracle(self):
        for toml, name in ((self.sc, "eigenvalue.dat"),
                           (self.sc.parent / "input_triplet.toml",
                            "eigenvalue_triplet.dat")):
            with self.subTest(name):
                oracle = _leading_line(_eigen_text(self.sc, name))
                t = scan([toml], observables=["lambda"] + list(S3_COLUMNS + S4_COLUMNS))
                r = t.row(0)
                self.assertEqual(r["mode"], "RPA")
                self.assertAlmostEqual(r["lambda"] / oracle, 1.0, delta=1e-12)
                self.assertEqual(dict(t.undefined),
                                 {c: (0,) for c in S3_COLUMNS + S4_COLUMNS})
                self.assertEqual(t.problems, ())
        self.assertNotEqual(_leading_line(_eigen_text(self.sc)),
                            _leading_line(_eigen_text(self.sc, "eigenvalue_triplet.dat")))

    def test_lambda_not_converged_nan(self):
        text = _eigen_text(self.nc, "eigenvalue_nc.dat")
        self.assertIn("# eigen_converged = false", text)
        t = scan([self.nc], observables=["lambda"])
        self.assertTrue(math.isnan(t.columns["lambda"][0]))
        self.assertTrue(math.isnan(t.row(0)["lambda"]))
        self.assertTrue(math.isnan(t.to_records()[0]["lambda"]))
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns, p.exception),
                         ("not_converged", "warning", ("lambda",), None))
        self.assertIn("eigenvalue_nc.dat", p.message)

    def test_lambda_undefined_without_table(self):
        never = mock.Mock(side_effect=AssertionError("read"))
        with mock.patch.object(scan_module, "read_pairing_eigenvalues", never):
            t = scan([fixture("uhfk_u8")], observables=["lambda"])
        self.assertEqual(dict(t.undefined), {"lambda": (0,)})
        # [Eliashberg] in another case is not the table
        toml = copy_fixture("sc_static")
        config = _load_toml(toml)
        config["Eliashberg"] = config.pop("eliashberg")
        _write_toml(toml, config)
        with mock.patch.object(scan_module, "read_pairing_eigenvalues", never):
            t = scan([toml], observables=["lambda"])
        never.assert_not_called()
        self.assertEqual(dict(t.undefined), {"lambda": (0,)})
        self.assertEqual(t.problems, ())

    def test_rpa_mode_lambda_not_scf_derived(self):
        """An hwave_sc run on an RPA input: no SCF row warning (the status
        is never read)."""
        never = mock.Mock(side_effect=AssertionError("read"))
        with mock.patch.object(scan_module, "read_scf_status", never):
            t = scan([self.sc], observables=["lambda", "chi_s_max"])
        never.assert_not_called()
        self.assertEqual(t.problems, ())
        self.assertFalse(scan_module._scf_derived(scan_module._BUILTINS["lambda"],
                                                  open_run(self.sc)))

    def test_default_scan_sc(self):
        t = scan([self.sc])
        self.assertEqual(t.names, ("path", "mode") + DEFAULTS_LITERAL)
        r = t.row(0)
        self.assertAlmostEqual(r["lambda"] / _leading_line(_eigen_text(self.sc)), 1.0,
                               delta=1e-12)
        self.assertTrue(math.isfinite(r["chi_s_max"]))
        self.assertEqual(set(t.undefined), set(S3_COLUMNS + S4_COLUMNS))


class TestScanLambdaMore(unittest.TestCase):
    """A legacy eigenvalue file and a dynamic FLEX Eliashberg run."""

    @classmethod
    def setUpClass(cls):
        cls.legacy = fixture("sc_legacy")
        cls.flex = fixture("flex_1orb_dynamic")

    def test_lambda_legacy(self):
        from hwave.results.pairing import LEGACY_EIGEN_NOTE
        t = scan([self.legacy], observables=["lambda"])
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns, p.exception),
                         ("error", "error", ("lambda",),
                          "hwave.results.errors.UnsupportedLayoutError"))
        self.assertTrue(math.isnan(t.row(0)["lambda"]))
        t = scan([self.legacy], observables=["lambda"], legacy=True)
        oracle = _value_after(_eigen_text(self.legacy), "# Iteration eigenvalue")
        self.assertAlmostEqual(oracle, 0.917482619, delta=1e-12)
        self.assertAlmostEqual(t.row(0)["lambda"] / oracle, 1.0, delta=1e-12)
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns, p.exception),
                         ("legacy", "info", ("lambda",), None))
        self.assertIn(LEGACY_EIGEN_NOTE, p.message)

    def test_flex_dynamic_lambda(self):
        oracle = _value_after(_eigen_text(self.flex),
                              "# Dynamic Eliashberg leading eigenvalue")
        t = scan([self.flex], observables=["lambda"])
        self.assertAlmostEqual(t.row(0)["lambda"] / oracle, 1.0, delta=1e-12)
        self.assertEqual(t.problems, ())


class TestScanGapSymmetry(unittest.TestCase):
    """The point-group columns of the gap of hwave_sc runs."""

    @classmethod
    def setUpClass(cls):
        cls.dwave = fixture("sc_1orb_dwave")
        cls.two_orb = fixture("sc_static")

    def test_exports(self):
        import hwave.results as results
        from hwave.results import symmetry
        for name in ("POINT_GROUPS", "GapSymmetry", "decompose", "gap_symmetry",
                     "lattice_point_groups"):
            self.assertIn(name, results.__all__)
            self.assertIs(getattr(results, name), getattr(symmetry, name))
        self.assertEqual(results.POINT_GROUPS, ("C4v", "C6v"))

    def test_column_values(self):
        from hwave.results.symmetry import gap_symmetry
        oracle = gap_symmetry(self.dwave, point_group="C4v")
        t = scan([self.dwave], observables=list(GAP_COLUMNS), point_group="C4v")
        self.assertEqual(t.names, ("path", "mode") + GAP_COLUMNS)
        self.assertEqual(t.types["gap_symmetry"], "str")
        self.assertEqual(t.types["gap_symmetry_weight"], "float")
        r = t.row(0)
        self.assertEqual(r["gap_symmetry"], "B1")
        self.assertAlmostEqual(r["gap_symmetry_weight"], oracle.weights["B1"],
                               delta=1e-12)
        self.assertGreaterEqual(r["gap_symmetry_weight"], 1.0 - 1e-8)
        self.assertEqual(t.meta["point_group"], "C4v")
        self.assertEqual(t.problems, ())
        self.assertEqual(dict(t.undefined), {})
        assert_deep_frozen(t)

    def test_one_call_per_row(self):
        from hwave.results.symmetry import gap_symmetry as real
        spy = mock.Mock(side_effect=real)
        with mock.patch.object(scan_module, "gap_symmetry", spy):
            t = scan([self.dwave, self.dwave], observables=list(GAP_COLUMNS),
                     point_group="C4v")
        self.assertEqual(spy.call_count, 2)
        for call in spy.call_args_list:
            self.assertEqual(call.kwargs, {"point_group": "C4v", "legacy": False,
                                           "lattice_tol": 1e-6})
        self.assertEqual(list(t.columns["gap_symmetry"]), ["B1", "B1"])

    def test_weight_only(self):
        t = scan([self.dwave], observables=["gap_symmetry_weight"], point_group="C4v")
        self.assertEqual(t.names, ("path", "mode", "gap_symmetry_weight"))
        self.assertGreaterEqual(t.row(0)["gap_symmetry_weight"], 1.0 - 1e-8)
        self.assertEqual(t.meta["point_group"], "C4v")
        self.assertEqual(t.problems, ())

    def test_point_group_pairing_rules(self):
        never = mock.Mock(side_effect=AssertionError("opened"))
        missing = "no/such/input.toml"
        cases = (
            dict(observables=["lambda"], point_group="C4v"),
            dict(point_group="C4v"),
            dict(observables=["gap_symmetry"]),
            dict(observables=["gap_symmetry_weight"]),
            dict(observables=list(GAP_COLUMNS), point_group="D4h"),
            dict(observables=list(GAP_COLUMNS), point_group="c4v"),
            dict(observables=list(GAP_COLUMNS), point_group=4),
        )
        with mock.patch.object(scan_module, "_open", never):
            for kwargs in cases:
                with self.subTest(**{k: str(v) for k, v in kwargs.items()}):
                    with self.assertRaises(ValueError) as cm:
                        scan([missing], **kwargs)
                    self.assertIn("point_group", str(cm.exception))
        never.assert_not_called()

    def test_lattice_tol_passed_through(self):
        import inspect
        from hwave.results.symmetry import gap_symmetry as real
        default = inspect.signature(real).parameters["lattice_tol"].default
        t = scan([self.dwave], observables=list(GAP_COLUMNS), point_group="C4v")
        self.assertEqual(t.meta["lattice_tol"], default)
        spy = mock.Mock(side_effect=real)
        with mock.patch.object(scan_module, "gap_symmetry", spy):
            t = scan([self.dwave], observables=["gap_symmetry"], point_group="C4v",
                     lattice_tol=1e-4)
        self.assertEqual(spy.call_args.kwargs["lattice_tol"], 1e-4)
        self.assertEqual(t.meta["lattice_tol"], 1e-4)
        self.assertEqual(t.row(0)["gap_symmetry"], "B1")
        self.assertIsNone(scan([self.dwave], observables=["lambda"])
                          .meta["lattice_tol"])

    def test_lattice_tol_rules(self):
        never = mock.Mock(side_effect=AssertionError("opened"))
        missing = "no/such/input.toml"
        cases = (
            dict(observables=["lambda"], lattice_tol=1e-4),
            dict(lattice_tol=1e-4),
            dict(observables=list(GAP_COLUMNS), point_group="C4v", lattice_tol=0.1),
            dict(observables=list(GAP_COLUMNS), point_group="C4v", lattice_tol=-1),
            dict(observables=list(GAP_COLUMNS), point_group="C4v", lattice_tol=True),
            dict(observables=list(GAP_COLUMNS), point_group="C4v",
                 lattice_tol=float("nan")),
            dict(observables=list(GAP_COLUMNS), point_group="C4v", lattice_tol="1e-4"),
        )
        with mock.patch.object(scan_module, "_open", never):
            for kwargs in cases:
                with self.subTest(**{k: str(v) for k, v in kwargs.items()}):
                    with self.assertRaises(ValueError) as cm:
                        scan([missing], **kwargs)
                    self.assertIn("lattice_tol", str(cm.exception))
        never.assert_not_called()

    def test_lattice_tol_accepts_coarse_geometry(self):
        # a Geometry off by 1e-5 (fewer digits): refused at the default
        # tolerance, accepted with lattice_tol=1e-4
        toml = copy_fixture("sc_1orb_dwave")
        geom = toml.parent / "geom.dat"
        lines = geom.read_text().splitlines()
        row = lines[1].split()
        self.assertEqual([float(x) for x in row], [0.0, 1.0, 0.0])
        lines[1] = "  0.000000000000   1.00001   0.000000000000"
        geom.write_text("\n".join(lines) + "\n")
        t = scan([toml], observables=list(GAP_COLUMNS), point_group="C4v")
        self.assertIsNone(t.row(0)["gap_symmetry"])
        self.assertEqual(t.problems[0].severity, "error")
        t = scan([toml], observables=list(GAP_COLUMNS), point_group="C4v",
                 lattice_tol=1e-4)
        self.assertEqual(t.row(0)["gap_symmetry"], "B1")
        self.assertEqual(t.problems, ())

    def test_defaults_exclude_gap(self):
        from hwave.results import DEFAULT_OBSERVABLES
        t = scan([self.dwave])
        self.assertEqual(t.names, ("path", "mode") + DEFAULT_OBSERVABLES)
        for name in GAP_COLUMNS:
            self.assertNotIn(name, t.names)
            self.assertNotIn(name, DEFAULT_OBSERVABLES)
        self.assertIsNone(t.meta["point_group"])

    def test_unsupported_row(self):
        t = scan([self.two_orb], observables=list(GAP_COLUMNS), point_group="C4v")
        r = t.row(0)
        self.assertIsNone(r["gap_symmetry"])
        self.assertTrue(math.isnan(r["gap_symmetry_weight"]))
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.column, p.columns, p.exception),
                         ("error", "error", "gap_symmetry", GAP_COLUMNS,
                          "hwave.results.errors.UnsupportedLayoutError"))
        self.assertIn("orbitals", p.message)
        with self.assertRaises(UnsupportedLayoutError):
            scan([self.two_orb], observables=list(GAP_COLUMNS), point_group="C4v",
                 strict=True)

    def test_unsupported_row_strict_same_object(self):
        exc = UnsupportedLayoutError("x", path=self.two_orb, hint="h")
        with mock.patch.object(scan_module, "gap_symmetry", side_effect=exc):
            with self.assertRaises(UnsupportedLayoutError) as cm:
                scan([self.two_orb], observables=list(GAP_COLUMNS),
                     point_group="C4v", strict=True)
        self.assertIs(cm.exception, exc)

    def test_missing_output(self):
        toml = copy_fixture("sc_1orb_dwave")
        for path in toml.parent.rglob("gap*.dat"):
            path.unlink()
        t = scan([toml], observables=["gap_symmetry_weight", "gap_symmetry"],
                 point_group="C4v")
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns),
                         ("missing_output", "warning",
                          ("gap_symmetry_weight", "gap_symmetry")))

    def test_not_converged_warning(self):
        from hwave.results.symmetry import gap_symmetry as real
        result = real(self.dwave, point_group="C4v")
        unconverged = dataclasses.replace(result, converged=False)
        with mock.patch.object(scan_module, "gap_symmetry", return_value=unconverged):
            t = scan([self.dwave], observables=["lambda"] + list(GAP_COLUMNS),
                     point_group="C4v")
        r = t.row(0)
        self.assertEqual(r["gap_symmetry"], "B1")
        self.assertEqual(r["gap_symmetry_weight"], result.weights["B1"])
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns, p.exception),
                         ("not_converged", "warning", GAP_COLUMNS, None))
        t = scan([self.dwave], observables=["gap_symmetry_weight"], point_group="C4v")
        self.assertEqual(t.problems, ())

    def test_legacy_forwarded(self):
        from hwave.results.symmetry import gap_symmetry as real
        result = real(self.dwave, point_group="C4v")
        spy = mock.Mock(return_value=result)
        with mock.patch.object(scan_module, "gap_symmetry", spy):
            t = scan([self.dwave], observables=["gap_symmetry"], point_group="C4v",
                     legacy=True)
        spy.assert_called_once()
        self.assertIs(spy.call_args.kwargs["legacy"], True)
        self.assertIs(t.meta["legacy"], True)


class TestScanGapSymmetryMore(unittest.TestCase):
    """The point-group columns on runs without ``[eliashberg]``, and on a
    dynamic FLEX run."""

    @classmethod
    def setUpClass(cls):
        cls.uhfk = fixture("uhfk_u8")
        cls.flex = fixture("flex_1orb_dynamic")

    def test_undefined_without_table(self):
        never = mock.Mock(side_effect=AssertionError("read"))
        with mock.patch.object(scan_module, "gap_symmetry", never):
            t = scan([self.uhfk], observables=list(GAP_COLUMNS), point_group="C4v")
        never.assert_not_called()
        self.assertEqual(dict(t.undefined), {c: (0,) for c in GAP_COLUMNS})
        self.assertEqual(t.problems, ())

    def test_config_free_needs_input(self):
        free = open_output(self.uhfk.parent / "output" / "energy.dat")
        never = mock.Mock(side_effect=AssertionError("read"))
        with mock.patch.object(scan_module, "gap_symmetry", never):
            t = scan([free], observables=list(GAP_COLUMNS), point_group="C4v")
        never.assert_not_called()
        self.assertNotIn("gap_symmetry", t.undefined)
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns),
                         ("needs_input", "info", GAP_COLUMNS))

    def test_flex_dynamic(self):
        from hwave.results.symmetry import gap_symmetry
        oracle = gap_symmetry(self.flex, point_group="C4v")
        t = scan([self.flex], observables=list(GAP_COLUMNS), point_group="C4v")
        r = t.row(0)
        self.assertEqual(r["gap_symmetry"], oracle.dominant)
        self.assertAlmostEqual(r["gap_symmetry_weight"],
                               oracle.weights[oracle.dominant], delta=1e-12)
        self.assertEqual(t.problems, ())

    def test_flex_scf_warning_covers_gap(self):
        """The gap of a FLEX run is computed on the FLEX run's last iterate,
        as the pairing eigenvalue: an unconverged FLEX SCF warns on it."""
        self.assertTrue(scan_module._scf_derived(
            scan_module._BUILTINS["gap_symmetry"], open_run(self.flex)))
        self.assertFalse(scan_module._scf_derived(
            scan_module._BUILTINS["gap_symmetry"], open_run(fixture("sc_1orb_dwave"))))


class TestScanDefaults(unittest.TestCase):
    """The public column set."""

    @classmethod
    def setUpClass(cls):
        cls.uhfk = fixture("uhfk_u8")

    def test_defaults_literal(self):
        import inspect
        from hwave.results import DEFAULT_OBSERVABLES, OBSERVABLES
        self.assertIs(type(DEFAULT_OBSERVABLES), tuple)
        self.assertEqual(DEFAULT_OBSERVABLES, DEFAULTS_LITERAL)
        self.assertEqual(len(DEFAULT_OBSERVABLES), 20)
        self.assertEqual(tuple(OBSERVABLES)[:20], DEFAULT_OBSERVABLES)
        self.assertEqual(tuple(OBSERVABLES)[20:], GAP_COLUMNS)
        self.assertEqual((OBSERVABLES["gap_symmetry"], OBSERVABLES["gap_symmetry_weight"]),
                         ("str", "float"))
        with self.assertRaises(TypeError):
            OBSERVABLES["x"] = 1
        self.assertIsInstance(OBSERVABLES, MappingProxyType)
        self.assertIs(inspect.signature(scan).parameters["observables"].default,
                      DEFAULT_OBSERVABLES)
        for name in DEFAULT_OBSERVABLES:
            self.assertIn(name, scan_module._BUILTINS)
            self.assertEqual(OBSERVABLES[name], scan_module._BUILTINS[name].type)
        self.assertEqual(tuple(scan_module._BUILTINS)[:20], DEFAULT_OBSERVABLES)

    def test_cache_key_table(self):
        builtins = scan_module._BUILTINS
        dependents = set().union(*CACHE_KEY_TABLE.values())
        self.assertEqual(dependents, set(builtins))
        for name, builtin in builtins.items():
            keys = builtin.keys
            if isinstance(keys, Mapping):
                used = set().union(*(set(v) for v in keys.values()))
            else:
                used = set(keys)
            with self.subTest(name):
                self.assertEqual(used, {k for k, cols in CACHE_KEY_TABLE.items()
                                        if name in cols})

    def test_default_scan_uhfk(self):
        t = scan([self.uhfk])
        self.assertEqual(t.names, ("path", "mode") + DEFAULTS_LITERAL)
        self.assertEqual(len(t.names), 22)
        for name in CHI_COLUMNS + ("lambda",):
            self.assertEqual(t.undefined[name], (0,))
        self.assertEqual(t.row(0)["scf_status"], "converged")
        self.assertAlmostEqual(t.row(0)["m_staggered"], 0.4474, delta=1e-4)

    def test_config_free_lambda(self):
        free = open_output(self.uhfk.parent / "output" / "energy.dat")
        t = scan([free], observables=["lambda", "ncond"])
        self.assertTrue(math.isnan(t.row(0)["lambda"]))
        self.assertNotIn("lambda", t.undefined)
        (p,) = t.problems
        self.assertEqual((p.kind, p.severity, p.columns),
                         ("needs_input", "info", ("lambda",)))


class TestScanDocs(unittest.TestCase):
    """The examples of docs/*/source/howtouse/results_scan.rst, run as
    written, in a directory holding ``sweep/``: two copies of the
    ``sc_static`` tree, one with both inputs and one with ``input.toml``
    only (three runs)."""

    @classmethod
    def setUpClass(cls):
        tree = fixture("sc_static").parent
        cls.cwd = Path(tempfile.mkdtemp(prefix="scan-docs-"))
        shutil.copytree(tree, cls.cwd / "sweep" / "a")
        shutil.copytree(tree, cls.cwd / "sweep" / "b")
        (cls.cwd / "sweep" / "b" / "input_triplet.toml").unlink()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.cwd, ignore_errors=True)

    def setUp(self):
        here = os.getcwd()
        os.chdir(self.cwd)
        self.addCleanup(os.chdir, here)

    def test_docs_example(self):
        import hwave.results as hr

        table = hr.scan(hr.find_runs("sweep"), params=["T", "filling"],
                        observables=["lambda", "chi_s_max", "chi_s_max_q"])
        records = table.to_records()
        self.assertEqual(len(records), 3)
        self.assertEqual(table.problems, ())
        for record in records:
            self.assertEqual(record["T"], 0.1)
            self.assertEqual(record["filling"], 0.75)
            self.assertTrue(math.isfinite(record["lambda"]))
            self.assertTrue(math.isfinite(record["chi_s_max"]))
            self.assertEqual(len(record["chi_s_max_q"]), 3)
        self.assertEqual(table.types["T"], "float")
        # the singlet input of copy a is the record shown on the page
        self.assertAlmostEqual(records[0]["lambda"], 0.722338557, delta=1e-9)
        self.assertAlmostEqual(records[0]["chi_s_max"], 3.63008476, delta=1e-8)
        self.assertEqual(records[0]["chi_s_max_q"], (-0.5, 0.0, 0.0))

    def test_docs_custom_observable(self):
        import hwave.results as hr

        def onsite_u(run):
            """The CoulombIntra value of orbital 1 at R = 0 (the interaction
            file of a UHFk, RPA or FLEX input)."""
            files = run.config["file"]["input"]["interaction"]
            path = run.root / files.get("path_to_input", "") / files["CoulombIntra"]
            for line in path.read_text().splitlines():
                words = line.split()
                if len(words) == 7 and words[:5] == ["0", "0", "0", "1", "1"]:
                    return float(words[5])
            raise ValueError("no on-site entry of orbital 1 in {}".format(path))

        table = hr.scan(hr.find_runs("sweep"), params=["T", "filling"],
                        observables=["lambda", ("U_intra", "float", onsite_u)])
        self.assertEqual(list(table.columns["U_intra"]), [0.4, 0.4, 0.4])
        self.assertEqual(table.problems, ())

    def test_docs_wrap(self):
        def wrap(q):
            """q in [-1/2, 1/2) on every axis."""
            return tuple(float(x) for x in np.mod(np.add(q, 0.5), 1.0) - 0.5)

        self.assertTrue(wrap((0.5, 0.5, 0.0)) == wrap((-0.5, -0.5, 0.0)))
        self.assertEqual(wrap((0.5, 0.5, 0.0)), (-0.5, -0.5, 0.0))

    def test_docs_problems_and_missing(self):
        import hwave.results as hr

        targets = list(hr.find_runs("sweep")) + [fixture("sc_static_not_converged")]
        table = hr.scan(targets, observables=["lambda"])
        lam = [p for p in table.problems if "lambda" in p.columns]
        bad = [p for p in table.problems if p.severity != "info"]
        self.assertEqual([(p.row, p.kind) for p in lam], [(3, "not_converged")])
        self.assertEqual(bad, lam)

        import math

        def present(value):
            return value is not None and not (isinstance(value, float)
                                              and math.isnan(value))

        rows = [r for r in table.to_records() if present(r["lambda"])]
        self.assertEqual(len(rows), 3)
        with self.assertRaises(ValueError):
            table.columns["lambda"][0] = 1.0
        self.assertNotEqual(table, hr.scan(hr.find_runs("sweep"), observables=[]))

    def test_docs_flex_site_of_orbital(self):
        import hwave.results as hr

        flex = fixture("flex_2orb_reduced").parent
        shutil.copytree(flex, self.cwd / "flex_sweep" / "a", dirs_exist_ok=True)
        table = hr.scan(hr.find_runs("flex_sweep"), observables=["m_uniform"],
                        order_options={"site_of_orbital": [0, 0]})
        self.assertEqual(len(table), 1)
        self.assertEqual(table.problems, ())
        self.assertTrue(math.isfinite(table.row(0)["m_uniform"]))


def _raise(exc):
    raise exc


class TestScanRobustness(unittest.TestCase):
    """Failures of parameters, of opening and of damaged files; exact
    object cells; message texts; the canonical problem order."""

    @classmethod
    def setUpClass(cls):
        cls.uhfk = fixture("uhfk_u8")
        cls.uhfk_nc = fixture("uhfk_u8_not_converged")
        cls.rpa = fixture("rpa_1orb_reduced")

    def test_param_failure_recorded(self):
        from hwave.results.run import Run
        real = Run.param
        errors = {"bad": ValueError("bad value"), "gone": ResultsError("gone"),
                  "free": MissingConfigError("no input")}

        def param(run, name, *args):
            if name in errors:
                raise errors[name]
            return real(run, name, *args)
        with mock.patch.object(Run, "param", param):
            t = scan([self.uhfk], observables=[], params=["T", "bad", "gone", "free"])
            self.assertEqual(
                [(p.row, p.columns, p.kind, p.severity, p.exception)
                 for p in t.problems],
                [(0, ("bad",), "error", "error", "builtins.ValueError"),
                 (0, ("gone",), "error", "error", "hwave.results.errors.ResultsError"),
                 (0, ("free",), "needs_input", "info",
                  "hwave.results.errors.MissingConfigError")])
            for name in ("bad", "gone", "free"):
                self.assertIsNone(t.row(0)[name])
            self.assertIsNotNone(t.row(0)["T"])
            with self.assertRaises(ValueError) as cm:
                scan([self.uhfk], observables=[], params=["bad"], strict=True)
            self.assertIs(cm.exception, errors["bad"])
            errors["bug"] = TypeError("bug")
            with self.assertRaises(TypeError):
                scan([self.uhfk], observables=[], params=["bug"])

    def test_open_value_error_is_a_failed_row(self):
        boom = ValueError("embedded null byte")
        with mock.patch.object(scan_module, "_open", side_effect=boom):
            t = scan(["x.toml"], observables=["ncond"], params=["T"])
            (p,) = t.problems
            self.assertEqual((p.row, p.columns, p.kind, p.exception),
                             (0, (), "error", "builtins.ValueError"))
            self.assertEqual(t.row(0)["path"], "x.toml")
            with self.assertRaises(ValueError) as cm:
                scan(["x.toml"], observables=[], strict=True)
            self.assertIs(cm.exception, boom)
        # the real opener: a null byte and bytes that are not UTF-8
        bad = Path(tempfile.mkdtemp(prefix="hwave-scan-")) / "bad.toml"
        self.addCleanup(shutil.rmtree, bad.parent, ignore_errors=True)
        bad.write_bytes(b'[mode]\nmode = "UHFk\xff"\n')
        t = scan(["a\0b.toml", bad], observables=[])
        self.assertEqual([(p.row, p.kind) for p in t.problems],
                         [(0, "error"), (1, "error")])

    def test_damaged_file_in_builtin_reader(self):
        import zipfile
        for exc in (OSError("I/O error"), EOFError("No data left in file"),
                    zipfile.BadZipFile("bad zip"), np.linalg.LinAlgError("singular")):
            with self.subTest(exc=type(exc).__name__):
                with mock.patch.object(scan_module, "read_energy", side_effect=exc):
                    t = scan([self.uhfk], observables=["ncond", "mu", "scf_status"])
                    (p,) = t.problems
                    self.assertEqual((p.columns, p.kind, p.severity, p.exception),
                                     (("ncond", "mu"), "error", "error",
                                      _exception_name(exc)))
                    self.assertTrue(math.isnan(t.row(0)["ncond"]))
                    self.assertEqual(t.row(0)["scf_status"], "converged")
                    with self.assertRaises(type(exc)) as cm:
                        scan([self.uhfk], observables=["ncond"], strict=True)
                    self.assertIs(cm.exception, exc)
        # a custom callable's OSError still propagates
        gone = OSError("custom")
        with self.assertRaises(OSError) as cm:
            scan([self.uhfk], observables=[("c", "float", lambda run: _raise(gone))])
        self.assertIs(cm.exception, gone)

    def test_unconvertible_pathlike_target(self):
        boom = ValueError("bad path")

        class BadPath:
            def __fspath__(self):
                raise boom

            def __repr__(self):
                return "BadPath()"
        t = scan([BadPath()], observables=["ncond"])
        self.assertEqual(len(t), 1)
        self.assertEqual(t.row(0)["path"], "BadPath()")
        (p,) = t.problems
        self.assertEqual((p.row, p.columns, p.kind, p.exception),
                         (0, (), "error", "builtins.ValueError"))
        with self.assertRaises(ValueError) as cm:
            scan([BadPath()], observables=[], strict=True)
        self.assertIs(cm.exception, boom)

    def test_bugs_in_builtin_reader_propagate(self):
        for exc in (AttributeError("attr"), TypeError("type")):
            with self.subTest(exc=type(exc).__name__):
                with mock.patch.object(scan_module, "read_energy", side_effect=exc):
                    with self.assertRaises(type(exc)) as cm:
                        scan([self.uhfk], observables=["ncond", "scf_status"])
                self.assertIs(cm.exception, exc)

    def test_problem_order_with_parameter_mismatches(self):
        targets = [self.rpa, self.uhfk, self.rpa]
        t = scan(targets, params=[("T", "int"), ("CellShape", "str")],
                 observables=[("c", "int", _fixed(True))])
        self.assertEqual([(p.row, p.column) for p in t.problems],
                         [(r, c) for r in range(3) for c in ("T", "CellShape", "c")])

    def test_scf_warning_on_config_free_run(self):
        free = open_output(self.uhfk_nc.parent / "output" / "energy.dat")
        self.assertTrue(free.config_free)
        t = scan([free], observables=["chi_s_max", "lambda", "ncond"])
        self.assertEqual([(p.kind, p.columns) for p in t.problems],
                         [("needs_input", ("chi_s_max", "lambda")),
                          ("not_converged", ("ncond",))])

    def test_scf_only_warning_text(self):
        t = scan([self.uhfk_nc], observables=["scf_status", "scf_iterations"])
        (p,) = t.problems
        self.assertEqual((p.kind, p.columns),
                         ("not_converged", ("scf_status", "scf_iterations")))
        self.assertNotIn("other values", p.message)
        self.assertRegex(p.message, r"^SCF not_converged after \d+ steps$")

    def test_exact_object_cells(self):
        class MyFraction(Fraction):
            pass

        class MyDate(datetime.date):
            pass

        class MyTz(datetime.tzinfo):
            def utcoffset(self, dt):
                return datetime.timedelta(0)

        utc = datetime.datetime(2026, 1, 1, tzinfo=datetime.timezone.utc)
        self.assertIs(_check_value("object", utc), utc)
        clock = datetime.time(1, 2, tzinfo=datetime.timezone(datetime.timedelta(hours=9)))
        self.assertIs(_check_value("object", clock), clock)
        for value, text in ((MyFraction(1, 2), "subclass of Fraction"),
                            (MyDate(2026, 1, 1), "subclass of date"),
                            (datetime.datetime(2026, 1, 1, tzinfo=MyTz()),
                             "not a datetime.timezone"),
                            (datetime.time(1, tzinfo=MyTz()), "not a datetime.timezone"),
                            ([1, MyFraction(1, 3)], "subclass of Fraction")):
            with self.subTest(value=value):
                with self.assertRaisesRegex(_TypeMismatch, text):
                    _check_value("object", value)

    def test_note_formats_tolerate_missing_fields(self):
        import dataclasses as dc
        from hwave.results import read_spin_charge
        sc = read_spin_charge(self.rpa)
        odd = dc.replace(sc, su2_residual=None, meta=dict(sc.meta, su2_note="differ"))
        with mock.patch.object(scan_module, "read_spin_charge", return_value=odd):
            t = scan([self.rpa], observables=["chi_s_max"])
        (p,) = t.problems
        self.assertEqual(p.kind, "su2_broken")
        self.assertIn("su2_residual = unknown", p.message)
        sc_toml = fixture("sc_static")
        from hwave.results import read_pairing_eigenvalues
        ev = read_pairing_eigenvalues(sc_toml)
        with mock.patch.object(scan_module, "read_pairing_eigenvalues",
                               return_value=dc.replace(ev, meta={})):
            t = scan([sc_toml], observables=["lambda"])
        self.assertEqual(t.problems, ())
        self.assertEqual(t.row(0)["lambda"], ev.leading)


def _exception_name(exc):
    return "{}.{}".format(type(exc).__module__, type(exc).__qualname__)

if __name__ == "__main__":
    unittest.main()
