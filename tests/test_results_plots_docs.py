"""The plotting page and the scan-table part of the export page of the manual
(EN and JA) against the code, and the worked example of
docs/tutorial/results: the optional-package table gives the range of the
``plot`` extra, every plot function has its section, the table of built-in
units equals ``_BUILTIN_UNITS``, the example inputs equal the fixture
``sc_1orb_dwave`` (only T changed), and the analysis script runs on that
fixture."""
import importlib.util
import json
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import tomli

from hwave.results import ScanTable, _optional
from hwave.results._scan_export import _BUILTIN_UNITS

from tests.results_extras import need
from tests.results_fixtures import copy_fixture, fixture
from tests.test_results_export_docs import _dotted, _list_table_rows, _row_text

_ROOT = Path(__file__).resolve().parent.parent
_HOWTO = {lang: _ROOT / "docs" / lang / "source" / "howtouse" for lang in ("en", "ja")}
PLOT_PAGES = {lang: d / "results_plots.rst" for lang, d in _HOWTO.items()}
EXPORT_PAGES = {lang: d / "results_export.rst" for lang, d in _HOWTO.items()}
EXAMPLE = _ROOT / "docs" / "tutorial" / "results"

PLOT_FUNCTIONS = ("plot_bands", "plot_chi_q", "plot_order", "plot_gap", "plot_scan")
MODEL_FILES = ("geom.dat", "transfer.dat", "coulombintra.dat")
TEMPERATURES = {"T_0.25": 0.25, "T_0.30": 0.3, "T_0.35": 0.35}

#: the label in front of the table of built-in units
_UNITS_LABEL = ".. _results_export_scan_units:"
#: the text of a unit cell that means "no unit"
_NO_UNIT = {"en": "none", "ja": "なし"}


def _headings(text):
    """The section titles of an rst text (a line followed by an underline of
    = or - at least as long)."""
    lines = text.splitlines()
    return [line for line, under in zip(lines, lines[1:])
            if line.strip() and re.fullmatch(r"(=+|-+)", under)
            and len(under) >= len(line)]


def _cells(text, start):
    """The rows (lists of cells) of the first list-table after ``start``,
    header row excluded; an empty cell is ''."""
    lines = text[start:].splitlines()
    begin = next(i for i, line in enumerate(lines) if line.startswith(".. list-table::"))
    rows = []
    for line in lines[begin + 1:]:
        if line and not line.startswith(" "):
            break
        first = re.match(r"^   \* -(.*)$", line)
        other = re.match(r"^     -(.*)$", line)
        if first:
            rows.append([first.group(1).strip()])
        elif other:
            rows[-1].append(other.group(1).strip())
    return rows[1:]


def _load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class TestPlotDocs(unittest.TestCase):

    def test_optional_package_ranges_plot(self):
        self.assertEqual(_optional.EXTRAS["plot"], ("matplotlib",))
        for lang, page in PLOT_PAGES.items():
            text = page.read_text(encoding="utf-8")
            for name in _optional.EXTRAS["plot"]:
                with self.subTest(lang=lang, package=name):
                    row = _row_text(text, name)
                    self.assertIsNotNone(row, "no row for " + name)
                    versions = row.splitlines()[0]
                    self.assertIn("≥ " + _dotted(_optional.FLOORS[name]), versions)
                    self.assertIn("< " + _dotted(_optional.CAPS[name]), versions)

    def test_function_sections(self):
        for lang, page in PLOT_PAGES.items():
            titles = _headings(page.read_text(encoding="utf-8"))
            found = [name for title in titles for name in PLOT_FUNCTIONS
                     if title.startswith("``{}``".format(name))]
            with self.subTest(lang=lang):
                self.assertEqual(tuple(found), PLOT_FUNCTIONS)

    def test_scan_units_table(self):
        for lang, page in EXPORT_PAGES.items():
            text = page.read_text(encoding="utf-8")
            with self.subTest(lang=lang):
                self.assertEqual(text.count(_UNITS_LABEL), 1)
                table = {}
                for name, unit, q_range in _cells(text, text.index(_UNITS_LABEL)):
                    key = re.fullmatch(r"``([a-z0-9_]+)``", name).group(1)
                    self.assertNotIn(key, table)
                    table[key] = (
                        None if unit == _NO_UNIT[lang]
                        else re.fullmatch(r"``([a-z_]+)``", unit).group(1),
                        re.fullmatch(r"``(.+)``", q_range).group(1) if q_range else None)
                self.assertEqual(table, _BUILTIN_UNITS)
                self.assertEqual(list(table), list(_BUILTIN_UNITS))


class TestWorkedExample(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("sc_1orb_dwave")         # built once per session

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def test_example_inputs_match_fixture(self):
        for name in MODEL_FILES:
            with self.subTest(file=name):
                self.assertEqual((EXAMPLE / name).read_bytes(),
                                 (self.toml.parent / name).read_bytes())
        with open(self.toml, "rb") as f:
            expected = tomli.load(f)
        self.assertIn("log", expected)
        del expected["log"]
        dest = self.tmp / "runs"
        subprocess.run([sys.executable, "-I", str(EXAMPLE / "make_runs.py"),
                        "--write-only", "--dest", str(dest)],
                       check=True, capture_output=True, cwd=self.tmp)
        self.assertEqual(sorted(p.name for p in dest.iterdir()), sorted(TEMPERATURES))
        for run, T in TEMPERATURES.items():
            with self.subTest(run=run):
                with open(dest / run / "input.toml", "rb") as f:
                    config = tomli.load(f)
                self.assertEqual(config["mode"]["param"]["T"], T)
                config["mode"]["param"]["T"] = expected["mode"]["param"]["T"]
                self.assertEqual(config, expected)
                self.assertEqual(sorted(p.name for p in (dest / run).iterdir()),
                                 sorted(MODEL_FILES + ("input.toml",)))
                for name in MODEL_FILES:
                    self.assertEqual((dest / run / name).read_bytes(),
                                     (EXAMPLE / name).read_bytes())

    @staticmethod
    def t_table(values):
        """A scan table with the float column T (NaN where missing)."""
        return ScanTable(names=("path", "T"),
                         columns={"path": np.array(["r{}".format(i) for i in
                                                    range(len(values))], dtype=object),
                                  "T": np.array(values, dtype=np.float64)},
                         types={"path": "str", "T": "float"}, problems=(),
                         undefined={}, meta={})

    def test_example_lowest_T(self):
        analyse = _load_module(EXAMPLE / "analyse.py", "hwave_example_analyse")
        # a float column holds NaN for a missing T (a run that could not be
        # read): the first row missing, the lowest valid T later
        for values, expected in (([np.nan, 0.35, 0.25, np.nan, 0.30], 2),
                                 ([0.30, np.nan, 0.25], 2),
                                 ([0.25], 0)):
            with self.subTest(values=values):
                self.assertEqual(analyse.lowest_T_row(self.t_table(values)), expected)
        for values in ([np.nan, np.nan], []):
            with self.subTest(values=values):
                with self.assertRaisesRegex(SystemExit, "no run of the scan has a "
                                                        "temperature T"):
                    analyse.lowest_T_row(self.t_table(values))

    def test_example_no_readable_T(self):
        # a real scan by the script whose targets hold no readable T: an input
        # that cannot be opened, and a run whose T is a text. The T column
        # stays a float column (NaN there), and the script stops with its
        # message. (A run whose input has no T gets the solver default.)
        analyse = _load_module(EXAMPLE / "analyse.py", "hwave_example_analyse")
        run = self.tmp / "T_text"
        run.mkdir()
        for name in MODEL_FILES:
            shutil.copyfile(EXAMPLE / name, run / name)
        text = self.toml.read_text(encoding="utf-8")
        text, count = re.subn(r"(?m)^(\s*)T\s*=.*$", r'\1T = "warm"', text)
        self.assertEqual(count, 1)
        (run / "input.toml").write_text(text, encoding="utf-8")
        with open(run / "input.toml", "rb") as f:
            self.assertEqual(tomli.load(f)["mode"]["param"]["T"], "warm")
        missing = self.tmp / "missing" / "input.toml"
        for targets in ([missing], [missing, run / "input.toml"]):
            with self.subTest(targets=[str(t) for t in targets]):
                table = analyse.scan_runs(targets)
                self.assertEqual(table.types["T"], "float")
                self.assertTrue(np.all(np.isnan(table.columns["T"])))
                with self.assertRaisesRegex(SystemExit, "^no run of the scan has a "
                                                        "temperature T"):
                    analyse.lowest_T_row(table)

    def test_example_lowest_T_none(self):
        # robust also to a T column of another type (None where missing)
        analyse = _load_module(EXAMPLE / "analyse.py", "hwave_example_analyse")
        table = ScanTable(names=("path", "T"),
                          columns={"path": np.array(["a", "b", "c"], dtype=object),
                                   "T": np.array([None, 0.3, None], dtype=object)},
                          types={"path": "str", "T": "object"}, problems=(),
                          undefined={}, meta={})
        self.assertEqual(analyse.lowest_T_row(table), 1)

    def test_example_needs_matplotlib(self):
        # without matplotlib the script stops with the install hint, before
        # it creates or scans anything
        analyse = _load_module(EXAMPLE / "analyse.py", "hwave_example_analyse")
        out = self.tmp / "out"
        with mock.patch.dict(sys.modules, {"matplotlib": None,
                                           "matplotlib.pyplot": None}):
            with self.assertRaisesRegex(SystemExit, r'pip install "hwave\[plot\]"'):
                analyse.main([self.tmp / "missing" / "input.toml"], out)
        self.assertFalse(out.exists())

    def test_example_runs_dest(self):
        # runs written with make_runs.py --dest DIR are found with --runs DIR
        analyse = _load_module(EXAMPLE / "analyse.py", "hwave_example_analyse")
        dest = self.tmp / "elsewhere"
        subprocess.run([sys.executable, "-I", str(EXAMPLE / "make_runs.py"),
                        "--write-only", "--dest", str(dest)],
                       check=True, capture_output=True, cwd=self.tmp)
        args = analyse.parse_args(["--runs", str(dest), str(self.tmp / "out")])
        self.assertEqual(Path(args.runs), dest)
        self.assertEqual(Path(args.out_dir), self.tmp / "out")
        self.assertEqual(analyse.find_runs(args.runs),
                         [dest / run / "input.toml" for run in sorted(TEMPERATURES)])
        # the defaults: the runs next to the script, the output "analysis"
        args = analyse.parse_args([])
        self.assertEqual(Path(args.runs), EXAMPLE)
        self.assertEqual(args.out_dir, "analysis")
        with self.assertRaisesRegex(SystemExit, r"no run under .*empty: call python "
                                                r"make_runs\.py --dest"):
            analyse.find_runs(self.tmp / "empty")

    def test_example_analysis(self):
        need(self, "plot")
        analyse = _load_module(EXAMPLE / "analyse.py", "hwave_example_analyse")
        out = self.tmp / "analysis"
        written = analyse.main([copy_fixture("sc_1orb_dwave")], out)
        scan_meta = json.loads((out / "scan" / "metadata.json").read_text(encoding="utf-8"))
        self.assertEqual(scan_meta["content"], "scan")
        self.assertEqual(scan_meta["scan"]["rows"], 1)
        run_meta = json.loads((out / "run_lowest_T" / "metadata.json")
                              .read_text(encoding="utf-8"))
        self.assertEqual(run_meta["content"], "run")
        self.assertEqual(run_meta["entries"]["gap_symmetry"]["fields"]["dominant"], "B1")
        for key in ("gap", "lambda"):
            with self.subTest(png=key):
                data = Path(written[key]).read_bytes()
                self.assertTrue(data.startswith(b"\x89PNG\r\n\x1a\n"))
                self.assertGreater(len(data), 1000)


if __name__ == "__main__":
    unittest.main()
