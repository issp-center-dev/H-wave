"""Tests of the optional dependencies of ``hwave.results``
(``hwave.results._optional``), of the test guard ``tests/results_extras.py``
and of the requirement script ``tests/_extras_requirements.py``.

"Without the extras" is simulated (an import blocker in a subprocess, a
patched ``importlib.metadata.version``), never assumed from the environment.
"""
import importlib.metadata
import os
import subprocess
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path
from unittest import mock

from hwave.results import _optional
from tests import results_extras
from tests.results_fixtures import REPO, copy_fixture

try:
    import tomllib
except ImportError:  # Python < 3.11
    import tomli as tomllib

SRC = (REPO / "src").resolve()
SCRIPT = REPO / "tests" / "_extras_requirements.py"
BLOCKED = ("xarray", "pandas", "h5netcdf", "h5py", "matplotlib")

#: the specs of the extra "export", in the order of pyproject.toml
EXPORT_SPECS = ["xarray>=2024.6,<2026.12", "h5netcdf>=1.8.0,<2", "h5py>=3.11,<4",
                "pandas>=2.2.2,<3.1.2"]


#: the specs of the extra "plot"
PLOT_SPECS = ["matplotlib>=3.8.4,<4"]


def _versions(mapping):
    """A replacement of ``importlib.metadata.version``: the version text of
    ``mapping[name]``, or PackageNotFoundError when the name is absent."""
    def version(name):
        if name not in mapping:
            raise importlib.metadata.PackageNotFoundError(name)
        return mapping[name]
    return version


#: versions inside every range of the extra "export"
GOOD = {"xarray": "2026.9.0", "h5netcdf": "1.8.3", "h5py": "3.16.0", "pandas": "3.1.1"}

#: blocks ``import packaging`` (the fallback comparison is then used)
NO_PACKAGING = {"packaging": None, "packaging.version": None}


class TestCoreWithoutExtras(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.toml = copy_fixture("uhfk_u8").resolve()

    def test_core_without_extras(self):
        code = textwrap.dedent("""
            import importlib.abc, sys
            SRC = {src!r}
            BLOCKED = {blocked!r}
            sys.path.insert(0, SRC)

            class Blocker(importlib.abc.MetaPathFinder):
                def find_spec(self, fullname, path=None, target=None):
                    if fullname.split(".")[0] in BLOCKED:
                        raise ImportError("blocked: " + fullname)
                    return None

            sys.meta_path.insert(0, Blocker())
            import hwave
            import hwave.results
            assert hwave.__file__.startswith(SRC + "/"), hwave.__file__
            energy = hwave.results.read_energy({toml!r})
            assert energy.values, energy
            print(sorted(n for n in sys.modules if n.split(".")[0] in BLOCKED))
            """).format(src=str(SRC), blocked=BLOCKED, toml=str(self.toml))
        proc = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True,
                              text=True, timeout=60)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(proc.stdout.strip(), "[]")


class TestPreflight(unittest.TestCase):

    def check(self, versions, extra="export", feature="export(fmt='netcdf')"):
        with mock.patch("importlib.metadata.version", _versions(versions)):
            _optional.check_extra(extra, feature=feature)

    def message(self, versions, **kwargs):
        with self.assertRaises(ImportError) as cm:
            self.check(versions, **kwargs)
        return str(cm.exception)

    def test_preflight_passes(self):
        self.check(GOOD)
        with mock.patch.dict(sys.modules, NO_PACKAGING):
            self.check(GOOD)

    def test_preflight_reports_all(self):
        versions = dict(GOOD, pandas="2.1.4", xarray="2026.12.0")
        del versions["h5netcdf"]
        msg = self.message(versions)
        self.assertIn("export(fmt='netcdf') needs the optional packages of hwave[export]",
                      msg)
        self.assertIn("h5netcdf is missing", msg)
        self.assertIn("pandas 2.1.4 is older than 2.2.2", msg)
        self.assertIn("xarray 2026.12.0", msg)
        for spec in ('"h5netcdf>=1.8.0,<2"', '"pandas>=2.2.2,<3.1.2"',
                     '"xarray>=2024.6,<2026.12"'):
            self.assertIn(spec, msg)
        self.assertNotIn("h5py>=", msg)
        self.assertIn("pip install -U ", msg)
        self.assertIn('pip install "hwave[export]"', msg)
        self.assertIn('fmt="npz" needs no optional package', msg)

    def test_preflight_too_old(self):
        msg = self.message(dict(GOOD, h5netcdf="1.7.3"))
        self.assertIn("h5netcdf 1.7.3 is older than 1.8.0 (supported: >=1.8.0,<2)", msg)
        self.assertIn('"h5netcdf>=1.8.0,<2"', msg)

    def test_preflight_too_new_names_range(self):
        # a release candidate of the cap is refused as pip refuses it
        for blocked in ({}, NO_PACKAGING):
            with self.subTest(fallback=bool(blocked)), \
                    mock.patch.dict(sys.modules, blocked):
                msg = self.message(dict(GOOD, h5netcdf="2.0.0rc1"))
                self.assertIn("h5netcdf 2.0.0rc1 is newer than this version of H-wave "
                              "supports (supported: >=1.8.0,<2)", msg)

    def test_plot_preflight_missing(self):
        msg = self.message({}, extra="plot", feature="plot_bands")
        self.assertIn("plot_bands needs the optional packages of hwave[plot]", msg)
        self.assertIn("matplotlib is missing", msg)
        self.assertIn('"matplotlib>=3.8.4,<4"', msg)
        self.assertIn('pip install "hwave[plot]"', msg)

    def test_plot_preflight_too_new(self):
        for blocked in ({}, NO_PACKAGING):
            with self.subTest(fallback=bool(blocked)), \
                    mock.patch.dict(sys.modules, blocked):
                self.check({"matplotlib": "3.10.9"}, extra="plot", feature="plot_bands")
                msg = self.message({"matplotlib": "4.0.0rc1"}, extra="plot",
                                   feature="plot_bands")
                self.assertIn("matplotlib 4.0.0rc1 is newer", msg)
                self.assertIn("<4", msg)
                msg = self.message({"matplotlib": "3.8.3"}, extra="plot",
                                   feature="plot_bands")
                self.assertIn("older than 3.8.4", msg)

    def test_unknown_extra(self):
        with self.assertRaises(ValueError):
            _optional.check_extra("nope", feature="test")


#: (version text, distribution, satisfies floor, below cap) on both paths;
#: None, None: unparsable on both paths
CASES = [
    ("1.8.0", "h5netcdf", True, True),
    ("1.8.0rc1", "h5netcdf", False, True),
    ("1.8.0.dev0", "h5netcdf", False, True),
    ("1.8.0+local", "h5netcdf", True, True),
    ("1.8", "h5netcdf", True, True),
    ("1.7.99", "h5netcdf", False, True),
    # pip's "<2" excludes the pre- and development releases of 2 itself
    ("2.0.0rc1", "h5netcdf", True, False),
    ("2.0.0.dev3", "h5netcdf", True, False),
    ("2.0rc1", "h5netcdf", True, False),
    ("1.99rc1", "h5netcdf", True, True),
    ("4.0.0a1", "h5py", True, False),
    ("2", "h5netcdf", True, False),
    ("3.1.2rc1", "pandas", True, False),
    ("3.1.2.post1", "pandas", True, False),
    ("3.1.2", "pandas", True, False),
    ("3.1.1.post1.dev2", "pandas", True, True),
    ("3.1.2a1.dev0", "pandas", True, False),
    ("3.1.1rc1", "pandas", True, True),
    ("2026.12.0rc1", "xarray", True, False),
    ("2.2.2.post1", "pandas", True, True),
    ("2.2.1", "pandas", False, True),
    ("2026.11.30", "xarray", True, True),
    ("2026.12.0", "xarray", True, False),
    ("abc", "h5py", None, None),
    ("3.1.2garbage", "pandas", None, None),
    ("1..8", "h5netcdf", None, None),
    ("", "h5py", None, None),
]

#: forms that the fallback grammar deliberately refuses although packaging
#: reads them; they satisfy no requirement on either path
#: ("1.8.0rc" is "1.8.0rc0" for packaging, below the floor 1.8.0)
NOT_SATISFYING_BOTH = [("1.8.0rc", "h5netcdf")]


class TestVersionCompare(unittest.TestCase):

    def verdicts(self, text, dist):
        floor, cap = _optional.FLOORS[dist], _optional.CAPS[dist]
        return _optional._compare(text, floor, cap)

    def run_cases(self):
        out = {}
        for text, dist, floor_ok, cap_ok in CASES:
            got = self.verdicts(text, dist)
            expected = None if floor_ok is None else (floor_ok, cap_ok)
            self.assertEqual(got, expected, (text, dist))
            out[text, dist] = got
        for text, dist in NOT_SATISFYING_BOTH:
            got = self.verdicts(text, dist)
            self.assertNotEqual(got, (True, True), (text, dist))
        return out

    def test_version_compare_packaging(self):
        import packaging.version  # noqa: F401  (this path needs it)
        self.run_cases()

    def test_version_compare_fallback(self):
        with mock.patch.dict(sys.modules, NO_PACKAGING):
            with self.assertRaises(ImportError):
                import packaging.version  # noqa: F401
            self.run_cases()

    def test_paths_equivalent(self):
        with_packaging = self.run_cases()
        with mock.patch.dict(sys.modules, NO_PACKAGING):
            without = self.run_cases()
        self.assertEqual(with_packaging, without)

    def test_unreadable_in_message(self):
        texts = [c[0] for c in CASES if c[2] is None] + [t for t, _ in NOT_SATISFYING_BOTH]
        for blocked in ({}, NO_PACKAGING):
            for text in texts:
                with self.subTest(text=text, fallback=bool(blocked)):
                    versions = dict(GOOD, h5py=text)
                    with mock.patch.dict(sys.modules, blocked), \
                            mock.patch("importlib.metadata.version", _versions(versions)), \
                            self.assertRaises(ImportError) as cm:
                        _optional.check_extra("export", feature="test")
                    msg = str(cm.exception)
                    if text == "1.8.0rc" and not blocked:
                        # packaging reads 1.8.0rc0
                        expected = "h5py 1.8.0rc is older than 3.11"
                    else:
                        expected = "h5py version {!r} cannot be read".format(text)
                    self.assertIn(expected, msg)
                    self.assertIn('"h5py>=3.11,<4"', msg)

    def test_unreadable_message_text(self):
        versions = dict(GOOD, h5py="abc")
        with mock.patch("importlib.metadata.version", _versions(versions)), \
                self.assertRaises(ImportError) as cm:
            _optional.check_extra("export", feature="test")
        self.assertIn("h5py version 'abc' cannot be read", str(cm.exception))

    def test_version_none_is_unreadable(self):
        # a dist-info without a Version field: metadata.version gives None
        versions = dict(GOOD, h5py=None)
        for blocked in ({}, NO_PACKAGING):
            with self.subTest(fallback=bool(blocked)):
                with mock.patch.dict(sys.modules, blocked), \
                        mock.patch("importlib.metadata.version", _versions(versions)), \
                        self.assertRaises(ImportError) as cm:
                    _optional.check_extra("export", feature="test")
                self.assertIn("h5py version None cannot be read", str(cm.exception))
                self.assertIsNone(_optional._compare(None, (3, 11), (4,)))


class TestRequire(unittest.TestCase):

    def test_require_names_missing_module(self):
        with mock.patch.dict(sys.modules, {"h5py": None}):
            with self.assertRaises(ImportError) as cm:
                _optional.require("h5py", extra="export", feature="export(fmt='netcdf')")
        msg = str(cm.exception)
        self.assertIn("h5py", msg)
        self.assertIn("export(fmt='netcdf')", msg)
        self.assertIn('pip install "hwave[export]"', msg)
        self.assertEqual(cm.exception.name, "h5py")
        self.assertIsInstance(cm.exception.__cause__, ImportError)

    def test_require_returns_module(self):
        self.assertIs(_optional.require("json", extra="export", feature="test"),
                      sys.modules["json"])


def _pyproject(path=None):
    with open(path or REPO / "pyproject.toml", "rb") as f:
        return tomllib.load(f)


def _dotted(release):
    return ".".join(str(n) for n in release)


class TestPyproject(unittest.TestCase):

    def test_floors_match_pyproject(self):
        data = _pyproject()
        deps = data["tool"]["poetry"]["dependencies"]
        extras = data["tool"]["poetry"]["extras"]
        every = {name for names in _optional.EXTRAS.values() for name in names}
        self.assertEqual(set(_optional.FLOORS), every)
        self.assertEqual(set(_optional.CAPS), every)
        for extra, names in _optional.EXTRAS.items():
            self.assertEqual(sorted(extras[extra]), sorted(names), extra)
            for name in names:
                self.assertEqual(deps[name], {"version": ">={},<{}".format(
                    _dotted(_optional.FLOORS[name]), _dotted(_optional.CAPS[name])),
                    "optional": True}, name)

    def run_script(self, *args):
        return subprocess.run([sys.executable, str(SCRIPT), *args], capture_output=True,
                              text=True, timeout=60)

    def test_requirements_script(self):
        proc = self.run_script("export")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(proc.stdout.split(), EXPORT_SPECS)
        proc = self.run_script("plot")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(proc.stdout.split(), PLOT_SPECS)
        proc = self.run_script("export", "plot")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(proc.stdout.split(), EXPORT_SPECS + PLOT_SPECS)
        self.assertEqual(len(proc.stdout.split()), 5)

    def test_requirements_script_refuses(self):
        text = (REPO / "pyproject.toml").read_text()
        cases = {
            "caret": ('pandas = {version = ">=2.2.2,<3.1.2", optional = true}',
                      'pandas = "^2.2"'),
            "tilde": ('pandas = {version = ">=2.2.2,<3.1.2", optional = true}',
                      'pandas = {version = "~2.2", optional = true}'),
            "markers": ('pandas = {version = ">=2.2.2,<3.1.2", optional = true}',
                        'pandas = {version = ">=2.2.2", optional = true, '
                        'markers = "sys_platform == \'linux\'"}'),
            "python": ('pandas = {version = ">=2.2.2,<3.1.2", optional = true}',
                       'pandas = {version = ">=2.2.2", optional = true, python = ">=3.11"}'),
            "git": ('pandas = {version = ">=2.2.2,<3.1.2", optional = true}',
                    'pandas = {git = "https://example.invalid/pandas.git", optional = true}'),
            "list": ('pandas = {version = ">=2.2.2,<3.1.2", optional = true}',
                     'pandas = [{version = ">=2.2.2", python = "<3.11"}, '
                     '{version = ">=3.0", python = ">=3.11"}]'),
            "bare": ('pandas = {version = ">=2.2.2,<3.1.2", optional = true}',
                     'pandas = {version = "2.2.2", optional = true}'),
        }
        with tempfile.TemporaryDirectory() as tmp:
            for label, (old, new) in cases.items():
                with self.subTest(label):
                    self.assertIn(old, text)
                    path = Path(tmp) / (label + ".toml")
                    path.write_text(text.replace(old, new))
                    proc = self.run_script("--pyproject", str(path), "export")
                    self.assertEqual(proc.returncode, 2, proc.stdout + proc.stderr)
                    self.assertIn("pandas", proc.stderr)
                    self.assertEqual(proc.stdout, "")
            # extras that are not named are not checked (ir made "^2.0" here)
            sparse = 'sparse-ir = {version = ">=2.1.5", optional = true}'
            self.assertIn(sparse, text)
            path = Path(tmp) / "unnamed.toml"
            path.write_text(text.replace(sparse, 'sparse-ir = {version = "^2.0", optional = true}'))
            self.assertEqual(self.run_script("--pyproject", str(path), "export").returncode, 0)
            self.assertEqual(self.run_script("--pyproject", str(path), "ir").returncode, 2)
        self.assertEqual(self.run_script("nope").returncode, 2)


class _StubCase:
    def __init__(self):
        self.calls = []

    def fail(self, msg):
        self.calls.append(("fail", msg))

    def skipTest(self, msg):
        self.calls.append(("skip", msg))


class TestNeed(unittest.TestCase):

    def test_required_extras_present(self):
        results_extras.need(self, "export")
        for name in _optional.EXTRAS["export"]:
            self.assertEqual(_optional._compare(importlib.metadata.version(name),
                                                _optional.FLOORS[name], _optional.CAPS[name]),
                             (True, True), name)

    def test_required_extras_present_plot(self):
        results_extras.need(self, "plot")
        for name in _optional.EXTRAS["plot"]:
            self.assertEqual(_optional._compare(importlib.metadata.version(name),
                                                _optional.FLOORS[name], _optional.CAPS[name]),
                             (True, True), name)

    def test_need_fails_under_require_env(self):
        versions = dict(GOOD)
        del versions["h5py"]
        for env, kind in (("1", "fail"), ("", "skip"), (None, "skip")):
            with self.subTest(env=env):
                patched = {} if env is None else {results_extras.REQUIRE_ENV: env}
                stub = _StubCase()
                with mock.patch.dict(os.environ, patched), \
                        mock.patch("importlib.metadata.version", _versions(versions)):
                    if env is None:
                        os.environ.pop(results_extras.REQUIRE_ENV, None)
                    results_extras.need(stub, "export")
                self.assertEqual([c[0] for c in stub.calls], [kind])
                self.assertIn("h5py is missing", stub.calls[0][1])

    def test_need_passes(self):
        stub = _StubCase()
        with mock.patch.dict(os.environ, {results_extras.REQUIRE_ENV: "1"}), \
                mock.patch("importlib.metadata.version", _versions(GOOD)):
            results_extras.need(stub, "export")
        self.assertEqual(stub.calls, [])


if __name__ == "__main__":
    unittest.main()
