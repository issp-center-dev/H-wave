"""The one switch of the real-GPU tests (``tests/gpu_requirement.py``),
CPU-only: the backend's ``gpu_available`` and the ``cupy`` import are
patched.

* without ``HWAVE_REQUIRE_GPU`` a missing device is a skip, with it a
  failure (``AssertionError``), for the function, the class decorator and
  the pytest decorator alike;
* a usable device returns the module;
* no test module skips on a missing device by itself (every such skip goes
  through the switch).

Tests must run from the repository root.
"""
import os
import re
import subprocess
import sys
import types
import unittest
from unittest import mock

from hwave.solver import backend
from tests import gpu_requirement as G

ENV = G.REQUIRE_ENV


def _env(value):
    """The environment with ``HWAVE_REQUIRE_GPU`` set to ``value`` (removed
    for ``None``)."""
    env = {k: v for k, v in os.environ.items() if k != ENV}
    if value is not None:
        env[ENV] = value
    return mock.patch.dict(os.environ, env, clear=True)


def _no_device():
    return mock.patch.object(backend, "gpu_available", lambda: False)


def _device(module):
    """A usable "device": ``gpu_available`` true and ``import cupy`` giving
    ``module``."""
    return [mock.patch.object(backend, "gpu_available", lambda: True),
            mock.patch.dict(sys.modules, {"cupy": module})]


def _fake_cupy(fail=False):
    m = types.ModuleType("cupy")

    def zeros(n):
        if fail:
            raise RuntimeError("cudaErrorNoDevice (test)")
        return [0.0] * n
    m.zeros = zeros
    return m


class _Stack:
    def __init__(self, patches):
        self.patches = patches

    def __enter__(self):
        for p in self.patches:
            p.__enter__()
        return self

    def __exit__(self, *exc):
        for p in reversed(self.patches):
            p.__exit__(*exc)
        return False


class TestGpuRequired(unittest.TestCase):

    def test_values(self):
        for value, want in ((None, False), ("", False), ("0", False), ("false", False),
                            (" No ", False), ("OFF", False), ("1", True), ("true", True),
                            ("Yes", True), (" on ", True)):
            with self.subTest(value=value), _env(value):
                self.assertIs(G.gpu_required(), want)


class TestGpuOrSkip(unittest.TestCase):

    def test_no_device_skips(self):
        for value in (None, "0"):
            with self.subTest(value=value), _env(value), _no_device(), \
                    self.assertRaises(unittest.SkipTest) as cm:
                G.gpu_or_skip()
            self.assertIn(G.REASON, str(cm.exception))
            self.assertIn("gpu_available() is False", str(cm.exception))

    def test_no_device_required_fails(self):
        with _env("1"), _no_device(), self.assertRaises(AssertionError) as cm:
            G.gpu_or_skip("my reason")
        text = str(cm.exception)
        self.assertIn("HWAVE_REQUIRE_GPU=1 requires a CUDA device", text)
        self.assertIn("my reason", text)

    def test_unusable_device(self):
        """``gpu_available`` true but the first allocation fails: a skip, or
        a failure when required."""
        with _Stack(_device(_fake_cupy(fail=True))):
            with _env(None), self.assertRaises(unittest.SkipTest) as cm:
                G.gpu_or_skip()
            self.assertIn("cudaErrorNoDevice", str(cm.exception))
            with _env("1"), self.assertRaises(AssertionError):
                G.gpu_or_skip()

    def test_cupy_not_importable(self):
        with _Stack([mock.patch.object(backend, "gpu_available", lambda: True),
                     mock.patch.dict(sys.modules, {"cupy": None})]):
            with _env(None), self.assertRaises(unittest.SkipTest):
                G.gpu_or_skip()
            with _env("1"), self.assertRaises(AssertionError):
                G.gpu_or_skip()

    def test_device_returns_the_module(self):
        fake = _fake_cupy()
        for value in (None, "1"):
            with self.subTest(value=value), _env(value), _Stack(_device(fake)):
                self.assertIs(G.gpu_or_skip(), fake)


def _run(case_cls):
    """The ``unittest.TestResult`` of every test of ``case_cls``."""
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(case_cls)
    result = unittest.TestResult()
    suite.run(result)
    return result


class TestSkipUnlessGpu(unittest.TestCase):

    def _classes(self):
        calls = []

        @G.skip_unless_gpu
        class WithOwn(unittest.TestCase):
            @classmethod
            def setUpClass(cls):
                calls.append(("own", cls.cupy))

            def test_a(self):
                calls.append("a")

        @G.skip_unless_gpu(reason="needs the device (test)")
        class Inherited(unittest.TestCase):
            def test_b(self):
                calls.append(("b", self.cupy))
        return calls, WithOwn, Inherited

    def test_class_skips_without_device(self):
        calls, a, b = self._classes()
        with _env(None), _no_device():
            ra, rb = _run(a), _run(b)
        self.assertEqual((len(ra.skipped), ra.errors, ra.failures), (1, [], []))
        self.assertEqual((len(rb.skipped), rb.errors, rb.failures), (1, [], []))
        self.assertIn("needs the device (test)", rb.skipped[0][1])
        self.assertEqual(calls, [])

    def test_class_fails_when_required(self):
        calls, a, b = self._classes()
        with _env("1"), _no_device():
            ra, rb = _run(a), _run(b)
        for r in (ra, rb):
            self.assertEqual(r.skipped, [])
            self.assertEqual(len(r.errors), 1)
            self.assertIn("AssertionError", r.errors[0][1])
            self.assertIn("HWAVE_REQUIRE_GPU", r.errors[0][1])
        self.assertEqual(calls, [])

    def test_class_runs_with_device(self):
        fake = _fake_cupy()
        calls, a, b = self._classes()
        with _env("1"), _Stack(_device(fake)):
            ra, rb = _run(a), _run(b)
        self.assertTrue(ra.wasSuccessful() and rb.wasSuccessful())
        self.assertEqual(calls, [("own", fake), "a", ("b", fake)])

    def test_function(self):
        seen = []

        @G.skip_unless_gpu
        def body(x, y=2):
            """doc"""
            seen.append((x, y))
            return x + y
        self.assertEqual(body.__name__, "body")
        self.assertEqual(body.__doc__, "doc")
        with _env(None), _no_device(), self.assertRaises(unittest.SkipTest):
            body(1)
        with _env("1"), _no_device(), self.assertRaises(AssertionError):
            body(1)
        self.assertEqual(seen, [])
        with _env("1"), _Stack(_device(_fake_cupy())):
            self.assertEqual(body(1, y=3), 4)
        self.assertEqual(seen, [(1, 3)])

    def test_requires_cuda_keeps_pytest_marks_and_signature(self):
        try:
            import pytest
        except ImportError:                            # pragma: no cover
            self.skipTest("pytest is not installed")
        import inspect

        @G.requires_cuda
        @pytest.mark.parametrize("method", ["a", "b"])
        def test_x(method):
            return method
        marks = [m.name for m in getattr(test_x, "pytestmark", [])]
        self.assertIn("parametrize", marks)
        self.assertEqual(list(inspect.signature(test_x).parameters), ["method"])
        with _env(None), _no_device(), self.assertRaises(unittest.SkipTest):
            test_x("a")
        with _env("1"), _no_device(), self.assertRaises(AssertionError):
            test_x("a")


#: a test module skipping on a missing device by itself (the switch is
#: bypassed): pytest's import skip of cupy, a skip decorator or a skip call
#: whose condition or text names cupy / CUDA / gpu_available
_RAW_SKIPS = (
    re.compile(r"importorskip\(\s*[\"']cupy"),
    re.compile(r"skip(?:If|Unless)\([^\n]*(?:gpu_available|cupy|CUDA|_HAS_CUPY)", re.I),
    re.compile(r"(?:SkipTest|skipTest|pytest\.skip)\(\s*[\"'][^\"']*(?:CUDA|cupy)", re.I),
    re.compile(r"if not [\w.]*gpu_available\(\)\s*:\s*\n\s*(?:raise|self\.skipTest|pytest)"),
    re.compile(r"mark\.skipif\([^)]*(?:cuda|cupy)", re.I),
)


def _python_files(top):
    """The Python files below ``top``, nested directories included."""
    return sorted(os.path.join(d, name) for d, _, names in os.walk(top)
                  for name in names if name.endswith(".py"))


class TestGpuMarker(unittest.TestCase):
    """``pytest -m gpu`` selects the modules with real-GPU tests."""

    def test_every_module_that_asks_for_a_device_is_marked(self):
        here = os.path.dirname(os.path.abspath(__file__))
        asks = re.compile(r"^(?!\s*#).*\b(?:gpu_or_skip|skip_unless_gpu|requires_cuda)\b", re.M)
        marked = 0
        for path in _python_files(here):
            if not os.path.basename(path).startswith("test_"):
                continue
            with open(path, encoding="utf-8") as f:
                needs = asks.search(f.read()) is not None
            with self.subTest(module=os.path.relpath(path, here)):
                self.assertEqual(G.uses_gpu(path), needs)
            marked += needs
        self.assertGreater(marked, 20)

    def test_import_forms(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "test_x.py")
            for text, expected in (
                    ("from tests.gpu_requirement import gpu_or_skip\n", True),
                    ("def t():\n    from tests.gpu_requirement import gpu_or_skip\n", True),
                    ("from tests import gpu_requirement as G\n", True),
                    ("from tests import (gpu_requirement as G)\n", True),
                    ("from .gpu_requirement import gpu_or_skip\n", True),
                    ("from tests import (\n    fake_device,\n    gpu_requirement as G,\n)\n", True),
                    ("from tests import fake_device, \\\n    gpu_requirement\n", True),
                    ("from tests.gpu_requirement import (\n    gpu_or_skip,\n)\n", True),
                    ("import tests.gpu_requirement\n", True),
                    ("\ufeffimport tests.gpu_requirement\n", True),
                    ("# from tests.gpu_requirement import gpu_or_skip\n", False),
                    ('"""\nfrom tests.gpu_requirement import gpu_or_skip\n"""\n', False),
                    ("from tests.my_gpu_requirement_notes import x\n", False),
                    ("from tests.fake_device import x\n", False)):
                with open(path, "w", encoding="utf-8") as f:
                    f.write(text)
                with self.subTest(text=text):
                    self.assertIs(G.uses_gpu(path), expected)

    def test_pytest_selects_whole_modules(self):
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        modules = ["tests/test_kgrid.py", "tests/test_wan90_io.py"]
        self.assertEqual([G.uses_gpu(os.path.join(root, m)) for m in modules], [True, False])

        def collect(*args):
            out = subprocess.run(
                [sys.executable, "-m", "pytest", "--collect-only", "-q",
                 "-p", "no:cacheprovider", *args],
                cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                universal_newlines=True).stdout
            return [line for line in out.splitlines() if "::" in line]
        everything = collect(modules[0])
        self.assertGreater(len(everything), 1)
        self.assertEqual(collect("-m", "gpu", *modules), everything)


class TestEverySkipIsRouted(unittest.TestCase):

    def test_no_raw_gpu_skip(self):
        here = os.path.dirname(os.path.abspath(__file__))
        own = {"gpu_requirement.py", "test_gpu_requirement.py"}
        hits = []
        for path in _python_files(here):
            name = os.path.relpath(path, here)
            if name in own:
                continue
            with open(path, encoding="utf-8") as f:
                text = f.read()
            for pat in _RAW_SKIPS:
                for m in pat.finditer(text):
                    line = text.count("\n", 0, m.start()) + 1
                    hits.append("{}:{}: {}".format(name, line, m.group(0).splitlines()[0]))
        self.assertEqual(hits, [], "GPU skips not routed through tests/gpu_requirement.py")

    def test_the_scan_sees_a_raw_skip(self):
        samples = ('    cupy = pytest.importorskip("cupy")\n',
                   '@unittest.skipUnless(backend.gpu_available(), "x")\n',
                   '        self.skipTest("cupy installed but no usable CUDA device")\n',
                   '        if not backend.gpu_available():\n            raise unittest.SkipTest("x")\n',
                   'requires_cuda = pytest.mark.skipif(not ok, reason="no CUDA")\n')
        for s in samples:
            with self.subTest(sample=s):
                self.assertTrue(any(p.search(s) for p in _RAW_SKIPS))


if __name__ == "__main__":
    unittest.main()
