"""One switch for the tests that need a real CUDA device.

Every real-GPU test of the suite asks for the device through this module:

* :func:`gpu_or_skip` returns the ``cupy`` module when a usable device is
  present (``hwave.solver.backend.gpu_available()`` and a one-element
  allocation succeed). Without one it raises ``unittest.SkipTest`` -- a clean
  skip under both ``python -m unittest`` and pytest -- unless the
  environment variable :data:`REQUIRE_ENV` is set to a true value
  (``HWAVE_REQUIRE_GPU=1``): then it raises ``AssertionError``, so a run on a
  GPU host that silently lost its device fails instead of reporting skips;
* :func:`skip_unless_gpu` decorates a test class (its ``setUpClass`` calls
  :func:`gpu_or_skip` first) or a test function (the call precedes the
  body);
* :data:`requires_cuda` is the decorator form for plain pytest functions
  (the same check at call time, marks such as ``parametrize`` kept).

The check runs when the test runs, never at import or collection time, so
the environment variable and test doubles of the backend take effect.

CI has no GPU, so there every one of these tests skips. Before merging a
change to a solver with a GPU path (RPA, FLEX, Eliashberg, bubble, backend),
run the modules that contain them on a GPU host::

    HWAVE_REQUIRE_GPU=1 pytest -m gpu

``tests/conftest.py`` sets the marker on every test of a module that imports
one of the names above (:func:`uses_gpu`), its host-only tests included.

Tests must run from the repository root.
"""
import ast
import functools
import inspect
import os
import unittest

#: the environment variable that turns every real-GPU skip into a failure
REQUIRE_ENV = "HWAVE_REQUIRE_GPU"
#: the default skip reason
REASON = "no usable CUDA device / cupy"
#: the pytest marker of the modules with real-GPU tests
MARKER = "gpu"
_FALSE = ("", "0", "false", "no", "off")


def uses_gpu(path):
    """True when the test module at ``path`` imports this module (at any
    level): it holds tests that need a device, and gets :data:`MARKER`."""
    # utf-8-sig: a byte-order mark at the start is allowed in a Python source
    with open(path, encoding="utf-8-sig") as f:
        tree = ast.parse(f.read(), filename=path)
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names = [alias.name for alias in node.names]
            names.append(getattr(node, "module", None) or "")
            if any("gpu_requirement" in name.split(".") for name in names):
                return True
    return False


def gpu_required():
    """True when :data:`REQUIRE_ENV` is set to a true value (anything but
    empty, ``0``, ``false``, ``no``, ``off``; case and surrounding space
    ignored)."""
    return os.environ.get(REQUIRE_ENV, "").strip().lower() not in _FALSE


def _usable_cupy():
    """``(cupy, None)`` with a usable device, else ``(None, why)``."""
    from hwave.solver import backend
    if not backend.gpu_available():
        return None, "hwave.solver.backend.gpu_available() is False"
    try:
        import cupy
        cupy.zeros(1)
    except Exception as exc:            # noqa: BLE001 - any failure: no device
        return None, "{}: {}".format(type(exc).__name__, exc)
    return cupy, None


def gpu_or_skip(reason=REASON):
    """The ``cupy`` module of a usable CUDA device; otherwise
    ``unittest.SkipTest(reason ...)``, or ``AssertionError`` when
    :func:`gpu_required`."""
    cupy, why = _usable_cupy()
    if cupy is not None:
        return cupy
    text = "{} ({})".format(reason, why)
    if gpu_required():
        raise AssertionError("{}={} requires a CUDA device, but: {}".format(
            REQUIRE_ENV, os.environ.get(REQUIRE_ENV), text))
    raise unittest.SkipTest(text)


def skip_unless_gpu(obj=None, *, reason=REASON):
    """Decorator (bare or with ``reason=``): a ``unittest.TestCase`` class
    whose ``setUpClass`` first calls :func:`gpu_or_skip` and stores the module
    as the class attribute ``cupy``, or a test function that calls it before
    its body."""
    if obj is None:
        return functools.partial(skip_unless_gpu, reason=reason)
    if inspect.isclass(obj):
        inner = obj.__dict__.get("setUpClass")

        def setUpClass(cls):
            cls.cupy = gpu_or_skip(reason)
            if inner is not None:
                inner.__func__(cls)
            else:
                super(obj, cls).setUpClass()
        obj.setUpClass = classmethod(setUpClass)
        return obj

    @functools.wraps(obj)
    def wrapper(*args, **kwargs):
        gpu_or_skip(reason)
        return obj(*args, **kwargs)
    return wrapper


#: the decorator of plain pytest functions that need the device
requires_cuda = skip_unless_gpu
