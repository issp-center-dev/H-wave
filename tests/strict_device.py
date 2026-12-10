"""A strict, numpy-backed fake CuPy for CPU-only tests of device branches.

:func:`strict_fake_cupy` patches :func:`hwave.solver.backend._import_cupy`
so that ``get_backend(True)`` selects :class:`StrictFakeCupy` and
:func:`hwave.solver.backend.array_module_of` routes its arrays to it. The
arithmetic is numpy's, so a device run of a kernel and the host run are
bitwise comparable. What the fake adds is the BOUNDARY, stricter than the
accounting fake of ``tests/fake_device.py``:

* :class:`StrictDeviceArray` is NOT an ``np.ndarray``. ``__array__``
  raises ``TypeError`` (``np.asarray`` / ``np.array`` of a device array
  fail, as on CuPy);
* in strict mode (the default) every ``numpy`` function or ufunc that
  reaches a device array through ``__array_function__`` /
  ``__array_ufunc__`` raises ``TypeError`` naming the function: device
  code must call the array module (``xp.*``), never ``np.*``. The
  context :func:`allow_numpy` admits the named functions (documented
  metadata calls such as ``np.shape``) while it is active. In lenient mode
  (``strict=False``) these calls are forwarded to numpy on the device
  data and return device arrays;
* in both modes a host ``ndarray`` of at least one dimension mixed into an
  operator, a module function, an index or an assignment with device
  arrays raises ``TypeError``. Python scalars, and numpy scalars or 0-d
  host arrays passed as the RIGHT operand of an operator or as an
  argument of a module function, are accepted, as by CuPy. A numpy scalar
  on the LEFT of an operator (``np.float64(2) * d``) reaches
  ``__array_ufunc__`` and is refused in strict mode (it is a numpy ufunc
  call; CuPy would accept it): put the device array first or use a Python
  scalar. Lenient mode forwards it;
* scalar indexing, iteration and full reductions (``d[0]``, ``list(d)``,
  ``xp.max(d)``, ``d.sum()``) return 0-d DEVICE arrays, as CuPy's do;
* ``item``, ``tolist``, ``tobytes`` and the scalar conversions
  ``__float__``, ``__int__``, ``__complex__``, ``__bool__``, ``__index__``
  copy device data to the host. Strict mode refuses them unless their name
  is allow-listed (:func:`allow_numpy`); every one that runs is recorded
  as a device -> host transfer. Device code pulls a scalar explicitly
  (``float(backend.to_host(xp.max(...)))``);
* arithmetic, comparison, indexing, ``reshape``, ``transpose``, ``conj``,
  ``copy``, ``astype`` and the ``ndarray`` methods of an explicit
  allow-list (``sum``, ``max``, ``all``, ``ravel``, ...) work directly on
  the device data, and the pinned staging calls ``get(out=)`` / ``set``
  copy through host buffers. Every other attribute -- those that hand out
  host data (``flat``, ``dumps``, ``dump``, ``tofile``, ``ctypes``,
  ``base``) and any unknown name -- raises ``AttributeError`` in both
  modes;
* a host integer or boolean index array is refused in both modes unless
  ``allow_numpy("host_index")`` is active; CuPy admits it with an implicit
  copy of the index, which the fake then records. Device code indexes
  with ``xp.asarray(idx)``;
* every host -> device and device -> host copy is recorded
  (:attr:`StrictFakeCupy.transfers`, plus the ``to_device`` shapes and the
  ``to_host`` count), and the module functions called are counted
  (:attr:`StrictFakeCupy.ops`).

``StrictFakeCupy.take`` has no ``mode`` argument (CuPy's has none).
"""
import contextlib
import operator
import threading
import types
from unittest import mock

import numpy as np

__all__ = ["StrictDeviceArray", "StrictFakeCupy", "strict_fake_cupy", "allow_numpy",
           "is_device"]

_ALLOWED = threading.local()


def _allowed():
    return getattr(_ALLOWED, "names", frozenset())


@contextlib.contextmanager
def allow_numpy(*names):
    """Admit the named calls on device arrays of a strict fake while the
    context is active. A name is the one the refusal prints:

    * a numpy function: ``"shape"``, ``"ndim"``; a submodule function by
      its qualified name, ``"linalg.norm"``;
    * a ufunc call: ``"add"``; a ufunc method: ``"add.reduce"`` (allowing
      ``"add"`` does not admit ``np.add.reduce``);
    * a host pull: ``"item"``, ``"tolist"``, ``"tobytes"``, ``"__float__"``,
      ``"__int__"``, ``"__complex__"``, ``"__bool__"``, ``"__index__"``;
    * ``"host_index"``: a host integer / boolean array as an index of a
      device array (recorded as a host -> device copy)."""
    prev = _allowed()
    _ALLOWED.names = prev | frozenset(names)
    try:
        yield
    finally:
        _ALLOWED.names = prev


def _qualified(func):
    """``"linalg.solve"``, ``"fft.fft"`` for the public submodules, else the
    bare name (``"take"``, ``"shape"``)."""
    mod = getattr(func, "__module__", None) or ""
    name = getattr(func, "__name__", repr(func))
    for sub in ("linalg", "fft"):
        if mod == "numpy." + sub or mod.startswith("numpy.{}.".format(sub)):
            return "{}.{}".format(sub, name)
    return name


def _is_host(x):
    return isinstance(x, np.ndarray) and x.ndim > 0


def _host_refusal(x, what):
    return TypeError("strict fake cupy: {} got a host numpy.ndarray operand of shape {} "
                     "(cupy refuses implicit host arrays)".format(what, x.shape))


class StrictDeviceArray:
    """A device array stand-in wrapping a numpy array ``_a``. Its class
    lives in a ``cupy`` module so ``backend.array_module_of`` sends it to
    the patched ``backend._import_cupy``; it carries the module ``_m`` that
    made it (strictness, transfer records)."""

    __slots__ = ("_a", "_m")
    __hash__ = None

    def __init__(self, a, module):
        if not isinstance(a, np.ndarray):
            raise TypeError("StrictDeviceArray wraps a numpy array, got {}".format(
                type(a).__name__))
        self._a = a
        self._m = module

    # -- numpy protocol -----------------------------------------------------
    def __array__(self, *args, **kwargs):
        raise TypeError("Implicit conversion to a NumPy array is not allowed "
                        "(strict fake device array)")

    def __array_ufunc__(self, ufunc, method, *inputs, **kwargs):
        name = ufunc.__name__ if method == "__call__" else "{}.{}".format(ufunc.__name__,
                                                                         method)
        if self._m.strict and name not in _allowed():
            raise TypeError("strict fake cupy: numpy ufunc np.{} called on a device array "
                            "(use the array module)".format(name))
        m = self._m
        if "out" in kwargs:
            kwargs["out"] = tuple(m._unwrap(o, "np." + name) for o in kwargs["out"])
        return m._wrap(getattr(ufunc, method)(*[m._unwrap(x, "np." + name) for x in inputs],
                                              **kwargs))

    def __array_function__(self, func, types_, args, kwargs):
        name = _qualified(func)
        if self._m.strict and name not in _allowed():
            raise TypeError("strict fake cupy: numpy function np.{} called on a device array "
                            "(use the array module)".format(name))
        m = self._m
        return m._wrap(func(*m._unwrap_tree(args, "np." + name),
                            **m._unwrap_tree(kwargs, "np." + name)))

    # -- attributes and methods ---------------------------------------------
    @property
    def shape(self):
        return self._a.shape

    @property
    def ndim(self):
        return self._a.ndim

    @property
    def dtype(self):
        return self._a.dtype

    @property
    def size(self):
        return self._a.size

    @property
    def nbytes(self):
        return self._a.nbytes

    @property
    def itemsize(self):
        return self._a.itemsize

    @property
    def strides(self):
        return self._a.strides

    @property
    def flags(self):
        return self._a.flags

    @property
    def data(self):
        """``data.ptr``: the address of the first element (as CuPy's)."""
        return types.SimpleNamespace(ptr=int(self._a.__array_interface__["data"][0]))

    @property
    def T(self):
        return self._m._wrap(self._a.T)

    @property
    def real(self):
        return self._m._wrap(self._a.real)

    @property
    def imag(self):
        return self._m._wrap(self._a.imag)

    def reshape(self, *shape, **kw):
        return self._m._wrap(self._a.reshape(*shape, **kw))

    def transpose(self, *axes):
        return self._m._wrap(self._a.transpose(*axes))

    def swapaxes(self, a, b):
        return self._m._wrap(self._a.swapaxes(a, b))

    def conj(self):
        return self._m._wrap(self._a.conj())

    conjugate = conj

    def copy(self, order="C"):
        return self._m._wrap(self._a.copy(order=order))

    def astype(self, dtype, copy=True, **kw):
        return self._m._wrap(self._a.astype(dtype, copy=copy, **kw))

    def __getattr__(self, name):
        # the other ndarray methods of _DEVICE_METHODS (sum, max, all, any,
        # ...), on the device data. Everything else is refused: a dunder (no
        # __array_interface__ / __array_struct__, through which numpy would
        # read the host buffer), the attributes that hand out host data
        # (flat, dumps, dump, tofile, ctypes, base, ...) and any unknown name
        if name.startswith("__") or name in ("_a", "_m"):
            raise AttributeError(name)
        if name not in _DEVICE_METHODS:
            raise AttributeError("strict fake cupy: ndarray attribute {!r} is not on the device "
                                 "allow-list (it may hand out host data)".format(name))
        attr = getattr(self._a, name)
        m = self._m
        if callable(attr):
            def method(*args, **kwargs):
                what = "ndarray.{}".format(name)
                return m._wrap(attr(*m._unwrap_tree(args, what),
                                    **m._unwrap_tree(kwargs, what)))
            return method
        return m._wrap(attr)

    # -- the pinned staging (cupy.ndarray.get / set) ------------------------
    def get(self, stream=None, order="C", out=None):
        self._m._record("d2h", self._a)
        if out is None:
            return self._a.copy()
        if isinstance(out, StrictDeviceArray) or not isinstance(out, np.ndarray) \
                or out.shape != self._a.shape or out.dtype != self._a.dtype \
                or not out.flags.c_contiguous:
            raise ValueError("strict fake cupy: get(out=) needs a C-contiguous host array of "
                             "the same shape and dtype")
        np.copyto(out, self._a)
        return out

    def set(self, arr, stream=None):
        if isinstance(arr, StrictDeviceArray) or not isinstance(arr, np.ndarray) \
                or arr.shape != self._a.shape or arr.dtype != self._a.dtype:
            raise ValueError("strict fake cupy: set() needs a host array of the same shape "
                             "and dtype")
        if not self._a.flags.c_contiguous:
            raise RuntimeError("strict fake cupy: cannot set to a non-contiguous array")
        self._m._record("h2d", arr)
        self._a[...] = arr

    # -- container protocol ---------------------------------------------------
    def __getitem__(self, key):
        return self._m._wrap(self._a[self._m._unwrap_index(key)])

    def __setitem__(self, key, value):
        m = self._m
        self._a[m._unwrap_index(key)] = m._unwrap(value, "assignment")

    def __len__(self):
        return len(self._a)

    def __iter__(self):
        return (self._m._wrap(x) for x in self._a)

    def _pull(self, name):
        """A device -> host copy by ``name``: refused in strict mode unless
        allow-listed, recorded otherwise; returns the host data."""
        if self._m.strict and name not in _allowed():
            raise TypeError("strict fake cupy: {} copies device data to the host (use an "
                            "explicit transfer, or allow_numpy({!r}))".format(name, name))
        self._m._record("d2h", self._a)
        return self._a

    def __bool__(self):
        return bool(self._pull("__bool__"))

    def __float__(self):
        return float(self._pull("__float__"))

    def __complex__(self):
        return complex(self._pull("__complex__"))

    def __int__(self):
        return int(self._pull("__int__"))

    def __index__(self):
        return operator.index(self._pull("__index__"))

    def item(self, *args):
        return self._pull("item").item(*args)

    def tolist(self):
        return self._pull("tolist").tolist()

    def tobytes(self, order="C"):
        return self._pull("tobytes").tobytes(order=order)

    def __repr__(self):
        return "StrictDeviceArray({!r})".format(self._a)


StrictDeviceArray.__module__ = "cupy._core.core"

#: the ndarray methods a device array forwards to its data through attribute
#: access (the rest of its interface is defined on the class); anything else
#: -- flat, dumps, dump, tofile, ctypes, base, setflags, ... -- is refused
_DEVICE_METHODS = frozenset((
    "sum", "prod", "max", "min", "all", "any", "mean", "var", "std", "argmax", "argmin",
    "cumsum", "cumprod", "fill", "ravel", "flatten", "squeeze", "nonzero", "view", "diagonal",
    "trace", "clip", "repeat", "take", "put", "dot", "sort", "argsort"))


def _binary(ufunc):
    def fwd(self, other):
        m = self._m
        return m._wrap(ufunc(self._a, m._unwrap(other, "operator " + ufunc.__name__)))

    def rev(self, other):
        m = self._m
        return m._wrap(ufunc(m._unwrap(other, "operator " + ufunc.__name__), self._a))

    def inplace(self, other):
        ufunc(self._a, self._m._unwrap(other, "operator " + ufunc.__name__), out=self._a)
        return self
    return fwd, rev, inplace


for _name, _uf in (("add", np.add), ("sub", np.subtract), ("mul", np.multiply),
                   ("truediv", np.true_divide), ("floordiv", np.floor_divide),
                   ("mod", np.remainder), ("pow", np.power), ("matmul", np.matmul),
                   ("and", np.bitwise_and), ("or", np.bitwise_or), ("xor", np.bitwise_xor),
                   ("lshift", np.left_shift), ("rshift", np.right_shift)):
    _f, _r, _i = _binary(_uf)
    setattr(StrictDeviceArray, "__{}__".format(_name), _f)
    setattr(StrictDeviceArray, "__r{}__".format(_name), _r)
    setattr(StrictDeviceArray, "__i{}__".format(_name), _i)
for _name, _uf in (("lt", np.less), ("le", np.less_equal), ("eq", np.equal),
                   ("ne", np.not_equal), ("gt", np.greater), ("ge", np.greater_equal)):
    setattr(StrictDeviceArray, "__{}__".format(_name), _binary(_uf)[0])
for _name, _uf in (("neg", np.negative), ("pos", np.positive), ("abs", np.absolute),
                   ("invert", np.invert)):
    setattr(StrictDeviceArray, "__{}__".format(_name),
            (lambda uf: lambda self: self._m._wrap(uf(self._a)))(_uf))


class _Namespace:
    """A submodule of the fake (``fft``, ``linalg``): numpy's functions on
    the device data, device results, host operands refused."""

    def __init__(self, module, target, name):
        self._m = module
        self._target = target
        self.__name__ = name

    def __getattr__(self, attr):
        if attr.startswith("__"):
            raise AttributeError(attr)
        target = getattr(self._target, attr)
        if isinstance(target, type) or not callable(target):
            return target
        return self._m._device_fn("{}.{}".format(self.__name__, attr), target)


class _OutOfMemoryError(MemoryError):
    """The fake ``cupy.cuda.memory.OutOfMemoryError``."""


class _Stream:
    def synchronize(self):
        return None


class _PinnedMemory(bytearray):
    """The fake ``cupy.cuda.alloc_pinned_memory`` result (a host buffer)."""


class StrictFakeCupy:
    """The module side. ``asarray`` / ``array`` / ``ascontiguousarray`` of a
    host array are host -> device copies, ``asnumpy`` and
    ``StrictDeviceArray.get`` device -> host copies (all recorded); every
    other numpy function (``zeros``, ``empty``, ``eye``, ``copyto``,
    ``isfinite``, ``all``, ``any``, ``max``, ``abs``, ``matmul``, ...) and
    the ``fft`` and ``linalg`` submodules run on the device data with
    device results, refusing host ``ndarray`` operands. ``cuda`` carries
    ``runtime`` (one device, ``memGetInfo``), ``memory.OutOfMemoryError``,
    ``alloc_pinned_memory``, ``get_current_stream`` and ``Stream``.

    ``strict`` decides what a numpy function reaching a device array does
    (see the module docstring)."""

    newaxis = None
    __name__ = "cupy"

    def __init__(self, *, strict=True, free=64 * 2 ** 30, total=80 * 2 ** 30):
        self.strict = bool(strict)
        self.transfers = []        # (direction, shape, nbytes)
        self.to_device = []        # shapes of host arrays moved to the device
        self.to_host = 0           # device -> host copies
        self.ops = {}
        self.pinned_allocs = []
        self.ndarray = StrictDeviceArray
        self.cuda = types.SimpleNamespace(
            runtime=types.SimpleNamespace(getDeviceCount=lambda: 1,
                                          memGetInfo=lambda: (free, total)),
            memory=types.SimpleNamespace(OutOfMemoryError=_OutOfMemoryError),
            alloc_pinned_memory=self._alloc_pinned,
            get_current_stream=lambda: _Stream(),
            Stream=lambda **_k: _Stream())
        pool = types.SimpleNamespace(used_bytes=lambda: 0, total_bytes=lambda: 0,
                                     free_all_blocks=lambda: None)
        self.get_default_memory_pool = lambda: pool
        pinned_pool = types.SimpleNamespace(free_all_blocks=lambda: None)
        self.get_default_pinned_memory_pool = lambda: pinned_pool
        self.fft = _Namespace(self, np.fft, "fft")
        self.linalg = _Namespace(self, np.linalg, "linalg")

    # -- wrapping -------------------------------------------------------------
    def _wrap(self, x):
        if isinstance(x, np.ndarray):
            return StrictDeviceArray(x, self)
        if isinstance(x, np.generic):
            # a reduction / scalar index result: CuPy returns a 0-d array
            return StrictDeviceArray(np.asarray(x), self)
        if isinstance(x, tuple):
            items = [self._wrap(y) for y in x]
            return type(x)(*items) if hasattr(x, "_fields") else tuple(items)
        if isinstance(x, list):
            return [self._wrap(y) for y in x]
        return x

    def _unwrap(self, x, what):
        if isinstance(x, StrictDeviceArray):
            return x._a
        if _is_host(x):
            raise _host_refusal(x, what)
        return x

    def _unwrap_tree(self, x, what):
        if isinstance(x, tuple):
            return tuple(self._unwrap_tree(y, what) for y in x)
        if isinstance(x, list):
            return [self._unwrap_tree(y, what) for y in x]
        if isinstance(x, dict):
            return {k: self._unwrap_tree(v, what) for k, v in x.items()}
        return self._unwrap(x, what)

    def _unwrap_index(self, key):
        """An index: device arrays unwrapped; a host integer / boolean array
        is refused unless ``allow_numpy("host_index")`` is active, then
        admitted as CuPy admits it (an implicit host -> device copy of the
        index, recorded)."""
        if "host_index" in _allowed():
            items = key if isinstance(key, tuple) else (key,)
            for x in items:
                if _is_host(x):
                    self._record("h2d", x)
            return tuple(x if _is_host(x) else self._unwrap(x, "indexing") for x in items) \
                if isinstance(key, tuple) else (key if _is_host(key)
                                                else self._unwrap(key, "indexing"))
        return self._unwrap_tree(key, "indexing")

    def _device_fn(self, name, fn):
        def call(*args, **kwargs):
            self.ops[name] = self.ops.get(name, 0) + 1
            return self._wrap(fn(*self._unwrap_tree(args, name),
                                 **self._unwrap_tree(kwargs, name)))
        call.__name__ = name
        return call

    def __getattr__(self, name):
        if name.startswith("__"):
            raise AttributeError(name)
        target = getattr(np, name)
        if isinstance(target, type) or not callable(target):
            return target
        return self._device_fn(name, target)

    # -- transfers ------------------------------------------------------------
    def _record(self, direction, arr):
        self.transfers.append((direction, tuple(arr.shape), int(arr.nbytes)))
        if direction == "h2d":
            self.to_device.append(tuple(arr.shape))
        else:
            self.to_host += 1

    def reset(self):
        self.transfers.clear()
        self.to_device.clear()
        self.to_host = 0
        self.ops.clear()

    def asarray(self, a, dtype=None, order=None):
        if isinstance(a, StrictDeviceArray):
            if dtype is None or np.dtype(dtype) == a.dtype:
                return a
            return self._wrap(a._a.astype(dtype))
        host = np.array(a, dtype=dtype, order=order or "K", copy=True)   # a transfer copies
        self._record("h2d", host)
        return StrictDeviceArray(host, self)

    def array(self, a, dtype=None, copy=True, order="K"):
        if isinstance(a, StrictDeviceArray):
            return self._wrap(np.array(a._a, dtype=dtype, copy=True, order=order))
        return self.asarray(a, dtype=dtype, order=order)

    def ascontiguousarray(self, a, dtype=None):
        if isinstance(a, StrictDeviceArray):
            return self._wrap(np.ascontiguousarray(a._a, dtype=dtype))
        return self.asarray(a, dtype=dtype, order="C")

    def asnumpy(self, a, stream=None, out=None):
        if isinstance(a, StrictDeviceArray):
            self._record("d2h", a._a)
            if out is None:
                return a._a.copy()
            np.copyto(out, a._a)
            return out
        self.to_host += 1          # counted, as the fake this one replaced did
        return np.asarray(a)

    def take(self, a, indices, axis=None, out=None):
        """``cupy.take``: no ``mode`` argument."""
        self.ops["take"] = self.ops.get("take", 0) + 1
        o = None if out is None else self._unwrap(out, "take")
        res = np.take(self._unwrap(a, "take"), self._unwrap(indices, "take"), axis=axis,
                      out=o)
        return out if out is not None else self._wrap(res)

    def _alloc_pinned(self, nbytes):
        self.pinned_allocs.append(int(nbytes))
        return _PinnedMemory(int(nbytes))


@contextlib.contextmanager
def strict_fake_cupy(*, strict=True, **kw):
    """Patch the backend so that ``gpu = true`` selects a
    :class:`StrictFakeCupy`; yields the module."""
    from hwave.solver import backend
    mod = StrictFakeCupy(strict=strict, **kw)
    with mock.patch.object(backend, "_import_cupy", lambda: mod):
        yield mod


def is_device(x):
    return isinstance(x, StrictDeviceArray)
