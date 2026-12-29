"""Thread-parallel stacked small-matrix linear algebra (bond dressing).

numpy's batched ``solve`` / ``svd`` / ``matmul`` loop over the stack in one
thread, and a multithreaded BLAS makes tiny matrices slower, not faster. Here
the stack is cut into contiguous chunks that worker threads process with the
BLAS pinned to one thread. Every matrix is independent, so the result equals
the serial numpy result up to rounding (the last digit can differ when the
serial reference runs on a multithreaded BLAS). ``workers`` of ``None`` or 1 is the plain
numpy call; without ``threadpoolctl`` (a regular dependency, so normally
present) a request for more falls back to it (with one warning), since threads
over a multithreaded BLAS are unsafe.

The worker count is capped at :func:`max_workers`: OpenBLAS keeps a fixed
number of per-thread buffers (its build option ``MAX_THREADS``), and more
concurrent callers than that can make it print ``precompiled NUM_THREADS
exceeded`` and crash (issue #391: 128 workers on a 128-core node crashed, 64
did not). One below the limit, for the workers plus the calling thread, is a
conservative bound.
"""
import contextlib
import ctypes
import logging
import os
import re
import threading
from concurrent.futures import ThreadPoolExecutor, wait

import numpy as np

try:
    from threadpoolctl import threadpool_limits
except ImportError:  # pragma: no cover - exercised by the environment
    threadpool_limits = None
try:
    from threadpoolctl import ThreadpoolController
except ImportError:  # pragma: no cover - threadpoolctl missing or older than 3
    ThreadpoolController = None

logger = logging.getLogger("qlms.solver.threaded")

#: stacks shorter than this per chunk are not worth a thread
_MIN_ROWS = 256

_pools = {}
_pools_lock = threading.Lock()
# the BLAS limit is process-global: one caller at a time owns the pinned region
_run_lock = threading.RLock()   # re-entrant: a pinned region may nest in another
# Pool tasks must never enter single_blas_thread or _run: the caller holds
# _run_lock while it waits for them, so they would deadlock against it.
_warned = False
_warned_lock = threading.Lock()
#: requested worker counts already reported as reduced to the cap
_warned_caps = set()

#: worker cap when no OpenBLAS thread limit can be read (BLAS invisible to
#: threadpoolctl, or an OpenBLAS whose build options do not name it)
FALLBACK_MAX_WORKERS = 32
_max_workers = None
_max_workers_lock = threading.Lock()


def available():
    """threadpoolctl usable: installed, with ``ThreadpoolController.limit``
    (3.1 or later is required; an older copy left by an editable or
    ``--no-deps`` install counts as missing)."""
    return (threadpool_limits is not None and ThreadpoolController is not None
            and hasattr(ThreadpoolController, "limit"))


def warn_unavailable(workers=None):
    """One WARNING per process that threadpoolctl is missing or too old, so
    the BLAS cannot be pinned and the thread pools are off."""
    global _warned
    with _warned_lock:
        first, _warned = not _warned, True
    if first:
        logger.warning("threadpoolctl >= 3.1 is not available (missing or older): the BLAS "
                       "cannot be pinned to one thread around the batched small-matrix "
                       "sections, and the thread-parallel RPA solve and bond dressing are "
                       "disabled%s, so these run serially; install or upgrade it with "
                       "pip install -U \"threadpoolctl>=3.1\"",
                       "" if workers is None else " ({} workers wanted)".format(workers))


def _parse_max_threads(config):
    """``MAX_THREADS`` of an ``openblas_get_config()`` string, or None."""
    if isinstance(config, bytes):
        config = config.decode("ascii", "replace")
    m = re.search(r"MAX_THREADS=(\d+)", config or "")
    return int(m.group(1)) if m else None


#: the ``openblas_get_config`` spellings threadpoolctl recognises: prefix
#: ``""`` or ``"scipy_"``, suffix ``""``, ``"64_"`` or ``"_64"``
_CONFIG_SYMBOLS = tuple(prefix + "openblas_get_config" + suffix
                        for prefix in ("", "scipy_") for suffix in ("", "64_", "_64"))


def _openblas_config(controller):
    """The ``openblas_get_config()`` string of a threadpoolctl OpenBLAS
    controller, or None when no config symbol is found."""
    func = None
    get_symbol = getattr(controller, "_get_symbol", None)    # threadpoolctl >= 3.5
    if get_symbol is not None:
        func = get_symbol("openblas_get_config")
    if func is None:
        dynlib = getattr(controller, "dynlib", None)
        for name in _CONFIG_SYMBOLS:
            func = getattr(dynlib, name, None)
            if func is not None:
                break
    if func is None:
        return None
    func.restype = ctypes.c_char_p
    return func()


def _lib_controllers():
    return ThreadpoolController().lib_controllers


def _cap_from_libs(libs):
    """``(cap, known)``: the smallest ``MAX_THREADS - 1`` among the OpenBLAS
    libraries that report it, and :data:`FALLBACK_MAX_WORKERS` for every one
    that does not (or when no OpenBLAS is seen at all: MKL, Accelerate);
    ``known`` is True when the cap comes from a reported limit."""
    caps = []
    unknown = False
    for lib in libs:
        if getattr(lib, "internal_api", None) != "openblas":
            continue
        try:
            limit = _parse_max_threads(_openblas_config(lib))
        except Exception:  # pragma: no cover - depends on the BLAS build
            limit = None
        if limit is None:
            unknown = True
        else:
            caps.append(max(1, limit - 1))
    if caps and (not unknown or min(caps) <= FALLBACK_MAX_WORKERS):
        return min(caps), True
    return (min(caps + [FALLBACK_MAX_WORKERS]) if caps else FALLBACK_MAX_WORKERS), False


def _blas_cap():
    """:func:`_cap_from_libs` over the loaded libraries; the fallback when
    threadpoolctl is unusable or the query fails."""
    if not available():
        return FALLBACK_MAX_WORKERS, False
    try:
        return _cap_from_libs(_lib_controllers())
    except Exception:  # pragma: no cover - depends on the BLAS build
        return FALLBACK_MAX_WORKERS, False


def max_workers():
    """Most worker threads a threaded path starts: one below the OpenBLAS
    ``MAX_THREADS`` (the workers and the calling thread all call the BLAS),
    and :data:`FALLBACK_MAX_WORKERS` for a library whose limit cannot be
    read. Read once per process."""
    return _cap()[0]


def _cap():
    global _max_workers
    with _max_workers_lock:
        if _max_workers is None:
            _max_workers = _blas_cap()
        return _max_workers


def cap_workers(workers, warn=True):
    """``workers`` bounded by :func:`max_workers`; one WARNING per requested
    count when it is reduced (``warn`` False for a default, not a request)."""
    cap, known = _cap()
    if workers <= cap:
        return workers
    if warn:
        with _warned_lock:
            first = workers not in _warned_caps
            _warned_caps.add(workers)
        if first:
            if known:
                logger.warning("%d worker threads requested; using %d, one below the "
                               "MAX_THREADS build limit of the loaded OpenBLAS", workers, cap)
            else:
                logger.warning("%d worker threads requested; the BLAS thread limit could not "
                               "be read, so a conservative cap of %d is used", workers, cap)
    return cap


_controller = None


def _blas_controller():
    """A ``ThreadpoolController`` built once per process. Entering a limit
    through it costs microseconds and about 1 kB, against about a millisecond
    and 10 kB for ``threadpool_limits``, which rescans the loaded libraries
    on every call (it sits on per-iteration paths and in traced solves)."""
    global _controller
    if _controller is None:
        _controller = ThreadpoolController()
    return _controller


@contextlib.contextmanager
def single_blas_thread():
    """Run the block with the BLAS pinned to one thread (process-wide, one
    caller at a time); without a usable threadpoolctl a no-op after one
    warning per process. numpy's stacked small-matrix LAPACK calls are
    several times slower on a multithreaded OpenBLAS, and the pinned result
    equals the threaded paths' bit for bit."""
    if not available():
        warn_unavailable()
        yield
        return
    with _run_lock:
        with _blas_controller().limit(limits=1, user_api="blas"):
            yield


def validate_fft_workers(value, name="fft_workers", allow_zero=True, allow_str=True):
    """``value`` as an int, checked once when a solver reads its
    configuration (issue #391): a positive count, ``0`` (serial, like ``1``;
    refused with ``allow_zero=False``), or ``-k`` with
    ``1 <= k <= cpu_count`` (SciPy's rule). An integral number of any type
    (``4``, ``4.0``, ``numpy.int64(4)``) is accepted; so is an integer
    string such as ``"4"`` unless ``allow_str`` is False (the solvers read
    it with ``int()`` and always accepted it; the bond pairing controls did
    not). Everything else -- a bool, a fractional or non-finite number, or a
    value below ``-cpu_count``, which ``scipy.fft`` would refuse only at the
    first FFT -- raises ``ValueError`` naming ``name``. The value is
    returned unresolved: the FFTs pass a negative one to ``scipy.fft``."""
    ncpu = os.cpu_count() or 1
    iv = None
    bad = isinstance(value, (bool, np.bool_)) or (isinstance(value, str) and not allow_str)
    if not bad:
        try:
            iv = int(value)
            # every non-string value must equal its integer part: catches
            # 1.5 of any numeric type (numpy, Decimal, Fraction), not just float
            bad = not isinstance(value, str) and bool(iv != value)
        except (TypeError, ValueError, OverflowError):
            bad = True
    if not bad and (iv < -ncpu or (iv == 0 and not allow_zero)):
        bad = True
    if bad:
        raise ValueError("{} must be an integer: a positive count, {}or -k with "
                         "1 <= k <= {} (the number of cores; -1 is every core); got {!r}"
                         .format(name, "0 (serial), " if allow_zero else "", ncpu, value))
    return iv


def resolve_scipy_workers(workers):
    """The number of threads a ``fft_workers`` value means, by SciPy's rule:
    a positive value as given, ``0`` as ``1`` (serial), ``-k`` as
    ``cpu_count + 1 - k`` (:func:`validate_fft_workers` refuses the rest).
    Shared with the FLEX start-up log line, so the two cannot drift."""
    w = validate_fft_workers(workers)
    if w >= 1:
        return w
    if w == 0:
        return 1
    return (os.cpu_count() or 1) + 1 + w


def _resolve_workers(workers):
    if workers is None:
        return 1
    return resolve_scipy_workers(workers)


def _effective_workers(workers):
    w = _resolve_workers(workers)
    if w > 1 and not available():
        warn_unavailable(w)
        return 1
    return cap_workers(w) if w > 1 else w


def _pool(w):
    with _pools_lock:
        if w not in _pools:
            _pools[w] = ThreadPoolExecutor(max_workers=w, thread_name_prefix="hwave-la")
        return _pools[w]


def _split(n, nchunks):
    nchunks = max(1, min(nchunks, n))
    edges = [n * i // nchunks for i in range(nchunks + 1)]
    return [slice(edges[i], edges[i + 1]) for i in range(nchunks)]


def _nchunks(rows, workers, min_rows):
    if min_rows is None:
        min_rows = _MIN_ROWS
    return max(1, min(workers, rows // max(1, int(min_rows))))


def _row_slices(n, workers, min_rows):
    return _split(n, _nchunks(n, workers, min_rows))


def _run(tasks, w):
    with _run_lock, _blas_controller().limit(limits=1, user_api="blas"):
        futures = [_pool(w).submit(t) for t in tasks]
        # join every future before the BLAS limit is restored, then re-raise the first error
        wait(futures)
        return [f.result() for f in futures]


def _take(arr, axis, sl):
    if arr.shape[axis] == 1:
        return arr
    idx = [slice(None)] * arr.ndim
    idx[axis] = sl
    return arr[tuple(idx)]


def _align(a, b):
    nd = max(a.ndim, b.ndim)
    return (a.reshape((1,) * (nd - a.ndim) + a.shape),
            b.reshape((1,) * (nd - b.ndim) + b.shape))


def _batch_axis(shape, workers):
    """Axis (among the leading batch axes) to cut: the first one long enough
    for every worker, else the longest."""
    lead = shape[:-2]
    for ax, n in enumerate(lead):
        if n >= workers:
            return ax
    return max(range(len(lead)), key=lambda ax: lead[ax])


def run_slices(n, work, *, stack=1, workers=None, min_rows=None, split=1):
    """Call ``work(slice)`` on contiguous slices covering ``range(n)``, in
    worker threads when more than one chunk results. ``stack`` is the number
    of matrices behind one index of the axis; ``min_rows`` counts matrices.
    ``split`` cuts every worker's share further (smaller scratch per task).
    ``work`` must write only to its own slice and must not enter
    :func:`single_blas_thread` or another threaded call. The first error
    in slice order is re-raised once every chunk has finished."""
    w = _effective_workers(workers)
    nch = min(n, _nchunks(n * stack, w, min_rows)) if w > 1 else 1
    if nch > 1:
        nch = min(n, nch * split)
    if nch <= 1:
        work(slice(0, n))
        return
    _run([(lambda s=s: work(s)) for s in _split(n, nch)], w)


def eigvals(a, *, workers=None, min_rows=None):
    """``numpy.linalg.eigvals`` of a complex128 stack ``(..., n, n)``."""
    a = np.asarray(a)
    if _effective_workers(workers) == 1 or a.ndim < 3 or a.dtype != np.complex128:
        return np.linalg.eigvals(a)
    flat = a.reshape((-1,) + a.shape[-2:])
    out = np.empty(flat.shape[:2], dtype=np.complex128)

    def work(s):
        out[s] = np.linalg.eigvals(flat[s])

    run_slices(flat.shape[0], work, workers=workers, min_rows=min_rows)
    return out.reshape(a.shape[:-1])


def solve(a, b, *, workers=None, min_rows=None):
    w = _effective_workers(workers)
    a = np.asarray(a)
    b = np.asarray(b)
    if w == 1 or a.ndim != 3 or b.ndim != 3 or a.shape[0] != b.shape[0]:
        return np.linalg.solve(a, b)
    sl = _row_slices(a.shape[0], w, min_rows)
    if len(sl) == 1:
        return np.linalg.solve(a, b)
    parts = _run([(lambda s=s: np.linalg.solve(a[s], b[s])) for s in sl], w)
    return np.concatenate(parts, axis=0)


def svdvals(a, *, workers=None, min_rows=None):
    w = _effective_workers(workers)
    a = np.asarray(a)
    if w == 1 or a.ndim != 3:
        return np.linalg.svd(a, compute_uv=False)
    sl = _row_slices(a.shape[0], w, min_rows)
    if len(sl) == 1:
        return np.linalg.svd(a, compute_uv=False)
    parts = _run([(lambda s=s: np.linalg.svd(a[s], compute_uv=False)) for s in sl], w)
    return np.concatenate(parts, axis=0)


def matmul(a, b, *, workers=None, min_rows=None):
    w = _effective_workers(workers)
    a = np.asarray(a)
    b = np.asarray(b)
    if w == 1 or a.ndim < 2 or b.ndim < 2 or (a.ndim < 3 and b.ndim < 3):
        return a @ b
    a, b = _align(a, b)
    lead = np.broadcast_shapes(a.shape[:-2], b.shape[:-2])
    rows = int(np.prod(lead))
    nch = _nchunks(rows, w, min_rows)
    if nch == 1:
        return a @ b
    ax = _batch_axis(lead + (0, 0), nch)
    sl = _split(lead[ax], nch)
    out = np.empty(lead + (a.shape[-2], b.shape[-1]), dtype=np.result_type(a, b))

    def work(s):
        o = [slice(None)] * out.ndim
        o[ax] = s
        np.matmul(_take(a, ax, s), _take(b, ax, s), out=out[tuple(o)])

    _run([(lambda s=s: work(s)) for s in sl], w)
    return out


def sandwich(left, x, right, *, workers=None, min_rows=None):
    """``left[None] @ x @ right[None]`` (left-associated), ``left`` and
    ``right`` `(nvol, n, n)`, ``x`` `(nb, nvol, n, n)`."""
    w = _effective_workers(workers)
    left = np.asarray(left)
    x = np.asarray(x)
    right = np.asarray(right)
    L, R = left[None], right[None]
    nch = _nchunks(x.shape[0] * x.shape[1], w, min_rows) if w > 1 else 1
    if nch == 1:
        return L @ x @ R
    ax = 0 if x.shape[0] >= nch else 1
    sl = _split(x.shape[ax], nch)
    out = np.empty(x.shape, dtype=np.result_type(L, x, R))

    def work(s):
        o = [slice(None)] * out.ndim
        o[ax] = s
        out[tuple(o)] = _take(L, ax, s) @ x[tuple(o[:2])] @ _take(R, ax, s)

    _run([(lambda s=s: work(s)) for s in sl], w)
    return out
