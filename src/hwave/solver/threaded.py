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
threads calling it at once than that make it print ``precompiled NUM_THREADS
exceeded`` and crash (issue #391, 128 workers on a 128-core node).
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

logger = logging.getLogger("qlms.solver.threaded")

#: stacks shorter than this per chunk are not worth a thread
_MIN_ROWS = 256

_pools = {}
_pools_lock = threading.Lock()
# threadpool_limits is process-global: one caller at a time owns the pinned region
_run_lock = threading.RLock()   # re-entrant: a pinned region may nest in another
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
    return threadpool_limits is not None


def warn_unavailable(workers):
    """One WARNING per process that the threaded paths are off for want of threadpoolctl."""
    global _warned
    with _warned_lock:
        first, _warned = not _warned, True
    if first:
        logger.warning("threaded linear algebra disabled (%d workers wanted): threadpoolctl "
                       "is not installed, so the RPA solve and the bond dressing run "
                       "serially; install it with pip install threadpoolctl", workers)


def _parse_max_threads(config):
    """``MAX_THREADS`` of an ``openblas_get_config()`` string, or None."""
    if isinstance(config, bytes):
        config = config.decode("ascii", "replace")
    m = re.search(r"MAX_THREADS=(\d+)", config or "")
    return int(m.group(1)) if m else None


def _openblas_config(controller):
    """The ``openblas_get_config()`` string of a threadpoolctl OpenBLAS controller."""
    get_symbol = getattr(controller, "_get_symbol", None)    # threadpoolctl >= 3.5
    func = get_symbol("openblas_get_config") if get_symbol is not None else None
    if func is None:
        dynlib = getattr(controller, "dynlib", None)
        for name in ("openblas_get_config", "openblas_get_config64_",
                     "scipy_openblas_get_config", "scipy_openblas_get_config64_"):
            func = getattr(dynlib, name, None)
            if func is not None:
                break
    if func is None:
        return None
    func.restype = ctypes.c_char_p
    return func()


def _openblas_max_threads():
    """The smallest ``MAX_THREADS`` among the loaded OpenBLAS builds; None when
    threadpoolctl sees no OpenBLAS or one of them does not report it."""
    if not available():
        return None
    try:
        from threadpoolctl import ThreadpoolController
        limits = []
        for lib in ThreadpoolController().lib_controllers:
            if lib.internal_api != "openblas":
                continue
            limit = _parse_max_threads(_openblas_config(lib))
            if limit is None:
                return None
            limits.append(limit)
        return min(limits) if limits else None
    except Exception:  # pragma: no cover - depends on the BLAS build
        return None


def max_workers():
    """Most worker threads a threaded path starts: one below the OpenBLAS
    ``MAX_THREADS`` (the workers and the calling thread all call the BLAS),
    else :data:`FALLBACK_MAX_WORKERS`. Read once per process."""
    global _max_workers
    with _max_workers_lock:
        if _max_workers is None:
            limit = _openblas_max_threads()
            _max_workers = max(1, limit - 1) if limit else FALLBACK_MAX_WORKERS
        return _max_workers


def cap_workers(workers, warn=True):
    """``workers`` bounded by :func:`max_workers`; one WARNING per requested
    count when it is reduced (``warn`` False for a default, not a request)."""
    cap = max_workers()
    if workers <= cap:
        return workers
    if warn:
        with _warned_lock:
            first = workers not in _warned_caps
            _warned_caps.add(workers)
        if first:
            logger.warning("%d worker threads requested, more than the BLAS allows; using %d "
                           "(one below the OpenBLAS MAX_THREADS build limit, or %d when it "
                           "cannot be read)", workers, cap, FALLBACK_MAX_WORKERS)
    return cap


_controller = None


def _blas_controller():
    """A ``ThreadpoolController`` built once per process. Entering a limit
    through it costs microseconds and about 1 kB, against about a millisecond
    and 10 kB for ``threadpool_limits``, which rescans the loaded libraries
    on every call (it sits on per-iteration paths and in traced solves)."""
    global _controller
    if _controller is None:
        from threadpoolctl import ThreadpoolController
        _controller = ThreadpoolController()
    return _controller


@contextlib.contextmanager
def single_blas_thread():
    """Run the block with the BLAS pinned to one thread (process-wide, one
    caller at a time); a no-op without threadpoolctl. numpy's stacked
    small-matrix LAPACK calls are several times slower on a multithreaded
    OpenBLAS, and the pinned result equals the threaded paths' bit for bit."""
    if threadpool_limits is None:
        yield
        return
    with _run_lock:
        with _blas_controller().limit(limits=1, user_api="blas"):
            yield


def _resolve_workers(workers):
    if workers is None:
        return 1
    workers = int(workers)
    if workers == -1:
        return os.cpu_count() or 1
    if workers < 1:
        raise ValueError("workers must be None, -1 or a positive integer; got {}".format(workers))
    return workers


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
    with _run_lock, threadpool_limits(limits=1, user_api="blas"):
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
