#!/usr/bin/env python3
"""Benchmark: the spin-orbital bond FLEX on the host and on a CUDA device.

One FLEX solve (``[mode] enable_spin_orbital = true``,
``longitudinal_bond_channels = true``, fixed chemical potential) of a
benchmark fixture, in one of three modes:

* ``host``          -- numpy only (no ``gpu`` key);
* ``host_store``    -- ``gpu = true``, ``longitudinal_bond_store = "host"``:
  the bond store in host memory, the computation on the device;
* ``device_store``  -- ``gpu = true``, ``longitudinal_bond_store =
  "device"``: the bond store in device memory.

The GPU modes set ``gpu_required = true``. The fixtures
(``tests/so_bond_flex_fixtures.py``):

* ``--size small``: ``ZEEMAN_SZ_ALL`` (packed) / ``SOC_ALL_TYPES`` (dense)
  on an 8x8x1 mesh, one physical orbital, Nmat 64 by default;
* ``--size large``: ``BENCH_2ORB_PACKED`` / ``BENCH_2ORB_DENSE``, two
  physical orbitals on a 16x16x1 mesh, B = 5 bond channels, Nmat 512 by
  default.

The solve runs ``--maps + 1`` SCF maps; the first is the warm-up (kernel
compilation, FFT plans, pool growth). Reported per map: the wall time (from
the start of one SCF iteration to the start of the next) and the time of
every traced phase (the solver's phase tracer; on the device each phase
boundary synchronizes). Reported once: the median map time over the
measured maps, the median per-phase times, the logged transfer ESTIMATE of
the solve (also in bytes, from the admission), the bytes moved by ``backend.to_host`` / ``backend.to_device``
and the pinned stager per measured map (direct ``xp.asarray`` calls of the
solver are not counted), the largest total of the default memory pool seen
at a phase boundary, and the admission (placement, compute, batch).

Output: JSON lines on stdout (``"kind": "map"`` per map and one
``"kind": "summary"``), also appended to ``--json`` when given. Other
output of the solver may follow on stdout; select the lines starting with
``{``.

The last map of a solve (the map of ``IterationMax``) decomposes every
guarded block exactly (``longitudinal_bond_guard_exact`` acts as
``"always"`` there), the other maps on the device only the blocks the
interval cannot pass. With ``--maps 3`` or more the median is a map of the
regular kind; with ``--maps 2`` it is the mean of one regular and one last
map.

Usage (from the repository root; the script puts ``src`` and the root on
``sys.path`` itself)::

    python benchmarks/bench_so_bond_flex_gpu.py \\
        --layout packed --size large --nmat 64 --mode device_store --maps 3

The script neither sets nor checks ``OPENBLAS_NUM_THREADS``: for the GPU
arms set it to 1; for the host arm set it (and ``--fft-workers``) to the
node's physical core count.
"""
import argparse
import contextlib
import json
import logging
import os
import platform
import re
import statistics
import sys
import tempfile
import threading
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
for p in (os.path.join(ROOT, "src"), ROOT):
    if p not in sys.path:
        sys.path.insert(0, p)

import numpy as np  # noqa: E402

MODES = ("host", "host_store", "device_store")
DEFAULT_NMAT = {"small": 64, "large": 512}
_ESTIMATE = re.compile(r"transfer \(ESTIMATE\): per SCF map ([0-9.eE+-]+) GiB host-to-device, "
                       r"([0-9.eE+-]+) GiB device-to-host")


def fixture_of(layout, size):
    from tests import so_bond_flex_fixtures as X
    if size == "small":
        return X.bench_small(layout)
    return {"packed": X.BENCH_2ORB_PACKED, "dense": X.BENCH_2ORB_DENSE}[layout]


def mode_param(mode):
    if mode == "host":
        return {}
    store = {"host_store": "host", "device_store": "device"}[mode]
    return {"GPU": True, "GPU_Required": True, "Longitudinal_Bond_Store": store}


class _Records(logging.Handler):
    def __init__(self):
        super().__init__(level=logging.INFO)
        self.messages = []

    def emit(self, record):
        try:
            self.messages.append(record.getMessage())
        except Exception:                       # noqa: BLE001
            pass


class PhaseTimer:
    """The solver's phase tracer: ``(phase, t_enter, t_exit)`` of every
    traced phase; on the device each boundary synchronizes and samples the
    default pool's total."""

    def __init__(self, cupy=None):
        self.cupy = cupy
        self.events = []
        self.peak_pool = 0

    def _sync(self):
        if self.cupy is not None:
            self.cupy.cuda.Device().synchronize()
            self.peak_pool = max(self.peak_pool,
                                 int(self.cupy.get_default_memory_pool().total_bytes()))

    @contextlib.contextmanager
    def __call__(self, phase):
        self._sync()
        t0 = time.perf_counter()
        try:
            yield
        finally:
            self._sync()
            self.events.append((phase, t0, time.perf_counter()))


class TransferCounter:
    """Bytes of arrays with ``ndim > 0`` moved by ``backend.to_host`` /
    ``backend.to_device`` and by the pinned stager, with their time; a call
    inside another counted call is not counted again."""

    def __init__(self):
        self.records = []           # (time, direction, bytes)
        self._local = threading.local()

    def _wrap(self, fn, direction_of):
        counter = self

        def wrapper(*args, **kwargs):
            depth = getattr(counter._local, "depth", 0)
            counter._local.depth = depth + 1
            try:
                if depth == 0:
                    d = direction_of(*args, **kwargs)
                    if d is not None:
                        counter.records.append((time.perf_counter(),) + d)
                return fn(*args, **kwargs)
            finally:
                counter._local.depth = depth
        return wrapper

    @contextlib.contextmanager
    def installed(self):
        from hwave.solver import backend, staging
        real_host, real_dev = backend.to_host, backend.to_device
        real_c2h, real_s2d = staging.PinnedStager.copy_to_host, staging.PinnedStager.to_device

        def host_dir(arr, *a, **k):
            if backend.array_module_of(arr) is not np and getattr(arr, "ndim", 0) > 0:
                return ("d2h", int(arr.nbytes))
            return None

        def dev_dir(arr, xp, *a, **k):
            if xp is not np and backend.array_module_of(arr) is np and np.ndim(arr) > 0:
                return ("h2d", int(np.asarray(arr).nbytes))
            return None

        def c2h_dir(self_, src, dst, *a, **k):
            return ("d2h", int(src.nbytes)) if getattr(src, "ndim", 0) > 0 else None

        def s2d_dir(self_, src, *a, **k):
            return ("h2d", int(src.nbytes)) if getattr(src, "ndim", 0) > 0 else None

        backend.to_host = self._wrap(real_host, host_dir)
        backend.to_device = self._wrap(real_dev, dev_dir)
        staging.PinnedStager.copy_to_host = self._wrap(real_c2h, c2h_dir)
        staging.PinnedStager.to_device = self._wrap(real_s2d, s2d_dir)
        try:
            yield self
        finally:
            backend.to_host, backend.to_device = real_host, real_dev
            staging.PinnedStager.copy_to_host = real_c2h
            staging.PinnedStager.to_device = real_s2d

    def between(self, t0, t1):
        out = {"h2d": 0, "d2h": 0}
        for t, d, n in self.records:
            if t0 <= t < t1:
                out[d] += n
        return out


def map_intervals(events):
    """``[(t0, t1)]`` of every SCF map: from the entry of a ``green_mu``
    phase to the entry of the next one; the last map ends at the last exit
    of a phase before ``post_scf``."""
    starts = [t0 for ph, t0, _ in events if ph == "green_mu"]
    if not starts:
        return []
    post = [t0 for ph, t0, _ in events if ph == "post_scf"]
    stop = post[0] if post else float("inf")
    last = max(t1 for ph, t0, t1 in events if t0 >= starts[-1] and t1 <= stop)
    return list(zip(starts, starts[1:] + [last]))


def phase_times(events, t0, t1):
    out = {}
    for ph, a, b in events:
        if t0 <= a < t1:
            out[ph] = out.get(ph, 0.0) + (b - a)
    return out


def _versions(cupy):
    import scipy
    v = {"python": platform.python_version(), "numpy": np.__version__,
         "scipy": scipy.__version__}
    if cupy is not None:
        try:
            v["cupy"] = cupy.__version__
            v["cuda_runtime"] = int(cupy.cuda.runtime.runtimeGetVersion())
            v["cuda_driver"] = int(cupy.cuda.runtime.driverGetVersion())
        except Exception:                       # noqa: BLE001 - informational only
            pass
    return v


def _device_name(cupy):
    if cupy is None:
        return None
    try:
        name = cupy.cuda.runtime.getDeviceProperties(cupy.cuda.Device().id)["name"]
    except Exception:                           # noqa: BLE001 - informational only
        return None
    return name.decode() if isinstance(name, bytes) else str(name)


def _emit(obj, path):
    line = json.dumps(obj, sort_keys=True)
    print(line, flush=True)
    if path:
        with open(path, "a") as f:
            f.write(line + "\n")


def run(args):
    from tests import so_bond_flex_fixtures as X
    fx = fixture_of(args.layout, args.size)
    nmat = args.nmat or DEFAULT_NMAT[args.size]
    cupy = None
    if args.mode != "host":
        from hwave.solver import backend
        cupy = backend._import_cupy()       # the module the solver's backend selects
    par = {"Nmat": nmat, "IterationMax": args.maps + 1, "fft_workers": args.fft_workers}
    if args.cap_gb is not None:
        par["longitudinal_bond_memory_cap_gb"] = args.cap_gb
    par.update(mode_param(args.mode))
    base = {"kind": "summary", "layout": args.layout, "size": args.size, "fixture": fx.name,
            "nmat": nmat, "nvol": fx.nvol, "nd": fx.nd, "mode": args.mode,
            "maps_requested": args.maps,
            "openblas_threads": os.environ.get("OPENBLAS_NUM_THREADS"),
            "fft_workers": args.fft_workers, "host": platform.node()}
    timer = PhaseTimer(cupy)
    records = _Records()
    root = logging.getLogger()
    level = root.level
    t_setup = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="bench_so_bond_flex_") as d:
        inp = X.write_flex_case(d, fx, param=par)
        out = inp["file"]["output"]["path_to_output"]
        os.makedirs(out, exist_ok=True)
        solver, green_info = X.build_solver(inp)
        solver._phase_tracer = timer
        root.addHandler(records)
        root.setLevel(logging.INFO)
        counter = TransferCounter()
        try:
            with counter.installed():
                t_solve = time.perf_counter()
                solver.solve(green_info, out)
                t_end = time.perf_counter()
        finally:
            root.removeHandler(records)
            root.setLevel(level)
    maps = map_intervals(timer.events)
    rows = []
    for i, (a, b) in enumerate(maps):
        tr = counter.between(a, b)
        row = {"kind": "map", "mode": args.mode, "layout": args.layout, "size": args.size,
               "nmat": nmat, "map": i, "warmup": i == 0, "wall_s": b - a,
               "phase_s": phase_times(timer.events, a, b), "transfer_bytes": tr}
        rows.append(row)
        _emit(row, args.json)
    measured = rows[1:]
    est = None
    for m in records.messages:
        hit = _ESTIMATE.search(m)
        if hit:
            est = {"h2d_gib": float(hit.group(1)), "d2h_gib": float(hit.group(2)), "line": m}
    phases = sorted({ph for r in measured for ph in r["phase_s"]})
    so_backend = getattr(solver, "_so_backend", None)
    adm = getattr(solver, "_so_admission", None)
    summary = dict(base)
    summary.update({
        "maps_run": len(rows),
        "scf_iterations": getattr(solver, "scf_iterations", None),
        "setup_s": t_solve - t_setup, "solve_s": t_end - t_solve,
        "warmup_s": rows[0]["wall_s"] if rows else None,
        "map_s": [r["wall_s"] for r in measured],
        "median_map_s": statistics.median([r["wall_s"] for r in measured]) if measured else None,
        "phase_median_s": {ph: statistics.median([r["phase_s"].get(ph, 0.0) for r in measured])
                           for ph in phases},
        "transfer_estimate": est,
        "transfer_estimate_bytes": (
            dict(zip(("h2d", "d2h"), (int(x) for x in so_backend.map_transfer)))
            if so_backend is not None and so_backend.compute == "device" else None),
        "device_need_bytes": getattr(so_backend, "device_need", None) if so_backend else None,
        "device_cap_bytes": getattr(so_backend, "device_cap", None) if so_backend else None,
        "transfer_measured_per_map_bytes": (
            {k: statistics.median([r["transfer_bytes"][k] for r in measured])
             for k in ("h2d", "d2h")} if measured else None),
        "transfer_measured_counts": "backend.to_host/to_device and the pinned stager",
        "peak_pool_bytes": timer.peak_pool if cupy is not None else None,
        "placement": getattr(so_backend, "placement", None) if so_backend else "host",
        "compute": getattr(so_backend, "compute", None) if so_backend else "host",
        "nb": getattr(getattr(adm, "plan", None), "nb", None),
        "layout_selected": getattr(adm, "layout", None),
        "device": _device_name(cupy), "versions": _versions(cupy), "error": None})
    _emit(summary, args.json)
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="The script neither sets nor checks the BLAS threads. For the GPU arms set "
               "OPENBLAS_NUM_THREADS=1; for the host arm set it to the physical core count. "
               "Give the host arm the same --fft-workers. Output: JSON lines on "
               "stdout (one \"kind\": \"map\" line per map and one \"kind\": \"summary\" "
               "line); select the lines starting with '{'. Use --maps 3 or more: the last "
               "map of a solve decomposes every guarded block exactly.")
    ap.add_argument("--layout", choices=("dense", "packed"), required=True,
                    help="the bond layout of the fixture: dense (spin-flip SOC) or packed "
                         "(S_z conserved)")
    ap.add_argument("--size", choices=("small", "large"), required=True,
                    help="small: one orbital, 8x8; large: two orbitals, 16x16, B = 5")
    ap.add_argument("--nmat", type=int, default=None,
                    help="Matsubara count (default: 64 small, 512 large)")
    ap.add_argument("--mode", choices=MODES, required=True,
                    help="host: numpy only; host_store: the bond store in host memory, the "
                         "computation on the device; device_store: the bond store in device "
                         "memory (both with gpu_required = true)")
    ap.add_argument("--maps", type=int, default=3,
                    help="measured maps after the warm-up (default 3; the last one decomposes "
                         "every guarded block exactly)")
    ap.add_argument("--fft-workers", type=int, default=1,
                    help="[mode.param] fft_workers (host FFT threads)")
    ap.add_argument("--cap-gb", type=float, default=None,
                    help="[mode.param] longitudinal_bond_memory_cap_gb (default: the solver's)")
    ap.add_argument("--json", default=None, help="append the JSON lines to this file")
    args = ap.parse_args(argv)
    if args.maps < 1:
        ap.error("--maps must be at least 1")
    try:
        return run(args)
    except Exception as exc:                    # noqa: BLE001 - reported as a JSON line
        _emit({"kind": "summary", "layout": args.layout, "size": args.size,
               "mode": args.mode, "nmat": args.nmat, "error": "{}: {}".format(
                   type(exc).__name__, exc), "traceback": traceback.format_exc()}, args.json)
        return 1


if __name__ == "__main__":
    sys.exit(main())
