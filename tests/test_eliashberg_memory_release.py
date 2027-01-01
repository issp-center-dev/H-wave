"""Memory held while the dynamic Eliashberg step runs after FLEX (issue #393).

* the dynamic on-site solve drops the FLEX susceptibility and Green-function
  arrays it read from the archives once the pairing vertex and the pair
  bubble are built, so they are no longer referenced during the eigen solve;
* in ``hwave_tsweep`` no FLEX solver (and none of its arrays) is still
  referenced when the Eliashberg step of a rung starts;
* the available-memory figure of the guards is bounded by the process's
  cgroup memory limit (a fake cgroup tree, no real cgroup needed);
* one INFO line before the step reports the FLEX bytes still resident, the
  Eliashberg estimate and their sum.

The checks use weak references, never timing or RSS readings.
"""
import gc
import logging
import os
import weakref

import numpy as np
import pytest

from hwave.solver.eliashberg import dynamic as ed


try:
    import sparse_ir  # noqa: F401
    _HAVE_SPARSE_IR = True
except ImportError:
    _HAVE_SPARSE_IR = False


@pytest.fixture(scope="module")
def flex_outdir(tmp_path_factory):
    from tests.test_eliashberg_ir import _run_flex_to
    out = str(tmp_path_factory.mktemp("flex393"))
    _run_flex_to(out, nmat=64)
    return out


def _dyn_input(outdir, extra=None):
    from tests.test_eliashberg_ir import BETA_T, LX, LY
    eli = {"chi0q_mode": "flex", "frequency": "dynamic",
           "pairing_type": "singlet", "solver_mode": "eigenvalue",
           "num_eigenvalues": 2}
    eli.update(extra or {})
    return {"mode": {"param": {"T": BETA_T, "mu": 0.0,
                               "CellShape": [LX, LY, 1], "SubShape": [1, 1, 1],
                               "Nmat": 64}},
            "file": {"input": {"path_to_flex_output": outdir,
                               "interaction": {
                                   "path_to_input": "tests/rpa/input",
                                   "Geometry": "geom.dat",
                                   "Transfer": "transfer.dat",
                                   "CoulombIntra": "coulombintra.dat"}},
                     "output": {"path_to_output": outdir}},
            "eliashberg": eli}


def _spy_archive_lifetimes(monkeypatch):
    """Weak references to every array the solve read from the FLEX archives
    (and, on the IR path, to their compressed node forms), and the list of
    which of them are still alive when the eigen solve starts."""
    refs, alive_at_solve = [], []
    real_load = ed.load_flex_chi_dynamic

    def load(*a, **k):
        out = real_load(*a, **k)
        refs.extend((name, weakref.ref(arr)) for name, arr
                    in zip(("chiq_s", "chiq_c", "green"), out[:3])
                    if arr is not None)
        return out

    real_compress = ed._ir_compress

    def compress(arr, ax, nmat, label, *a, **k):
        out = real_compress(arr, ax, nmat, label, *a, **k)
        nodes = out[0] if isinstance(out, tuple) else out
        refs.append((label + " (IR nodes)", weakref.ref(nodes)))
        return out

    real_run = ed.run_leading_eigenproblem

    def run(*a, **k):
        alive_at_solve.extend(name for name, r in refs if r() is not None)
        return real_run(*a, **k)

    monkeypatch.setattr(ed, "load_flex_chi_dynamic", load)
    monkeypatch.setattr(ed, "_ir_compress", compress)
    monkeypatch.setattr(ed, "run_leading_eigenproblem", run)
    return refs, alive_at_solve


def test_dynamic_solve_drops_archive_arrays_before_eigensolve(flex_outdir,
                                                              monkeypatch):
    refs, alive = _spy_archive_lifetimes(monkeypatch)
    ed.solve_dynamic(_dyn_input(flex_outdir))
    assert [name for name, _ in refs] == ["chiq_s", "chiq_c", "green"]
    assert alive == [], (
        "FLEX archive arrays still referenced during the eigen solve: "
        "{}".format(alive))


@pytest.mark.skipif(not _HAVE_SPARSE_IR, reason="sparse-ir not installed")
def test_dynamic_ir_solve_drops_archive_arrays_before_eigensolve(flex_outdir,
                                                                 monkeypatch):
    refs, alive = _spy_archive_lifetimes(monkeypatch)
    ed.solve_dynamic(_dyn_input(flex_outdir, {"matsubara_basis": "ir"}))
    assert len(refs) == 6, refs
    assert alive == [], (
        "FLEX archive arrays still referenced during the eigen solve: "
        "{}".format(alive))


# ---------------------------------------------------------------------------
# hwave_tsweep: the FLEX solver of a rung is gone when its Eliashberg starts
# ---------------------------------------------------------------------------

def test_tsweep_releases_flex_solver_before_eliashberg(tmp_path, monkeypatch):
    import hwave.sc as sc
    import hwave.solver.flex as sol_flex
    import hwave.tsweep as ts
    from tests.test_qlms_run_result import _tiny_hubbard_flex_input

    solvers, seen = [], []
    real_init = sol_flex.FLEX.__init__

    def init(self, *a, **k):
        solvers.append(weakref.ref(self))
        real_init(self, *a, **k)
        # one large array on the solver, as a stand-in for its FLEX tensors
        self._issue393_marker = np.ones(1 << 16)
        solvers.append(weakref.ref(self._issue393_marker))

    def fake_eliashberg(eli_dict):
        seen.append(([r() is not None for r in solvers],
                     sol_flex.resident_solver_bytes()))
        raise RuntimeError("stop after the check")

    monkeypatch.setattr(sol_flex.FLEX, "__init__", init)
    monkeypatch.setattr(sc, "calc_eliashberg", fake_eliashberg)
    base = _tiny_hubbard_flex_input(tmp_path, T=4.0, itermax=5)
    base["file"]["output"]["chi0q"] = "chi0q"  # static load reads this archive
    base["eliashberg"] = {"frequency": "static", "solver_mode": "eigenvalue"}
    base["continuation"] = {"temperatures": [4.0, 3.0], "output_dir": "sw",
                            "run_eliashberg": True, "warm_start": True,
                            "seed_gap": False, "summary_file": "l.dat"}
    # solvers that earlier tests of the same process still hold count too;
    # none of this sweep's may add to them
    gc.collect()
    baseline = sol_flex.resident_solver_bytes()
    ts.run(base, base_dir=str(tmp_path), keep_going=True)
    assert len(seen) == 2
    for alive, resident in seen:
        assert alive and not any(alive), alive
        assert resident <= baseline


def test_resident_solver_bytes_counts_live_flex_arrays():
    import hwave.solver.flex as sol_flex
    gc.collect()
    before = sol_flex.resident_solver_bytes()

    class _Probe:
        pass

    obj = _Probe()
    obj.big = np.zeros(1000)                       # 8000 bytes
    obj.nested = {"a": np.zeros(500), "b": [np.zeros(250)]}
    obj.alias = obj.big                            # counted once
    sol_flex._LIVE_SOLVERS.add(obj)
    try:
        assert sol_flex.resident_solver_bytes() - before == 8000 + 4000 + 2000
    finally:
        sol_flex._LIVE_SOLVERS.discard(obj)
    del obj
    assert sol_flex.resident_solver_bytes() == before


# ---------------------------------------------------------------------------
# cgroup bound of the available memory
# ---------------------------------------------------------------------------

def _write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


GIB = 2 ** 30


def _v2_tree(tmp_path, leaf_max="max", parent_max=str(10 * GIB),
             parent_current=str(4 * GIB), inactive=str(1 * GIB)):
    root = str(tmp_path / "cg")
    proc = str(tmp_path / "proc_self_cgroup")
    _write(proc, "0::/job.123/step_0\n")
    _write(os.path.join(root, "job.123", "memory.max"), parent_max + "\n")
    _write(os.path.join(root, "job.123", "memory.current"), parent_current + "\n")
    _write(os.path.join(root, "job.123", "memory.stat"),
           "anon 100\ninactive_file {}\nactive_file 7\n".format(inactive))
    _write(os.path.join(root, "job.123", "step_0", "memory.max"), leaf_max + "\n")
    _write(os.path.join(root, "job.123", "step_0", "memory.current"),
           str(2 * GIB) + "\n")
    _write(os.path.join(root, "memory.max"), "max\n")     # the tree root: unlimited
    return root, proc


def test_cgroup_v2_bound_walks_up_to_the_limited_ancestor(tmp_path):
    root, proc = _v2_tree(tmp_path)
    got = ed._cgroup_available_bytes(root=root, proc_cgroup=proc)
    assert got is not None
    avail, where = got
    # 10 GiB limit - (4 GiB usage - 1 GiB reclaimable page cache)
    assert avail == 7 * GIB
    assert "job.123" in where and "memory.max" in where


def test_cgroup_v2_tightest_level_wins(tmp_path):
    root, proc = _v2_tree(tmp_path, leaf_max=str(3 * GIB))
    avail, where = ed._cgroup_available_bytes(root=root, proc_cgroup=proc)
    assert avail == 1 * GIB             # 3 GiB - 2 GiB at the leaf
    assert "step_0" in where


def test_cgroup_unlimited_or_missing_is_ignored(tmp_path):
    root, proc = _v2_tree(tmp_path, parent_max="max")
    assert ed._cgroup_available_bytes(root=root, proc_cgroup=proc) is None
    # a "huge" v1-style value means unlimited too
    root, proc = _v2_tree(tmp_path / "h", parent_max=str(2 ** 63 - 4096))
    assert ed._cgroup_available_bytes(root=root, proc_cgroup=proc) is None
    # no cgroup files at all (macOS): silently None
    assert ed._cgroup_available_bytes(root=str(tmp_path / "none"),
                                      proc_cgroup=str(tmp_path / "nofile")) is None


def test_cgroup_v1_memory_controller(tmp_path):
    root = str(tmp_path / "cg")
    proc = str(tmp_path / "proc_self_cgroup")
    _write(proc, "12:pids:/pbs_jobs/42\n5:cpuset,memory:/pbs_jobs/42\n1:name=systemd:/x\n")
    d = os.path.join(root, "memory", "pbs_jobs", "42")
    _write(os.path.join(d, "memory.limit_in_bytes"), str(8 * GIB) + "\n")
    _write(os.path.join(d, "memory.usage_in_bytes"), str(3 * GIB) + "\n")
    _write(os.path.join(d, "memory.stat"), "cache 5\ntotal_inactive_file {}\n".format(GIB))
    _write(os.path.join(root, "memory", "memory.limit_in_bytes"),
           "9223372036854771712\n")
    avail, where = ed._cgroup_available_bytes(root=root, proc_cgroup=proc)
    assert avail == 6 * GIB
    assert "memory.limit_in_bytes" in where


def test_cgroup_container_namespace_falls_back_to_the_mount_root(tmp_path):
    """Inside a container /proc/self/cgroup may name a host path that is not
    visible under the mount; the mount root is then the process's cgroup."""
    root = str(tmp_path / "cg")
    proc = str(tmp_path / "proc_self_cgroup")
    _write(proc, "0::/kubepods/pod1/abc\n")
    _write(os.path.join(root, "memory.max"), str(5 * GIB) + "\n")
    _write(os.path.join(root, "memory.current"), str(1 * GIB) + "\n")
    avail, _ = ed._cgroup_available_bytes(root=root, proc_cgroup=proc)
    assert avail == 4 * GIB


def test_guard_uses_the_tighter_cgroup_bound(tmp_path, monkeypatch, caplog):
    monkeypatch.setattr(ed, "_LAST_BOUND_LOGGED", [None])
    root, proc = _v2_tree(tmp_path)                # cgroup: 7 GiB available
    monkeypatch.setattr(ed, "_CGROUP_ROOT", root)
    monkeypatch.setattr(ed, "_PROC_SELF_CGROUP", proc)
    monkeypatch.setattr(ed, "_node_available_bytes", lambda: 100 * GIB)
    with caplog.at_level(logging.INFO, logger="qlms"):
        assert ed._available_ram_bytes() == 7 * GIB
    assert "cgroup" in caplog.text
    # norb=4, Nk=512, nmat=1024 needs ~6.8 GiB > 0.8 x 7 GiB: refused
    need = ed.estimate_memory_bytes(4, 512, 1024)
    assert 0.8 * 7 * GIB < need < 0.8 * 100 * GIB
    with pytest.raises(MemoryError) as exc:
        ed.check_memory(4, 512, 1024)
    msg = str(exc.value)
    assert "mem_limit_gb" in msg and "cgroup" in msg
    assert "share one node" in msg and "fewer of them at the same time" in msg
    # an explicit mem_limit_gb keeps its meaning: the cgroup is not consulted
    ed.check_memory(4, 512, 1024, mem_limit_gb=50)


def test_guard_node_bound_when_tighter(tmp_path, monkeypatch, caplog):
    monkeypatch.setattr(ed, "_LAST_BOUND_LOGGED", [None])
    root, proc = _v2_tree(tmp_path)                # cgroup: 7 GiB available
    monkeypatch.setattr(ed, "_CGROUP_ROOT", root)
    monkeypatch.setattr(ed, "_PROC_SELF_CGROUP", proc)
    monkeypatch.setattr(ed, "_node_available_bytes", lambda: 2 * GIB)
    with caplog.at_level(logging.INFO, logger="qlms"):
        assert ed._available_ram_bytes() == 2 * GIB
    assert "node" in caplog.text


def test_guard_without_cgroup_uses_node_memory(tmp_path, monkeypatch):
    monkeypatch.setattr(ed, "_CGROUP_ROOT", str(tmp_path / "absent"))
    monkeypatch.setattr(ed, "_PROC_SELF_CGROUP", str(tmp_path / "absent_file"))
    monkeypatch.setattr(ed, "_node_available_bytes", lambda: 3 * GIB)
    assert ed._available_ram_bytes() == 3 * GIB


def test_so_guard_shares_the_cgroup_bound(tmp_path, monkeypatch):
    from hwave.solver.eliashberg import dynamic_so as dso
    root, proc = _v2_tree(tmp_path)
    monkeypatch.setattr(ed, "_CGROUP_ROOT", root)
    monkeypatch.setattr(ed, "_PROC_SELF_CGROUP", proc)
    monkeypatch.setattr(ed, "_node_available_bytes", lambda: 100 * GIB)
    with pytest.raises(MemoryError, match="cgroup"):
        dso.check_memory(6 * GIB, None)
    dso.check_memory(5 * GIB, None)


# ---------------------------------------------------------------------------
# the per-case INFO line
# ---------------------------------------------------------------------------

def test_per_case_memory_line(monkeypatch, caplog):
    import hwave.solver.flex as sol_flex
    monkeypatch.setattr(sol_flex, "resident_solver_bytes", lambda: 3 * GIB)
    need = ed.estimate_memory_bytes(2, 1024, 512)
    with caplog.at_level(logging.INFO, logger="qlms"):
        ed.check_memory(2, 1024, 512, mem_limit_gb=0)
    lines = [r.getMessage() for r in caplog.records
             if "per-case memory" in r.getMessage()]
    assert len(lines) == 1, caplog.text
    line = lines[0]
    assert "FLEX arrays still resident 3.00 GiB" in line
    assert "{:.2f} GiB".format(need / GIB) in line
    assert "sum {:.2f} GiB".format((need + 3 * GIB) / GIB) in line


def test_per_case_memory_line_so(monkeypatch, caplog):
    from hwave.solver.eliashberg import dynamic_so as dso
    import hwave.solver.flex as sol_flex
    monkeypatch.setattr(sol_flex, "resident_solver_bytes", lambda: 0)
    with caplog.at_level(logging.INFO, logger="qlms"):
        dso.check_memory(2 * GIB, 0)
    assert sum("per-case memory" in r.getMessage() for r in caplog.records) == 1
    assert "sum 2.00 GiB" in caplog.text


# ---------------------------------------------------------------------------
# the estimate follows the measured stages of the on-site dynamic solve
# ---------------------------------------------------------------------------

def test_estimate_formula_pinned_by_hand(monkeypatch):
    """norb = 2, Nk = 64, Nmat = 1024, a spin-orbital (reduced FLEX) archive
    (nd = 2 norb = 4), default solver settings (eigenvalue, arnoldi,
    num_eigenvalues = 10). T4 = 16 * 2^4 * 64 * 1024 bytes = 16 MiB, one gap
    vector g = T4 / 4, n = 262144:

    * load: chi_s, chi_c expanded (2 T4), both raw archives (2 * T4), G: 4.25 T4
    * vertex 3.25 T4, pair bubble 2.5 T4, transform 5 T4 + g = 5.25 T4
    * eigen, scipy >= 1.17: ncv(10) = 21, ncv(6) = 20, kernel work 6;
      ARPACK(10) = max(21 + 5 + 6, 21 + 10 + 5) = 36, ARPACK(6) =
      max(20 + 5 + 6, 20 + 6 + 5) = 31; the re-solve for the largest real
      part holds the first 10 vectors and its start vector: 10 + 1 + 36 = 47
      vectors; with the start gap, 2 T4 + 48 g = 14 T4.
    * eigen, scipy < 1.17 (its ARPACK extraction holds a second basis,
      2 ncv + 5): ARPACK(10) = max(32, 47) = 47, so 10 + 1 + 47 = 58 vectors,
      2 T4 + 59 g.
    """
    T4 = 16 * 2 ** 4 * 64 * 1024
    # every stage: S, C and the two static slices (4 x 16 x 2^4 x 64 bytes)
    # plus 1 MiB
    small = 4 * 16 * 2 ** 4 * 64 + 2 ** 20
    monkeypatch.setattr(ed, "_arpack_extraction_copies_basis", lambda: False)
    stages = ed.dynamic_memory_stages(2, 64, 1024, raw_nd=4)
    assert stages["load"] == int(4.25 * T4) + small
    assert stages["vertex"] == int(3.25 * T4) + small
    assert stages["pair bubble"] == int(2.5 * T4) + small
    assert stages["transform"] == int(5.25 * T4) + small
    assert stages["eigen solve"] == 14 * T4 + small
    assert ed.estimate_memory_bytes(2, 64, 1024, raw_nd=4) == 14 * T4 + small
    # iteration mode: the probes (11 vectors) and the iteration (13)
    it = ed.dynamic_memory_stages(2, 64, 1024, raw_nd=4,
                                  eli_param={"solver_mode": "iteration"})
    assert it["eigen solve"] == 2 * T4 + (1 + 13) * T4 // 4 + small
    # shift-invert with GMRES: start vector, ARPACK basis ncv + 5, the GMRES
    # workspace (26 vectors including its operator output) and the kernel
    # work plus the two vectors of the shifted operator
    si = ed.dynamic_memory_stages(2, 64, 1024, raw_nd=4, eli_param={
        "eigenvalue_method": "shift-invert-gmres", "num_eigenvalues": 2})
    assert si["eigen solve"] == (2 * T4 + (1 + 1 + 20 + 5 + 25 + 6 + 2) * T4 // 4
                                 + small)
    # the older ARPACK keeps a second basis during the extraction
    monkeypatch.setattr(ed, "_arpack_extraction_copies_basis", lambda: True)
    old = ed.dynamic_memory_stages(2, 64, 1024, raw_nd=4)
    assert old["eigen solve"] == 2 * T4 + 59 * T4 // 4 + small
    old_si = ed.dynamic_memory_stages(2, 64, 1024, raw_nd=4, eli_param={
        "eigenvalue_method": "shift-invert-gmres", "num_eigenvalues": 2})
    assert old_si["eigen solve"] == (2 * T4 + (1 + 1 + 20 + 5 + 25 + 6 + 2) * T4 // 4
                                     + small)  # the solve, not the extraction
    k2 = ed.eigen_work_vectors(262144, {"num_eigenvalues": 2})
    assert k2 == 2 + 1 + max(20 + 5 + 6, 2 * 20 + 5)      # 48


def test_arpack_extraction_mode_follows_scipy(monkeypatch):
    import scipy
    for version, copies in (("1.15.3", True), ("1.16.3", True), ("1.17.0", False),
                            ("1.17.1", False), ("2.0.0", False), ("garbage", True)):
        monkeypatch.setattr(scipy, "__version__", version)
        assert ed._arpack_extraction_copies_basis() is copies, version


def _measure_random_archive(tmp_path, extra):
    """(estimate, tracemalloc peak) of a dynamic solve on a random norb = 2,
    4x4, Nmat = 256 archive, after a warm-up run (imports and caches are not
    counted)."""
    import tracemalloc
    from tests.test_eliashberg_dynamic import _write_flex_fixture
    norb, L, nmat = 2, 4, 256
    _write_flex_fixture(tmp_path, nmat=nmat, norb=norb, Nx=L, Ny=L, Nz=1)
    eli = {"chi0q_mode": "flex", "frequency": "dynamic",
           "pairing_type": "singlet", "solver_mode": "eigenvalue"}
    eli.update(extra)
    inp = {"mode": {"param": {"T": 0.5, "CellShape": [L, L, 1],
                              "SubShape": [1, 1, 1], "Nmat": nmat,
                              "filling": 0.5}},
           "file": {"input": {"interaction": {
               "path_to_input": "tests/rpa/input", "Geometry": "geom_2orb.dat",
               "Transfer": "transfer_nonso_2orb.dat",
               "CoulombIntra": "coulombintra_2orb.dat"}},
               "output": {"path_to_output": str(tmp_path)}},
           "eliashberg": eli}
    return _measure(inp)


def _measure(inp):
    import tracemalloc
    seen = []
    real = ed.check_memory

    def spy(*a, **k):
        seen.append(ed.estimate_memory_bytes(
            *a[:3], **{key: v for key, v in k.items() if key != "mem_limit_gb"}))
        return real(*a, **k)

    ed.check_memory = spy
    try:
        ed.solve_dynamic(inp)                    # warm-up
        tracemalloc.start()
        try:
            ed.solve_dynamic(inp)
            peak = tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
    finally:
        ed.check_memory = real
    return seen[-1], peak


def test_estimate_covers_the_measured_peak(tmp_path):
    """tracemalloc, num_eigenvalues = 2: the estimate the guard uses is at
    least the measured peak, and not far above it."""
    est, peak = _measure_random_archive(tmp_path, {"num_eigenvalues": 2})
    assert est >= peak, (est, peak)
    assert est <= 1.5 * peak, (est, peak)


def test_estimate_covers_the_default_resolve(tmp_path):
    """The default num_eigenvalues = 10 on this archive: the which='LM' set
    has no positive channel eigenvalue, so the driver re-solves for the
    largest real part; the estimate still covers the peak."""
    est, peak = _measure_random_archive(tmp_path, {})
    assert est >= peak, (est, peak)
    assert est <= 1.5 * peak, (est, peak)


def test_ir_stage_formulas_pinned_by_hand():
    """The IR stages for norb = 2, Nk = 64, uniform archives at Nmat = 1024
    and run nodes (n_B, n_F, n_tau) = (15, 14, 14), and for IR-native
    archives on (17, 18) stored nodes with a 4096-point output grid and a
    seed."""
    norb, Nk = 2, 64

    def T(m):
        return 16 * norb ** 4 * Nk * m

    def g(m):
        return 16 * norb ** 2 * Nk * m

    small = 4 * T(1) + 2 ** 20
    st = ed.dynamic_memory_stages(norb, Nk, 1024, raw_nd=4,
                                  ir_nodes=(15, 14, 14, 15, 14))
    # the axes' cached uniform-grid matrices: bosonic with and without the
    # constant column, fermionic, and one pair being built
    mats = 16 * 1024 * (4 * 15 + 1) + 32 * 1024 * 14
    build = max(int(4.5 * 16 * 1024 * 15), 3 * 16 * 1024 * 14)
    # the uniform chi_s, chi_c, G; the contiguous copy of one channel; the
    # chunk buffers (one chunk = the whole tensor here); the bosonic nodes
    assert st["compress"] == (3 * T(1024) + g(1024) + int(1.25 * T(1024))
                              + T(15) + mats + build + small)
    assert "refit" not in st and "seed" not in st
    # the output holds the default 10 listed eigenvectors twice (as returned
    # and reordered), and the matrix that expands the gap (n_F x c)
    kept = 2 * 10 * g(14)
    expand = 16 * 14 * 1024
    assert st["output"] == (T(14) + T(14) + 2 * g(14) + 6 * g(1024)
                            + expand + kept + mats + small)
    assert st["vertex"] == 3 * T(15) + g(14) + mats + small
    nat = ed.dynamic_memory_stages(
        norb, Nk, 18, raw_nd=4, ir_nodes=(15, 14, 14), config_nmat=4096,
        ir_file_nodes=(17, 18), eli_param={"seed_eigenvector": "seed.npz"})
    assert "compress" not in nat
    assert nat["refit"] == 5 * T(17) + g(18) + 2 * T(15) + small
    # native: only the fermionic pair (32 c L_F), built by the seed (with
    # its 3 x 16 c L_F pseudo-inverse buffers) or by the output before the
    # densified gap exists
    pair, build_F = 32 * 4096 * 14, 3 * 16 * 4096 * 14
    expand = 16 * 14 * 4096
    # seeded: the pair is already built when the output runs
    assert nat["output"] == (T(14) + T(14) + 2 * g(14) + 6 * g(4096)
                             + expand + kept + pair + small)
    assert nat["seed"] == (T(15) + T(14) + g(14) + int(2.25 * g(4096))
                           + pair + build_F + small)
    assert nat["vertex"] == 3 * T(15) + g(14) + small
    # the seed's fit runs after the pair bubble: its cached fermionic pair is
    # resident through the transform and the eigen solve (once, not twice
    # in the output), but not in the vertex or pair-bubble stages
    W = int(np.ceil(6 * 14 / 14)) + 2
    # n = 3584, above the dense limit; the channel sector is below it, so its
    # dense fallback is the largest term
    dims = ed._sector_dimension_bounds(norb, Nk, 14)
    E = ed.eigen_work_vectors(norb ** 2 * Nk * 14, {"seed_eigenvector": "s"}, ir_work=W,
                              sector_dims=dims)
    assert E == -(-4 * dims[1] ** 2 // (norb ** 2 * Nk * 14))
    assert nat["transform"] == 2 * T(15) + T(14) + 3 * T(14) + g(14) + pair + small
    assert nat["eigen solve"] == T(14) + T(14) + g(14) * (1 + 1 + E) + pair + small
    assert nat["pair bubble"] == T(15) + T(14) + 2 * g(14) + small
    unseeded = ed.dynamic_memory_stages(
        norb, Nk, 18, raw_nd=4, ir_nodes=(15, 14, 14), config_nmat=4096,
        ir_file_nodes=(17, 18))
    assert unseeded["transform"] == 2 * T(15) + T(14) + 3 * T(14) + g(14) + small
    assert unseeded["eigen solve"] == T(14) + T(14) + g(14) * (1 + E) + small
    assert unseeded["output"] == (T(14) + T(14) + 2 * g(14)
                                  + max(6 * g(4096) + expand, build_F) + kept + pair
                                  + small)
    assert ed.estimate_memory_bytes(
        norb, Nk, 18, raw_nd=4, ir_nodes=(15, 14, 14), config_nmat=4096,
        ir_file_nodes=(17, 18)) == nat["output"]


def _native_archive(outdir, flex_wmax=12.0):
    from tests.test_ir_native_readers import _write_converged_run
    _write_converged_run(outdir, native=True, extra_param={"ir_wmax": flex_wmax})


@pytest.mark.skipif(not _HAVE_SPARSE_IR, reason="sparse-ir not installed")
def test_estimate_covers_native_archives_with_a_large_output_grid(tmp_path):
    """IR-native archives (a few nodes) with a configured Nmat far above the
    node count and a seed: the seed's fit and the densified output gap scale
    with the configured Nmat, and the estimate covers them."""
    import shutil
    from tests.test_ir_native_readers import _dyn_input
    out = str(tmp_path)
    _native_archive(out)
    inp = _dyn_input(out, nmat=16384, extra={"ir_wmax": 12.0})
    ed.solve_dynamic(inp)
    shutil.copy(os.path.join(out, "gap_dynamic.npz"), os.path.join(out, "seed.npz"))
    inp["eliashberg"]["seed_eigenvector"] = os.path.join(out, "seed.npz")
    est, peak = _measure(inp)
    assert est >= peak, (est, peak)
    assert est <= 1.5 * peak, (est, peak)


@pytest.mark.skipif(not _HAVE_SPARSE_IR, reason="sparse-ir not installed")
def test_estimate_covers_a_cross_basis_native_refit(tmp_path):
    """IR-native archives written on one basis (wmax 12) and read on another
    (wmax 8): the stored nodes are refit onto the run's, and the estimate
    covers the run."""
    from tests.test_ir_native_readers import _dyn_input
    out = str(tmp_path)
    _native_archive(out)
    inp = _dyn_input(out, extra={"ir_wmax": 8.0})
    refits = []
    real = ed._ir_refit_nodes

    def spy(arr, meta, ax, label, beta):
        res = real(arr, meta, ax, label, beta)
        refits.append(res is not arr)
        return res

    ed._ir_refit_nodes = spy
    try:
        est, peak = _measure(inp)
    finally:
        ed._ir_refit_nodes = real
    assert refits and all(refits), refits      # a real cross-basis refit
    assert est >= peak, (est, peak)


def test_bound_line_is_logged_once_per_bound(tmp_path, monkeypatch, caplog):
    """The bound line is INFO the first time a bound is used and DEBUG on
    repeated calls with the same bound (the bond path queries it per
    channel); a different bound is reported at INFO again."""
    root, proc = _v2_tree(tmp_path)                # cgroup: 7 GiB available
    monkeypatch.setattr(ed, "_CGROUP_ROOT", root)
    monkeypatch.setattr(ed, "_PROC_SELF_CGROUP", proc)
    monkeypatch.setattr(ed, "_LAST_BOUND_LOGGED", [None])
    monkeypatch.setattr(ed, "_node_available_bytes", lambda: 100 * GIB)

    def info_lines():
        return [r for r in caplog.records if r.levelno == logging.INFO
                and "available memory" in r.getMessage()]

    with caplog.at_level(logging.DEBUG, logger="qlms"):
        ed._available_ram_bytes()
        ed._available_ram_bytes()
        assert len(info_lines()) == 1
        monkeypatch.setattr(ed, "_node_available_bytes", lambda: 2 * GIB)
        ed._available_ram_bytes()
        assert len(info_lines()) == 2


@pytest.mark.skipif(not _HAVE_SPARSE_IR, reason="sparse-ir not installed")
def test_estimate_covers_ir_axis_matrices_of_a_large_uniform_grid(tmp_path):
    """Uniform archives on the IR basis with one orbital, a small k grid and
    a large Nmat: the fit and evaluation matrices the IR axes cache for the
    uniform grid (O(Nmat L) each) dominate, and the estimate covers them."""
    from tests.test_eliashberg_dynamic import _write_symmetric_flex_fixture
    import pathlib
    nmat = 16384
    _write_symmetric_flex_fixture(pathlib.Path(tmp_path), nmat=nmat, Nx=2, Ny=2)
    inp = {"mode": {"param": {"T": 0.5, "CellShape": [2, 2, 1],
                              "SubShape": [1, 1, 1], "Nmat": nmat,
                              "filling": 0.5}},
           "file": {"input": {"interaction": {
               "path_to_input": "tests/rpa/input", "Geometry": "geom.dat",
               "Transfer": "transfer.dat", "CoulombIntra": "coulombintra.dat"}},
               "output": {"path_to_output": str(tmp_path)}},
           "eliashberg": {"chi0q_mode": "flex", "frequency": "dynamic",
                          "pairing_type": "singlet", "solver_mode": "eigenvalue",
                          "num_eigenvalues": 2, "matsubara_basis": "ir",
                          "ir_wmax": 12.0}}
    est, peak = _measure(inp)
    assert est >= peak, (est, peak)


# ---------------------------------------------------------------------------
# the load stage of a compact pair-space archive (issue #423)
# ---------------------------------------------------------------------------

def _write_chi_archives(d, labels, compact, L=6, nmat=128):
    """chi_s, chi_c and G archives of a general FLEX run (random chi on the
    same-site pairs of ``labels``), compact or in the full layout; returns
    the hwave_sc input that reads them."""
    from hwave.solver.flex import _pair_space_members
    from hwave.solver.pair_space import embed, from_site_labels
    ps = from_site_labels(np.array(labels))
    chi = np.random.default_rng(0).random((nmat, L * L, ps.n, ps.n)) + 0j
    meta = {"chi_orbital_layout": "acbd"}
    if compact:
        meta = _pair_space_members(ps)
    else:
        chi = embed(chi, ps).reshape((nmat, L * L) + (ps.norb,) * 4)
    os.makedirs(d)
    for name in ("chiq_s", "chiq_c"):
        np.savez(os.path.join(d, name + ".npz"), **{name: chi}, **meta,
                 chi_convention="myo", momentum_convention="e_plus_ikR")
    np.savez(os.path.join(d, "green.npz"),
             green=np.ones((1, nmat, L * L, ps.norb, ps.norb), complex),
             momentum_convention="e_plus_ikR")
    return {"mode": {"param": {"T": 0.5, "Nmat": nmat, "CellShape": [L, L, 1]}},
            "file": {"input": {"path_to_flex_output": d}},
            "eliashberg": {"mem_limit_gb": 0}}


def _load_stage_and_peak(monkeypatch, inp, norb, L=6):
    """The load stage the guard computes (without the constant allowances)
    and the tracemalloc peak of the load, both in bytes."""
    import tracemalloc
    seen = []
    real = ed.dynamic_memory_stages

    def spy(*a, **k):
        seen.append(real(*a, **k))
        return seen[-1]

    monkeypatch.setattr(ed, "dynamic_memory_stages", spy)
    ed.load_flex_chi_dynamic(inp, norb, L, L, 1)     # warm-up
    tracemalloc.start()
    try:
        ed.load_flex_chi_dynamic(inp, norb, L, L, 1)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    small = 4 * 16 * norb ** 4 * L * L + ed._SMALL_ALLOWANCE
    return seen[-1]["load"] - small, peak


@pytest.mark.parametrize("labels", [[0, 0, 1, 1], [0, 0, 0, 1]])
def test_load_stage_of_a_compact_archive(tmp_path, monkeypatch, labels):
    """The load of a compact archive peaks while chi_c is embedded: chi_s
    embedded, the compact chi_c, its half-embedded norb^2 x |P| form and its
    embedded target. The load stage is that sum and the measured peak."""
    norb, L, nmat = len(labels), 6, 128
    N = norb ** 2
    P = sum(a == b for a in labels for b in labels)
    inp = _write_chi_archives(str(tmp_path / "flex"), labels, compact=True)
    load, peak = _load_stage_and_peak(monkeypatch, inp, norb)
    assert load == 16 * L * L * nmat * (2 * N * N + N * P + P * P)
    # the interpreter's small objects are covered by the constant allowance
    assert load == pytest.approx(peak, rel=0.01)
    assert load + ed._SMALL_ALLOWANCE >= peak


def test_load_stage_of_a_full_archive_is_unchanged(tmp_path, monkeypatch):
    """The six-axis full layout keeps 2 T + g + 2 R with R = g."""
    norb, L, nmat = 4, 6, 128
    N = norb ** 2
    inp = _write_chi_archives(str(tmp_path / "flex"), [0, 0, 1, 1], compact=False)
    load, peak = _load_stage_and_peak(monkeypatch, inp, norb)
    assert load == 16 * L * L * nmat * (2 * N * N + 3 * N)
    assert load + ed._SMALL_ALLOWANCE >= peak


@pytest.mark.parametrize("ir", [{}, {"ir_nodes": (15, 14, 14), "config_nmat": 4096}])
def test_compact_archive_changes_only_the_load_stage(ir):
    full = ed.dynamic_memory_stages(4, 64, 1024, raw_nd=4, **ir)
    comp = ed.dynamic_memory_stages(4, 64, 1024, raw_nd=8, compact=True, **ir)
    assert comp.pop("load") != full.pop("load")
    assert comp == full


def test_compact_archive_of_unknown_pair_count():
    """Without the stored |P| (an unreadable header) the load stage assumes
    every pair, so it is never below that of the archive."""
    unknown = ed.dynamic_memory_stages(4, 64, 1024, compact=True)["load"]
    assert unknown == ed.dynamic_memory_stages(4, 64, 1024, raw_nd=16,
                                               compact=True)["load"]
    assert unknown > ed.dynamic_memory_stages(4, 64, 1024, raw_nd=10,
                                              compact=True)["load"]
