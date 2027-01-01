"""hwave_sc reads the compact pair-space archives of general FLEX (#394).

A general FLEX run on the same-site pair space ``P`` writes ``chiq_s`` /
``chiq_c`` / ``chi0q`` as the ``P x P`` block with the pair list and the site
labels of the (folded) orbitals. The static and dynamic solvers keep it
compact, which is exact because the non-bond vertex ``U chi U`` vanishes
outside ``P`` when the locality split uses the same site labels. So a run from
the compact archive equals the same run from the full archive (``[file.output]
chi_full = true``) to round-off, static and dynamic, and in ``chi0q_mode =
"load"``.

The archive's labels split the locality of the hwave_sc interaction; an
``orbital_site`` in the hwave_sc input that disagrees with them is refused,
and an interaction whose vertex reaches outside ``P`` is refused rather than
computed with missing entries.
"""
import copy
import inspect
import os

import numpy as np
import pytest

import hwave.sc as sc
from tests.test_flex_pair_space import _write_one_site, _write_two_site
from tests.test_flex_pair_space_archive import _run as _run_flex

RTOL, ATOL = 1e-10, 1e-12
BASE = {"T": 0.5, "Nmat": 32, "filling": 0.45}


# --------------------------------------------------------------------------
# FLEX archives


def _flex_pair(d, files, param):
    """(compact, full) output directories of one FLEX input."""
    compact = _run_flex(d, files, param, "compact")
    full = _run_flex(d, files, param, "full", output_extra={"chi_full": True})
    with np.load(os.path.join(compact, "chiq_s.npz")) as z:
        assert str(z["chi_orbital_layout"]) == "pairs"
    with np.load(os.path.join(full, "chiq_s.npz")) as z:
        assert str(z["chi_orbital_layout"]) == "acbd"
    return compact, full


@pytest.fixture(scope="module")
def two_site(tmp_path_factory):
    d = str(tmp_path_factory.mktemp("two_site"))
    files = _write_two_site(d, offsite=True)
    param = {"orbital_site": [0, 0, 1, 1]}
    compact, full = _flex_pair(d, files, param)
    # the same input solved on every pair (not on the pair space)
    _run_flex(d, files, param, "full_space", pair_space="full")
    return d, files, compact, full


# --------------------------------------------------------------------------
# hwave_sc


def _sc_input(d, files, flex_out, eli, param=None, cell=(4, 2, 1), out=None):
    p = dict(BASE, CellShape=list(cell), SubShape=[1, 1, 1])
    p.update(param or {})
    out = out or os.path.join(flex_out, "sc")
    return {"mode": {"param": p},
            "file": {"input": {"path_to_input": d,
                               "interaction": dict(files, path_to_input=d),
                               "path_to_flex_output": flex_out},
                     "output": {"path_to_output": out}},
            "eliashberg": dict(eli)}


def _static(monkeypatch, inp):
    """The eigenvalue and the gap of a static run."""
    from hwave.solver.eliashberg import static
    from hwave.solver.eliashberg.output import _save_results as orig
    seen = {}

    def spy(*a, **k):
        seen.update(inspect.signature(orig).bind(*a, **k).arguments)
        return orig(*a, **k)
    monkeypatch.setattr(static, "_save_results", spy)
    lam = sc.calc_eliashberg(copy.deepcopy(inp))
    gap = np.asarray(seen["sigma"])
    # a fixed global phase: the largest component real and positive
    flat = gap.ravel()
    i = int(np.argmax(np.abs(flat)))
    return float(lam), gap * (abs(flat[i]) / flat[i])


def _dynamic(inp):
    lam = sc.calc_eliashberg(copy.deepcopy(inp))
    out = inp["file"]["output"]["path_to_output"]
    with np.load(os.path.join(out, "gap_dynamic.npz")) as z:
        return float(lam), np.array(z["gap"])


def _assert_same(a, b):
    assert np.isfinite(a[0])
    np.testing.assert_allclose(a[0], b[0], rtol=RTOL, atol=ATOL)
    # the gap up to its global phase: the writer's gauge (largest component
    # real) can pick another of several equal-magnitude components at round-off
    ov = np.vdot(b[1], a[1])
    gb = b[1] * (ov / abs(ov))
    np.testing.assert_allclose(a[1], gb, rtol=RTOL, atol=1e-11)
    dev = (abs(a[0] - b[0]), float(np.max(np.abs(a[1] - gb))))
    print("compact vs full: |d lambda| = {:.3e}, max |d gap| = {:.3e}".format(*dev))
    return dev


STATIC = {"chi0q_mode": "flex", "frequency": "static"}
DYNAMIC = {"chi0q_mode": "flex", "frequency": "dynamic", "solver_mode": "eigenvalue"}


def test_static_compact_equals_full(two_site, monkeypatch):
    d, files, compact, full = two_site
    a = _static(monkeypatch, _sc_input(d, files, compact, STATIC))
    b = _static(monkeypatch, _sc_input(d, files, full, STATIC,
                                       param={"orbital_site": [0, 0, 1, 1]}))
    _assert_same(a, b)
    # ... and the archive of the FLEX run on every pair, to round-off
    b = _static(monkeypatch, _sc_input(d, files, os.path.join(d, "full_space"), STATIC,
                                       param={"orbital_site": [0, 0, 1, 1]}))
    _assert_same(a, b)
    # the archive's labels are adopted when the input gives none, and an
    # input that gives the same partition (other label values) is accepted
    c = _static(monkeypatch, _sc_input(d, files, compact, STATIC,
                                       param={"Orbital_Site": [1, 1, 0, 0]}))
    _assert_same(a, c)


def test_dynamic_compact_equals_full(two_site):
    d, files, compact, full = two_site
    a = _dynamic(_sc_input(d, files, compact, DYNAMIC))
    b = _dynamic(_sc_input(d, files, full, DYNAMIC, param={"orbital_site": [0, 0, 1, 1]}))
    _assert_same(a, b)
    b = _dynamic(_sc_input(d, files, os.path.join(d, "full_space"), DYNAMIC,
                           param={"orbital_site": [0, 0, 1, 1]}))
    _assert_same(a, b)


def test_dynamic_guard_precedes_interaction_and_load(two_site, monkeypatch):
    from hwave.solver.eliashberg import io, vertex
    d, files, compact, _ = two_site

    def forbidden(*args, **kwargs):
        pytest.fail("allocated a large array before checking the limit")

    monkeypatch.setattr(vertex, "_build_vertex_sc_matrices", forbidden)
    monkeypatch.setattr(io, "_read_flex_chi_raw", forbidden)
    with pytest.raises(MemoryError, match="estimated peak"):
        _dynamic(_sc_input(d, files, compact, dict(DYNAMIC, mem_limit_gb=1e-6)))


def test_dynamic_ir_compact_equals_full(tmp_path):
    """IR-native compact archives of a FLEX run on the IR basis."""
    pytest.importorskip("sparse_ir")
    d = str(tmp_path)
    files = _write_two_site(d)
    param = {"orbital_site": [0, 0, 1, 1], "matsubara_basis": "ir", "Nmat": 64,
             "ir_wmax": 20.0, "write_densified": False}
    compact, full = _flex_pair(d, files, param)
    with np.load(os.path.join(compact, "chiq_s.npz")) as z:
        assert "ir_freq_n" in z.files
    eli = dict(DYNAMIC, matsubara_basis="ir", ir_wmax=20.0)
    a = _dynamic(_sc_input(d, files, compact, eli, param={"Nmat": 64}))
    b = _dynamic(_sc_input(d, files, full, eli, param={"Nmat": 64,
                                                      "orbital_site": [0, 0, 1, 1]}))
    _assert_same(a, b)


def test_chi0q_load_compact(two_site, monkeypatch):
    d, files, compact, full = two_site
    eli = {"chi0q_mode": "load", "frequency": "static"}
    a = _static(monkeypatch, _sc_input(d, files, compact, eli, out=compact))
    b = _static(monkeypatch, _sc_input(d, files, full, eli, out=full,
                                       param={"orbital_site": [0, 0, 1, 1]}))
    _assert_same(a, b)


def test_chi0q_load_explicit_suffix(tmp_path, monkeypatch):
    """The spin check, pair-space metadata and data all follow numpy.savez."""
    d = str(tmp_path)
    files = _write_two_site(d, offsite=True)
    out = _run_flex(d, files, {"orbital_site": [0, 0, 1, 1]}, "compact",
                    output_extra={"chi0q": "response.npz"})
    # A stale file under the doubled suffix must never supply even the markers.
    np.savez(os.path.join(out, "response.npz.npz"), spin_orbital=True,
             chi_orbital_layout="pairs")
    inp = _sc_input(d, files, out, {"chi0q_mode": "load"}, out=out)
    inp["file"]["output"]["chi0q"] = "response"
    stem = _static(monkeypatch, inp)
    inp["file"]["output"]["chi0q"] = "response.npz"
    _assert_same(_static(monkeypatch, inp), stem)


def test_orbital_site_mismatch_refused(two_site):
    d, files, compact, _ = two_site
    for eli, out in ((STATIC, None), (DYNAMIC, None),
                     ({"chi0q_mode": "load", "frequency": "static"}, compact)):
        inp = _sc_input(d, files, compact, eli, out=out,
                        param={"orbital_site": [0, 1, 0, 1]})
        with pytest.raises(ValueError, match="orbital_site") as err:
            sc.calc_eliashberg(inp)
        assert compact in str(err.value)


def test_support_outside_refused(two_site, monkeypatch):
    """A vertex that reaches outside P (here: the locality split made to
    ignore the site labels, so the R = 0 density rows between the sites
    become on-site inter-orbital couplings) is refused, never truncated."""
    from hwave.solver.eliashberg import vertex
    d, files, compact, full = two_site
    orig = vertex._build_interaction_k_for_sites

    def no_sites(kx, ky, kz, interactions, norb, input_dict):
        inp = copy.deepcopy(input_dict)
        inp["mode"]["param"].pop("orbital_site", None)
        return orig(kx, ky, kz, interactions, norb, inp)
    from hwave.solver.eliashberg import static
    monkeypatch.setattr(static, "_build_interaction_k_for_sites", no_sites)
    monkeypatch.setattr(vertex, "_build_interaction_k_for_sites", no_sites)
    for eli, out in ((STATIC, None), (DYNAMIC, None),
                     ({"chi0q_mode": "load", "frequency": "static"}, compact)):
        with pytest.raises(ValueError, match="chi_full"):
            sc.calc_eliashberg(_sc_input(d, files, compact, eli, out=out))
    # the full archive carries every component: the same run is computed
    sc.calc_eliashberg(_sc_input(d, files, full, STATIC))


# --------------------------------------------------------------------------
# a folded FLEX run, read through the hand-built folded model


def _read_w90(path):
    with open(path) as f:
        lines = [ln for ln in f.read().splitlines()]
    norb, nr = int(lines[1]), int(lines[2])
    skip = 3 + (nr + 14) // 15
    rows = []
    for ln in lines[skip:]:
        p = ln.split()
        if len(p) < 6:
            continue
        rows.append(((int(p[0]), int(p[1]), int(p[2])), int(p[3]) - 1, int(p[4]) - 1,
                     float(p[5])))
    return lines[0], norb, rows


def _fold_x2(d, files, out_dir):
    """The model of ``files`` on the two-cell supercell along x: the folded
    orbital ``i * norb + a`` is orbital ``a`` of cell ``x = i`` (the order of
    the FLEX fold)."""
    os.makedirs(out_dir, exist_ok=True)
    folded = {}
    for key, name in files.items():
        if key == "Geometry":
            continue
        title, norb, rows = _read_w90(os.path.join(d, name))
        acc = {}
        for (rx, ry, rz), a, b, v in rows:
            for i in range(2):
                xp = i + rx
                j = xp % 2
                k = (((xp - j) // 2, ry, rz), i * norb + a, j * norb + b)
                acc[k] = acc.get(k, 0.0) + v
        rvecs = sorted({k[0] for k in acc})
        lines = [title, str(2 * norb), str(len(rvecs))]
        lines += [" ".join(["1"] * len(rvecs[s:s + 15])) for s in range(0, len(rvecs), 15)]
        for (r, a, b), v in sorted(acc.items()):
            lines.append("{} {} {} {} {} {:.12f} 0.0".format(*r, a + 1, b + 1, v))
        with open(os.path.join(out_dir, name), "w") as f:
            f.write("\n".join(lines) + "\n")
        folded[key] = name
    norb = _read_w90(os.path.join(d, files["Transfer"]))[1]
    pos = ["{} 0 0".format(0.5 * i) for i in range(2) for _ in range(norb)]
    with open(os.path.join(out_dir, "geom.dat"), "w") as f:
        f.write("2 0 0\n0 1 0\n0 0 1\n{}\n{}\n".format(2 * norb, "\n".join(pos)))
    folded["Geometry"] = "geom.dat"
    return folded


@pytest.mark.parametrize("norb", [1, 2])
def test_folded_compact(tmp_path, monkeypatch, norb):
    d = str(tmp_path)
    files = _write_one_site(d, norb, intercell=True)
    compact, full = _flex_pair(d, files, {"CellShape": [4, 2, 1], "SubShape": [2, 1, 1]})
    with np.load(os.path.join(compact, "chiq_s.npz")) as z:
        labels = [int(x) for x in z["pair_site_labels"]]
    assert labels == [0] * norb + [1] * norb
    fd = os.path.join(d, "folded")
    ffiles = _fold_x2(d, files, fd)
    a = _static(monkeypatch, _sc_input(fd, ffiles, compact, STATIC, cell=(2, 2, 1)))
    b = _static(monkeypatch, _sc_input(fd, ffiles, full, STATIC, cell=(2, 2, 1),
                                       param={"orbital_site": labels}))
    _assert_same(a, b)
    # the full archive without the labels treats the R = 0 rows between the
    # fold copies as on-site couplings (the behaviour for full archives is
    # unchanged): another vertex, another eigenvalue
    c = _static(monkeypatch, _sc_input(fd, ffiles, full, STATIC, cell=(2, 2, 1)))
    assert abs(c[0] - a[0]) > 1e-6, (a[0], c[0])
    a = _dynamic(_sc_input(fd, ffiles, compact, DYNAMIC, cell=(2, 2, 1)))
    b = _dynamic(_sc_input(fd, ffiles, full, DYNAMIC, cell=(2, 2, 1),
                           param={"orbital_site": labels}))
    _assert_same(a, b)


# --------------------------------------------------------------------------
# the reader


def test_pair_space_meta(two_site):
    from hwave.solver.eliashberg.io import load_pair_space_meta
    _, _, compact, full = two_site
    with np.load(os.path.join(compact, "chiq_c.npz")) as z:
        ps = load_pair_space_meta(z, "chiq_c.npz")
    assert ps.norb == 4 and ps.n == 8
    np.testing.assert_array_equal(ps.site_labels, [0, 0, 1, 1])
    with np.load(os.path.join(full, "chiq_c.npz")) as z:
        assert load_pair_space_meta(z, "chiq_c.npz") is None
    with np.load(os.path.join(full, "chi0q.npz")) as z:
        assert load_pair_space_meta(z, "chi0q.npz") is None


@pytest.mark.parametrize("change", ["version", "pairs", "labels"])
def test_pair_space_meta_inconsistent_refused(two_site, change):
    from hwave.solver.eliashberg.io import load_pair_space_meta
    _, _, compact, _ = two_site
    with np.load(os.path.join(compact, "chiq_s.npz")) as z:
        m = {k: np.array(z[k]) for k in z.files}
    if change == "version":
        m["pair_space_version"] = np.int64(2)
    elif change == "pairs":
        m["pair_index"] = m["pair_index"][::-1].copy()
    else:
        m["pair_site_labels"] = np.array([0, 1, 0, 1], dtype=np.int64)
    with pytest.raises(ValueError, match="arch.npz"):
        load_pair_space_meta(m, "arch.npz")


def test_spin_orbital_readers_refuse_compact(two_site):
    """A spin-orbital FLEX run keeps the full space; a compact archive met on
    the spin-orbital route is refused by name, not misread."""
    from hwave.solver.eliashberg import io
    d, files, compact, _ = two_site
    inp = _sc_input(d, files, compact, {"chi0q_mode": "flex", "flex_chiq": "chiq_s.npz"},
                    out=compact)
    inp["mode"]["enable_spin_orbital"] = True
    for call in (lambda: io._load_flex_so(inp, 4, 4, 2, 1),
                 lambda: io._load_chi0q(inp, norb=4)):
        with pytest.raises(ValueError, match="pair-space archive") as err:
            call()
        # chi_full cannot help on this route: the remedy is a spin-orbital
        # archive or a run without enable_spin_orbital
        assert "chi_full" not in str(err.value)
        assert "enable_spin_orbital" in str(err.value)
        assert "spin-orbital FLEX run" in str(err.value)


def _copy_dir(src, dst):
    import shutil
    shutil.copytree(src, dst)
    return dst


def test_mixed_compact_full_refused(two_site, tmp_path):
    """chi_s compact with chi_c full (two different runs) is refused by the
    pre-reader and by the chi reader itself."""
    from hwave.solver.eliashberg import io
    d, files, compact, full = two_site
    mixed = _copy_dir(compact, str(tmp_path / "mixed"))
    import shutil
    shutil.copy(os.path.join(full, "chiq_c.npz"), os.path.join(mixed, "chiq_c.npz"))
    for eli in (STATIC, DYNAMIC):
        with pytest.raises(ValueError, match="same run"):
            sc.calc_eliashberg(_sc_input(d, files, mixed, eli,
                                         out=str(tmp_path / "out")))
    with pytest.raises(ValueError, match="same run"):
        io._read_flex_chi_raw(_sc_input(d, files, mixed, STATIC))


def test_compact_with_other_convention_refused(two_site, tmp_path):
    """A compact archive is always a general (myo) one; any other
    chi_convention is refused, naming the archive."""
    from hwave.solver.eliashberg import io
    d, files, compact, _ = two_site
    bad = _copy_dir(compact, str(tmp_path / "bad"))
    for name in ("chiq_s.npz", "chiq_c.npz"):
        path = os.path.join(bad, name)
        with np.load(path) as z:
            m = {k: np.array(z[k]) for k in z.files}
        m["chi_convention"] = np.array("kuroki")
        np.savez(path, **m)
    with pytest.raises(ValueError, match="chi_convention") as err:
        io._read_flex_chi_raw(_sc_input(d, files, bad, STATIC))
    assert "chiq_s.npz" in str(err.value)
