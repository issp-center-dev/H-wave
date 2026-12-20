"""hwave.results on the compact pair-space archives of general FLEX (#394)."""
import os

import numpy as np
import pytest

import hwave.qlms as qlms
import hwave.results as results
from hwave.results.errors import ResultsError
from tests.test_flex_pair_space import _write_two_site

_PARAM = {"T": 0.5, "CellShape": [4, 2, 1], "SubShape": [1, 1, 1], "Nmat": 32,
          "filling": 0.45, "IterationMax": 4, "Mix": 0.5, "EPS": 14,
          "orbital_site": [0, 0, 1, 1]}
_FILES = {"Geometry": "geom.dat", "Transfer": "transfer.dat",
          "CoulombIntra": "coulombintra.dat", "CoulombInter": "coulombinter.dat",
          "Hund": "hund.dat", "Exchange": "exchange.dat", "PairHop": "pairhop.dat"}


def _toml(d, outdir, chi_full):
    lines = ['[log]', 'print_level = 0', '[mode]', 'mode = "FLEX"',
             'calc_scheme = "general"', '[mode.param]']
    for k, v in _PARAM.items():
        lines.append("{} = {}".format(k, str(v).lower() if not isinstance(v, str) else v))
    lines += ['[file.input]', 'path_to_input = "{}"'.format(d),
              '[file.input.interaction]']
    lines += ['{} = "{}"'.format(k, v) for k, v in _FILES.items()]
    lines.append('path_to_input = "{}"'.format(d))
    lines += ['[file.output]', 'path_to_output = "{}"'.format(os.path.join(d, outdir)),
              'energy = "energy.dat"', 'chi0q = "chi0q"', 'chiq_s = "chiq_s"',
              'chiq_c = "chiq_c"']
    if chi_full:
        lines.append("chi_full = true")
    path = os.path.join(d, outdir + ".toml")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return path


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    d = str(tmp_path_factory.mktemp("rps"))
    _write_two_site(d)
    out = {}
    for name, full in (("compact", False), ("full", True)):
        toml = _toml(d, name, full)
        qlms.run(input_file=toml)
        out[name] = toml
    return out


def test_read_spin_charge_compact(runs):
    c = results.read_spin_charge(runs["compact"])
    f = results.read_spin_charge(runs["full"])
    assert c.meta["chi_orbital_layout"] == "pairs"
    assert "chi_orbital_layout" not in f.meta
    pi = np.asarray(c.meta["pair_index"])
    assert pi.shape == (8, 2)
    np.testing.assert_array_equal(c.meta["pair_site_labels"], [0, 0, 1, 1])
    assert c.chi_s.shape == f.chi_s.shape
    np.testing.assert_allclose(c.chi_s, f.chi_s, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(c.chi_c_total, f.chi_c_total, rtol=1e-10, atol=1e-12)


def test_read_chi0q_compact_is_the_block(runs):
    c = results.read_chi0q(runs["compact"])
    f = results.read_chi0q(runs["full"])
    assert c.meta["chi_orbital_layout"] == "pairs"
    assert c.values.shape == f.values.shape[:2] + (8, 8)
    pi = np.asarray(c.meta["pair_index"])
    ref = f.values[:, :, pi[:, 0, None], pi[:, 1, None], pi[None, :, 0], pi[None, :, 1]]
    np.testing.assert_allclose(c.values, ref, rtol=1e-10, atol=1e-12)
    with pytest.raises(ValueError, match="chi_full"):
        results.density_block(c, 0, 0)


def test_chi_peak_compact_equals_full(runs):
    for ch in ("s", "c"):
        pc = results.chi_peak(results.read_spin_charge(runs["compact"]), channel=ch)
        pf = results.chi_peak(results.read_spin_charge(runs["full"]), channel=ch)
        assert pc.q_index == pf.q_index
        assert pc.value == pytest.approx(pf.value, rel=1e-10)


def test_scan_compact(runs):
    sc = results.read_spin_charge(runs["compact"])
    sf = results.read_spin_charge(runs["full"])
    corners = [(0, 0, 0), (0.5, 0, 0)]
    pc = results.q_path(sc, corners)
    pf = results.q_path(sf, corners)
    np.testing.assert_allclose(pc.values, pf.values, rtol=1e-10, atol=1e-12)


def test_export_refuses_compact(runs, tmp_path):
    with pytest.raises(ResultsError, match="chi_full"):
        results.export(runs["compact"], str(tmp_path / "x"), include=["chi0q"],
                       strict=True)


def test_export_full_unchanged(runs, tmp_path):
    results.export(runs["full"], str(tmp_path / "y"), include=["chi0q"], strict=True)


def test_corrupt_pair_index_refused(runs, tmp_path):
    import shutil
    d = os.path.dirname(runs["compact"])
    bad = os.path.join(d, "bad")
    shutil.copytree(os.path.join(d, "compact"), bad)
    p = os.path.join(bad, "chi0q.npz")
    with np.load(p) as z:
        data = {k: np.array(z[k]) for k in z.files}
    data["pair_index"] = data["pair_index"][::-1].copy()
    np.savez(p, **data)
    toml = open(runs["compact"]).read().replace(
        os.path.join(d, "compact"), bad)
    tp = os.path.join(d, "bad.toml")
    open(tp, "w").write(toml)
    with pytest.raises(ResultsError, match="pair_index"):
        results.read_chi0q(tp)


def test_rpa_chi0q_init_refuses_compact(runs, tmp_path):
    from hwave.solver.rpa import RPA
    d = os.path.dirname(runs["compact"])
    solver = RPA.__new__(RPA)
    with pytest.raises(ValueError, match="chi_full"):
        solver._read_chi0q(os.path.join(d, "compact", "chi0q.npz"))


def test_export_spin_charge_compact(runs, tmp_path):
    # the density pairs are inside P, so spin_charge exports like the full run
    results.export(runs["compact"], str(tmp_path / "z"), include=["spin_charge"],
                   strict=True)
    with np.load(str(tmp_path / "z" / "arrays.npz")) as z:
        assert any(k.endswith("chi_s") for k in z.files)


def test_mixed_compact_full_refused(runs):
    """chi_s compact with chi_c full: two different runs, refused."""
    import shutil
    d = os.path.dirname(runs["compact"])
    mixed = os.path.join(d, "mixed")
    shutil.copytree(os.path.join(d, "compact"), mixed)
    shutil.copy(os.path.join(d, "full", "chiq_c.npz"), os.path.join(mixed, "chiq_c.npz"))
    toml = open(runs["compact"]).read().replace(os.path.join(d, "compact"), mixed)
    tp = os.path.join(d, "mixed.toml")
    open(tp, "w").write(toml)
    with pytest.raises(ResultsError, match="different runs") as err:
        results.read_spin_charge(tp)
    assert "chi_orbital_layout" in str(err.value)
