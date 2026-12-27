"""The archives of a general FLEX run on the same-site pair space (#394).

By default a restricted run writes ``chi0q`` / ``chiq_s`` / ``chiq_c`` (and
the members of the combined ``chiq``) as the pair-space block
``(nmat, nvol, |P|, |P|)`` with the pair list; ``[file.output] chi_full =
true`` rebuilds and writes the full ``acbd`` layout instead. A run without a
restriction (one site, no folding) writes the existing layout unchanged.
"""
import copy
import os

import numpy as np
import pytest

import hwave.qlms as qlms
from hwave.solver.pair_space import build_pair_space, restrict

from tests.test_flex_pair_space import _write_one_site, _write_two_site
from tests.bit_identity import assert_same_values

PAIR_KEYS = ("pair_index", "pair_site_labels", "norb", "pair_space_version")
CHI_FILES = (("chi0q", "chi0q"), ("chiq_s", "chiq_s"), ("chiq_c", "chiq_c"))


def _run(d, files, param, outdir, pair_space=None, output_extra=None):
    p = {"T": 0.5, "CellShape": [4, 2, 1], "SubShape": [1, 1, 1], "Nmat": 32,
         "filling": 0.45, "IterationMax": 4, "Mix": 0.5, "EPS": 14}
    p.update(param)
    if pair_space is not None:
        p["flex_pair_space"] = pair_space
    inp = {"path_to_input": d, "interaction": dict(files, path_to_input=d)}
    out = os.path.join(d, outdir)
    outputs = {"energy": "energy.dat", "sigma": "sigma", "green": "green",
               "chi0q": "chi0q", "chiq_s": "chiq_s", "chiq_c": "chiq_c",
               "path_to_output": out}
    outputs.update(output_extra or {})
    qlms.run(input_dict=copy.deepcopy(
        {"log": {"print_level": 0},
         "mode": {"mode": "FLEX", "calc_scheme": "general", "param": p},
         "file": {"input": inp, "output": outputs}}))
    return out


def _npz(out, name):
    with np.load(os.path.join(out, name + ".npz")) as f:
        return {k: np.array(f[k]) for k in f.files}


def _two_site_pair(tmp_path, output_extra=None, param=None):
    d = str(tmp_path)
    files = _write_two_site(d)
    prm = {"orbital_site": [0, 0, 1, 1]}
    prm.update(param or {})
    out_r = _run(d, files, prm, "restricted", output_extra=output_extra)
    out_f = _run(d, files, prm, "full", pair_space="full", output_extra=output_extra)
    return out_r, out_f


def _spy_save(monkeypatch):
    import hwave.solver.flex as flex_mod
    seen = []
    orig = flex_mod.FLEX.save_results

    def spy(self, info_outputfile, green_info):
        seen.append((self, dict(green_info)))
        return orig(self, info_outputfile, green_info)
    monkeypatch.setattr(flex_mod.FLEX, "save_results", spy)
    return seen


def test_compact_keys(tmp_path, monkeypatch):
    import hwave.solver.flex as flex_mod
    rebuilt = []
    orig_rebuild = flex_mod.FLEX._rebuild_full_chi

    def spy_rebuild(self, *a, **k):
        rebuilt.append(True)
        return orig_rebuild(self, *a, **k)
    monkeypatch.setattr(flex_mod.FLEX, "_rebuild_full_chi", spy_rebuild)
    seen = _spy_save(monkeypatch)
    out_r, out_f = _two_site_pair(tmp_path)
    # the full chi0 is never recomputed without chi_full
    assert rebuilt == []
    ps = build_pair_space(type("H", (), {"orbital_site": [0, 0, 1, 1]})(), None, 4)
    for fname, key in CHI_FILES:
        a, b = _npz(out_r, fname), _npz(out_f, fname)
        arr = a[key]
        assert arr.shape == b[key].shape[:2] + (8, 8), fname
        assert str(a["chi_orbital_layout"]) == "pairs", fname
        assert a["pair_index"].dtype == np.int64 and a["pair_index"].shape == (8, 2)
        np.testing.assert_array_equal(a["pair_index"], ps.pairs)
        assert a["pair_site_labels"].dtype == np.int64
        np.testing.assert_array_equal(a["pair_site_labels"], [0, 0, 1, 1])
        assert a["norb"].dtype == np.int64 and int(a["norb"]) == 4
        assert a["pair_space_version"].dtype == np.int64 and int(a["pair_space_version"]) == 1
        # every member of the full archive is kept, except the layout value
        assert set(b) - {key} <= set(a), fname
        for k in set(b) - {key, "chi_orbital_layout"}:
            assert_same_values(a[k], b[k], err_msg="{} {}".format(fname, k))
        if fname != "chi0q":
            assert str(b["chi_orbital_layout"]) == "acbd"
            assert int(a["sc_vertex_version"]) == 3 and str(a["chi_convention"]) == "myo"
        # the block is the P x P block of the full-space run, in the acbd
        # orbital-pair order (row pair = the first two orbital legs)
        ref = b[key]
        ref_p = restrict(ref.reshape(ref.shape[:2] + (16, 16)), ps)
        np.testing.assert_allclose(arr, ref_p, rtol=1e-10, atol=1e-12, err_msg=fname)
        i, j = 3, 6
        (p0, p1), (p2, p3) = ps.pairs[i], ps.pairs[j]
        np.testing.assert_allclose(arr[:, :, i, j], ref[:, :, p0, p1, p2, p3],
                                   rtol=1e-10, atol=1e-12)
    # the in-memory result: compact blocks with their pair space, never padded
    solver, gi = seen[0]
    assert solver.chi_pair_space is not None and solver.chi_pair_space.n == 8
    for key in ("chi0q", "chiq_s", "chiq_c"):
        assert gi[key].shape[-2:] == (8, 8) and gi[key].ndim == 4
    assert solver.chi_s is gi["chiq_s"] and solver.chi_c is gi["chiq_c"]
    assert seen[1][0].chi_pair_space is None


def test_chi_full_matches_full_space(tmp_path):
    out_r, out_f = _two_site_pair(tmp_path, output_extra={"Chi_Full": True})
    for fname, key in CHI_FILES:
        a, b = _npz(out_r, fname), _npz(out_f, fname)
        assert set(a) == set(b), fname
        assert not set(PAIR_KEYS) & set(a)
        if fname != "chi0q":
            assert str(a["chi_orbital_layout"]) == "acbd"
        assert a[key].shape == b[key].shape
        np.testing.assert_allclose(a[key], b[key], rtol=0, atol=1e-12, err_msg=fname)


def test_chi_full_hf_phase_b(tmp_path):
    out_r, out_f = _two_site_pair(tmp_path, output_extra={"CHI_FULL": "yes"},
                                  param={"flex_hartree_fock": True})
    for fname, key in CHI_FILES:
        a, b = _npz(out_r, fname), _npz(out_f, fname)
        assert set(a) == set(b), fname
        np.testing.assert_allclose(a[key], b[key], rtol=0, atol=1e-12, err_msg=fname)


def test_compact_hf_phase_b(tmp_path):
    out_r, out_f = _two_site_pair(tmp_path, param={"flex_hartree_fock": True})
    ps = build_pair_space(type("H", (), {"orbital_site": [0, 0, 1, 1]})(), None, 4)
    for fname, key in CHI_FILES:
        a, b = _npz(out_r, fname), _npz(out_f, fname)
        assert str(a["chi_orbital_layout"]) == "pairs"
        ref = b[key]
        np.testing.assert_allclose(a[key], restrict(ref.reshape(ref.shape[:2] + (16, 16)), ps),
                                   rtol=1e-10, atol=1e-12, err_msg=fname)


def test_chi_full_bad_value_refused(tmp_path):
    d = str(tmp_path)
    files = _write_two_site(d)
    with pytest.raises(ValueError, match="chi_full"):
        _run(d, files, {"orbital_site": [0, 0, 1, 1]}, "bad",
             output_extra={"chi_full": "perhaps"})


def test_chiq_combined_compact(tmp_path):
    out_r, out_f = _two_site_pair(tmp_path, output_extra={"chiq": "chiq"})
    a, b = _npz(out_r, "chiq"), _npz(out_f, "chiq")
    assert str(a["chi_orbital_layout"]) == "pairs"
    for k in PAIR_KEYS:
        assert k in a
    for key in ("chiq_s", "chiq_c"):
        assert a[key].shape[-2:] == (8, 8)
        np.testing.assert_array_equal(a[key], _npz(out_r, key)[key])
    assert set(b) - {"chi_orbital_layout"} <= set(a)


def test_single_site_archive_unchanged(tmp_path, monkeypatch):
    """A run without a restriction never reaches the rebuild or the compact
    writer and writes the existing layout: the same members, in the same
    order, with the same values as the ``"full"`` run."""
    import hwave.solver.flex as flex_mod
    from hwave.solver import pair_space

    def boom(*a, **k):
        raise AssertionError("a pair-space archive helper ran without a restriction")
    monkeypatch.setattr(pair_space, "rebuild_full_chi", boom)
    monkeypatch.setattr(flex_mod, "_pair_space_members", boom)
    d = str(tmp_path)
    files = _write_one_site(d, 2)
    outs = [_run(d, files, {}, "auto", output_extra={"chiq": "chiq"}),
            _run(d, files, {}, "full", pair_space="full", output_extra={"chiq": "chiq"})]
    for fname in ("chi0q", "chiq_s", "chiq_c", "chiq"):
        with np.load(os.path.join(outs[0], fname + ".npz")) as fa, \
                np.load(os.path.join(outs[1], fname + ".npz")) as fb:
            assert fa.files == fb.files, fname
            assert not set(PAIR_KEYS) & set(fa.files)
            for k in fa.files:
                assert_same_values(fa[k], fb[k], err_msg="{} {}".format(fname, k))
        if fname != "chi0q":
            assert str(_npz(outs[0], fname)["chi_orbital_layout"]) == "acbd"


def test_chi_full_folded(tmp_path):
    d = str(tmp_path)
    files = _write_one_site(d, 2, intercell=True)
    prm = {"SubShape": [2, 1, 1]}
    out_r = _run(d, files, prm, "restricted", output_extra={"chi_full": True})
    out_f = _run(d, files, prm, "full", pair_space="full")
    for fname, key in CHI_FILES:
        a, b = _npz(out_r, fname), _npz(out_f, fname)
        assert set(a) == set(b), fname
        np.testing.assert_allclose(a[key], b[key], rtol=0, atol=1e-12, err_msg=fname)


def test_chi_full_ir(tmp_path):
    pytest.importorskip("sparse_ir")
    prm = {"matsubara_basis": "ir", "Nmat": 64, "ir_wmax": 20.0}
    out_r, out_f = _two_site_pair(tmp_path, output_extra={"chi_full": True}, param=prm)
    for fname, key in CHI_FILES:
        a, b = _npz(out_r, fname), _npz(out_f, fname)
        assert set(a) == set(b), fname
        np.testing.assert_allclose(a[key], b[key], rtol=0, atol=1e-12, err_msg=fname)


def test_chi_full_after_the_solve_warns(tmp_path, monkeypatch, caplog):
    """chi_full first seen by save_results (a direct caller that skipped
    check_output_paths before the solve): the compact layout is written,
    with a WARNING, never a silently different layout."""
    import logging
    import hwave.solver.flex as flex_mod
    orig = flex_mod.FLEX.check_output_paths
    calls = []

    def skip_first(self, info_outputfile, print_check=None):
        calls.append(None)
        if len(calls) == 1:
            return None
        return orig(self, info_outputfile, print_check)
    monkeypatch.setattr(flex_mod.FLEX, "check_output_paths", skip_first)
    d = str(tmp_path)
    files = _write_two_site(d)
    with caplog.at_level(logging.WARNING, logger="hwave.solver.flex"):
        out = _run(d, files, {"orbital_site": [0, 0, 1, 1]}, "late",
                   output_extra={"chi_full": True})
    assert any("chi_full was not known when the solve ran" in r.getMessage()
               for r in caplog.records)
    assert str(_npz(out, "chiq_s")["chi_orbital_layout"]) == "pairs"
