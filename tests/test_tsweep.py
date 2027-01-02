import copy
import importlib
import json
import logging
import os
import numpy as np
import pytest
import hwave.tsweep as ts


def test_explicit_temperatures_pass_through():
    assert ts.build_ladder({"temperatures": [0.01, 0.008, 0.006]}) == [0.01, 0.008, 0.006]


def test_generated_linear_ladder():
    out = ts.build_ladder({"T_start": 0.01, "T_stop": 0.002, "num": 5, "spacing": "linear"})
    assert out[0] == pytest.approx(0.01)
    assert out[-1] == pytest.approx(0.002)
    assert len(out) == 5
    assert all(out[i] > out[i + 1] for i in range(len(out) - 1))


def test_ladder_keys_in_any_case():
    assert ts.build_ladder({"t_START": 2.0, "t_stop": 1.0, "Num": 2}) == [2.0, 1.0]
    with pytest.raises(ValueError, match="Temperature'"):
        ts.build_ladder({"Temperature": [1.0]})


def test_generated_log_ladder():
    out = ts.build_ladder({"T_start": 0.01, "T_stop": 0.001, "num": 4, "spacing": "log"})
    assert out[0] == pytest.approx(0.01)
    assert out[-1] == pytest.approx(0.001)
    assert len(out) == 4


def test_neither_temperatures_nor_generator_raises():
    with pytest.raises(ValueError):
        ts.build_ladder({})


def test_non_descending_warns_but_returns(caplog):
    with caplog.at_level(logging.WARNING):
        out = ts.build_ladder({"temperatures": [0.002, 0.004], "warm_start": True})
    assert out == [0.002, 0.004]
    assert any("descend" in r.message.lower() for r in caplog.records)


def test_generated_single_point_ladder():
    # num == 1 is a distinct branch: yields [T_start], ignoring T_stop/spacing.
    assert ts.build_ladder(
        {"T_start": 0.01, "T_stop": 0.002, "num": 1, "spacing": "log"}) == [0.01]


def test_invalid_spacing_raises():
    with pytest.raises(ValueError):
        ts.build_ladder({"T_start": 0.01, "T_stop": 0.002, "num": 3, "spacing": "cubic"})


def test_resolve_sigma_name_default_and_custom():
    assert ts.resolve_sigma_name({"file": {"output": {}}}) == "sigma.npz"
    assert ts.resolve_sigma_name({"file": {"output": {"sigma": "sig"}}}) == "sig.npz"
    assert ts.resolve_sigma_name({"file": {"output": {"sigma": "s.npz"}}}) == "s.npz"


def test_resolve_gap_name_dynamic_vs_static():
    assert ts.resolve_gap_name({"eliashberg": {"frequency": "dynamic"}}) == "gap_dynamic.npz"
    assert ts.resolve_gap_name({"eliashberg": {}}) == "gap.npz"
    assert ts.resolve_gap_name({}) == "gap.npz"
    # any case, as in hwave_sc
    assert ts.resolve_gap_name({"eliashberg": {"Frequency": "dynamic"}}) == "gap_dynamic.npz"


def test_rung_dir_format():
    assert ts.rung_dir("/out", 0, 0.01).endswith("000_T0.01")
    assert ts.rung_dir("/out", 12, 0.002).endswith("012_T0.002")


_INTERACTION = {"Geometry": "geom.dat", "Transfer": "transfer.dat", "CoulombIntra": "u.dat"}


def _valid_base():
    return {"mode": {"mode": "FLEX", "calc_scheme": "general",
                     "param": {"CellShape": [2, 2, 1], "SubShape": [1, 1, 1],
                               "Nmat": 16, "filling": 0.5}},
            "file": {"input": {"interaction": dict(_INTERACTION)}, "output": {}},
            "eliashberg": {"frequency": "dynamic", "chi0q_mode": "flex",
                           "solver_mode": "eigenvalue"}}


def _solve_pairing_in_flex(param, key="longitudinal_bond_pairing"):
    """Ask for the pairing step of FLEX, with the settings it needs."""
    param.update({key: "singlet", "longitudinal_bond_channels": True,
                  "flex_hartree_fock": True})


def test_preflight_ok():
    ts.preflight(_valid_base(), {"run_eliashberg": True})


def test_preflight_requires_eigenvalue_solver_mode():
    # solver_mode "iteration" writes no parity/index-0 block -> reject
    base = _valid_base()
    base["eliashberg"]["solver_mode"] = "iteration"
    with pytest.raises(ValueError, match="solver_mode"):
        ts.preflight(base, {"run_eliashberg": True})
    # absent -> the hwave_sc default, "eigenvalue": accepted
    del base["eliashberg"]["solver_mode"]
    ts.preflight(base, {"run_eliashberg": True})
    # FLEX-only ladders are unaffected
    ts.preflight(base, {"run_eliashberg": False})


def test_documented_example_passes_preflight():
    # Mirror the complete [eliashberg]/[continuation] example in
    # docs/{en,ja}/source/rpa/tutorial/sc-index.rst so a copy-paste of the
    # tutorial does not fail hwave_tsweep preflight (issue #61).
    base = {
        "mode": {"mode": "FLEX",
                 "param": {"T": 0.02, "CellShape": [32, 32, 1],
                           "SubShape": [1, 1, 1], "Nmat": 512, "filling": 0.75}},
        "file": {"input": {"interaction": dict(_INTERACTION)}, "output": {"path_to_output": "output",
                                         "green": "green"}},
        "eliashberg": {"frequency": "dynamic", "chi0q_mode": "flex",
                       "pairing_type": "singlet",
                       "solver_mode": "eigenvalue"},
    }
    cont = {"T_start": 0.02, "T_stop": 0.005, "num": 6, "spacing": "log",
            "run_eliashberg": True, "warm_start": True, "seed_gap": True}
    ts.preflight(base, cont)


@pytest.mark.parametrize("drop", ["CellShape", "Nmat"])
def test_preflight_missing_shape_field(drop):
    base = _valid_base()
    del base["mode"]["param"][drop]
    with pytest.raises(ValueError, match=drop):
        ts.preflight(base, {"run_eliashberg": True})


def test_preflight_missing_filling_and_ncond():
    base = _valid_base()
    del base["mode"]["param"]["filling"]
    with pytest.raises(ValueError, match="filling"):
        ts.preflight(base, {"run_eliashberg": True})


def test_preflight_requires_filling_also_when_mu_is_fixed():
    """FLEX would run with mu alone, and hwave_sc refuse the rung after it."""
    base = _valid_base()
    base["mode"]["param"].update(filling=None, mu=0.0)
    del base["eliashberg"]["frequency"]
    with pytest.raises(ValueError, match="filling"):
        ts.preflight(base, {"run_eliashberg": True})


def test_path_to_input_none_is_refused_before_anything_is_written(tmp_path):
    base = _valid_base()
    base["file"]["output"]["green"] = "green"
    base["file"]["input"]["path_to_input"] = None
    out = tmp_path / "sweep"
    with pytest.raises(ValueError, match="path_to_input must be"):
        ts.run(dict(base, continuation={"temperatures": [0.5], "output_dir": str(out)}),
               dry_run=True)
    assert not out.exists()


def test_preflight_run_eliashberg_without_section():
    base = _valid_base()
    del base["eliashberg"]
    with pytest.raises(ValueError, match="eliashberg"):
        ts.preflight(base, {"run_eliashberg": True})
    # FLEX-only is fine without [eliashberg]:
    ts.preflight(base, {"run_eliashberg": False})


def test_preflight_refuses_an_unknown_frequency():
    base = _valid_base()
    base["eliashberg"]["frequency"] = "Dynamic"
    with pytest.raises(ValueError, match="frequency must be"):
        ts.preflight(base, {"run_eliashberg": True})


def test_preflight_refuses_ncond_with_hwave_sc():
    """hwave_sc would refuse Ncond after the FLEX step."""
    base = _valid_base()
    del base["mode"]["param"]["filling"]
    base["mode"]["param"]["Ncond"] = 4
    del base["eliashberg"]["frequency"]
    with pytest.raises(ValueError, match="does not support Ncond"):
        ts.preflight(base, {"run_eliashberg": True})
    ts.preflight(base, {"run_eliashberg": False})
    base["eliashberg"]["frequency"] = "dynamic"
    with pytest.raises(ValueError, match="does not support Ncond"):
        ts.preflight(base, {"run_eliashberg": True})


def test_none_in_eliashberg_is_not_given(tmp_path):
    base = _valid_base()
    base["eliashberg"].update(output_eigenvalue=None, solver_mode=None)
    base["file"]["output"]["green"] = "green"
    rows = ts.run(dict(base, continuation={"temperatures": [0.5], "output_dir": str(tmp_path)}),
                  dry_run=True)
    assert [row["status"] for row in rows] == ["dry"]


def test_none_in_mode_param_is_not_given():
    base = _valid_base()
    base["mode"]["param"]["Ncond"] = None
    ts.preflight(base, {"run_eliashberg": True})


@pytest.mark.parametrize("mode", ["RPA", "UHFk"])
def test_preflight_requires_flex(mode):
    base = _valid_base()
    base["mode"]["mode"] = mode
    for run_eliashberg in (True, False):
        with pytest.raises(ValueError, match="a temperature sweep runs FLEX"):
            ts.preflight(base, {"run_eliashberg": run_eliashberg})


def test_empty_ladder_is_refused(tmp_path):
    out = tmp_path / "sweep"
    with pytest.raises(ValueError, match="temperatures must be a list with at least one entry"):
        ts.run(dict(_valid_base(), continuation={"temperatures": [], "output_dir": str(out)}),
               dry_run=True)
    assert not out.exists()


def test_path_objects_are_names(tmp_path):
    from pathlib import Path
    base = _valid_base()
    base["file"]["output"].update(green=Path("green"), sigma=Path("sigma"))
    base["file"]["input"]["path_to_input"] = tmp_path
    rows = ts.run(dict(base, continuation={"temperatures": [0.5, 0.4],
                                           "output_dir": tmp_path / "sweep"}), dry_run=True)
    assert [row["status"] for row in rows] == ["dry", "dry"]


@pytest.mark.parametrize("key", ["fft_workers", "FFT_Workers"])
def test_preflight_checks_fft_workers_of_the_dynamic_solver(key):
    base = _valid_base()
    for value in (1.5, True, "many", -10**6):
        base["eliashberg"][key] = value
        with pytest.raises(ValueError, match="fft_workers must be an integer"):
            ts.preflight(base, {"run_eliashberg": True})
        ts.preflight(base, {"run_eliashberg": False})
    base["eliashberg"][key] = -1
    ts.preflight(base, {"run_eliashberg": True})
    # the static solver does not read the key, but hwave_sc checks its value
    base["eliashberg"].update({key: 1.5, "frequency": "static"})
    with pytest.raises(ValueError, match="fft_workers must be an integer"):
        ts.preflight(base, {"run_eliashberg": True})


def _check_green_of_sweep(base, tmp_path, run_eliashberg=True):
    ts.run(dict(base, continuation={
        "temperatures": [0.02, 0.01], "run_eliashberg": run_eliashberg}),
        base_dir=str(tmp_path), dry_run=True)


def _dynamic_flex_base():
    base = _valid_base()
    base["eliashberg"].update(frequency="dynamic", chi0q_mode="flex")
    return base


def test_sweep_requires_the_green_file_of_the_dynamic_solver(tmp_path):
    """hwave_sc builds the pair bubble from the Green function of the FLEX step
    and stopped only after that step when the file was not written (#493)."""
    base = _dynamic_flex_base()
    with pytest.raises(ValueError, match=r"\[file.output\] green"):
        _check_green_of_sweep(base, tmp_path)
    _check_green_of_sweep(base, tmp_path, run_eliashberg=False)     # FLEX only
    base["file"]["output"]["green"] = "green"
    _check_green_of_sweep(base, tmp_path)
    # written under a name that hwave_sc does not read
    base["file"]["output"]["green"] = "g_dressed"
    with pytest.raises(ValueError, match="flex_green"):
        _check_green_of_sweep(base, tmp_path)
    base["eliashberg"]["flex_green"] = "g_dressed.npz"
    _check_green_of_sweep(base, tmp_path)


def test_sweep_accepts_a_green_file_that_exists(tmp_path):
    base = _dynamic_flex_base()
    base["eliashberg"]["flex_green"] = str(tmp_path / "green.npz")
    # an absolute name is not written by the sweep, whatever green is
    for green in (None, "green"):
        if green is not None:
            base["file"]["output"]["green"] = green
        with pytest.raises(ValueError, match="green"):
            _check_green_of_sweep(base, tmp_path)
    (tmp_path / "green.npz").touch()
    _check_green_of_sweep(base, tmp_path)
    # one file per rung, next to its output directory
    del base["file"]["output"]["green"]
    base["eliashberg"]["flex_green"] = os.path.join("..", "staged.npz")
    for idx, T in enumerate((0.02, 0.01)):
        with pytest.raises(ValueError, match="green"):
            _check_green_of_sweep(base, tmp_path)
        rdir = ts.rung_dir(str(tmp_path / "tsweep"), idx, T)
        os.makedirs(os.path.join(rdir, "output"))
        open(os.path.join(rdir, "staged.npz"), "w").close()
    _check_green_of_sweep(base, tmp_path)


def test_sweep_leaves_the_green_file_of_the_static_solver_optional(tmp_path):
    base = _dynamic_flex_base()
    base["eliashberg"]["frequency"] = "static"
    _check_green_of_sweep(base, tmp_path)


@pytest.mark.parametrize("frequency", ["static", "dynamic"])
@pytest.mark.parametrize("channel", ["s", "c"])
def test_sweep_checks_both_susceptibilities_before_touching_outputs(tmp_path, frequency, channel):
    base = _dynamic_flex_base()
    base["eliashberg"]["frequency"] = frequency
    base["file"]["output"].update(green="green", **{"chiq_" + channel: "renamed.npz"})
    key = "flex_chi_" + channel
    with pytest.raises(ValueError, match=key):
        _check_green_of_sweep(base, tmp_path)
    assert not (tmp_path / "tsweep").exists()
    # A stale default name on every rung must not make this configuration valid.
    for idx, T in enumerate((0.02, 0.01)):
        out = tmp_path / "tsweep" / f"{idx:03d}_T{T}" / "output"
        out.mkdir(parents=True)
        (out / f"chiq_{channel}.npz").touch()
    summary = tmp_path / "tsweep" / "lambda_vs_T.dat"
    summary.write_text("old summary")
    with pytest.raises(ValueError, match=key):
        _check_green_of_sweep(base, tmp_path)
    assert summary.read_text() == "old summary"
    base["eliashberg"][key.upper()] = "./renamed.npz"
    _check_green_of_sweep(base, tmp_path)


def test_sweep_accepts_combined_and_explicit_staged_susceptibilities(tmp_path):
    base = _dynamic_flex_base()
    base["file"]["output"].update(green="green", chiq="both")
    base["eliashberg"].update(flex_chi_s="both.npz", flex_chi_c="both.npz")
    _check_green_of_sweep(base, tmp_path)
    staged = tmp_path / "external.npz"
    base["eliashberg"]["flex_chi_s"] = str(staged)
    with pytest.raises(ValueError, match="flex_chi_s"):
        _check_green_of_sweep(base, tmp_path)
    staged.touch()
    _check_green_of_sweep(base, tmp_path)


@pytest.mark.parametrize("frequency", ["static", "dynamic"])
def test_sweep_does_not_pick_up_an_unrequested_green(tmp_path, frequency):
    base = _dynamic_flex_base()
    base["eliashberg"]["frequency"] = frequency
    for idx, T in enumerate((0.02, 0.01)):
        out = tmp_path / "tsweep" / f"{idx:03d}_T{T}" / "output"
        out.mkdir(parents=True)
        (out / "green.npz").touch()
    with pytest.raises(ValueError, match="flex_green"):
        _check_green_of_sweep(base, tmp_path)
    base["eliashberg"]["flex_green"] = "green.npz"  # expressly staged
    _check_green_of_sweep(base, tmp_path)


def test_static_load_needs_the_chi0q_output_unless_it_computes_the_bubble(tmp_path):
    base = _valid_base()
    base["eliashberg"].update(frequency="static", chi0q_mode="load")
    with pytest.raises(ValueError, match=r"\[file.output\] chi0q"):
        _check_green_of_sweep(base, tmp_path)
    base["file"]["output"]["chi0q"] = "bare.npz"
    _check_green_of_sweep(base, tmp_path)
    base["mode"]["param"]["iterationmax"] = 0
    with pytest.raises(ValueError, match="IterationMax"):
        _check_green_of_sweep(base, tmp_path)
    _check_green_of_sweep(base, tmp_path, run_eliashberg=False)
    base["eliashberg"]["chi0q_mode"] = "calc"
    _check_green_of_sweep(base, tmp_path)
    base["eliashberg"].update(chi0q_mode="load", bond_channels=True)
    _check_green_of_sweep(base, tmp_path)


def test_dynamic_bond_sweep_uses_the_bond_archive_instead(tmp_path):
    base = _dynamic_flex_base()
    base["eliashberg"]["bond_channels"] = True
    base["file"]["output"].update(green="green", chiq_s="unused")
    with pytest.raises(ValueError, match="flex_bond_archive"):
        _check_green_of_sweep(base, tmp_path)
    base["mode"]["param"].update(SubShape=[1, 1, 1], flex_hartree_fock=True,
                                  longitudinal_bond_channels=True, longitudinal_bond_output_full=True)
    _check_green_of_sweep(base, tmp_path)
    # the solver by bond takes its words in any case
    base["eliashberg"]["solver_mode"] = "Eigenvalue"
    ts.preflight(base, {"run_eliashberg": True})
    # integral floats are integers, as in the FLEX step
    base["mode"]["param"].update(Nmat=16.0, IterationMax=10.0)
    _check_green_of_sweep(base, tmp_path)
    ts.run(dict(base, continuation={"temperatures": [0.5], "output_dir": str(tmp_path)}),
           dry_run=True)


@pytest.mark.parametrize("frequency", ["static", "dynamic"])
def test_preflight_checks_num_eigenvalues(frequency):
    base = _valid_base()
    base["eliashberg"]["frequency"] = frequency
    for value in ("many", 4.5, float("nan"), "4", True):
        base["eliashberg"]["Num_Eigenvalues"] = value
        with pytest.raises(ValueError, match="num_eigenvalues must be"):
            ts.preflight(base, {"run_eliashberg": True})
        ts.preflight(base, {"run_eliashberg": False})
        # the FLEX step reads the key too when it solves the pairing itself
        pairing = copy.deepcopy(base)
        _solve_pairing_in_flex(pairing["mode"]["param"])
        with pytest.raises(ValueError, match="num_eigenvalues must be"):
            ts.preflight(pairing, {"run_eliashberg": False})
    for value in (4, 4.0, None):       # None: not given
        base["eliashberg"]["Num_Eigenvalues"] = value
        ts.preflight(base, {"run_eliashberg": True})


def test_preflight_checks_solver_mode_of_the_in_process_pairing():
    """The FLEX step reads solver_mode, in any case, when it solves the pairing
    itself; it used to refuse an unknown one after the sweep had replaced its
    summary and manifest."""
    base = _valid_base()
    param = base["mode"]["param"]
    for value in ("bogus", "", 1):
        base["eliashberg"]["Solver_Mode"] = value
        base["eliashberg"].pop("solver_mode", None)
        ts.preflight(base, {"run_eliashberg": False})      # not read
        _solve_pairing_in_flex(param)
        for run_eli in (False, True):
            with pytest.raises(ValueError, match=r"\[eliashberg\] solver_mode"):
                ts.preflight(base, {"run_eliashberg": run_eli})
        del param["longitudinal_bond_pairing"]
    _solve_pairing_in_flex(param)
    for value in ("iteration", "Eigenvalue", "BOTH"):
        base["eliashberg"]["Solver_Mode"] = value
        ts.preflight(base, {"run_eliashberg": False})
    del base["eliashberg"]["Solver_Mode"]
    ts.preflight(base, {"run_eliashberg": False})


def test_unknown_in_process_solver_mode_leaves_the_checkpoint(monkeypatch, tmp_path):
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008], run_eli=False)
    _solve_pairing_in_flex(base["mode"]["param"])
    ts.run(base, base_dir=str(tmp_path))
    files = [p for p in sorted((tmp_path / "sweep").rglob("*")) if p.is_file()]
    before = [p.read_bytes() for p in files]
    base["eliashberg"]["solver_mode"] = "bogus"
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    with pytest.raises(ValueError, match=r"\[eliashberg\] solver_mode"):
        ts.run(base, base_dir=str(tmp_path))
    assert calls == {"flex": [], "eli": []}
    assert [p.read_bytes() for p in files] == before


def test_make_rung_dicts_first_rung_no_seeds():
    base = _valid_base()
    base["file"]["input"]["sigma_init"] = "stale.npz"      # must be stripped
    base["eliashberg"]["seed_eigenvector"] = "stale_gap.npz"
    base["continuation"] = {"temperatures": [0.01]}         # must be dropped
    flex, eli = ts.make_rung_dicts(base, 0.01, "/o/000_T0.01", run_eliashberg=True)
    assert flex["mode"]["param"]["T"] == 0.01
    assert flex["file"]["output"]["path_to_output"] == "/o/000_T0.01"
    assert flex["file"]["input"]["path_to_flex_output"] == "/o/000_T0.01"
    assert "sigma_init" not in flex["file"]["input"]          # stripped, no seed
    assert "seed_eigenvector" not in eli["eliashberg"]
    assert "continuation" not in flex and "continuation" not in eli


def test_make_rung_dicts_strips_a_stale_seed_in_any_case():
    base = _valid_base()
    base["eliashberg"]["Seed_Eigenvector"] = "stale_gap.npz"
    _, eli = ts.make_rung_dicts(base, 0.01, "/o/000_T0.01", run_eliashberg=True)
    assert [k for k in eli["eliashberg"] if k.lower() == "seed_eigenvector"] == []
    _, eli = ts.make_rung_dicts(base, 0.01, "/o/001_T0.01", run_eliashberg=True,
                                seed_gap="/o/gap.npz")
    assert eli["eliashberg"]["seed_eigenvector"] == "/o/gap.npz"
    assert base["eliashberg"]["Seed_Eigenvector"] == "stale_gap.npz"


def test_make_rung_dicts_seeded_rung():
    base = _valid_base()
    flex, eli = ts.make_rung_dicts(base, 0.008, "/o/001_T0.008", run_eliashberg=True,
                                   sigma_init="/o/000_T0.01/output/sigma.npz",
                                   seed_gap="/o/000_T0.01/output/gap_dynamic.npz")
    assert flex["file"]["input"]["sigma_init"] == "/o/000_T0.01/output/sigma.npz"
    assert eli["eliashberg"]["seed_eigenvector"] == "/o/000_T0.01/output/gap_dynamic.npz"


def test_make_rung_dicts_flex_only():
    base = _valid_base()
    del base["eliashberg"]
    flex, eli = ts.make_rung_dicts(base, 0.01, "/o/000_T0.01", run_eliashberg=False)
    assert eli is None
    assert "path_to_flex_output" not in flex["file"]["input"]


def test_make_rung_dicts_invariance_except_seed_keys():
    import copy
    base = _valid_base()
    flex, eli = ts.make_rung_dicts(base, 0.008, "/o/r", run_eliashberg=True,
                                   sigma_init="S", seed_gap="G")
    # canonical = flex without its sigma_init:
    canon = copy.deepcopy(flex)
    del canon["file"]["input"]["sigma_init"]
    eli_canon = copy.deepcopy(eli)
    del eli_canon["eliashberg"]["seed_eigenvector"]
    assert canon == eli_canon      # differ only by their own seed keys


def test_make_rung_dicts_does_not_mutate_base():
    base = _valid_base()
    base["file"]["input"]["sigma_init"] = "stale.npz"
    base["eliashberg"]["seed_eigenvector"] = "stale_gap.npz"
    base["continuation"] = {"temperatures": [0.01]}
    base["mode"]["param"]["T"] = 0.5
    ts.make_rung_dicts(base, 0.008, "/o/r", run_eliashberg=True,
                       sigma_init="S", seed_gap="G")
    # caller's base must be untouched (function operates on deep copies only)
    assert base["file"]["input"]["sigma_init"] == "stale.npz"
    assert base["eliashberg"]["seed_eigenvector"] == "stale_gap.npz"
    assert base["continuation"] == {"temperatures": [0.01]}
    assert base["mode"]["param"]["T"] == 0.5


def test_parse_leading_eig_with_match(tmp_path):
    p = tmp_path / "eigenvalue.dat"
    p.write_text("# Eigenvalue analysis\n"
                 "# index  Re  Im  |ev|  match\n"
                 "   0  6.63000000e-01  0.00000000e+00  6.63e-01 1\n"
                 "   1  3.20000000e-01  0.00000000e+00  3.20e-01 0\n")
    re, im, match = ts.parse_leading_eig(str(p))
    assert re == pytest.approx(0.663)
    assert im == pytest.approx(0.0)
    assert match == 1


def test_parse_leading_eig_no_match_column(tmp_path):
    p = tmp_path / "eigenvalue.dat"
    p.write_text("# index Re Im |ev|\n   0  4.00e-01  1.00e-02  4.0e-01\n")
    re, im, match = ts.parse_leading_eig(str(p))
    assert re == pytest.approx(0.4) and im == pytest.approx(0.01) and match == -1


def test_parse_leading_eig_missing_raises(tmp_path):
    with pytest.raises(ValueError):
        ts.parse_leading_eig(str(tmp_path / "nope.dat"))


def test_write_summary_schema(tmp_path):
    p = tmp_path / "lambda_vs_T.dat"
    ts.write_summary(str(p), [
        {"idx": 0, "T": 0.01, "status": "ok", "error_stage": "none",
         "re": 0.361, "im": 0.0, "match": 1, "flex_converged": 1, "flex_iter": 14},
        {"idx": 1, "T": 0.006, "status": "error", "error_stage": "eliashberg",
         "re": float("nan"), "im": float("nan"), "match": -1,
         "flex_converged": 1, "flex_iter": 12},
    ])
    text = p.read_text().splitlines()
    assert text[0].startswith("#")
    lines = [text[0]] + [ln for ln in text if not ln.startswith("#")]
    assert "0.361000" in lines[1] and "ok" in lines[1] and "none" in lines[1]
    assert "nan" in lines[2] and "error" in lines[2] and "eliashberg" in lines[2]


def _cont_base(tmp_path, temps, run_eli=True):
    base = _valid_base()
    base["file"]["output"]["green"] = "green"
    base["continuation"] = {"temperatures": temps, "output_dir": "sweep",
                            "run_eliashberg": run_eli, "warm_start": True,
                            "seed_gap": True, "summary_file": "lambda_vs_T.dat"}
    return base


def _install_fake_solvers(monkeypatch, tmp_path, fail_at=None):
    """Fake qlms.run: writes a sigma.npz, returns converged dict, records calls.
    Fake sc.calc_eliashberg: writes eigenvalue.dat + gap_dynamic.npz."""
    calls = {"flex": [], "eli": []}

    def fake_flex(*, input_dict):
        calls["flex"].append(copy.deepcopy(input_dict))
        out = input_dict["file"]["output"]["path_to_output"]
        os.makedirs(out, exist_ok=True)
        np.savez(os.path.join(out, "sigma.npz"), sigma=np.ones((1,)), momentum_convention="e_plus_ikR")
        # a FLEX run whose static RPA pole check ran and did not flag
        return {"scf_converged": True, "scf_iterations": 10,
                "rpa_past_pole": False}

    def fake_eli(input_dict):
        calls["eli"].append(copy.deepcopy(input_dict))
        T = input_dict["mode"]["param"]["T"]
        if fail_at is not None and abs(T - fail_at) < 1e-12:
            raise RuntimeError("boom")
        out = input_dict["file"]["output"]["path_to_output"]
        os.makedirs(out, exist_ok=True)
        np.savez(os.path.join(out, "gap_dynamic.npz"), gap=np.ones((1,)))
        with open(os.path.join(out, "eigenvalue.dat"), "w") as fw:
            fw.write("# index Re Im |ev| match\n0 0.5 0.0 0.5 1\n")

    monkeypatch.setattr("hwave.qlms.run", fake_flex)
    monkeypatch.setattr("hwave.sc.calc_eliashberg", fake_eli)
    return calls


def test_run_chains_seeds(monkeypatch, tmp_path):
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    rows = ts.run(base, base_dir=str(tmp_path))
    assert [r["status"] for r in rows] == ["ok", "ok", "ok"]
    # rung 0 has no seeds; rung 1,2 point at previous rung outputs, absolute
    assert "sigma_init" not in calls["flex"][0]["file"]["input"]
    si1 = calls["flex"][1]["file"]["input"]["sigma_init"]
    assert os.path.isabs(si1) and "000_T0.01" in si1 and si1.endswith("sigma.npz")
    seed1 = calls["eli"][1]["eliashberg"]["seed_eigenvector"]
    assert os.path.isabs(seed1) and "000_T0.01" in seed1 and seed1.endswith("gap_dynamic.npz")
    # summary file written under absolute output_dir
    assert os.path.exists(os.path.join(tmp_path, "sweep", "lambda_vs_T.dat"))


def test_run_nan_leading_eigenpair_is_an_error_and_not_chained(monkeypatch,
                                                             tmp_path):
    """A NaN leading eigenpair (eigen_converged = false) is not a result: the
    rung is an Eliashberg error and its placeholder gap is not chained as the
    next rung's seed_eigenvector."""
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    import hwave.sc as sc_mod
    fake = sc_mod.calc_eliashberg

    def nan_at_second(input_dict):
        fake(input_dict)
        if abs(input_dict["mode"]["param"]["T"] - 0.008) < 1e-12:
            out = input_dict["file"]["output"]["path_to_output"]
            with open(os.path.join(out, "eigenvalue.dat"), "w") as fw:
                fw.write("# eigen_converged=false\n"
                         "# index Re Im |ev| match\n0 nan nan nan 1\n")
    monkeypatch.setattr("hwave.sc.calc_eliashberg", nan_at_second)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    rows = ts.run(base, base_dir=str(tmp_path), keep_going=True)
    assert [r["status"] for r in rows] == ["ok", "error", "ok"]
    assert rows[1]["error_stage"] == "eliashberg"
    assert "seed_eigenvector" not in calls["eli"][2]["eliashberg"]


def test_run_error_stops_chain(monkeypatch, tmp_path):
    _install_fake_solvers(monkeypatch, tmp_path, fail_at=0.008)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    rows = ts.run(base, base_dir=str(tmp_path))
    assert [r["status"] for r in rows] == ["ok", "error"]           # stopped
    assert rows[1]["error_stage"] == "eliashberg"


def test_run_keep_going_reseeds(monkeypatch, tmp_path):
    calls = _install_fake_solvers(monkeypatch, tmp_path, fail_at=0.008)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    rows = ts.run(base, base_dir=str(tmp_path), keep_going=True)
    assert [r["status"] for r in rows] == ["ok", "error", "ok"]
    # rung 2 (0.006) cold-started (no seed: prev rung failed)
    assert "sigma_init" not in calls["flex"][2]["file"]["input"]


@pytest.mark.parametrize("solver, stage", [("hwave.qlms.run", "flex"),
                                           ("hwave.sc.calc_eliashberg", "eliashberg")])
@pytest.mark.parametrize("keep_going, status", [(False, ["ok", "error"]),
                                                (True, ["ok", "error", "ok"])])
def test_run_records_a_rung_that_exits(monkeypatch, tmp_path, caplog, solver, stage,
                                       keep_going, status):
    """The input checks FLEX shares with RPA log an error and call sys.exit(1).
    That ended the whole sweep: no row in the summary, no next rung."""
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    module, name = solver.rsplit(".", 1)
    fake = getattr(importlib.import_module(module), name)

    def exits(input_dict):
        if input_dict["mode"]["param"]["T"] == 0.008:
            raise SystemExit(1)
        return fake(input_dict=input_dict)
    monkeypatch.setattr(solver, exits)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    rows = ts.run(base, base_dir=str(tmp_path), keep_going=keep_going)
    assert [r["status"] for r in rows] == status
    assert rows[1]["error_stage"] == stage
    saved = ts.read_summary_rows(str(tmp_path / "sweep" / "lambda_vs_T.dat"))
    assert [r["status"] for r in saved] == status
    assert saved[1]["error_stage"] == stage
    assert "T=0.008 failed at %s: the solver ended with exit status 1" % stage in caplog.text
    if keep_going:
        assert "sigma_init" not in calls["flex"][-1]["file"]["input"]
        assert "seed_eigenvector" not in calls["eli"][-1]["eliashberg"]


def test_run_dry_run_invokes_no_solver(monkeypatch, tmp_path):
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    rows = ts.run(base, base_dir=str(tmp_path), dry_run=True)
    assert calls["flex"] == [] and calls["eli"] == []
    assert all(r["status"] == "dry" for r in rows)


def test_run_injects_sigma_output_for_warm_start(monkeypatch, tmp_path):
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])       # _valid_base has no file.output.sigma
    assert "sigma" not in base["file"]["output"]
    ts.run(base, base_dir=str(tmp_path))
    # every FLEX dict must carry a sigma output name so the self-energy is written
    assert all(f["file"]["output"].get("sigma") == "sigma" for f in calls["flex"])


def test_run_respects_custom_sigma_output(monkeypatch, tmp_path):
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    base["file"]["output"]["sigma"] = "selfE"        # user-set name is preserved
    ts.run(base, base_dir=str(tmp_path))
    assert all(f["file"]["output"]["sigma"] == "selfE" for f in calls["flex"])


def test_run_does_not_mutate_caller_input(monkeypatch, tmp_path):
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    base["file"]["input"]["path_to_input"] = "rel/inputs"   # relative -> resolved inside
    snapshot = copy.deepcopy(base)
    ts.run(base, base_dir=str(tmp_path))
    assert base == snapshot        # run() operates on its own deep copy


def test_main_dry_run(monkeypatch, tmp_path, capsys):
    # tomli_w is not a project dependency; write the TOML as plain text
    # instead of relying on it (see plan Task 8 fallback).
    toml_path = tmp_path / "in.toml"
    toml_path.write_text(
        '[mode]\nmode="FLEX"\n'
        '[mode.param]\nCellShape=[2,2,1]\nSubShape=[1,1,1]\nNmat=16\nfilling=0.5\n'
        '[file.input.interaction]\nGeometry="geom.dat"\nTransfer="transfer.dat"\n[file.output]\n'
        '[continuation]\ntemperatures=[0.01,0.008]\noutput_dir="sweep"\n'
        'run_eliashberg=false\n')
    monkeypatch.setattr("sys.argv", ["hwave_tsweep", str(toml_path), "--dry-run"])
    ts.main()
    # dry-run writes a summary of planned rungs, invokes no solver
    assert (tmp_path / "sweep" / "lambda_vs_T.dat").exists()


def _run_main(monkeypatch, tmp_path, *options, frequency="static", output=""):
    """Exit status of the command ``hwave_tsweep`` over three temperatures."""
    toml_path = tmp_path / "in.toml"
    toml_path.write_text(
        '[mode]\nmode="FLEX"\n'
        '[mode.param]\nCellShape=[2,2,1]\nSubShape=[1,1,1]\nNmat=16\nfilling=0.5\n'
        '[file.input.interaction]\nGeometry="geom.dat"\nTransfer="transfer.dat"\n[file.output]\n%s\n'
        '[eliashberg]\nfrequency="%s"\nchi0q_mode="flex"\n'
        '[continuation]\ntemperatures=[0.01,0.008,0.006]\noutput_dir="sweep"\n'
        % (output, frequency))
    monkeypatch.setattr("sys.argv", ["hwave_tsweep", str(toml_path), *options])
    try:
        ts.main()
    except SystemExit as exc:
        return exc.code or 0
    return 0


@pytest.mark.parametrize("options, nrows", [((), 2), (("--keep-going",), 3)])
def test_main_exit_status_of_a_failed_rung(monkeypatch, tmp_path, caplog, options, nrows):
    """A sweep with a failed rung ended with exit status 0 (#493)."""
    _install_fake_solvers(monkeypatch, tmp_path, fail_at=0.008)
    assert _run_main(monkeypatch, tmp_path, *options) == 1
    rows = ts.read_summary_rows(str(tmp_path / "sweep" / "lambda_vs_T.dat"))
    assert len(rows) == nrows          # the summary is still written
    assert "T=0.008" in caplog.records[-1].getMessage()


@pytest.mark.parametrize("options", [(), ("--dry-run",)])
def test_main_exit_status_of_a_successful_sweep(monkeypatch, tmp_path, options):
    _install_fake_solvers(monkeypatch, tmp_path)
    assert _run_main(monkeypatch, tmp_path, *options) == 0


def test_main_dry_run_reports_the_missing_green_file(monkeypatch, tmp_path):
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    with pytest.raises(ValueError, match=r"\[file.output\] green"):
        _run_main(monkeypatch, tmp_path, "--dry-run", frequency="dynamic")
    assert calls["flex"] == []
    assert _run_main(monkeypatch, tmp_path, "--dry-run", frequency="dynamic",
                     output='green="green"') == 0


# --- resume / restart (issue #64) -------------------------------------------

def _rout(tmp_path, idx, T):
    return os.path.join(tmp_path, "sweep", ts.rung_dir("", idx, T).lstrip("/"),
                        "output")


def test_resume_after_eliashberg_complete_sweep_is_noop(monkeypatch, tmp_path):
    """A fully completed sweep resumed reruns NO solver and reproduces every
    rung from the recorded state."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    ts.run(base, base_dir=str(tmp_path))
    calls2 = _install_fake_solvers(monkeypatch, tmp_path)     # fresh call log
    rows = ts.run(base, base_dir=str(tmp_path), resume=True)
    assert calls2["flex"] == [] and calls2["eli"] == []
    assert [r["status"] for r in rows] == ["ok", "ok", "ok"]


def test_resume_after_flex_interruption_reseeds(monkeypatch, tmp_path):
    """Interrupted mid-sweep (rung 1's Eliashberg failed): resume reuses the
    completed rung 0 and restarts at rung 1, seeded from rung 0."""
    _install_fake_solvers(monkeypatch, tmp_path, fail_at=0.008)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    rows1 = ts.run(base, base_dir=str(tmp_path))
    assert [r["status"] for r in rows1] == ["ok", "error"]

    calls2 = _install_fake_solvers(monkeypatch, tmp_path)     # healthy now
    rows2 = ts.run(base, base_dir=str(tmp_path), resume=True)
    # rung 0 reused (not recomputed): first solver call is rung 1
    assert calls2["flex"], "resume ran no rungs"
    assert calls2["flex"][0]["mode"]["param"]["T"] == 0.008
    # ... and it is seeded from rung 0's outputs
    si = calls2["flex"][0]["file"]["input"].get("sigma_init")
    assert si and "000_T0.01" in si and si.endswith("sigma.npz")
    seed = calls2["eli"][0]["eliashberg"].get("seed_eigenvector")
    assert seed and "000_T0.01" in seed
    assert [r["status"] for r in rows2] == ["ok", "ok", "ok"]


def test_resume_detects_corrupt_eigenvalue(monkeypatch, tmp_path):
    """A rung whose eigenvalue.dat is unparseable is NOT reused even if the
    summary marked it ok; it (and everything after) is recomputed."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    ts.run(base, base_dir=str(tmp_path))
    # corrupt rung 1's eigenvalue.dat
    eig = os.path.join(_rout(tmp_path, 1, 0.008), "eigenvalue.dat")
    with open(eig, "w") as fw:
        fw.write("# garbage\nnot a number here\n")
    calls2 = _install_fake_solvers(monkeypatch, tmp_path)
    ts.run(base, base_dir=str(tmp_path), resume=True)
    assert [c["mode"]["param"]["T"] for c in calls2["flex"]] == [0.008, 0.006]


def test_resume_detects_missing_output(monkeypatch, tmp_path):
    """A rung missing its eigenvalue.dat on disk is recomputed (file existence
    is checked, not only the summary)."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    ts.run(base, base_dir=str(tmp_path))
    os.remove(os.path.join(_rout(tmp_path, 1, 0.008), "eigenvalue.dat"))
    calls2 = _install_fake_solvers(monkeypatch, tmp_path)
    ts.run(base, base_dir=str(tmp_path), resume=True)
    assert [c["mode"]["param"]["T"] for c in calls2["flex"]] == [0.008, 0.006]


@pytest.mark.parametrize("name", ["sigma.npz", "gap_dynamic.npz"])
def test_resume_detects_corrupt_seed(monkeypatch, tmp_path, name):
    """A present but unreadable seed forces its producing rung to rerun."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    ts.run(base, base_dir=str(tmp_path))
    with open(os.path.join(_rout(tmp_path, 1, 0.008), name), "wb") as fw:
        fw.write(b"not an npz")
    calls2 = _install_fake_solvers(monkeypatch, tmp_path)
    ts.run(base, base_dir=str(tmp_path), resume=True)
    assert [c["mode"]["param"]["T"] for c in calls2["flex"]] == [0.008, 0.006]


@pytest.mark.parametrize("damage", [
    "short_eig", "short_npz", "bad_crc", "nan_sigma", "inf_gap", "failed_gap",
    "wrong_T", "bad_T", "summary_re", "summary_im", "summary_match",
])
def test_resume_recomputes_damaged_rung_and_suffix(monkeypatch, tmp_path, damage):
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    rows = ts.run(base, base_dir=str(tmp_path))
    out = tmp_path / "sweep" / "001_T0.008" / "output"
    if damage.startswith("summary_"):
        key = damage[len("summary_"):]
        rows[1][key] = {"re": 1.5, "im": np.nan, "match": 0}[key]
        ts.write_summary(tmp_path / "sweep" / "lambda_vs_T.dat", rows)
    elif damage == "short_eig":
        (out / "eigenvalue.dat").write_text("0 0.5")
    elif damage == "short_npz":
        path = out / "sigma.npz"
        path.write_bytes(path.read_bytes()[:80])
    elif damage == "bad_crc":
        # Change a payload byte, leaving a readable ZIP directory.
        import zipfile
        path = out / "sigma.npz"
        with zipfile.ZipFile(path) as z:
            payload = z.read("sigma.npy")
        raw = bytearray(path.read_bytes())
        raw[raw.index(payload) + len(payload) - 1] ^= 1
        path.write_bytes(raw)
    elif damage == "nan_sigma":
        np.savez(out / "sigma.npz", sigma=[np.nan])
    else:
        fields = {"inf_gap": dict(gap=[np.inf]),
                  "failed_gap": dict(gap=[1.], eigen_converged=False),
                  "wrong_T": dict(gap=[1.], T=0.01),
                  "bad_T": dict(gap=[1.], T=np.nan)}
        np.savez(out / "gap_dynamic.npz", **fields[damage])
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    repaired = ts.run(base, base_dir=str(tmp_path), resume=True)
    assert [c["mode"]["param"]["T"] for c in calls["flex"]] == [0.008, 0.006]
    assert "000_T0.01" in calls["flex"][0]["file"]["input"]["sigma_init"]
    assert [r["re"] for r in repaired] == [0.5] * 3


def test_resume_preserves_temperature_at_summary_precision(monkeypatch, tmp_path):
    """The checkpoint uses %.12g whereas the manifest retains the full T."""
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [1.234567890124, 1.0])
    ts.run(base, base_dir=str(tmp_path))
    calls["flex"].clear()
    ts.run(base, base_dir=str(tmp_path), resume=True)
    assert calls["flex"] == []


def test_resume_config_mismatch_fails_fast(monkeypatch, tmp_path):
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    ts.run(base, base_dir=str(tmp_path))
    base2 = copy.deepcopy(base)
    base2["mode"]["param"]["Nmat"] = 998                     # shape change
    with pytest.raises(ValueError, match="configuration mismatch"):
        ts.run(base2, base_dir=str(tmp_path), resume=True)


def test_resume_ladder_mismatch_fails_fast(monkeypatch, tmp_path):
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    ts.run(base, base_dir=str(tmp_path))
    base2 = _cont_base(tmp_path, [0.01, 0.008, 0.006])       # different ladder
    with pytest.raises(ValueError, match="ladder mismatch"):
        ts.run(base2, base_dir=str(tmp_path), resume=True)


def test_resume_without_manifest_fails_fast(monkeypatch, tmp_path):
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    with pytest.raises(ValueError, match="manifest"):
        ts.run(base, base_dir=str(tmp_path), resume=True)


def test_resume_via_continuation_flag(monkeypatch, tmp_path):
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    ts.run(base, base_dir=str(tmp_path))
    base["continuation"]["resume"] = True                    # config-driven resume
    calls2 = _install_fake_solvers(monkeypatch, tmp_path)
    rows = ts.run(base, base_dir=str(tmp_path))
    assert calls2["flex"] == [] and calls2["eli"] == []
    assert [r["status"] for r in rows] == ["ok", "ok", "ok"]


def test_fresh_run_writes_manifest(monkeypatch, tmp_path):
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    ts.run(base, base_dir=str(tmp_path))
    assert os.path.exists(os.path.join(tmp_path, "sweep", ts.MANIFEST_NAME))


def test_fresh_run_invalidates_old_summary_before_new_manifest(monkeypatch,
                                                               tmp_path):
    """An interrupted fresh run cannot pair old rows with its new manifest."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    ts.run(base, base_dir=str(tmp_path))

    original = ts.write_manifest

    def interrupt_after_checkpoint_reset(*args, **kwargs):
        original(*args, **kwargs)
        raise KeyboardInterrupt

    monkeypatch.setattr(ts, "write_manifest", interrupt_after_checkpoint_reset)
    with pytest.raises(KeyboardInterrupt):
        ts.run(base, base_dir=str(tmp_path))
    assert ts.read_summary_rows(
        os.path.join(tmp_path, "sweep", "lambda_vs_T.dat")) == []


def test_resume_rejects_unknown_manifest_version(monkeypatch, tmp_path):
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    ts.run(base, base_dir=str(tmp_path))
    manifest = os.path.join(tmp_path, "sweep", ts.MANIFEST_NAME)
    with open(manifest) as f:
        data = json.load(f)
    data["version"] += 1
    with open(manifest, "w") as f:
        json.dump(data, f)
    with pytest.raises(ValueError, match="version mismatch"):
        ts.run(base, base_dir=str(tmp_path), resume=True)


@pytest.mark.parametrize("old_version, change, issue", [
    (3, "seed_eigenvector", "392"),
    (4, "combined-parity", "404"),
])
def test_resume_refuses_a_sweep_from_before_dynamic_selection_fixes(
        monkeypatch, tmp_path, old_version, change, issue):
    """Older dynamic rungs can carry a leader that is no longer selected."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    ts.run(base, base_dir=str(tmp_path))
    manifest = os.path.join(tmp_path, "sweep", ts.MANIFEST_NAME)
    with open(manifest) as f:
        data = json.load(f)
    assert data["version"] == ts._MANIFEST_VERSION == 5
    data["version"] = old_version
    with open(manifest, "w") as f:
        json.dump(data, f)
    with pytest.raises(ValueError) as exc:
        ts.run(base, base_dir=str(tmp_path), resume=True)
    msg = str(exc.value)
    assert "version mismatch" in msg
    assert change in msg and issue in msg
    # correct for every older sweep (FLEX-only and static ones too): no
    # claim that the rungs themselves are incompatible
    assert "cannot be mixed" not in msg
    assert "not resumed" in msg
    assert "fresh output_dir" in msg
    # the remedy works for a config-driven resume as well
    assert "--resume" in msg and "[continuation] resume = false" in msg


@pytest.mark.parametrize("run_eli, frequency, in_process, mode, expected", [
    (True, "dynamic", False, "eigenvalue", 6),
    (True, "dynamic", False, "both", 6),
    (False, "static", True, "eigenvalue", 6),
    (False, "dynamic", True, "iteration", 5),
    (True, "static", False, "eigenvalue", 4),
    (False, "dynamic", False, "eigenvalue", 4),
])
def test_only_dynamic_shift_invert_eigenvalue_sweeps_change_version(
        monkeypatch, tmp_path, run_eli, frequency, in_process, mode, expected):
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008], run_eli=run_eli)
    base["eliashberg"].update(frequency=frequency, solver_mode=mode,
                              eigenvalue_method="shift-invert-gmres")
    if in_process:
        _solve_pairing_in_flex(base["mode"]["param"])
    ts.run(base, base_dir=str(tmp_path))
    folder = tmp_path / "sweep"
    manifest = ts.load_manifest(folder)
    assert manifest["version"] == expected
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    ts.run(base, base_dir=str(tmp_path), resume=True)
    assert calls == {"flex": [], "eli": []}
    if expected == 6:
        manifest["version"] = 5
        (folder / ts.MANIFEST_NAME).write_text(json.dumps(manifest))
        with pytest.raises(ValueError, match="issue #439"):
            ts.run(base, base_dir=str(tmp_path), resume=True)


@pytest.mark.parametrize("method, expect", [
    ("shift-invert-gmres", True), ("arnoldi", False), (None, False)])
def test_seeded_shift_invert_ladder_logs_the_branch_tracking(
        monkeypatch, tmp_path, caplog, method, expect):
    """A seeded shift-invert ladder reports the seed-tracked branch, not the
    largest real part: hwave_tsweep says so once at INFO."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    if method is not None:
        base["eliashberg"]["eigenvalue_method"] = method
    with caplog.at_level(logging.INFO, logger="qlms.tsweep"):
        ts.run(base, base_dir=str(tmp_path))
    hits = [r for r in caplog.records
            if "seed-tracked branch" in r.getMessage()]
    assert len(hits) == (1 if expect else 0)
    if expect:
        assert hits[0].levelno == logging.INFO


def test_summary_roundtrip_and_atomic(tmp_path):
    p = str(tmp_path / "lambda_vs_T.dat")
    rows = [
        {"idx": 0, "T": 0.01, "status": "ok", "error_stage": "none",
         "re": 0.36, "im": 0.0, "match": 1, "flex_converged": 1, "flex_iter": 14},
        {"idx": 1, "T": 0.008, "status": "not_converged", "error_stage": "none",
         "re": 0.41, "im": 0.0, "match": 1, "flex_converged": 0, "flex_iter": 50},
    ]
    ts.write_summary(p, rows)
    # atomic: no staging file (`.tmp.<pid>`) left behind after a clean write
    import glob
    assert glob.glob(p + ".tmp*") == []
    back = ts.read_summary_rows(p)
    assert [r["idx"] for r in back] == [0, 1]
    assert back[0]["status"] == "ok" and back[1]["status"] == "not_converged"
    assert abs(back[0]["re"] - 0.36) < 1e-9
    assert back[1]["flex_converged"] == 0 and back[1]["flex_iter"] == 50


def test_fingerprint_ignores_temperature_but_tracks_shape():
    base = _valid_base()
    base["mode"]["param"]["T"] = 0.01
    fp_a = ts.config_fingerprint(base, run_eli=True)
    base["mode"]["param"]["T"] = 0.5                         # T must not matter
    fp_b = ts.config_fingerprint(base, run_eli=True)
    assert fp_a == fp_b
    base["mode"]["param"]["Nmat"] = 999                      # shape must matter
    assert ts.config_fingerprint(base, run_eli=True) != fp_a


def test_fingerprint_normalises_the_default_flex_pair_space():
    """Writing the default flex_pair_space = "auto" (any spelling) leaves the
    fingerprint of a sweep that omits the key unchanged, so --resume keeps
    working; "full" is a different setting and changes it."""
    base = _valid_base()
    fp = ts.config_fingerprint(base, run_eli=True)
    for key, val in (("flex_pair_space", "auto"), ("FLEX_Pair_Space", " AUTO ")):
        b = copy.deepcopy(base)
        b["mode"]["param"][key] = val
        assert ts.config_fingerprint(b, run_eli=True) == fp, (key, val)
    b = copy.deepcopy(base)
    b["mode"]["param"]["flex_pair_space"] = "full"
    assert ts.config_fingerprint(b, run_eli=True) != fp


def test_fingerprint_normalises_the_default_flex_hf_double_counting():
    """The default flex_hf_double_counting = "none" written out (any key case,
    any spelling) fingerprints like the omitted key; a real scheme differs and
    a non-string value reaches the solver's refusal instead of crashing."""
    base = _valid_base()
    fp = ts.config_fingerprint(base, run_eli=True)
    for key, val in (("flex_hf_double_counting", "none"),
                     ("FLEX_HF_Double_Counting", " None ")):
        b = copy.deepcopy(base)
        b["mode"]["param"][key] = val
        assert ts.config_fingerprint(b, run_eli=True) == fp, (key, val)
    for val in ("fll_noninteracting", 1, True):
        b = copy.deepcopy(base)
        b["mode"]["param"]["flex_hf_double_counting"] = val
        assert ts.config_fingerprint(b, run_eli=True) != fp, val


# --- review follow-ups: fingerprint completeness, final-rung validation,
#     NaN ladder, strict summary parsing (Codex Phase-1 on #64) --------------

def test_atomic_write_failed_replace_preserves_old(tmp_path, monkeypatch):
    """If os.replace fails mid-update, the previous checkpoint must survive
    intact and no staging file should be observable to a reader."""
    import glob
    p = str(tmp_path / "s.dat")
    with open(p, "w") as fw:
        fw.write("OLD")
    monkeypatch.setattr(ts.os, "replace",
                        lambda *a, **k: (_ for _ in ()).throw(OSError("boom")))
    with pytest.raises(OSError):
        ts._atomic_write_text(p, "NEW")
    assert open(p).read() == "OLD"                          # old content intact
    # (the leaked .tmp.<pid> is the caller's to clean up; the target is safe)


@pytest.mark.parametrize("key,val", [("Coulomb", "coulomb.dat"),
                                     ("Extern", "extern.dat")])
def test_config_fingerprint_tracks_all_supported_interaction_files(
        tmp_path, key, val):
    """`Coulomb` (combined) and `Extern` are accepted by the k-space reader and
    must be part of the fingerprint (filename + content)."""
    (tmp_path / val).write_text("1 0 0\n")
    base = {"mode": {"mode": "FLEX",
                     "param": {"CellShape": [2, 2, 1], "Nmat": 16, "filling": 0.5}},
            "file": {"input": {"interaction": {"path_to_input": ".", key: val}}},
            "eliashberg": {"frequency": "dynamic", "solver_mode": "eigenvalue"}}
    fp1 = ts.config_fingerprint(base, run_eli=True, base_dir=str(tmp_path))
    (tmp_path / val).write_text("2 0 0\n")                  # in-place edit
    assert ts.config_fingerprint(base, run_eli=True,
                                 base_dir=str(tmp_path)) != fp1


def test_config_fingerprint_tracks_interaction_content(tmp_path):
    """Editing an interaction file in place (same filename) must change the
    fingerprint, so resume cannot silently reuse rungs from a different system."""
    (tmp_path / "geom.dat").write_text("1 0 0\n")
    base = {"mode": {"mode": "FLEX",
                     "param": {"CellShape": [2, 2, 1], "Nmat": 16, "filling": 0.5}},
            "file": {"input": {"interaction": {"path_to_input": ".",
                                               "Geometry": "geom.dat"}}},
            "eliashberg": {"frequency": "dynamic", "solver_mode": "eigenvalue"}}
    fp1 = ts.config_fingerprint(base, run_eli=True, base_dir=str(tmp_path))
    (tmp_path / "geom.dat").write_text("2 0 0\n")            # in-place edit
    fp2 = ts.config_fingerprint(base, run_eli=True, base_dir=str(tmp_path))
    assert fp1 != fp2


def test_config_fingerprint_tracks_all_solver_params(tmp_path):
    """The fingerprint must cover the full mode.param and eliashberg blocks,
    not just a hand-picked subset."""
    base = _valid_base()
    fp = ts.config_fingerprint(base, run_eli=True, base_dir=str(tmp_path))
    b2 = copy.deepcopy(base)
    b2["eliashberg"]["pairing_type"] = "triplet"            # physics param
    assert ts.config_fingerprint(b2, run_eli=True, base_dir=str(tmp_path)) != fp
    b3 = copy.deepcopy(base)
    b3["mode"]["param"]["Mix"] = 0.9                        # any mode param
    assert ts.config_fingerprint(b3, run_eli=True, base_dir=str(tmp_path)) != fp


def test_resume_final_rung_corrupt_output_recomputed(monkeypatch, tmp_path):
    """A corrupt output on the FINAL ladder rung must be detected and that rung
    recomputed -- the final rung is no longer exempt from output validation."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    ts.run(base, base_dir=str(tmp_path))
    with open(os.path.join(_rout(tmp_path, 2, 0.006), "sigma.npz"), "w") as fw:
        fw.write("garbage not an npz")
    calls2 = _install_fake_solvers(monkeypatch, tmp_path)
    ts.run(base, base_dir=str(tmp_path), resume=True)
    assert [c["mode"]["param"]["T"] for c in calls2["flex"]] == [0.006]


@pytest.mark.parametrize("run_eli, frequency", [(True, "static"), (False, "dynamic")])
def test_version_four_resumes_unaffected_sweeps(monkeypatch, tmp_path, run_eli, frequency):
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008], run_eli=run_eli)
    base["eliashberg"]["frequency"] = frequency
    ts.run(base, base_dir=str(tmp_path))
    assert ts.load_manifest(tmp_path / "sweep")["version"] == 4
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    ts.run(base, base_dir=str(tmp_path), resume=True)
    assert calls == {"flex": [], "eli": []}


@pytest.mark.parametrize("run_eli, frequency", [(True, "static"), (False, "dynamic")])
@pytest.mark.parametrize("key", ["longitudinal_bond_pairing", "Longitudinal_Bond_Pairing"])
def test_in_process_pairing_needs_version_five(monkeypatch, tmp_path, run_eli, frequency, key):
    """The FLEX step of such a sweep solves the dynamic Eliashberg equation
    itself, so its older rungs may hold a leader of another sector (#404)."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008], run_eli=run_eli)
    base["eliashberg"]["frequency"] = frequency
    _solve_pairing_in_flex(base["mode"]["param"], key)
    base["mode"]["param"][key] = "both"
    ts.run(base, base_dir=str(tmp_path))
    path = tmp_path / "sweep" / ts.MANIFEST_NAME
    manifest = json.loads(path.read_text())
    assert manifest["version"] == 5
    manifest["version"] = 4
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="manifest version mismatch"):
        ts.run(base, base_dir=str(tmp_path), resume=True)


@pytest.mark.parametrize("value, expected", [("none", False), (" None ", False), ("singlet", True)])
def test_in_process_pairing_value(value, expected):
    base = {"mode": {"param": {"longitudinal_bond_pairing": value}}}
    assert ts.in_process_pairing(base) is expected
    assert ts.in_process_pairing({}) is False


def test_resume_flex_only_with_dynamic_block_is_noop(monkeypatch, tmp_path):
    """A FLEX-only sweep (run_eliashberg=false) that still carries a dynamic
    [eliashberg] block must not demand a gap file: it seeds only sigma, and a
    completed sweep resumes with no solver calls."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006], run_eli=False)
    base["eliashberg"] = {"frequency": "dynamic", "solver_mode": "eigenvalue"}
    ts.run(base, base_dir=str(tmp_path))
    calls2 = _install_fake_solvers(monkeypatch, tmp_path)
    rows = ts.run(base, base_dir=str(tmp_path), resume=True)
    assert calls2["flex"] == [] and calls2["eli"] == []
    assert [r["status"] for r in rows] == ["ok", "ok", "ok"]


def test_validate_resume_rejects_nan_ladder():
    """A NaN manifest temperature must fail fast, not slip through the tolerance
    comparison (NaN comparisons are always False)."""
    manifest = {"version": ts._MANIFEST_VERSION,
                "ladder": [0.01, float("nan")], "fingerprint": "x"}
    with pytest.raises(ValueError, match="ladder mismatch"):
        ts._validate_resume(manifest, [0.01, 0.008], "x")


def test_read_summary_rows_truncates_on_out_of_order(tmp_path):
    """A duplicate/out-of-order (or malformed) row truncates the parsed prefix,
    so a damaged checkpoint shortens the reusable prefix instead of being
    silently patched over."""
    p = str(tmp_path / "s.dat")
    with open(p, "w") as fw:
        fw.write(ts._SUMMARY_HEADER)
        fw.write("0 0.01 ok none 0.5 0.0 1 1 10\n")
        fw.write("2 0.006 ok none 0.5 0.0 1 1 10\n")        # expected idx 1
    assert [r["idx"] for r in ts.read_summary_rows(p)] == [0]


def test_read_summary_rows_truncates_on_malformed(tmp_path):
    p = str(tmp_path / "s.dat")
    with open(p, "w") as fw:
        fw.write(ts._SUMMARY_HEADER)
        fw.write("0 0.01 ok none 0.5 0.0 1 1 10\n")
        fw.write("1 notanumber ok none 0.5 0.0 1 1 10\n")   # malformed T
    assert [r["idx"] for r in ts.read_summary_rows(p)] == [0]


import tempfile
import unittest


class TestFingerprintCaseInsensitivity(unittest.TestCase):
    """Third surfacing of the case-sensitivity defect class (PR #128
    round 6): a lowercase interaction key EXECUTED correctly but was
    omitted from the resume fingerprint, so a resume could silently
    reuse results computed with a different interaction file. unittest
    TestCase on purpose -- the module's pytest-style functions do not
    gate in CI."""

    def _base(self, d, key, fname):
        return {
            "mode": {"mode": "FLEX", "param": {"T": 1.0,
                                              "CellShape": [2, 2, 1]}},
            "file": {"input": {"interaction": {"path_to_input": d,
                                               key: fname}}},
        }

    def test_every_interaction_key_participates_lowercase(self):
        import hwave.tsweep as ts

        from hwave import input_spec
        for key in input_spec.key_names("file.input.interaction", ("RPA", "FLEX")):
            if key == "path_to_input":
                continue
            with self.subTest(key=key):
                d = tempfile.mkdtemp()
                fn = os.path.join(d, "x.dat")
                with open(fn, "w") as f:
                    f.write("one\n")
                fp_lower = ts.config_fingerprint(
                    self._base(d, key.lower(), "x.dat"), False, d)
                fp_canon = ts.config_fingerprint(
                    self._base(d, key, "x.dat"), False, d)
                # canonical and lowercase configurations are the same run
                self.assertEqual(fp_lower, fp_canon)
                # an in-place content edit must invalidate the resume,
                # regardless of the key's case
                with open(fn, "w") as f:
                    f.write("two\n")
                fp_edited = ts.config_fingerprint(
                    self._base(d, key.lower(), "x.dat"), False, d)
                self.assertNotEqual(fp_lower, fp_edited)


class TestReaderKeyCaseParity(unittest.TestCase):
    """QLMSkInput accepted 'geometry' in validation but dispatched on the
    exact-case key, feeding the geometry file to the wannier90
    interaction parser (loud ValueError). Dispatch is normalized now."""

    def test_lowercase_geometry_and_transfer_load(self):
        import hwave.qlmsio.read_input_k as read_input_k

        d = tempfile.mkdtemp()
        with open(os.path.join(d, "geom.dat"), "w") as f:
            f.write("  1.0 0.0 0.0\n  0.0 1.0 0.0\n  0.0 0.0 1.0\n"
                    "1\n 0.0 0.0 0.0\n")
        with open(os.path.join(d, "transfer.dat"), "w") as f:
            f.write("Transfer\n1\n1\n 1\n"
                    "   1    0    0    1    1   1.000000   0.0\n")
        canon = read_input_k.QLMSkInput(
            {"path_to_input": d,
             "interaction": {"path_to_input": d, "Geometry": "geom.dat",
                             "Transfer": "transfer.dat"}}).get_param("ham")
        lower = read_input_k.QLMSkInput(
            {"path_to_input": d,
             "interaction": {"path_to_input": d, "geometry": "geom.dat",
                             "transfer": "transfer.dat"}}).get_param("ham")
        self.assertEqual(lower["Geometry"]["norb"],
                         canon["Geometry"]["norb"])
        self.assertEqual(sorted(lower["Transfer"].keys()),
                         sorted(canon["Transfer"].keys()))

    def test_mixed_case_path_to_input_resolves(self):
        import hwave.qlmsio.read_input_k as read_input_k

        d = tempfile.mkdtemp()
        with open(os.path.join(d, "geom.dat"), "w") as f:
            f.write("  1.0 0.0 0.0\n  0.0 1.0 0.0\n  0.0 0.0 1.0\n"
                    "1\n 0.0 0.0 0.0\n")
        ham = read_input_k.QLMSkInput(
            {"interaction": {"Path_To_Input": d,
                             "Geometry": "geom.dat"}}).get_param("ham")
        self.assertEqual(ham["Geometry"]["norb"], 1)

    def test_lowercase_keys_survive_sublattice_reshape(self):
        """Fifth surfacing (PR #128 round 7): the sublattice reshape
        dispatched on exact-case names, so a lowercase 'geometry' table
        fell into the interaction reshaper and crashed. Both cases must
        fold identically now."""
        import hwave.qlmsio.read_input_k as read_input_k
        import hwave.solver.rpa as rpa_mod

        d = tempfile.mkdtemp()
        with open(os.path.join(d, "geom.dat"), "w") as f:
            f.write("  1.0 0.0 0.0\n  0.0 1.0 0.0\n  0.0 0.0 1.0\n"
                    "1\n 0.0 0.0 0.0\n")
        with open(os.path.join(d, "transfer.dat"), "w") as f:
            f.write("Transfer\n1\n2\n 1 1\n"
                    "   1    0    0    1    1   1.000000   0.0\n"
                    "  -1    0    0    1    1   1.000000   0.0\n")

        def build(keys):
            info_mode = {
                'mode': 'RPA',
                'param': {'T': 1.0, 'filling': 0.5,
                          'CellShape': [4, 1, 1], 'SubShape': [2, 1, 1],
                          'Nmat': 4},
                'calc_scheme': 'general',
            }
            read_io = read_input_k.QLMSkInput({"interaction": keys})
            return rpa_mod.RPA(read_io.get_param("ham"), {}, info_mode)

        canon = build({"path_to_input": d, "Geometry": "geom.dat",
                       "Transfer": "transfer.dat"})
        lower = build({"path_to_input": d, "geometry": "geom.dat",
                       "transfer": "transfer.dat"})
        self.assertEqual(lower.ham_info.param_ham["Geometry"]["norb"],
                         canon.ham_info.param_ham["Geometry"]["norb"])


class TestRunTimePathResolutionCase(unittest.TestCase):
    """Sixth surfacing (PR #128 round 8): run() absolutized only an
    exact-case 'path_to_input', so a 'Path_To_Input' configuration was
    fingerprinted against the right file but EXECUTED against the
    unresolved relative path. Pinned by capturing the configuration
    delivered to the per-rung solver (a resolver spy was a false
    positive -- the fingerprint makes the same resolver call)."""

    def test_mixed_case_path_reaches_the_solver_absolutized(self):
        """Asserts the EXECUTION-BOUND configuration (round 9: an earlier
        version of this test spied on the resolver helper, which the
        fingerprint also calls, so it passed against the broken code):
        the dict handed to the per-rung solver must carry the mixed-case
        nested path already absolutized against base_dir."""
        from unittest import mock
        import hwave.qlms as qlms_mod
        import hwave.tsweep as ts

        d = tempfile.mkdtemp()
        cfg = {
            "mode": {"mode": "FLEX", "param": {"T": 1.0, "Nmat": 16,
                                              "CellShape": [2, 2, 1],
                                              "filling": 0.5}},
            "continuation": {"temperatures": [1.0],
                             "run_eliashberg": False,
                             "output_dir": os.path.join(d, "tsweep")},
            "file": {"input": {"interaction": dict(
                        _INTERACTION, Path_To_Input="relative_inputs")},
                     "output": {"path_to_output": "out"}},
        }
        cfg_backup = copy.deepcopy(cfg)

        captured = []

        def capture(input_dict=None, **kw):
            captured.append(copy.deepcopy(input_dict))
            raise RuntimeError("stop after capture")

        with mock.patch.object(qlms_mod, "run", side_effect=capture):
            try:
                ts.run(cfg, base_dir=d)
            except Exception:
                pass
        self.assertTrue(captured, "the per-rung solver must be reached")
        inter = captured[0]["file"]["input"]["interaction"]
        self.assertEqual(inter["path_to_input"],
                         os.path.join(os.path.abspath(d),
                                      "relative_inputs"))
        # run() must not mutate the caller's dict
        self.assertEqual(cfg, cfg_backup)


# --- sector / eigenvalue selection per rung (issue #399) --------------------

def _summary_row(re, im, match, **extra):
    row = dict(idx=0, T=0.01, status="ok", error_stage="none",
               re=re, im=im, match=match, flex_converged=1, flex_iter=5)
    row.update(extra)
    return row


def test_summary_keeps_the_sector_selection(tmp_path):
    """The issue's reproducer: two dynamic eigenvalue files with identical
    numbers whose parity match was found in different sectors must give
    different summaries, with the nine historical columns unchanged."""
    from hwave.solver.eliashberg.dynamic import write_eigenvalue_file
    p = tmp_path / "eigenvalue.dat"
    lines = {}
    for selection in ("channel", "combined_parity"):
        write_eigenvalue_file(
            p, 0.5, [0.5 + 0j], [True], None,
            selection=selection, eigenvalue_selection="LR",
            eigen_converged=True)
        lead = ts.parse_leading_eig(p)
        re, im, match = lead                    # still a (Re, Im, match) triple
        assert lead.sector_selection == selection
        assert lead.eigenvalue_selection == "LR"
        assert lead.seed_branch == 0
        out = tmp_path / (selection + ".dat")
        ts.write_summary(out, [_summary_row(
            re, im, match, sector_selection=lead.sector_selection,
            eigenvalue_selection=lead.eigenvalue_selection,
            seed_branch=lead.seed_branch)])
        lines[selection] = out.read_text().splitlines()[-1].split()
    assert lines["channel"] != lines["combined_parity"]
    # existing column positions do not move
    assert lines["channel"][:9] == lines["combined_parity"][:9]
    assert lines["channel"][9:12] == ["channel", "LR", "0"]
    assert lines["combined_parity"][9:12] == ["combined_parity", "LR", "0"]
    # column 13 (rpa_past_pole) is unknown for a row that does not set it
    assert lines["channel"][12:] == lines["combined_parity"][12:] == ["-1"]
    header = (tmp_path / "channel.dat").read_text()
    assert "sector_selection" in header and "seed_branch" in header


def test_parse_leading_eig_reads_the_seed_branch_note(tmp_path):
    from hwave.solver.eliashberg.dynamic import (
        SEED_BRANCH_NOTE, write_eigenvalue_file)
    p = tmp_path / "eigenvalue.dat"
    write_eigenvalue_file(p, 0.5, [0.5 + 0j], [True], SEED_BRANCH_NOTE,
                          selection="channel",
                          eigenvalue_selection="shift-invert",
                          eigen_converged=True)
    lead = ts.parse_leading_eig(p)
    assert (lead.sector_selection, lead.eigenvalue_selection,
            lead.seed_branch) == ("channel", "shift-invert", 1)


def test_parse_leading_eig_legacy_file_has_unknown_selection(tmp_path):
    """An eigenvalue file without the selection header lines (a static file,
    or a dynamic one written before they existed) reports 'unknown' and an
    undetermined seed-branch flag, never a known channel match."""
    p = tmp_path / "eigenvalue.dat"
    p.write_text("# Dynamic Eliashberg leading eigenvalue\n5.0e-01\n"
                 "# index Re Im |ev| match\n0 0.5 0.0 0.5 1\n")
    lead = ts.parse_leading_eig(str(p))
    assert tuple(lead) == (0.5, 0.0, 1)
    assert lead.sector_selection == "unknown"
    assert lead.eigenvalue_selection == "unknown"
    assert lead.seed_branch == -1


def test_read_summary_rows_reads_an_old_nine_column_summary(tmp_path):
    p = tmp_path / "lambda_vs_T.dat"
    p.write_text("# idx  T  status  error_stage  Re_lambda  Im_lambda  "
                 "parity_match  flex_converged  flex_iter\n"
                 "0 0.01 ok none 0.500000 0.000000 1 1 5\n"
                 "1 0.008 ok none 0.600000 0.000000 1 1 6\n")
    rows = ts.read_summary_rows(str(p))
    assert [r["idx"] for r in rows] == [0, 1]
    assert rows[1]["re"] == pytest.approx(0.6) and rows[1]["match"] == 1
    assert all(r["sector_selection"] == "unknown"
               and r["eigenvalue_selection"] == "unknown"
               and r["seed_branch"] == -1 for r in rows)
    # a rewrite keeps the nine columns and appends the unknown markers
    ts.write_summary(str(p), rows)
    assert ts.read_summary_rows(str(p)) == rows


def test_summary_roundtrip_keeps_the_selection_columns(tmp_path):
    p = str(tmp_path / "lambda_vs_T.dat")
    rows = [_summary_row(0.5, 0.0, 1, sector_selection="combined_parity",
                         eigenvalue_selection="LR_retry", seed_branch=0),
            dict(_summary_row(float("nan"), float("nan"), -1), idx=1,
                 status="error", error_stage="flex")]
    ts.write_summary(p, rows)
    back = ts.read_summary_rows(p)
    assert back[0]["sector_selection"] == "combined_parity"
    assert back[0]["eigenvalue_selection"] == "LR_retry"
    assert back[0]["seed_branch"] == 0
    # a row without an eigenvalue has no selection
    assert (back[1]["sector_selection"], back[1]["eigenvalue_selection"],
            back[1]["seed_branch"]) == ("-", "-", -1)


def test_run_records_the_sector_selection(monkeypatch, tmp_path):
    from hwave.solver.eliashberg.dynamic import write_eigenvalue_file
    _install_fake_solvers(monkeypatch, tmp_path)
    import hwave.sc as sc_mod
    fake = sc_mod.calc_eliashberg

    def dynamic_file(input_dict):
        fake(input_dict)
        out = input_dict["file"]["output"]["path_to_output"]
        write_eigenvalue_file(os.path.join(out, "eigenvalue.dat"), 0.5,
                              [0.5 + 0j], [True], None,
                              selection="combined_parity",
                              eigenvalue_selection="LR", eigen_converged=True)
    monkeypatch.setattr("hwave.sc.calc_eliashberg", dynamic_file)
    base = _cont_base(tmp_path, [0.01, 0.008])
    rows = ts.run(base, base_dir=str(tmp_path))
    assert [r["sector_selection"] for r in rows] == ["combined_parity"] * 2
    back = ts.read_summary_rows(
        os.path.join(tmp_path, "sweep", "lambda_vs_T.dat"))
    assert [r["sector_selection"] for r in back] == ["combined_parity"] * 2


def test_resume_reads_an_old_summary(monkeypatch, tmp_path):
    """A sweep whose summary was written before the selection columns
    existed resumes: its rows are reused, and the selection of each reused
    rung is filled in from that rung's eigenvalue file."""
    from hwave.solver.eliashberg.dynamic import write_eigenvalue_file
    _install_fake_solvers(monkeypatch, tmp_path, fail_at=0.008)
    import hwave.sc as sc_mod
    fake = sc_mod.calc_eliashberg

    def dynamic_file(input_dict):
        fake(input_dict)
        out = input_dict["file"]["output"]["path_to_output"]
        write_eigenvalue_file(os.path.join(out, "eigenvalue.dat"), 0.5,
                              [0.5 + 0j], [True], None,
                              selection="channel",
                              eigenvalue_selection="LR", eigen_converged=True)
    monkeypatch.setattr("hwave.sc.calc_eliashberg", dynamic_file)
    base = _cont_base(tmp_path, [0.01, 0.008])
    rows1 = ts.run(base, base_dir=str(tmp_path))
    assert [r["status"] for r in rows1] == ["ok", "error"]
    summary = os.path.join(tmp_path, "sweep", "lambda_vs_T.dat")
    # rewrite the checkpoint in the old nine-column layout
    old = ["# idx  T  status  error_stage  Re_lambda  Im_lambda  "
           "parity_match  flex_converged  flex_iter\n"]
    for line in open(summary, encoding="utf-8"):
        if not line.startswith("#"):
            old.append(" ".join(line.split()[:9]) + "\n")
    with open(summary, "w", encoding="utf-8") as fw:
        fw.write("".join(old))

    calls2 = _install_fake_solvers(monkeypatch, tmp_path)
    fake2 = sc_mod.calc_eliashberg

    def dynamic_file2(input_dict):
        fake2(input_dict)
        out = input_dict["file"]["output"]["path_to_output"]
        write_eigenvalue_file(os.path.join(out, "eigenvalue.dat"), 0.6,
                              [0.6 + 0j], [True], None,
                              selection="combined_parity",
                              eigenvalue_selection="LR", eigen_converged=True)
    monkeypatch.setattr("hwave.sc.calc_eliashberg", dynamic_file2)
    rows2 = ts.run(base, base_dir=str(tmp_path), resume=True)
    assert calls2["flex"][0]["mode"]["param"]["T"] == 0.008   # rung 0 reused
    assert [r["status"] for r in rows2] == ["ok", "ok"]
    back = ts.read_summary_rows(summary)
    assert [r["sector_selection"] for r in back] == ["channel",
                                                     "combined_parity"]
    assert back[0]["re"] == pytest.approx(0.5)


# --- review round of issue #399 ---------------------------------------------

def _lead_with_selection():
    return ts.LeadingEig(0.5, 0.01, 1, "combined_parity", "LR_retry", 1)


@pytest.mark.parametrize("protocol", range(0, __import__("pickle").HIGHEST_PROTOCOL + 1))
def test_leading_eig_pickles(protocol):
    import pickle
    lead = _lead_with_selection()
    back = pickle.loads(pickle.dumps(lead, protocol=protocol))
    assert type(back) is ts.LeadingEig
    assert back == (0.5, 0.01, 1) and back[0] == 0.5 and back[2] == 1
    assert (back.sector_selection, back.eigenvalue_selection,
            back.seed_branch) == ("combined_parity", "LR_retry", 1)


@pytest.mark.parametrize("copier", [copy.copy, copy.deepcopy])
def test_leading_eig_copies(copier):
    lead = _lead_with_selection()
    back = copier(lead)
    assert back == (0.5, 0.01, 1) and tuple(back) == tuple(lead)
    assert back[1] == 0.01
    assert (back.sector_selection, back.eigenvalue_selection,
            back.seed_branch) == ("combined_parity", "LR_retry", 1)


_OLD_HEADER = ("# idx  T  status  error_stage  Re_lambda  Im_lambda  "
               "parity_match  flex_converged  flex_iter\n")


def test_read_summary_rows_tolerates_trailing_columns(tmp_path):
    """Rows carrying extra downstream columns are still read: 9-11 columns as
    the historical nine, 12 or more as the current schema (first 12)."""
    p = tmp_path / "lambda_vs_T.dat"
    p.write_text(_OLD_HEADER
                 + "0 0.01 ok none 0.500000 0.000000 1 1 5 extra\n"
                 + "1 0.008 ok none 0.600000 0.000000 1 1 6 extra more\n"
                 + "2 0.006 ok none 0.700000 0.000000 1 1 7 channel LR 0 "
                   "extra\n")
    rows = ts.read_summary_rows(str(p))
    assert [r["idx"] for r in rows] == [0, 1, 2]
    assert rows[0]["sector_selection"] == "unknown"
    assert rows[1]["seed_branch"] == -1 and rows[1]["flex_iter"] == 6
    assert (rows[2]["sector_selection"], rows[2]["eigenvalue_selection"],
            rows[2]["seed_branch"]) == ("channel", "LR", 0)


def test_read_summary_rows_truncates_on_malformed_selection(tmp_path):
    p = tmp_path / "lambda_vs_T.dat"
    p.write_text(_OLD_HEADER
                 + "0 0.01 ok none 0.500000 0.000000 1 1 5 channel LR 0\n"
                 + "1 0.008 ok none 0.600000 0.000000 1 1 6 channel LR x\n"
                 + "2 0.006 ok none 0.700000 0.000000 1 1 7 channel LR 0\n")
    assert [r["idx"] for r in ts.read_summary_rows(str(p))] == [0]


def test_summary_roundtrip_of_sector_none(tmp_path):
    from hwave.solver.eliashberg.dynamic import write_eigenvalue_file
    p = tmp_path / "eigenvalue.dat"
    write_eigenvalue_file(p, 0.5, [0.5 + 0j], [False], None,
                          selection="none", eigenvalue_selection="LR",
                          eigen_converged=True)
    lead = ts.parse_leading_eig(p)
    assert tuple(lead) == (0.5, 0.0, 0) and lead.sector_selection == "none"
    out = str(tmp_path / "lambda_vs_T.dat")
    ts.write_summary(out, [_summary_row(
        *lead, sector_selection=lead.sector_selection,
        eigenvalue_selection=lead.eigenvalue_selection,
        seed_branch=lead.seed_branch)])
    back = ts.read_summary_rows(out)[0]
    assert (back["match"], back["sector_selection"],
            back["eigenvalue_selection"], back["seed_branch"]) == (
                0, "none", "LR", 0)


def test_run_static_rung_records_unknown_selection(monkeypatch, tmp_path):
    """The static writer records no sector or criterion: a static rung's
    selection columns are 'unknown' (and seed_branch -1)."""
    _install_fake_solvers(monkeypatch, tmp_path)
    import hwave.sc as sc_mod
    fake = sc_mod.calc_eliashberg

    def static_file(input_dict):
        fake(input_dict)
        out = input_dict["file"]["output"]["path_to_output"]
        with open(os.path.join(out, "eigenvalue.dat"), "w") as fw:
            fw.write("# eigen_converged = true\n"
                     "# leading_eigenvalue = 4.0e-01 0.0e+00\n"
                     "# Eigenvalue analysis\n"
                     "# index  Re(eigenvalue)  Im(eigenvalue)  |eigenvalue|  "
                     "match(1=channel-parity)\n"
                     "   0 4.0e-01 0.0e+00 4.0e-01 1\n")
    monkeypatch.setattr("hwave.sc.calc_eliashberg", static_file)
    rows = ts.run(_cont_base(tmp_path, [0.01]), base_dir=str(tmp_path))
    assert rows[0]["re"] == pytest.approx(0.4) and rows[0]["match"] == 1
    assert (rows[0]["sector_selection"], rows[0]["eigenvalue_selection"],
            rows[0]["seed_branch"]) == ("unknown", "unknown", -1)


def test_resume_flex_only_old_summary_has_no_eigenvalue(monkeypatch,
                                                        tmp_path):
    """A FLEX-only sweep with an old nine-column summary resumes with no
    solver rerun, and its reused rows read '- - -1' (no eigenvalue), not
    'unknown'."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008], run_eli=False)
    base["continuation"]["seed_gap"] = False
    ts.run(base, base_dir=str(tmp_path))
    summary = os.path.join(tmp_path, "sweep", "lambda_vs_T.dat")
    old = [_OLD_HEADER]
    for line in open(summary, encoding="utf-8"):
        if not line.startswith("#"):
            old.append(" ".join(line.split()[:9]) + "\n")
    with open(summary, "w", encoding="utf-8") as fw:
        fw.write("".join(old))
    calls2 = _install_fake_solvers(monkeypatch, tmp_path)
    rows = ts.run(base, base_dir=str(tmp_path), resume=True)
    assert calls2["flex"] == [] and calls2["eli"] == []
    for r in rows + ts.read_summary_rows(summary):
        assert (r["sector_selection"], r["eigenvalue_selection"],
                r["seed_branch"]) == ("-", "-", -1)


# --- static RPA pole column (issue #397 follow-up) ---------------------------

_PAST_POLE_STATIC = (
    "# eigen_converged = true\n"
    "# leading_eigenvalue = 4.0e-01 0.0e+00\n"
    "# rpa_past_pole = true\n"
    "# rpa_pole_indicator_spin = 1.2\n"
    "# rpa_pole_q_spin = (0, 0, 0)\n"
    "# Eigenvalue analysis\n"
    "# index  Re(eigenvalue)  Im(eigenvalue)  |eigenvalue|  "
    "match(1=channel-parity)\n"
    "   0 4.0e-01 0.0e+00 4.0e-01 1\n")

_HEADER_406 = (
    "# idx  T  status  error_stage  Re_lambda  Im_lambda  "
    "parity_match  flex_converged  flex_iter  "
    "sector_selection  eigenvalue_selection  seed_branch\n")


def _pole_warnings(caplog):
    return [r for r in caplog.records
            if r.levelno == logging.WARNING and r.name == "qlms.tsweep"
            and "static RPA pole" in r.getMessage()]


def test_parse_leading_eig_reads_the_static_pole_header(tmp_path):
    p = tmp_path / "eigenvalue.dat"
    p.write_text(_PAST_POLE_STATIC)
    lead = ts.parse_leading_eig(str(p))
    assert tuple(lead) == (0.4, 0.0, 1)
    assert lead.rpa_past_pole == 1


def test_parse_leading_eig_reads_the_dynamic_pole_header(tmp_path):
    from hwave.solver.eliashberg.dynamic import write_eigenvalue_file
    p = tmp_path / "eigenvalue.dat"
    write_eigenvalue_file(p, 0.5, [0.5 + 0j], [True], None,
                          header_lines=["rpa_past_pole=true",
                                        "rpa_pole_indicator_spin=1.2",
                                        "rpa_pole_q_spin=(0, 0, 0)"],
                          selection="channel", eigenvalue_selection="LR",
                          eigen_converged=True)
    lead = ts.parse_leading_eig(p)
    assert lead.rpa_past_pole == 1
    assert (lead.sector_selection, lead.eigenvalue_selection,
            lead.seed_branch) == ("channel", "LR", 0)


def test_parse_leading_eig_without_pole_header_is_undetermined(tmp_path):
    """The pole keys are written only past the pole, so a file without them
    may be below it or predate the check: -1, never 0."""
    from hwave.solver.eliashberg.dynamic import write_eigenvalue_file
    p = tmp_path / "eigenvalue.dat"
    write_eigenvalue_file(p, 0.5, [0.5 + 0j], [True], None,
                          selection="channel", eigenvalue_selection="LR",
                          eigen_converged=True)
    assert ts.parse_leading_eig(p).rpa_past_pole == -1
    q = tmp_path / "other.dat"
    # a pole_* key that is not the flag does not count
    q.write_text("# rpa_past_pole_note = something\n"
                 "# index Re Im |ev| match\n0 0.5 0.0 0.5 1\n")
    assert ts.parse_leading_eig(str(q)).rpa_past_pole == -1


def test_leading_eig_keeps_the_pole_flag_through_pickle_and_copy():
    import pickle
    lead = ts.LeadingEig(0.5, 0.01, 1, "channel", "LR", 0, 1)
    assert tuple(lead) == (0.5, 0.01, 1)
    re, im, match = lead
    for back in [pickle.loads(pickle.dumps(lead, protocol=p))
                 for p in range(pickle.HIGHEST_PROTOCOL + 1)] + [
                     copy.copy(lead), copy.deepcopy(lead)]:
        assert type(back) is ts.LeadingEig and back == (0.5, 0.01, 1)
        assert (back.sector_selection, back.eigenvalue_selection,
                back.seed_branch, back.rpa_past_pole) == ("channel", "LR", 0, 1)
    # the six-argument form of issue #399 still constructs (flag unknown)
    assert ts.LeadingEig(0.5, 0.0, 1, "channel", "LR", 0).rpa_past_pole == -1


def test_write_summary_appends_the_pole_column(tmp_path):
    p = str(tmp_path / "lambda_vs_T.dat")
    rows = [_summary_row(0.5, 0.0, 1, sector_selection="channel",
                         eigenvalue_selection="LR", seed_branch=0,
                         rpa_past_pole=1),
            dict(_summary_row(0.6, 0.0, 1), idx=1, rpa_past_pole=0),
            dict(_summary_row(0.7, 0.0, 1), idx=2)]
    ts.write_summary(p, rows)
    text = open(p).read()
    data = [ln.split() for ln in text.splitlines() if not ln.startswith("#")]
    assert [len(c) for c in data] == [13, 13, 13]
    assert data[0][9:] == ["channel", "LR", "0", "1"]
    assert [c[12] for c in data] == ["1", "0", "-1"]   # missing -> unknown
    names = [ln for ln in text.splitlines() if ln.startswith("# idx")][0].split()
    assert names[-1] == "rpa_past_pole" and names.index("rpa_past_pole") == 13
    assert "rpa_past_pole: 1 =" in text
    back = ts.read_summary_rows(p)
    assert [r["rpa_past_pole"] for r in back] == [1, 0, -1]


def test_read_summary_rows_pole_flag_by_schema(tmp_path):
    """9-11 columns: the historical nine; 12 under the issue-#399 header: that
    schema with the flag unknown, a 13th column there being a downstream
    field; 13+ under the current header: the flag from column 13."""
    old9 = tmp_path / "old9.dat"
    old9.write_text(_OLD_HEADER + "0 0.01 ok none 0.5 0.0 1 1 5\n")
    assert ts.read_summary_rows(str(old9))[0]["rpa_past_pole"] == -1
    s12 = tmp_path / "s12.dat"
    s12.write_text(_HEADER_406
                   + "0 0.01 ok none 0.5 0.0 1 1 5 channel LR 0\n"
                   + "1 0.008 ok none 0.6 0.0 1 1 6 channel LR 0 1\n"
                   + "2 0.006 ok none 0.7 0.0 1 1 7 channel LR 0 extra\n")
    rows = ts.read_summary_rows(str(s12))
    assert [r["idx"] for r in rows] == [0, 1, 2]
    assert [r["rpa_past_pole"] for r in rows] == [-1, -1, -1]
    cur = tmp_path / "cur.dat"
    ts.write_summary(str(cur), [])
    head = cur.read_text()
    cur.write_text(head
                   + "0 0.01 ok none 0.5 0.0 1 1 5 channel LR 0 1\n"
                   + "1 0.008 ok none 0.6 0.0 1 1 6 channel LR 0 0 extra more\n"
                   + "2 0.006 ok none 0.7 0.0 1 1 7 channel LR 0\n"
                   + "3 0.004 ok none 0.8 0.0 1 1 8 channel LR 0 -1\n")
    rows = ts.read_summary_rows(str(cur))
    assert [r["rpa_past_pole"] for r in rows] == [1, 0, -1, -1]
    assert rows[1]["flex_iter"] == 6 and rows[1]["seed_branch"] == 0


@pytest.mark.parametrize("bad", ["x", "2", "true"])
def test_read_summary_rows_truncates_on_malformed_pole_flag(tmp_path, bad):
    p = tmp_path / "lambda_vs_T.dat"
    ts.write_summary(str(p), [])
    p.write_text(p.read_text()
                 + "0 0.01 ok none 0.5 0.0 1 1 5 channel LR 0 0\n"
                 + "1 0.008 ok none 0.6 0.0 1 1 6 channel LR 0 %s\n" % bad
                 + "2 0.006 ok none 0.7 0.0 1 1 7 channel LR 0 0\n")
    assert [r["idx"] for r in ts.read_summary_rows(str(p))] == [0]


def _flex_flagging(monkeypatch, flagged_T, archive=True,
                   member="rpa_past_pole"):
    """Wrap the installed fake qlms.run: at the temperatures in
    ``flagged_T`` it returns ``rpa_past_pole`` and (``archive``) writes a
    chiq_s.npz carrying the pole member, as FLEX does."""
    import hwave.qlms as qlms_mod
    inner = qlms_mod.run

    def flex(*, input_dict):
        res = dict(inner(input_dict=input_dict))
        T = input_dict["mode"]["param"]["T"]
        if any(abs(T - t) < 1e-12 for t in flagged_T):
            res["rpa_past_pole"] = True
            if archive:
                out = input_dict["file"]["output"]["path_to_output"]
                np.savez(os.path.join(out, "chiq_s.npz"), chiq_s=np.ones(1),
                         **{member: np.bool_(True)})
        return res
    monkeypatch.setattr("hwave.qlms.run", flex)


def test_run_records_the_pole_flag_of_the_flex_run(monkeypatch, tmp_path,
                                                   caplog):
    _install_fake_solvers(monkeypatch, tmp_path)
    _flex_flagging(monkeypatch, [0.008])
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    with caplog.at_level(logging.WARNING, logger="qlms.tsweep"):
        rows = ts.run(base, base_dir=str(tmp_path))
    assert [r["rpa_past_pole"] for r in rows] == [0, 1, 0]
    back = ts.read_summary_rows(os.path.join(tmp_path, "sweep",
                                             "lambda_vs_T.dat"))
    assert [r["rpa_past_pole"] for r in back] == [0, 1, 0]
    warns = _pole_warnings(caplog)
    assert len(warns) == 1
    assert "T=0.008" in warns[0].getMessage()
    assert "rung 1" in warns[0].getMessage()


def test_run_records_the_pole_flag_of_the_eigenvalue_file(monkeypatch,
                                                          tmp_path, caplog):
    """hwave_sc can flag a rung FLEX did not (its own recomputation)."""
    _install_fake_solvers(monkeypatch, tmp_path)
    import hwave.sc as sc_mod
    fake = sc_mod.calc_eliashberg

    def static_file(input_dict):
        fake(input_dict)
        out = input_dict["file"]["output"]["path_to_output"]
        if abs(input_dict["mode"]["param"]["T"] - 0.01) < 1e-12:
            with open(os.path.join(out, "eigenvalue.dat"), "w") as fw:
                fw.write(_PAST_POLE_STATIC)
    monkeypatch.setattr("hwave.sc.calc_eliashberg", static_file)
    with caplog.at_level(logging.WARNING, logger="qlms.tsweep"):
        rows = ts.run(_cont_base(tmp_path, [0.01, 0.008]),
                      base_dir=str(tmp_path))
    assert [r["rpa_past_pole"] for r in rows] == [1, 0]
    warns = _pole_warnings(caplog)
    assert len(warns) == 1 and "T=0.01" in warns[0].getMessage()


def test_run_flex_only_records_the_pole_flag(monkeypatch, tmp_path, caplog):
    _install_fake_solvers(monkeypatch, tmp_path)
    _flex_flagging(monkeypatch, [0.01])
    base = _cont_base(tmp_path, [0.01, 0.008], run_eli=False)
    base["continuation"]["seed_gap"] = False
    with caplog.at_level(logging.WARNING, logger="qlms.tsweep"):
        rows = ts.run(base, base_dir=str(tmp_path))
    assert [r["rpa_past_pole"] for r in rows] == [1, 0]
    assert len(_pole_warnings(caplog)) == 1


def test_run_pole_flag_unknown_without_a_flex_result(monkeypatch, tmp_path):
    """A dry run, and a rung whose FLEX run failed, have no flag (-1)."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    rows = ts.run(base, base_dir=str(tmp_path), dry_run=True)
    assert [r["rpa_past_pole"] for r in rows] == [-1, -1]

    def boom(*, input_dict):
        raise RuntimeError("flex failed")
    monkeypatch.setattr("hwave.qlms.run", boom)
    rows = ts.run(base, base_dir=str(tmp_path))
    assert rows[0]["status"] == "error" and rows[0]["rpa_past_pole"] == -1


def test_run_keeps_the_flex_flag_when_eliashberg_fails(monkeypatch, tmp_path):
    _install_fake_solvers(monkeypatch, tmp_path, fail_at=0.01)
    _flex_flagging(monkeypatch, [0.01])
    rows = ts.run(_cont_base(tmp_path, [0.01]), base_dir=str(tmp_path))
    assert rows[0]["status"] == "error" and rows[0]["rpa_past_pole"] == 1


def _rewrite_summary(summary, ncol, header):
    lines = [header]
    for line in open(summary, encoding="utf-8"):
        if not line.startswith("#"):
            lines.append(" ".join(line.split()[:ncol]) + "\n")
    with open(summary, "w", encoding="utf-8") as fw:
        fw.write("".join(lines))


@pytest.mark.parametrize("ncol,header", [(9, _OLD_HEADER), (12, _HEADER_406)])
def test_resume_back_fills_the_pole_flag(monkeypatch, tmp_path, caplog,
                                         ncol, header):
    """A summary written before the column: a reused rung whose files carry
    the pole keys reads 1, one without them -1 (below the pole, or written
    before the check: absence proves nothing); a rung computed in this
    process reads 0 or 1."""
    _install_fake_solvers(monkeypatch, tmp_path, fail_at=0.006)
    _flex_flagging(monkeypatch, [0.008], archive=False)
    import hwave.sc as sc_mod
    fake = sc_mod.calc_eliashberg

    def eli(input_dict):
        fake(input_dict)
        if abs(input_dict["mode"]["param"]["T"] - 0.008) < 1e-12:
            out = input_dict["file"]["output"]["path_to_output"]
            with open(os.path.join(out, "eigenvalue.dat"), "w") as fw:
                fw.write(_PAST_POLE_STATIC)
    monkeypatch.setattr("hwave.sc.calc_eliashberg", eli)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    rows1 = ts.run(base, base_dir=str(tmp_path))
    assert [r["status"] for r in rows1] == ["ok", "ok", "error"]
    summary = os.path.join(tmp_path, "sweep", "lambda_vs_T.dat")
    _rewrite_summary(summary, ncol, header)

    calls2 = _install_fake_solvers(monkeypatch, tmp_path)
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="qlms.tsweep"):
        rows2 = ts.run(base, base_dir=str(tmp_path), resume=True)
    assert [c["mode"]["param"]["T"] for c in calls2["flex"]] == [0.006]
    assert [r["rpa_past_pole"] for r in rows2] == [-1, 1, 0]
    back = ts.read_summary_rows(summary)
    assert [r["rpa_past_pole"] for r in back] == [-1, 1, 0]
    warns = _pole_warnings(caplog)
    assert len(warns) == 1 and "T=0.008" in warns[0].getMessage()


def test_resume_keeps_the_recorded_pole_flag(monkeypatch, tmp_path):
    """A summary with the column: the recorded 0 and 1 are reused as they are
    (0 was established by the run that wrote it)."""
    _install_fake_solvers(monkeypatch, tmp_path)
    _flex_flagging(monkeypatch, [0.008])
    base = _cont_base(tmp_path, [0.01, 0.008])
    ts.run(base, base_dir=str(tmp_path))
    calls2 = _install_fake_solvers(monkeypatch, tmp_path)
    rows = ts.run(base, base_dir=str(tmp_path), resume=True)
    assert calls2["flex"] == [] and calls2["eli"] == []
    assert [r["rpa_past_pole"] for r in rows] == [0, 1]


@pytest.mark.parametrize("member", ["rpa_past_pole",
                                    "longitudinal_bond_rpa_past_pole"])
def test_resume_flex_only_reads_the_archive_pole_flag(monkeypatch, tmp_path,
                                                      member):
    """A FLEX-only sweep has no eigenvalue file: a reused rung takes the flag
    from the FLEX archives (the on-site chiq members or the bond-prefixed
    ones)."""
    _install_fake_solvers(monkeypatch, tmp_path)
    _flex_flagging(monkeypatch, [0.008], member=member)
    base = _cont_base(tmp_path, [0.01, 0.008], run_eli=False)
    base["continuation"]["seed_gap"] = False
    ts.run(base, base_dir=str(tmp_path))
    summary = os.path.join(tmp_path, "sweep", "lambda_vs_T.dat")
    _rewrite_summary(summary, 12, _HEADER_406)
    calls2 = _install_fake_solvers(monkeypatch, tmp_path)
    rows = ts.run(base, base_dir=str(tmp_path), resume=True)
    assert calls2["flex"] == []
    assert [r["rpa_past_pole"] for r in rows] == [-1, 1]
    for r in rows:
        assert (r["sector_selection"], r["eigenvalue_selection"],
                r["seed_branch"]) == ("-", "-", -1)


@pytest.mark.parametrize("value,want", [(True, 1), (False, 0), (None, -1)])
def test_run_maps_the_flex_pole_result(monkeypatch, tmp_path, value, want):
    """True -> 1, False (checked, below the pole) -> 0, no key (the check
    could not run) -> -1, for a fresh rung."""
    _install_fake_solvers(monkeypatch, tmp_path)
    import hwave.qlms as qlms_mod
    inner = qlms_mod.run

    def flex(*, input_dict):
        res = dict(inner(input_dict=input_dict))
        res.pop("rpa_past_pole", None)
        if value is not None:
            res["rpa_past_pole"] = value
        return res
    monkeypatch.setattr("hwave.qlms.run", flex)
    for run_eli in (True, False):
        base = _cont_base(tmp_path, [0.01], run_eli=run_eli)
        base["continuation"]["seed_gap"] = run_eli
        base["continuation"]["output_dir"] = "sweep_%s" % run_eli
        rows = ts.run(base, base_dir=str(tmp_path))
        assert rows[0]["rpa_past_pole"] == want


def test_run_unchecked_flex_still_takes_the_eigenvalue_flag(monkeypatch,
                                                           tmp_path):
    """No key from FLEX (-1) is raised to 1 by a flagged eigenvalue file."""
    _install_fake_solvers(monkeypatch, tmp_path)
    import hwave.qlms as qlms_mod
    import hwave.sc as sc_mod
    inner, fake = qlms_mod.run, sc_mod.calc_eliashberg

    def flex(*, input_dict):
        res = dict(inner(input_dict=input_dict))
        res.pop("rpa_past_pole", None)
        return res

    def eli(input_dict):
        fake(input_dict)
        out = input_dict["file"]["output"]["path_to_output"]
        with open(os.path.join(out, "eigenvalue.dat"), "w") as fw:
            fw.write(_PAST_POLE_STATIC)
    monkeypatch.setattr("hwave.qlms.run", flex)
    monkeypatch.setattr("hwave.sc.calc_eliashberg", eli)
    rows = ts.run(_cont_base(tmp_path, [0.01]), base_dir=str(tmp_path))
    assert rows[0]["rpa_past_pole"] == 1


# --- a summary without a column-name line (review round 1) ------------------

def test_read_summary_rows_headerless_numeric_13th_is_not_the_flag(tmp_path):
    """Without a '# idx' line naming rpa_past_pole, a 13th field is a
    downstream column: a numeric one must not become the flag."""
    p = tmp_path / "lambda_vs_T.dat"
    p.write_text("0 0.01 ok none 0.5 0.0 1 1 5 channel LR 0 1\n"
                 "1 0.008 ok none 0.6 0.0 1 1 6 channel LR 0 0 7.5\n")
    rows = ts.read_summary_rows(str(p))
    assert [r["idx"] for r in rows] == [0, 1]
    assert [r["rpa_past_pole"] for r in rows] == [-1, -1]
    assert rows[1]["seed_branch"] == 0


def test_read_summary_rows_headerless_text_13th_keeps_every_row(tmp_path):
    p = tmp_path / "lambda_vs_T.dat"
    p.write_text("# a downstream note\n"
                 "0 0.01 ok none 0.5 0.0 1 1 5 channel LR 0 note\n"
                 "1 0.008 ok none 0.6 0.0 1 1 6 channel LR 0 x y\n"
                 "2 0.006 ok none 0.7 0.0 1 1 7\n")
    rows = ts.read_summary_rows(str(p))
    assert [r["idx"] for r in rows] == [0, 1, 2]
    assert all(r["rpa_past_pole"] == -1 for r in rows)


def test_resume_from_a_headerless_legacy_summary(monkeypatch, tmp_path):
    """A headerless 12-column summary with a downstream numeric 13th field
    resumes: its valid prefix is reused, and back-fill sets 1 only where the
    rung's files confirm the flag (the downstream 1 / 0 are not read)."""
    _install_fake_solvers(monkeypatch, tmp_path, fail_at=0.006)
    import hwave.sc as sc_mod
    fake = sc_mod.calc_eliashberg

    def eli(input_dict):
        fake(input_dict)
        if abs(input_dict["mode"]["param"]["T"] - 0.008) < 1e-12:
            out = input_dict["file"]["output"]["path_to_output"]
            with open(os.path.join(out, "eigenvalue.dat"), "w") as fw:
                fw.write(_PAST_POLE_STATIC)
    monkeypatch.setattr("hwave.sc.calc_eliashberg", eli)
    base = _cont_base(tmp_path, [0.01, 0.008, 0.006])
    ts.run(base, base_dir=str(tmp_path))
    summary = os.path.join(tmp_path, "sweep", "lambda_vs_T.dat")
    lines = []
    downstream = iter(["1", "0", "1"])        # a numeric downstream column
    for line in open(summary, encoding="utf-8"):
        if not line.startswith("#"):
            lines.append(" ".join(line.split()[:12] + [next(downstream)])
                         + "\n")
    with open(summary, "w", encoding="utf-8") as fw:
        fw.write("".join(lines))
    rows = ts.read_summary_rows(summary)
    assert [r["idx"] for r in rows] == [0, 1, 2]
    assert [r["rpa_past_pole"] for r in rows] == [-1, -1, -1]

    calls2 = _install_fake_solvers(monkeypatch, tmp_path)
    rows2 = ts.run(base, base_dir=str(tmp_path), resume=True)
    assert [c["mode"]["param"]["T"] for c in calls2["flex"]] == [0.006]
    assert [r["rpa_past_pole"] for r in rows2] == [-1, 1, 0]


# --- one schema per summary file (review round 2) ----------------------------

_ROW0 = "0 0.01 ok none 0.5 0.0 1 1 5 channel LR 0 1\n"
_ROW1 = "1 0.008 ok none 0.6 0.0 1 1 6 channel LR 0 0\n"


def _current_names_line():
    return [ln for ln in ts._SUMMARY_HEADER.splitlines()
            if ln.lstrip("#").split()[:1] == ["idx"]][0] + "\n"


def test_summary_header_names_the_flag_as_column_13():
    names = _current_names_line().lstrip("#").split()
    assert names.index("rpa_past_pole") == 12 and len(names) == 13


def test_read_summary_rows_schema_is_decided_once_per_file(tmp_path):
    """A column-name line after the first data row does not switch the
    schema mid-file: the whole file is read with one schema."""
    p = tmp_path / "lambda_vs_T.dat"
    p.write_text(_ROW0 + _current_names_line() + _ROW1)
    rows = ts.read_summary_rows(str(p))
    assert [r["idx"] for r in rows] == [0, 1]
    # the file names the flag as column 13: both rows read it
    assert [r["rpa_past_pole"] for r in rows] == [1, 0]


def test_read_summary_rows_identical_names_lines(tmp_path):
    p = tmp_path / "lambda_vs_T.dat"
    p.write_text(_current_names_line() + _ROW0 + _current_names_line() + _ROW1)
    assert [r["rpa_past_pole"] for r in ts.read_summary_rows(str(p))] == [1, 0]


def test_read_summary_rows_conflicting_names_lines(tmp_path):
    """Conflicting column-name lines: the flag is not trusted (-1), so a
    resume back-fills it from the rung's files."""
    p = tmp_path / "lambda_vs_T.dat"
    p.write_text(_current_names_line() + _ROW0 + _HEADER_406 + _ROW1)
    rows = ts.read_summary_rows(str(p))
    assert [r["idx"] for r in rows] == [0, 1]
    assert [r["rpa_past_pole"] for r in rows] == [-1, -1]
    q = tmp_path / "b.dat"
    q.write_text(_HEADER_406 + _ROW0 + _current_names_line() + _ROW1)
    assert [r["rpa_past_pole"] for r in ts.read_summary_rows(str(q))] == [-1, -1]


def test_read_summary_rows_flag_named_in_another_column(tmp_path):
    """A header naming rpa_past_pole as column 14: column 13 is a downstream
    field, ignored."""
    p = tmp_path / "lambda_vs_T.dat"
    p.write_text(_HEADER_406.rstrip("\n") + "  downstream  rpa_past_pole\n"
                 + "0 0.01 ok none 0.5 0.0 1 1 5 channel LR 0 1 1\n"
                 + "1 0.008 ok none 0.6 0.0 1 1 6 channel LR 0 0 x\n")
    rows = ts.read_summary_rows(str(p))
    assert [r["idx"] for r in rows] == [0, 1]
    assert [r["rpa_past_pole"] for r in rows] == [-1, -1]


def test_preflight_shape_keys_case_insensitive():
    # the sweep's pre-flight accepts a key in any case and refuses two
    # spellings of one key
    base = _valid_base()
    base["mode"]["param"]["cellshape"] = base["mode"]["param"].pop("CellShape")
    ts.preflight(base, {"run_eliashberg": True})
    assert "cellshape" in base["mode"]["param"]      # the caller's dict is kept
    base["mode"]["param"]["CELLSHAPE"] = [2, 2, 1]
    with pytest.raises(ValueError, match="more than once"):
        ts.preflight(base, {"run_eliashberg": True})
    base = _valid_base()
    base["mode"]["param"]["nmat"] = base["mode"]["param"].pop("Nmat")
    ts.preflight(base, {"run_eliashberg": True})
    base["mode"]["param"]["Nmat"] = base["mode"]["param"]["nmat"]
    with pytest.raises(ValueError, match="more than once"):
        ts.preflight(base, {"run_eliashberg": True})


def test_resume_with_only_shape_key_case_changed(monkeypatch, tmp_path):
    """CellShape / SubShape are case-insensitive keys, so a resume whose
    input differs from the original only in their spelling is the same
    sweep (#306): same fingerprint, no rerun."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    base["mode"]["param"]["SubShape"] = [1, 1, 1]
    ts.run(base, base_dir=str(tmp_path))
    mixed = copy.deepcopy(base)
    param = mixed["mode"]["param"]
    param["cellshape"] = param.pop("CellShape")
    param["SUBSHAPE"] = param.pop("SubShape")
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    rows = ts.run(mixed, base_dir=str(tmp_path), resume=True)
    assert calls["flex"] == [] and calls["eli"] == []
    assert [r["status"] for r in rows] == ["ok", "ok"]
    # the caller's dict keeps its spelling
    assert "cellshape" in mixed["mode"]["param"]


def test_eliashberg_keys_case_insensitive(monkeypatch, tmp_path):
    """The [eliashberg] keys are read in any case (#345): the pre-flight sees
    them, a respelled input resumes the same sweep, and a key written twice
    is refused before any output."""
    _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    ts.run(base, base_dir=str(tmp_path))
    mixed = copy.deepcopy(base)
    mixed["eliashberg"] = {k.title(): v for k, v in base["eliashberg"].items()}
    spelled = set(mixed["eliashberg"])
    assert spelled != set(base["eliashberg"])
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    rows = ts.run(mixed, base_dir=str(tmp_path), resume=True)
    assert calls["flex"] == [] and calls["eli"] == []
    assert [r["status"] for r in rows] == ["ok", "ok"]
    assert set(mixed["eliashberg"]) == spelled       # the caller's dict is kept
    mixed["eliashberg"].update(base["eliashberg"])
    mixed["continuation"]["output_dir"] = "other"
    with pytest.raises(ValueError, match="more than once"):
        ts.run(mixed, base_dir=str(tmp_path))
    assert not (tmp_path / "other").exists()


def test_duplicate_shape_spelling_refused_before_output(monkeypatch, tmp_path):
    calls = _install_fake_solvers(monkeypatch, tmp_path)
    base = _cont_base(tmp_path, [0.01, 0.008])
    base["mode"]["param"]["cellshape"] = [2, 2, 1]
    with pytest.raises(ValueError, match="more than once"):
        ts.run(base, base_dir=str(tmp_path))
    assert not (tmp_path / "sweep").exists()
    assert calls["flex"] == [] and calls["eli"] == []


def test_config_fingerprint_shape_key_case(tmp_path):
    base = _valid_base()
    base["mode"]["param"]["SubShape"] = [1, 1, 1]
    mixed = copy.deepcopy(base)
    param = mixed["mode"]["param"]
    param["cellshape"] = param.pop("CellShape")
    param["SUBSHAPE"] = param.pop("SubShape")
    assert (ts.config_fingerprint(mixed, False, base_dir=str(tmp_path))
            == ts.config_fingerprint(base, False, base_dir=str(tmp_path)))
    base["mode"]["param"]["cellshape"] = [2, 2, 1]
    with pytest.raises(ValueError, match="more than once"):
        ts.config_fingerprint(base, False, base_dir=str(tmp_path))


def test_resume_with_hf_double_counting(tmp_path):
    """A Hartree-Fock FLEX ladder with the double-counting correction,
    interrupted after its first rung: the resumed rung starts from the first
    rung's static part, which has the same T = 0 reference, unchanged."""
    from unittest import mock
    import hwave.qlms
    from hwave.solver import flex_mixing
    from tests import test_flex_hf_ir as ir
    d = str(tmp_path)
    base = ir.TestIrHfTsweep()._base(d, {
        "matsubara_basis": "uniform", "flex_hf_double_counting": "fll_noninteracting"})
    base["mode"]["param"].pop("Matsubara_Basis")
    base["mode"]["param"]["longitudinal_bond_channels"] = False
    real, calls = hwave.qlms.run, []

    def interrupted(*args, **kw):
        calls.append(1)
        if len(calls) == 2:
            raise KeyboardInterrupt
        return real(*args, **kw)
    with mock.patch.object(hwave.qlms, "run", interrupted):
        with pytest.raises(KeyboardInterrupt):
            ts.run(copy.deepcopy(base), base_dir=d)
    assert len(calls) == 2

    starts = []

    class Recorded(flex_mixing.SplitState):
        def __init__(self, *args, **kw):
            super().__init__(*args, **kw)
            starts.append(np.array(self.static))
    with mock.patch.object(flex_mixing, "SplitState", Recorded):
        rows = ts.run(copy.deepcopy(base), base_dir=d, resume=True)
    assert [r["status"] for r in rows] == ["ok", "ok"]
    archives = []
    for rung in ("000_T0.5", "001_T0.4"):
        with np.load(os.path.join(d, "sweep", rung, "output", "sigma.npz")) as z:
            archives.append({k: z[k] for k in z.files})
    first, second = archives
    assert str(first["hf_double_counting"]) == "fll_noninteracting"
    assert np.max(np.abs(first["sigma_static"])) > 1e-6
    np.testing.assert_array_equal(starts[0], first["sigma_static"])
    np.testing.assert_array_equal(second["sigma_hf_dc"], first["sigma_hf_dc"])
