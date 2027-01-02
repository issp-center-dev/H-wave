"""Non-integer electron numbers and unknown initial states of the UHF solvers
(#489, #490, #497).

At T = 0 the solvers fill a whole number of one-particle states, so a
non-integer electron number is refused before the calculation. At T > 0 it is
accepted; UHFr then writes no ``fij``, as for an odd electron number.
"""
import logging
import os

import numpy as np
import pytest
import tomli

import hwave.qlms
from tests.solver_checks import solver_checks_only

CASES = {"UHFr": "tests/uhfr/coulombintra", "UHFk": "tests/uhfk/CoulombIntra"}


def _params(mode, tmp_path, **param):
    """The coulombintra case of ``mode`` with ``param`` in ``[mode.param]``
    (``Ncond`` removed when ``filling`` is given) and output in ``tmp_path``."""
    case = os.path.abspath(CASES[mode])
    with open(os.path.join(case, "input.toml"), "rb") as f:
        params = tomli.load(f)
    finput = params["file"]["input"]
    for key in ("Initial", "initial"):
        finput.pop(key, None)
    finput["path_to_input"] = case
    files = finput["interaction"]
    for key in files:
        files[key] = os.path.join(case, files[key])
    files.pop("path_to_input", None)
    if mode == "UHFr":
        finput["OneBodyG"] = os.path.join(case, finput["OneBodyG"])
    mod = params["mode"]["param"]
    if "filling" in param:
        mod.pop("Ncond", None)
    mod.update(param)
    params["file"]["output"]["path_to_output"] = str(tmp_path / "output")
    return params


def _energy(tmp_path):
    with open(tmp_path / "output" / "energy.dat") as f:
        return {k.strip(): float(v) for k, v in
                (line.split("=") for line in f if "=" in line)}


@pytest.mark.parametrize("mode", ["UHFr", "UHFk"])
@pytest.mark.parametrize("trustme", [False, True])
@pytest.mark.parametrize("number", [
    {"filling": 0.33, "Ncond_round_mode": "as-is"}, {"Ncond": 10.5}])
@solver_checks_only()
def test_noninteger_number_is_refused_at_zero_t(
        mode, trustme, number, tmp_path, caplog):
    params = _params(mode, tmp_path, T=0.0, **number)
    params["mode"]["param"]["trustme_interaction_range"] = trustme
    with caplog.at_level(logging.ERROR), pytest.raises(SystemExit) as exc:
        hwave.qlms.run(input_dict=params)
    assert exc.value.code == 1
    assert "Ncond must be an integer at T = 0" in caplog.text
    assert "Ncond_round_mode" in caplog.text
    assert not (tmp_path / "output" / "energy.dat").exists()


@pytest.mark.parametrize("mode", ["UHFr", "UHFk"])
@pytest.mark.parametrize("twosz", ["free", 0])
@pytest.mark.parametrize("number", ["as-is", "float"])
def test_integral_float_number_at_zero_t(mode, twosz, number, tmp_path):
    """An integer value given as a float gives the result of the integer."""
    half = {"filling": 0.5, "Ncond_round_mode": "strict"}
    ref, new = tmp_path / "ref", tmp_path / "new"
    hwave.qlms.run(input_dict=_params(mode, ref, T=0.0, **{"2Sz": twosz}, **half))
    if number == "as-is":
        half["Ncond_round_mode"] = "as-is"
    else:
        half = {"Ncond": float(round(_energy(ref)["NCond"]))}
    hwave.qlms.run(input_dict=_params(mode, new, T=0.0, **{"2Sz": twosz}, **half))
    assert _energy(new) == _energy(ref)


@pytest.mark.parametrize("mode", ["UHFr", "UHFk"])
def test_noninteger_number_at_finite_t(mode, tmp_path):
    params = _params(mode, tmp_path, T=0.1, filling=0.33,
                     Ncond_round_mode="as-is")
    hwave.qlms.run(input_dict=params)
    nstate = 32
    np.testing.assert_allclose(_energy(tmp_path)["NCond"], 0.33 * nstate,
                               atol=1e-6)


@pytest.mark.parametrize("number, written", [
    ({"filling": 0.33, "Ncond_round_mode": "as-is"}, False),
    ({"Ncond": 15}, False),
    ({"filling": 0.5, "Ncond_round_mode": "as-is"}, True),
    ({"Ncond": 16}, True)])
def test_uhfr_fij_at_finite_t(number, written, tmp_path, caplog):
    """#497: only an even electron number has a ``fij``; otherwise there is
    a warning and the other files are complete."""
    params = _params("UHFr", tmp_path, T=0.1, **number)
    params["file"]["output"]["fij"] = "fij.dat"
    with caplog.at_level(logging.WARNING):
        hwave.qlms.run(input_dict=params)
    assert (tmp_path / "output" / "sz-free_fij.dat").exists() == written
    assert ("Ne should be even for calculating fij" in caplog.text) != written
    assert (tmp_path / "output" / "energy.dat").exists()


@pytest.mark.parametrize("ncond, written", [(15, False), (16, True)])
def test_uhfr_fij_with_fixed_2sz(ncond, written, tmp_path, caplog):
    """An odd number with 2Sz = 0 runs when the checks are relaxed, with one
    electron less; its pairs were written without a message."""
    params = _params("UHFr", tmp_path, Ncond=ncond)
    params["mode"]["param"]["2Sz"] = 0
    params["mode"]["param"]["trustme_interaction_range"] = True
    params["file"]["output"]["fij"] = "fij.dat"
    with caplog.at_level(logging.WARNING):
        hwave.qlms.run(input_dict=params)
    assert (tmp_path / "output" / "Sz0_fij.dat").exists() == written
    assert ("Ne should be even for calculating fij" in caplog.text) != written


@solver_checks_only()
def test_unknown_initial_mode_is_refused(tmp_path, caplog):
    """#490: a misspelled value used to start from zeros."""
    params = _params("UHFk", tmp_path)
    params["file"]["input"]["initial_mode"] = "randam"
    params["log"] = dict(params.get("log", {}), print_check="check.dat")
    (tmp_path / "output").mkdir()
    (tmp_path / "output" / "check.dat").write_text("log of an earlier run")
    with caplog.at_level(logging.ERROR), pytest.raises(SystemExit) as exc:
        hwave.qlms.run(input_dict=params)
    assert exc.value.code == 1
    assert "'randam'" in caplog.text
    for name in ("zero", "one", "unity", "random", "conventional_random"):
        assert name in caplog.text
    assert not (tmp_path / "output" / "energy.dat").exists()
    assert (tmp_path / "output" / "check.dat").read_text() == "log of an earlier run"


@pytest.mark.parametrize("name", [
    None, "zero", "one", "unity", "random", "conventional_random"])
def test_accepted_initial_modes(name, tmp_path):
    params = _params("UHFk", tmp_path, IterationMax=1)
    if name is not None:
        params["file"]["input"]["initial_mode"] = name
    hwave.qlms.run(input_dict=params)
