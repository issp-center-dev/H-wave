"""Static subtraction in normal FLEX and its constant IR tail (issue #398)."""
import numpy as np
import pytest

from hwave.solver.flex import FLEX, _AndersonMixer
from tests.test_flex_ir import _make_solver
from tests.test_flex_ir_general import _make_general_solver

KEY = "flex_sigma_static_subtraction"
TAIL = "sigma_subtraction_offset"
ON = {KEY: "lowest_matsubara"}


def herm(a):
    return (a + a.conj().swapaxes(-2, -1)) / 2


def test_each_k_and_full_complex_orbital_matrix():
    rng = np.random.default_rng(398)
    shape = (2, 8, 3, 2, 2)
    raw = rng.normal(size=shape) + 1j * rng.normal(size=shape)
    sigma = raw.copy()
    offset = FLEX._subtract_sigma_static(sigma, 4)
    np.testing.assert_allclose(offset, -herm(raw[:, 4:5]))
    np.testing.assert_allclose(sigma, raw + offset)
    np.testing.assert_allclose(herm(sigma[:, 4]), 0, atol=1e-15)
    np.testing.assert_allclose(sigma - herm(sigma), raw - herm(raw), atol=1e-15)


@pytest.mark.parametrize("bad", [True, 0, None, "zero"])
def test_bad_option(bad):
    with pytest.raises(ValueError, match=KEY):
        FLEX._parse_flex_keys({"param": {KEY: bad}})


def test_hf_combination_is_explicitly_refused():
    with pytest.raises(ValueError, match=KEY + ".*flex_hartree_fock"):
        FLEX._parse_flex_keys({"param": {**ON, "flex_hartree_fock": True}})


def test_default_unchanged(tmp_path):
    values = []
    for param in ({}, {KEY: "none"}):
        solver, gi = _make_solver(32, param, iteration_max=2)
        solver.solve(gi, str(tmp_path))
        solver.save_results({"path_to_output": str(tmp_path), "sigma": "sigma"}, gi)
        with np.load(tmp_path / "sigma.npz") as archive:
            assert KEY not in archive and TAIL not in archive
            values.append(archive["sigma"])
    np.testing.assert_allclose(*values, atol=1e-14, rtol=1e-14)


@pytest.mark.parametrize("basis", ["uniform", "ir"])
def test_one_step_agrees_with_raw_update(tmp_path, basis):
    params = {}
    if basis == "ir":
        pytest.importorskip("sparse_ir")
        params["write_densified"] = False
    results = []
    for option in ({}, ON):
        solver, gi = _make_general_solver(64, basis, iteration_max=1, mix=0.4,
                                          extra_param={**params, **option})
        solver.solve(gi, str(tmp_path))
        results.append(gi["sigma"])
    raw, sigma = results
    i = 32 if basis == "uniform" else np.flatnonzero(solver._ir_axF.freq_n == 1).item()
    expected = -herm(raw[:, i:i + 1])
    assert np.max(np.abs(expected)) > 1e-8
    np.testing.assert_allclose(gi[TAIL], expected, atol=1e-13)
    np.testing.assert_allclose(sigma, raw + expected, atol=1e-13)


def test_accelerated_offset_uses_physical_weights():
    mixer = _AndersonMixer(0.4, 3)
    rng = np.random.default_rng(1)
    sigma = np.zeros((1, 6, 3, 1, 1), complex)
    offset = sigma[:, :1].copy()
    for _ in range(6):
        new = rng.normal(size=sigma.shape) + 1j * rng.normal(size=sigma.shape)
        # A real linear functional must commute with every extrapolation.
        new_offset = new[:, :1].real.copy()
        sigma, offset = mixer.step_with_offset(sigma, new, offset, new_offset)
        np.testing.assert_allclose(offset, sigma[:, :1].real, atol=1e-14)
    assert mixer.last_gamma is not None


@pytest.mark.parametrize("mixing", ["linear", "anderson"])
def test_reduced_mixed_dyson_and_restart(tmp_path, mixing):
    options = {**ON, "mixing_scheme": mixing}
    solver, gi = _make_solver(64, options, iteration_max=4)
    solver.solve(gi, str(tmp_path))
    np.testing.assert_allclose(herm(gi["sigma"][:, 32]), 0, atol=1e-13)
    np.testing.assert_allclose(gi["green"], solver._calc_dressed_green(2., solver.mu, gi["sigma"]))
    solver.save_results({"path_to_output": str(tmp_path), "sigma": "sigma"}, gi)
    info = solver.read_init({"path_to_input": str(tmp_path), "sigma_init": "sigma.npz"})
    np.testing.assert_array_equal(info["sigma_init_envelope"].subtraction_offset, gi[TAIL])
    with np.load(tmp_path / "sigma.npz") as data:
        archive = dict(data)
    assert archive[KEY].item() == ON[KEY]
    for bad in (None, gi[TAIL][:, :, :1], gi[TAIL] + 1j, gi[TAIL] * np.nan):
        corrupt = archive.copy()
        if bad is None:
            del corrupt[TAIL]
        else:
            corrupt[TAIL] = bad
        np.savez(tmp_path / "bad.npz", **corrupt)
        with pytest.raises(ValueError, match=TAIL):
            solver.read_init({"path_to_input": str(tmp_path), "sigma_init": "bad.npz"})


def test_ir_dense_output_keeps_the_constant_out_of_the_fit(tmp_path):
    pytest.importorskip("sparse_ir")
    params = {**ON, "matsubara_basis": "ir", "mixing_scheme": "anderson"}
    native, nodes = _make_solver(128, dict(params, write_densified=False), iteration_max=4)
    native.solve(nodes, str(tmp_path))
    solver, gi = _make_solver(128, params, iteration_max=4)
    solver.solve(gi, str(tmp_path))
    expected = native._ir_densify(nodes["sigma"] - nodes[TAIL], native._ir_axF, 1) + nodes[TAIL]
    np.testing.assert_allclose(gi["sigma"], expected, atol=1e-12)


def test_ir_temperature_change_fits_only_the_decaying_seed(tmp_path, monkeypatch):
    pytest.importorskip("sparse_ir")
    params = {**ON, "matsubara_basis": "ir", "ir_wmax": 20., "ir_tol": 1e-8,
              "write_densified": False}
    writer, gi = _make_solver(128, params, T=.014, U=.1, iteration_max=2)
    writer.solve(gi, str(tmp_path))
    writer.save_results({"path_to_output": str(tmp_path), "sigma": "sigma"}, gi)
    reader, info = _make_solver(128, params, T=.012, U=.1, iteration_max=1)
    info.update(reader.read_init({"path_to_input": str(tmp_path), "sigma_init": "sigma.npz"}))
    seen = []
    dressed = reader._calc_dressed_green

    def record(beta, mu, sigma):
        seen.append(sigma.copy())
        return dressed(beta, mu, sigma)

    monkeypatch.setattr(reader, "_calc_dressed_green", record)
    reader.solve(info, str(tmp_path))
    assert writer._ir_axF.n_freq != reader._ir_axF.n_freq
    assert np.max(np.abs(gi[TAIL])) > 1e-10
    decaying = reader._ir_sigma_init_native(gi["sigma"] - gi[TAIL], info["sigma_init_ir"], 1/.012)
    i = reader._lowest_positive_index()
    expected = decaying - herm(decaying[:, i:i+1])
    np.testing.assert_allclose(seen[0], expected, atol=1e-12)
    np.testing.assert_array_equal(info["sigma_init"], gi["sigma"])


@pytest.mark.parametrize("mode", ["lowest_matsubara", "none", "discard"])
def test_dense_seed_to_ir_and_zero_policy(tmp_path, monkeypatch, mode):
    pytest.importorskip("sparse_ir")
    writer, gi = _make_solver(64, ON, iteration_max=2)
    writer.solve(gi, str(tmp_path))
    writer.save_results({"path_to_output": str(tmp_path), "sigma": "sigma"}, gi)
    discard = mode == "discard"
    params = {KEY: "lowest_matsubara" if discard else mode, "matsubara_basis": "ir",
              "write_densified": False, "sigma_init_on_error": "zero" if discard else "warn"}
    reader, info = _make_solver(64, params, iteration_max=1)
    info.update(reader.read_init({"path_to_input": str(tmp_path), "sigma_init": "sigma.npz"}))
    seen = []
    fit = reader._ir_sigma_init
    dressed = reader._calc_dressed_green

    def record_fit(raw):
        np.testing.assert_allclose(raw, gi["sigma"] - gi[TAIL])
        fitted = None if discard else fit(raw)
        seen.append(fitted)
        return fitted

    def record_green(beta, mu, sigma):
        if len(seen) == 1:
            seen.append(sigma.copy())
        return dressed(beta, mu, sigma)

    monkeypatch.setattr(reader, "_ir_sigma_init", record_fit)
    monkeypatch.setattr(reader, "_calc_dressed_green", record_green)
    reader.solve(info, str(tmp_path))
    if discard:
        np.testing.assert_array_equal(seen[1], 0)
    elif mode == "none":
        np.testing.assert_allclose(seen[1], seen[0], atol=1.e-12)
    else:
        i = reader._lowest_positive_index()
        np.testing.assert_allclose(herm(seen[1][:, i]), 0, atol=1.e-12)


def test_fixed_density_restart_at_convergence(tmp_path):
    from tests.test_flex_sigma_init import _make_solver as make_density_solver
    params = {**ON, "Ncond": 10., "mixing_scheme": "anderson"}
    solver, gi = make_density_solver(params)
    solver.solve(gi, str(tmp_path))
    assert solver.scf_converged
    assert gi["physics"]["NCond"] == pytest.approx(10., abs=1e-5)
    solver.save_results({"path_to_output": str(tmp_path), "sigma": "sigma"}, gi)
    other, info = make_density_solver(params, iteration_max=1)
    info.update(other.read_init({"path_to_input": str(tmp_path), "sigma_init": "sigma.npz"}))
    other.solve(info, str(tmp_path))
    assert other.scf_converged
    np.testing.assert_allclose(info["sigma"], gi["sigma"], atol=1e-7)
    np.testing.assert_allclose(info[TAIL], gi[TAIL], atol=1e-7)
