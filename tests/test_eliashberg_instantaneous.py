"""Independent checks of the singlet Hubbard identity K_bare Delta = -U F_loc."""

import numpy as np
import pytest

from hwave.solver import bond_channels
from hwave.solver.eliashberg import bond_dynamic as bd
from hwave.solver.eliashberg import dynamic as ed
from hwave.solver.eliashberg import dynamic_so, vertex
from tests.so_bond_fixtures import rpa_spinful_gamma
from tests.test_eliashberg_dynamic import (
    _dynamic_input_dict, _write_geom_transfer_coulomb, _write_symmetric_flex_fixture,
)


SHAPE = (4, 4, 1)
NK = np.prod(SHAPE)
NMAT = 16
BETA = 3.0
U = 1.7
DECL = {"CoulombIntra": {((0, 0, 0), (0, 0)): U}}
GRID = tuple(2 * np.pi * np.arange(n) / n for n in SHAPE)


def _trial(omega):
    kx, ky, _ = GRID
    eps = -2 * np.cos(kx)[:, None, None] - np.cos(ky)[None, :, None] - 0.3
    green = 1 / (1j * omega - eps[..., None])
    # Even dispersion and a complex singlet with a nonzero local component.
    gap = np.broadcast_to((1 + 0.1 * eps[..., None]) * (1 + 0.2j), green.shape)
    return eps, green, gap


def _bare_vertex():
    inter_k = vertex._build_interaction_k(*GRID, DECL, 1)
    return ed._instantaneous_vertex(inter_k, 1, *SHAPE, "singlet", "myo")


def _bond_action(g2, gap):
    # Keep both off-site channels in the contraction, but only U is active.
    topo = bond_channels.BondTopology(
        delta_r=[[0, 0, 0], [1, 0, 0], [-1, 0, 0]], reverse=[0, 2, 1],
        coeffs={"CoulombInter": np.zeros((3, 1, 1), complex)})
    view = bond_channels.BondSetView(topo)
    b = view.n_channels
    sc = np.zeros((NK, b, b), complex)
    sc[:, 0, 0] = U
    inst = bd.instantaneous_vertex(sc, sc, 1, "singlet", SHAPE, topo=topo)
    zero = np.zeros((NMAT, NK, b, b), complex)
    v = bd.PairVertexUniform(bd.ArrayBlockSource({"G": zero}, 1), "G", b, 1, NMAT, NK)
    kernel = bd.BondPairKernel(
        v, g2, view, xp=np, spatial_shape=SHAPE, norb=1, beta=BETA, nfreq=NMAT,
        V_inst=inst, residency="host", host_cap=10**9, device_cap=10**9)
    return kernel.matvec(gap.ravel())


@pytest.mark.parametrize("path", ["on_site", "bond", "spin_orbital"])
def test_uniform_bare_singlet(path):
    omega = (2 * np.arange(NMAT) + 1 - NMAT) * np.pi / BETA
    _, green, gap = _trial(omega)
    # Sum G(k,w) Delta(k,w) G(-k,-w) directly, independent of calc_g2_dynamic.
    f_loc = np.sum(green * gap * green[..., ::-1]) / (NK * BETA)
    expected = -U * f_loc
    if path == "spin_orbital":
        gamma = rpa_spinful_gamma(DECL, 1, SHAPE, beta=BETA)
        chi = np.zeros((NMAT, NK, 4, 4), complex)
        g_so = np.eye(2)[:, :, None, None, None, None] * green
        singlet = np.array([[0, 1], [-1, 0]])[:, :, None, None, None, None]
        op, _ = dynamic_so.build_operator(gamma, chi, g_so, BETA)
        got = (op @ (singlet * gap).ravel()).reshape(g_so.shape)
        expected = np.broadcast_to(expected * singlet, got.shape)
    else:
        g2 = ed.calc_g2_dynamic(green[None, None], BETA)
        if path == "bond":
            got = _bond_action(g2, gap)
        else:
            inst = _bare_vertex()
            v = np.broadcast_to(inst[..., None], inst.shape + (NMAT,))
            got = ed.eliashberg_kernel_dynamic(v, g2, gap[None, None], 1, BETA)
    np.testing.assert_allclose(got, expected, atol=1e-12, rtol=1e-12)


def test_ir_bare_singlet():
    pytest.importorskip("sparse_ir")
    from hwave.solver.ir_axis import IRAxis

    axis = IRAxis(beta=BETA, wmax=6.0, eps=1e-10, statistics="F")
    eps, green, gap = _trial(axis.freq_n * np.pi / BETA)
    # The IR represents the infinite Matsubara sum. For this frequency-flat
    # gap the sum over 1/(omega**2 + eps**2) is analytic (all eps != 0).
    f_loc = np.mean(gap[..., 0] * np.tanh(BETA * eps / 2) / (2 * eps))
    g2 = ed.calc_g2_dynamic(green[None, None], BETA)
    inst_r = np.fft.ifftn(_bare_vertex(), axes=(4, 5, 6))
    zero = np.zeros(inst_r.shape + (axis.n_tau,), complex)
    got = ed.eliashberg_kernel_ir(zero, g2, gap[None, None], axis, BETA, V_inst_rt=inst_r)
    np.testing.assert_allclose(got, -U * f_loc, atol=1e-8, rtol=1e-8)


def test_high_frequency_singlet_identity(tmp_path):
    nmat = 64
    u, temperature = 2.0, 0.5
    src, out = tmp_path / "input", tmp_path / "output"
    out.mkdir()
    _write_geom_transfer_coulomb(str(src))
    _write_symmetric_flex_fixture(out, nmat=nmat, T=temperature)
    lam = ed.solve_dynamic(_dynamic_input_dict(str(src), str(out), nmat))
    with np.load(out / "gap_dynamic.npz") as result:
        assert result["eigen_converged"]
        gap = result["gap"][0, 0].reshape(-1, nmat)
    with np.load(out / "green.npz") as archive:
        green = archive["green"][0, :, :, 0, 0].T
    # Every k is its own negative on this 2x2 grid.
    f = temperature * (green * gap * green[:, ::-1]).mean(axis=0)
    bare = -u * f.sum()
    lhs = lam * gap[:, -1].mean()

    # Direct circular convolution at the last frequency only. Averaging
    # over the outgoing k leaves just the q mean of the retarded vertex.
    with np.load(out / "chiq_s.npz") as spin, np.load(out / "chiq_c.npz") as charge:
        ret = u**2 * (1.5 * spin["chiq_s"] - 0.5 * charge["chiq_c"]).mean(axis=(1, 2, 3))
    indices = (nmat - 1 - np.arange(nmat) + nmat // 2) % nmat
    tail = -ret[indices] @ f
    # The local signal must be well above solver noise. The tail here
    # is about 0.1% of the bare term, so allow up to 1% and use its
    # actual magnitude as the finite-frequency error bound.
    assert abs(bare) > 1e-4
    assert 0 < abs(tail) < 0.01 * abs(bare)
    np.testing.assert_allclose(lhs, bare, atol=abs(tail) + 1e-9, rtol=0)
    np.testing.assert_allclose(lhs, bare + tail, atol=1e-9, rtol=1e-8)
