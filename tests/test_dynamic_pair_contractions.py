"""Dynamic Eliashberg matvecs on same-site vertex pairs (issue #424)."""

import numpy as np
import pytest

from hwave.solver import pair_space
from hwave.solver.eliashberg import dynamic as ed
from hwave.solver.kgrid import reverse_fft_axes


BETA = 3.5
GRID = (3, 2, 1)
# Interleaved sites with 3, 2 and 1 orbitals.
MIXED = [2, 1, 2, 0, 1, 2]


def _complex(rng, shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def _problem(ps, omega):
    """Non-diagonal Hermitian bands and an unrestricted complex trial gap."""
    rng = np.random.default_rng(413)
    n = ps.norb
    a = _complex(rng, GRID + (n, n))
    h = 0.15 * (a + a.conj().swapaxes(-1, -2))
    g = np.linalg.inv(1j * omega[:, None, None] * np.eye(n) - h[..., None, :, :])
    g = np.moveaxis(g, (-2, -1), (0, 1))
    partner = reverse_fft_axes(g[..., ::-1], (2, 3, 4)) / BETA
    gap = _complex(rng, (n, n) + GRID)[..., None] / (1j * omega - 0.4)
    return gap, (g, partner), ed.calc_g2_dynamic(g, BETA)


def _full(v, ps):
    return pair_space.embed(v, ps, axes=(0, 1)).reshape((ps.norb,) * 4 + v.shape[2:])


@pytest.mark.parametrize("labels", [MIXED, [4, 2, 4, 2], [2, 0, 1]])
def test_uniform_matvec_matches_embedded_vertex(labels):
    ps = pair_space.from_site_labels(labels)
    blocks = ed._pair_vertex_blocks(ps, np)
    gap, factors, g2 = _problem(ps, (2 * np.arange(8) - 7) * np.pi / BETA)
    v = _complex(np.random.default_rng(91), (ps.n, ps.n) + GRID + (8,))
    ref = ed.eliashberg_kernel_dynamic(_full(v, ps), g2, gap, ps.norb, BETA)
    # The vertex is restricted, the output gap includes intersite pairs.
    assert np.max(np.abs(ref[0, 1])) > 1e-5
    for cached in (False, True):
        out = ed.eliashberg_kernel_dynamic(
            None if cached else v, factors, gap, ps.norb, BETA,
            Vs_rt=ed.vertex_qw_to_rt(v) if cached else None, pair_blocks=blocks)
        np.testing.assert_allclose(out, ref, atol=1e-12, rtol=1e-12)


@pytest.mark.parametrize("term", ["retarded", "instantaneous", "both"])
def test_ir_matvec_matches_embedded_vertex(term):
    pytest.importorskip("sparse_ir")
    from hwave.solver.ir_axis import IRAxis

    axis = IRAxis(beta=BETA, wmax=6.0, eps=1e-9, statistics="F")
    ps = pair_space.from_site_labels(MIXED)
    gap, factors, g2 = _problem(ps, axis.freq_n * np.pi / BETA)
    rng = np.random.default_rng(99)
    shape = (ps.n, ps.n) + GRID
    v = _complex(rng, shape)[..., None] * np.exp(-0.4 * axis.tau)
    inst = None if term == "retarded" else _complex(rng, shape)
    if term == "instantaneous":
        v.fill(0)
    ref = ed.eliashberg_kernel_ir(_full(v, ps), g2, gap, axis, BETA,
                                  V_inst_rt=None if inst is None else _full(inst, ps))
    out = ed.eliashberg_kernel_ir(v, factors, gap, axis, BETA, V_inst_rt=inst,
                                  pair_blocks=ed._pair_vertex_blocks(ps, np))
    assert np.max(np.abs(ref[0, 1])) > 1e-5
    np.testing.assert_allclose(out, ref, atol=1e-12, rtol=1e-12)


@pytest.mark.parametrize("labels", [MIXED, [1, 0, 2, 1, 0, 2]])
def test_tiled_vertex_visits_each_element_once(monkeypatch, labels):
    # Force tiles smaller than one site-pair matrix, with strided pair axes.
    ps = pair_space.from_site_labels(labels)
    rng = np.random.default_rng(51)
    v = _complex(rng, (ps.n, ps.n) + GRID + (4,)).swapaxes(0, 1)
    f = _complex(rng, (ps.norb, ps.norb) + GRID + (4,))
    v.flags.writeable = f.flags.writeable = False
    ref = -np.einsum("abcd...,bc...->ad...", _full(v, ps), f)
    sizes = []
    einsum = np.einsum

    def observe(subscripts, vertex, field):
        sizes.append(vertex.size)
        return einsum(subscripts, vertex, field)

    monkeypatch.setattr(ed, "_PAIR_VERTEX_TILE", 17)
    monkeypatch.setattr(np, "einsum", observe)
    out = ed._contract_pair_vertex(v, f, ed._pair_vertex_blocks(ps, np), np)
    assert max(sizes) <= 17
    assert sum(sizes) == v.size
    np.testing.assert_allclose(out, ref, atol=1e-12, rtol=1e-12)


def test_compact_matvec_refuses_incompatible_inputs():
    ps = pair_space.from_site_labels(MIXED)
    blocks = ed._pair_vertex_blocks(ps, np)
    gap, (g, partner), g2 = _problem(ps, (2 * np.arange(8) - 7) * np.pi / BETA)
    v = np.zeros((ps.n, ps.n) + GRID + (8,))
    with pytest.raises(ValueError, match="two Green functions"):
        ed.eliashberg_kernel_dynamic(None, g2, gap, ps.norb, BETA, Vs_rt=v, pair_blocks=blocks)
    with pytest.raises(ValueError, match="full gap shape"):
        ed.eliashberg_kernel_dynamic(None, (g, partner[:1]), gap, ps.norb, BETA,
                                      Vs_rt=v, pair_blocks=blocks)
    with pytest.raises(ValueError, match="incompatible shapes"):
        ed.eliashberg_kernel_dynamic(None, (g, partner), gap, ps.norb, BETA,
                                      Vs_rt=v[:-1], pair_blocks=blocks)


def test_matvec_reuses_device_indices():
    from tests.fake_device import fake_cupy, is_device

    ps = pair_space.from_site_labels(MIXED)
    gap, factors, g2 = _problem(ps, (2 * np.arange(8) - 7) * np.pi / BETA)
    v = _complex(np.random.default_rng(44), (ps.n, ps.n) + GRID + (8,))
    ref = ed.eliashberg_kernel_dynamic(None, g2, gap, ps.norb, BETA, Vs_rt=_full(v, ps))
    with fake_cupy() as cp:
        blocks = ed._pair_vertex_blocks(ps, cp)
        pair = tuple(cp.asarray(g) for g in factors)
        vertex, trial = cp.asarray(v), cp.asarray(gap)
        cp.reset()
        out = ed.eliashberg_kernel_dynamic(None, pair, trial, ps.norb, BETA,
                                           Vs_rt=vertex, pair_blocks=blocks)
        assert is_device(out)
        assert cp.transfers == []
        np.testing.assert_allclose(cp.asnumpy(out), ref, atol=1e-12, rtol=1e-12)


def test_compact_matvec_on_gpu():
    from tests.gpu_requirement import gpu_or_skip

    cp = gpu_or_skip()
    ps = pair_space.from_site_labels(MIXED)
    gap, factors, g2 = _problem(ps, (2 * np.arange(8) - 7) * np.pi / BETA)
    v = _complex(np.random.default_rng(44), (ps.n, ps.n) + GRID + (8,))
    ref = ed.eliashberg_kernel_dynamic(None, g2, gap, ps.norb, BETA, Vs_rt=_full(v, ps))
    out = ed.eliashberg_kernel_dynamic(
        None, tuple(cp.asarray(g) for g in factors), gap, ps.norb, BETA,
        Vs_rt=cp.asarray(v), pair_blocks=ed._pair_vertex_blocks(ps, cp))
    assert isinstance(out, cp.ndarray)
    np.testing.assert_allclose(cp.asnumpy(out), ref, atol=1e-11, rtol=1e-11)
