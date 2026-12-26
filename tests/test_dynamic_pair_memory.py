"""Memory guard for the on-site dynamic solve on a compact FLEX archive."""

import pytest

from hwave.solver.eliashberg import dynamic


def test_compact_stages_keep_full_gap_and_two_green_functions():
    # Two sites with two orbitals each: |P| = 8, gap dimension per k = 16.
    nk, m = 64, 128
    v = 16 * 8**2 * nk * m
    g = 16 * 4**2 * nk * m
    small = 4 * (v // m) + 2**20
    stages = dynamic.dynamic_memory_stages(
        4, nk, m, raw_nd=8, compact=True, keep_compact=True,
        eli_param={"solver_mode": "iteration"})
    assert stages["load"] == 2 * v + 2 * g + small
    assert stages["vertex"] == 3 * v + g + 4 * (v // m) + small
    assert stages["pair bubble"] == v + 2 * g + small
    assert stages["transform"] == 4 * v + 3 * g + small
    # One tile covers the whole vertex. Power iteration takes 13 vectors
    # beside the two Green functions and the initial gap.
    assert stages["eigen solve"] == 2 * v + (2 + 1 + 13) * g + small


def test_guard_uses_compact_peak_and_preserves_embedded_default():
    # 8 one-orbital sites: the vertex multiplies the gap elementwise.
    args = (8, 64, 512)
    opts = dict(raw_nd=8, compact=True, eli_param={"solver_mode": "iteration"})
    target = dynamic.estimate_memory_bytes(*args, **opts, keep_compact=True)
    g = 16 * 8**2 * 64 * 512
    assert target == 17 * g + 4 * (g // 512) + 2**20
    limit = target / 2**30
    dynamic.check_memory(*args, **opts, keep_compact=True, mem_limit_gb=limit)
    with pytest.raises(MemoryError):
        dynamic.check_memory(*args, **opts, keep_compact=True,
                             mem_limit_gb=(target - 1) / 2**30)
    with pytest.raises(MemoryError):
        dynamic.check_memory(*args, **opts, mem_limit_gb=limit)


def test_interaction_can_dominate_on_a_short_grid():
    # The two full S/C matrices and the outside-support check exist only
    # before the compact load. No archive-sized allocation in this test.
    opts = dict(raw_nd=64, compact=True, keep_compact=True,
                eli_param={"solver_mode": "iteration"})
    short = dynamic.dynamic_memory_stages(64, 4, 2, **opts)
    long = dynamic.dynamic_memory_stages(64, 4, 2048, **opts)
    assert short["interaction"] == long["interaction"] == max(short.values())
    assert short["interaction"] > 2 * 16 * 64**4 * 4
    assert short["interaction"] < max(long.values())


def test_short_grid_vertex_counts_single_frequency_products():
    # Seven orbitals at one site and one at the other. The per-frequency
    # vertex arithmetic can outweigh the transform for Nmat = 2.
    stages = dynamic.dynamic_memory_stages(
        8, 64, 2, raw_nd=50, compact=True, keep_compact=True,
        eli_param={"solver_mode": "iteration"})
    v = 16 * 50**2 * 64
    g = 16 * 8**2 * 64
    assert max(stages.values()) == stages["vertex"] == 14 * v + 2 * g + 2**20


def test_eigensolver_dimension_is_the_full_gap(monkeypatch):
    # |P| Nk Nmat = 1024 fits the 2000-dimensional dense fallback.
    # norb² Nk Nmat = 4096 does not. Only the latter governs ARPACK.
    monkeypatch.setattr(dynamic, "_PAIR_VERTEX_TILE", 256)
    opts = {"solver_mode": "eigenvalue", "num_eigenvalues": 2}
    stages = dynamic.dynamic_memory_stages(
        8, 8, 8, raw_nd=16, compact=True, keep_compact=True, eli_param=opts)
    v = 16 * 16**2 * 8 * 8
    g = 16 * 8**2 * 8 * 8
    work = dynamic.eigen_work_vectors(4096, opts)
    assert stages["eigen solve"] == (v + 16 * 256 + (3 + work) * g
                                     + 4 * (v // 8) + 2**20)


@pytest.mark.parametrize("native", [False, True])
def test_ir_uses_pair_axes_for_chi_and_full_gap_for_seed_and_output(native):
    nk, nB, nF, nt, c = 64, 15, 14, 16, 1024
    v = 16 * 8**2 * nk       # one compact slice
    g = 16 * 4**2 * nk       # one gap slice
    small = 4 * v + 2**20
    stages = dynamic.dynamic_memory_stages(
        4, nk, 18 if native else c, raw_nd=8, compact=True, keep_compact=True,
        ir_nodes=(nB, nF, nt), config_nmat=c,
        ir_file_nodes=(17, 18) if native else None,
        eli_param={"seed_eigenvector": "seed.npz", "num_eigenvalues": 3})
    fermion = 32 * c * nF
    if native:
        assert stages["load"] == 2 * 17 * v + 2 * 18 * g + small
        assert stages["refit"] == (5 * 17 + 2 * nB) * v + 18 * g + small
        resident = 0
    else:
        resident = 16 * c * (4 * nB + 1) + fermion
        build = 72 * c * nB
        assert stages["compress"] == ((3 * c + 5 * c // 4 + nB) * v + c * g
                                      + resident + build + small)
    assert stages["pair bubble"] == nB * v + 2 * nF * g + resident + small
    # Native inputs build the fermion matrices with the seed.
    cached = fermion if native else resident
    assert stages["seed"] == (nB * v + (3 * nF + 9 * c // 4) * g + cached
                              + (48 * c * nF if native else 0) + small)
    assert stages["transform"] == ((2 * nB + 3 * nt) * v + 4 * nF * g
                                   + cached + small)
    # Two Green functions, two node gaps, three listed vectors twice.
    assert stages["output"] == nt * v + (10 * nF + 6 * c) * g + cached + small
