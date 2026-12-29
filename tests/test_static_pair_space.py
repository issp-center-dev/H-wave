"""The static Eliashberg solver on the same-site pairs of a compact FLEX
archive (issue #424).

The pairing vertex is built, held and applied on ``P`` (``|P|**2`` elements
per momentum instead of ``norb**4``); the gap and the pair bubble keep every
orbital pair. The reference is the same vertex placed into the full layout.
"""
import copy
import gc
import os
import shutil
import tracemalloc
import weakref

import numpy as np
import pytest

import hwave.sc as sc
from hwave.solver import pair_space
from hwave.solver.eliashberg import io, kernel, static
from tests.gpu_requirement import requires_cuda
from tests.isolated_trace import start_tracing
from tests.test_sc_pair_space_archive import (  # noqa: F401  (two_site: fixture)
    STATIC, _assert_same, _sc_input, _static, two_site)

GRID = (3, 2, 1)
# interleaved sites with 3, 2 and 1 orbitals
MIXED = [2, 1, 2, 0, 1, 2]
LOAD = {"chi0q_mode": "load", "frequency": "static"}


def _complex(rng, shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def _problem(labels, grid=GRID):
    ps = pair_space.from_site_labels(labels)
    rng = np.random.default_rng(424)
    return (ps, _complex(rng, (ps.n, ps.n) + grid),
            _complex(rng, (ps.norb,) * 4 + grid))


def _full(v, ps):
    return pair_space.embed(v, ps, axes=(0, 1)).reshape((ps.norb,) * 4 + v.shape[2:])


# --------------------------------------------------------------------------
# the operator


@pytest.mark.parametrize("labels", [MIXED, [4, 2, 4, 2], [2, 0, 1], [0, 0, 0]])
def test_operator_matches_embedded_vertex(labels):
    ps, v, g2 = _problem(labels)
    n = ps.norb
    ref, size = kernel._make_kernel_operator(_full(v, ps), g2, n, *GRID)
    op, size_p = kernel._make_kernel_operator(v, g2, n, *GRID, pair_space=ps)
    assert size == size_p == n * n * 6
    x = _complex(np.random.default_rng(1), (size, 3))
    expected = ref.matmat(x)
    np.testing.assert_allclose(op.matmat(x), expected, rtol=1e-12, atol=1e-11)
    for k in range(3):
        np.testing.assert_allclose(op.matvec(x[:, k]), expected[:, k],
                                   rtol=1e-12, atol=1e-11)
    if len(set(labels)) > 1:
        # the gap between different sites is computed, not dropped
        out = expected[:, 0].reshape((n, n) + GRID)
        a, d = 0, next(i for i in range(n) if labels[i] != labels[0])
        assert np.max(np.abs(out[a, d])) > 1e-3


def test_operator_refuses_other_shapes():
    ps, v, g2 = _problem([0, 0, 1])
    with pytest.raises(ValueError, match="does not fit the pair space"):
        kernel._make_kernel_operator(_full(v, ps), g2, 3, *GRID, pair_space=ps)
    with pytest.raises(ValueError, match="does not fit the pair space"):
        kernel._make_kernel_operator(v[:-1, :-1], g2, 3, *GRID, pair_space=ps)


@requires_cuda
@pytest.mark.parametrize("labels", [MIXED, [2, 0, 1]])
def test_operator_on_the_device(labels):
    import cupy as cp
    ps, v, g2 = _problem(labels)
    host, size = kernel._make_kernel_operator(v, g2, ps.norb, *GRID, pair_space=ps)
    dev, _ = kernel._make_kernel_operator(cp.asarray(v), cp.asarray(g2), ps.norb, *GRID,
                                          pair_space=ps)
    x = _complex(np.random.default_rng(1), (size, 2))
    np.testing.assert_allclose(dev.matmat(x), host.matmat(x), rtol=1e-11, atol=1e-10)
    np.testing.assert_allclose(dev.matvec(x[:, 0]), host.matvec(x[:, 0]),
                               rtol=1e-11, atol=1e-10)


# --------------------------------------------------------------------------
# the solver


def _spy_operator(monkeypatch):
    """The shapes of the vertices handed to the kernel, weak references to the
    vertex and the pair bubble, and which are alive when a solver leg starts."""
    shapes, refs, alive, legs = [], [], [], []
    real = static._make_kernel_operator

    def make(Vs_q, G2, *a, **k):
        shapes.append(Vs_q.shape)
        refs.extend([("vertex", weakref.ref(Vs_q)), ("pair bubble", weakref.ref(G2))])
        return real(Vs_q, G2, *a, **k)

    def watch(name):
        real_solve = getattr(static, name)

        def solve(*a, **k):
            gc.collect()
            assert refs
            alive.extend(name for name, r in refs if r() is not None)
            legs.append(name)
            return real_solve(*a, **k)
        monkeypatch.setattr(static, name, solve)

    monkeypatch.setattr(static, "_make_kernel_operator", make)
    watch("_solve_iteration")
    watch("_solve_eigenvalue")
    return shapes, refs, alive, legs


@pytest.mark.parametrize("pairing", ["singlet", "triplet"])
@pytest.mark.parametrize("solver_mode", ["iteration", "eigenvalue", "both"])
@pytest.mark.parametrize("eli", [STATIC, LOAD], ids=["flex", "load"])
def test_vertex_stays_on_the_pairs(two_site, monkeypatch, eli, solver_mode,  # noqa: F811
                                   pairing):
    d, files, compact, full = two_site
    eli = dict(eli, pairing_type=pairing, solver_mode=solver_mode)
    shapes, refs, alive, legs = _spy_operator(monkeypatch)
    out = (compact, full) if eli["chi0q_mode"] == "load" else (None, None)
    a = _static(monkeypatch, _sc_input(d, files, compact, eli, out=out[0]))
    # one operator serves both solver legs, and nothing of its input is kept
    assert shapes == [(8, 8, 4, 2, 1)]
    assert len(refs) == 2 and alive == []
    assert len(legs) == (2 if solver_mode == "both" else 1)
    b = _static(monkeypatch, _sc_input(d, files, full, eli, out=out[1],
                                       param={"orbital_site": [0, 0, 1, 1]}))
    assert shapes[1:] == [(4, 4, 4, 4, 4, 2, 1)]
    assert alive == []
    if solver_mode == "iteration":
        # stopped by its own tolerance, not at round-off
        assert np.isfinite(a[0])
        np.testing.assert_allclose(a[0], b[0], rtol=1e-8)
    else:
        _assert_same(a, b)


@pytest.mark.parametrize("layout", ["compact", "full"])
def test_archive_arrays_are_freed_before_the_green_function(two_site, monkeypatch, layout):  # noqa: F811
    """Only the static block of the susceptibilities is held while the Green
    function archive is read."""
    d, files, compact, full = two_site
    refs, alive = [], []
    read, load = io._read_flex_chi_raw, io._load_flex_green

    def reading(*a, **k):
        out = read(*a, **k)
        # the arrays that own the memory: a slice keeps those alive
        refs.extend(weakref.ref(x if x.base is None else x.base) for x in out[:2])
        return out

    def loading(*a, **k):
        alive.append(sum(r() is not None for r in refs))
        return load(*a, **k)

    monkeypatch.setattr(io, "_read_flex_chi_raw", reading)
    monkeypatch.setattr(io, "_load_flex_green", loading)
    sc.calc_eliashberg(_sc_input(d, files, compact if layout == "compact" else full, STATIC))
    assert len(refs) == 2 and alive == [0]


def test_load_never_builds_the_full_layout(two_site, monkeypatch):  # noqa: F811
    """Neither archive reader places a block into the full layout."""
    d, files, compact, _ = two_site

    def forbidden(*a, **k):
        pytest.fail("a compact block was placed into the full layout")

    monkeypatch.setattr(io, "_embed_pair_block", forbidden)
    for eli, out in ((STATIC, None), (LOAD, compact)):
        assert np.isfinite(sc.calc_eliashberg(copy.deepcopy(
            _sc_input(d, files, compact, eli, out=out))))


def test_load_chi0q_compact_equals_embedded(two_site):  # noqa: F811
    d, files, compact, _ = two_site
    inp = _sc_input(d, files, compact, LOAD, out=compact)
    ps = pair_space.from_site_labels([0, 0, 1, 1])
    full, i_full = io._load_chi0q(inp, norb=4)
    pairs, i_pairs = io._load_chi0q(inp, norb=4, pair_space=ps)
    assert pairs.shape[2:] == (8, 8) and i_pairs == i_full
    np.testing.assert_array_equal(
        pair_space.embed(pairs, ps).reshape(full.shape), full)


def _rewrite(src, dst, change):
    with np.load(src) as z:
        m = {k: np.array(z[k]) for k in z.files}
    change(m)
    np.savez(dst, **m)


def _edited_input(two_site, tmp_path, mode, change):  # noqa: F811
    """A run on a copy of the compact archives with the edited susceptibility."""
    d, files, compact, _ = two_site
    out = str(tmp_path / "flex")
    shutil.copytree(compact, out)
    name = "chiq_s.npz" if mode is STATIC else "chi0q.npz"
    _rewrite(os.path.join(compact, name), os.path.join(out, name), change)
    return _sc_input(d, files, out, mode, out=out if mode is LOAD else None)


def _payload(m):
    return next(k for k in ("chiq_s", "chiq", "chi0q") if k in m)


def _extra_axis(m):
    m[_payload(m)] = m[_payload(m)][:, None]


def _q_odd(m):
    m.pop("momentum_convention", None)
    a = m[_payload(m)]
    a[:, 2] *= 1.5      # q = (1, 0, 0) but not its partner (3, 0, 0)


@pytest.mark.parametrize("mode", [STATIC, LOAD], ids=["flex", "load"])
@pytest.mark.parametrize("change, message", [
    (_extra_axis, "is expected for the"), (_q_odd, "momentum")])
def test_malformed_compact_archive_refused(two_site, tmp_path, mode, change, message):  # noqa: F811
    with pytest.raises(ValueError, match=message):
        sc.calc_eliashberg(_edited_input(two_site, tmp_path, mode, change))


# --------------------------------------------------------------------------
# memory


def _operator_memory(v, g2, norb, grid, **kw):
    """(peak, kept) bytes allocated by building the operator."""
    start_tracing()
    try:
        base = tracemalloc.get_traced_memory()[0]
        op = kernel._make_kernel_operator(v, g2, norb, *grid, **kw)
        now, peak = tracemalloc.get_traced_memory()
        del op
    finally:
        tracemalloc.stop()
    return peak - base, now - base


def test_operator_memory():
    # four sites with two orbitals: |P|**2 = 256 against norb**4 = 4096
    grid = (16, 16, 1)
    ps, v, g2 = _problem([0, 0, 1, 1, 2, 2, 3, 3], grid)
    ref = _full(v, ps)
    assert ref.nbytes == 16 * v.nbytes
    slack = 0.05 * g2.nbytes
    peak, kept = _operator_memory(v, g2, ps.norb, grid, pair_space=ps)
    assert abs(kept - (v.nbytes + g2.nbytes)) < slack
    assert peak < 1.2 * (v.nbytes + g2.nbytes)
    full_peak, full_kept = _operator_memory(ref, g2, ps.norb, grid)
    assert abs(full_kept - (ref.nbytes + g2.nbytes)) < slack
    # numpy 1.x takes one more array of the size of V for the FFT
    assert full_peak < 1.2 * (2 * ref.nbytes + g2.nbytes)
    print("operator build, bytes: pairs peak {} kept {}; full peak {} kept {}".format(
        peak, kept, full_peak, full_kept))
