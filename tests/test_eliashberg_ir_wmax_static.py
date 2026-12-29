"""Regression tests for issue #57: IR-basis dynamic Eliashberg gives
wrong/erratic lambda on static-fluctuation-dominated FLEX data.

Two independent root causes in ``hwave.solver.eliashberg_dynamic``:

RC1 -- ``_ir_auto_wmax`` misread the flat ``hr`` layout
       ``{((Rx,Ry,Rz),(orb1,orb2)): scalar}`` as ``{R: matrix}`` and summed
       |t| over every (R, orbital-pair), a ~15x band overestimate on realistic
       multi-hopping models. The band bound must come from the actual
       dispersion eps(k).

RC2 -- ``_ir_compress(..., drop_constant=True)`` discarded a
       frequency-independent column that, for a static-dominated
       susceptibility (the near-critical regime that matters for SC), holds
       physical weight. It must error when the discarded constant is large
       relative to the data scale, and offer a keep option.

Tests must run from the repository root.
"""
import numpy as np
import pytest

try:
    import sparse_ir  # noqa: F401
    _HAVE_SPARSE_IR = True
except ImportError:
    _HAVE_SPARSE_IR = False

pytestmark = pytest.mark.skipif(not _HAVE_SPARSE_IR,
                                reason="sparse-ir not installed")


# --- RC1 --------------------------------------------------------------------

def test_ir_auto_wmax_uses_dispersion_not_hopping_grand_sum():
    from hwave.solver.eliashberg.dynamic import _ir_auto_wmax
    # An on-site offset that shifts the band far from zero WITHOUT widening it
    # is exactly the case the grand-|t|-sum bug over-counts. Two decoupled 1D
    # chains, on-site 5.0, NN hopping -1.0:
    #   eps_orb(k) = 5 - 2 cos(k)  ->  band range [3, 7].
    # With mu at the band centre (5.0): max|eps - mu| = 2, so 3*(2 + 0) = 6.
    # The buggy measure sums |t| over every (R, orbital-pair):
    #   |5| + |5| + |-1| * 4 = 14, so 3*(14 + 0) = 42 -- 7x too large.
    hr = {
        ((0, 0, 0), (0, 0)): 5.0,
        ((0, 0, 0), (1, 1)): 5.0,
        ((1, 0, 0), (0, 0)): -1.0,
        ((-1, 0, 0), (0, 0)): -1.0,
        ((1, 0, 0), (1, 1)): -1.0,
        ((-1, 0, 0), (1, 1)): -1.0,
    }
    wmax = _ir_auto_wmax(hr, {}, norb=2, beta=10.0, mu=5.0)
    assert wmax == pytest.approx(6.0, abs=1e-6)
    # The on-site offset must NOT leak in (max|eps|=7 -> 21) nor the grand
    # sum (42): the spectral half-range about mu is what matters.
    assert wmax < 12.0


def test_ir_auto_wmax_includes_interaction_scale():
    from hwave.solver.eliashberg.dynamic import _ir_auto_wmax
    # Single 1D chain: eps(k) = -2 cos(k), range [-2, 2]. mu = 0 (band centre)
    # -> max|eps - mu| = 2. Interaction max = 3. So 3 * (2 + 3) = 15.
    hr = {
        ((1, 0, 0), (0, 0)): -1.0,
        ((-1, 0, 0), (0, 0)): -1.0,
    }
    inter_k = {"CoulombIntra": np.full((1, 1, 4, 1, 1), 3.0)}
    wmax = _ir_auto_wmax(hr, inter_k, norb=1, beta=10.0, mu=0.0)
    assert wmax == pytest.approx(15.0, abs=1e-6)


def test_ir_auto_wmax_solves_mu_from_filling():
    from hwave.solver.eliashberg.dynamic import _ir_auto_wmax
    # Same offset chain; mu is NOT given but half-filling (per orbital per
    # spin) fixes it at the band centre 5.0 by particle-hole symmetry of
    # -2 cos(k), so max|eps - mu| = 2 and wmax = 6 -- same as passing mu=5.
    hr = {
        ((0, 0, 0), (0, 0)): 5.0,
        ((1, 0, 0), (0, 0)): -1.0,
        ((-1, 0, 0), (0, 0)): -1.0,
    }
    wmax = _ir_auto_wmax(hr, {}, norb=1, beta=50.0, filling=0.5)
    assert wmax == pytest.approx(6.0, abs=1e-3)


# --- RC2 --------------------------------------------------------------------

def _static_dominated_illcond(beta=50.0, wmax=200.0, nmat=512):
    """A static-dominated bosonic chi in the pathological regime: a sharp
    static (nu=0) Lorentzian peak fitted with a huge basis (Lambda=beta*wmax=1e4,
    exactly the issue's over-large auto-wmax). At this Lambda the coarse
    uniform grid can no longer resolve the L basis functions, so the augmented
    fit is ill-conditioned (cond ~ 1e15). Returns (axB, arr)."""
    from hwave.solver.ir_axis import IRAxis
    axB = IRAxis(beta=beta, wmax=wmax, eps=1.0e-8, statistics="B")
    nu = (2 * np.arange(nmat) - nmat) * np.pi / beta
    g = 0.02
    chi = 2.0 * g / (nu ** 2 + g ** 2) * (1.0 - np.exp(-beta * g))
    return axB, chi[None, :].astype(np.complex128)


def test_ir_compress_illconditioned_augmented_fit_raises():
    """At the pathological Lambda=1e4, the augmented uniform fit is genuinely
    ill-conditioned. The #183 conditioning guard now catches this at the
    pseudo-inverse -- the root cause -- and raises an actionable error naming
    ir_wmax, superseding the earlier downstream "constant exceeds the data
    scale" proxy (which was only ever a symptom of the same ill-conditioning).
    """
    from hwave.solver.eliashberg.dynamic import _ir_compress
    axB, arr = _static_dominated_illcond()
    with pytest.raises(ValueError, match="ir_wmax") as exc:
        _ir_compress(arr, axB, 512, "chiq_s", drop_constant=True)
    assert "ill-conditioned" in str(exc.value)


def test_ir_compress_keep_constant_does_not_bypass_conditioning_guard():
    """keep_constant retains the static component instead of dropping it, but
    it cannot rescue a fit whose OTHER coefficients are ill-conditioned: the
    pseudo-inverse is built either way, so the #183 guard still fires at the
    pathological Lambda. (The correct remedy at a sane Lambda -- retaining the
    flat component as an operator -- is exercised by the on-site static path.)
    """
    from hwave.solver.eliashberg.dynamic import _ir_compress
    axB, arr = _static_dominated_illcond()
    with pytest.raises(ValueError, match="ir_wmax"):
        _ir_compress(arr, axB, 512, "chiq_s",
                     drop_constant=True, keep_constant=True)


def test_ir_compress_return_constant_extracts_offset_without_aliasing():
    """Issue #203: return_constant EXTRACTS the frequency-flat component and
    returns it separately -- the nodes are the pure dynamic part (identical to
    a plain drop), and the constant matches the injected offset -- so the
    caller can keep it as a flat operator instead of aliasing it into the
    smooth basis."""
    from hwave.solver.eliashberg.dynamic import _ir_compress
    from hwave.solver.ir_axis import IRAxis
    beta, nmat = 50.0, 512
    axB = IRAxis(beta=beta, wmax=4.0, eps=1.0e-8, statistics="B")
    nu = (2 * np.arange(nmat) - nmat) * np.pi / beta
    g = 1.7
    chi_clean = 2.0 * g / (nu ** 2 + g ** 2) * (1.0 - np.exp(-beta * g))
    const = 0.4 * float(np.abs(chi_clean).max())
    arr = (chi_clean + const)[None, :].astype(np.complex128)
    nodes, c = _ir_compress(arr, axB, nmat, "chiq_s",
                            drop_constant=True, return_constant=True)
    assert nodes.shape == (1, axB.n_freq)
    assert c.shape == (1,)
    # the extracted constant recovers the injected offset
    np.testing.assert_allclose(c[0], const, rtol=1e-3, atol=1e-6)
    # the nodes are the pure dynamic part -- identical to a plain drop
    dropped = _ir_compress(arr, axB, nmat, "chiq_s", drop_constant=True)
    np.testing.assert_allclose(nodes[0], dropped[0], atol=1e-8)


def test_ir_compress_return_constant_requires_drop_constant():
    from hwave.solver.eliashberg.dynamic import _ir_compress
    from hwave.solver.ir_axis import IRAxis
    axB = IRAxis(beta=50.0, wmax=4.0, eps=1.0e-8, statistics="B")
    arr = np.ones((1, 512), dtype=np.complex128)
    with pytest.raises(ValueError, match="return_constant requires drop_constant"):
        _ir_compress(arr, axB, 512, "chiq_s", return_constant=True)


def test_ir_compress_keep_constant_retains_offset():
    """Mechanistic check at a SANE wmax: a representable bosonic function plus a
    known moderate constant. drop recovers the clean function; keep returns the
    clean function PLUS the constant (the static weight is retained)."""
    from hwave.solver.eliashberg.dynamic import _ir_compress
    from hwave.solver.ir_axis import IRAxis
    beta, nmat = 50.0, 512
    axB = IRAxis(beta=beta, wmax=4.0, eps=1.0e-8, statistics="B")
    nu = (2 * np.arange(nmat) - nmat) * np.pi / beta
    g = 1.7
    chi_clean = 2.0 * g / (nu ** 2 + g ** 2) * (1.0 - np.exp(-beta * g))
    const = 0.3 * float(np.abs(chi_clean).max())      # moderate: warns, < scale
    arr = (chi_clean + const)[None, :].astype(np.complex128)
    dropped = _ir_compress(arr, axB, nmat, "chiq_s", drop_constant=True)
    kept = _ir_compress(arr, axB, nmat, "chiq_s",
                        drop_constant=True, keep_constant=True)
    np.testing.assert_allclose(kept[0], dropped[0] + const, atol=1e-6)


def test_ir_compress_small_constant_still_dropped():
    from hwave.solver.eliashberg.dynamic import _ir_compress
    from hwave.solver.ir_axis import IRAxis
    nmat = 128
    axF = IRAxis(beta=20.0, wmax=4.0, eps=1.0e-8, statistics="F")
    # A smooth, IR-representable fermionic object (single pole) has only the
    # tiny O(beta/Nmat) discretization constant -> no error, drops cleanly.
    n = 2 * np.arange(nmat) + 1 - nmat
    iwn = 1j * np.pi * n / 20.0
    arr = (1.0 / (iwn - 0.7))[None, :].astype(np.complex128)
    out = _ir_compress(arr, axF, nmat, "green", drop_constant=False)
    assert out.shape == (1, axF.n_freq)


def test_compress_memory_stays_with_the_chunks():
    """Beyond its result, the fit holds buffers of the size of a chunk, none of
    the size of the input."""
    import tracemalloc
    from hwave.solver.eliashberg.dynamic import _ir_compress
    from hwave.solver.ir_axis import IRAxis
    from tests.isolated_trace import start_tracing
    axB = IRAxis(beta=10.0, wmax=5.0, eps=1e-6, statistics="B")
    nmat = 512
    arr = np.ones((4000, nmat), dtype=np.complex128)
    axB.uniform_matrices(nmat, with_constant=True)
    chunk = 1 << 20
    start_tracing()
    try:
        _ir_compress(arr, axB, nmat, "chiq_s", drop_constant=True,
                     keep_constant=True, max_chunk_bytes=chunk)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert peak < 16 * 4000 * axB.n_freq + 6 * chunk
