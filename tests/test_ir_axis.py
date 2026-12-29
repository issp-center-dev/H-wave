"""Unit tests for solver/ir_axis.py (sparse-ir wrapper).

Conventions under test (design doc docs/design/ir-matsubara.md, Sec. 3.1/3.5):
integer Matsubara node indices, node sets exactly symmetric so reflections are
plain axis reversals, pure basis-change transforms contracting the last axis,
eps-accurate uniform-grid round trips for physically smooth objects, and the
beta^- route to equal-time observables.
"""
import numpy as np
import pytest

# Import-safe under BOTH pytest and unittest discovery (the CI runs
# `unittest discover`, where pytest.importorskip at module level would turn
# a missing optional dependency into an import ERROR instead of a skip).
try:
    import sparse_ir  # noqa: F401
    _HAVE_SPARSE_IR = True
except ImportError:
    _HAVE_SPARSE_IR = False

pytestmark = pytest.mark.skipif(not _HAVE_SPARSE_IR,
                                reason="sparse-ir not installed")


def _axis(statistics, beta=50.0, wmax=8.0, eps=1e-8):
    from hwave.solver.ir_axis import IRAxis
    return IRAxis(beta=beta, wmax=wmax, eps=eps, statistics=statistics)


def test_node_sets_are_symmetric_and_sorted():
    for stat, parity in (("F", 1), ("B", 0)):
        ax = _axis(stat)
        n = ax.freq_n
        assert np.all(n % 2 == parity), "F nodes odd / B nodes even integers"
        assert np.array_equal(n, np.sort(n))
        # exact integer symmetry: negation == reversal
        assert np.array_equal(-n[::-1], n)
        t = ax.tau
        assert np.array_equal(np.sort(t), t)
        # reflection is implemented as index reversal: mirror pairs sum to beta
        np.testing.assert_allclose(t + t[::-1], ax.beta,
                                   rtol=0.0, atol=1e-13 * ax.beta)


def test_uniform_roundtrip_greens_function():
    """A physically smooth G (pole structure) on the uniform centered H-wave
    grid must survive uniform -> IR -> uniform within ~eps."""
    beta, nmat = 50.0, 512
    ax = _axis("F", beta=beta)
    rng = np.random.default_rng(1)
    poles = rng.uniform(-6.0, 6.0, size=5)
    weights = rng.uniform(0.1, 1.0, size=5)
    weights /= weights.sum()
    # centered H-wave grid: iw_j = (2j+1-nmat) * pi / beta
    wn = 2 * np.arange(nmat) + 1 - nmat
    iw = 1j * wn * np.pi / beta
    G = (weights[None, :] / (iw[:, None] - poles[None, :])).sum(axis=1)

    coeffs = ax.fit_from_uniform(G, nmat)
    G_back = ax.eval_to_uniform(coeffs, nmat)
    assert np.abs(G_back - G).max() < 1e-7

    # and through the sparse nodes: uniform -> coeffs -> nodes -> coeffs
    g_nodes = ax.eval_to_freq(coeffs)
    coeffs2 = ax.fit_from_freq(g_nodes)
    assert np.abs(coeffs2 - coeffs).max() < 1e-9


def test_freq_tau_composite_transforms_consistent():
    """freq_to_tau followed by tau_to_freq must be the identity on
    IR-representable data (contracting the LAST axis, leading batch dims)."""
    ax = _axis("F")
    rng = np.random.default_rng(2)
    coeffs = rng.standard_normal((3, 4, ax.L)) + 1j * rng.standard_normal((3, 4, ax.L))
    g_nodes = ax.eval_to_freq(coeffs)
    g_tau = ax.freq_to_tau(g_nodes)
    g_nodes2 = ax.tau_to_freq(g_tau)
    np.testing.assert_allclose(g_nodes2, g_nodes, atol=1e-9)
    assert g_tau.shape == (3, 4, ax.n_tau)


def test_beta_minus_gives_fermi_occupation():
    """For G0(iw) = 1/(iw - e), the density from the beta^- evaluation must be
    the Fermi function: -G(beta^-) = f(e) with G(tau) = -<T c(tau) c+>."""
    beta = 50.0
    ax = _axis("F", beta=beta)
    for e in (-2.0, -0.3, 0.4, 3.0):
        g_nodes = 1.0 / (1j * ax.freq_n * np.pi / beta - e)
        coeffs = ax.fit_from_freq(g_nodes)
        n = -float(np.real(coeffs @ ax.u_beta_minus))
        f = 1.0 / (1.0 + np.exp(np.clip(beta * e, -700, 700)))
        assert abs(n - f) < 1e-7, "e={}: n={} f={}".format(e, n, f)


def test_bosonic_eval_on_foreign_tau_nodes():
    """Bosonic coefficients must evaluate exactly on the FERMIONIC tau nodes
    (the kernel's product grid): pin against a direct evaluation of a smooth
    bosonic function chi(iv) = 2g/(v^2+g^2) <-> exp decay in tau."""
    beta = 50.0
    axf = _axis("F", beta=beta)
    axb = _axis("B", beta=beta)
    g = 1.5
    # chi(tau) = exp(-g*tau)+exp(-g*(beta-tau)) normalized-ish (periodic, smooth)
    nu = axb.freq_n * np.pi / beta   # bosonic real frequencies nu_m = 2m pi/beta
    chi_nodes = (2.0 * g / (nu ** 2 + g ** 2)
                 * (1.0 - np.exp(-beta * g)) / 1.0)
    # analytic transform of e^{-g tau} + e^{-g (beta-tau)} on 0..beta:
    # integral_0^beta e^{i nu tau} (e^{-g tau} + e^{-g(beta-tau)}) dtau
    chi_exact_tau = (np.exp(-g * axf.tau) + np.exp(-g * (beta - axf.tau)))
    coeffs = axb.fit_from_freq(chi_nodes)
    chi_on_ftau = axb.eval_to_tau_points(coeffs, axf.tau)
    np.testing.assert_allclose(chi_on_ftau, chi_exact_tau, atol=1e-6)


def test_missing_sparse_ir_raises_actionable(monkeypatch):
    import hwave.solver.ir_axis as ir_axis
    monkeypatch.setattr(ir_axis, "_import_sparse_ir",
                        lambda: (_ for _ in ()).throw(ImportError("nope")))
    with pytest.raises(ImportError, match="sparse-ir"):
        ir_axis.IRAxis(beta=10.0, wmax=5.0, eps=1e-8, statistics="F")


def test_compress_drop_constant_isolates_known_offset(caplog):
    """A representable bosonic function plus a KNOWN frequency-independent
    constant: drop_constant must recover the clean function on the nodes
    (the constant fully isolated), and an unusually large constant must be
    surfaced with a warning (review follow-up: the residual alone cannot
    see it, since the augmented fit absorbs the constant exactly)."""
    import logging
    from hwave.solver.eliashberg import dynamic as ed
    beta, nmat = 50.0, 512
    ax = _axis("B", beta=beta)
    g = 1.7
    nu_u = (2 * np.arange(nmat) - nmat) * np.pi / beta
    chi_clean = 2.0 * g / (nu_u ** 2 + g ** 2) * (1.0 - np.exp(-beta * g))
    const = 0.5 * np.abs(chi_clean).max()          # large, must warn
    chi = (chi_clean + const)[None, :]

    with caplog.at_level(logging.WARNING, logger="qlms"):
        nodes = ed._ir_compress(chi.astype(complex), ax, nmat, "test",
                                drop_constant=True)
    nu_n = ax.freq_n * np.pi / beta
    chi_nodes_clean = 2.0 * g / (nu_n ** 2 + g ** 2) * (1.0 - np.exp(-beta * g))
    np.testing.assert_allclose(nodes[0], chi_nodes_clean, atol=1e-6)
    assert any("unusually large" in rec.message for rec in caplog.records)


# ---------------------------------------------------------------------------
# Stage 3: fit_from_freq_points (values at ARBITRARY integer Matsubara nodes)
# ---------------------------------------------------------------------------

def _gf_at(freq_n, beta, e=0.7):
    """Reference representable function: G(iw_n) = 1/(iw_n - e)."""
    iw = 1j * np.asarray(freq_n) * np.pi / beta
    return 1.0 / (iw - e)


def test_fit_from_freq_points_identity_on_own_nodes():
    """At the axis' own node set the fit must reproduce fit_from_freq."""
    ax = _axis("F")
    vals = _gf_at(ax.freq_n, ax.beta)[None, :]
    c_pts = ax.fit_from_freq_points(vals, ax.freq_n)
    c_own = ax.fit_from_freq(vals)
    np.testing.assert_allclose(c_pts, c_own, atol=1e-12)


def test_fit_from_freq_points_foreign_node_set():
    """Values on a DIFFERENT basis' nodes (a tighter-eps writer -> more
    nodes than this axis' L: overdetermined, the supported direction) must
    recover coefficients that evaluate correctly on the run axis' own
    nodes. The reverse (fewer file nodes than the run L) raises -- covered
    by the underdetermined case in the validation test."""
    ax_run = _axis("F", eps=1e-6)
    ax_file = _axis("F", eps=1e-8)          # tighter basis -> more nodes
    assert not np.array_equal(ax_file.freq_n, ax_run.freq_n)
    assert ax_file.n_freq > ax_run.L
    vals_file = _gf_at(ax_file.freq_n, ax_run.beta)[None, :]
    coeffs = ax_run.fit_from_freq_points(vals_file, ax_file.freq_n)
    vals_run = ax_run.eval_to_freq(coeffs)
    ref_run = _gf_at(ax_run.freq_n, ax_run.beta)[None, :]
    np.testing.assert_allclose(vals_run, ref_run, atol=1e-5)


def test_fit_from_freq_points_validation_errors():
    ax = _axis("F")
    n_ok = ax.freq_n
    vals = _gf_at(n_ok, ax.beta)[None, :]
    # wrong parity (even indices into a fermionic axis)
    with pytest.raises(ValueError, match="parity"):
        ax.fit_from_freq_points(vals, n_ok + 1)
    # not strictly increasing (duplicate)
    bad = n_ok.copy()
    bad[1] = bad[0]
    with pytest.raises(ValueError, match="strictly increasing"):
        ax.fit_from_freq_points(vals, bad)
    # not 1-D
    with pytest.raises(ValueError, match="1-D"):
        ax.fit_from_freq_points(vals, n_ok.reshape(-1, 1))
    # underdetermined (fewer nodes than L)
    few = n_ok[:ax.L - 1]
    with pytest.raises(ValueError, match="at least"):
        ax.fit_from_freq_points(vals[..., :ax.L - 1], few)


def test_fit_from_freq_points_matrix_cached():
    """Second call with the same node set must reuse the cached matrix."""
    ax = _axis("B")
    n = ax.freq_n
    vals = (1.0 / (1.0 + (np.asarray(n) * np.pi / ax.beta) ** 2))[None, :]
    ax.fit_from_freq_points(vals.astype(complex), n)
    n_keys = len(ax._device_m)
    ax.fit_from_freq_points(vals.astype(complex), n)
    assert len(ax._device_m) == n_keys


# --- issue #184: one mu-aware ir_wmax estimator shared by both solvers ------

def test_auto_wmax_formula_is_factor_times_bandhalf_plus_interaction():
    from hwave.solver.ir_axis import auto_wmax
    evals = np.array([3.0, 5.0, 7.0])   # band [3, 7]
    # mu at the band centre removes the on-site offset: max|eps - mu| = 2.
    assert auto_wmax(evals, 5.0, 0.0) == pytest.approx(3.0 * (2.0 + 0.0))
    # interaction scale adds on top of the spectral half-range.
    assert auto_wmax(evals, 5.0, 4.0) == pytest.approx(3.0 * (2.0 + 4.0))
    # a non-default factor is honoured.
    assert auto_wmax(evals, 5.0, 1.0, factor=2.0) == pytest.approx(2.0 * (2.0 + 1.0))


def test_auto_wmax_is_mu_aware_not_max_abs_eps():
    """An on-site offset that shifts the band WITHOUT widening it must not
    leak in (the pre-#57 max|eps| form double-counts it)."""
    from hwave.solver.ir_axis import auto_wmax
    evals = np.array([3.0, 5.0, 7.0])
    mu_aware = auto_wmax(evals, 5.0, 0.0)          # 3*(2+0) = 6
    naive = 3.0 * (2.0 * float(np.abs(evals).max()))  # 3*(2*7) = 42
    assert mu_aware == pytest.approx(6.0)
    assert mu_aware < naive


def test_auto_wmax_rejects_nonpositive_or_nonfinite():
    from hwave.solver.ir_axis import auto_wmax
    # zero band and zero interaction -> wmax = 0, not usable
    with pytest.raises(ValueError, match="ir_wmax"):
        auto_wmax(np.array([5.0, 5.0]), 5.0, 0.0)
    # non-finite input propagates as an actionable error, not a bare nan
    with pytest.raises(ValueError, match="ir_wmax"):
        auto_wmax(np.array([np.inf, 0.0]), 0.0, 1.0)


def test_auto_wmax_param_hint_appears_in_message():
    from hwave.solver.ir_axis import auto_wmax
    with pytest.raises(ValueError, match=r"\[eliashberg\]"):
        auto_wmax(np.array([0.0, 0.0]), 0.0, 0.0, param_hint="[eliashberg] ir_wmax")
    with pytest.raises(ValueError, match=r"\[mode\.param\]"):
        auto_wmax(np.array([0.0, 0.0]), 0.0, 0.0, param_hint="[mode.param] ir_wmax")


def _gap_like(freq_n, beta):
    """A frequency-independent part plus two poles."""
    iw = 1j * freq_n * np.pi / beta
    return 0.7 + 1.3 / (iw - 0.9) - 0.4 / (iw + 2.1)


def test_nodes_to_uniform_with_constant():
    """A frequency-independent part is outside the span of the basis: the
    plain expansion is right at the nodes only, this one everywhere."""
    beta, nmat = 10.0, 512
    ax = _axis("F", beta=beta)
    n = 2 * np.arange(nmat) + 1 - nmat
    nodes = np.stack([_gap_like(ax.freq_n, beta), np.ones(ax.n_freq)])
    want = np.stack([_gap_like(n, beta), np.ones(nmat)])
    got = ax.nodes_to_uniform_with_constant(nodes, nmat)
    assert np.abs(got - want).max() < 1e-5
    plain = ax.eval_to_uniform(ax.fit_from_freq(nodes), nmat)
    assert np.abs(plain - want).max() > 1e-2
    # reversal of the nodes is reversal of the grid
    np.testing.assert_allclose(
        ax.nodes_to_uniform_with_constant(nodes[:, ::-1], nmat), got[:, ::-1],
        rtol=0, atol=1e-13)


def _poles(freq_n, beta, energies, weights):
    iw = 1j * np.asarray(freq_n) * np.pi / beta
    return (weights[:, None] / (iw - energies[:, None])).sum(axis=0)


@pytest.mark.parametrize("eps", [1e-4, 1e-8, 1e-12, 1e-14])
@pytest.mark.parametrize("beta_wmax", [10.0, 100.0, 1000.0])
def test_constant_and_retarded_part_between_the_nodes(beta_wmax, eps, caplog):
    """A complex constant of any size with a retarded part that is even, odd
    or neither in frequency, against the function itself. 1e-14 is the cutoff
    of the pseudoinverse."""
    from hwave.solver.ir_axis import IRAxis
    beta = 20.0
    ax = IRAxis(beta=beta, wmax=beta_wmax / beta, eps=eps, statistics="F")
    nmat = max(256, 4 * int(beta_wmax))
    grid = 2 * np.arange(nmat) + 1 - nmat
    n = np.concatenate([ax.freq_n, grid])
    rng = np.random.default_rng(7)
    energies = rng.uniform(-0.95, 0.95, 6) * ax.wmax
    weights = rng.normal(size=6) + 1j * rng.normal(size=6)
    f, back = (_poles(sign * n, beta, energies, weights) for sign in (1, -1))
    rows = []
    for part in (f, f + back, f - back):
        part = part / np.abs(part).max()
        rows += [part + c for c in (0.0, 1e-3, 0.7 - 0.4j, 30j)]
    rows = np.array(rows)
    rows /= np.abs(rows).max(axis=1)[:, None]
    nodes, want = rows[:, :ax.n_freq], rows[:, ax.n_freq:]
    with caplog.at_level("WARNING", logger="qlms"):
        got = ax.nodes_to_uniform_with_constant(nodes, nmat, label="test")
    assert not caplog.records
    assert np.abs(got - want).max() < 50 * eps + 1e-12
    inside = np.abs(ax.freq_n) < nmat
    at = (ax.freq_n[inside] + nmat - 1) // 2
    assert np.abs(got[:, at] - nodes[:, inside]).max() < 1e-11
    np.testing.assert_allclose(
        ax.nodes_to_uniform_with_constant(nodes[:, ::-1], nmat), got[:, ::-1],
        rtol=0, atol=1e-11)


def test_undecayed_coefficients_are_reported(caplog):
    """Weight beyond wmax: right at the nodes, wrong between them."""
    from hwave.solver.ir_axis import IRAxis
    beta, nmat = 20.0, 256
    ax = IRAxis(beta=beta, wmax=2.0, eps=1e-8, statistics="F")
    n = np.concatenate([ax.freq_n, 2 * np.arange(nmat) + 1 - nmat])
    f = 0.7 + _poles(n, beta, np.array([8.0, -6.0]), np.array([1.0, 0.5]))
    with caplog.at_level("WARNING", logger="qlms"):
        got = ax.nodes_to_uniform_with_constant(f[:ax.n_freq], nmat)
        assert not caplog.records               # only on request
        ax.nodes_to_uniform_with_constant(f[:ax.n_freq], nmat, label="gap")
    assert "gap: its IR coefficients have not decayed" in caplog.text
    assert "Nmat" in caplog.text and "ir_wmax" in caplog.text
    assert np.abs(got - f[ax.n_freq:]).max() > 1e-3 * np.abs(f).max()


def test_small_undecayed_part_is_not_reported(caplog):
    """Below 1 %, the size a finite Nmat leaves in ordinary runs, no warning."""
    from hwave.solver.ir_axis import IRAxis
    ax = IRAxis(beta=20.0, wmax=2.0, eps=1e-8, statistics="F")
    f = 0.7 + _poles(ax.freq_n, 20.0, np.array([0.8]), np.array([1.0]))
    jitter = np.where(np.arange(ax.n_freq) % 2, 1.0, -1.0) * np.abs(f).max()
    for size, reported in ((1e-3, False), (0.3, True)):
        caplog.clear()
        with caplog.at_level("WARNING", logger="qlms"):
            ax.nodes_to_uniform_with_constant(f + size * jitter, 64, label="gap")
        assert bool(caplog.records) == reported, size


@pytest.mark.parametrize("statistics", ["F", "B"])
def test_uniform_grid_beyond_the_tail_start(statistics):
    """pylibsparseir before 0.10.0 has wrong basis functions from
    |n| = 40 beta wmax on: they are refused, never used."""
    from hwave.solver.ir_axis import UHAT_TAIL_START
    beta, wmax, nmat = 2.0, 3.0, 1024
    ax = _axis(statistics, beta=beta, wmax=wmax)
    start = UHAT_TAIL_START * beta * wmax
    assert nmat > 4 * start
    n = 2 * np.arange(nmat) - nmat + (statistics == "F")
    iw = 1j * n * np.pi / beta
    values = 1.0 / (iw - 0.9) - 0.4 / (iw + 2.1)
    if not ax._uhat_tail_ok(start):
        with pytest.raises(ValueError, match="pylibsparseir>=0.10"):
            ax.fit_from_uniform(values, nmat)
        return
    back = ax.eval_to_uniform(ax.fit_from_uniform(values, nmat), nmat)
    assert np.abs(back - values).max() < 1e-7


@pytest.mark.parametrize("wrong", [(1, 2), (1,), (2,)])
def test_wrong_tail_of_the_basis_functions_is_refused(wrong, monkeypatch):
    """The refusal itself, whatever sparse-ir is installed. The faulty versions
    are wrong from the tail start on for l % 4 = 1 and 2; one of the two is
    enough."""
    from hwave.solver.ir_axis import UHAT_TAIL_START
    ax = _axis("F", beta=2.0, wmax=3.0)
    real, start = ax._basis, UHAT_TAIL_START * ax.beta * ax.wmax

    class Faulty:
        def __getattr__(self, name):
            return getattr(real, name)

        def uhat(self, n):
            n = np.asarray(n)
            out = np.array(real.uhat(n))
            for l0 in wrong:
                out[l0::4] *= np.where(np.abs(n) >= start, 300.0, 1.0)
            return out

    monkeypatch.setattr(ax, "_basis", Faulty())
    ax.uniform_matrices(200)                    # stays below the limit
    for call in (lambda: ax.uniform_matrices(1024),
                 lambda: ax.nodes_to_uniform_with_constant(
                     np.ones(ax.n_freq), 1024),
                 lambda: ax.eval_to_freq_points(np.ones(ax.L), np.array([999]))):
        with pytest.raises(ValueError, match="lower Nmat, or raise ir_wmax"):
            call()


@pytest.mark.parametrize("statistics", ["F", "B"])
@pytest.mark.parametrize("beta_wmax", [0.02, 0.05, 0.1, 1.0, 100.0])
def test_tail_check_on_both_sides_of_the_start(statistics, beta_wmax):
    """The two powers of 1/n are told apart, and a wrong one is noticed even
    when the start is so small that both probed frequencies lie beyond it."""
    from hwave.solver.ir_axis import IRAxis, UHAT_TAIL_START

    odd = 1 if statistics == "F" else 0

    class Basis:
        def __init__(self, powers):
            self.powers = np.array(powers)

        def uhat(self, n):
            return 1.0 / np.asarray(n, float) ** self.powers[:, None]

    ax = object.__new__(IRAxis)
    ax.statistics = statistics
    start = UHAT_TAIL_START * beta_wmax
    right = [2 - odd, 1 + odd, 2 - odd, 1 + odd]
    for L in (1, 2, 3, 4):
        ax.L, ax._basis = L, Basis(right[:L])
        assert ax._uhat_tail_ok(start)
        if L > 1:
            ax._basis = Basis((right[1:] + right[:1])[:L])
            assert not ax._uhat_tail_ok(start)
