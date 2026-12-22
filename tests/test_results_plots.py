"""Tests of the plots of ``hwave.results`` (the optional extra ``plot``).

Every expected value is independent of the code under test: hard-coded
mesh points, Cartesian lengths of a sheared lattice worked out by hand, the
analytic bands of a U = 0 run, and hard-coded rolled planes of synthetic
data whose values encode their own mesh point."""
import contextlib
import dataclasses
import functools
import importlib.abc
import math
import subprocess
import sys
import textwrap
import unittest
from importlib import metadata
from pathlib import Path
from unittest import mock

import numpy as np

import hwave.results as hr
from hwave.results import (
    Bands, FrequencyAxis, PairingGap, Problem, QGrid, ScanTable, SpinCharge,
    gap_symmetry, on_grid, order_parameters_from_density, q_path, read_bands,
    read_pairing_gap, read_spin_charge, read_uhfk_order_parameters,
    read_uhfr_order_parameters)
from hwave.results import chi
from tests.results_extras import need
from tests.results_fixtures import REPO, fixture

SQRT3 = math.sqrt(3.0)
PI = math.pi
SRC = str((REPO / "src").resolve())
U8_POSITIONS = np.array([(i % 4, i // 4, 0) for i in range(16)], dtype=float)


class _PyplotBlocker(importlib.abc.MetaPathFinder):
    def __init__(self):
        self.attempts = []

    def find_spec(self, name, path=None, target=None):
        if name == "matplotlib.pyplot" or name.startswith("matplotlib.pyplot."):
            self.attempts.append(name)
            raise ImportError("a plot function imported matplotlib.pyplot")
        return None


@contextlib.contextmanager
def _no_pyplot():
    """Run the block with ``matplotlib.pyplot`` removed from ``sys.modules``
    and its import refused; fail when it was imported or attempted."""
    blocker = _PyplotBlocker()
    with mock.patch.dict(sys.modules):
        sys.modules.pop("matplotlib.pyplot", None)
        sys.meta_path.insert(0, blocker)
        try:
            yield
        finally:
            sys.meta_path.remove(blocker)
        assert "matplotlib.pyplot" not in sys.modules, "matplotlib.pyplot imported"
        assert not blocker.attempts, "matplotlib.pyplot import attempted"


def _fft(n):
    """The signed FFT order of n points: 0, 1, ..., -1."""
    return [(i + n // 2) % n - n // 2 for i in range(n)]


def _mesh(shape):
    return np.array([(i, j, k) for i in _fft(shape[0]) for j in _fft(shape[1])
                     for k in _fft(shape[2])], dtype=np.int64)


def _code(index, shape):
    """The synthetic value of the mesh point ``index``: its digits."""
    ix, iy, iz = np.mod(index, np.array(shape)).T
    return 100 * iz + 10 * ix + iy


def make_bands(k_index, k_unit, energies, *, single_reservoir=False, mu=None):
    energies = np.asarray(energies, dtype=float)
    return Bands(
        k_index=np.asarray(k_index), k_unit=np.asarray(k_unit, dtype=float),
        k_cart=np.asarray(k_index) @ np.asarray(k_unit, dtype=float),
        energies=energies, sort_index=np.argsort(energies, axis=1, kind="stable"),
        eigenvectors=None, single_reservoir=single_reservoir, mu=mu, mu_groups=None,
        homo=None, lumo=None, gap=None, spin_orbital=False,
        source=Path("synthetic.npz"), meta={})


#: the reciprocal basis (rows b_i, a_i . b_j = 2 pi delta_ij) of the triangular
#: lattice in its 60-degree form a1 = (1, 0), a2 = (1/2, sqrt3/2)
SHEARED_B = np.array([[2 * PI, -2 * PI / SQRT3, 0.0],
                      [0.0, 4 * PI / SQRT3, 0.0],
                      [0.0, 0.0, 2 * PI]])


def sheared_bands(k_unit=None):
    shape = (6, 6, 1)
    index = _mesh(shape)[::-1]          # not the stored order of the reader
    code = _code(index, shape).astype(float)
    if k_unit is None:
        k_unit = SHEARED_B / np.array(shape)[:, None]
    # column 0 above column 1: the sorted band 0 is column 1 (the codes)
    return make_bands(index, k_unit, np.stack([code + 1000.0, code], axis=1))


def make_spin_charge(shape, *, imag=0.0, rng_order=True, unit=None, bad=None):
    """A SpinCharge on ``shape`` whose static totals are the codes of the q
    points (times ``1 + i imag``) and whose other frequency is -999.
    ``unit`` replaces the square unit; ``bad = (value, q)`` puts ``value``
    at the static q point ``q`` (integer mesh coordinates)."""
    index = _mesh(shape)
    if rng_order:
        index = index[np.random.default_rng(7).permutation(len(index))]
    code = _code(index, shape).astype(float)
    static = code * (1 + 1j * imag)
    if bad is not None:
        value, point = bad
        hit = np.all(np.mod(index, np.array(shape)) == np.mod(point, np.array(shape)),
                     axis=1)
        static[hit] = value
    total = np.stack([np.full(len(index), -999.0 + 0j), static])
    nq = len(index)
    freq = FrequencyAxis(statistics="boson", index=np.array([0, 1]), nmat=2, T=1.0,
                         values=np.array([-2 * PI, 0.0]), matsubara=np.array([-1, 0]),
                         static_position=1)
    fractional = (np.mod(index + np.array(shape) // 2, np.array(shape))
                  - np.array(shape) // 2) / np.array(shape)
    if unit is None:
        unit = 2 * PI * np.eye(3) / np.array(shape)[:, None]
    q = QGrid(index=index, unit=unit,
              shape=tuple(shape), fractional=fractional)
    zeros = np.zeros((2, nq, 1, 1), dtype=complex)
    return SpinCharge(chi_s=zeros, chi_c=zeros, chi_s_total=total, chi_c_total=-total,
                      su2_residual=None, convention="spin_up_row", freq=freq, q=q,
                      sources=(), meta={})


def _artists(ax):
    fig = ax.figure
    while hasattr(fig, "figure") and fig.figure is not fig:
        fig = fig.figure
    return (len(ax.lines), len(ax.collections), len(ax.images), len(ax.texts),
            len(ax.patches), len(fig.axes))


def _quadmesh(ax):
    from matplotlib.collections import QuadMesh
    meshes = [c for c in ax.collections if isinstance(c, QuadMesh)]
    assert len(meshes) == 1
    return meshes[0]


def _band_lines(ax):
    return [line for line in ax.lines if line.get_label() != "μ"]


def _of_type(ax, name):
    """The collections of ``ax`` whose class is exactly ``name``."""
    return [c for c in ax.collections if type(c).__name__ == name]


def _texts(ax):
    return [t.get_text() for t in ax.texts]


# ------------------------------------------------------- synthetic order data


def make_order(positions, spins, charge=None):
    """Order parameters of one orbital per site with spins ``S`` and charges
    ``n``: the Green slots ``rho[o, s, t] = <c^dag_s c_t>`` are
    ``[[n/2 + Sz, Sx + i Sy], [Sx - i Sy, n/2 - Sz]]`` (order.py)."""
    if charge is None:
        charge = [1.0] * len(spins)
    rho = np.array([[[n / 2 + sz, sx + 1j * sy], [sx - 1j * sy, n / 2 - sz]]
                    for (sx, sy, sz), n in zip(spins, charge)], dtype=complex)
    return order_parameters_from_density(
        rho, site_positions=np.array(positions, dtype=float))


# --------------------------------------------------------- synthetic gaps


def make_gap(array, *, freq=None, spin_orbital=False, converged=True, sources=()):
    """A :class:`PairingGap` of ``array`` (n, n, Nx, Ny, Nz[, nmat]); the
    array is used as given (not copied, not made read-only)."""
    array = np.asarray(array)
    return PairingGap(
        gap=array, k_fractional=tuple(np.arange(n) / n for n in array.shape[2:5]),
        freq=freq, pairing_type=None if spin_orbital else "singlet",
        channel_model="fermion_antisymmetric" if spin_orbital else "singlet",
        frequency="static" if freq is None else "dynamic",
        index_convention="spin_block" if spin_orbital else None,
        spin_orbital=spin_orbital, converged=converged, spin_weights=None,
        sz_report=None, sector_weights=None, frequency_parity_weights=None,
        pauli_leakage=None, eigenvalue=None, eigenvectors=None, parity_residual=None,
        provenance=None, sources=tuple(sources), meta={})


def fermion_axis(nmat, T):
    """The full fermionic grid of ``nmat`` frequencies (axes.py)."""
    index = np.arange(nmat, dtype=np.int64)
    return FrequencyAxis(statistics="fermion", index=index, nmat=nmat, T=T,
                         values=(2 * index + 1 - nmat) * PI * T,
                         matsubara=index - nmat // 2, static_position=None)


def phase_fixed(component):
    """``component`` (the whole gap array) times ``conj(ref) / |ref|``, ``ref``
    the first element in C order (an explicit loop over the flat elements) whose
    modulus is at least ``(1 - 1e-9)`` of the largest."""
    flat = [complex(v) for v in np.asarray(component).ravel()]
    top = max(abs(v) for v in flat)
    for value in flat:
        if abs(value) >= (1 - 1e-9) * top:
            ref = value
            break
    return np.asarray(component, dtype=complex) * (ref.conjugate() / abs(ref))


def _gap_array(ax, shape):
    """The drawn plane of the gap plot ``ax`` as ``[iy, ix]``."""
    return np.asarray(_quadmesh(ax).get_array()).reshape(shape[1], shape[0])


# ---------------------------------------------------------- synthetic scans


def make_table(columns, problems=(), meta=None):
    """A :class:`ScanTable` from ``[(name, type, values), ...]``."""
    arrays, types = {}, {}
    for name, type_, values in columns:
        types[name] = type_
        if type_ == "float":
            arrays[name] = np.array([np.nan if v is None else v for v in values],
                                    dtype=np.float64)
        else:
            array = np.empty(len(values), dtype=object)
            for i, value in enumerate(values):
                array[i] = value
            arrays[name] = array
    return ScanTable(names=tuple(c[0] for c in columns), columns=arrays, types=types,
                     problems=tuple(problems), undefined={}, meta=meta or {})


def scan_table(problems=()):
    return make_table([("T", "float", [0.3, 0.1, 0.2, None]),
                       ("lambda", "float", [0.5, 0.9, None, 0.1]),
                       ("n", "int", [1, None, 3, 4]),
                       ("m", "int", [None, None, None, None]),
                       ("mode", "str", ["RPA"] * 4),
                       ("ok", "bool", [True, False, True, True]),
                       ("q", "q", [(0.0, 0.0, 0.0)] * 4)], problems=problems)


def error_problem(row, column):
    return Problem(row=row, column=column, columns=(column,), kind="error",
                   severity="error", message="synthetic", exception=None)


class PlotCase(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        try:
            import matplotlib.figure
            from matplotlib.backends.backend_agg import FigureCanvasAgg
        except ImportError:
            return
        # warm-up: import what drawing needs, outside the pyplot guard
        fig = matplotlib.figure.Figure()
        ax = fig.add_subplot()
        ax.plot([0, 1], [0, 1], label="x")
        ax.axhline(0.5)
        ax.legend()
        mesh = ax.pcolormesh(np.arange(3), np.arange(3), np.ones((2, 2)))
        fig.colorbar(mesh, ax=ax)
        ax.text(0, 0, "χ")
        fig.subfigures(1, 2)[0].add_subplot()
        FigureCanvasAgg(fig).draw()

    def setUp(self):
        need(self, "plot")
        from matplotlib.figure import Figure
        for name in ("savefig", "show"):
            patcher = mock.patch.object(
                Figure, name, side_effect=AssertionError("Figure.{} called".format(name)))
            patcher.start()
            self.addCleanup(patcher.stop)

    def new_ax(self):
        from matplotlib.figure import Figure
        fig = Figure()
        return fig, fig.add_subplot()


class TestDisplayUnits(unittest.TestCase):

    def test_every_builtin_unit_has_a_display_form(self):
        # plot_scan labels a built-in column by its unit in display form: a
        # built-in unit without one would raise KeyError there
        from hwave.results._plots import _DISPLAY_UNITS
        from hwave.results._scan_export import _BUILTIN_UNITS
        units = {unit for unit, _ in _BUILTIN_UNITS.values()} - {None}
        self.assertTrue(units)
        self.assertEqual(sorted(units - set(_DISPLAY_UNITS)), [])


class TestMeshPath(unittest.TestCase):

    def test_mesh_path_points(self):
        m, frac = chi._mesh_path((8, 8, 1), [(0, 0, 0), (0.5, 0, 0), (0.5, 0.5, 0),
                                             (0, 0, 0)])
        self.assertEqual(m.dtype, np.int64)
        self.assertEqual(m.tolist(), [
            [0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0], [4, 0, 0], [4, 1, 0], [4, 2, 0],
            [4, 3, 0], [4, 4, 0], [3, 3, 0], [2, 2, 0], [1, 1, 0], [0, 0, 0]])
        np.testing.assert_array_equal(frac, m / np.array([8, 8, 1]))
        m, frac = chi._mesh_path((5, 5, 1), [(0, 0, 0), (0.4, 0, 0), (0.4, 0.4, 0)],
                                 noun="k")
        self.assertEqual(m.tolist(), [[0, 0, 0], [1, 0, 0], [2, 0, 0], [2, 1, 0],
                                      [2, 2, 0]])
        np.testing.assert_allclose(frac[-1], (0.4, 0.4, 0.0), rtol=0, atol=1e-15)
        # unwrapped: a corner outside the first zone is kept as given
        m, _ = chi._mesh_path((4, 4, 1), [(-0.5, 0, 0), (0.5, 0, 0)])
        self.assertEqual(m[:, 0].tolist(), [-2, -1, 0, 1, 2])
        with self.assertRaisesRegex(ValueError, r"^k = .* is not on the \(5, 5, 1\) mesh"):
            chi._mesh_path((5, 5, 1), [(0, 0, 0), (0.25, 0, 0)], noun="k")
        with self.assertRaisesRegex(ValueError, r"^q = "):
            chi._mesh_path((5, 5, 1), [(0, 0, 0), (0.25, 0, 0)])
        for corners, text in (([(0, 0, 0)], "a k path needs at least two corners"),
                              ([(0, 0, 0), (0, 0, 0)], "consecutive corners are equal"),
                              ([(0, 0), (0.4, 0)], "three fractional coordinates"),
                              ([(0, 0, 0), (np.nan, 0, 0)], "a k point needs three finite")):
            with self.subTest(corners=corners):
                with self.assertRaisesRegex(ValueError, text):
                    chi._mesh_path((5, 5, 1), corners, noun="k")

    def test_mesh_path_corner_rows(self):
        cases = [((8, 8, 1), [(0, 0, 0), (0.5, 0, 0), (0.5, 0.5, 0), (0, 0, 0)],
                  [0, 4, 8, 12]),
                 ((5, 5, 1), [(0, 0, 0), (0.4, 0, 0), (0.4, 0.4, 0)], [0, 2, 4]),
                 ((6, 6, 1), [(0, 0, 0), (0.5, 0, 0), (2 / 3, 1 / 3, 0), (0, 0, 0)],
                  [0, 3, 4, 6]),
                 ((4, 4, 2), [(-0.5, 0, 0), (0.5, 0, 0), (0.5, 0, 1)], [0, 4, 6]),
                 ((4, 4, 2), [(-0.5, 0, 0), (0.5, 0, 0.5), (0.5, 0, 1.5)], [0, 1, 3])]
        for shape, corners, rows in cases:
            with self.subTest(shape=shape):
                m, frac, got = chi._mesh_path(shape, corners, with_corners=True)
                self.assertEqual(got.tolist(), rows)
                np.testing.assert_array_equal(
                    m[got], np.round(np.array(corners) * np.array(shape)))
                m2, frac2 = chi._mesh_path(shape, corners)
                np.testing.assert_array_equal(m, m2)
                np.testing.assert_array_equal(frac, frac2)

    def test_q_path_uses_mesh_path(self):
        sc = read_spin_charge(fixture("rpa_1orb_reduced"))
        corners = [(0, 0, 0), (0.5, 0, 0), (0.5, 0.5, 0), (0, 0, 0), (-0.25, 0.75, 0)]
        path = q_path(sc, corners)
        m, frac = chi._mesh_path(sc.q.shape, corners)
        np.testing.assert_array_equal(path.fractional, frac)
        self.assertEqual(path.fractional[12].tolist(), [0, 0, 0])
        self.assertEqual(path.fractional[-1].tolist(), [-0.25, 0.75, 0])


class TestBands(PlotCase):

    def test_bands_sheared_lattice(self):
        bands = sheared_bands()
        corners = [(0, 0, 0), (0.5, 0, 0), (2 / 3, 1 / 3, 0), (0, 0, 0)]
        with _no_pyplot():
            fig = hr.plot_bands(bands, corners, labels=["Γ", "M", "K", "Γ"])
        ax = fig.axes[0]
        lines = _band_lines(ax)
        self.assertEqual(len(lines), 2)
        self.assertEqual(len(ax.lines), 2)          # no mu line
        # the points (0,0), (1,0), (2,0), (3,0), (4,2), (2,1), (0,0) of the mesh
        self.assertEqual(lines[0].get_ydata().tolist(), [0, 10, 20, 30, 42, 21, 0])
        self.assertEqual(lines[1].get_ydata().tolist(),
                         [1000, 1010, 1020, 1030, 1042, 1021, 1000])
        gm, mk, kg = 2 * PI / SQRT3, 2 * PI / 3, 4 * PI / 3
        np.testing.assert_allclose(ax.get_xticks(), [0, gm, gm + mk, gm + mk + kg],
                                   rtol=1e-12, atol=0)
        np.testing.assert_allclose(
            lines[0].get_xdata(),
            [0, gm / 3, 2 * gm / 3, gm, gm + mk, gm + mk + kg / 2, gm + mk + kg],
            rtol=1e-12, atol=0)
        self.assertEqual([t.get_text() for t in ax.get_xticklabels()],
                         ["Γ", "M", "K", "Γ"])
        # the default tick texts are the corner coordinates
        with _no_pyplot():
            fig = hr.plot_bands(bands, corners)
        self.assertEqual([t.get_text() for t in fig.axes[0].get_xticklabels()],
                         ["(0, 0, 0)", "(1/2, 0, 0)", "(2/3, 1/3, 0)", "(0, 0, 0)"])
        # the oracle tells a transposed k_unit apart
        fig = hr.plot_bands(sheared_bands(k_unit=bands.k_unit.T), corners)
        self.assertFalse(np.allclose(fig.axes[0].get_xticks(),
                                     [0, gm, gm + mk, gm + mk + kg], rtol=1e-6))

    def test_bands_u0_analytic(self):
        bands = read_bands(fixture("uhfk_u0_t005"))
        corners = [(0, 0, 0), (0.5, 0, 0), (0.5, 0.5, 0), (0, 0, 0), (-0.5, 0, 0)]
        points = [(0, 0), (1, 0), (1, 1), (0, 0), (-1, 0)]
        with _no_pyplot():
            fig = hr.plot_bands(bands, corners)
        ax = fig.axes[0]
        lines = _band_lines(ax)
        self.assertEqual(len(lines), 8)
        self.assertEqual(len(ax.lines), 8 + int(bands.single_reservoir))
        # the multiset at each folded point K = (m / 2) pi: the band energies
        # -2 (cos kx + cos ky) of t = -1 at the four k = K + pi g. On this
        # 2 x 2 fold the multiset is unchanged by the sign of t (the shift by
        # pi g negates the cosines) and by swapping x and y, so this checks
        # the reader-to-plot path at the folded points, the 2 pi factor (via
        # the ticks) and the sorting, not the sign of t or the axis order
        # (the sheared test covers the axis order)
        for j, (mx, my) in enumerate(points):
            expected = sorted(
                -2.0 * (math.cos(PI * (mx / 2 + gx)) + math.cos(PI * (my / 2 + gy)))
                for gx in (0, 1) for gy in (0, 1) for _spin in (0, 1))
            got = sorted(float(line.get_ydata()[j]) for line in lines)
            with self.subTest(point=(mx, my)):
                np.testing.assert_allclose(got, expected, rtol=0, atol=1e-10)
        # folded mesh 2 x 2 of the unit pi/2: steps pi/2, pi/2, pi/sqrt2, pi/2
        np.testing.assert_allclose(
            ax.get_xticks(), [0, PI / 2, PI, PI + PI / math.sqrt(2),
                              1.5 * PI + PI / math.sqrt(2)], rtol=1e-12, atol=0)

    def test_bands_mesh_shape(self):
        bands = sheared_bands()
        corners = [(0, 0, 0), (0.5, 0, 0)]
        inferred = hr.plot_bands(bands, corners).axes[0]
        given = hr.plot_bands(bands, corners, mesh_shape=(6, 6, 1)).axes[0]
        np.testing.assert_array_equal(inferred.lines[0].get_ydata(),
                                      given.lines[0].get_ydata())
        self.assertEqual(given.lines[0].get_ydata().tolist(), [0, 10, 20, 30])
        for shape in ((3, 3, 1), (6, 6, 2), (36, 1, 1)):
            with self.subTest(mesh_shape=shape):
                with self.assertRaisesRegex(ValueError, r"do not form the .* mesh; pass "
                                                        r"mesh_shape="):
                    hr.plot_bands(bands, corners, mesh_shape=shape)
        for shape in ((6, 6), (0, 6, 1), (6, -6, 1)):
            with self.subTest(mesh_shape=shape):
                with self.assertRaises(ValueError):
                    hr.plot_bands(bands, corners, mesh_shape=shape)
        for shape in ((True, 1, 1), (6.0, 6, 1), "661", 6):
            with self.subTest(mesh_shape=shape):
                with self.assertRaises(TypeError):
                    hr.plot_bands(bands, corners, mesh_shape=shape)
        index = np.array(bands.k_index)
        index[1] = index[0]
        dup = dataclasses.replace(bands, k_index=index)
        with self.assertRaisesRegex(ValueError, "do not form the"):
            hr.plot_bands(dup, corners)
        for name in ("k_unit", "energies"):
            for bad in (np.nan, np.inf):
                values = np.array(getattr(bands, name), dtype=float)
                values[0, 0] = bad
                with self.subTest(name=name, bad=bad):
                    with self.assertRaisesRegex(ValueError, "finite"):
                        hr.plot_bands(dataclasses.replace(bands, **{name: values}),
                                      corners)
        with self.assertRaisesRegex(ValueError, "one text per corner"):
            hr.plot_bands(bands, corners, labels=["Γ"])
        with self.assertRaisesRegex(ValueError, "k = "):
            hr.plot_bands(bands, [(0, 0, 0), (0.25, 0, 0)])
        with self.assertRaises(TypeError):
            hr.plot_bands(object(), corners)

    def test_bands_mu(self):
        bands = read_bands(fixture("uhfk_u2_l16"))
        self.assertTrue(bands.single_reservoir)
        corners = [(0, 0, 0), (0.5, 0, 0)]
        nd = bands.energies.shape[1]
        with _no_pyplot():
            fig = hr.plot_bands(bands, corners)
        ax = fig.axes[0]
        mu_lines = [line for line in ax.lines if line.get_label() == "μ"]
        self.assertEqual(len(mu_lines), 1)
        self.assertEqual(list(mu_lines[0].get_ydata()), [bands.mu, bands.mu])
        self.assertEqual(len(ax.lines), nd + 1)
        other = dataclasses.replace(bands, single_reservoir=False, mu=None,
                                    mu_groups={0: 0.1, 1: 0.2})
        with _no_pyplot():
            fig = hr.plot_bands(other, corners)
        self.assertEqual(len(fig.axes[0].lines), nd)
        self.assertFalse([line for line in fig.axes[0].lines if line.get_label() == "μ"])

    def test_bands_mu_not_finite(self):
        # a single-reservoir mu read from energy.dat may be NaN or inf: refused
        # before anything is drawn, the given axes untouched
        bands = sheared_bands()
        corners = [(0, 0, 0), (0.5, 0, 0)]
        for mu in (math.nan, math.inf, -math.inf):
            with self.subTest(mu=mu):
                fig, ax = self.new_ax()
                ax.plot([0, 1], [1, 0])
                before = _artists(ax)
                bad = dataclasses.replace(bands, single_reservoir=True, mu=mu)
                with _no_pyplot():
                    with self.assertRaisesRegex(
                            ValueError, "plot_bands: the chemical potential mu of "
                                        "these bands is not finite"):
                        hr.plot_bands(bad, corners, ax=ax)
                self.assertEqual(_artists(ax), before)
                self.assertEqual(len(fig.axes), 1)
        # a mu that is not drawn (mu groups) is not checked
        with _no_pyplot():
            hr.plot_bands(dataclasses.replace(bands, single_reservoir=False,
                                              mu=math.nan), corners)


class TestChi(PlotCase):

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.sc = read_spin_charge(fixture("rpa_1orb_reduced"))

    def test_chi_path(self):
        sc = self.sc
        corners = [(0, 0, 0), (0.5, 0, 0), (0.5, 0.5, 0), (0, 0, 0)]
        for channel, total in (("s", sc.chi_s_total), ("c", sc.chi_c_total)):
            with self.subTest(channel=channel):
                with _no_pyplot():
                    fig = hr.plot_chi_q(sc, corners=corners, labels=["Γ", "X", "M", "Γ"],
                                        channel=channel)
                ax = fig.axes[0]
                self.assertEqual(len(ax.lines), 1)
                expected = q_path(sc, corners, channel=channel).values.real
                np.testing.assert_array_equal(ax.lines[0].get_ydata(), expected)
                # the unit is 2 pi / 8 per axis: steps of pi / 4 along x and y
                np.testing.assert_allclose(ax.get_xticks(),
                                           [0, PI, 2 * PI, 2 * PI + math.sqrt(2) * PI],
                                           rtol=1e-12, atol=0)
                np.testing.assert_allclose(ax.lines[0].get_xdata()[:5],
                                           [0, PI / 4, PI / 2, 3 * PI / 4, PI],
                                           rtol=1e-12, atol=0)
                self.assertEqual([t.get_text() for t in ax.get_xticklabels()],
                                 ["Γ", "X", "M", "Γ"])
                self.assertIn("χ_" + channel, ax.get_ylabel())
                self.assertEqual(len(ax.texts), 0)       # Im is rounding noise

    def test_chi_plane(self):
        sc = self.sc
        st = sc.freq.static_position
        with _no_pyplot():
            fig = hr.plot_chi_q(sc)
        ax = fig.axes[0]
        mesh = _quadmesh(ax)
        expected = np.roll(on_grid(sc)[st, :, :, 0].real, (4, 4), (0, 1)).T
        np.testing.assert_array_equal(np.asarray(mesh.get_array()).reshape(8, 8),
                                      expected)
        edges = [-0.5625, -0.4375, -0.3125, -0.1875, -0.0625, 0.0625, 0.1875, 0.3125,
                 0.4375]
        coords = mesh.get_coordinates()
        np.testing.assert_array_equal(coords[0, :, 0], edges)
        np.testing.assert_array_equal(coords[:, 0, 1], edges)
        self.assertEqual(len(fig.axes), 2)
        label = fig.axes[1].get_ylabel()
        self.assertIn("χ_s", label)
        self.assertIn("spin_up_row", label)
        with _no_pyplot():
            fig = hr.plot_chi_q(sc, channel="c")
        self.assertIn("χ_c", fig.axes[1].get_ylabel())
        np.testing.assert_array_equal(
            np.asarray(_quadmesh(fig.axes[0]).get_array()).reshape(8, 8),
            np.roll(on_grid(sc, channel="c")[st, :, :, 0].real, (4, 4), (0, 1)).T)

    def test_chi_plane_odd_even(self):
        cases = {
            (3, 4, 1): ([[22, 2, 12], [23, 3, 13], [20, 0, 10], [21, 1, 11]],
                        [-0.5, -1 / 6, 1 / 6, 0.5],
                        [-0.625, -0.375, -0.125, 0.125, 0.375]),
            (5, 6, 1): ([[33, 43, 3, 13, 23], [34, 44, 4, 14, 24], [35, 45, 5, 15, 25],
                         [30, 40, 0, 10, 20], [31, 41, 1, 11, 21], [32, 42, 2, 12, 22]],
                        [-0.5, -0.3, -0.1, 0.1, 0.3, 0.5],
                        [-7 / 12, -5 / 12, -3 / 12, -1 / 12, 1 / 12, 3 / 12, 5 / 12]),
        }
        for shape, (array, xe, ye) in cases.items():
            with self.subTest(shape=shape):
                with _no_pyplot():
                    fig = hr.plot_chi_q(make_spin_charge(shape))
                mesh = _quadmesh(fig.axes[0])
                got = np.asarray(mesh.get_array()).reshape(shape[1], shape[0])
                np.testing.assert_array_equal(got, array)
                coords = mesh.get_coordinates()
                np.testing.assert_allclose(coords[0, :, 0], xe, rtol=0, atol=1e-15)
                np.testing.assert_allclose(coords[:, 0, 1], ye, rtol=0, atol=1e-15)
        # a second layer: kz = 1 is the codes plus 100
        with _no_pyplot():
            fig = hr.plot_chi_q(make_spin_charge((3, 4, 2)), kz=1)
        got = np.asarray(_quadmesh(fig.axes[0]).get_array()).reshape(4, 3)
        np.testing.assert_array_equal(got, np.array(cases[(3, 4, 1)][0]) + 100)
        self.assertEqual(fig.axes[0].get_title(), "q3 = -1/2")

    def chi_error_cases(self):
        sc = self.sc
        layered = make_spin_charge((4, 4, 2))
        nostatic = read_spin_charge(fixture("rpa_1orb_window_nostatic"))
        path = [(0, 0, 0), (0.5, 0, 0)]
        return [
            (ValueError, "channel must be", (sc,), {"channel": "x"}),
            (ValueError, r"kz = 1 is outside", (sc,), {"kz": 1}),
            (ValueError, r"kz = -1 is outside", (sc,), {"kz": -1}),
            (TypeError, "kz must be an int", (sc,), {"kz": True}),
            (TypeError, "kz must be an int", (sc,), {"kz": 0.0}),
            (ValueError, "labels= is used only with corners=", (sc,), {"labels": ["Γ"]}),
            (ValueError, "plot_chi_q needs the static frequency", (nostatic,), {}),
            (ValueError, "plot_chi_q needs the static frequency", (nostatic,),
             {"corners": path}),
            (ValueError, "kz= is used only without corners=", (layered,),
             {"corners": path, "kz": 1}),
            (ValueError, "one text per corner", (sc,), {"corners": path,
                                                        "labels": ["Γ"]}),
            (ValueError, r"q = .* is not on the", (sc,),
             {"corners": [(0, 0, 0), (0.1, 0, 0)]}),
            (ValueError, "at least two corners", (sc,), {"corners": [(0, 0, 0)]}),
            (TypeError, "SpinCharge", (object(),), {}),
            (ValueError, "not finite",
             (make_spin_charge((4, 4, 1), bad=(np.nan, (1, 0, 0))),), {}),
            (ValueError, "not finite",
             (make_spin_charge((4, 4, 1), bad=(np.inf, (1, 0, 0))),), {"corners": path}),
            (TypeError, "labels must be a list", (sc,), {"corners": path, "labels": "ΓX"}),
            (TypeError, "labels must be texts", (sc,), {"corners": path, "labels": [1, 2]}),
            (TypeError, "corners must be a sequence", (sc,), {"corners": "ΓX"}),
            (TypeError, "corners must be a sequence", (sc,), {"corners": 5}),
        ]

    def test_chi_errors(self):
        for exc, text, args, kwargs in self.chi_error_cases():
            with self.subTest(text=text, kwargs=kwargs):
                with self.assertRaisesRegex(exc, text):
                    hr.plot_chi_q(*args, **kwargs)
        self.assertIn("static frequency", str(self.chi_error(
            read_spin_charge(fixture("rpa_1orb_window_nostatic")))))

    def test_chi_missing_static_same_message(self):
        # with and without corners the error is plot_chi_q's own, with the
        # stored frequency positions
        nostatic = read_spin_charge(fixture("rpa_1orb_window_nostatic"))
        plane = str(self.chi_error(nostatic))
        path = str(self.chi_error(nostatic, corners=[(0, 0, 0), (0.5, 0, 0)]))
        self.assertTrue(plane.startswith("plot_chi_q needs the static frequency"),
                        plane)
        self.assertEqual(path, plane)

    def chi_error(self, sc, **kwargs):
        try:
            hr.plot_chi_q(sc, **kwargs)
        except ValueError as exc:
            return exc
        self.fail("no ValueError")

    def imag_notes(self, ratio):
        sc = make_spin_charge((4, 4, 1), imag=ratio)
        with _no_pyplot():
            path = hr.plot_chi_q(sc, corners=[(0, 0, 0), (0.5, 0, 0)]).axes[0]
            plane = hr.plot_chi_q(sc).axes[0]
        return ([t.get_text() for t in path.texts], [t.get_text() for t in plane.texts])

    def test_chi_imag_note_path(self):
        notes, _ = self.imag_notes(1e-6)
        self.assertEqual(notes, ["Im χ up to 1e-06 of max |Re χ| is not drawn"])
        notes, _ = self.imag_notes(1e-10)
        self.assertEqual(notes, [])
        # the threshold 1e-8 from both sides
        notes, _ = self.imag_notes(1.1e-8)
        self.assertEqual(notes, ["Im χ up to 1.1e-08 of max |Re χ| is not drawn"])
        notes, _ = self.imag_notes(9e-9)
        self.assertEqual(notes, [])

    def test_chi_imag_note_plane(self):
        _, notes = self.imag_notes(1e-6)
        self.assertEqual(notes, ["Im χ up to 1e-06 of max |Re χ| is not drawn"])
        _, notes = self.imag_notes(1e-10)
        self.assertEqual(notes, [])
        _, notes = self.imag_notes(1.1e-8)
        self.assertEqual(notes, ["Im χ up to 1.1e-08 of max |Re χ| is not drawn"])
        _, notes = self.imag_notes(9e-9)
        self.assertEqual(notes, [])

    def test_chi_path_sheared(self):
        shape = (6, 6, 1)
        sc = make_spin_charge(shape, unit=SHEARED_B / np.array(shape)[:, None])
        corners = [(0, 0, 0), (0.5, 0, 0), (2 / 3, 1 / 3, 0), (0, 0, 0)]
        with _no_pyplot():
            ax = hr.plot_chi_q(sc, corners=corners).axes[0]
        gm, mk, kg = 2 * PI / SQRT3, 2 * PI / 3, 4 * PI / 3
        np.testing.assert_allclose(ax.get_xticks(), [0, gm, gm + mk, gm + mk + kg],
                                   rtol=1e-12, atol=0)
        self.assertEqual(ax.lines[0].get_ydata().tolist(), [0, 10, 20, 30, 42, 21, 0])
        self.assertEqual([t.get_text() for t in ax.get_xticklabels()],
                         ["(0, 0, 0)", "(1/2, 0, 0)", "(2/3, 1/3, 0)", "(0, 0, 0)"])
        # the oracle tells a transposed unit apart
        other = make_spin_charge(shape, unit=(SHEARED_B / np.array(shape)[:, None]).T)
        ax = hr.plot_chi_q(other, corners=corners).axes[0]
        self.assertFalse(np.allclose(ax.get_xticks(), [0, gm, gm + mk, gm + mk + kg],
                                     rtol=1e-6))

    def test_chi_not_finite(self):
        path = [(0, 0, 0), (0.5, 0, 0)]
        for value in (np.nan, np.inf):
            with self.subTest(value=value):
                # on the path (q = (1/4, 0, 0)) and on the plane
                sc = make_spin_charge((4, 4, 1), bad=(value, (1, 0, 0)))
                text = (r"^plot_chi_q: the static chi_s_total is not finite at "
                        r"q = \(0.25, 0.0, 0.0\) \(position \d+\)$")
                with self.assertRaisesRegex(ValueError, text):
                    hr.plot_chi_q(sc, corners=path)
                with self.assertRaisesRegex(ValueError, text):
                    hr.plot_chi_q(sc)
                # only the drawn values count: off the path, another layer
                with _no_pyplot():
                    hr.plot_chi_q(sc, corners=[(0, 0, 0), (0, 0.5, 0)])
                layered = make_spin_charge((4, 4, 2), bad=(value, (1, 0, 1)))
                with _no_pyplot():
                    hr.plot_chi_q(layered)
                with self.assertRaisesRegex(ValueError, "not finite at q = "
                                                        r"\(0.25, 0.0, -0.5\)"):
                    hr.plot_chi_q(layered, kz=1)


class TestOrder(PlotCase):

    def quiver(self, ax):
        quivers = _of_type(ax, "Quiver")
        self.assertEqual(len(quivers), 1)
        return quivers[0]

    def test_order_generic_axis(self):
        op = read_uhfk_order_parameters(fixture("uhfk_fm_axis"))
        with _no_pyplot():
            fig = hr.plot_order(op)
        ax = fig.axes[0]
        sites = _of_type(ax, "PathCollection")
        self.assertEqual(len(sites), 1)
        np.testing.assert_array_equal(sites[0].get_offsets(), op.site_positions[:, :2])
        np.testing.assert_array_equal(sites[0].get_array(), op.charge)
        q = self.quiver(ax)
        # spins along (0.6, 0.2537, 0.7734): the plane of S^x and S^z
        np.testing.assert_array_equal(q.U, op.spin[:, 0])
        np.testing.assert_array_equal(q.V, op.spin[:, 2])
        np.testing.assert_array_equal(np.column_stack([q.X, q.Y]),
                                      op.site_positions[:, :2])
        self.assertEqual(_texts(ax), ["spins (S^x, S^z) in ħ; dropped S^y: max |S^y| = "
                                      "{:.3g}".format(np.max(np.abs(op.spin[:, 1])))])
        self.assertEqual(len(fig.axes), 2)
        self.assertEqual(fig.axes[1].get_ylabel(), "charge (e)")

    def test_order_dropped_maximum_over_sites(self):
        # the largest dropped |S^y| is on site 1, not site 0
        op = make_order([(0, 0, 0), (0.5, 0, 0)], [(0.5, 0.01, 0.4), (0.4, -0.05, 0.5)])
        with _no_pyplot():
            ax = hr.plot_order(op).axes[0]
        self.assertEqual(_texts(ax), ["spins (S^x, S^z) in ħ; dropped S^y: max |S^y| = "
                                      "0.05"])

    def test_order_quiver_scale(self):
        op = make_order([(0, 0, 0), (0.25, 0, 0)], [(0.5, 0, 0), (0, 0, 0.3)])
        with _no_pyplot():
            q = self.quiver(hr.plot_order(op).axes[0])
        np.testing.assert_array_equal(q.U, op.spin[:, 0])
        np.testing.assert_array_equal(q.V, op.spin[:, 2])
        np.testing.assert_allclose(op.spin, [[0.5, 0, 0], [0, 0, 0.3]], rtol=0,
                                   atol=1e-15)
        self.assertEqual((q.angles, q.scale_units), ("xy", "xy"))
        self.assertAlmostEqual(q.scale, 0.5 / (0.4 * 0.25), delta=1e-12)

    def test_order_quiver_scale_coincident_sites(self):
        # the first two sites project onto the same point: d_min is 0.5
        op = make_order([(0, 0, 0), (0, 0, 0.5), (0.5, 0, 0)],
                        [(0.5, 0, 0), (0.25, 0, 0), (0, 0, 0)])
        with _no_pyplot():
            q = self.quiver(hr.plot_order(op).axes[0])
        self.assertAlmostEqual(q.scale, 0.5 / (0.4 * 0.5), delta=1e-12)

    def test_order_quiver_scale_single_position(self):
        op = make_order([(0, 0, 0), (0, 0, 0.5)], [(0.5, 0, 0), (0.3, 0, 0)])
        with _no_pyplot():
            q = self.quiver(hr.plot_order(op).axes[0])
        self.assertAlmostEqual(q.scale, 0.5 / 0.4, delta=1e-12)

    def test_order_collinear(self):
        positions = [(0, 0, 0), (0.5, 0, 0)]
        # along y: the plane (y, z), the next axis after y
        op = make_order(positions, [(0, 0.2, 0), (0, -0.2, 0)])
        with _no_pyplot():
            ax = hr.plot_order(op).axes[0]
        q = self.quiver(ax)
        np.testing.assert_array_equal(q.U, op.spin[:, 1])
        np.testing.assert_array_equal(q.V, op.spin[:, 2])
        np.testing.assert_allclose(q.U, [0.2, -0.2], rtol=0, atol=1e-15)
        self.assertEqual(_texts(ax), ["spins (S^y, S^z) in ħ; dropped S^x: max |S^x| = 0"])
        # along z: the next axis is x, shown in the order (x, z)
        op = make_order(positions, [(0, 0, 0.2), (0, 0, -0.1)])
        with _no_pyplot():
            ax = hr.plot_order(op).axes[0]
        q = self.quiver(ax)
        np.testing.assert_array_equal(q.U, op.spin[:, 0])
        np.testing.assert_array_equal(q.V, op.spin[:, 2])
        np.testing.assert_allclose(q.V, [0.2, -0.1], rtol=0, atol=1e-15)
        self.assertEqual(_texts(ax), ["spins (S^x, S^z) in ħ; dropped S^y: max |S^y| = 0"])

    def test_order_zero_spin(self):
        for spins in ([(0, 0, 0), (0, 0, 0)], [(4e-11, 0, 0), (0, 0, -4e-11)]):
            with self.subTest(spins=spins):
                op = make_order([(0, 0, 0), (0.5, 0, 0)], spins, charge=[0.8, 1.2])
                with _no_pyplot():
                    fig = hr.plot_order(op)
                ax = fig.axes[0]
                self.assertEqual(_of_type(ax, "Quiver"), [])
                self.assertEqual(_texts(ax), ["no spin moment (all |S| ≤ 1e-10)"])
                sites = _of_type(ax, "PathCollection")
                self.assertEqual(len(sites), 1)
                self.assertEqual(sites[0].get_array().tolist(), [0.8, 1.2])

    def test_order_floor_of_the_reader(self):
        """The spins of a run without magnetic order are noise below the
        floor of its reader: no arrows. A lower floor draws them."""
        positions = [(0, 0, 0), (1, 0, 0)]
        rho = np.zeros((2, 2, 2))
        for i, m in enumerate((3e-6, -3e-6)):
            rho[i] = np.diag([0.5 + m, 0.5 - m])
        for floor, text, arrows in (
                (1e-5, "no spin moment (all |S| ≤ 1e-05)", 0), (1e-6, "spins (S^x", 1)):
            with self.subTest(floor=floor):
                op = hr.order_parameters_from_density(
                    rho, site_positions=positions, order_floor=floor)
                with _no_pyplot():
                    ax = hr.plot_order(op).axes[0]
                self.assertEqual(len(_of_type(ax, "Quiver")), arrows)
                self.assertTrue(_texts(ax)[0].startswith(text), _texts(ax))

    def test_order_floor_is_per_site(self):
        """The largest spin is compared with the floor, not the sum over the
        sites."""
        n = 8
        positions = [(i, 0, 0) for i in range(n)]
        for m, arrows in ((6e-6, 0), (1.1e-5, 1)):
            rho = np.array([np.diag([0.5 + s, 0.5 - s])
                            for s in m * (-1.0) ** np.arange(n)])
            op = hr.order_parameters_from_density(
                rho, site_positions=positions, order_floor=1e-5)
            with self.subTest(m=m), _no_pyplot():
                ax = hr.plot_order(op).axes[0]
                self.assertEqual(len(_of_type(ax, "Quiver")), arrows)

    def test_order_needs_positions(self):
        op = read_uhfr_order_parameters(fixture("uhfr_u8"))
        self.assertIsNone(op.site_positions)
        with self.assertRaisesRegex(
                ValueError, r"^plot_order needs site positions: pass site_positions= to "
                            r"read_uhfr_order_parameters or to "
                            r"order_parameters_from_density "
                            r"\(read_uhfk_order_parameters sets them from the Geometry "
                            r"file\)$"):
            hr.plot_order(op)
        op = read_uhfr_order_parameters(fixture("uhfr_u8"), site_positions=U8_POSITIONS)
        with _no_pyplot():
            ax = hr.plot_order(op).axes[0]
        np.testing.assert_array_equal(_of_type(ax, "PathCollection")[0].get_offsets(),
                                      U8_POSITIONS[:, :2])
        # unit spacing of the 4 x 4 positions
        q = self.quiver(ax)
        n_max = max(math.hypot(u, v) for u, v in zip(q.U, q.V))
        self.assertAlmostEqual(q.scale, n_max / 0.4, delta=1e-12 * n_max)

    @staticmethod
    def order_error_cases():
        good = make_order([(0, 0, 0), (0.5, 0, 0)], [(0.1, 0, 0), (0, 0, 0.1)])
        nan_pos = dataclasses.replace(good, site_positions=np.array(
            [[0, 0, 0], [np.nan, 0, 0]], dtype=float))
        inf_spin = dataclasses.replace(good, spin=np.array(
            [[0.1, 0, 0], [0, 0, np.inf]], dtype=float))
        nan_charge = dataclasses.replace(good, charge=np.array([1.0, np.nan]))
        return [
            (TypeError, "OrderParameters", (object(),), {}),
            (ValueError, "plot_order needs site positions",
             (dataclasses.replace(good, site_positions=None),), {}),
            (ValueError, "not finite", (nan_pos,), {}),
            (ValueError, "not finite", (inf_spin,), {}),
            (ValueError, "not finite", (nan_charge,), {}),
        ]

    def test_order_errors(self):
        for exc, text, args, kwargs in self.order_error_cases():
            with self.subTest(text=text):
                with self.assertRaisesRegex(exc, text):
                    hr.plot_order(*args, **kwargs)


@functools.lru_cache(maxsize=None)
def _gap_fixtures():
    """The static (C4v B1) and dynamic gaps of the fixtures and their
    symmetries, read once."""
    return (read_pairing_gap(fixture("sc_1orb_dwave")),
            gap_symmetry(fixture("sc_1orb_dwave"), point_group="C4v"),
            read_pairing_gap(fixture("flex_1orb_dynamic")),
            gap_symmetry(fixture("flex_1orb_dynamic"), point_group="C4v"))


class TestGap(PlotCase):

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.static, cls.static_sym, cls.dynamic, cls.dynamic_sym = _gap_fixtures()

    def test_gap_static_symmetry(self):
        gap, sym = self.static, self.static_sym
        with _no_pyplot():
            fig = hr.plot_gap(gap, symmetry=sym)
        ax = fig.axes[0]
        expected = np.roll(phase_fixed(gap.gap)[0, 0, :, :, 0].real, (4, 4), (0, 1)).T
        np.testing.assert_allclose(_gap_array(ax, (8, 8)), expected, rtol=0,
                                   atol=1e-14 * np.max(np.abs(expected)))
        title = ax.get_title()
        self.assertIn("Δ_{0,0}", title)
        self.assertIn("B1 (d_{x²−y²}) weight " + "{:.3f}".format(sym.weights["B1"])
                      + ", C4v", title)
        self.assertNotIn("all stored frequencies", title)
        self.assertNotIn("not converged", title)
        self.assertEqual(len(fig.axes), 2)
        self.assertEqual(fig.axes[1].get_ylabel(), "Re Δ")
        edges = (np.arange(9) - 4.5) / 8
        coords = _quadmesh(ax).get_coordinates()
        np.testing.assert_array_equal(coords[0, :, 0], edges)
        np.testing.assert_array_equal(coords[:, 0, 1], edges)
        # without symmetry: no symmetry text
        with _no_pyplot():
            ax = hr.plot_gap(gap).axes[0]
        self.assertNotIn("C4v", ax.get_title())
        # not converged
        with _no_pyplot():
            ax = hr.plot_gap(dataclasses.replace(gap, converged=False)).axes[0]
        self.assertIn("Δ_{0,0}, not converged", ax.get_title())

    def tie_gap(self, later_larger):
        c = 0.3 + 0.4j
        d = np.zeros((1, 1, 4, 4, 1), dtype=complex)
        d[0, 0, 1, 1, 0] = 0.1j
        d[0, 0, 3, 2, 0] = -0.2
        if later_larger:
            d[0, 0, 0, 2, 0] = c
            d[0, 0, 2, 0, 0] = -c * (1 + 2.0 ** -52)
        else:
            d[0, 0, 0, 2, 0] = c * (1 + 2.0 ** -52)
            d[0, 0, 2, 0, 0] = -c
        return d

    def test_gap_phase_ties(self):
        # the reference D[0, 2] (flat index 2), times conj(c) / |c| = 0.6 - 0.8i:
        # D[0, 2] -> 0.5, D[2, 0] -> -0.5, D[1, 1] = 0.1i -> 0.08 + 0.06i,
        # D[3, 2] = -0.2 -> -0.12 + 0.16i; rolled by (2, 2) and transposed
        # drawn as [jy, jx] with j = i + 2 mod 4: D[ix, iy] lands at [iy + 2, ix + 2]
        expected = np.zeros((4, 4))
        expected[0, 2] = 0.5
        expected[2, 0] = -0.5
        expected[3, 3] = 0.08
        expected[0, 1] = -0.12
        for later_larger in (True, False):
            with self.subTest(later_larger=later_larger):
                d = self.tie_gap(later_larger)
                self.assertEqual(int(np.argmax(np.abs(d[0, 0]).ravel())),
                                 8 if later_larger else 2)
                with _no_pyplot():
                    ax = hr.plot_gap(make_gap(d)).axes[0]
                np.testing.assert_allclose(_gap_array(ax, (4, 4)), expected, rtol=0,
                                           atol=1e-15)
                with _no_pyplot():
                    ax = hr.plot_gap(make_gap(d * np.exp(0.7j))).axes[0]
                np.testing.assert_allclose(_gap_array(ax, (4, 4)), expected, rtol=0,
                                           atol=1e-12)
                with _no_pyplot():
                    ax = hr.plot_gap(make_gap(d), part="imag").axes[0]
                im = np.zeros((4, 4))
                im[3, 3] = 0.06
                im[0, 1] = 0.16
                np.testing.assert_allclose(_gap_array(ax, (4, 4)), im, rtol=0, atol=1e-15)

    def test_gap_source_unchanged(self):
        gap = self.static
        before = np.array(gap.gap)
        with _no_pyplot():
            hr.plot_gap(gap, part="real")
        np.testing.assert_array_equal(gap.gap, before)
        self.assertFalse(gap.gap.flags.writeable)
        # a writable synthetic array whose phase is not 1
        d = self.tie_gap(True) * np.exp(0.7j)
        before = d.copy()
        for part in ("real", "imag", "abs"):
            with _no_pyplot():
                hr.plot_gap(make_gap(d), part=part)
            np.testing.assert_array_equal(d, before)

    @staticmethod
    def gap_error_cases():
        n1 = make_gap(np.ones((1, 1, 4, 4, 1), dtype=complex))
        two = np.ones((2, 2, 4, 4, 1), dtype=complex)
        two[0, 0] = 0
        n2 = make_gap(two)
        nan = np.ones((1, 1, 4, 4, 1), dtype=complex)
        nan[0, 0, 1, 2, 0] = np.nan
        inf = np.ones((2, 2, 4, 4, 1), dtype=complex)
        inf[1, 0, 3, 0, 0] = np.inf
        static, sym, dynamic, dynamic_sym = _gap_fixtures()
        other_sources = dataclasses.replace(sym, sources=(Path("/elsewhere/gap.dat"),))
        return [
            (TypeError, "PairingGap", (object(),), {}),
            (ValueError, r"the gap component \(0, 0\) is zero", (n2,), {"pair": (0, 0)}),
            (ValueError, "part must be", (n1,), {"part": "phase"}),
            (ValueError, r"kz = 1 is outside", (n1,), {"kz": 1}),
            (ValueError, r"kz = -1 is outside", (n1,), {"kz": -1}),
            (TypeError, "kz must be an int", (n1,), {"kz": True}),
            (ValueError, "static", (n1,), {"matsubara": 1}),
            (TypeError, "matsubara must be an int", (n1,), {"matsubara": True}),
            (TypeError, "matsubara must be an int", (n1,), {"matsubara": 0.0}),
            (ValueError, r"pair = \(0, 1\) is outside", (n1,), {"pair": (0, 1)}),
            (TypeError, "pair must be two ints", (n1,), {"pair": (True, 0)}),
            (TypeError, "pair must be two ints", (n1,), {"pair": "00"}),
            (TypeError, "pair must be two ints", (n1,), {"pair": (0,)}),
            (ValueError, r"plot_gap needs pair=\(A, B\) for a gap with n = 2 orbitals "
                         r"\(spin-block index A = spin \* norb_phys \+ orb in "
                         r"spin-orbital runs\)", (n2,), {}),
            (ValueError, "the symmetry belongs to another gap", (static,),
             {"symmetry": dynamic_sym}),
            (ValueError, "the symmetry belongs to another gap", (static,),
             {"symmetry": other_sources}),
            (TypeError, "GapSymmetry", (static,), {"symmetry": "B1"}),
            (ValueError, r"the gap component \(0, 0\) has non-finite values",
             (make_gap(nan),), {}),
            (ValueError, r"the gap component \(1, 0\) has non-finite values",
             (make_gap(inf),), {"pair": (1, 0)}),
            (ValueError, r"the gap has non-finite values in component \(1, 0\)",
             (make_gap(inf),), {"pair": (0, 1)}),
            (ValueError, r"matsubara = 16 is not stored", (dynamic,),
             {"matsubara": 16}),
        ]

    def test_gap_errors(self):
        for exc, text, args, kwargs in self.gap_error_cases():
            with self.subTest(text=text, kwargs=kwargs):
                with self.assertRaisesRegex(exc, text):
                    hr.plot_gap(*args, **kwargs)
        # a synthetic gap (no sources) takes a symmetry of the same frequency
        with _no_pyplot():
            hr.plot_gap(make_gap(np.ones((1, 1, 8, 8, 1))), symmetry=self.static_sym)

    def test_gap_dynamic(self):
        gap = self.dynamic
        nmat, T = gap.freq.nmat, gap.freq.T
        component = phase_fixed(gap.gap)[0, 0]
        shape = gap.gap.shape[2:4]
        for m, position, omega in ((0, nmat // 2, PI * T), (-1, nmat // 2 - 1, -PI * T)):
            with self.subTest(matsubara=m):
                with _no_pyplot():
                    ax = (hr.plot_gap(gap) if m == 0 else
                          hr.plot_gap(gap, matsubara=m)).axes[0]
                expected = np.roll(component[:, :, 0, position].real,
                                   (shape[0] // 2, shape[1] // 2), (0, 1)).T
                np.testing.assert_allclose(_gap_array(ax, shape), expected, rtol=0,
                                           atol=1e-14 * np.max(np.abs(component)))
                self.assertIn("ω_m = (2m+1)πT = {:.6g} (m = {})".format(omega, m),
                              ax.get_title())
                self.assertNotIn("iω", ax.get_title())
        text = r"matsubara = {} is not stored \(stored: {} to {}\)"
        for m in (nmat // 2, -nmat // 2 - 1):
            with self.subTest(matsubara=m):
                with self.assertRaisesRegex(ValueError, text.format(
                        m, -(nmat // 2), nmat // 2 - 1)):
                    hr.plot_gap(gap, matsubara=m)
        with _no_pyplot():
            ax = hr.plot_gap(gap, symmetry=self.dynamic_sym).axes[0]
        self.assertIn(" (all stored frequencies)", ax.get_title())
        self.assertIn("C4v", ax.get_title())

    def test_gap_dynamic_by_matsubara_integer(self):
        # four frequencies m = -2, -1, 0, 1 whose gap is the constant j + 1 at
        # position j: matsubara=0 is position 2 (value 3), not position 0
        d = np.empty((1, 1, 2, 2, 1, 4), dtype=complex)
        for j in range(4):
            d[..., j] = j + 1
        gap = make_gap(d, freq=fermion_axis(4, 0.1))
        for m, value in ((0, 3), (-2, 1), (1, 4)):
            with _no_pyplot():
                ax = hr.plot_gap(gap, matsubara=m).axes[0]
            np.testing.assert_array_equal(_gap_array(ax, (2, 2)), np.full((2, 2), value))
            self.assertIn("(m = {})".format(m), ax.get_title())
        with self.assertRaisesRegex(ValueError, r"stored: -2 to 1"):
            hr.plot_gap(gap, matsubara=2)

    def test_gap_pair_spin_block(self):
        # norb_phys = 2, A = spin * 2 + orb; component (A, B) is 10 A + B
        d = np.empty((4, 4, 2, 2, 1), dtype=complex)
        for a in range(4):
            for b in range(4):
                d[a, b] = 10 * a + b
        d[0, 0] = 1
        gap = make_gap(d, spin_orbital=True)
        cases = (((0, 2), 2, "Δ_{(0,↑),(0,↓)}"), ((1, 3), 13, "Δ_{(1,↑),(1,↓)}"),
                 ((2, 1), 21, "Δ_{(0,↓),(1,↑)}"), ((3, 0), 30, "Δ_{(1,↓),(0,↑)}"))
        for pair, value, name in cases:
            with self.subTest(pair=pair):
                with _no_pyplot():
                    ax = hr.plot_gap(gap, pair=pair).axes[0]
                np.testing.assert_array_equal(_gap_array(ax, (2, 2)),
                                              np.full((2, 2), value))
                self.assertIn(name, ax.get_title())
        with self.assertRaisesRegex(ValueError, r"pair = \(0, 4\) is outside"):
            hr.plot_gap(gap, pair=(0, 4))
        # a gap that is not spin-orbital names the orbitals
        with _no_pyplot():
            ax = hr.plot_gap(make_gap(d), pair=(0, 2)).axes[0]
        self.assertIn("Δ_{0,2}", ax.get_title())

    def test_gap_global_phase_s_pm(self):
        # two orbitals, s+-: Delta_00 = +1 (its largest 1.2 at k = 0), Delta_11 =
        # -0.8, the whole gap times exp(0.7i). One phase for the whole gap keeps
        # the opposite signs; a phase per component would make both positive.
        d = np.zeros((2, 2, 2, 2, 1), dtype=complex)
        d[0, 0] = 1.0
        d[0, 0, 0, 0, 0] = 1.2
        d[1, 1] = -0.8
        gap = make_gap(d * np.exp(0.7j))
        with _no_pyplot():
            ax00 = hr.plot_gap(gap, pair=(0, 0)).axes[0]
            ax11 = hr.plot_gap(gap, pair=(1, 1)).axes[0]
        # rolled by (1, 1): k = 0 is drawn at [1, 1]
        np.testing.assert_allclose(_gap_array(ax00, (2, 2)), [[1.0, 1.0], [1.0, 1.2]],
                                   rtol=0, atol=1e-12)
        np.testing.assert_allclose(_gap_array(ax11, (2, 2)), np.full((2, 2), -0.8),
                                   rtol=0, atol=1e-12)
        # the reference is chosen over every component: the largest is in (1, 1)
        d[1, 1] = -2.0
        with _no_pyplot():
            ax00 = hr.plot_gap(make_gap(d * np.exp(0.7j)), pair=(0, 0)).axes[0]
        np.testing.assert_allclose(_gap_array(ax00, (2, 2)), [[-1.0, -1.0], [-1.0, -1.2]],
                                   rtol=0, atol=1e-12)

    def test_gap_global_phase_across_slices(self):
        # Nz = 3 layers of the constants 1, -3, 2 (times exp(0.4i)): the reference
        # is in layer kz = 1, so every layer is drawn times -1; a reference
        # per drawn layer would draw 1, 3, 2
        d = np.empty((1, 1, 2, 2, 3), dtype=complex)
        for kz, value in enumerate((1.0, -3.0, 2.0)):
            d[..., kz] = value
        gap = make_gap(d * np.exp(0.4j))
        for kz, value, k3 in ((0, -1.0, None), (1, 3.0, "k3 = 1/3"),
                              (2, -2.0, "k3 = -1/3")):
            with self.subTest(kz=kz):
                with _no_pyplot():
                    ax = hr.plot_gap(gap, kz=kz).axes[0]
                np.testing.assert_allclose(_gap_array(ax, (2, 2)), np.full((2, 2), value),
                                           rtol=0, atol=1e-12)
                lines = ax.get_title().split("\n")
                if k3 is None:
                    self.assertIn("k3 = 0", lines)
                else:
                    self.assertIn(k3, lines)
        # dynamic: the largest |Delta| (-2) is at m = -1; m = 0 (the constant 1)
        # is drawn times -1
        d = np.empty((1, 1, 2, 2, 1, 2), dtype=complex)
        d[..., 0] = -2.0
        d[..., 1] = 1.0
        gap = make_gap(d * np.exp(1.1j), freq=fermion_axis(2, 0.1))
        with _no_pyplot():
            ax = hr.plot_gap(gap).axes[0]
        np.testing.assert_allclose(_gap_array(ax, (2, 2)), np.full((2, 2), -1.0),
                                   rtol=0, atol=1e-12)
        self.assertNotIn("k3", ax.get_title())

    @staticmethod
    def part_notes(ratio, part):
        """The notes of ``plot_gap(part=part, kz=1)`` for a gap whose layer
        kz = 0 holds the reference 1 (real and positive, so the global phase
        factor is 1) and whose drawn layer kz = 1 is ``0.5`` except one
        element ``0.5 + 0.5i ratio`` (``part="real"``), or ``0.5i`` except
        one element ``0.5i + 0.5 ratio`` (``part="imag"``)."""
        d = np.zeros((1, 1, 4, 4, 2), dtype=complex)
        d[..., 0] = 0.25
        d[0, 0, 0, 0, 0] = 1.0
        if part == "real":
            d[..., 1] = 0.5
            d[0, 0, 2, 1, 1] += 0.5j * ratio
        else:
            d[..., 1] = 0.5j
            d[0, 0, 2, 1, 1] += 0.5 * ratio
        with _no_pyplot():
            ax = hr.plot_gap(make_gap(d), kz=1, part=part).axes[0]
        return _texts(ax)

    def test_gap_part_notes(self):
        # the rule of plot_chi_q over the drawn plane after the global phase:
        # a note when the part not drawn exceeds 1e-8 of the largest drawn one
        for part, text in (("real", "Im Δ up to {} of max |Re Δ| is not drawn"),
                           ("imag", "Re Δ up to {} of max |Im Δ| is not drawn")):
            with self.subTest(part=part):
                self.assertEqual(self.part_notes(1e-6, part), [text.format("1e-06")])
                self.assertEqual(self.part_notes(1.1e-8, part), [text.format("1.1e-08")])
                self.assertEqual(self.part_notes(9e-9, part), [])
                self.assertEqual(self.part_notes(0.0, part), [])
        # the plane, not the whole gap: a large imaginary part in another layer
        # gives no note
        d = np.ones((1, 1, 2, 2, 2), dtype=complex)
        d[..., 1] = 0.5j
        with _no_pyplot():
            self.assertEqual(_texts(hr.plot_gap(make_gap(d), kz=0).axes[0]), [])
            # the drawn real part of kz = 1 is zero: the note gives the largest
            # imaginary modulus, not an infinite ratio
            self.assertEqual(_texts(hr.plot_gap(make_gap(d), kz=1).axes[0]),
                             ["Re Δ is zero; Im Δ up to 0.5 is not drawn"])
            # "abs" draws everything: no note
            self.assertEqual(_texts(hr.plot_gap(make_gap(d), kz=1, part="abs").axes[0]),
                             [])

    def test_gap_index_convention_titles(self):
        d = np.ones((4, 4, 2, 2, 1), dtype=complex)
        gap = make_gap(d, spin_orbital=True)
        with _no_pyplot():
            ax = hr.plot_gap(gap, pair=(0, 2)).axes[0]
        self.assertIn("Δ_{(0,↑),(0,↓)}", ax.get_title())
        # spin-orbital without the spin-block convention: plain indices
        other = dataclasses.replace(gap, index_convention=None)
        with _no_pyplot():
            ax = hr.plot_gap(other, pair=(0, 2)).axes[0]
        self.assertIn("Δ_{0,2}", ax.get_title())
        self.assertNotIn("↑", ax.get_title())

    def test_gap_odd_mesh(self):
        # Nx = 3, Ny = 5: the value of (ix, iy) is 10 ix + iy, times a phase
        d = np.empty((1, 1, 3, 5, 1), dtype=complex)
        for ix in range(3):
            for iy in range(5):
                d[0, 0, ix, iy, 0] = (10 * ix + iy) * np.exp(0.3j)
        expected = [[23, 3, 13], [24, 4, 14], [20, 0, 10], [21, 1, 11], [22, 2, 12]]
        for part in ("real", "abs"):
            with self.subTest(part=part):
                with _no_pyplot():
                    ax = hr.plot_gap(make_gap(d), part=part).axes[0]
                np.testing.assert_allclose(_gap_array(ax, (3, 5)), expected, rtol=0,
                                           atol=1e-12)
        coords = _quadmesh(ax).get_coordinates()
        np.testing.assert_allclose(coords[0, :, 0], [-0.5, -1 / 6, 1 / 6, 0.5], rtol=0,
                                   atol=1e-15)
        np.testing.assert_allclose(coords[:, 0, 1], [-0.5, -0.3, -0.1, 0.1, 0.3, 0.5],
                                   rtol=0, atol=1e-15)
        self.assertEqual(ax.figure.axes[1].get_ylabel(), "|Δ|")
        with _no_pyplot():
            ax = hr.plot_gap(make_gap(d), part="imag").axes[0]
        np.testing.assert_allclose(_gap_array(ax, (3, 5)), np.zeros((5, 3)), rtol=0,
                                   atol=1e-12)
        self.assertEqual(ax.figure.axes[1].get_ylabel(), "Im Δ")


class TestScan(PlotCase):

    def test_scan_lines(self):
        table = scan_table()
        with _no_pyplot():
            fig = hr.plot_scan(table, "T", ["lambda", "n"])
        ax = fig.axes[0]
        self.assertEqual(len(ax.lines), 2)
        self.assertEqual(ax.lines[0].get_xdata().tolist(), [0.1, 0.3])
        self.assertEqual(ax.lines[0].get_ydata().tolist(), [0.9, 0.5])
        self.assertEqual(ax.lines[1].get_xdata().tolist(), [0.2, 0.3])
        self.assertEqual(ax.lines[1].get_ydata().tolist(), [3, 1])
        legend = ax.get_legend()
        self.assertIsNotNone(legend)
        self.assertEqual([t.get_text() for t in legend.get_texts()], ["lambda", "n"])
        self.assertEqual(ax.get_xlabel(), "T")
        self.assertEqual(ax.get_ylabel(), "lambda, n")
        self.assertEqual(len(ax.texts), 0)
        self.assertEqual(len(ax.collections), 0)
        # one name: no legend; ties in x keep the row order (stable sort)
        table = make_table([("k", "int", [2, 1, 2, 1]),
                            ("v", "float", [10.0, 20.0, 30.0, 40.0])])
        with _no_pyplot():
            ax = hr.plot_scan(table, "k", "v").axes[0]
        self.assertEqual(ax.lines[0].get_xdata().tolist(), [1, 1, 2, 2])
        self.assertEqual(ax.lines[0].get_ydata().tolist(), [20, 40, 10, 30])
        self.assertIsNone(ax.get_legend())

    def test_scan_labels_builtin_units(self):
        columns = [("T", "float", [0.1, 0.2]), ("mu", "float", [0.5, 0.6]),
                   ("m_uniform", "float", [0.0, 0.1]), ("lambda", "float", [0.3, 0.4])]
        builtin = make_table(columns, meta={"builtin_columns": ("mu", "m_uniform",
                                                                "lambda")})
        with _no_pyplot():
            ax = hr.plot_scan(builtin, "T", ["mu", "m_uniform", "lambda"]).axes[0]
        self.assertEqual(ax.get_xlabel(), "T")
        self.assertEqual(ax.get_ylabel(), "mu (energy), m_uniform (ħ), lambda")
        self.assertEqual([t.get_text() for t in ax.get_legend().get_texts()],
                         ["mu (energy)", "m_uniform (ħ)", "lambda"])
        with _no_pyplot():
            ax = hr.plot_scan(builtin, "mu", "m_uniform").axes[0]
        self.assertEqual((ax.get_xlabel(), ax.get_ylabel()), ("mu (energy)",
                                                              "m_uniform (ħ)"))
        # the same names without builtin_columns: no unit
        with _no_pyplot():
            ax = hr.plot_scan(make_table(columns), "mu", "m_uniform").axes[0]
        self.assertEqual((ax.get_xlabel(), ax.get_ylabel()), ("mu", "m_uniform"))

    def test_scan_error_rows(self):
        table = scan_table(problems=[
            error_problem(0, "n"),
            Problem(row=1, column="n", columns=("n",), kind="not_converged",
                    severity="warning", message="w", exception=None),
            Problem(row=None, column=None, columns=(), kind="error", severity="error",
                    message="table", exception=None)])
        with _no_pyplot():
            ax = hr.plot_scan(table, "T", ["lambda", "n"]).axes[0]
        marks = _of_type(ax, "PathCollection")
        self.assertEqual(len(marks), 1)
        self.assertEqual(np.asarray(marks[0].get_offsets()).tolist(),
                         [[0.3, 0.5], [0.3, 1.0]])
        self.assertEqual(marks[0].get_label(), "row with an error")
        self.assertIn("row with an error",
                      [t.get_text() for t in ax.get_legend().get_texts()])

    def test_scan_error_rows_one_column(self):
        # one y column with marked rows: the legend tells the crosses apart
        table = scan_table(problems=[error_problem(0, "lambda")])
        with _no_pyplot():
            ax = hr.plot_scan(table, "T", "lambda").axes[0]
        self.assertEqual(len(_of_type(ax, "PathCollection")), 1)
        legend = ax.get_legend()
        self.assertIsNotNone(legend)
        self.assertEqual([t.get_text() for t in legend.get_texts()],
                         ["lambda", "row with an error"])

    def test_scan_error_row_without_points(self):
        # row 2 has no lambda, row 3 no T: no point of theirs is drawn
        table = scan_table(problems=[error_problem(2, "lambda"),
                                     error_problem(3, "lambda")])
        with _no_pyplot():
            ax = hr.plot_scan(table, "T", "lambda").axes[0]
        self.assertEqual(len(ax.collections), 0)
        self.assertEqual(len(ax.lines), 1)

    def test_scan_empty_series(self):
        table = scan_table()
        with _no_pyplot():
            ax = hr.plot_scan(table, "T", ["lambda", "m"]).axes[0]
        self.assertEqual(len(ax.lines), 1)
        self.assertEqual(ax.lines[0].get_label(), "lambda")
        self.assertIsNone(ax.get_legend())
        self.assertEqual(_texts(ax), ["not drawn (no row has both T and the column): m"])
        with self.assertRaisesRegex(ValueError, r"^plot_scan: no row has both T and m$"):
            hr.plot_scan(table, "T", "m")
        with self.assertRaisesRegex(ValueError, r"no row has both T and m, n"):
            hr.plot_scan(make_table([("T", "float", [0.1, None]),
                                     ("m", "int", [None, 1]),
                                     ("n", "int", [None, 2])]), "T", ["m", "n"])

    @staticmethod
    def scan_error_cases():
        table = scan_table()
        inf = make_table([("T", "float", [0.1, np.inf]), ("v", "float", [1.0, 2.0])])
        inf_y = make_table([("T", "float", [0.1, 0.2]), ("v", "float", [1.0, -np.inf])])
        huge = make_table([("T", "float", [0.1, 0.2]), ("v", "int", [1, 10 ** 400])])
        return [
            (TypeError, "ScanTable", ([{"T": 1}],), {"x": "T", "y": "lambda"}),
            (ValueError, r"x = 'mode' is a str column", (table,),
             {"x": "mode", "y": "lambda"}),
            (ValueError, r"x = 'ok' is a bool column", (table,),
             {"x": "ok", "y": "lambda"}),
            (ValueError, r"x = 'q' is a q column", (table,), {"x": "q", "y": "lambda"}),
            (ValueError, r"y = 'mode' is a str column", (table,), {"x": "T", "y": "mode"}),
            (ValueError, r"y = 'ok' is a bool column", (table,),
             {"x": "T", "y": ["lambda", "ok"]}),
            (ValueError, r"'U' is not a column", (table,), {"x": "U", "y": "lambda"}),
            (ValueError, r"'U' is not a column", (table,), {"x": "T", "y": ["U"]}),
            (ValueError, "y must name at least one column", (table,), {"x": "T", "y": []}),
            (TypeError, "x must be a column name", (table,), {"x": 0, "y": "lambda"}),
            (TypeError, "y must be a column name", (table,), {"x": "T", "y": 3}),
            (TypeError, "y must be a column name", (table,),
             {"x": "T", "y": ["lambda", None]}),
            (ValueError, "no row has both", (table,), {"x": "T", "y": "m"}),
            (ValueError, r"column 'T' is not finite in row 1", (inf,),
             {"x": "T", "y": "v"}),
            (ValueError, r"column 'v' is not finite in row 1", (inf_y,),
             {"x": "T", "y": "v"}),
            (ValueError, r"column 'v' is not finite in row 1", (huge,),
             {"x": "T", "y": "v"}),
        ]

    def test_scan_errors(self):
        for exc, text, args, kwargs in self.scan_error_cases():
            with self.subTest(text=text):
                with self.assertRaisesRegex(exc, text):
                    hr.plot_scan(*args, **kwargs)


class TestCommon(PlotCase):

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        _gap_fixtures()

    def test_argument_errors_leave_axes_untouched(self):
        bands = sheared_bands()
        corners = [(0, 0, 0), (0.5, 0, 0)]
        index = np.array(bands.k_index)
        index[1] = index[0]
        bad_unit = np.array(bands.k_unit)
        bad_unit[0, 0] = np.nan
        bad_energy = np.array(bands.energies)
        bad_energy[0, 0] = np.inf
        band_cases = [
            ((bands, corners), {"mesh_shape": (3, 3, 1)}),
            ((bands, corners), {"mesh_shape": (True, 1, 1)}),
            ((dataclasses.replace(bands, k_index=index), corners), {}),
            ((dataclasses.replace(bands, k_unit=bad_unit), corners), {}),
            ((dataclasses.replace(bands, energies=bad_energy), corners), {}),
            ((bands, corners), {"labels": ["Γ"]}),
            ((bands, [(0, 0, 0), (0.25, 0, 0)]), {}),
            ((bands, [(0, 0, 0)]), {}),
            ((object(), corners), {}),
            ((bands, None), {}),
            ((bands, "ΓM"), {}),
            ((bands, 5), {}),
            ((bands, corners), {"labels": "ΓM"}),
            ((bands, corners), {"labels": ("Γ", 1)}),
        ]
        chi_cases = TestChi.chi_error_cases(self)
        for args, kwargs in band_cases:
            with self.subTest(function="plot_bands", kwargs=kwargs):
                fig, ax = self.new_ax()
                ax.plot([0, 1], [1, 0])
                before = _artists(ax)
                with _no_pyplot():
                    with self.assertRaises((TypeError, ValueError)):
                        hr.plot_bands(*args, ax=ax, **kwargs)
                self.assertEqual(_artists(ax), before)
        for exc, text, args, kwargs in chi_cases:
            with self.subTest(function="plot_chi_q", text=text):
                fig, ax = self.new_ax()
                ax.plot([0, 1], [1, 0])
                before = _artists(ax)
                with _no_pyplot():
                    with self.assertRaisesRegex(exc, text):
                        hr.plot_chi_q(*args, ax=ax, **kwargs)
                self.assertEqual(_artists(ax), before)
        others = [(hr.plot_order, TestOrder.order_error_cases()),
                  (hr.plot_gap, TestGap.gap_error_cases()),
                  (hr.plot_scan, TestScan.scan_error_cases())]
        for function, cases in others:
            for exc, text, args, kwargs in cases:
                with self.subTest(function=function.__name__, text=text):
                    fig, ax = self.new_ax()
                    ax.plot([0, 1], [1, 0])
                    before = _artists(ax)
                    with _no_pyplot():
                        with self.assertRaisesRegex(exc, text):
                            function(*args, ax=ax, **kwargs)
                    self.assertEqual(_artists(ax), before)

    @property
    def sc(self):
        return read_spin_charge(fixture("rpa_1orb_reduced"))

    def test_ax_and_root_figure(self):
        from matplotlib.figure import Figure
        fig, ax = self.new_ax()
        with _no_pyplot():
            self.assertIs(hr.plot_bands(sheared_bands(), [(0, 0, 0), (0.5, 0, 0)], ax=ax),
                          fig)
            self.assertIs(hr.plot_chi_q(make_spin_charge((4, 4, 1)), ax=ax), fig)
        self.assertEqual(len(ax.lines), 2)
        root = Figure()
        sub_ax = root.subfigures(1, 2)[0].add_subplot()
        with _no_pyplot():
            self.assertIs(hr.plot_chi_q(make_spin_charge((4, 4, 1)), ax=sub_ax), root)
            self.assertIs(hr.plot_bands(sheared_bands(), [(0, 0, 0), (0.5, 0, 0)],
                                        ax=sub_ax), root)
            new = hr.plot_bands(sheared_bands(), [(0, 0, 0), (0.5, 0, 0)])
        self.assertIsInstance(new, Figure)
        self.assertEqual(len(new.axes), 1)
        for function, args in _small_calls()[2:]:
            with self.subTest(function=function.__name__):
                fig, ax = self.new_ax()
                with _no_pyplot():
                    self.assertIs(function(*args, ax=ax), fig)
                    self.assertIs(function(*args, ax=sub_ax), root)
                    self.assertIsInstance(function(*args), Figure)
        for function, args in _small_calls():
            with self.subTest(function=function.__name__):
                with self.assertRaisesRegex(TypeError, "ax must be a matplotlib Axes"):
                    function(*args, ax="x")
                with self.assertRaises(TypeError):
                    function(*args, ax=fig)

    def test_exported(self):
        for name in ("plot_bands", "plot_chi_q", "plot_order", "plot_gap", "plot_scan"):
            self.assertIn(name, hr.__all__)

    def test_plots_never_import_pyplot(self):
        code = textwrap.dedent("""
            import sys
            SRC = {src!r}
            sys.path.insert(0, SRC)
            sys.path.insert(1, {root!r})
            import hwave
            assert hwave.__file__.startswith(SRC + "/"), hwave.__file__
            from tests import test_results_plots as t
            for function, args in t._small_calls():
                fig = function(*args)
                assert fig.axes, function.__name__
            print("matplotlib.pyplot" in sys.modules)
            """).format(src=SRC, root=str(REPO.resolve()))
        proc = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True,
                              text=True, timeout=120)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(proc.stdout.strip(), "False")


def _small_calls():
    """``(function, args)`` of every plot function on small synthetic data."""
    return [
        (hr.plot_bands, (sheared_bands(), [(0, 0, 0), (0.5, 0, 0)])),
        (hr.plot_chi_q, (make_spin_charge((4, 4, 1)),)),
        (hr.plot_order, (make_order([(0, 0, 0), (0.5, 0, 0)],
                                    [(0.1, 0, 0), (0, 0, 0.1)]),)),
        (hr.plot_gap, (make_gap(np.ones((1, 1, 4, 4, 1), dtype=complex)),)),
        (hr.plot_scan, (scan_table(), "T", ["lambda", "n"])),
    ]


class TestPlotExtraMissing(unittest.TestCase):

    def test_plot_requires_extra(self):
        real = metadata.version

        def version(name):
            if name == "matplotlib":
                raise metadata.PackageNotFoundError(name)
            return real(name)

        for function, args in _small_calls():
            with self.subTest(function=function.__name__):
                with mock.patch("hwave.results._optional.metadata.version", version):
                    with self.assertRaises(ImportError) as ctx:
                        function(*args, ax="not checked before the extra")
                text = str(ctx.exception)
                self.assertIn('pip install "hwave[plot]"', text)
                self.assertIn(function.__name__, text)
                self.assertIn("matplotlib is missing", text)


if __name__ == "__main__":
    unittest.main()
