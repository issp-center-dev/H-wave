"""Tests of the plots of ``hwave.results`` (the optional extra ``plot``).

Every expected value is independent of the code under test: hard-coded
mesh points, Cartesian lengths of a sheared lattice worked out by hand, the
analytic bands of a U = 0 run, and hard-coded rolled planes of synthetic
data whose values encode their own mesh point."""
import contextlib
import dataclasses
import importlib.abc
import math
import sys
import unittest
from importlib import metadata
from pathlib import Path
from unittest import mock

import numpy as np

import hwave.results as hr
from hwave.results import (
    Bands, FrequencyAxis, QGrid, SpinCharge, on_grid, q_path, read_bands,
    read_spin_charge)
from hwave.results import chi
from tests.results_extras import need
from tests.results_fixtures import fixture

SQRT3 = math.sqrt(3.0)
PI = math.pi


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
            (ValueError, "q_path needs the static frequency", (nostatic,),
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


class TestCommon(PlotCase):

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
        for function, args in ((hr.plot_bands, (sheared_bands(), [(0, 0, 0), (0.5, 0, 0)])),
                               (hr.plot_chi_q, (make_spin_charge((4, 4, 1)),))):
            with self.subTest(function=function.__name__):
                with self.assertRaisesRegex(TypeError, "ax must be a matplotlib Axes"):
                    function(*args, ax="x")
                with self.assertRaises(TypeError):
                    function(*args, ax=fig)

    def test_exported(self):
        for name in ("plot_bands", "plot_chi_q"):
            self.assertIn(name, hr.__all__)


class TestPlotExtraMissing(unittest.TestCase):

    def test_plot_requires_extra(self):
        real = metadata.version

        def version(name):
            if name == "matplotlib":
                raise metadata.PackageNotFoundError(name)
            return real(name)

        cases = ((hr.plot_bands, (sheared_bands(), [(0, 0, 0), (0.5, 0, 0)])),
                 (hr.plot_chi_q, (make_spin_charge((4, 4, 1)),)))
        for function, args in cases:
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
