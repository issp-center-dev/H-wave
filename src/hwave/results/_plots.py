"""Plots of the results of H-wave runs (needs the optional extra ``plot``:
``pip install "hwave[plot]"``).

Every function checks the extra first, then every argument, and only then
draws: an argument error (TypeError, ValueError) leaves a given ``ax`` and
its figure untouched. The figures are :class:`matplotlib.figure.Figure`
objects made without :mod:`matplotlib.pyplot`; nothing is shown or saved.
With ``ax=None`` a new figure with one axes is made; with an ``ax`` the plot
is drawn there. The root figure is returned (that of ``ax`` when it lies in
a subfigure).

* :func:`plot_bands` draws the UHFk bands along a path of k points of the
  folded mesh.
* :func:`plot_chi_q` draws the static spin or charge susceptibility along a
  path of q points, or on a plane of the q mesh.

Paths. The corners are fractional coordinates of the reciprocal basis of
the mesh (for UHFk the folded mesh of the supercell: with SubShape 2 x 2 the
X point of the original square lattice is (0.25, 0, 0)), unwrapped: any real
values on the mesh. A segment is stepped through every mesh point on it (as
:func:`hwave.results.q_path`). The x axis is the Cartesian path length,
2 pi included, in the inverse length unit of the Geometry file; the ticks
are at the corners.

Planes are drawn in fractional coordinates of the reciprocal basis (a
sheared picture on a non-square lattice), with q = 0 in the centre: the
mesh points ``j / L`` with ``j`` from ``-(L // 2)`` to ``L - 1 - L // 2``,
i.e. the range [-1/2, 1/2).
"""
import fractions
import math

import numpy as np

from hwave.results import _optional

#: the units of the axis labels, in display form (None: a pure number)
_DISPLAY_UNITS = {
    "energy": "energy",
    "inverse_energy_per_cell": "1/energy per cell",
    "reciprocal_fractional": "r.l.u.",
    "inverse_length": "1/length",
    "hbar": "ħ",
    "electrons": "e",
    "dimensionless": None,
}

#: an imaginary part below this fraction of the largest real part is noise
_IMAG_RTOL = 1e-8

_CHANNEL_NAMES = {"s": "s", "c": "c"}


# ------------------------------------------------------------------ helpers


def _check_plot_extra(feature):
    _optional.check_extra("plot", feature=feature)


def _is_int(value):
    return (isinstance(value, (int, np.integer))
            and not isinstance(value, (bool, np.bool_)))


def _check_ax(ax, feature):
    if ax is None:
        return
    axes = _optional.require("matplotlib.axes", extra="plot", feature=feature)
    if not isinstance(ax, axes.Axes):
        raise TypeError("{}: ax must be a matplotlib Axes, got {}".format(
            feature, type(ax).__name__))


def _root_figure(ax, feature="plot"):
    """The root :class:`~matplotlib.figure.Figure` of ``ax`` (through any
    subfigures)."""
    figure = _optional.require("matplotlib.figure", extra="plot", feature=feature).Figure
    fig = ax.figure
    for _ in range(1000):
        if isinstance(fig, figure):
            return fig
        fig = fig.figure
    raise TypeError("{}: the axes belong to no figure".format(feature))


def _new_axes(ax, feature):
    """``(ax, root figure)``: a new figure with one axes for ``ax=None``."""
    if ax is None:
        figure = _optional.require("matplotlib.figure", extra="plot",
                                   feature=feature).Figure
        ax = figure().add_subplot()
    return ax, _root_figure(ax, feature)


def _rolled(plane):
    """``plane`` (axes x, y in FFT order) rolled so that position ``j`` holds
    the mesh point ``j - L // 2``: the range [-1/2, 1/2)."""
    return np.roll(plane, (plane.shape[0] // 2, plane.shape[1] // 2), (0, 1))


def _edges(n):
    """The cell edges of the rolled mesh of ``n`` points, in fractional
    coordinates."""
    return (np.arange(n + 1) - n // 2 - 0.5) / n


def _display_unit(unit):
    return _DISPLAY_UNITS[unit]


def _label(name, unit):
    shown = _display_unit(unit)
    return name if shown is None else "{} ({})".format(name, shown)


def _bands_shape(k_index, mesh_shape, feature):
    """The k mesh of ``k_index``: ``mesh_shape`` (three positive ints) or,
    for None, the number of distinct values of each column; verified: every
    mesh point once."""
    if mesh_shape is None:
        shape = tuple(int(np.unique(k_index[:, i]).size) for i in range(3))
    else:
        if isinstance(mesh_shape, (str, bytes)) or not hasattr(mesh_shape, "__len__"):
            raise TypeError("{}: mesh_shape must be three positive integers, got {!r}"
                            .format(feature, mesh_shape))
        if len(mesh_shape) != 3:
            raise ValueError("{}: mesh_shape must be three positive integers, got {!r}"
                             .format(feature, mesh_shape))
        if not all(_is_int(n) for n in mesh_shape):
            raise TypeError("{}: mesh_shape must be three positive integers, got {!r}"
                            .format(feature, mesh_shape))
        if not all(n > 0 for n in mesh_shape):
            raise ValueError("{}: mesh_shape must be three positive integers, got {!r}"
                             .format(feature, mesh_shape))
        shape = tuple(int(n) for n in mesh_shape)
    codes = np.mod(k_index, np.array(shape))
    if (math.prod(shape) != k_index.shape[0]
            or np.unique(codes, axis=0).shape[0] != k_index.shape[0]):
        raise ValueError("the k points of these bands do not form the {} mesh; pass "
                         "mesh_shape=".format(shape))
    return shape


def _positions(k_index, shape, m):
    """The row of ``k_index`` of every point of ``m`` (matched mod
    ``shape``), by one dictionary from the mesh code to the row."""
    shape = np.array(shape)
    rows = {tuple(code): i for i, code in enumerate(np.mod(k_index, shape).tolist())}
    return np.array([rows[tuple(code)] for code in np.mod(m, shape).tolist()],
                    dtype=np.int64)


def _cartesian(m, unit):
    """The cumulative Cartesian length along the integer points ``m``,
    ``|dm @ unit|`` per step (``unit`` rows ``b_i / N_i``)."""
    steps = np.linalg.norm(np.diff(m, axis=0) @ np.asarray(unit, dtype=float), axis=1)
    return np.concatenate([[0.0], np.cumsum(steps)])


def _corners_list(corners, feature):
    if corners is None or isinstance(corners, (str, bytes)):
        raise TypeError("{}: corners must be a sequence of points, got {!r}".format(
            feature, corners))
    try:
        return list(corners)
    except TypeError:
        raise TypeError("{}: corners must be a sequence of points, got {!r}".format(
            feature, corners)) from None


def _corner_ticks(shape, m, rows, distance):
    """The distances of the corners along the path and their coordinate
    texts, from the points ``m`` and the corner ``rows`` of
    ``chi._mesh_path``."""
    texts = ["({})".format(", ".join(
        str(fractions.Fraction(int(n), int(d))) for n, d in zip(m[r], shape)))
        for r in rows]
    return distance[rows], texts


def _check_labels(labels, n, feature):
    if labels is None:
        return None
    if isinstance(labels, (str, bytes)) or not isinstance(labels, (list, tuple)):
        raise TypeError("{}: labels must be a list of texts, one per corner, got {!r}"
                        .format(feature, labels))
    if len(labels) != n:
        raise ValueError("{}: labels needs one text per corner ({}), got {}".format(
            feature, n, len(labels)))
    if not all(isinstance(text, str) for text in labels):
        raise TypeError("{}: labels must be texts, got {!r}".format(feature, labels))
    return list(labels)


def _path_axis(ax, distance, ticks, texts, labels):
    ax.set_xticks(ticks)
    ax.set_xticklabels(texts if labels is None else labels)
    ax.set_xlim(distance[0], distance[-1])
    ax.grid(axis="x", linewidth=0.5)
    ax.set_xlabel(_label("path length", "inverse_length"))


def _check_finite(sc, channel, values, positions):
    """ValueError unless the χ ``values`` to draw (at the stored q
    ``positions``) are finite."""
    bad = np.nonzero(~np.isfinite(values))[0]
    if bad.size:
        i = int(positions[bad[0]])
        q = tuple(float(x) for x in sc.q.fractional[i])
        raise ValueError("plot_chi_q: the static chi_{}_total is not finite at q = {} "
                         "(position {})".format(channel, q, i))


def _imag_note(ax, values):
    """The note on a non-negligible imaginary part of the drawn values."""
    values = np.asarray(values)
    re = float(np.max(np.abs(values.real))) if values.size else 0.0
    im = float(np.max(np.abs(values.imag))) if values.size else 0.0
    if im > _IMAG_RTOL * re:
        ratio = im / re if re > 0 else math.inf
        ax.text(0.01, 0.99, "Im χ up to {:.3g} of max |Re χ| is not drawn".format(ratio),
                transform=ax.transAxes, ha="left", va="top", fontsize="small")


# -------------------------------------------------------------------- bands


def plot_bands(bands, corners, *, mesh_shape=None, labels=None, ax=None):
    """Draw the bands of a :class:`hwave.results.Bands` (from
    :func:`hwave.results.read_bands`) along the path through ``corners``
    (fractional coordinates of the reciprocal basis of the folded k mesh,
    the rows ``shape[:, None] * k_unit``; at least two, each on the mesh).

    ``mesh_shape`` (three positive ints) is the folded mesh
    ``CellShape // SubShape``; by default it is inferred from the number of
    distinct values of each column of ``k_index``, and either way verified
    (ValueError "... pass mesh_shape=" when the k points do not form it).
    One line per band: the eigenvalues of each k sorted (``sort_index``),
    so bands of different blocks that cross are drawn as touching. With a
    single reservoir the chemical potential is a dashed line "μ" (the mu of
    mu groups are not drawn). ``labels``: one text per corner for the ticks
    (by default the corner coordinates).

    Returns the root figure. ValueError for non-finite ``k_unit`` or
    energies, a mesh that the k points do not form, corners off the mesh,
    and a ``labels`` of the wrong length; TypeError for another reader, an
    ``ax`` that is not an Axes and a ``mesh_shape`` of non-integers
    (``bool`` included)."""
    feature = "plot_bands"
    _check_plot_extra(feature)
    from hwave.results.chi import _mesh_path
    from hwave.results.uhf import Bands
    if not isinstance(bands, Bands):
        raise TypeError("plot_bands draws a Bands (from hwave.results.read_bands); got {}"
                        .format(type(bands).__name__))
    _check_ax(ax, feature)
    k_index = np.asarray(bands.k_index)
    k_unit = np.asarray(bands.k_unit, dtype=float)
    energies = np.asarray(bands.energies)
    if not np.all(np.isfinite(k_unit)):
        raise ValueError("plot_bands: k_unit of these bands is not finite")
    if not np.all(np.isfinite(energies)):
        raise ValueError("plot_bands: the energies of these bands are not all finite")
    shape = _bands_shape(k_index, mesh_shape, feature)
    corners = _corners_list(corners, feature)
    m, _, rows = _mesh_path(shape, corners, noun="k", with_corners=True)
    labels = _check_labels(labels, len(corners), feature)
    pos = _positions(k_index, shape, m)
    distance = _cartesian(m, k_unit)
    ticks, texts = _corner_ticks(shape, m, rows, distance)
    ordered = np.take_along_axis(energies, np.asarray(bands.sort_index), 1)[pos]

    ax, fig = _new_axes(ax, feature)
    for b in range(ordered.shape[1]):
        ax.plot(distance, ordered[:, b], color="C0", linewidth=1.0)
    if bands.single_reservoir and bands.mu is not None:
        ax.axhline(bands.mu, color="k", linestyle="--", linewidth=0.8, label="μ")
        ax.legend(loc="best")
    _path_axis(ax, distance, ticks, texts, labels)
    ax.set_ylabel(_label("eigenvalue", "energy"))
    return fig


# ---------------------------------------------------------- susceptibility


def plot_chi_q(spin_charge, *, corners=None, labels=None, channel="s", kz=0, ax=None):
    """Draw the static spin (``channel="s"``) or charge (``"c"``)
    susceptibility ``chi_<c>_total`` of a :class:`hwave.results.SpinCharge`,
    real part.

    With ``corners`` (fractional coordinates of the reciprocal basis of the
    q mesh, as :func:`hwave.results.q_path`, whose errors they raise): along
    that path, with ``labels`` (one text per corner) at the ticks.
    Without: on the plane ``kz`` of the q mesh (an FFT-order index:
    ``kz = Lz - 1`` is ``q3 = -1/Lz``), rolled to [-1/2, 1/2) with a colour
    bar naming the convention of the values. Non-finite values among those
    to be drawn are refused (ValueError). When the largest imaginary
    part of the drawn values exceeds 1e-8 of the largest real part, a note
    says so.

    Returns the root figure. ValueError: another channel, ``kz`` outside
    the mesh, ``kz`` other than 0 with ``corners``, ``labels`` without
    ``corners``, a ``labels`` of the wrong length, data without the static
    frequency, and a drawn value that is not finite; TypeError: another reader, a
    ``kz`` that is not an int (``bool`` included), an ``ax`` that is not an
    Axes."""
    feature = "plot_chi_q"
    _check_plot_extra(feature)
    from hwave.results import chi
    if not isinstance(spin_charge, chi.SpinCharge):
        raise TypeError("plot_chi_q draws a SpinCharge (from "
                        "hwave.results.read_spin_charge); got {}".format(
                            type(spin_charge).__name__))
    if not isinstance(channel, str) or channel not in _CHANNEL_NAMES:
        raise ValueError("channel must be 's' (spin) or 'c' (charge), got {!r}".format(
            channel))
    if not _is_int(kz):
        raise TypeError("plot_chi_q: kz must be an int, got {!r}".format(kz))
    _check_ax(ax, feature)
    sc = spin_charge
    shape = tuple(int(n) for n in sc.q.shape)
    ylabel = "Re χ_{}(q, iν = 0)".format(channel)
    if corners is not None:
        if kz != 0:
            raise ValueError("kz= is used only without corners=")
        corners = _corners_list(corners, feature)
        path = chi.q_path(sc, corners, channel=channel)
        labels = _check_labels(labels, len(corners), feature)
        # the points of q_path (its fractional coordinates are m / shape)
        m, _, rows = chi._mesh_path(shape, corners, with_corners=True)
        distance = _cartesian(m, sc.q.unit)
        ticks, texts = _corner_ticks(shape, m, rows, distance)
        values = np.asarray(path.values)
        _check_finite(sc, channel, values, np.asarray(path.q_index))

        ax, fig = _new_axes(ax, feature)
        ax.plot(distance, values.real, color="C0")
        _path_axis(ax, distance, ticks, texts, labels)
        ax.set_ylabel(_label("{} [{}]".format(ylabel, sc.convention),
                             "inverse_energy_per_cell"))
        _imag_note(ax, values)
        return fig

    if labels is not None:
        raise ValueError("labels= is used only with corners=")
    static, _ = chi._static(sc, channel, feature)
    if not 0 <= kz < shape[2]:
        raise ValueError("kz = {} is outside the q mesh {} (0 <= kz < {})".format(
            kz, shape, shape[2]))
    grid = np.zeros(shape, dtype=complex)
    ix, iy, iz = np.mod(np.asarray(sc.q.index), np.array(shape)).T
    grid[ix, iy, iz] = static
    plane = grid[:, :, kz]
    _check_finite(sc, channel, static[iz == kz], np.nonzero(iz == kz)[0])

    ax, fig = _new_axes(ax, feature)
    mesh = ax.pcolormesh(_edges(shape[0]), _edges(shape[1]), _rolled(plane.real).T,
                         shading="flat")
    fig.colorbar(mesh, ax=ax, label=_label("{} [{}]".format(ylabel, sc.convention),
                                           "inverse_energy_per_cell"))
    ax.set_xlabel(_label("q1", "reciprocal_fractional"))
    ax.set_ylabel(_label("q2", "reciprocal_fractional"))
    if shape[2] > 1:
        signed = kz - shape[2] if kz >= shape[2] - shape[2] // 2 else kz
        ax.set_title("q3 = {}".format(fractions.Fraction(signed, shape[2])))
    _imag_note(ax, plane)
    return fig
