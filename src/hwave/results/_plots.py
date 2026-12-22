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
* :func:`plot_order` draws the sites of a magnetic cell coloured by their
  charge, with their spins as arrows.
* :func:`plot_gap` draws one component of a pairing gap on a plane of the
  k mesh.
* :func:`plot_scan` draws columns of a scan table against another.

Values that would be drawn and are not finite are refused (ValueError).

Paths. The corners are fractional coordinates of the reciprocal basis of
the mesh (for UHFk the folded mesh of the supercell: with SubShape 2 x 2 on
a square lattice the basis vectors are half the original ones, so the corner
(0.5, 0, 0) is (0.25, 0, 0) of the original basis and the original X point
is (1, 0, 0), equivalent to Gamma), unwrapped: any real values on the mesh. A segment is stepped through every mesh point on it (as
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


def _imag_note(ax, values, symbol="χ", part="real"):
    """The note on a non-negligible part of the complex ``values`` that is
    not drawn: the imaginary part when the real ``part`` is drawn, the real
    part when the imaginary one is; a note when the largest modulus of the
    part not drawn exceeds :data:`_IMAG_RTOL` of that of the part drawn (when
    the part drawn is zero everywhere, the note gives the largest modulus of
    the other part instead of a ratio)."""
    values = np.asarray(values)
    re = float(np.max(np.abs(values.real))) if values.size else 0.0
    im = float(np.max(np.abs(values.imag))) if values.size else 0.0
    if part == "real":
        drawn, hidden, names = re, im, ("Re", "Im")
    else:
        drawn, hidden, names = im, re, ("Im", "Re")
    if hidden > _IMAG_RTOL * drawn:
        if drawn > 0:
            text = "{1} {2} up to {3:.3g} of max |{0} {2}| is not drawn".format(
                names[0], names[1], symbol, hidden / drawn)
        else:
            # nothing drawn is nonzero: a ratio would be infinite
            text = "{0} {2} is zero; {1} {2} up to {3:.3g} is not drawn".format(
                names[0], names[1], symbol, hidden)
        ax.text(0.01, 0.99, text, transform=ax.transAxes, ha="left", va="top",
                fontsize="small")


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

    Returns the root figure. ValueError for non-finite ``k_unit``,
    energies or (single reservoir) ``mu``, a mesh that the k points do not
    form, corners off the mesh, and a ``labels`` of the wrong length;
    TypeError for another reader, an ``ax`` that is not an Axes and a
    ``mesh_shape`` of non-integers (``bool`` included)."""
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
    draw_mu = bands.single_reservoir and bands.mu is not None
    if draw_mu and not math.isfinite(float(bands.mu)):
        raise ValueError("plot_bands: the chemical potential mu of these bands is not "
                         "finite ({!r})".format(bands.mu))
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
    if draw_mu:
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
    says so ("Im χ up to <ratio> of max |Re χ| is not drawn"; "Re χ is zero;
    Im χ up to <value> is not drawn" when the drawn real part is zero).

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
        # the static frequency is checked here, so that the error is the
        # same with and without corners
        chi._static(sc, channel, feature)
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


# ------------------------------------------------------------ order parameters

#: the names of the spin components
_SPIN_AXES = ("x", "y", "z")
#: the arrows of the largest spin are this fraction of the closest distance
#: between two sites
_ARROW_FRACTION = 0.4


def _spin_plane(spin, floor):
    """``(a, b, c)``: the components drawn (``a < b``) and the one dropped,
    or None when every ``|S_s|`` is at most ``floor``. The components with
    the two largest ``sum_s |S_s|`` (ties in the order x, y, z); when the
    second is at most ``floor`` on every site (collinear spins), the largest
    and the next one cyclically."""
    if float(np.max(np.linalg.norm(spin, axis=1))) <= floor:
        return None
    weight = np.sum(np.abs(spin), axis=0)
    first, second = sorted(range(3), key=lambda i: (-weight[i], i))[:2]
    if float(np.max(np.abs(spin[:, second]))) <= floor:
        second = (first + 1) % 3
    a, b = sorted((first, second))
    return a, b, 3 - a - b


def _closest_distance(points):
    """The smallest positive distance between the distinct ``points``
    (rows); 1 when there are fewer than two."""
    unique = np.unique(points, axis=0)
    if unique.shape[0] < 2:
        return 1.0
    diff = unique[:, None, :] - unique[None, :, :]
    dist = np.sqrt(np.sum(diff * diff, axis=-1))
    positive = dist[dist > 0]
    return float(np.min(positive)) if positive.size else 1.0


def plot_order(order_parameters, *, ax=None):
    """Draw the sites of a :class:`hwave.results.OrderParameters` coloured by
    their charge, with their spins as arrows.

    The sites are drawn at ``site_positions[:, :2]``, the fractional lattice
    coordinates along a1 and a2 (the third coordinate is dropped), with a
    colour bar of the charge in electrons. The spins are projected on the
    plane of the two components with the largest ``sum_s |S_s|`` (ties in
    the order x, y, z; for collinear spins, the spin axis and the next one
    cyclically: y gives (S^y, S^z), z gives (S^x, S^z)); a text names the
    plane and the largest dropped component. The arrows share one scale:
    the longest projected spin is 0.4 of the smallest distance between two
    distinct projected sites (1 when all sites project onto one point).
    Without spin (every ``|S_s|`` at most the order floor of the reader,
    ``order_parameters.meta["order_floor"]``) no arrow is drawn and a text
    says so.

    Returns the root figure. ValueError: no ``site_positions`` (pass
    ``site_positions=`` to :func:`hwave.results.read_uhfr_order_parameters`
    or to :func:`hwave.results.order_parameters_from_density`;
    :func:`hwave.results.read_uhfk_order_parameters` sets them from the
    Geometry file) and positions,
    charges or spins that are not finite; TypeError: another reader, an
    ``ax`` that is not an Axes."""
    feature = "plot_order"
    _check_plot_extra(feature)
    from hwave.results.order import ORDER_FLOOR, OrderParameters
    if not isinstance(order_parameters, OrderParameters):
        raise TypeError("plot_order draws an OrderParameters (from "
                        "hwave.results.read_uhfr_order_parameters, "
                        "read_uhfk_order_parameters or order_parameters_from_density); "
                        "got {}".format(type(order_parameters).__name__))
    _check_ax(ax, feature)
    op = order_parameters
    if op.site_positions is None:
        raise ValueError("plot_order needs site positions: pass site_positions= to "
                         "read_uhfr_order_parameters or to "
                         "order_parameters_from_density "
                         "(read_uhfk_order_parameters sets them from the Geometry "
                         "file)")
    positions = np.asarray(op.site_positions, dtype=float)[:, :2]
    charge = np.asarray(op.charge, dtype=float)
    spin = np.asarray(op.spin, dtype=float)
    for name, values in (("site_positions", positions), ("charge", charge),
                         ("spin", spin)):
        if not np.all(np.isfinite(values)):
            raise ValueError("plot_order: the {} of these order parameters are not "
                             "finite".format(name))
    floor = op.meta.get("order_floor", ORDER_FLOOR)
    plane = _spin_plane(spin, floor)

    ax, fig = _new_axes(ax, feature)
    sites = ax.scatter(positions[:, 0], positions[:, 1], c=charge, s=80, zorder=1)
    fig.colorbar(sites, ax=ax, label=_label("charge", "electrons"))
    if plane is None:
        note = "no spin moment (all |S| ≤ {:.3g})".format(floor)
    else:
        a, b, c = plane
        u, v = spin[:, a], spin[:, b]
        n_max = float(np.max(np.hypot(u, v)))
        d_min = _closest_distance(positions)
        ax.quiver(positions[:, 0], positions[:, 1], u, v, angles="xy",
                  scale_units="xy", scale=n_max / (_ARROW_FRACTION * d_min),
                  pivot="middle", zorder=2)
        note = "spins (S^{}, S^{}) in ħ; dropped S^{}: max |S^{}| = {:.3g}".format(
            _SPIN_AXES[a], _SPIN_AXES[b], _SPIN_AXES[c], _SPIN_AXES[c],
            float(np.max(np.abs(spin[:, c]))))
    ax.text(0.01, 0.99, note, transform=ax.transAxes, ha="left", va="top",
            fontsize="small")
    ax.set_xlabel("a1 (fractional)")
    ax.set_ylabel("a2 (fractional)")
    ax.margins(0.15)
    return fig


# --------------------------------------------------------------------- gap

_GAP_PARTS = {"real": "Re Δ", "imag": "Im Δ", "abs": "|Δ|"}
#: elements within this fraction of the largest modulus tie for the phase
#: reference
_PHASE_RTOL = 1e-9


def _check_pair(pair, n):
    if pair is None:
        if n != 1:
            raise ValueError("plot_gap needs pair=(A, B) for a gap with n = {} orbitals "
                             "(spin-block index A = spin * norb_phys + orb in "
                             "spin-orbital runs)".format(n))
        return 0, 0
    if (not isinstance(pair, (tuple, list)) or len(pair) != 2
            or not all(_is_int(i) for i in pair)):
        raise TypeError("plot_gap: pair must be two ints (A, B), got {!r}".format(pair))
    a, b = int(pair[0]), int(pair[1])
    if not (0 <= a < n and 0 <= b < n):
        raise ValueError("plot_gap: pair = ({}, {}) is outside the {} orbitals of the "
                         "gap (0 <= A, B < {})".format(a, b, n, n))
    return a, b


def _check_symmetry(symmetry, gap):
    if symmetry is None:
        return
    from hwave.results.symmetry import GapSymmetry
    if not isinstance(symmetry, GapSymmetry):
        raise TypeError("plot_gap: symmetry must be a GapSymmetry (from "
                        "hwave.results.gap_symmetry), got {}".format(
                            type(symmetry).__name__))
    sources = tuple(gap.sources)
    other = tuple(symmetry.sources)
    if (symmetry.frequency != gap.frequency
            or (sources and other and other[:len(sources)] != sources)):
        raise ValueError("plot_gap: the symmetry belongs to another gap (its frequency "
                         "{!r} and sources {} against {!r} and {})".format(
                             symmetry.frequency, [str(p) for p in other],
                             gap.frequency, [str(p) for p in sources]))


def _orbital_text(index, gap):
    """The orbital ``index`` of the title: ``(orb,↑)`` / ``(orb,↓)`` for the
    spin-block index (``gap.index_convention == "spin_block"``), else the
    number."""
    if gap.index_convention != "spin_block":
        return str(index)
    norb_phys = gap.gap.shape[0] // 2
    return "({},{})".format(index % norb_phys, "↑" if index < norb_phys else "↓")


def _phase_reference(component):
    """The first element of ``component`` (any array) in C order whose
    modulus is at least ``1 - 1e-9`` of the largest."""
    flat = np.asarray(component).ravel()
    modulus = np.abs(flat)
    first = int(np.argmax(modulus >= (1.0 - _PHASE_RTOL) * np.max(modulus)))
    return complex(flat[first])


def plot_gap(gap, *, kz=0, matsubara=0, pair=None, symmetry=None, part="real",
             ax=None):
    """Draw one component of a :class:`hwave.results.PairingGap` (from
    :func:`hwave.results.read_pairing_gap`) on the plane ``kz`` of its k
    mesh (an FFT-order index, as for :func:`plot_chi_q`), rolled to
    [-1/2, 1/2), with a colour bar.

    ``pair = (A, B)`` selects the component ``gap.gap[A, B]``; it is needed
    when the gap has more than one orbital. In spin-orbital runs the index is
    the reader's spin-block index ``A = spin * norb_phys + orb``
    (``gap.index_convention``), so ``(0, norb_phys)`` pairs orbital 0 up with
    orbital 0 down; the title names the pairs ``(orb, ↑/↓)``. For a dynamic
    gap ``matsubara`` is the Matsubara integer m of the frequency drawn,
    ``omega = (2m + 1) pi T`` (default 0, ``omega = pi T``); a static gap
    takes only 0.

    The gap is an eigenvector: one global phase of the whole gap is free.
    For ``part`` ``"real"`` and ``"imag"`` that phase is fixed once for the
    whole array ``gap.gap`` (every pair (A, B), every k point and every
    stored frequency): it is multiplied by ``conj(ref) / |ref|``, ``ref``
    the first element of the whole array in C order whose modulus is at
    least ``1 - 1e-9`` of the largest, so that element becomes real and
    positive (the overall sign is a convention). The relative signs between
    components, k planes and frequencies are kept: the two orbitals of an
    s+- gap are drawn with opposite signs. ``"abs"`` draws ``|Δ|``. The
    reader's array is not changed; for these two parts the whole gap must
    be finite. As in :func:`plot_chi_q`, the axes carry a note when the part
    not drawn is not negligible on the drawn plane (after the phase): "Im Δ
    up to <ratio> of max |Re Δ| is not drawn" for ``"real"`` when
    ``max |Im Δ| > 1e-8 max |Re Δ|``, and "Re Δ up to ..." for ``"imag"``;
    when the drawn part is zero on the whole plane, the note gives the
    largest modulus of the other part instead of a ratio ("Re Δ is zero; Im
    Δ up to <value> is not drawn" for ``"imag"``). For a dynamic gap the
    title gives the frequency, "ω_m = (2m+1)πT = <value> (m = <m>)".
    With ``symmetry`` (a :class:`hwave.results.GapSymmetry` of the same gap)
    the title adds the dominant irrep, its label, its weight and the point
    group; for a dynamic gap the weights are those of all stored
    frequencies. The title says ", not converged" for a gap that is not.

    Returns the root figure. ValueError: ``part`` not ``"real"``,
    ``"imag"`` or ``"abs"``, ``kz`` outside the mesh, ``matsubara`` not
    stored (or not 0 for a static gap), ``pair`` missing for several
    orbitals or outside them, a ``symmetry`` of another gap, a component
    that is zero or not finite, a gap with non-finite values in another
    component (``part`` ``"real"`` or ``"imag"``); TypeError: another reader, ``kz``,
    ``matsubara`` or ``pair`` not ints (``bool`` included), a ``symmetry``
    that is not a GapSymmetry, an ``ax`` that is not an Axes."""
    feature = "plot_gap"
    _check_plot_extra(feature)
    from hwave.results.pairing import PairingGap
    if not isinstance(gap, PairingGap):
        raise TypeError("plot_gap draws a PairingGap (from "
                        "hwave.results.read_pairing_gap); got {}".format(
                            type(gap).__name__))
    if not isinstance(part, str) or part not in _GAP_PARTS:
        raise ValueError("plot_gap: part must be 'real', 'imag' or 'abs', got {!r}"
                         .format(part))
    if not _is_int(kz):
        raise TypeError("plot_gap: kz must be an int, got {!r}".format(kz))
    if not _is_int(matsubara):
        raise TypeError("plot_gap: matsubara must be an int, got {!r}".format(matsubara))
    _check_ax(ax, feature)
    array = gap.gap
    n = int(array.shape[0])
    a, b = _check_pair(pair, n)
    shape = tuple(int(s) for s in array.shape[2:5])
    if not 0 <= kz < shape[2]:
        raise ValueError("plot_gap: kz = {} is outside the k mesh {} (0 <= kz < {})"
                         .format(kz, shape, shape[2]))
    dynamic = array.ndim == 6
    position = None
    if dynamic:
        stored = np.asarray(gap.freq.matsubara)
        hits = np.nonzero(stored == matsubara)[0]
        if hits.size == 0:
            raise ValueError("plot_gap: matsubara = {} is not stored (stored: {} to {})"
                             .format(matsubara, int(stored.min()), int(stored.max())))
        position = int(hits[0])
    elif matsubara != 0:
        raise ValueError("plot_gap: matsubara = {} given for a static gap (only 0)"
                         .format(matsubara))
    _check_symmetry(symmetry, gap)
    component = np.array(array[a, b], dtype=complex)        # a copy
    if not np.all(np.isfinite(component)):
        raise ValueError("plot_gap: the gap component ({}, {}) has non-finite values"
                         .format(a, b))
    if float(np.max(np.abs(component))) == 0.0:
        raise ValueError("plot_gap: the gap component ({}, {}) is zero".format(a, b))
    if part == "abs":
        values = np.abs(component)
    else:
        finite = np.isfinite(array).reshape(n, n, -1).all(axis=2)
        if not finite.all():
            bad = tuple(int(i) for i in np.argwhere(~finite)[0])
            raise ValueError("plot_gap: the gap has non-finite values in component "
                             "({}, {}); the phase is fixed over the whole gap".format(*bad))
        ref = _phase_reference(array)          # one phase for the whole gap
        component *= ref.conjugate() / abs(ref)
        values = component
    plane = values[:, :, kz] if position is None else values[:, :, kz, position]
    drawn = plane.real if part == "real" else plane.imag if part == "imag" else plane

    title = "Δ_{{{},{}}}".format(_orbital_text(a, gap), _orbital_text(b, gap))
    if gap.converged is False:
        title += ", not converged"
    lines = [title]
    if dynamic:
        text = "ω_m = (2m+1)πT"
        if gap.freq.values is not None:
            text += " = {:.6g}".format(float(gap.freq.values[position]))
        lines.append("{} (m = {})".format(text, matsubara))
    if shape[2] > 1:
        signed = kz - shape[2] if kz >= shape[2] - shape[2] // 2 else kz
        lines.append("k3 = {}".format(fractions.Fraction(signed, shape[2])))
    if symmetry is not None:
        weight = symmetry.weights[symmetry.dominant]
        text = "{} ({}) weight {:.3f}, {}".format(
            symmetry.dominant, symmetry.labels[symmetry.dominant], weight,
            symmetry.point_group)
        if symmetry.frequency == "dynamic":
            text += " (all stored frequencies)"
        lines.append(text)

    ax, fig = _new_axes(ax, feature)
    mesh = ax.pcolormesh(_edges(shape[0]), _edges(shape[1]), _rolled(drawn).T,
                         shading="flat")
    fig.colorbar(mesh, ax=ax, label=_GAP_PARTS[part])
    if part != "abs":
        _imag_note(ax, plane, symbol="Δ", part=part)
    ax.set_xlabel(_label("k1", "reciprocal_fractional"))
    ax.set_ylabel(_label("k2", "reciprocal_fractional"))
    ax.set_title("\n".join(lines))
    return fig


# --------------------------------------------------------------------- scan

_SCAN_TYPES = ("int", "float")


def _scan_names(value, what):
    """The column names of ``x`` (one) or ``y`` (one or a non-empty list)."""
    if isinstance(value, str):
        return [value]
    if what == "y" and isinstance(value, (list, tuple)):
        if not value:
            raise ValueError("plot_scan: y must name at least one column")
        if all(isinstance(name, str) for name in value):
            return list(value)
    raise TypeError("plot_scan: {} must be a column name{}, got {!r}".format(
        what, "" if what == "x" else " or a list of column names", value))


def _scan_values(table, name):
    """``(values as float, present)`` of the column ``name``; ValueError for
    a present value that is not finite as a float."""
    column = table.columns[name]
    if table.types[name] == "float":
        values = np.array(column, dtype=float)
        present = ~np.isnan(values)
    else:
        present = np.array([v is not None for v in column], dtype=bool)
        values = np.full(len(column), np.nan)
        for i in np.nonzero(present)[0]:
            try:
                values[i] = float(column[i])
            except OverflowError:
                values[i] = np.inf
    bad = np.nonzero(present & ~np.isfinite(values))[0]
    if bad.size:
        raise ValueError("plot_scan: column {!r} is not finite in row {} (value {!r})"
                         .format(name, int(bad[0]), column[bad[0]]))
    return values, present


def plot_scan(table, x, y, *, ax=None):
    """Draw int or float columns of a :class:`hwave.results.ScanTable`
    against another: one line per name of ``y`` (a column name or a
    non-empty list of them) over the column ``x``.

    Each line takes the rows where both cells are present, stably sorted by
    ``x``. A column with no such row is not drawn and a text names it;
    ValueError when no column has one. The points of rows with a problem of
    severity ``"error"`` are marked again with crosses ("row with an
    error"). A legend is shown when more than one line is drawn or rows are
    marked. The axis
    labels are the column names, with the unit of a built-in observable
    (the columns ``table.meta["builtin_columns"]`` names).

    Returns the root figure. ValueError: a name that is not a column, a
    column that is not int or float, an empty ``y``, a present value that
    is not finite (as a float), no row to draw; TypeError: a table that is
    not a ScanTable, names that are not texts, an ``ax`` that is not an
    Axes."""
    feature = "plot_scan"
    _check_plot_extra(feature)
    from hwave.results._scan import ScanTable
    from hwave.results._scan_export import scan_units
    if not isinstance(table, ScanTable):
        raise TypeError("plot_scan draws a ScanTable (from hwave.results.scan); got {}"
                        .format(type(table).__name__))
    x_name = _scan_names(x, "x")[0]
    y_names = _scan_names(y, "y")
    _check_ax(ax, feature)
    for what, names in (("x", [x_name]), ("y", y_names)):
        for name in names:
            if name not in table.types:
                raise ValueError("plot_scan: {!r} is not a column of the table "
                                 "(columns: {})".format(name, ", ".join(table.names)))
            if table.types[name] not in _SCAN_TYPES:
                raise ValueError("plot_scan: {} = {!r} is a {} column; x and y must be "
                                 "int or float columns".format(what, name,
                                                               table.types[name]))
    units = scan_units(table)
    labels = {name: _label(name, units[name][0]) if units[name][0] else name
              for name in [x_name] + y_names}
    xs, x_present = _scan_values(table, x_name)
    series, empty = [], []
    for name in y_names:
        ys, y_present = _scan_values(table, name)
        rows = np.nonzero(x_present & y_present)[0]
        if rows.size == 0:
            empty.append(name)
            continue
        rows = rows[np.argsort(xs[rows], kind="stable")]
        series.append((name, rows, ys))
    if not series:
        raise ValueError("plot_scan: no row has both {} and {}".format(
            x_name, ", ".join(empty)))
    error_rows = {p.row for p in table.problems
                  if p.severity == "error" and p.row is not None}

    ax, fig = _new_axes(ax, feature)
    marks = []
    for name, rows, ys in series:
        ax.plot(xs[rows], ys[rows], marker="o", label=labels[name])
        marks.extend((xs[r], ys[r]) for r in rows if int(r) in error_rows)
    if marks:
        marks = np.array(marks)
        ax.scatter(marks[:, 0], marks[:, 1], marker="x", color="k", s=60, zorder=3,
                   label="row with an error")
    if empty:
        ax.text(0.01, 0.99, "not drawn (no row has both {} and the column): {}".format(
            x_name, ", ".join(empty)), transform=ax.transAxes, ha="left", va="top",
            fontsize="small")
    if len(series) > 1 or len(marks):
        ax.legend(loc="best")
    ax.set_xlabel(labels[x_name])
    ax.set_ylabel(", ".join(labels[name] for name in y_names))
    return fig
