"""The :class:`Model` and the builder that takes tables."""
import math
import numbers
import operator
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np

from hwave.model._tables import extent, hopping_table, interaction_tables
from hwave.model.errors import ModelError, WrapError

_SIZE_FORM = "size is the number of cells along each lattice vector, one to three integers"


def real_number(value, name):
    """``value`` as a finite float (never ``-0.0``)."""
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, numbers.Real):
        raise ModelError("{} must be a real number, got {!r}".format(name, value))
    value = float(value)
    if not math.isfinite(value):
        raise ModelError("{} must be finite, got {!r}".format(name, value))
    return value + 0.0


def cells(value, name, form):
    """One to three positive integers, completed with 1."""
    try:
        if isinstance(value, (str, bytes)):
            raise TypeError
        out = tuple(operator.index(x) for x in value)
    except TypeError:
        raise ModelError("{} is not usable: {!r}".format(name, value), hint=form) from None
    if not 1 <= len(out) <= 3 or min(out) < 1:
        raise ModelError("{} is not usable: {!r}".format(name, value), hint=form)
    return out + (1,) * (3 - len(out))


def _points(values, name, count=None):
    try:
        rows = [tuple(real_number(x, name) for x in row) for row in values]
    except TypeError:
        rows = None
    if not rows or any(len(r) != 3 for r in rows) or (count and len(rows) != count):
        raise ModelError("{} must be {} rows of three numbers".format(
            name, count or "one or more"))
    return tuple(rows)


def _basis(vectors):
    """Three lattice vectors that span a volume."""
    rows = _points(vectors, "vectors", 3)
    vec = np.array(rows)
    scale = float(np.prod(np.linalg.norm(vec, axis=1)))
    if not abs(float(np.linalg.det(vec))) > 1e-12 * scale:
        raise ModelError(
            "vectors: the three lattice vectors span no volume: {}".format(rows),
            hint="for a chain or a layer add unit vectors in the remaining directions")
    return rows


def _check_wrap(size, tables):
    need = [1, 1, 1]
    wide = []
    for name, table in tables:
        if not table:
            continue
        ext = extent(table)
        need = [max(p, q) for p, q in zip(need, ext)]
        if any(e > s for e, s in zip(ext, size)):
            wide.append("{} needs {} x {} x {}".format(name, *ext))
    if wide:
        raise WrapError(
            "the lattice of {} x {} x {} cells is too small: {}. On a smaller lattice "
            "the two directions of a bond reach the same cell and are added".format(
                *size, "; ".join(wide)),
            hint="use size = {} or larger".format(
                tuple(max(p, q) for p, q in zip(need, size))),
            meta={"minimum_size": tuple(need)})


@dataclass(frozen=True)
class Model:
    """A tight-binding model with two-body interactions on a finite lattice.

    Built by :func:`hwave.model.lattice` or :func:`hwave.model.from_tables`.
    ``dataclasses.replace(model, T=0.1)`` gives a changed copy and runs the
    same validation.

    ``vectors`` are the lattice vectors (rows) and ``positions`` the
    fractional coordinates of the orbitals of one cell. ``site_of`` labels
    the site of each orbital, ``size`` is the number of cells along each
    vector, ``n`` the number of electrons per **site**, both spins and all
    orbitals of the site together (this is not H-wave's ``filling``, which
    is :attr:`filling`), and ``T`` the temperature.

    ``hopping`` maps ``(R, a, b)`` to the matrix element ``T`` in ``H = +
    sum T c+_a c_b``, ``a`` in the original cell and ``b`` in the cell
    displaced by ``R``: a usual hopping amplitude ``t`` is the entry ``-t``.
    ``interactions`` maps the H-wave names (``CoulombIntra``, ...) to such
    tables with real values. Both hold every bond in both directions, are
    sorted and read-only, and leave out rows with the value zero.

    ``spin_orbital`` (spin-dependent hopping) and ``h`` (Zeeman field) are
    not available yet and must keep their defaults.
    """

    vectors: tuple
    positions: tuple
    site_of: tuple
    size: tuple
    n: float
    T: float
    hopping: Mapping
    interactions: Mapping
    spin_orbital: bool = False
    h: float = 0.0

    def __post_init__(self):
        def put(name, value):
            object.__setattr__(self, name, value)

        if self.spin_orbital is not False:
            raise ModelError("spin_orbital: spin-orbital hopping is not available yet",
                             hint="leave spin_orbital at False")
        put("h", real_number(self.h, "h"))
        if self.h != 0:
            raise ModelError("h: the Zeeman field is not available yet",
                             hint="leave h at 0")

        put("vectors", _basis(self.vectors))
        put("positions", _points(self.positions, "positions"))
        put("size", cells(self.size, "size", _SIZE_FORM))

        try:
            site_of = tuple(operator.index(s) for s in self.site_of)
        except TypeError:
            site_of = ()
        if len(site_of) != self.norb or min(site_of) < 0:
            raise ModelError(
                "site_of must give one site label, an integer from 0, for each of the {} "
                "orbitals, got {!r}".format(self.norb, self.site_of))
        put("site_of", site_of)

        put("T", real_number(self.T, "T"))
        if self.T < 0:
            raise ModelError("T must not be negative, got {!r}".format(self.T))
        put("n", real_number(self.n, "n"))
        full = 2 * self.norb / self.sites_per_cell
        if not 0 <= self.n <= full:
            raise ModelError(
                "n = {!r} is outside 0..{:g}".format(self.n, full),
                hint="n counts electrons per site, both spins and all orbitals of the site "
                     "together; half filling is n = {:g}".format(full / 2))

        put("hopping", hopping_table(self.hopping, self.norb))
        put("interactions", interaction_tables(self.interactions, self.norb))
        _check_wrap(self.size, [("hopping", self.hopping), *self.interactions.items()])

    @property
    def norb(self):
        """Orbitals per cell."""
        return len(self.positions)

    @property
    def sites_per_cell(self):
        """Sites per cell."""
        return len(set(self.site_of))

    @property
    def n_sites(self):
        """Sites of the whole lattice."""
        return math.prod(self.size) * self.sites_per_cell

    @property
    def n_electrons(self):
        """Electrons on the whole lattice (a float: it need not be an integer)."""
        return self.n * self.n_sites

    @property
    def filling(self):
        """H-wave's ``filling``: electrons per spin-orbital state, 0 to 1."""
        return self.n * self.sites_per_cell / (2 * self.norb)


def _sites(positions, vectors):
    """Group orbitals at the same place, modulo a lattice vector."""
    from hwave.initial.facts import cluster_sites       # imports the solvers
    groups, ambiguous = cluster_sites(positions, vectors)
    if ambiguous:
        raise ModelError("positions: the sites are ambiguous: " + "; ".join(ambiguous),
                         hint="give site_of, one site label per orbital")
    label = {a: i for i, group in enumerate(groups) for a in group}
    return tuple(label[a] for a in range(len(positions)))


def from_tables(*, vectors, positions, size, n, hopping, interactions=None,
                site_of=None, T=0.0, spin_orbital=False, h=0.0):
    """A :class:`Model` from hopping and interaction tables.

    Parameters
    ----------
    vectors : three lattice vectors
    positions : fractional coordinates, one row of three per orbital
    size : one to three integers
        Cells along each vector; missing axes are 1.
    n : float
        Electrons per site, both spins and all orbitals of a site together.
    hopping : mapping ``{(R, a, b): value}``
        Matrix elements of ``H = + sum T c+_a c_b``, so a usual amplitude
        ``t`` is entered as ``-t``. ``a`` is in the original cell and ``b``
        in the cell displaced by ``R``; orbitals count from 0. On-site
        energies are the rows ``((0, 0, 0), a, a)``.
    interactions : mapping ``{type: {(R, a, b): value}}``, optional
        Types ``CoulombIntra`` (U n_up n_dn), ``CoulombInter`` (V n n),
        ``Hund``, ``Ising``, ``Exchange`` and ``PairHop``, with real values
        and the meaning they have in the definition files of UHFk and RPA
        (in ``Ising`` the spin is ``n_up - n_dn``, without a factor 1/2).
    site_of : one label per orbital, optional
        By default orbitals whose positions agree within 1e-3 (in the length
        unit of ``vectors``, modulo a lattice vector) share a site. The
        grouping defines the site that ``n`` refers to, and which rows at
        ``R = 0`` count as on-site interactions.
    T : float
        Temperature.
    spin_orbital, h
        Not available yet; other values than the defaults are refused.

    Every bond must be present in both directions, ``(R, a, b)`` and
    ``(-R, b, a)`` with the complex conjugate value;
    :func:`hwave.model.both_directions` adds the second one. A bond entered
    in the wrong direction is a valid but different model and cannot be
    detected: see the drawing there, and the bond lengths in the notes of
    :func:`hwave.model.write_input`.
    """
    vectors = _basis(vectors)
    positions = _points(positions, "positions")
    if site_of is None:
        site_of = _sites(positions, vectors)
    return Model(vectors=vectors, positions=positions, site_of=site_of, size=size, n=n, T=T,
                 hopping=hopping, interactions=interactions,
                 spin_orbital=spin_orbital, h=h)
