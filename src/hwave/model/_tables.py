"""Hopping and interaction tables: keys, values, reversed rows.

A table is a mapping ``{(R, a, b): value}`` with ``R`` three integers and
``a``, ``b`` orbital indices counted from 0: ``a`` lies in the original cell
and ``b`` in the cell displaced by ``R``. The definition files count orbitals
from 1; :mod:`hwave.model._write` converts.
"""
import cmath
import math
import numbers
import operator
from collections.abc import Mapping

from hwave.model.errors import TableError
from hwave.qlmsio import keys as _keys
from hwave.solver.declarations import REVERSE_ATOL, REVERSE_RTOL

#: the interaction types a model may hold, in the order they are written
INTERACTIONS = ("CoulombIntra", "CoulombInter", "Hund", "Ising", "Exchange", "PairHop")

#: known H-wave interaction types that are refused, with the reason
_REFUSED = {
    "Coulomb": "give CoulombIntra and CoulombInter separately",
    "PairLift": "hwave.model does not write PairLift; add its file by hand",
    "InterAll": "hwave.model does not write InterAll, which only UHFr reads; "
                "add its file by hand",
    "Extern": "it is a one-body term, not an interaction; give the on-site "
              "energies in the hopping table",
}

#: how far a hopping and its reverse may differ: absolute, as in UHFk, whose
#: own limit is 1e-8, so that a table accepted here is accepted there
HOPPING_ATOL = 1e-10

_ORIGIN = (0, 0, 0)


class Table(Mapping):
    """A read-only, sorted mapping that compares equal to a dict with the
    same items, can be hashed and can be pickled."""

    __slots__ = ("_items",)

    def __init__(self, items=()):
        object.__setattr__(self, "_items", dict(items))

    def __getitem__(self, key):
        return self._items[key]

    def __iter__(self):
        return iter(self._items)

    def __len__(self):
        return len(self._items)

    def __setattr__(self, name, value):
        raise AttributeError("a table of a Model is read-only")

    def __delattr__(self, name):
        raise AttributeError("a table of a Model is read-only")

    def __hash__(self):
        return hash(frozenset(self._items.items()))

    def __reduce__(self):
        return (Table, (self._items,))

    def __repr__(self):
        return repr(self._items)


def _key(key, name, norb=None):
    """``key`` as ``((Rx, Ry, Rz), a, b)`` of plain integers."""
    form = "a key is (R, a, b) with R three integers and a, b orbital indices from 0"
    if isinstance(key, tuple) and len(key) == 5:
        raise TableError(
            "{}: the key {!r} names spins; spin-orbital hopping is not available "
            "yet".format(name, key), hint=form)
    try:
        if not isinstance(key, tuple):
            raise TypeError
        rvec, a, b = key
        rvec = tuple(operator.index(x) for x in rvec)
        a, b = operator.index(a), operator.index(b)
        if len(rvec) != 3:
            raise ValueError
    except (TypeError, ValueError):
        raise TableError("{}: malformed key {!r}".format(name, key), hint=form) from None
    if a < 0 or b < 0 or (norb is not None and max(a, b) >= norb):
        raise TableError(
            "{}: the key {!r} names an orbital outside 0..{}".format(
                name, key, "" if norb is None else norb - 1),
            hint="orbital indices count from 0")
    return rvec, a, b


def _value(value, name, key):
    if isinstance(value, bool) or not isinstance(value, numbers.Number):
        raise TableError("{}: the value at {} is not a number: {!r}".format(
            name, key, value))
    try:
        finite = cmath.isfinite(complex(value))
    except OverflowError:
        finite = False
    if not finite:
        raise TableError("{}: the value at {} is not finite: {!r}".format(
            name, key, value))
    return value


def reverse(key):
    """The key of the same bond read from its other end."""
    (x, y, z), a, b = key
    return (-x + 0, -y + 0, -z + 0), b, a


def _agree(value, partner, hopping=False):
    diff = abs(complex(value) - complex(partner).conjugate())
    if hopping:
        return diff <= HOPPING_ATOL
    return diff <= REVERSE_ATOL + REVERSE_RTOL * abs(value)


def _mapping(table, name):
    if not isinstance(table, Mapping):
        raise TableError("{} must be a mapping {{(R, a, b): value}}, got {}".format(
            name, type(table).__name__))
    return table


def _show(value):
    """A number for a message: without an imaginary part that is zero."""
    value = complex(value)
    return repr(value.real if value.imag == 0 else value)


def _conflict(name, key, value, partner):
    if reverse(key) == key:
        return TableError(
            "{}: the on-site value at {} must be real, got {}".format(
                name, key, _show(value)))
    return TableError(
        "{}: the rows {}: {} and {}: {} describe one bond and must be complex "
        "conjugates of each other".format(
            name, key, _show(value), reverse(key), _show(partner)))


def both_directions(table):
    """Add the reversed row of every bond.

    ``table`` is a hopping or an interaction table ``{(R, a, b): value}``;
    the result, a new dict, also holds ``(-R, b, a)`` with the complex
    conjugate value for every row. A reversed row that is already present is
    kept, and one whose value conflicts raises :class:`TableError`.

    ``a`` is in the original cell and ``b`` in the cell displaced by ``R``.
    For two orbitals A (0) and B (1) along x::

        cell 0        cell 1
        A0   B0 ----- A1   B1

    the bond drawn is ``((1, 0, 0), 1, 0)``, from B in cell 0 to A in cell
    1. Its reverse is ``((-1, 0, 0), 0, 1)``. ``((1, 0, 0), 0, 1)`` is the
    longer bond from A0 to B1. Such an exchange of ``a`` and ``b`` is a
    valid but different model and cannot be detected.
    """
    name = "both_directions"
    out = {}
    for key, value in _mapping(table, name).items():
        key = _key(key, name)
        out[key] = _value(value, name, key)
    for key, value in list(out.items()):
        partner = out.setdefault(reverse(key), value.conjugate())
        # the kind of the table is not known here; the model applies the
        # narrower limit of the hopping
        if not _agree(value, partner):
            raise _conflict(name, key, value, partner)
    return out


def _closed(rows, name, hopping=False):
    """Refuse a table in which a row lacks its reverse."""
    for key, value in rows.items():
        back = reverse(key)
        if back not in rows:
            raise TableError(
                "{}: the row {}: {} has no reversed row".format(name, key, _show(value)),
                hint="add {}: {}, or complete the table with "
                     "hwave.model.both_directions".format(back, _show(value.conjugate())),
                meta={"missing": back})
        if not _agree(value, rows[back], hopping):
            raise _conflict(name, key, value, rows[back])


def hopping_table(table, norb):
    """The hopping as a sorted :class:`Table` of complex values. Rows with
    the value zero are left out."""
    name = "hopping"
    rows = {}
    for key, value in _mapping(table, name).items():
        key = _key(key, name, norb)
        value = complex(_value(value, name, key))
        if value != 0:
            rows[key] = complex(value.real + 0.0, value.imag + 0.0)   # no -0.0
    _closed(rows, name, hopping=True)
    return Table(sorted(rows.items()))


def _interaction_table(name, table, norb):
    rows = {}
    for key, value in _mapping(table, name).items():
        key = _key(key, name, norb)
        value = _value(value, name, key)
        if complex(value).imag != 0:
            raise TableError("{}: the value at {} must be real, got {!r}".format(
                name, key, value))
        rvec, a, b = key
        own = rvec == _ORIGIN and a == b
        if name == "CoulombIntra" and not own:
            raise TableError(
                "CoulombIntra: the row {} joins two different orbitals or sites".format(key),
                hint="CoulombIntra takes ((0, 0, 0), a, a) only; use CoulombInter")
        value = float(complex(value).real)
        if value == 0:
            continue
        if name != "CoulombIntra" and own:
            raise TableError(
                "{}: the row {} couples an orbital with itself on one site".format(name, key),
                hint="use CoulombIntra for the on-site repulsion within one orbital")
        rows[key] = value
    _closed(rows, name)
    return Table(sorted(rows.items()))


def interaction_tables(tables, norb):
    """The interactions as a :class:`Table` of tables, in the order of
    :data:`INTERACTIONS`; a type without a nonzero row is left out."""
    if tables is None:
        tables = {}
    if not isinstance(tables, Mapping):
        raise TableError("interactions must be a mapping {{type: table}}, got {}".format(
            type(tables).__name__))
    try:
        tables = _keys.canonicalize_interaction_keys(tables, section="interactions:")
    except ValueError as e:
        raise TableError(str(e)) from None
    for name in tables:
        if name not in INTERACTIONS:
            raise TableError(
                "interactions: {!r} cannot be used here".format(name),
                hint=_REFUSED.get(name, "the types are " + ", ".join(INTERACTIONS)))
    out = {}
    for name in INTERACTIONS:
        if name in tables:
            table = _interaction_table(name, tables[name], norb)
            if table:
                out[name] = table
    return Table(out)


def extent(table):
    """``max R - min R + 1`` of a table along each axis."""
    return tuple(max(k[0][i] for k in table) - min(k[0][i] for k in table) + 1
                 for i in range(3))


def bond_lengths(table, vectors, positions):
    """The lengths of the bonds of a table, sorted, without the rows of an
    orbital with itself or with one at the same place."""
    out = []
    for rvec, a, b in table:
        d = [rvec[i] + positions[b][i] - positions[a][i] for i in range(3)]
        length = math.dist((0.0, 0.0, 0.0),
                           [sum(d[i] * vectors[i][x] for i in range(3)) for x in range(3)])
        if length > 1e-12:
            out.append(length)
    return sorted(out)
