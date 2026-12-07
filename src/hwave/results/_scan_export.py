"""The export of a scan table (:class:`hwave.results.ScanTable`): the
columns as arrays (with missing-value masks) or as metadata values, the
array name of each column and the units of the columns.

Each column becomes one array ``scan__<part>`` (dimension ``row``, and
``basis`` for a ``q`` column), with a bool mask ``scan__<part>__missing``
for an ``int`` or ``bool`` column, or a list of values in the metadata for
a ``str`` or ``object`` column and for an ``int`` column with a value
outside int64. ``<part>`` is the column name as a name part (see
:func:`_column_part`); it depends on the columns before it, so key on the
column name, not on the part.
"""
import datetime
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Optional

import numpy as np

from hwave.results import _export_registry as _registry
from hwave.results._scan import OBSERVABLES, ScanTable

#: the entry of every array of a scan export
_ENTRY = "scan"

#: the unit and the q range of each built-in observable (a q range only for
#: a ``q`` column); applied only to the columns a scan records in
#: ``meta["builtin_columns"]``
_BUILTIN_UNITS = {
    "scf_status": (None, None),
    "scf_converged": (None, None),
    "scf_residual": ("dimensionless", None),
    "scf_iterations": ("dimensionless", None),
    "energy_total": ("energy", None),
    "ncond": ("electrons", None),
    "mu": ("energy", None),
    "m_uniform": ("hbar", None),
    "m_staggered": ("hbar", None),
    "m_ordering_q": ("reciprocal_fractional", "(-1/2, 1/2]"),
    "mean_local_moment": ("hbar", None),
    "charge_order": ("electrons", None),
    "charge_order_q": ("reciprocal_fractional", "(-1/2, 1/2]"),
    "lambda": ("dimensionless", None),
    "chi_s_max": ("inverse_energy_per_cell", None),
    "chi_s_max_q": ("reciprocal_fractional", "[-1/2, 1/2)"),
    "chi_s_min_static": ("inverse_energy_per_cell", None),
    "chi_c_max": ("inverse_energy_per_cell", None),
    "chi_c_max_q": ("reciprocal_fractional", "[-1/2, 1/2)"),
    "chi_c_min_static": ("inverse_energy_per_cell", None),
    "gap_symmetry": (None, None),
    "gap_symmetry_weight": ("dimensionless", None),
}

if set(_BUILTIN_UNITS) != set(OBSERVABLES):
    raise RuntimeError("the built-in units do not cover the built-in observables")

#: the column types that take a unit, and the units a q column takes
_UNIT_TYPES = ("int", "float", "q")
_Q_UNITS = ("reciprocal_fractional", "inverse_length")

#: the range of an int column stored as an int64 array
_INT64_MIN = -2 ** 63
_INT64_MAX = 2 ** 63 - 1

_BIG_INT_NOTE = (
    "a value is outside int64: the column is stored in the metadata, every "
    "present value as {\"integer\": \"<decimal digits>\"}")


def _check_table(table):
    if not isinstance(table, ScanTable):
        raise TypeError("expected a ScanTable (from hwave.results.scan); got {}"
                        .format(type(table).__name__))


def _check_builtin_columns(table):
    """``table.meta["builtin_columns"]`` checked (ValueError): a tuple of
    distinct column names, each a built-in observable whose column has the
    built-in's type. An empty tuple when the key is absent (a table not made
    by :func:`hwave.results.scan`)."""
    what = "table.meta['builtin_columns']"
    if "builtin_columns" not in table.meta:
        return ()
    value = table.meta["builtin_columns"]
    if not isinstance(value, tuple):
        raise ValueError("{} must be a tuple of column names, got {}".format(
            what, type(value).__name__))
    seen = set()
    for name in value:
        if not isinstance(name, str):
            raise ValueError("{} holds {!r}, not a column name".format(what, name))
        if name in seen:
            raise ValueError("{} names {!r} twice".format(what, name))
        seen.add(name)
        if name not in table.types:
            raise ValueError("{} names {!r}, which is not a column of the table"
                             .format(what, name))
        if name not in OBSERVABLES:
            raise ValueError("{} names {!r}, which is not a built-in observable"
                             .format(what, name))
        if table.types[name] != OBSERVABLES[name]:
            raise ValueError("{} names {!r}, a {} column; the built-in observable is "
                             "{}".format(what, name, table.types[name],
                                         OBSERVABLES[name]))
    return value


def _check_units(table, units):
    """``units`` (None or a mapping from column name to a key of
    :data:`hwave.results._export_registry.UNITS` or None) checked; returns
    it as a dict. TypeError when it is not a mapping; ValueError for a key
    that is not a column, a unit outside the vocabulary, a column whose type
    takes no unit (only ``int``, ``float`` and ``q`` do) and a ``q`` unit
    other than ``reciprocal_fractional`` and ``inverse_length``."""
    if units is None:
        return {}
    if not isinstance(units, Mapping):
        raise TypeError("units must be None or a mapping from column name to unit, "
                        "got {}".format(type(units).__name__))
    unknown = [key for key in units if key not in table.types]
    if unknown:
        raise ValueError("units names columns the table does not have: {}".format(
            ", ".join(repr(k) for k in unknown)))
    checked = {}
    for name, unit in units.items():
        if unit is not None and (not isinstance(unit, str)
                                 or unit not in _registry.UNITS):
            raise ValueError("units[{!r}] = {!r} is not a unit; the units are None or "
                             "one of {}".format(name, unit, ", ".join(_registry.UNITS)))
        type_ = table.types[name]
        if type_ not in _UNIT_TYPES:
            raise ValueError("units[{!r}]: the column {!r} is a {} column; only int, "
                             "float and q columns take a unit".format(
                                 name, name, type_))
        if type_ == "q" and unit is not None and unit not in _Q_UNITS:
            raise ValueError("units[{!r}] = {!r}: the column {!r} is a q column, which "
                             "takes only {}".format(name, unit, name,
                                                    " or ".join(_Q_UNITS)))
        checked[name] = unit
    return checked


def scan_units(table, units=None):
    """The unit of each column of ``table``, in table order: ``{name:
    (unit, source, q_range)}``. A column listed in
    ``table.meta["builtin_columns"]`` has the unit and the q range of its
    built-in observable (source ``"builtin"``); ``units`` (checked by
    :func:`_check_units`) overrides any column (source ``"argument"``;
    None clears the unit). The q range is kept only for a built-in ``q``
    column whose unit stays ``reciprocal_fractional``. Every other column
    is ``(None, None, None)``. TypeError when ``table`` is not a
    :class:`hwave.results.ScanTable`; ValueError for a malformed
    ``builtin_columns`` or ``units``."""
    _check_table(table)
    builtin = set(_check_builtin_columns(table))
    given = _check_units(table, units)
    out = {}
    for name in table.names:
        unit = source = q_range = None
        if name in builtin:
            unit, q_range = _BUILTIN_UNITS[name]
            source = "builtin"
        if name in given:
            unit, source = given[name], "argument"
        if unit != "reciprocal_fractional":
            q_range = None
        out[name] = (unit, source, q_range)
    return out


def _column_part(name, taken):
    """``(part, column_original)``: the column ``name`` as a name part.
    :func:`hwave.results._export_registry.sanitize_component` of the name;
    a result starting with ``dim_`` gets the prefix ``x_``; a result in
    ``RESERVED_LAST`` gets ``_2``; a result already in ``taken`` gets
    ``_2``, ``_3``, ... (the first number free). The part is added to
    ``taken``. ``column_original`` is None when the part equals the name,
    otherwise the name."""
    base = _registry.sanitize_component(name)
    if base.startswith(_registry._DIM_PREFIX):
        base = "x_" + base
    n = 2 if base in _registry.RESERVED_LAST else 1
    part = base if n == 1 else "{}_{}".format(base, n)
    while part in taken:
        n += 1
        part = "{}_{}".format(base, n)
    taken.add(part)
    return part, (None if part == name else name)


@dataclass(frozen=True, kw_only=True)
class _Column:
    """One column of a scan export: its ``name``, ``type``, ``part`` and
    ``column_original`` (:func:`_column_part`), ``storage`` (``"array"`` or
    ``"metadata"``), ``rows`` (the ``(name, array, spec, None, None)``
    tuples of its array and mask, as ``Extracted.arrays``; empty for the
    metadata), ``values`` (one value per row for the metadata, as
    :func:`_cell_json` gives it; None for an array) and a ``note``."""
    name: str
    type: str
    part: str
    column_original: Optional[str]
    storage: str
    rows: tuple
    values: Optional[tuple]
    note: Optional[str]


def _in_int64(value):
    return _INT64_MIN <= value <= _INT64_MAX


def _tagged(value):
    return {"integer": str(value)}


def _cell_json(value):
    """A cell value of an object column, ready for the JSON rule of the
    export: a ``datetime`` (checked first), ``date`` or ``time`` becomes
    ``{"isoformat": ..., "type": "datetime" | "date" | "time"}``; an int
    outside int64 ``{"integer": "<decimal digits>"}``; a tuple a list,
    converted element by element; anything else is returned as is."""
    if value is None or isinstance(value, bool):
        return value
    if isinstance(value, int):
        return value if _in_int64(value) else _tagged(value)
    for cls, kind in ((datetime.datetime, "datetime"), (datetime.date, "date"),
                      (datetime.time, "time")):
        if isinstance(value, cls):
            return {"isoformat": value.isoformat(), "type": kind}
    if isinstance(value, (tuple, list)):
        return [_cell_json(item) for item in value]
    return value


def _spec(part, dims, unit, name, type_):
    return _registry.ArraySpec(field=part, dims=dims, units=unit, role="data",
                               description="column {} ({})".format(name, type_))


def _mask_row(array_name, part, name, missing):
    spec = _registry.ArraySpec(
        field=part + "__missing", dims=("row",), units="dimensionless",
        role=_registry.ROLE_MASK,
        description="True where a cell of column {} is missing".format(name))
    return (_registry.missing_name(array_name), missing, spec, None, None)


def _columns(table, units):
    """The columns of ``table`` as :class:`_Column` records, in table order;
    ``units`` is :func:`scan_units` of the table. ``float``: a float64
    array (NaN where missing; a NaN value reads as missing); ``int`` with
    every value in int64: an int64 array (0 where missing) and its mask;
    ``bool``: a bool array (False where missing) and its mask; ``q``: a
    float64 ``(row, basis)`` array (a NaN row where missing); ``str``,
    ``object`` and an ``int`` column with a value outside int64: values in
    the metadata (None where missing)."""
    out = []
    taken = set()
    for name in table.names:
        type_ = table.types[name]
        column = table.columns[name]
        part, original = _column_part(name, taken)
        array_name = _registry.array_name(_ENTRY, part)
        unit = units[name][0]
        rows, values, note = (), None, None
        if type_ == "float":
            array = np.array(column, dtype=np.float64, copy=True)
            rows = ((array_name, array, _spec(part, ("row",), unit, name, type_),
                     None, None),)
        elif type_ in ("int", "bool"):
            missing = np.array([v is None for v in column], dtype=np.bool_).reshape(
                len(column))
            if type_ == "int" and not all(_in_int64(v) for v in column if v is not None):
                values = tuple(None if v is None else _tagged(v) for v in column)
                note = _BIG_INT_NOTE
            else:
                dtype, fill = (np.int64, 0) if type_ == "int" else (np.bool_, False)
                array = np.array([fill if v is None else v for v in column],
                                 dtype=dtype).reshape(len(column))
                rows = ((array_name, array, _spec(part, ("row",), unit, name, type_),
                         None, None),
                        _mask_row(array_name, part, name, missing))
        elif type_ == "q":
            array = np.full((len(column), 3), np.nan, dtype=np.float64)
            for i, value in enumerate(column):
                if value is not None:
                    array[i] = value
            rows = ((array_name, array,
                     _spec(part, ("row", "basis"), unit, name, type_), None, None),)
        else:                                   # "str", "object"
            values = tuple(_cell_json(v) for v in column)
        out.append(_Column(name=name, type=type_, part=part, column_original=original,
                           storage="array" if rows else "metadata", rows=rows,
                           values=values, note=note))
    return tuple(out)
