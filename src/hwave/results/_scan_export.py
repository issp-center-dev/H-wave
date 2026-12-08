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

:func:`export_scan` writes the export (content ``"scan"``) with the staged
writer, the array store and the JSON rule of :mod:`hwave.results._export`.
"""
import datetime
import os
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import numpy as np

from hwave.results import _export
from hwave.results import _export_registry as _registry
from hwave.results import _optional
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
    if base.startswith(_registry.DIM_PREFIX):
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


# ------------------------------------------------------------------ export

#: the keys of a column record of ``metadata["scan"]["columns"]``, in order
_COLUMN_KEYS = ("name", "type", "part", "column_original", "storage", "array",
                "missing_array", "units", "units_source", "q_range", "values",
                "undefined_rows", "note")
#: the fields of a problem record, in order
_PROBLEM_KEYS = ("row", "column", "columns", "kind", "severity", "message", "exception")
#: the column whose cells are the paths of the rows' runs
_PATH_COLUMN = "path"
#: the blocks of the metadata that may be replaced to fit the size limit
_FIT_BLOCKS = (("scan", "meta"),)
_FIT_HINT = "export fewer rows or columns"

_NAMES_TEXT = (
    "an array is scan__<part>, the mask of an int or bool column "
    "scan__<part>__missing, a dimension scan__dim_row or scan__dim_basis (the "
    "latter only with a q column); <part> is the column name lowercased, each run "
    "of characters outside [a-z0-9] made one _, leading and trailing _ removed (x "
    "when nothing is left); a part starting with dim_ gets the prefix x_, a part "
    "real, imag or missing gets _2, and a part an earlier column took gets _2, _3, "
    "... (the first number free), so a part depends on the columns before it: "
    "match the record of scan.columns by its name and read its array and "
    "missing_array fields instead of building a name; column_original is the "
    "column name when it differs from the part, else null. Row i of every array "
    "is row i of the column values "
    "and of scan.row_paths (there is no row coordinate)")
_ROLES_TEXT = (
    "data; mask: True where the cell of the masked array is missing; in "
    "metadata.json a column's mask is the array named by its "
    "scan.columns[*].missing_array; mask_of (the masked array name, e.g. "
    "scan__u) is an attribute of the mask variable in arrays.nc only")
_MISSING_TEXT = (
    "float: a float64 array, NaN where missing (a NaN value reads as missing too); "
    "int with every value in int64: an int64 array, 0 where missing, and its mask "
    "scan__<part>__missing, always written; bool: a bool array, False where "
    "missing, and its mask; q: a float64 (row, basis) array, a NaN row where "
    "missing; str and object columns, and an int column with a value outside "
    "int64, are stored in the metadata (scan.columns[*].values, null where "
    "missing): when one value of an int column is outside int64, every present "
    "value of that column is written as {\"integer\": \"<decimal digits>\"}, the "
    "values inside int64 included. undefined_rows lists the rows where the "
    "observable is not defined for the run (missing without a problem). A column "
    "without a unit has units null in its record and its array records, and its "
    "NetCDF variables have no units attribute")
_PATHS_TEXT = (
    "a path-map key is the absolute POSIX form of a path, normalised lexically "
    "(symlinks not resolved); a scan has no source root, so paths.source_root, "
    "paths.source_root_absolute and every outside_root are null; paths.files gives "
    "each key's path relative to the export directory (null on another drive), "
    "computed from the real path of the export directory's parent (symlinks "
    "resolved, so the relative path is followed physically from the export "
    "directory). scan.row_paths holds, per row, the key of the path cell when it is "
    "an absolute path, else null (a missing cell, a target given as relative text "
    "or not as a path, or no path column); typed paths in scan.meta are written as "
    "keys. Files of the export are relative POSIX to the export directory")
_JSON_TEXT = (
    "mappings and dataclasses sorted by key; sets sorted by the compact JSON of "
    "their converted elements; a non-finite float is {{\"nonfinite\": \"nan\" | "
    "\"inf\" | \"-inf\"}}; complex {{\"real\", \"imag\"}}; bytes {{\"bytes_hex\"}}; "
    "fractions \"p/q\"; ndarrays of at most {array} numeric elements as nested "
    "lists, others {{\"omitted_array\": {{\"shape\", \"dtype\"}}}}. Limits (the "
    "elements of the lists of scan, which are never cut themselves; scan.meta; "
    "options): a string over {string} UTF-8 bytes is cut on a code point and "
    "marked \"…[truncated <n> bytes]\"; a list over {list} items, a mapping over "
    "{keys} keys and nesting over {depth} levels become {{\"truncated\": {{...}}}}; "
    "a metadata.json over {total} MiB has scan.meta replaced, and the export "
    "fails when it still does not fit; every truncation is listed in "
    "truncation_notes; date and time values of object columns are "
    "{{\"isoformat\", \"type\"}}; in scan column cells only (int columns stored in "
    "the metadata, values of object columns), integers outside int64 are "
    "{{\"integer\": \"<digits>\"}}; scan.meta follows the general rule")


def _json_text():
    return _JSON_TEXT.format(array=_export._MAX_JSON_ARRAY,
                             string=_export._MAX_STRING_BYTES, list=_export._MAX_LIST,
                             keys=_export._MAX_KEYS, depth=_export._MAX_DEPTH,
                             total=_export._MAX_TOTAL >> 20)


def _conventions():
    return {"units": dict(_registry.UNITS), "names": _NAMES_TEXT,
            "bool_netcdf": _export._BOOL_NETCDF_TEXT, "roles": _ROLES_TEXT,
            "missing": _MISSING_TEXT, "paths": _PATHS_TEXT, "json": _json_text()}


def _row_paths(table, paths):
    """``(row_path_column, row_paths)``: the ``path`` column (a ``str``
    column) or None, and per row the path-map key of its cell when the cell
    is an absolute path, else None."""
    if table.types.get(_PATH_COLUMN) != "str":
        return None, [None] * len(table)
    keys = []
    for value in table.columns[_PATH_COLUMN]:
        absolute = value is not None and os.path.isabs(value)
        keys.append(paths.key(value) if absolute else None)
    return _PATH_COLUMN, keys


def _column_record(column, units, undefined, json_, pointer):
    """The record of one column: every key of :data:`_COLUMN_KEYS`, each
    value converted on its own; the values one by one."""
    unit, source, q_range = units
    rows = column.rows
    record = {"name": column.name, "type": column.type, "part": column.part,
              "column_original": column.column_original, "storage": column.storage,
              "array": rows[0][0] if rows else None,
              "missing_array": rows[1][0] if len(rows) > 1 else None,
              "units": unit, "units_source": source, "q_range": q_range,
              "note": column.note}
    out = {}
    for key in _COLUMN_KEYS:
        where = _export._pointer(pointer, key)
        if key == "values":
            out[key] = None if column.values is None else [
                json_.convert(value, _export._pointer(where, i))
                for i, value in enumerate(column.values)]
        elif key == "undefined_rows":
            out[key] = [int(row) for row in undefined]
        else:
            out[key] = json_.convert(record[key], where)
    return out


def _problem_record(problem, json_, pointer):
    out = {}
    for key in _PROBLEM_KEYS:
        where = _export._pointer(pointer, key)
        value = getattr(problem, key)
        if key == "columns":
            out[key] = [json_.convert(name, _export._pointer(where, i))
                        for i, name in enumerate(value)]
        else:
            out[key] = json_.convert(value, where)
    return out


def _scan_block(table, builtin, columns, units, json_):
    """``metadata["scan"]``: every list built element by element (only its
    elements are subject to the limits); ``meta`` by the JSON rule."""
    column_name, row_paths = _row_paths(table, json_.paths)
    pointer = "/scan"
    return {
        "rows": len(table),
        "row_path_column": column_name,
        "row_paths": row_paths,
        "builtin_columns": [json_.convert(name, "{}/builtin_columns/{}".format(
            pointer, i)) for i, name in enumerate(builtin)],
        "columns": [_column_record(c, units[c.name], table.undefined.get(c.name, ()),
                                   json_, "{}/columns/{}".format(pointer, i))
                    for i, c in enumerate(columns)],
        "problems": [_problem_record(p, json_, "{}/problems/{}".format(pointer, i))
                     for i, p in enumerate(table.problems)],
        "meta": json_.convert(table.meta, pointer + "/meta"),
    }


def export_scan(table, dest, *, fmt="npz", deterministic=False, units=None) -> Path:
    """Export a scan table as a self-describing dataset in the new directory
    ``dest``: ``metadata.json`` (format ``hwave-results-export`` version 1,
    content ``"scan"``) and ``arrays.npz`` (and, with ``fmt="netcdf"``,
    ``arrays.nc``, which needs the extra ``hwave[export]``).

    Each ``float``, ``int``, ``bool`` and ``q`` column becomes the array
    ``scan__<part>`` with dimension ``row`` (and ``basis`` for ``q``), an
    ``int`` or ``bool`` column also its mask ``scan__<part>__missing``
    (True where the cell is missing); a ``str`` or ``object`` column, and an
    ``int`` column with a value outside int64, is written as values in the
    metadata. ``metadata["scan"]`` holds the rows, the path of each row,
    the column records (name, part, storage, array names, unit, values,
    undefined rows), the problems and the table's ``meta``.

    A column listed in ``table.meta["builtin_columns"]`` (a table from
    :func:`hwave.results.scan`) has the unit of its built-in observable;
    ``units``, a mapping from column name to a unit name (or None to clear
    it), sets the unit of an ``int``, ``float`` or ``q`` column (a ``q``
    column takes ``reciprocal_fractional`` or ``inverse_length``).

    Every argument is checked before anything is written: TypeError when
    ``table`` is not a :class:`hwave.results.ScanTable`, ``deterministic``
    not a bool, ``units`` not a mapping or ``dest`` not a path; ValueError
    for another ``fmt``, a malformed ``builtin_columns`` or ``units``;
    FileExistsError when ``dest`` exists, FileNotFoundError when its parent
    is not a directory; ImportError for ``fmt="netcdf"`` without the
    extra. The export is written in a sibling directory and renamed to
    ``dest`` at the end; on any error nothing is left behind and the error
    propagates. With ``deterministic`` the time stamp and the environment
    are left out, so one table exported twice to the same relative position
    gives identical files. Returns ``dest`` (absolute)."""
    if not isinstance(table, ScanTable):
        raise TypeError("export_scan exports a ScanTable (from hwave.results.scan); "
                        "got {}".format(type(table).__name__))
    builtin = _check_builtin_columns(table)
    if fmt not in _export._FORMATS:
        raise ValueError("fmt must be one of {}, got {!r}".format(
            ", ".join(map(repr, _export._FORMATS)), fmt))
    _export._check_bool("deterministic", deterministic)
    column_units = scan_units(table, units)
    dest = _export._check_dest(dest)
    if fmt == "netcdf":
        _optional.check_extra("export", feature="export_scan(fmt='netcdf')")

    header = _export._header("scan", deterministic=deterministic)
    json_ = _export._Json(_export._PathMap(None))
    options = {"fmt": json_.convert(fmt, "/options/fmt"),
               "units": json_.convert(units, "/options/units")}
    columns = _columns(table, column_units)
    # converted before anything is created: a value the JSON rule refuses
    # raises here
    block = _scan_block(table, builtin, columns, column_units, json_)

    def build(store, stage):
        store.write(_ENTRY, [row for column in columns for row in column.rows])
        files = store.close()
        meta = dict(header)
        meta.update({
            "options": options,
            "paths": {"source_root": None, "source_root_absolute": None,
                      "files": json_.paths.files(dest)},
            "files": files,
            "conventions": _conventions(),
            "scan": block,
            "arrays": store.records,
            "truncation_notes": json_.notes,
            "environment": None if deterministic else _export._environment(fmt),
        })
        return _export._fit(meta, json_, _FIT_BLOCKS, hint=_FIT_HINT)

    return _export._write_staged(dest, fmt, "scan", build)
