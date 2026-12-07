"""The NetCDF file of :func:`hwave.results.export` (``arrays.nc``).

:class:`NetcdfWriter` writes one NetCDF-4/HDF5 file directly with h5netcdf
(no xarray, no pandas on the write path), entry by entry into the one open
file:

* global attributes first (strings and integers only, never None);
* per entry, its dimensions ``<entry>__dim_<d>`` (never shared across
  entries) and its variables: the array name for bool, integer and real
  arrays, ``<name>__real`` and ``<name>__imag`` (the dtype of the real
  part, attributes ``complex_name`` and ``part``) for complex ones; a bool
  array as int8 with the attribute ``dtype = "bool"`` (xarray decodes it
  to bool); attributes ``units``, ``entry``, ``field``, ``description``,
  ``dims_note`` and ``component_original`` (the last two only when set;
  ``units`` omitted for an array without a unit when the writer allows
  that, ``units_required=False``);
* masks (role ``mask``): a bool array ``<name>__missing`` written with the
  others of its entry, with the attribute ``mask_of = "<name>"``; the final
  part ``missing`` is refused for every other role;
* coordinates: every role-``coordinate`` variable carries
  ``hwave_role = "coordinate"``; a data variable lists, in its
  ``coordinates`` attribute, the coordinate variables of its entry whose
  dimensions are all dimensions of the data variable (the CF rule for
  auxiliary coordinates: ``q_index [q, basis]`` is not listed by an
  array without a ``basis`` dimension); a coordinate variable that no data
  variable lists is named in the file-level ``coordinates`` attribute
  (written at :meth:`NetcdfWriter.close`), which xarray also promotes to a
  coordinate.

Before anything of an entry is written, its names are checked against the
name grammar, its variables and dimensions against everything already in
the file (RuntimeError, an internal error, on a clash) and its attribute
values against the attribute rule (TypeError). A dimension of length 0 is
created by h5netcdf as an unlimited dimension; xarray reads it as an
ordinary dimension of length 0. The module
imports h5netcdf only when a writer is created (through
:func:`hwave.results._optional.require`).
"""
import numpy as np

from hwave.results import _export_registry as _registry
from hwave.results import _optional

#: what the import error names
_FEATURE = "export(fmt='netcdf')"


def _attr(name, value):
    """``value`` when it is a ``str`` or an ``int`` (not a bool); TypeError
    otherwise (None included)."""
    if isinstance(value, str) or (isinstance(value, (int, np.integer))
                                  and not isinstance(value, (bool, np.bool_))):
        return value
    raise TypeError("NetCDF attribute {!r} must be a str or an int, got {!r}".format(
        name, value))


def _check_name(name, *, mask=False):
    """``name`` as an array name: parts of the grammar joined by ``__``, the
    last part not reserved (ValueError). With ``mask``, ``name`` is the
    name of a mask, :func:`_registry.missing_name` of an array name."""
    if not isinstance(name, str):
        raise ValueError("array name {!r} is not a string".format(name))
    if mask:
        base, sep, last = name.rpartition("__")
        if not sep or last != "missing":
            raise ValueError("mask name {!r} does not end with __missing".format(name))
        if _registry.missing_name(base) != name:     # ValueError for a bad base
            raise ValueError("mask name {!r} is not a mask name".format(name))
        return
    parts = name.split("__")
    if len(parts) < 2 or any(_registry._PART.fullmatch(p) is None for p in parts):
        raise ValueError("array name {!r} does not match the name grammar".format(name))
    if parts[-1] in _registry.RESERVED_LAST:
        raise ValueError("array name {!r} ends with the reserved part {!r}".format(
            name, parts[-1]))


class NetcdfWriter:
    """``arrays.nc`` at ``path``, opened with ``h5netcdf.File(path, "w")`` and
    the ``global_attrs`` written first. :meth:`write_entry` adds the arrays
    of one entry, :meth:`close` writes the file-level ``coordinates``
    attribute (when needed) and closes the file; :meth:`close` with
    ``abort=True`` only closes it. ``variables`` and ``dimensions`` count
    what was written. When the global attributes cannot be written, the
    file is closed before the error propagates. With ``units_required``
    (the default) an array whose spec has no unit is refused (TypeError);
    without it, its ``units`` attribute is omitted."""

    def __init__(self, path, global_attrs, *, units_required=True):
        attrs = {key: _attr(key, value) for key, value in global_attrs.items()}
        h5netcdf = _optional.require("h5netcdf", extra="export", feature=_FEATURE)
        self._file = h5netcdf.File(path, "w")
        self._closed = False
        self._units_required = units_required
        self._names = set()
        self._file_coordinates = []
        self.variables = 0
        self.dimensions = 0
        try:
            for key, value in attrs.items():
                self._file.attrs[key] = value
        except BaseException:
            try:
                self.close(abort=True)
            except Exception:                   # the original error matters
                pass
            raise

    def write_entry(self, entry, arrays, *, dims_notes=None):
        """Write the arrays of ``entry`` (``(name, array, spec, component,
        component_original)`` tuples, as ``Extracted.arrays``); returns
        ``{name: {"netcdf": ..., "netcdf_coordinate": ...}}``, the records
        of ``metadata["arrays"]``. ``dims_notes`` maps an array name to the
        ``dims_note`` attribute of its variables (None: no array has
        one)."""
        plan = self._plan(entry, arrays)
        coord_vars = [(vnames, dims) for _, _, _, _, vnames, dims, role in plan
                      if role == "coordinate"]
        records, referenced = {}, set()
        refs_of = {}
        for name, _, _, _, vnames, dims, role in plan:
            if role == "coordinate":
                continue
            refs = [v for cnames, cdims in coord_vars if set(cdims) <= set(dims)
                    for v in cnames]
            refs_of[name] = refs
            referenced.update(refs)

        # every attribute is checked before the first dimension is created
        all_attrs = []
        for name, array, spec, original, vnames, dims, role in plan:
            attrs = {}
            if spec.units is not None or self._units_required:
                attrs["units"] = _attr("units", spec.units)
            attrs.update({"entry": _attr("entry", entry),
                          "field": _attr("field", spec.field),
                          "description": _attr("description", spec.description)})
            note = (dims_notes or {}).get(name)
            if note is not None:
                attrs["dims_note"] = _attr("dims_note", note)
            if original is not None:
                attrs["component_original"] = _attr("component_original", original)
            if role == _registry.ROLE_MASK:
                attrs["mask_of"] = name[:-len("__missing")]
            all_attrs.append(attrs)

        lengths = {}
        for _, array, spec, _, _, dims, _ in plan:
            lengths.update(zip(dims, array.shape))
        for dim, length in lengths.items():
            # h5netcdf creates a dimension of length 0 as unlimited; xarray
            # reads it as an ordinary dimension of length 0
            self._file.dimensions[dim] = length
            self.dimensions += 1
        self._names.update(lengths)

        for (name, array, spec, original, vnames, dims, role), attrs in zip(plan, all_attrs):
            if role == "coordinate":
                attrs["hwave_role"] = "coordinate"
                in_file = all(v not in referenced for v in vnames)
                coordinate = "file" if in_file else "variable"
                if in_file:
                    self._file_coordinates.extend(vnames)
            else:
                coordinate = None
                if refs_of[name]:
                    attrs["coordinates"] = " ".join(refs_of[name])
            if np.iscomplexobj(array):
                parts = (("real", vnames[0], array.real), ("imag", vnames[1], array.imag))
                for part, vname, values in parts:
                    self._variable(vname, dims, np.ascontiguousarray(values),
                                   dict(attrs, complex_name=name, part=part))
                netcdf = {"real": vnames[0], "imag": vnames[1]}
            elif array.dtype == np.bool_:
                self._variable(vnames[0], dims, array.astype(np.int8),
                               dict(attrs, dtype="bool"))
                netcdf = {"name": vnames[0]}
            else:
                self._variable(vnames[0], dims, array, attrs)
                netcdf = {"name": vnames[0]}
            records[name] = {"netcdf": netcdf, "netcdf_coordinate": coordinate}
        return records

    def _plan(self, entry, arrays):
        """The variables of the entry, checked before anything is written:
        ``(name, array, spec, component_original, variable names, dimension
        names, role)`` per array."""
        plan, new, lengths = [], [], {}
        names_of_entry = {item[0] for item in arrays}
        for name, array, spec, _component, original in arrays:
            mask = spec.role == _registry.ROLE_MASK
            _check_name(name, mask=mask)
            if mask:
                if array.dtype != np.bool_:
                    raise RuntimeError("mask {} has dtype {}, not bool".format(
                        name, array.dtype))
                if name[:-len("__missing")] not in names_of_entry:
                    raise RuntimeError("mask {} masks no array of entry {}".format(
                        name, entry))
            dims = tuple(_registry.dim_name(entry, d) for d in spec.dims)
            if len(dims) != array.ndim:
                raise RuntimeError("array {} has shape {} but dimensions {}".format(
                    name, array.shape, dims))
            for dim, length in zip(dims, array.shape):
                if lengths.setdefault(dim, length) != length:
                    raise RuntimeError("dimension {} has lengths {} and {}".format(
                        dim, lengths[dim], length))
            if np.iscomplexobj(array):
                vnames = (name + "__real", name + "__imag")
            else:
                vnames = (name,)
            new.extend(vnames)
            if spec.role not in ("data", "coordinate", _registry.ROLE_MASK):
                raise RuntimeError("array {} has the role {!r}".format(name, spec.role))
            plan.append((name, array, spec, original, vnames, dims, spec.role))
        names = new + list(lengths)
        clash = (set(names) & self._names) | {n for n in names if names.count(n) > 1}
        if clash:
            raise RuntimeError("NetCDF names of entry {} clash: {}".format(
                entry, ", ".join(sorted(clash))))
        return plan

    def _variable(self, name, dims, data, attrs):
        var = self._file.create_variable(name, dims, data.dtype, data=data)
        for key, value in attrs.items():
            var.attrs[key] = _attr(key, value)
        self._names.add(name)
        self.variables += 1

    def close(self, *, abort=False):
        """Write the file-level ``coordinates`` attribute (only when a
        coordinate is referenced by no data variable) and close the file;
        a second call does nothing. With ``abort`` (the export failed and
        the file is discarded) nothing is written, so no error of that write
        can hide the original one."""
        if self._closed:
            return
        self._closed = True
        try:
            if self._file_coordinates and not abort:
                self._file.attrs["coordinates"] = " ".join(sorted(self._file_coordinates))
        finally:
            self._file.close()
