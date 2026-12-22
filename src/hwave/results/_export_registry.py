"""The registry of :func:`hwave.results.export`: what each entry exports,
under which names, dimensions and units, and when it applies.

An *entry* (:class:`EntrySpec`) is one reader call: its arrays
(:class:`ArraySpec`, one per field, with the dimension names and the unit),
its scalar fields and their units, the modes and output keys that make it
apply, and the extractor that calls the reader and returns an
:class:`Extracted`. :data:`REGISTRY` lists the entries in their fixed order
(:data:`EXPORT_ENTRIES`); :func:`plan_entries` tells which of them apply to a
run, and :data:`_NOT_EXPORTED` lists the output keys no entry reads.

Names: an array is ``<entry>__<field>[__<component>]`` and a dimension
``<entry>__dim_<d>``; every part matches :data:`NAME_PART`, so ``__`` occurs
only as a separator. A field may name a fixed sub-array in two parts
(``sublattice__green``, ``table__re``); dynamic components (the UHFr
eigenvector blocks) are sanitised by :func:`sanitize_component` and made
unique by :meth:`_Names.claim`. The final parts ``real``, ``imag`` and
``missing`` are reserved, and no entry or field part starts with ``dim_``; a
dynamic component whose sanitised text is reserved gets a numbered suffix
(``dim_x`` becomes ``dim_x_2``: an array name with a component has three or
more parts, a dimension name two, so they cannot collide).

Extractors return numeric and bool arrays only (checked by
:func:`_check_arrays`); strings and other objects go to the fields and the
metadata.
"""
import contextlib
import contextvars
import dataclasses
import math
import numbers
import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

import numpy as np

from hwave.results._frozen import _freeze
from hwave.results.errors import ResultsError, UnsupportedLayoutError
from hwave.results.chi import _LAYOUTS, read_chi0q, read_chiq, read_spin_charge
from hwave.results.flex import read_bond_archive_summary, read_flex_green, read_flex_sigma
from hwave.results.pairing import read_pairing_eigenvalues, read_pairing_gap
from hwave.results.provenance import Provenance
from hwave.results import status as _status
from hwave.results.status import read_scf_status
from hwave.results.symmetry import gap_symmetry
from hwave.results.uhf import (
    read_bands, read_energy, read_uhfk_green, read_uhfk_order_parameters,
    read_uhfr_eigen, read_uhfr_green, read_uhfr_order_parameters)

#: the unit vocabulary: every array and field unit is one of these keys
UNITS = {
    "energy": "the energy unit of the Transfer (hopping) file",
    "inverse_energy": "its inverse (G(iw), beta)",
    "inverse_energy_per_cell": (
        "inverse energy per (super)cell: the orbitals of a supercell are counted, "
        "so totals scale with the SubShape volume (chi, chi0)"),
    "hbar": "spin in units of hbar, the convention of Sz in energy.dat",
    "electrons": "number of electrons",
    "dimensionless": (
        "a pure number (<c^dag c>, eigenvectors of Hermitian matrices, weights, "
        "lambda, residuals, flags)"),
    "arbitrary": "the normalisation of an eigenvector (the hwave_sc gap)",
    "index": "an integer index or label",
    "reciprocal_fractional": (
        "coordinates in the reciprocal basis, 2*pi excluded (range stated per array)"),
    "inverse_length": (
        "Cartesian wave vector, 2*pi included, inverse of the Geometry length unit"),
    "lattice_fractional": "coordinates in units of the lattice vectors",
    "lattice_vectors": "integer multiples of the lattice vectors",
}

#: the grammar of one part of a name
NAME_PART = r"[a-z0-9]+(?:_[a-z0-9]+)*"
_PART = re.compile(NAME_PART)

#: the final parts no static name uses (the NetCDF complex pairs and the
#: missing-value marker)
RESERVED_LAST = ("real", "imag", "missing")

#: the prefix of a dimension part, reserved in array names
DIM_PREFIX = "dim_"

#: the role of a missing-value mask: a bool array named by
#: :func:`missing_name`, True where a cell of the array it masks is missing
ROLE_MASK = "mask"

#: the order options each entry takes (the keys of ``order_options``)
_ORDER_OPTIONS_BY_ENTRY = {"uhfr_order": ("site_positions", "lattice_shape", "order_floor"),
                           "uhfk_order": ("site_of_orbital", "site_positions",
                                          "order_floor")}


def _freeze_fields(obj, names):
    for name in names:
        object.__setattr__(obj, name, _freeze(dict(getattr(obj, name))))


@dataclass(frozen=True, kw_only=True)
class ArraySpec:
    """One array of an entry: ``field`` (one part, or a fixed sub-array in
    two parts such as ``table__re``), its dimensions (without the entry
    prefix), its unit (a key of :data:`UNITS`; None for an array without a
    unit, which the export of a run never has), its role (``"data"``,
    ``"coordinate"``, written as a NetCDF non-index coordinate, or
    :data:`ROLE_MASK`), a description, and whether the reader may not give
    it."""
    field: str
    dims: tuple[str, ...]
    units: Optional[str]
    role: str = "data"
    description: str = ""
    optional: bool = False


@dataclass(frozen=True, kw_only=True)
class EntrySpec:
    """One entry: ``reader`` (the public reader called), ``modes`` (None:
    any mode with an ``[eliashberg]`` table), the output ``keys`` that make
    it apply (any of them), whether a run opened without its input file is
    read (``config_free_ok``), its ``arrays``, the units of its scalar
    fields, the extractor ``extract(run, options) -> Extracted`` and an
    optional ``applies(run, options) -> bool`` narrowing the rule."""
    name: str
    reader: str
    modes: Optional[tuple[str, ...]]
    keys: tuple[str, ...]
    config_free_ok: bool
    arrays: tuple[ArraySpec, ...]
    field_units: Mapping = field(default_factory=dict)
    extract: Callable
    applies: Optional[Callable] = None

    def __post_init__(self):
        _freeze_fields(self, ("field_units",))


@dataclass(frozen=True, kw_only=True)
class Extracted:
    """What an extractor returns: ``arrays`` as ``(name, array, spec,
    component, component_original)`` tuples, the scalar ``fields``, the
    files read (``sources``), ``notes``, ``legacy_notes``, the entry-level
    ``provenance``, the reader's ``meta``, the keyword arguments passed to
    the reader (``reader_args``; the export adds ``base_dir``) and the
    output keys read."""
    arrays: tuple[tuple, ...]
    fields: Mapping
    sources: tuple[Path, ...]
    notes: tuple[str, ...]
    legacy_notes: tuple[Mapping, ...]
    provenance: Optional[Provenance]
    meta: Mapping
    reader_args: Mapping
    output_keys: tuple[str, ...]

    def __post_init__(self):
        _freeze_fields(self, ("fields", "meta", "reader_args"))


@dataclass(frozen=True, kw_only=True)
class ExportOptions:
    """The options of :func:`hwave.results.export` the extractors need."""
    legacy: bool
    with_vectors: bool
    order_options: Mapping = field(default_factory=dict)
    point_group: Optional[str] = None
    lattice_tol: Optional[float] = None

    def __post_init__(self):
        _freeze_fields(self, ("order_options",))


# ---------------------------------------------------------------------------
# names

def _check_part(part, what):
    if not isinstance(part, str) or _PART.fullmatch(part) is None:
        raise ValueError("{} {!r} does not match {}".format(what, part, NAME_PART))
    if part.startswith(DIM_PREFIX):
        raise ValueError("{} {!r} starts with the reserved {!r}".format(
            what, part, DIM_PREFIX))


def array_name(entry, field_name, component=None):
    """``<entry>__<field>[__<component>]``, every part checked against
    :data:`NAME_PART`, no part of the entry or the field starting with
    ``dim_``, and the last part not in :data:`RESERVED_LAST` (ValueError)."""
    if not isinstance(field_name, str):
        raise ValueError("field {!r} is not a string".format(field_name))
    parts = [entry] + field_name.split("__")
    for part in parts:
        _check_part(part, "name part")
    if component is not None:
        # a numbered dynamic component may start with dim_ ("dim_x_2"): an
        # array name has at least three parts then, a dimension name two
        if not isinstance(component, str) or _PART.fullmatch(component) is None:
            raise ValueError("component {!r} does not match {}".format(
                component, NAME_PART))
        parts.append(component)
    if parts[-1] in RESERVED_LAST:
        raise ValueError("name {!r} ends with the reserved part {!r}".format(
            "__".join(parts), parts[-1]))
    return "__".join(parts)


def missing_name(name):
    """``<name>__missing``, the name of the missing-value mask of the array
    ``name`` (role :data:`ROLE_MASK`). ``name`` must be an array name: two
    or more parts of :data:`NAME_PART`, the last not in
    :data:`RESERVED_LAST` (ValueError). Only a mask ends with ``missing``:
    :func:`array_name` refuses that part."""
    if not isinstance(name, str):
        raise ValueError("array name {!r} is not a string".format(name))
    parts = name.split("__")
    if len(parts) < 2 or any(_PART.fullmatch(p) is None for p in parts):
        raise ValueError("array name {!r} does not match the name grammar".format(name))
    if parts[-1] in RESERVED_LAST:
        raise ValueError("array name {!r} ends with the reserved part {!r}".format(
            name, parts[-1]))
    return name + "__missing"


def dim_name(entry, dim):
    """``<entry>__dim_<dim>`` (ValueError for a part outside the grammar)."""
    _check_part(entry, "entry")
    _check_part(dim, "dimension")
    return "{}__{}{}".format(entry, DIM_PREFIX, dim)


def sanitize_component(text):
    """A dynamic component as a name part: lowercase; characters outside
    ``[a-z0-9]`` become ``_``; runs of ``_`` collapsed; leading and trailing
    ``_`` stripped; ``"x"`` when nothing is left."""
    out = re.sub(r"[^a-z0-9]", "_", str(text).lower())
    out = re.sub(r"_+", "_", out).strip("_")
    return out or "x"


def _reserved(component):
    return component in RESERVED_LAST or component.startswith(DIM_PREFIX)


class _Names:
    """The array names claimed in one export."""

    def __init__(self):
        self._taken = set()

    def claim(self, entry, field_name, component=None):
        """Claim the name of an array; returns ``(name, component,
        component_original)``. A static name (no component) is claimed once
        (RuntimeError, an internal error, the second time). A dynamic
        component is sanitised; a reserved result or a name already taken
        gets ``_2``, ``_3``, ... appended. ``component_original`` is the
        original text whenever the final component differs from it
        (sanitised, numbered or both), else None. Callers claim the
        originals of one field in sorted order."""
        if component is None:
            name = array_name(entry, field_name)
            if name in self._taken:
                raise RuntimeError("array name {} claimed twice".format(name))
            self._taken.add(name)
            return name, None, None
        base = sanitize_component(component)
        n = 2 if _reserved(base) else 1
        candidate = base if n == 1 else "{}_{}".format(base, n)
        name = array_name(entry, field_name, candidate)
        while name in self._taken:
            n += 1
            candidate = "{}_{}".format(base, n)
            name = array_name(entry, field_name, candidate)
        self._taken.add(name)
        return name, candidate, (component if candidate != component else None)


# ---------------------------------------------------------------------------
# reader calls

class _ReaderRefusal(Exception):
    """A refusal of a public reader (``ResultsError``, ``ValueError`` or
    ``OSError`` raised inside the reader call itself), carrying the original
    exception as ``original``. Raised only inside :func:`_refusals_marked`;
    anything an extractor raises outside the reader call is never one."""

    def __init__(self, original):
        super().__init__(str(original))
        self.original = original


_MARK_REFUSALS = contextvars.ContextVar("hwave_export_mark_refusals", default=False)


@contextlib.contextmanager
def _refusals_marked():
    """Within the block, :func:`_read` wraps a reader refusal in
    :class:`_ReaderRefusal` (the export uses it to tell a refusal from an
    internal error); outside it the original exception propagates."""
    token = _MARK_REFUSALS.set(True)
    try:
        yield
    finally:
        _MARK_REFUSALS.reset(token)


def _read(reader, run, **kwargs):
    """Call the public ``reader``: the only step of an extractor whose
    ``ResultsError``, ``ValueError`` or ``OSError`` is a refusal."""
    try:
        return reader(run, **kwargs)
    except (ResultsError, ValueError, OSError) as exc:
        if _MARK_REFUSALS.get():
            raise _ReaderRefusal(exc) from exc
        raise


# ---------------------------------------------------------------------------
# extractors

def _present(run):
    """The output keys of the run: ``run.candidates`` without the input
    file, ``run.outputs`` with it."""
    return run.candidates if run.config_free else run.outputs


def entry_output_keys(entry, run):
    """The keys of ``entry`` the run has, in the entry's key order. In a FLEX
    run that is not spin-orbital, ``spin_charge`` does not read ``chiq``
    (``read_spin_charge`` reads the channel files ``chiq_s`` and ``chiq_c``)
    and ``scf_status`` reads it only when the file exists and the reader
    reads the archives at all (status.py ``_from_flex``: every FLEX status
    output that is a file, unless the run took zero steps without its two
    switches; :func:`_flex_status_reads_archives`). A
    run opened without its input file has its status read from the
    ``scf_status`` file alone (status.py ``read_scf_status``), so
    ``scf_status`` has that key only."""
    present = _present(run)
    keys = tuple(key for key in entry.keys if key in present)
    if entry.name == "scf_status" and run.config_free:
        keys = tuple(key for key in keys if key == "scf_status")
    if (entry.name in ("spin_charge", "scf_status") and not run.config_free
            and run.mode == "FLEX" and not run.spin_orbital):
        read = ("chiq" in present and Path(present["chiq"]).is_file()
                and _flex_status_reads_archives(run))
        if entry.name == "spin_charge" or not read:
            keys = tuple(key for key in keys if key != "chiq")
    return keys


def _flex_steps_mirror(value):
    """The SCF steps a FLEX run without its two switches takes from
    ``IterationMax`` (``int()`` of it, status.py ``_flex_steps``), or None
    when the reader would refuse the value."""
    if isinstance(value, bool) or (isinstance(value, numbers.Real)
                                   and math.isfinite(value) and value >= 0):
        return int(value)
    if isinstance(value, str):
        try:
            steps = int(value)
        except ValueError:
            return None
        return steps if steps >= 0 else None
    return None


def _flex_status_reads_archives(run):
    """Whether ``read_scf_status`` of the FLEX ``run`` may read its archives:
    False only when it certainly returns before them, i.e. zero SCF steps
    without ``flex_hartree_fock`` and ``longitudinal_bond_channels``, the
    steps taken from the status file when there is one, else from
    ``IterationMax`` (status.py ``_from_flex``, ``_from_flex_archives``).
    A non-raising mirror of that test (planning runs outside the refusal
    handling of the readers): whatever cannot be read cleanly counts as
    "may read", and the reader then refuses inside its own call."""
    try:
        switches = [run.param(key, False) for key in _status._FLEX_SWITCHES]
    except ResultsError:
        return True
    if not all(value is False for value in switches):
        return True                     # on, or a value the reader refuses
    try:
        status = _status._flex_status_file(run)
    except (ResultsError, OSError, ValueError):
        return True
    if status is not None:
        return status.iterations != 0
    try:
        steps = _flex_steps_mirror(run.param("IterationMax"))
    except ResultsError:
        return True
    return steps is None or steps != 0


def _plain_fields(result, skip=("source", "meta")):
    return {f.name: getattr(result, f.name) for f in dataclasses.fields(result)
            if f.name not in skip}


def _extract_energy(run, options):
    energy = _read(read_energy, run)
    return Extracted(arrays=(), fields=_plain_fields(energy), sources=(energy.source,),
                     notes=(), legacy_notes=(), provenance=None, meta=energy.meta,
                     reader_args={}, output_keys=entry_output_keys(_BY_NAME["energy"], run))


def _extract_scf_status(run, options):
    status = _read(read_scf_status, run)
    sources = () if status.source is None else (status.source,)
    return Extracted(arrays=(), fields=_plain_fields(status), sources=sources,
                     notes=(), legacy_notes=(), provenance=None, meta=status.meta,
                     reader_args={},
                     output_keys=entry_output_keys(_BY_NAME["scf_status"], run))


# ---------------------------------------------------------------------------
# array checks

#: the dtypes an extractor may return (native byte order)
_ACCEPTED_DTYPES = tuple(np.dtype(t) for t in (
    np.bool_, np.int8, np.int16, np.int32, np.int64, np.uint8, np.uint16,
    np.uint32, np.uint64, np.float32, np.float64, np.complex64, np.complex128))


def _check_arrays(entry, arrays):
    """The ``(name, array, spec, component, component_original)`` rows of
    the entry named ``entry``, checked and in native byte order.

    TypeError (naming the array) for anything but an ndarray of an accepted
    dtype: bool, int8-int64, uint8-uint64, float32, float64, complex64,
    complex128 after conversion to native byte order
    (``a.astype(a.dtype.newbyteorder("="), copy=False)``); object, string,
    bytes, structured, datetime, timedelta, float16 and extended floats are
    refused. RuntimeError (an internal error) for an array whose number of
    axes is 0 (a 0-d value is a field) or differs from its dimensions, and
    for a dimension given two lengths within the entry. An array already in
    native byte order is returned as it is (no copy)."""
    lengths, out = {}, []
    for name, array, spec, component, original in arrays:
        if not isinstance(array, np.ndarray):
            raise TypeError("array {} is a {}, not an ndarray".format(
                name, type(array).__name__))
        native = array.dtype.newbyteorder("=")
        if array.dtype.fields is not None or not any(
                native == accepted for accepted in _ACCEPTED_DTYPES):
            raise TypeError("array {} has dtype {}, which is not exported (bool, "
                            "integer, float32/64 or complex64/128 only)".format(
                                name, array.dtype))
        array = array.astype(native, copy=False)
        dims = tuple(spec.dims)
        if array.ndim == 0 or array.ndim != len(dims):
            raise RuntimeError("array {} has shape {} but dimensions {}".format(
                name, array.shape, dims))
        for dim, length in zip(dims, array.shape):
            if lengths.setdefault(dim, length) != length:
                raise RuntimeError("dimension {} has lengths {} and {}".format(
                    dim_name(entry, dim), lengths[dim], length))
        out.append((name, array, spec, component, original))
    return tuple(out)


class _Rows:
    """The array rows of one extractor call, their names claimed in turn."""

    def __init__(self, entry):
        self.entry = entry
        self.specs = {spec.field: spec for spec in entry.arrays}
        self.names = _Names()
        self.rows = []

    def add(self, field_name, array, component=None, dims=None):
        """Add ``array`` as ``field_name`` (with a dynamic ``component``);
        ``dims`` replaces the template dimensions of the spec, ``{c}`` in
        each standing for the final component."""
        spec = self.specs[field_name]
        name, comp, original = self.names.claim(self.entry.name, field_name, component)
        if dims is not None:
            spec = dataclasses.replace(spec, dims=tuple(d.format(c=comp) for d in dims))
        self.rows.append((name, array, spec, comp, original))

    def add_present(self, result, field_names):
        """Add each named attribute of ``result`` that is not None."""
        for field_name in field_names:
            value = getattr(result, field_name)
            if value is not None:
                self.add(field_name, value)


def _extracted(entry, run, rows, *, fields, sources, meta, reader_args, notes=(),
               legacy_notes=(), provenance=None):
    """The checked :class:`Extracted` of one call. The reader's ``meta`` and
    the ``fields`` keep their ndarrays (read-only copies): the JSON rule of
    the export decides how they are written (small ones as lists, large
    ones as an ``omitted_array`` marker)."""
    return Extracted(arrays=_check_arrays(entry.name, rows.rows), fields=fields,
                     sources=tuple(Path(p) for p in sources), notes=tuple(notes),
                     legacy_notes=tuple(legacy_notes), provenance=provenance,
                     meta=meta, reader_args=reader_args,
                     output_keys=entry_output_keys(entry, run))


def _omitted(field_name, key, reason):
    """The note of an array the reader did not give, with the reader's
    reason (``key``, its ``meta`` key)."""
    return "{} omitted ({}): {}".format(field_name, key, reason)


def _fraction_text(value):
    return "{}/{}".format(value.numerator, value.denominator)


def _vector_text(vector):
    return None if vector is None else tuple(_fraction_text(c) for c in vector)


_ORDER_FOURIER = ("q_frac", "spin_fourier", "spin_amplitude", "charge_fourier",
                  "charge_amplitude")


def _order_arrays(op):
    """The ORDER arrays, fields and notes of ``op`` (OrderParameters):
    ``(rows, fields, notes)`` with ``rows`` as ``(field, array)`` pairs.
    ``q_frac`` becomes float64 ``(nq, 3)``, its exact values ``"p/q"``
    strings in the field ``q_frac_exact``; each None array is omitted, its
    reason (``meta["fourier_unavailable"]``, ``["staggered_unavailable"]``)
    in the notes."""
    rows, notes = [], []
    for name in ("site_of_orbital", "site_positions", "charge", "spin", "moment",
                 "uniform"):
        value = getattr(op, name)
        if value is not None:
            rows.append((name, value))
        elif name == "site_positions":
            notes.append(_omitted(name, "order option",
                                  "the reader gives no site positions (order "
                                  "option site_positions)"))
        else:
            raise RuntimeError("OrderParameters.{} is None".format(name))
    fourier_reason = op.meta.get("fourier_unavailable")
    q_exact = None
    if op.q_frac is not None:
        q_exact = tuple(tuple(_fraction_text(c) for c in q) for q in op.q_frac)
        rows.append(("q_frac", np.array([[float(c) for c in q] for q in op.q_frac],
                                        dtype=np.float64).reshape(-1, 3)))
    for name in _ORDER_FOURIER[1:]:
        if getattr(op, name) is not None:
            rows.append((name, getattr(op, name)))
    missing = [name for name in _ORDER_FOURIER if getattr(op, name) is None]
    if missing:
        notes.append(_omitted(", ".join(missing), "fourier_unavailable",
                              fourier_reason))
    if op.staggered is not None:
        rows.append(("staggered", op.staggered))
    elif "staggered_unavailable" in op.meta:
        notes.append(_omitted("staggered", "staggered_unavailable",
                              op.meta["staggered_unavailable"]))
    else:
        notes.append(_omitted("staggered", "fourier_unavailable", fourier_reason))
    fields = {
        "uniform_norm": op.uniform_norm, "mean_local_moment": op.mean_local_moment,
        "staggered_norm": op.staggered_norm,
        "charge_order_amplitude": op.charge_order_amplitude,
        "spin_ordering_vector": _vector_text(op.spin_ordering_vector),
        "charge_ordering_vector": _vector_text(op.charge_ordering_vector),
        "q_frac_exact": q_exact, "cell_shape": op.cell_shape,
        "lattice_shape": op.lattice_shape, "n_cell": op.n_cell,
        "transverse_available": op.transverse_available,
        "units_text": dict(op.units)}
    return rows, fields, notes


def _order_args(entry, options):
    return {key: options.order_options.get(key)
            for key in _ORDER_OPTIONS_BY_ENTRY[entry.name]}


def _extract_order(entry, run, op, args):
    pairs, fields, notes = _order_arrays(op)
    rows = _Rows(entry)
    for name, value in pairs:
        rows.add(name, value)
    sources = [op.source]
    if isinstance(op.meta.get("geometry"), (str, Path)):
        # UHFk: the Geometry file gives the orbital centres
        sources.append(op.meta["geometry"])
    if "order_floor_residual_file" in op.meta:
        # the convergence record whose residual gives the default order floor
        sources.append(op.meta["order_floor_residual_file"])
    return _extracted(entry, run, rows, fields=fields, sources=sources,
                      meta=op.meta, reader_args=args, notes=notes,
                      legacy_notes=op.meta.get("legacy_notes") or ())


# ---------------------------------------------------------------------------
# UHF extractors

def _extract_uhfr_eigen(run, options):
    entry = _BY_NAME["uhfr_eigen"]
    args = {"with_vectors": bool(options.with_vectors)}
    result = _read(read_uhfr_eigen, run, **args)
    rows = _Rows(entry)
    blocks = tuple(result.energies)
    for block in sorted(blocks):
        rows.add("energies", result.energies[block], block, ["state_{c}"])
    if result.eigenvectors is not None:
        for block in sorted(blocks):
            rows.add("eigenvectors", result.eigenvectors[block], block,
                     ["basis_{c}", "state_{c}"])
    return _extracted(entry, run, rows,
                      fields={"nsite": result.meta["nsite"],
                              "two_sz": result.meta["two_sz"], "blocks": blocks},
                      sources=result.sources, meta=result.meta, reader_args=args)


def _extract_uhfr_green(run, options):
    entry = _BY_NAME["uhfr_green"]
    result = _read(read_uhfr_green, run)
    rows = _Rows(entry)
    rows.add_present(result, ("green", "pairs", "mask"))
    meta = result.meta
    return _extracted(entry, run, rows,
                      fields={key: meta[key]
                              for key in ("nsite", "two_sz", "onebodyg", "index")},
                      sources=(result.source,), meta=meta, reader_args={})


def _extract_uhfr_order(run, options):
    entry = _BY_NAME["uhfr_order"]
    args = _order_args(entry, options)
    return _extract_order(entry, run, _read(read_uhfr_order_parameters, run, **args), args)


def _index_convention(spin_orbital):
    """The orbital index of the UHFk Green function (``uhfk_green``)."""
    if spin_orbital:
        return "interleaved 2*orb+spin (spin-orbital mode; spin axis of length 1)"
    return "spin axis, then orbital"


def _bands_index_convention(spin_orbital):
    """The row index of the UHFk eigenvectors (``bands``): the Hamiltonian's
    basis, which has no separate spin axis."""
    if spin_orbital:
        return ("eigenvector rows: interleaved 2*orb+spin (spin-orbital mode); "
                "columns: the Hamiltonian blocks one after another, unsorted")
    return ("eigenvector rows: spin-block index s * norb + orb; columns: the "
            "Hamiltonian blocks one after another, unsorted")


def _extract_bands(run, options):
    entry = _BY_NAME["bands"]
    args = {"with_vectors": bool(options.with_vectors), "legacy": bool(options.legacy)}
    result = _read(read_bands, run, **args)
    rows = _Rows(entry)
    rows.add_present(result, ("k_index", "k_unit", "k_cart", "energies", "sort_index",
                              "eigenvectors"))
    sources = [result.source]
    if result.meta.get("energy_source") is not None:
        sources.append(result.meta["energy_source"])
    fields = {key: getattr(result, key) for key in (
        "single_reservoir", "mu", "mu_groups", "homo", "lumo", "gap", "spin_orbital")}
    fields["index_convention"] = _bands_index_convention(result.spin_orbital)
    return _extracted(entry, run, rows, fields=fields, sources=sources,
                      meta=result.meta, reader_args=args,
                      legacy_notes=result.meta.get("legacy_notes") or ())


def _extract_uhfk_green(run, options):
    entry = _BY_NAME["uhfk_green"]
    args = {"legacy": bool(options.legacy)}
    result = _read(read_uhfk_green, run, **args)
    rows = _Rows(entry)
    notes = []
    if result.green is not None:
        rows.add("green", result.green)
    else:
        notes.append(_omitted("green", "green_unavailable",
                              result.meta.get("green_unavailable")))
    rows.add("r_index", result.r_index)
    sub = result.sublattice
    if sub is not None:
        rows.add("sublattice__green", sub.green)
        rows.add("sublattice__r_index", sub.r_index)
    fields = {"cell_shape": result.cell_shape,
              "sublattice_cell_shape": None if sub is None else sub.cell_shape,
              "spin_orbital": result.spin_orbital,
              "index_convention": _index_convention(result.spin_orbital),
              "member": result.meta.get("member")}
    return _extracted(entry, run, rows, fields=fields, sources=(result.source,),
                      meta=result.meta, reader_args=args, notes=notes,
                      legacy_notes=result.meta.get("legacy_notes") or ())


def _extract_uhfk_order(run, options):
    entry = _BY_NAME["uhfk_order"]
    args = dict(_order_args(entry, options), legacy=bool(options.legacy))
    return _extract_order(entry, run, _read(read_uhfk_order_parameters, run, **args), args)


# ---------------------------------------------------------------------------
# frequency and momentum axes

#: the note of a frequency axis without values
FREQ_VALUES_UNKNOWN = "frequency values unknown: run started from chi0q_init"


def _freq_arrays(freq):
    """FREQ of the :class:`~hwave.results.FrequencyAxis` ``freq``:
    ``(rows, fields, notes)``, ``rows`` as ``(field, array)`` pairs;
    ``freq_values`` is omitted, with :data:`FREQ_VALUES_UNKNOWN` in the
    notes, when the axis has no values."""
    rows = [("freq_index", freq.index), ("freq_matsubara", freq.matsubara)]
    notes = []
    if freq.values is not None:
        rows.append(("freq_values", freq.values))
    else:
        notes.append(FREQ_VALUES_UNKNOWN)
    fields = {"freq_statistics": freq.statistics, "freq_nmat": freq.nmat,
              "freq_T": freq.T, "freq_static_position": freq.static_position}
    return rows, fields, notes


def _q_arrays(q):
    """QGRID of the :class:`~hwave.results.QGrid` ``q``: ``(rows,
    fields)``."""
    return ([("q_index", q.index), ("q_fractional", q.fractional), ("q_unit", q.unit)],
            {"q_shape": tuple(q.shape)})


#: the dimension of each layout letter of ``chi._LAYOUTS`` other than the
#: orbital letters ``n``/``N``
_LAYOUT_LETTERS = {"2": "spin", "F": "freq", "Q": "q"}
_ORBITAL_DIMS = ("o1", "o2", "o3", "o4")
_DIMS_NOTES = {
    "spin_block": "spin-block index A = s * norb + a",
    "spin_free": "orbitals, spin-independent",
    "spin_diag": "leading spin axis; orbitals per spin",
    "channel": ("a FLEX spin or charge channel: reduced files in the spin-block form "
                "A = s * norb + a, general files over the orbital pairs (a, c, b, d)"),
}


def _sus_dims(sus):
    """``(dims, dims_note)`` of the stored array of the susceptibility
    ``sus`` (any object with ``producer``, ``kind``, ``scheme`` and
    ``spin_layout``): the row of ``chi._LAYOUTS[(producer, kind)]`` with the
    same scheme and spin layout; ``2`` is ``spin``, ``F`` ``freq``, ``Q``
    ``q`` and the orbital letters in turn ``o1`` ... ``o4``. RuntimeError
    (an internal error: the reader accepted the file) when no row
    matches."""
    rows = _LAYOUTS.get((sus.producer, sus.kind), ())
    match = [axes for axes, scheme, layout in rows
             if scheme == sus.scheme and layout == sus.spin_layout]
    if len(match) != 1:
        raise RuntimeError("no single layout of {} {} with scheme {!r} and spin layout "
                           "{!r}".format(sus.producer, sus.kind, sus.scheme,
                                         sus.spin_layout))
    orbitals = iter(_ORBITAL_DIMS)
    dims = tuple(_LAYOUT_LETTERS[a] if a in _LAYOUT_LETTERS else next(orbitals)
                 for a in match[0])
    return dims, _DIMS_NOTES[sus.spin_layout]


def _axes_rows(rows, freq, q):
    """Add FREQ (when ``freq`` is not None) and QGRID to ``rows``;
    ``(fields, notes)``."""
    fields, notes = {}, []
    if freq is not None:
        pairs, fields, notes = _freq_arrays(freq)
        for name, value in pairs:
            rows.add(name, value)
    pairs, q_fields = _q_arrays(q)
    for name, value in pairs:
        rows.add(name, value)
    fields.update(q_fields)
    return fields, notes


def _legacy_notes(meta):
    return meta.get("legacy_notes") or ()


# ---------------------------------------------------------------------------
# RPA and FLEX extractors

def _refuse_compact(sus):
    """The export dims of a susceptibility fix four orbital legs; a compact
    pair-space block (#394) has none, and is never padded with zeros."""
    if sus.meta.get("chi_orbital_layout") == "pairs":
        raise UnsupportedLayoutError(
            "{}: a compact pair-space archive cannot be exported as a {} entry (its "
            "orbital legs are a pair list, not four orbital axes); write the full "
            "susceptibilities with [file.output] chi_full = true, or export "
            "spin_charge".format(sus.source, sus.kind), path=sus.source,
            hint="rerun with [file.output] chi_full = true")
    return sus


def _extract_sus(name, reader, run, options):
    entry = _BY_NAME[name]
    args = {"legacy": bool(options.legacy)}
    sus = _read(reader, run, **args)
    _read(_refuse_compact, sus)
    dims, dims_note = _sus_dims(sus)
    rows = _Rows(entry)
    rows.add("values", sus.values, dims=dims)
    fields, notes = _axes_rows(rows, sus.freq, sus.q)
    fields.update({key: getattr(sus, key) for key in (
        "kind", "producer", "scheme", "spin_layout", "norb", "nd", "chi_convention",
        "spin_orbital")})
    fields["dims_note"] = dims_note
    return _extracted(entry, run, rows, fields=fields, sources=(sus.source,),
                      meta=sus.meta, reader_args=args, notes=notes,
                      legacy_notes=_legacy_notes(sus.meta), provenance=sus.provenance)


def _extract_chi0q(run, options):
    return _extract_sus("chi0q", read_chi0q, run, options)


def _extract_chiq(run, options):
    return _extract_sus("chiq", read_chiq, run, options)


def _extract_spin_charge(run, options):
    entry = _BY_NAME["spin_charge"]
    args = {"legacy": bool(options.legacy)}
    sc = _read(read_spin_charge, run, **args)
    rows = _Rows(entry)
    rows.add_present(sc, ("chi_s", "chi_c", "chi_s_total", "chi_c_total"))
    fields, notes = _axes_rows(rows, sc.freq, sc.q)
    fields.update(su2_residual=sc.su2_residual, convention=sc.convention)
    return _extracted(entry, run, rows, fields=fields, sources=sc.sources,
                      meta=sc.meta, reader_args=args, notes=notes,
                      legacy_notes=_legacy_notes(sc.meta))


def _extract_flex_green(run, options):
    entry = _BY_NAME["flex_green"]
    args = {"legacy": bool(options.legacy)}
    green = _read(read_flex_green, run, **args)
    rows = _Rows(entry)
    rows.add("green", green.green)
    fields, notes = _axes_rows(rows, green.freq, green.q)
    fields.update(beta=green.beta, spin_orbital=green.spin_orbital,
                  index_convention=green.index_convention)
    return _extracted(entry, run, rows, fields=fields, sources=(green.source,),
                      meta=green.meta, reader_args=args, notes=notes,
                      legacy_notes=_legacy_notes(green.meta),
                      provenance=green.provenance)


def _static_dims(static, sigma):
    """The dimensions of ``sigma_static`` by its stored shape (FlexSigma)."""
    if static.shape == sigma.shape:
        return _FLEX_BLOCK
    if static.ndim == 5 and static.shape[1] == 1:
        return ["block", "freq_static", "q", "o1", "o2"]
    if static.ndim == 4:
        return ["block", "q", "o1", "o2"]
    raise RuntimeError("sigma_static has shape {}, not one the reader gives for sigma "
                       "of shape {}".format(static.shape, sigma.shape))


def _extract_flex_sigma(run, options):
    entry = _BY_NAME["flex_sigma"]
    args = {"legacy": bool(options.legacy)}
    sigma = _read(read_flex_sigma, run, **args)
    rows = _Rows(entry)
    rows.add("sigma", sigma.sigma)
    if sigma.sigma_fluct is not None:
        rows.add("sigma_fluct", sigma.sigma_fluct)
    if sigma.sigma_static is not None:
        rows.add("sigma_static", sigma.sigma_static,
                 dims=_static_dims(sigma.sigma_static, sigma.sigma))
    if sigma.sigma_hf_dc is not None:
        rows.add("sigma_hf_dc", sigma.sigma_hf_dc,
                 dims=_static_dims(sigma.sigma_hf_dc, sigma.sigma))
    fields, notes = _axes_rows(rows, sigma.freq, sigma.q)
    fields.update(convention=sigma.convention, cell_shape=sigma.cell_shape,
                  spin_orbital=sigma.spin_orbital,
                  index_convention=sigma.index_convention)
    if sigma.hf_double_counting is not None:
        fields["hf_double_counting"] = sigma.hf_double_counting
    sources = [sigma.source]
    if sigma.meta.get("green") is not None:
        sources.append(Path(sigma.meta["green"]))
    return _extracted(entry, run, rows, fields=fields, sources=sources,
                      meta=sigma.meta, reader_args=args, notes=notes,
                      legacy_notes=_legacy_notes(sigma.meta),
                      provenance=sigma.provenance)


_BOND_FIELDS = ("schema", "spin_orbital", "layout", "block_layout", "n_channels", "norb",
                "nd", "nmat", "cell_shape", "beta", "types", "scf_converged",
                "scf_iterations", "member_shapes")


def _extract_bond_archive(run, options):
    entry = _BY_NAME["bond_archive"]
    args = {"legacy": bool(options.legacy)}
    summary = _read(read_bond_archive_summary, run, **args)
    rows = _Rows(entry)
    rows.add("delta_r", summary.delta_r)
    fields = {key: getattr(summary, key) for key in _BOND_FIELDS}
    fields["member_shapes"] = {key: tuple(value)
                               for key, value in summary.member_shapes.items()}
    return _extracted(entry, run, rows, fields=fields,
                      sources=(summary.source,) + tuple(summary.sidecar_files),
                      meta=summary.meta, reader_args=args,
                      legacy_notes=_legacy_notes(summary.meta),
                      provenance=summary.provenance)


# ---------------------------------------------------------------------------
# hwave_sc extractors

#: the dtype of each eigenvalue-table column: anything else is a bug
_TABLE_DTYPES = {column: np.dtype(np.int64) if column in ("index", "match")
                 else np.dtype(np.float64)
                 for column in ("index", "re", "im", "abs", "match", "w_psi", "w_dx",
                                "w_dy", "w_dz", "w_even_w", "w_odd_w")}

#: the note of a spin-orbital static gap
SO_GAP_NOTE = "gap.dat is not read in spin-orbital runs"


def _extract_pairing_eigenvalues(run, options):
    entry = _BY_NAME["pairing_eigenvalues"]
    args = {"legacy": bool(options.legacy)}
    ev = _read(read_pairing_eigenvalues, run, **args)
    rows = _Rows(entry)
    for column, values in ev.table.items():
        name = "table__" + column
        if column not in _TABLE_DTYPES:
            raise RuntimeError("eigenvalue table column {!r} is not in the registry"
                               .format(column))
        if not isinstance(values, np.ndarray) or values.dtype != _TABLE_DTYPES[column]:
            raise TypeError("array {} has dtype {}, expected {}".format(
                array_name(entry.name, name), getattr(values, "dtype", type(values)),
                _TABLE_DTYPES[column]))
        rows.add(name, values)
    fields = {key: getattr(ev, key) for key in (
        "leading", "leading_imag", "converged", "status", "iteration_converged",
        "frequency", "channel", "spin_orbital", "iteration_value")}
    fields["header"] = dict(ev.header)
    fields["table_columns"] = tuple(ev.table)
    return _extracted(entry, run, rows, fields=fields, sources=(ev.source,),
                      meta=ev.meta, reader_args=args, notes=ev.notes,
                      legacy_notes=_legacy_notes(ev.meta))


_GAP_FIELDS = ("pairing_type", "channel_model", "frequency", "index_convention",
               "spin_orbital", "converged", "spin_weights", "sz_report",
               "sector_weights", "frequency_parity_weights", "pauli_leakage",
               "eigenvalue", "parity_residual")


def _extract_pairing_gap(run, options):
    entry = _BY_NAME["pairing_gap"]
    args = {"legacy": bool(options.legacy), "with_vectors": bool(options.with_vectors)}
    gap = _read(read_pairing_gap, run, **args)
    rows = _Rows(entry)
    dims = ["orb_a", "orb_b", "kx", "ky", "kz"]
    if gap.frequency == "dynamic":
        dims.append("freq")
    rows.add("gap", gap.gap, dims=dims)
    for axis, values in zip(("kx", "ky", "kz"), gap.k_fractional):
        rows.add(axis + "_fractional", values)
    fields, notes = {}, []
    if gap.freq is not None:
        pairs, fields, notes = _freq_arrays(gap.freq)
        for name, value in pairs:
            rows.add(name, value)
    if gap.eigenvectors is not None:
        rows.add("eigenvectors", gap.eigenvectors)
    fields.update({key: getattr(gap, key) for key in _GAP_FIELDS})
    notes = list(gap.meta.get("notes") or ()) + notes
    if gap.spin_orbital and gap.frequency == "static":
        notes.append(SO_GAP_NOTE)
    return _extracted(entry, run, rows, fields=fields, sources=gap.sources,
                      meta=gap.meta, reader_args=args, notes=notes,
                      legacy_notes=_legacy_notes(gap.meta), provenance=gap.provenance)


def _extract_gap_symmetry(run, options):
    entry = _BY_NAME["gap_symmetry"]
    if options.point_group is None:
        raise RuntimeError("gap_symmetry is called without a point group")
    args = {"point_group": options.point_group, "legacy": bool(options.legacy)}
    if options.lattice_tol is not None:
        args["lattice_tol"] = options.lattice_tol
    result = _read(gap_symmetry, run, **args)
    fields = {"point_group": result.point_group, "weights": dict(result.weights),
              "dominant": result.dominant, "labels": dict(result.labels),
              "completeness_residual": result.completeness_residual,
              "tied_irreps": tuple(result.tied_irreps),
              "parity_consistent": result.parity_consistent,
              "frequency": result.frequency, "converged": result.converged}
    return _extracted(entry, run, _Rows(entry), fields=fields, sources=result.sources,
                      meta=result.meta, reader_args=args,
                      notes=result.meta.get("notes") or ())


# ---------------------------------------------------------------------------
# the shared array groups

def _a(field_name, dims, units, *, role="data", description="", optional=False):
    return ArraySpec(field=field_name, dims=tuple(dims), units=units, role=role,
                     description=description, optional=optional)


def _freq(optional=False):
    """FREQ: the Matsubara axis (FrequencyAxis)."""
    return (
        _a("freq_index", ["freq"], "index", role="coordinate", optional=optional,
           description="the stored frequency index"),
        _a("freq_matsubara", ["freq"], "index", role="coordinate", optional=optional,
           description="the Matsubara integer m = n - nmat // 2 (n the stored index)"),
        _a("freq_values", ["freq"], "energy", role="coordinate", optional=True,
           description="the real Matsubara frequency nu or omega of each m (the "
                       "frequency is i times it; omitted when unknown)"),
    )


_FREQ_UNITS = {"freq_T": "energy"}

_QGRID = (
    _a("q_index", ["q", "basis"], "index", role="coordinate",
       description="the integer q mesh index"),
    _a("q_fractional", ["q", "basis"], "reciprocal_fractional", role="coordinate",
       description="q in the reciprocal basis, range [-1/2, 1/2)"),
    _a("q_unit", ["basis", "xyz"], "inverse_length",
       description="the Cartesian step of the q mesh along each reciprocal basis "
                   "vector (b_i / N_i, rows), 2*pi included: q = q_index @ q_unit"),
)

_ORDER = (
    _a("site_of_orbital", ["orb"], "index", description="the site of each orbital"),
    _a("site_positions", ["site", "basis"], "lattice_fractional", optional=True,
       description="the site positions"),
    _a("charge", ["site"], "electrons", description="the charge per site"),
    _a("spin", ["site", "spin_xyz"], "hbar", description="the spin per site"),
    _a("moment", ["site"], "hbar", description="the local moment per site"),
    _a("uniform", ["spin_xyz"], "hbar", description="the uniform spin"),
    _a("q_frac", ["q_order", "basis"], "reciprocal_fractional", role="coordinate",
       optional=True,
       description="the order wave vectors, range (-1/2, 1/2]; exact values in "
                   "the field q_frac_exact"),
    _a("spin_fourier", ["q_order", "spin_xyz"], "hbar", optional=True,
       description="the spin Fourier components"),
    _a("spin_amplitude", ["q_order"], "hbar", optional=True,
       description="the spin Fourier amplitudes"),
    _a("charge_fourier", ["q_order"], "electrons", optional=True,
       description="the charge Fourier components"),
    _a("charge_amplitude", ["q_order"], "electrons", optional=True,
       description="the charge Fourier amplitudes"),
    _a("staggered", ["spin_xyz"], "hbar", optional=True,
       description="the staggered spin"),
)

_ORDER_UNITS = {"uniform_norm": "hbar", "mean_local_moment": "hbar",
                "staggered_norm": "hbar", "charge_order_amplitude": "electrons"}

_SUS_NOTE = "dims from the layout of the file (chi._LAYOUTS)"


def _sus(field_name):
    return (_a(field_name, ["freq", "q", "o1", "o2"], "inverse_energy_per_cell",
               description="the susceptibility; " + _SUS_NOTE),) + _freq() + _QGRID


# every column is optional: the table is empty with solver_mode =
# "iteration", and match is absent in spin-orbital and legacy files
_TABLE = tuple(
    _a("table__" + column, ["eig"], "index" if column in ("index", "match")
       else "dimensionless", optional=True,
       description="the eigenvalue table column " + column)
    for column in ("index", "re", "im", "abs", "match", "w_psi", "w_dx", "w_dy",
                   "w_dz", "w_even_w", "w_odd_w"))

# ``gap`` is optional although ``PairingGap.gap`` is never None today
# (pairing.py PairingGap): the export contract keeps a pairing-gap entry
# without its gap valid (a coordinate-only entry, NetCDF file-level
# coordinates), so a future reader that omits it needs no format change.
_GAP_ARRAYS = (
    _a("gap", ["orb_a", "orb_b", "kx", "ky", "kz"], "arbitrary", optional=True,
       description="the gap of the leading eigenvalue (a trailing freq axis in "
                   "dynamic runs)"),
    _a("kx_fractional", ["kx"], "reciprocal_fractional", role="coordinate",
       description="kx in the reciprocal basis, range [0, 1)"),
    _a("ky_fractional", ["ky"], "reciprocal_fractional", role="coordinate",
       description="ky in the reciprocal basis, range [0, 1)"),
    _a("kz_fractional", ["kz"], "reciprocal_fractional", role="coordinate",
       description="kz in the reciprocal basis, range [0, 1)"),
) + _freq(optional=True) + (
    _a("eigenvectors", ["eig", "orb_a", "orb_b", "kx", "ky", "kz"], "arbitrary",
       optional=True, description="every eigenvector (with_vectors)"),
)

_FLEX_BLOCK = ["block", "freq", "q", "o1", "o2"]

_UHF_MODES = ("UHFr", "UHFk", "FLEX")


def _chiq_applies(run, options):
    """chiq: RPA, or a spin-orbital FLEX run (read_chiq reads FLEX chiq only
    then)."""
    return run.config_free or run.mode == "RPA" or bool(run.spin_orbital)


def _gap_symmetry_applies(run, options):
    return options.point_group is not None


def _entry(name, reader, modes, keys, arrays=(), field_units=None, *,
           extract, config_free_ok=False, applies=None):
    return EntrySpec(name=name, reader=reader, modes=modes, keys=tuple(keys),
                     config_free_ok=config_free_ok, arrays=tuple(arrays),
                     field_units=dict(field_units or {}), extract=extract,
                     applies=applies)


REGISTRY = (
    _entry("energy", "read_energy", _UHF_MODES, ["energy"], (),
           {"total": "energy", "band": "energy", "free_total": "energy",
            "free_band": "energy", "mu": "energy", "ncond": "electrons",
            "sz": "hbar", "sx": "hbar", "sy": "hbar"},
           config_free_ok=True, extract=_extract_energy),
    # the keys are the files read_scf_status may read (status.py; FLEX:
    # FLEX_STATUS_OUTPUTS)
    _entry("scf_status", "read_scf_status", _UHF_MODES,
           ["scf_status", "print_check", "energy", "green", "sigma", "chiq_s", "chiq_c",
            "chi0q", "chiq", "longitudinal_bond"], (),
           {"residual": "dimensionless", "eps": "dimensionless"},
           config_free_ok=True, extract=_extract_scf_status),
    _entry("uhfr_eigen", "read_uhfr_eigen", ("UHFr",),
           ["eigen:sz-free", "eigen:spin-up", "eigen:spin-down"],
           (_a("energies", ["state"], "energy",
               description="the eigenvalues of a block (dimension state_<block>)"),
            _a("eigenvectors", ["basis", "state"], "dimensionless", optional=True,
               description="the eigenvectors of a block (columns; dimensions "
                           "basis_<block>, state_<block>)")),
           extract=_extract_uhfr_eigen),
    _entry("uhfr_green", "read_uhfr_green", ("UHFr",), ["green"],
           (_a("green", ["so_i", "so_j"], "dimensionless",
               description="<c^dag_i c_j> over spin-orbitals"),
            _a("pairs", ["line", "pair_field"], "index",
               description="the index lines of the onebodyg file"),
            _a("mask", ["so_i", "so_j"], "dimensionless",
               description="bool, True where the file has the element (unit "
                           "dimensionless: a flag)")),
           extract=_extract_uhfr_green),
    _entry("uhfr_order", "read_uhfr_order_parameters", ("UHFr",), ["green"], _ORDER,
           _ORDER_UNITS, extract=_extract_uhfr_order),
    _entry("bands", "read_bands", ("UHFk",), ["eigen"],
           (_a("k_index", ["k", "basis"], "index", role="coordinate",
               description="the integer k mesh index"),
            _a("k_unit", ["basis", "xyz"], "inverse_length",
               description="the Cartesian step of the k mesh along each reciprocal "
                           "basis vector (b_i / N_i, rows), 2*pi included: "
                           "k_cart = k_index @ k_unit"),
            _a("k_cart", ["k", "xyz"], "inverse_length", role="coordinate",
               description="the Cartesian k points, 2*pi included"),
            _a("energies", ["k", "band"], "energy", description="the band energies"),
            _a("sort_index", ["k", "band"], "index",
               description="the order that sorts the energies of each k"),
            _a("eigenvectors", ["k", "basis_state", "band"], "dimensionless",
               optional=True, description="the eigenvectors (columns; with_vectors)")),
           {"mu": "energy", "mu_groups": "energy", "homo": "energy", "lumo": "energy",
            "gap": "energy"}, extract=_extract_bands),
    _entry("uhfk_green", "read_uhfk_green", ("UHFk",), ["green"],
           (_a("green", ["r", "spin_i", "orb_i", "spin_j", "orb_j"], "dimensionless",
               optional=True, description="<c^dag c> per lattice vector r"),
            _a("r_index", ["r", "basis"], "index", role="coordinate",
               description="the lattice vector of each r"),
            _a("sublattice__green", ["r_sub", "spin_i", "sorb_i", "spin_j", "sorb_j"],
               "dimensionless", optional=True,
               description="the Green function on the sublattice cell"),
            _a("sublattice__r_index", ["r_sub", "basis"], "index", role="coordinate",
               optional=True, description="the sublattice vector of each r_sub")),
           extract=_extract_uhfk_green),
    _entry("uhfk_order", "read_uhfk_order_parameters", ("UHFk",), ["green"], _ORDER,
           _ORDER_UNITS, extract=_extract_uhfk_order),
    _entry("chi0q", "read_chi0q", ("RPA", "FLEX"), ["chi0q"], _sus("values"),
           _FREQ_UNITS, extract=_extract_chi0q),
    _entry("chiq", "read_chiq", ("RPA", "FLEX"), ["chiq"], _sus("values"),
           _FREQ_UNITS, extract=_extract_chiq, applies=_chiq_applies),
    _entry("spin_charge", "read_spin_charge", ("RPA", "FLEX"), ["chiq", "chiq_s", "chiq_c"],
           (_a("chi_s", ["freq", "q", "orb_a", "orb_b"], "inverse_energy_per_cell",
               description="the spin susceptibility per orbital pair"),
            _a("chi_c", ["freq", "q", "orb_a", "orb_b"], "inverse_energy_per_cell",
               description="the charge susceptibility per orbital pair"),
            _a("chi_s_total", ["freq", "q"], "inverse_energy_per_cell",
               description="the spin susceptibility summed over orbitals"),
            _a("chi_c_total", ["freq", "q"], "inverse_energy_per_cell",
               description="the charge susceptibility summed over orbitals"))
           + _freq() + _QGRID,
           dict(_FREQ_UNITS, su2_residual="dimensionless"),
           extract=_extract_spin_charge),
    _entry("flex_green", "read_flex_green", ("FLEX",), ["green"],
           (_a("green", _FLEX_BLOCK, "inverse_energy",
               description="the Green function G(iw, q)"),) + _freq() + _QGRID,
           dict(_FREQ_UNITS, beta="inverse_energy"), extract=_extract_flex_green),
    _entry("flex_sigma", "read_flex_sigma", ("FLEX",), ["sigma"],
           (_a("sigma", _FLEX_BLOCK, "energy", description="the self-energy"),
            _a("sigma_fluct", _FLEX_BLOCK, "energy", optional=True,
               description="the fluctuation part of the self-energy"),
            _a("sigma_static", ["block", "freq_static", "q", "o1", "o2"], "energy",
               optional=True,
               description="the static part of the self-energy (dims by its stored "
                           "shape)"),
            _a("sigma_hf_dc", ["block", "freq_static", "q", "o1", "o2"], "energy",
               optional=True,
               description="the double-counting self-energy subtracted from the "
                           "Hartree-Fock term to form sigma_static (its dims)")) + _freq() + _QGRID,
           _FREQ_UNITS, extract=_extract_flex_sigma),
    _entry("bond_archive", "read_bond_archive_summary", ("FLEX",), ["longitudinal_bond"],
           (_a("delta_r", ["channel", "basis"], "lattice_vectors",
               description="the bond vector of each channel"),),
           {"beta": "inverse_energy"}, extract=_extract_bond_archive),
    _entry("pairing_eigenvalues", "read_pairing_eigenvalues", None,
           ["eliashberg:eigenvalue"], _TABLE,
           {"leading": "dimensionless", "leading_imag": "dimensionless",
            "iteration_value": "dimensionless"}, extract=_extract_pairing_eigenvalues),
    _entry("pairing_gap", "read_pairing_gap", None,
           ["eliashberg:gap", "eliashberg:gap_npz", "eliashberg:gap_dynamic"],
           _GAP_ARRAYS,
           dict(_FREQ_UNITS, eigenvalue="dimensionless", spin_weights="dimensionless",
                sector_weights="dimensionless", frequency_parity_weights="dimensionless",
                pauli_leakage="dimensionless", parity_residual="dimensionless"),
           extract=_extract_pairing_gap),
    _entry("gap_symmetry", "gap_symmetry", None,
           ["eliashberg:gap", "eliashberg:gap_npz", "eliashberg:gap_dynamic"], (),
           {"weights": "dimensionless", "completeness_residual": "dimensionless"},
           extract=_extract_gap_symmetry, applies=_gap_symmetry_applies),
)

_BY_NAME = {entry.name: entry for entry in REGISTRY}

#: the registry entry names, in registry order
EXPORT_ENTRIES = tuple(entry.name for entry in REGISTRY)

_NO_READER = "no reader in this version"

#: the output keys no entry reads, ``{(mode, key): reason}``
_NOT_EXPORTED = {
    ("UHFr", "initial"): _NO_READER,
    ("UHFr", "fij"): _NO_READER,
    ("UHFk", "initial"): _NO_READER,
    ("UHFk", "rpa"): _NO_READER,
    ("UHFk", "onebodyg"): "not read by this version (issue #357)",
    ("UHFk", "export_hamiltonian"): _NO_READER,
    ("FLEX", "chiq"): ("read_chiq reads the FLEX chiq only in spin-orbital mode; the "
                       "spin and charge channels are exported as spin_charge"),
}

_NEEDS_INPUT = "needs the input file"
_NOT_INCLUDED = "not included"

#: the reason of a FLEX ``chiq`` that is not spin-orbital but spinful (a
#: spin-resolved Transfer file: run.py ``_without_flex_channels_if_spinful``)
_FLEX_SPINFUL_CHIQ = (
    "FLEX writes the spinful chiq here (spin-resolved Transfer file), which "
    "read_chiq reads only in spin-orbital mode; chiq_s and chiq_c are not resolved "
    "(run.meta[\"unresolved_outputs\"])")


# ---------------------------------------------------------------------------
# applicability

def _has_eliashberg(run):
    return isinstance(run.config.get("eliashberg"), Mapping)


def _mode_matches(entry, run):
    if entry.modes is None:
        return _has_eliashberg(run)
    return run.mode in entry.modes


def _configured_extra_keys(run):
    """Output keys configured but never in ``run.outputs``: UHFk
    ``export_hamiltonian`` from ``[file.output]`` (exact case)."""
    if run.mode != "UHFk":
        return ()
    file_table = run.config.get("file")
    output = file_table.get("output") if isinstance(file_table, Mapping) else None
    if isinstance(output, Mapping) and "export_hamiltonian" in output:
        return ("export_hamiltonian",)
    return ()


def _reason_any_mode(key):
    reasons = [reason for (mode, k), reason in _NOT_EXPORTED.items() if k == key]
    return reasons[0] if reasons else _NO_READER


def plan_entries(run, options, include):
    """The entries to call for ``run`` and the ``not_exported`` records.

    With the input file, an entry applies when ``run.mode`` is in its modes
    (for ``modes`` None: the run has an ``[eliashberg]`` table, any mode),
    one of its keys is in ``run.outputs`` and its ``applies`` (when set)
    agrees. Without the input file the mode is ignored: one of its keys must
    be in ``run.candidates``; only ``config_free_ok`` entries are called,
    the others are recorded with ``"needs the input file"``. An applicable
    entry not in ``include`` (a tuple of names, or None for all) is recorded
    with ``"not included"``. Then every output key that no applicable entry
    reads is recorded with its reason from :data:`_NOT_EXPORTED`.

    Returns ``(entries, records)``, the entries in registry order and the
    records as ``{"kind", "name", "reason"}`` dicts."""
    present = _present(run)
    config_free = run.config_free
    to_call, records, read = [], [], set()
    for entry in REGISTRY:
        keys = entry_output_keys(entry, run)
        if not keys:
            continue
        if not config_free and not _mode_matches(entry, run):
            continue
        if entry.applies is not None and not entry.applies(run, options):
            continue
        read.update(keys)
        if include is not None and entry.name not in include:
            records.append({"kind": "entry", "name": entry.name,
                            "reason": _NOT_INCLUDED})
        elif config_free and not entry.config_free_ok:
            records.append({"kind": "entry", "name": entry.name,
                            "reason": _NEEDS_INPUT})
        else:
            to_call.append(entry)
    for key in tuple(present) + _configured_extra_keys(run):
        if key in read:
            continue
        if config_free:
            # a key some entry reads with the input file needs it
            reason = (_NEEDS_INPUT if any(key in entry.keys for entry in REGISTRY)
                      else _reason_any_mode(key))
        elif (run.mode == "FLEX" and key == "chiq"
              and run.meta.get("unresolved_outputs")):
            reason = _FLEX_SPINFUL_CHIQ
        elif (run.mode, key) in _NOT_EXPORTED:
            reason = _NOT_EXPORTED[(run.mode, key)]
        else:
            raise RuntimeError("output key {!r} of a {} run is neither read by an "
                               "export entry nor listed as not exported".format(
                                   key, run.mode))
        records.append({"kind": "output_key", "name": key, "reason": reason})
    return to_call, records
