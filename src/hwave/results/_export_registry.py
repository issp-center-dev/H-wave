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
``missing``, and any part starting with ``dim_``, are reserved.
"""
import dataclasses
import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Callable, Optional

from hwave.results._frozen import _freeze
from hwave.results.status import read_scf_status
from hwave.results.uhf import read_energy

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
        "lambda, residuals)"),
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
_DIM_PREFIX = "dim_"

#: the order options each entry takes (the keys of ``order_options``)
_ORDER_OPTIONS_BY_ENTRY = {"uhfr_order": ("site_positions", "lattice_shape"),
                           "uhfk_order": ("site_of_orbital", "site_positions")}


def _freeze_fields(obj, names):
    for name in names:
        object.__setattr__(obj, name, _freeze(dict(getattr(obj, name))))


@dataclass(frozen=True, kw_only=True)
class ArraySpec:
    """One array of an entry: ``field`` (one part, or a fixed sub-array in
    two parts such as ``table__re``), its dimensions (without the entry
    prefix), its unit (a key of :data:`UNITS`), its role (``"data"`` or
    ``"coordinate"``, written as a NetCDF non-index coordinate), a
    description, and whether the reader may not give it."""
    field: str
    dims: tuple
    units: str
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
    modes: Optional[tuple]
    keys: tuple
    config_free_ok: bool
    arrays: tuple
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
    arrays: tuple
    fields: Mapping
    sources: tuple
    notes: tuple
    legacy_notes: tuple
    provenance: object
    meta: Mapping
    reader_args: Mapping
    output_keys: tuple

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
    if part.startswith(_DIM_PREFIX):
        raise ValueError("{} {!r} starts with the reserved {!r}".format(
            what, part, _DIM_PREFIX))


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
        if _PART.fullmatch(component) is None:
            raise ValueError("component {!r} does not match {}".format(
                component, NAME_PART))
        parts.append(component)
    if parts[-1] in RESERVED_LAST:
        raise ValueError("name {!r} ends with the reserved part {!r}".format(
            "__".join(parts), parts[-1]))
    return "__".join(parts)


def dim_name(entry, dim):
    """``<entry>__dim_<dim>`` (ValueError for a part outside the grammar)."""
    _check_part(entry, "entry")
    _check_part(dim, "dimension")
    return "{}__{}{}".format(entry, _DIM_PREFIX, dim)


def sanitize_component(text):
    """A dynamic component as a name part: lowercase; characters outside
    ``[a-z0-9]`` become ``_``; runs of ``_`` collapsed; leading and trailing
    ``_`` stripped; ``"x"`` when nothing is left."""
    out = re.sub(r"[^a-z0-9]", "_", str(text).lower())
    out = re.sub(r"_+", "_", out).strip("_")
    return out or "x"


def _reserved(component):
    return component in RESERVED_LAST or component.startswith(_DIM_PREFIX)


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
        original text when sanitising changed it, else None. Callers claim
        the originals of one field in sorted order."""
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
        return name, candidate, (component if base != component else None)


# ---------------------------------------------------------------------------
# extractors

def _present(run):
    """The output keys of the run: ``run.candidates`` without the input
    file, ``run.outputs`` with it."""
    return run.candidates if run.config_free else run.outputs


def entry_output_keys(entry, run):
    """The keys of ``entry`` the run has, in the entry's key order. In a FLEX
    run that is not spin-orbital, ``spin_charge`` reads the channel files
    ``chiq_s`` and ``chiq_c``, not ``chiq`` (chi.py ``read_spin_charge``)."""
    present = _present(run)
    keys = tuple(key for key in entry.keys if key in present)
    if (entry.name == "spin_charge" and not run.config_free and run.mode == "FLEX"
            and not run.spin_orbital):
        keys = tuple(key for key in keys if key != "chiq")
    return keys


def _plain_fields(result, skip=("source", "meta")):
    return {f.name: getattr(result, f.name) for f in dataclasses.fields(result)
            if f.name not in skip}


def _extract_energy(run, options):
    energy = read_energy(run)
    return Extracted(arrays=(), fields=_plain_fields(energy), sources=(energy.source,),
                     notes=(), legacy_notes=(), provenance=None, meta=energy.meta,
                     reader_args={}, output_keys=entry_output_keys(_BY_NAME["energy"], run))


def _extract_scf_status(run, options):
    status = read_scf_status(run)
    sources = () if status.source is None else (status.source,)
    return Extracted(arrays=(), fields=_plain_fields(status), sources=sources,
                     notes=(), legacy_notes=(), provenance=None, meta=status.meta,
                     reader_args={},
                     output_keys=entry_output_keys(_BY_NAME["scf_status"], run))


def _pending(run, options):
    raise NotImplementedError("this entry's extractor is not available yet")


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
           description="the Matsubara index n"),
        _a("freq_values", ["freq"], "energy", role="coordinate", optional=True,
           description="the Matsubara frequencies (omitted when unknown)"),
    )


_FREQ_UNITS = {"freq_T": "energy"}

_QGRID = (
    _a("q_index", ["q", "basis"], "index", role="coordinate",
       description="the integer q mesh index"),
    _a("q_fractional", ["q", "basis"], "reciprocal_fractional", role="coordinate",
       description="q in the reciprocal basis, range [-1/2, 1/2)"),
    _a("q_unit", ["basis", "xyz"], "inverse_length",
       description="the Cartesian reciprocal basis vectors (rows), 2*pi included"),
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


_TABLE = tuple(
    _a("table__" + column, ["eig"], "index" if column in ("index", "match")
       else "dimensionless", optional=column not in ("index", "re", "im", "abs"),
       description="the eigenvalue table column " + column)
    for column in ("index", "re", "im", "abs", "match", "w_psi", "w_dx", "w_dy",
                   "w_dz", "w_even_w", "w_odd_w"))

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
    """chiq: RPA, or a spin-orbital FLEX run (FLEX writes chiq only then)."""
    return run.config_free or run.mode == "RPA" or bool(run.spin_orbital)


def _gap_symmetry_applies(run, options):
    return options.point_group is not None


def _entry(name, reader, modes, keys, arrays=(), field_units=None, *,
           config_free_ok=False, extract=_pending, applies=None):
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
    _entry("scf_status", "read_scf_status", _UHF_MODES,
           ["scf_status", "print_check", "energy", "green", "sigma", "chi0q"], (),
           {"residual": "dimensionless", "eps": "dimensionless"},
           config_free_ok=True, extract=_extract_scf_status),
    _entry("uhfr_eigen", "read_uhfr_eigen", ("UHFr",),
           ["eigen:sz-free", "eigen:spin-up", "eigen:spin-down"],
           (_a("energies", ["state"], "energy",
               description="the eigenvalues of a block (dimension state_<block>)"),
            _a("eigenvectors", ["basis", "state"], "dimensionless", optional=True,
               description="the eigenvectors of a block (columns; dimensions "
                           "basis_<block>, state_<block>)"))),
    _entry("uhfr_green", "read_uhfr_green", ("UHFr",), ["green"],
           (_a("green", ["so_i", "so_j"], "dimensionless",
               description="<c^dag_i c_j> over spin-orbitals"),
            _a("pairs", ["line", "pair_field"], "index",
               description="the index lines of the onebodyg file"),
            _a("mask", ["so_i", "so_j"], "dimensionless",
               description="True where the element was written"))),
    _entry("uhfr_order", "read_uhfr_order_parameters", ("UHFr",), ["green"], _ORDER,
           _ORDER_UNITS),
    _entry("bands", "read_bands", ("UHFk",), ["eigen"],
           (_a("k_index", ["k", "basis"], "index", role="coordinate",
               description="the integer k mesh index"),
            _a("k_unit", ["basis", "xyz"], "inverse_length",
               description="the Cartesian reciprocal basis vectors (rows), 2*pi "
                           "included"),
            _a("k_cart", ["k", "xyz"], "inverse_length", role="coordinate",
               description="the Cartesian k points, 2*pi included"),
            _a("energies", ["k", "band"], "energy", description="the band energies"),
            _a("sort_index", ["k", "band"], "index",
               description="the order that sorts the energies of each k"),
            _a("eigenvectors", ["k", "basis_state", "band"], "dimensionless",
               optional=True, description="the eigenvectors (columns; with_vectors)")),
           {"mu": "energy", "mu_groups": "energy", "homo": "energy", "lumo": "energy",
            "gap": "energy"}),
    _entry("uhfk_green", "read_uhfk_green", ("UHFk",), ["green"],
           (_a("green", ["r", "spin_i", "orb_i", "spin_j", "orb_j"], "dimensionless",
               optional=True, description="<c^dag c> per lattice vector r"),
            _a("r_index", ["r", "basis"], "index", role="coordinate",
               description="the lattice vector of each r"),
            _a("sublattice__green", ["r_sub", "spin_i", "sorb_i", "spin_j", "sorb_j"],
               "dimensionless", optional=True,
               description="the Green function on the sublattice cell"),
            _a("sublattice__r_index", ["r_sub", "basis"], "index", role="coordinate",
               optional=True, description="the sublattice vector of each r_sub"))),
    _entry("uhfk_order", "read_uhfk_order_parameters", ("UHFk",), ["green"], _ORDER,
           _ORDER_UNITS),
    _entry("chi0q", "read_chi0q", ("RPA", "FLEX"), ["chi0q"], _sus("values"),
           _FREQ_UNITS),
    _entry("chiq", "read_chiq", ("RPA", "FLEX"), ["chiq"], _sus("values"),
           _FREQ_UNITS, applies=_chiq_applies),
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
           dict(_FREQ_UNITS, su2_residual="dimensionless")),
    _entry("flex_green", "read_flex_green", ("FLEX",), ["green"],
           (_a("green", _FLEX_BLOCK, "inverse_energy",
               description="the Green function G(iw, q)"),) + _freq() + _QGRID,
           dict(_FREQ_UNITS, beta="inverse_energy")),
    _entry("flex_sigma", "read_flex_sigma", ("FLEX",), ["sigma"],
           (_a("sigma", _FLEX_BLOCK, "energy", description="the self-energy"),
            _a("sigma_fluct", _FLEX_BLOCK, "energy", optional=True,
               description="the fluctuation part of the self-energy"),
            _a("sigma_static", ["block", "freq_static", "q", "o1", "o2"], "energy",
               optional=True,
               description="the static part of the self-energy (dims by its stored "
                           "shape)")) + _freq() + _QGRID,
           _FREQ_UNITS),
    _entry("bond_archive", "read_bond_archive_summary", ("FLEX",), ["longitudinal_bond"],
           (_a("delta_r", ["channel", "basis"], "lattice_vectors",
               description="the bond vector of each channel"),),
           {"beta": "inverse_energy"}),
    _entry("pairing_eigenvalues", "read_pairing_eigenvalues", None,
           ["eliashberg:eigenvalue"], _TABLE,
           {"leading": "dimensionless", "leading_imag": "dimensionless",
            "iteration_value": "dimensionless"}),
    _entry("pairing_gap", "read_pairing_gap", None,
           ["eliashberg:gap", "eliashberg:gap_npz", "eliashberg:gap_dynamic"],
           _GAP_ARRAYS,
           dict(_FREQ_UNITS, eigenvalue="dimensionless", spin_weights="dimensionless",
                sector_weights="dimensionless", frequency_parity_weights="dimensionless",
                pauli_leakage="dimensionless", parity_residual="dimensionless")),
    _entry("gap_symmetry", "gap_symmetry", None,
           ["eliashberg:gap", "eliashberg:gap_npz", "eliashberg:gap_dynamic"], (),
           {"weights": "dimensionless", "completeness_residual": "dimensionless"},
           applies=_gap_symmetry_applies),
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
    ("FLEX", "chiq"): ("FLEX writes chiq only in spin-orbital mode; the spin and "
                       "charge channels are exported as spin_charge"),
}

_NEEDS_INPUT = "needs the input file"
_NOT_INCLUDED = "not included"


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
            reason = _reason_any_mode(key)
        elif (run.mode, key) in _NOT_EXPORTED:
            reason = _NOT_EXPORTED[(run.mode, key)]
        else:
            raise RuntimeError("output key {!r} of a {} run is neither read by an "
                               "export entry nor listed as not exported".format(
                                   key, run.mode))
        records.append({"kind": "output_key", "name": key, "reason": reason})
    return to_call, records

