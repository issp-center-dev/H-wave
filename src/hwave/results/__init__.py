"""Read the outputs of H-wave runs.

Open a run from its input TOML file with :func:`open_run`; ``Run.path(key)``
gives the file the solver wrote for an output key. :func:`read_energy` reads
``energy.dat``; :func:`read_scf_status` gives the convergence status.
:func:`read_uhfr_eigen`, :func:`read_uhfr_green` and
:func:`read_uhfr_order_parameters` read the UHFr eigenstates, Green function
and order parameters. :func:`read_bands`, :func:`read_uhfk_green` and
:func:`read_uhfk_order_parameters` read the UHFk bands, Green function and
order parameters.
:func:`order_parameters_from_density` gives the spin and charge order
parameters of a one-cell density.
:class:`FrequencyAxis` and :class:`QGrid` describe the Matsubara and momentum
axes of the RPA, FLEX and hwave_sc outputs. :func:`read_provenance` reads the
provenance of a spin-orbital archive, and :func:`check_same_run` checks that
such archives come from one run at the configured temperature.
:func:`read_chi0q` and :func:`read_chiq` read the RPA susceptibilities,
:func:`density_block` their spin blocks, and :func:`read_spin_charge` the
spin and charge susceptibilities in one fixed convention; :func:`chi_peak`,
:func:`q_path` and :func:`on_grid` give the static peak, a q path and the
values on the q mesh; for FLEX runs that are not spin-orbital
:func:`read_spin_charge` reads the spin and charge channel files.
:func:`read_flex_green` and :func:`read_flex_sigma` read the FLEX Green
function and self-energy, and :func:`read_bond_archive_summary` describes the
FLEX bond archive from its headers. :func:`read_scf_status` also gives the
convergence status of FLEX runs (from their ``scf_status.dat``, checked
against the input and the convergence record of the outputs; older outputs
without the file are read as before), and :func:`read_energy` reads their
``energy`` file.
:func:`read_pairing_eigenvalues` and :func:`read_pairing_gap` read the
eigenvalues and the gap of hwave_sc (the Eliashberg solver).
:func:`detect_kind` tells what an output file holds, and which programs write
files of that kind, from its content alone (a :class:`FileKind`).
:func:`open_output` opens one output file without the input file of its run;
:func:`read_energy` and :func:`read_scf_status` read such a run, every other
reader needs the input file.
:func:`discover_run` opens the run of a directory (its input file, or else
the output files found there by content), and :func:`find_runs` lists the
H-wave input files under a directory.
:func:`inventory` lists the files of a run, or one file, with their kinds,
archive members and 0-d markers, without loading an array (an
:class:`Inventory`; :meth:`Inventory.to_dict` gives it in the versioned
format ``hwave-results-inventory``, :data:`INVENTORY_SCHEMA` version
:data:`INVENTORY_SCHEMA_VERSION`; :func:`to_jsonable` converts values the
same way).
:func:`scan` tabulates parameters and observables of many runs in a
:class:`ScanTable`, one row per run, with a :class:`Problem` for every cell
that could not be read; :data:`OBSERVABLES` lists its built-in observables
and :data:`DEFAULT_OBSERVABLES` those it reads by default.
:func:`gap_symmetry` decomposes the gap of a one-orbital hwave_sc run into
the irreducible representations of a lattice point group chosen by the
caller (:data:`POINT_GROUPS`: C4v, C6v), as a :class:`GapSymmetry`;
:func:`decompose` does the same for a gap in memory, and
:func:`lattice_point_groups` lists the groups that a run's lattice and k mesh
allow (the Hamiltonian is not checked).
:func:`export` writes one run as a self-describing dataset (format
:data:`EXPORT_FORMAT` version :data:`EXPORT_FORMAT_VERSION`):
``metadata.json`` and ``arrays.npz``, one entry of :data:`EXPORT_ENTRIES`
per reader, with copies of the input files; with ``fmt="netcdf"`` also
``arrays.nc`` (needs the optional extra: ``pip install "hwave[export]"``).
:func:`export_scan` writes a :class:`ScanTable` the same way (content
``"scan"``): one array per ``float``, ``int``, ``bool`` and ``q`` column
(NaN marks a missing cell of a ``float`` or ``q`` column; an ``int`` or
``bool`` column has a mask of its missing cells), and the ``str`` and
``object`` columns, an ``int`` column with a value outside int64, the
problems and the paths of the rows in the metadata.
The format is documented for readers that do not use H-wave (the page
"Exporting a run as arrays with metadata" of the manual).
:func:`plot_bands` draws the UHFk bands along a k path and
:func:`plot_chi_q` the static spin or charge susceptibility along a q path
or on a plane of the q mesh; :func:`plot_order` the sites with their charges
and spins, :func:`plot_gap` a component of a pairing gap on the k mesh and
:func:`plot_scan` columns of a scan table, as matplotlib figures made without pyplot
(needs the optional extra: ``pip install "hwave[plot]"``).
"""
from hwave.results.axes import FrequencyAxis, QGrid
from hwave.results.chi import (
    ChiPeak, QPath, SpinCharge, Susceptibility, chi_peak, density_block, on_grid,
    q_path, read_chi0q, read_chiq, read_spin_charge)
from hwave.results.flex import (
    BondArchiveSummary, FlexGreen, FlexSigma, read_bond_archive_summary, read_flex_green,
    read_flex_sigma)
from hwave.results.discovery import discover_run, find_runs, open_output
from hwave.results.errors import (
    AmbiguousRunError, MissingConfigError, MissingOutputError, ResultsError,
    RunRecordError, UnsupportedLayoutError)
from hwave.results._inventory import (
    INVENTORY_SCHEMA, INVENTORY_SCHEMA_VERSION, Inventory, InventoryEntry, MemberInfo,
    inventory, to_jsonable)
from hwave.results.kinds import FileKind, detect_kind
from hwave.results.order import (
    OrderParameters, cosine_amplitude, order_parameters_from_density,
    sum_rule_tolerance)
from hwave.results.pairing import (
    PairingEigenvalues, PairingGap, read_pairing_eigenvalues, read_pairing_gap)
from hwave.results.provenance import Provenance, check_same_run, read_provenance
from hwave.results._scan import (
    COLUMN_TYPES, DEFAULT_OBSERVABLES, OBSERVABLES, ORDER_OPTION_KEYS, PROBLEM_KINDS,
    SEVERITIES, Problem, ScanTable, scan)
from hwave.results.run import (
    Run, as_run, open_run, read_run_record, run_record_path, write_run_record)
from hwave.results.status import ScfStatus, read_scf_status
from hwave.results.symmetry import (
    POINT_GROUPS, GapSymmetry, decompose, gap_symmetry, lattice_point_groups)
from hwave.results.uhf import (
    Bands, Energy, GreenR, OneBodyG, UHFrEigen, UHFrGreen, read_bands,
    read_energy, read_onebodyg, read_uhfk_green, read_uhfk_order_parameters,
    read_uhfr_eigen, read_uhfr_green, read_uhfr_order_parameters,
    so_density_from_green)
from hwave.results._export import (
    EXPORT_CONTENTS, EXPORT_ENTRIES, EXPORT_FORMAT, EXPORT_FORMAT_VERSION, export)
from hwave.results._scan_export import export_scan
from hwave.results._plots import (
    plot_bands, plot_chi_q, plot_gap, plot_order, plot_scan)

#: the version of the readers' interpretation of the output files
READER_VERSION = "1"

__all__ = [
    "READER_VERSION",
    "Run", "open_run", "as_run", "read_run_record", "write_run_record",
    "run_record_path",
    "ResultsError", "UnsupportedLayoutError", "MissingOutputError",
    "MissingConfigError", "AmbiguousRunError", "RunRecordError",
    "Energy", "read_energy", "ScfStatus", "read_scf_status",
    "UHFrEigen", "read_uhfr_eigen", "UHFrGreen", "read_uhfr_green",
    "read_uhfr_order_parameters",
    "Bands", "read_bands", "GreenR", "read_uhfk_green",
    "read_uhfk_order_parameters", "OneBodyG", "read_onebodyg",
    "so_density_from_green",
    "OrderParameters", "order_parameters_from_density", "sum_rule_tolerance",
    "cosine_amplitude",
    "FrequencyAxis", "QGrid", "Provenance", "read_provenance", "check_same_run",
    "Susceptibility", "read_chi0q", "read_chiq", "density_block", "SpinCharge",
    "read_spin_charge", "ChiPeak", "chi_peak", "QPath", "q_path", "on_grid",
    "FlexGreen", "read_flex_green", "FlexSigma", "read_flex_sigma",
    "BondArchiveSummary", "read_bond_archive_summary",
    "PairingEigenvalues", "read_pairing_eigenvalues", "PairingGap",
    "read_pairing_gap",
    "FileKind", "detect_kind", "open_output", "discover_run", "find_runs",
    "Inventory", "InventoryEntry", "MemberInfo", "inventory", "to_jsonable",
    "INVENTORY_SCHEMA", "INVENTORY_SCHEMA_VERSION",
    "Problem", "ScanTable", "scan", "COLUMN_TYPES", "PROBLEM_KINDS", "SEVERITIES",
    "ORDER_OPTION_KEYS", "OBSERVABLES", "DEFAULT_OBSERVABLES",
    "POINT_GROUPS", "GapSymmetry", "decompose", "gap_symmetry",
    "lattice_point_groups",
    "export", "EXPORT_FORMAT", "EXPORT_FORMAT_VERSION", "EXPORT_CONTENTS",
    "EXPORT_ENTRIES", "export_scan",
    "plot_bands", "plot_chi_q", "plot_order", "plot_gap", "plot_scan",
]
