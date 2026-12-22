.. _results_export:

*****************************************
Exporting a run as arrays with metadata
*****************************************

``hwave.results.export`` writes the results of one run as a self-describing
dataset in a new directory: a ``metadata.json`` file, the arrays in
``arrays.npz`` (and, on request, in a NetCDF file ``arrays.nc``), and copies
of the input files. The dataset follows a versioned format,
``hwave-results-export`` version 1, described on this page so that other
programs can read it **without H-wave**: numpy and the ``json`` module are
enough for ``arrays.npz``, xarray for ``arrays.nc``. The planned MCP (Model
Context Protocol) tools of H-wave will hand results over in this format too.
``hwave.results.export_scan`` writes a table of many runs (from
``hwave.results.scan``) in the same format, with the content ``"scan"``
(see :ref:`results_export_scan`).

The first part of this page is a user guide; the second part,
`Format reference`_, is the specification of version 1.

.. contents::
   :local:
   :depth: 2

Quick start
===========

After ``hwave input.toml`` in the directory of the UHFk tutorial
(``docs/tutorial/Hubbard/UHFk``):

.. code-block:: python

   import json
   from pathlib import Path
   import numpy as np
   import hwave.results as hr

   out = hr.export("input.toml", "export")     # a new directory "export"

   meta = json.loads(Path(out, "metadata.json").read_text(encoding="utf-8"))
   arrays = np.load(out / "arrays.npz")
   print(list(meta["entries"]))   # ['energy', 'scf_status', 'bands', 'uhfk_green', 'uhfk_order']
   print(meta["entries"]["energy"]["fields"]["total"])     # -2.26618176354...
   print(arrays["uhfk_order__charge"])     # [1.99 0.01 0.01 1.99]: a charge order
   print(meta["arrays"]["uhfk_order__charge"]["units"])    # electrons

``export`` returns the path of the new directory. Each *entry* of the
export is the result of one reader of ``hwave.results`` (here
``read_energy``, ``read_scf_status``, ``read_bands``, ``read_uhfk_green``
and ``read_uhfk_order_parameters``). An array is stored under the name
``<entry>__<field>``, and ``meta["arrays"][name]`` gives its dimensions,
unit, dtype, shape and SHA-256 digest.

What an export holds
====================

.. code-block:: text

   export/
     metadata.json      every scalar, unit, dimension name, source path and option
     arrays.npz         every array (always written; needs nothing but numpy)
     arrays.nc          the same arrays as NetCDF-4 (only with fmt="netcdf")
     input/             copies of the input TOML and the interaction files
       toml__input.toml.copy
       geometry__geom.dat
       transfer__transfer.dat
       ...

- ``metadata.json`` is written last. **An export is complete only when its
  ``metadata.json`` exists and parses** (see `Destination and staging`_).
- ``arrays.npz`` holds every exported array; ``np.load`` reads it. The
  members are plain ``.npy`` files (no pickled objects).
- ``arrays.nc`` is written in addition to ``arrays.npz`` with
  ``fmt="netcdf"``. It holds the same arrays, so it doubles the disk space
  used; use ``include=`` to export only the entries you need.
- ``input/`` holds copies of the input TOML file and of the files of
  ``[file.input.interaction]``. It is an **archival snapshot**: it cannot
  be run as it is. The TOML file is copied as ``toml__<name>.toml.copy``,
  so that ``find_runs`` does not take the export for a run, and the copies
  have new names. The start files of ``[file.input]`` (``initial``,
  ``onebodyg``, ``geometry_uhf``, ``trans_mod``, ``green_init``,
  ``chi0q_init``, ...) are recorded by name but **not copied**: they can be
  large. See `Input records`_.

Installing the extra for NetCDF
===============================

``fmt="npz"`` (the default) needs nothing beyond H-wave's own dependencies.
``fmt="netcdf"`` needs the optional extra ``export``:

.. code-block:: bash

   pip install "hwave[export]"

The extra installs h5netcdf and h5py, which write ``arrays.nc``, and
xarray and pandas, which read it back. Before a NetCDF export starts,
``export`` checks the four packages and their versions (without importing
them) and raises one ``ImportError`` that lists every missing or
unsupported package with the command that installs them. The supported
ranges are listed under `Optional packages`_.

From a source checkout of H-wave, install the extra with
``pip install -e ".[export]"``, or with Poetry ``poetry install -E export``.

Arguments
=========

.. code-block:: python

   hr.export(target, dest, *, fmt="npz", include=None, copy_inputs=True,
             deterministic=False, legacy=False, with_vectors=False,
             order_options=None, point_group=None, lattice_tol=None,
             base_dir=None, input_file=None, strict=False)

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Argument
     - Meaning
   * - ``target``
     - The run: a ``Run``, the path of its input TOML file (opened with
       ``open_run(target, base_dir=base_dir)``) or its directory (opened
       with ``discover_run(target, input_file=input_file,
       base_dir=base_dir)``). Any other file raises ``ValueError``; a
       dangling symlink, or a path that does not exist given with
       ``input_file``, raises ``FileNotFoundError``. A run opened without
       its input file exports ``energy``, and ``scf_status`` when its
       ``scf_status`` file is present, only.
   * - ``dest``
     - The new directory. It **must not exist**: an existing path of any
       kind (a directory, even empty, a file, a symlink, a dangling
       symlink) raises ``FileExistsError``; there is no overwrite option.
       Its parent must be an existing directory (``FileNotFoundError``
       otherwise).
   * - ``fmt``
     - ``"npz"`` or ``"netcdf"`` (``arrays.npz`` and ``arrays.nc``).
   * - ``include``
     - ``None`` (every applicable entry) or an iterable of entry names
       (`Entries`_). A plain string is refused (``TypeError``); unknown or
       repeated names raise ``ValueError``. The entries are always written
       in registry order.
   * - ``copy_inputs``
     - ``True``: copy the input files into ``input/``. ``False``: hash
       them only (size and SHA-256 are recorded, ``input/`` is not
       created).
   * - ``deterministic``
     - ``True``: leave out the time stamp and the environment, so that the
       export can be compared byte by byte (`Determinism`_).
   * - ``legacy``
     - Passed to the readers that take it: read outputs written by older
       versions of H-wave with the assumptions listed in their
       ``legacy_notes``.
   * - ``with_vectors``
     - Passed to ``read_uhfr_eigen``, ``read_bands`` and
       ``read_pairing_gap``: export the eigenvectors too (large).
   * - ``order_options``
     - A mapping with keys of ``hr.ORDER_OPTION_KEYS``: ``site_positions``
       (finite reals, shape ``(n, 3)``), ``site_of_orbital`` (1-d integers
       ≥ 0), ``lattice_shape`` (a list, tuple or 1-d array of three
       positive integers; another length is a ``ValueError``) and
       ``order_floor`` (a finite real ≥ 0, see :doc:`results_scan`);
       ``bool`` is refused as a number. ``uhfr_order`` takes
       ``site_positions``, ``lattice_shape`` and ``order_floor``,
       ``uhfk_order`` ``site_of_orbital``, ``site_positions`` and
       ``order_floor``. A key that no planned entry (applicable and
       included) takes is recorded in ``options.order_options_ignored``
       with a ``UserWarning``; a key taken by an entry whose reader then
       refuses is not "ignored".
   * - ``point_group``
     - ``"C4v"`` or ``"C6v"`` (``hr.POINT_GROUPS``): also export
       ``gap_symmetry`` for an ``hwave_sc`` run. ``include`` with
       ``"gap_symmetry"`` needs it. For a run without an ``[eliashberg]``
       table nothing more is exported, without a warning.
   * - ``lattice_tol``
     - Passed to ``gap_symmetry``; allowed only together with
       ``point_group``. When it is not given, the reader's default
       (``1e-6``) is used and recorded as ``options.lattice_tol_effective``.
   * - ``base_dir``, ``input_file``
     - Passed to ``open_run`` / ``discover_run``. Not allowed with a
       ``Run`` (it was opened with its own); ``input_file`` only with a
       directory. ``options.base_dir`` records the argument;
       ``entries[...].reader_args.base_dir`` the base directory the readers
       used (the run's root when it was set by an argument, also for a
       ``Run`` opened with ``base_dir=``; otherwise ``null``).
   * - ``strict``
     - ``False``: an entry whose reader refuses is skipped and recorded;
       ``True``: the reader's error is raised (`Errors and warnings`_).
       A refusal can depend on the run (e.g. ``order_options`` that do not
       fit its lattice): pass ``strict=True``, or check
       ``metadata["skipped"]``, when every entry must be present.

Every argument is checked before the run is opened: ``ValueError`` or
``TypeError`` for a bad value, ``FileExistsError`` or ``FileNotFoundError``
for ``dest``, ``ImportError`` for the extra. Nothing is read or written
then.

Reading an export without H-wave
================================

With numpy and json
-------------------

After ``hwave input.toml``, ``hwave_sc input.toml`` and
``hr.export("input.toml", "export", fmt="netcdf")`` in the directory of the
superconductivity tutorial (``docs/tutorial/Hubbard/SC``, here on an 8×8
mesh: ``CellShape = [8, 8, 1]``, ``Nmat = 64``):

.. code-block:: python

   import json
   import numpy as np

   with open("export/metadata.json", encoding="utf-8") as f:
       meta = json.load(f)
   assert meta["format"] == "hwave-results-export" and meta["format_version"] == 1

   arrays = np.load("export/arrays.npz")
   name = "spin_charge__chi_s_total"
   info = meta["arrays"][name]
   print(info["dims"], info["units"])
   # ['spin_charge__dim_freq', 'spin_charge__dim_q'] inverse_energy_per_cell

   chi = arrays[name]                                    # complex128, [freq, q]
   fields = meta["entries"]["spin_charge"]["fields"]
   static = fields["freq_static_position"]               # the position of iw = 0
   q = arrays["spin_charge__q_fractional"]               # [q, basis]
   i = np.argmax(chi[static].real)
   print(q[i], chi[static, i].real)                      # [-0.5 0. 0.] 3.63008476...

In ``arrays.npz`` every array keeps its dtype (complex stays complex,
bool stays bool, integers keep their width). The dimension names of an
array are in ``meta["arrays"][name]["dims"]``, its scalar companions (here
the static position) in ``meta["entries"][entry]["fields"]``.

With xarray
-----------

.. code-block:: python

   import xarray as xr

   ds = xr.open_dataset("export/arrays.nc", engine="h5netcdf")

   # a complex array is stored as two real variables
   name = "spin_charge__chi_s_total"
   chi = ds[name + "__real"] + 1j * ds[name + "__imag"]
   print(chi.dims, ds[name + "__real"].attrs["units"])

   # select by the Matsubara index: make it the index of the frequency dimension
   chi = chi.swap_dims({"spin_charge__dim_freq": "spin_charge__freq_matsubara"})
   static = chi.sel(spin_charge__freq_matsubara=0)
   i = int(static.real.argmax("spin_charge__dim_q"))
   # q_fractional has the dimensions [q, basis]: take it from the dataset
   print(ds["spin_charge__q_fractional"][i].values, float(static[i].real))

   # every complex array of the file, recombined
   pairs = {v.attrs["complex_name"] for v in ds.data_vars.values() if "complex_name" in v.attrs}
   values = {n: ds[n + "__real"] + 1j * ds[n + "__imag"] for n in sorted(pairs)}
   ds.close()

The axes (``freq_matsubara``, ``q_fractional``, ``k_cart``, ...) are
*non-index* coordinates: ``.sel`` works on a dimension only after
``swap_dims`` (a 1-d coordinate) or ``set_index``. A coordinate with two
dimensions, such as ``q_fractional`` ``[q, basis]``, cannot be an index;
find the position with numpy and use ``.isel``. Such two-dimensional
coordinates are coordinates of the dataset but not of a data array that
lacks one of their dimensions (``q_fractional`` ``[q, basis]`` is not a
coordinate of ``chi_s_total`` ``[freq, q]``): take them from ``ds``. Bool
arrays come back as bool (they are stored as int8 with the attribute
``dtype = "bool"``). To see the values as stored (int8 0 and 1, the
coordinates as plain variables), open the file with
``xr.open_dataset(..., decode_cf=False)``.

.. _results_export_scan:

Scan tables
===========

``export_scan`` writes a ``ScanTable`` (from ``scan``, see
:doc:`results_scan`) as a dataset of the same format, with ``content =
"scan"``: ``metadata.json``, ``arrays.npz`` and, with ``fmt="netcdf"``,
``arrays.nc``. The table is all that is written: the runs' output files are
not read again, and no input file is copied.

.. code-block:: python

   import hwave.results as hr

   table = hr.scan(hr.find_runs("runs"), params=["T"],
                   observables=["lambda", "chi_s_max", "chi_s_min_static"])
   out = hr.export_scan(table, "scan_export")

Arguments of export_scan
------------------------

.. code-block:: python

   hr.export_scan(table, dest, *, fmt="npz", deterministic=False, units=None)

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Argument
     - Meaning
   * - ``table``
     - A ``ScanTable``. Anything else raises ``TypeError``. A
       ``table.meta["builtin_columns"]`` that is not a tuple of distinct
       column names, each a built-in observable whose column has the
       built-in type, raises ``ValueError``.
   * - ``dest``
     - The new directory, as for ``export``: it must not exist
       (``FileExistsError``), and its parent must be a directory
       (``FileNotFoundError``).
   * - ``fmt``
     - ``"npz"`` or ``"netcdf"``; ``"netcdf"`` needs the extra ``export``
       (`Installing the extra for NetCDF`_).
   * - ``deterministic``
     - ``True``: leave out the time stamp and the environment
       (`Determinism`_). One table exported to ``/tmp/a/out`` and to
       ``/tmp/b/out`` gives identical ``metadata.json`` and ``arrays.npz``.
   * - ``units``
     - ``None`` or a mapping from column name to a unit key of `Units`_,
       or ``None`` to clear a unit. Only ``int``, ``float`` and ``q``
       columns take a unit; a ``q`` column takes ``reciprocal_fractional``
       or ``inverse_length`` only. A name that is not a column, a unit
       outside the vocabulary or a column of another type raises
       ``ValueError``; a value that is not a mapping, ``TypeError``.

Every argument is checked before anything is created, and every value of
the metadata is converted before the first file is written. On any error
nothing is left behind and the error propagates. ``export_scan`` emits no
warning. The export is staged and renamed like that of a run
(`Destination and staging`_).

Scan columns
------------

Each column becomes an array or a list of values in the metadata,
according to its type (``table.types[name]``):

.. list-table::
   :header-rows: 1
   :widths: 18 37 45

   * - Type
     - Stored as
     - Missing cell
   * - ``float``
     - ``scan__<part>``, float64 ``[row]``
     - NaN. A NaN value of the table is NaN too, so the two cannot be told
       apart (the table itself cannot tell them apart either).
   * - ``int``, every value in int64
     - ``scan__<part>``, int64 ``[row]``, and the mask
       ``scan__<part>__missing``, bool ``[row]`` (always written)
     - 0 in the array, True in the mask.
   * - ``int``, a value outside int64
     - the metadata: ``scan.columns[i].values``
     - ``null``. **Every** present value of the column is written as
       ``{"integer": "<decimal digits, sign included>"}``, the values inside
       int64 included, and the record's ``note`` says so.
   * - ``bool``
     - ``scan__<part>``, bool ``[row]``, and its mask
       ``scan__<part>__missing``
     - False in the array, True in the mask.
   * - ``q``
     - ``scan__<part>``, float64 ``[row, basis]``
     - a row of NaN.
   * - ``str``, ``object``
     - the metadata: ``scan.columns[i].values``
     - ``null``.

Only ``int`` and ``bool`` columns have a mask. A ``float`` or ``q`` column
marks a missing cell with NaN.

The values in the metadata are written by the JSON rule
(`JSON values and limits`_), after these conversions of each cell: a
``datetime`` becomes ``{"isoformat": "...", "type": "datetime"}``, a
``date`` or ``time`` the same with ``"type": "date"`` or ``"time"``; a tuple
becomes a list, converted element by element; an integer outside int64
becomes ``{"integer": "<digits>"}``. These conversions apply to the cells of
the columns only. ``scan.meta`` follows the general JSON rule, where a large
integer stays a JSON number.

Row ``i`` of every array is row ``i`` of the table, of the ``values`` lists
and of ``scan.row_paths``. There is no row coordinate.

Scan array names
----------------

An array is ``scan__<part>`` (a mask ``scan__<part>__missing``), and the
dimensions are ``scan__dim_row`` and, with a ``q`` column only,
``scan__dim_basis``. ``<part>`` is the column name made a name part:
lowercased, each run of characters outside ``[a-z0-9]`` made one ``_``,
leading and trailing ``_`` removed (``x`` when nothing is left). A part
that starts with ``dim_`` gets the prefix ``x_``; a part ``real``, ``imag``
or ``missing`` gets ``_2``; a part an earlier column took gets ``_2``,
``_3``, ... (the first number free). A part therefore depends on the
columns before it: do not build an array name, but match the record of
``scan.columns`` by its ``name`` and read its ``array`` field (and
``missing_array`` for the mask). ``column_original`` holds the column name when it
differs from the part (``T`` → ``t``), else ``null``.

Scan units
----------

A column listed in ``table.meta["builtin_columns"]`` (the columns ``scan``
read with a built-in observable) gets the unit of that observable, with
``units_source = "builtin"``. ``units=`` sets or clears the unit of any
``int``, ``float`` or ``q`` column (``units_source = "argument"``). Every
other column has ``units`` and ``units_source`` ``null``: a custom column,
a parameter, or any column of a table made by hand (without
``builtin_columns``). The built-in units:

.. _results_export_scan_units:

.. list-table::
   :header-rows: 1
   :widths: 32 38 30

   * - Column
     - Unit
     - Range of q
   * - ``scf_status``
     - none
     -
   * - ``scf_converged``
     - none
     -
   * - ``scf_residual``
     - ``dimensionless``
     -
   * - ``scf_iterations``
     - ``dimensionless``
     -
   * - ``energy_total``
     - ``energy``
     -
   * - ``ncond``
     - ``electrons``
     -
   * - ``mu``
     - ``energy``
     -
   * - ``m_uniform``
     - ``hbar``
     -
   * - ``m_staggered``
     - ``hbar``
     -
   * - ``m_ordering_q``
     - ``reciprocal_fractional``
     - ``(-1/2, 1/2]``
   * - ``mean_local_moment``
     - ``hbar``
     -
   * - ``charge_order``
     - ``electrons``
     -
   * - ``charge_order_q``
     - ``reciprocal_fractional``
     - ``(-1/2, 1/2]``
   * - ``lambda``
     - ``dimensionless``
     -
   * - ``chi_s_max``
     - ``inverse_energy_per_cell``
     -
   * - ``chi_s_max_q``
     - ``reciprocal_fractional``
     - ``[-1/2, 1/2)``
   * - ``chi_s_min_static``
     - ``inverse_energy_per_cell``
     -
   * - ``chi_c_max``
     - ``inverse_energy_per_cell``
     -
   * - ``chi_c_max_q``
     - ``reciprocal_fractional``
     - ``[-1/2, 1/2)``
   * - ``chi_c_min_static``
     - ``inverse_energy_per_cell``
     -
   * - ``gap_symmetry``
     - none
     -
   * - ``gap_symmetry_weight``
     - ``dimensionless``
     -

The range of a ``q`` column (``q_range``) is recorded only while its unit
stays ``reciprocal_fractional``; ``units=`` with ``inverse_length`` drops
it. A mask has the unit ``dimensionless``. A column without a unit has
``units: null`` in its column and array records, and its NetCDF variables
have no ``units`` attribute.

The scan block of metadata.json
-------------------------------

The top-level keys of a scan export, in this order: ``format``,
``format_version``, ``content`` (``"scan"``), ``reader_version``,
``hwave_version``, ``created``, ``deterministic``, ``options`` (``fmt`` and
``units``, the argument by the JSON rule or ``null``), ``paths``,
``files``, ``conventions``, ``scan``, ``arrays``, ``truncation_notes``,
``environment``. ``files``, ``arrays``, ``truncation_notes`` and
``environment`` are as for a run; ``conventions`` has ``units``, ``names``,
``bool_netcdf``, ``roles``, ``missing``, ``paths`` and ``json``, the texts
of the rules of this section.

``scan`` has these keys, in this order:

- ``rows``: the number of rows.
- ``row_path_column``: ``"path"`` when the table has a ``str`` column named
  ``path`` (every table from ``scan`` has one), else ``null``.
- ``row_paths``: per row, the path-map key of its ``path`` cell when the
  cell is an absolute path; ``null`` for a missing cell, a path given as
  relative text (a target that could not be opened keeps the text as
  given), or a table without a path column.
- ``builtin_columns``: ``table.meta["builtin_columns"]`` as a list (``[]``
  when the table has none).
- ``columns``: one record per column, in table order, with exactly these
  keys in this order: ``name``, ``type``, ``part``, ``column_original``,
  ``storage`` (``"array"`` or ``"metadata"``), ``array`` and
  ``missing_array`` (array names, or ``null``), ``units``, ``units_source``
  (``"builtin"``, ``"argument"`` or ``null``), ``q_range`` (text or
  ``null``), ``values`` (a list for the metadata storage, else ``null``),
  ``undefined_rows`` (the rows where the observable does not apply to the
  run, ``table.undefined[name]``; ``[]`` when none) and ``note`` (text or
  ``null``).
- ``problems``: ``table.problems``, each with the keys ``row``,
  ``column``, ``columns``, ``kind``, ``severity``, ``message``,
  ``exception``, in this order.
- ``meta``: ``table.meta`` by the JSON rule. Its path values become
  path-map keys.

The lists of ``scan`` are built element by element, so the list limits of
the JSON rule apply to their elements, never to the lists themselves.
``scan.meta`` is the only block that may be replaced to fit the size limit
(the hint of the error is "export fewer rows or columns").

In ``arrays``, the records have ``entry = "scan"`` and ``role`` ``"data"``
or ``"mask"``. In ``metadata.json`` a mask is linked to its column through
``scan.columns[*].missing_array``; the records of ``arrays`` have no
``mask_of``. ``mask_of`` is an attribute of NetCDF variables only: in
``arrays.nc`` a mask is an int8 variable with the attributes
``dtype = "bool"`` and ``mask_of`` (the name of the masked array, e.g.
``scan__nmat``). There are no coordinates.

Scan paths
----------

A scan has no root directory: ``paths.source_root`` and
``paths.source_root_absolute`` are ``null``. ``paths.files`` maps every
absolute row path and every path in ``table.meta`` (as a path-map key: the
absolute POSIX path, normalised lexically, symlinks not resolved) to
``{"export_relative": <the path relative to the export directory, or null
on another drive>, "outside_root": null}``. The relative form starts from
the real directory of the export, as for a run.

What a scan export does not hold
--------------------------------

Compared with the export of a run, a scan export has no ``input/``
directory (nothing is copied or hashed) and no ``inventory_schema_version``,
``source``, ``entries``,
``skipped``, ``not_exported``, ``inputs``, ``changed_during_export`` or
``inventory`` key. The values come from the table alone: export each run
with ``export`` when its arrays are needed.

Reading a scan export
---------------------

With numpy and json (the ``scan`` export of the worked example of
:doc:`results_plots`):

.. code-block:: python

   import json
   import numpy as np

   with open("analysis/scan/metadata.json", encoding="utf-8") as f:
       meta = json.load(f)
   assert meta["format"] == "hwave-results-export" and meta["content"] == "scan"
   arrays = np.load("analysis/scan/arrays.npz")
   columns = {c["name"]: c for c in meta["scan"]["columns"]}

   def column(name):
       """The values of a column: an array (masked where missing) or a list."""
       c = columns[name]
       if c["storage"] == "metadata":
           return c["values"]                 # None where missing
       values = arrays[c["array"]]
       if c["missing_array"] is not None:     # int and bool columns
           return np.ma.masked_array(values, mask=arrays[c["missing_array"]])
       return values                          # float and q: NaN where missing

   print(column("T"), column("lambda"))   # [0.25 0.3  0.35] [0.2237677  0.17493452 0.13987165]
   print(column("gap_symmetry"))          # ['B1', 'B1', 'B1']
   print(columns["chi_s_max"]["units"])   # inverse_energy_per_cell

With xarray, from an export with ``fmt="netcdf"``:

.. code-block:: python

   import xarray as xr

   # assumes a table scanned with params=["T", "Nmat"] (for scan__nmat)
   # and exported with export_scan(table, "scan_export", fmt="netcdf")
   ds = xr.open_dataset("scan_export/arrays.nc", engine="h5netcdf")
   lam = ds["scan__lambda"]                    # dimension scan__dim_row
   print(lam.values, lam.attrs["units"])       # dimensionless
   # an int column with its mask: NaN where missing
   nmat = ds["scan__nmat"].where(~ds["scan__nmat__missing"])
   ds.close()

Format reference
================

This section specifies ``hwave-results-export`` version 1 for the content
``"run"`` (one run); the content ``"scan"`` is specified in
:ref:`results_export_scan`. A reader should check ``format``,
``format_version`` and ``content`` first.

Files
-----

- ``metadata.json``: UTF-8 JSON, written by
  ``json.dumps(meta, indent=1, ensure_ascii=False, allow_nan=False)`` plus
  a newline; it never contains ``NaN`` or ``Infinity`` literals.
- ``arrays.npz``: a ZIP file (stored, not compressed; ZIP64) of ``.npy``
  members ``<array name>.npy``, written without pickles; every member has
  the time stamp 1980-01-01 00:00:00 and mode 0644.
- ``arrays.nc`` (``fmt="netcdf"`` only): NetCDF-4/HDF5, see
  `NetCDF layout`_.
- ``input/``: see `Input records`_.

The top level of metadata.json
------------------------------

The keys, in this order:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Key
     - Value
   * - ``format``, ``format_version``, ``content``
     - ``"hwave-results-export"``, ``1``, ``"run"`` (an export of a scan
       table has ``"scan"`` and the keys of :ref:`results_export_scan`).
   * - ``reader_version``, ``inventory_schema_version``, ``hwave_version``
     - The version of the readers of ``hwave.results`` (``"1"``), of the
       embedded inventory (``1``) and of H-wave (``hwave.__version__`` of
       the code that wrote the export, as in the other H-wave provenance
       records).
   * - ``created``, ``deterministic``
     - The UTC time of the export (ISO 8601, seconds), ``null`` with
       ``deterministic``; the option itself.
   * - ``options``
     - ``fmt``, ``include`` (a list in registry order, or ``null``),
       ``copy_inputs``, ``legacy``, ``with_vectors``, ``order_options``,
       ``order_options_ignored`` (sorted), ``point_group``,
       ``lattice_tol``, ``lattice_tol_effective`` (``null`` without a
       point group), ``strict``, ``base_dir`` (the argument as a path-map
       key, or ``null``).
   * - ``source``
     - ``input_path`` (a path-map key or ``null``), ``mode``,
       ``spin_orbital``, ``config_source``, ``base_dir_source`` of the run.
   * - ``paths``
     - The path map (`Paths`_).
   * - ``files``
     - ``{"arrays.npz": {"members": n}}``, and with NetCDF
       ``"arrays.nc": {"variables": n, "dimensions": m, "writer":
       "h5netcdf"}``. ``n`` may be 0.
   * - ``conventions``
     - Texts that repeat the rules of this page: ``units`` (the unit
       vocabulary, `Units`_), ``names``, ``complex_netcdf``,
       ``bool_netcdf``, ``paths``, ``json``.
   * - ``entries``
     - One object per exported entry, in registry order (below).
   * - ``arrays``
     - One object per array, in the order written (below).
   * - ``skipped``
     - The entries whose reader refused:
       ``{"entry", "output_keys", "error", "message"}`` (``error`` the
       class name of the exception). Check it, or export with
       ``strict=True``, when an entry must be present.
   * - ``not_exported``
     - What was not exported and why: ``{"kind", "name", "reason"}`` with
       ``kind`` ``"entry"`` (``"not included"``, ``"needs the input
       file"``), ``"output_key"`` (an output no entry reads, `Outputs that
       are not exported`_; ``"needs the input file"`` for an output that
       an entry reads only with it) or ``"input"`` (``"the run was opened
       without its input file"``). An entry that does not apply to the run
       is not listed.
   * - ``inputs``
     - The input records (`Input records`_).
   * - ``changed_during_export``
     - Source files that changed while the export ran
       (`Changed source files`_).
   * - ``truncation_notes``
     - Every value shortened by a limit of the JSON rule
       (`JSON values and limits`_); ``[]`` when none.
   * - ``inventory``
     - The inventory of the run (``hr.inventory(run).to_dict()``, format
       ``hwave-results-inventory`` version 1) **unchanged**: its own path
       rule (paths relative to ``path_base``, absolute outside it) and its
       own strings for non-finite numbers (``"nan"``, ``"inf"``). The JSON
       rule and the limits of this page do not apply to it.
   * - ``environment``
     - ``{"python", "numpy"}``, plus ``"h5netcdf"`` and ``"h5py"`` with
       ``fmt="netcdf"`` (the versions that wrote ``arrays.nc``; an npz
       export never lists them). ``null`` with ``deterministic``.

``entries[<entry>]`` has the keys ``reader`` (the public function called),
``reader_args`` (the keyword arguments passed, plus ``base_dir``, the base
directory the readers used as a path-map key, or ``null``), ``output_keys``
(the output keys of the run the entry reads), ``sources`` (the files the
reader actually read, as path-map keys: they may include files that are
not outputs, such as the Geometry file of ``uhfk_order``, or that belong
to another entry, such as the energy file of ``bands`` or the convergence
record that gives the default ``order_floor`` of ``uhfr_order`` and
``uhfk_order``), ``arrays`` (the names of its arrays), ``fields`` (the
scalar results), ``units`` (``{field: unit key}`` for the fields that have
a unit), ``notes`` (free text from the export and the reader: e.g. why an
array is missing), ``legacy_notes``, ``provenance`` (the provenance record
of a spin-orbital archive, or ``null``) and ``meta`` (the reader's own
``meta``, by the JSON rule; it may hold notes of its own, e.g.
``homo_lumo_note``, which are not copied into ``notes``).

``arrays[<name>]`` has the keys ``entry``, ``field``, ``component`` and
``component_original`` (``null`` unless the name has a dynamic component),
``dims`` (the full dimension names), ``shape``, ``dtype`` (numpy's
``dtype.str``, e.g. ``"<c16"``), ``units`` (a unit key), ``role``
(``"data"`` or ``"coordinate"``), ``description``, ``sha256`` (of the
raw buffer of the array in C order and in the byte order of its ``dtype``,
i.e. ``np.ascontiguousarray(a).tobytes()``; not of the ``.npy`` member,
which adds a header), ``netcdf`` (``{"name": ...}``, ``{"real":
..., "imag": ...}``, or ``null`` without NetCDF) and ``netcdf_coordinate``
(``"variable"``, ``"file"`` or ``null``, `NetCDF layout`_).

Entries
-------

The registry lists 17 entries, in this order (``hr.EXPORT_ENTRIES``). An
entry is exported when the run's mode is among its modes (the ``hwave_sc``
entries: any mode, when the input has an ``[eliashberg]`` table) and one
of its output keys was written. In a run opened without its input file the
mode is ignored, ``energy`` is read, ``scf_status`` only from its
``scf_status`` file (the other status sources need the input), and every
other entry with an output present is listed in ``not_exported`` as "needs
the input file".

.. _results_export_entries:

.. list-table::
   :header-rows: 1
   :widths: 18 30 17 35

   * - Entry
     - Reader (keyword arguments)
     - Modes
     - Output keys (any of)
   * - ``energy``
     - ``read_energy``
     - UHFr, UHFk, FLEX; also without the input file
     - ``energy``
   * - ``scf_status``
     - ``read_scf_status``
     - UHFr, UHFk, FLEX; without the input file only from ``scf_status``
     - ``scf_status``, ``print_check``, ``energy``, ``green``, ``sigma``,
       ``chiq_s``, ``chiq_c``, ``chi0q``, ``chiq`` (FLEX: when the reader
       reads it, below), ``longitudinal_bond``
   * - ``uhfr_eigen``
     - ``read_uhfr_eigen`` (``with_vectors``)
     - UHFr
     - ``eigen:sz-free``, ``eigen:spin-up``, ``eigen:spin-down``
   * - ``uhfr_green``
     - ``read_uhfr_green``
     - UHFr
     - ``green``
   * - ``uhfr_order``
     - ``read_uhfr_order_parameters`` (``site_positions``,
       ``lattice_shape``, ``order_floor``)
     - UHFr
     - ``green``
   * - ``bands``
     - ``read_bands`` (``with_vectors``, ``legacy``)
     - UHFk
     - ``eigen``
   * - ``uhfk_green``
     - ``read_uhfk_green`` (``legacy``)
     - UHFk
     - ``green``
   * - ``uhfk_order``
     - ``read_uhfk_order_parameters`` (``site_of_orbital``,
       ``site_positions``, ``order_floor``, ``legacy``)
     - UHFk
     - ``green``
   * - ``chi0q``
     - ``read_chi0q`` (``legacy``)
     - RPA, FLEX
     - ``chi0q``
   * - ``chiq``
     - ``read_chiq`` (``legacy``)
     - RPA; FLEX in spin-orbital mode
     - ``chiq``
   * - ``spin_charge``
     - ``read_spin_charge`` (``legacy``)
     - RPA, FLEX
     - ``chiq``; FLEX (not spin-orbital): ``chiq_s``, ``chiq_c``
   * - ``flex_green``
     - ``read_flex_green`` (``legacy``)
     - FLEX
     - ``green``
   * - ``flex_sigma``
     - ``read_flex_sigma`` (``legacy``)
     - FLEX
     - ``sigma``
   * - ``bond_archive``
     - ``read_bond_archive_summary`` (``legacy``)
     - FLEX
     - ``longitudinal_bond``
   * - ``pairing_eigenvalues``
     - ``read_pairing_eigenvalues`` (``legacy``)
     - any, with ``[eliashberg]``
     - ``eliashberg:eigenvalue``
   * - ``pairing_gap``
     - ``read_pairing_gap`` (``legacy``, ``with_vectors``)
     - any, with ``[eliashberg]``
     - ``eliashberg:gap``, ``eliashberg:gap_npz``, ``eliashberg:gap_dynamic``
   * - ``gap_symmetry``
     - ``gap_symmetry`` (``point_group``, ``legacy``, ``lattice_tol``)
     - as ``pairing_gap``, only with ``point_group``
     - as ``pairing_gap``

Arrays and fields of each entry
-------------------------------

Each array is written as ``<entry>__<field>``; below, the field, its
dimensions (without the prefix ``<entry>__dim_``), its unit and the dtype
H-wave gives today (the dtype actually written is in
``arrays[name].dtype``). "(c)" marks a coordinate (role
``"coordinate"``). An array that the reader cannot give (unavailable in the
files) is left out, with the reason in the entry's ``notes``; an array
that was not requested (``with_vectors``) or does not apply to the run (a
sublattice array of a run without SubShape) is simply absent, without a
note. Every array is bool, int8 to int64, uint8 to uint64, float32,
float64, complex64 or complex128, in the byte order of its ``dtype``. The
fields are scalars or small structures in ``entries[<entry>].fields``; the
unit of a field is in ``entries[<entry>].units``. An ndarray inside the
fields or the ``meta`` is written by the JSON rule: as nested lists up to
4096 numeric elements, otherwise as an ``omitted_array`` marker (not a
truncation, so not listed in ``truncation_notes``).

The dimension ``basis`` is the axis index *i* of the lattice vectors
**a**\ :sub:`i` (``site_positions``, ``r_index``, ``delta_r``) or of the
reciprocal vectors **b**\ :sub:`i` (``q_*``, ``k_*``, ``q_frac``), as the
unit says; ``xyz`` is the Cartesian axis.

Three groups of arrays are shared:

FREQ (the Matsubara axis)
   ``freq_index`` int64 ``[freq]`` index (c; the stored index *n* in
   [0, ``nmat``), in stored order); ``freq_matsubara`` int64 ``[freq]``
   index (c; the Matsubara integer *m* = *n* − ``nmat`` // 2);
   ``freq_values`` float64 ``[freq]`` energy (c; the real number ν or ω of
   each frequency, which is *i* times it; left out, with the note "frequency values unknown: run
   started from chi0q_init", when an RPA run started from
   ``chi0q_init``). Fields ``freq_statistics`` (``"boson"`` or
   ``"fermion"``), ``freq_nmat``, ``freq_T`` (energy; ``null`` when
   unknown), ``freq_static_position`` (the position of the static
   frequency on a bosonic axis; ``null`` when it is not stored and on a
   fermionic axis).

QGRID (the momentum mesh)
   ``q_index`` int64 ``[q, basis]`` index (c); ``q_fractional`` float64
   ``[q, basis]`` reciprocal_fractional (c, range [−½, ½)); ``q_unit``
   float64 ``[basis, xyz]`` inverse_length (the Cartesian step of the mesh
   along each reciprocal basis vector, ``b_i / N_i`` as rows, 2π included:
   the Cartesian q is ``q_index @ q_unit``, not ``q_fractional @
   q_unit``). Field ``q_shape``.

ORDER (spin and charge order)
   ``site_of_orbital`` int64 ``[orb]`` index; ``site_positions`` float64
   ``[site, basis]`` lattice_fractional (only when given or known);
   ``charge`` float64 ``[site]`` electrons; ``spin`` float64 ``[site,
   spin_xyz]`` hbar; ``moment`` float64 ``[site]`` hbar; ``uniform``
   float64 ``[spin_xyz]`` hbar; ``q_frac`` float64 ``[q_order, basis]``
   reciprocal_fractional (c, range (−½, ½]; the exact values as ``"p/q"``
   strings in the field ``q_frac_exact``); ``spin_fourier`` complex128
   ``[q_order, spin_xyz]`` hbar; ``spin_amplitude`` float64 ``[q_order]``
   hbar; ``charge_fourier`` complex128 ``[q_order]`` electrons;
   ``charge_amplitude`` float64 ``[q_order]`` electrons; ``staggered``
   complex128 ``[spin_xyz]`` hbar. Fields ``uniform_norm``,
   ``mean_local_moment``, ``staggered_norm`` (hbar),
   ``charge_order_amplitude`` (electrons), ``spin_ordering_vector``,
   ``charge_ordering_vector`` (three ``"p/q"`` strings, the components in
   the reciprocal basis in (−½, ½], as ``q_frac``; ``null`` when there is
   none), ``q_frac_exact``,
   ``cell_shape``, ``lattice_shape``, ``n_cell``, ``transverse_available``,
   ``units_text`` (the reader's units in words).

The entries:

``energy``
   No array. Fields ``values`` (every line of the energy file as
   ``[key, value]`` pairs, in file order), ``total``, ``band``,
   ``free_total``, ``free_band``, ``mu`` (energy), ``ncond`` (electrons),
   ``sz``, ``sx``, ``sy`` (hbar), ``solver``.

``scf_status``
   No array. Fields ``status``, ``converged``, ``residual`` and ``eps``
   (dimensionless; ``residual`` may be non-finite), ``iterations``,
   ``iteration_max``, ``residual_definition``, ``source_kind``, ``note``.

``uhfr_eigen``
   Per block ``b`` (``sz-free``, ``spin-up``, ``spin-down``; written as the
   component ``sz_free``, ``spin_up``, ``spin_down``): ``energies__<b>``
   float64 ``[state_<b>]`` energy; with ``with_vectors``
   ``eigenvectors__<b>`` complex128 ``[basis_<b>, state_<b>]``
   dimensionless (eigenvectors as columns; the energies ascending). The
   basis of ``sz-free`` is the spin-orbitals ``site + Nsite * spin``, that
   of ``spin-up`` and ``spin-down`` the sites. Fields ``nsite``,
   ``two_sz``, ``blocks`` (the original block names).

``uhfr_green``
   ``green`` complex128 ``[so_i, so_j]`` dimensionless
   (:math:`\langle c^\dagger_i c_j\rangle` over the spin-orbitals
   ``site + Nsite * spin``); ``pairs`` int64 ``[line, pair_field]`` index
   (the columns ``i, s, j, t`` of each line of the file, in file order);
   ``mask`` bool ``[so_i, so_j]`` dimensionless (true where the file has
   the element).
   Fields ``nsite``, ``two_sz``, ``onebodyg``, ``index``.

``uhfr_order``, ``uhfk_order``
   ORDER.

``bands``
   ``k_index`` int64 ``[k, basis]`` index (c); ``k_unit`` float64
   ``[basis, xyz]`` inverse_length (the Cartesian step of the mesh along
   each reciprocal basis vector, ``b_i / N_i`` as rows, 2π included);
   ``k_cart`` float64 ``[k, xyz]`` inverse_length (c, equal to ``k_index
   @ k_unit``); ``energies`` float64 ``[k, band]`` energy (unsorted: the
   blocks of the Hamiltonian one after another); ``sort_index`` int64
   ``[k, band]`` index (``np.argsort(energies, axis=1, kind="stable")``);
   with ``with_vectors`` ``eigenvectors`` complex128 ``[k, basis_state,
   band]`` dimensionless (column ``l`` belongs to ``energies[k, l]``).
   Fields ``single_reservoir``, ``mu``, ``mu_groups``, ``homo``, ``lumo``,
   ``gap`` (energy), ``spin_orbital``, ``index_convention``.

``uhfk_green``
   ``green`` complex128 ``[r, spin_i, orb_i, spin_j, orb_j]``
   dimensionless (left out when the file has none, with the reason in
   ``notes``); ``r_index`` int64 ``[r, basis]`` index (c; ``(rx, ry, rz)``
   with each in [0, N\ :sub:`i`), ``r = rz + Nz (ry + Ny rx)``); for a
   sublattice run also ``sublattice__green`` ``[r_sub, spin_i, sorb_i,
   spin_j, sorb_j]`` and ``sublattice__r_index`` ``[r_sub, basis]`` (c).
   Fields ``cell_shape``, ``sublattice_cell_shape``, ``spin_orbital``,
   ``index_convention``, ``member``.

``chi0q``, ``chiq``
   ``values`` complex128 inverse_energy_per_cell; its dimensions follow the
   stored layout: ``spin`` for a spin axis, ``freq``, ``q``, and ``o1`` …
   ``o4`` for the orbital axes in order; the field ``dims_note`` (also an
   attribute of ``values`` in NetCDF) explains the orbital index by the
   field ``spin_layout``: ``spin_block`` (every ``chiq``; a spinful
   bubble) ``"spin-block index A = s * norb + a"``, ``spin_free``
   ``"orbitals, spin-independent"``, ``spin_diag`` ``"leading spin axis;
   orbitals per spin"``. The ``reduced`` scheme has two orbital axes, the
   ``general`` scheme four, ordered over the orbital pairs ``(a, c), (b,
   d)``: the density element is ``o1 = o2``, ``o3 = o4``. The sign is that
   of ``chi0 = -(T/N) Σ G G``, positive at the static frequency, the same
   for every susceptibility. FREQ (boson) and QGRID. Fields ``kind``,
   ``producer``, ``scheme``, ``spin_layout``, ``norb``, ``nd``,
   ``chi_convention``, ``spin_orbital``, ``dims_note``. A compact
   archive of a general FLEX run on the same-site pair space
   (:ref:`rpa_chiq_pair_space`) has no four orbital legs and the exporter
   refuses it: with ``strict=False`` (the default) the entry is skipped,
   with one UserWarning and a record in ``metadata["skipped"]``; with
   ``strict=True`` the export fails. Rerun FLEX with ``[file.output]
   chi_full = true``, or leave ``chi0q`` out with ``include=`` (the
   ``spin_charge`` entry exports a compact run).

``spin_charge``
   ``chi_s``, ``chi_c`` complex128 ``[freq, q, orb_a, orb_b]``;
   ``chi_s_total``, ``chi_c_total`` complex128 ``[freq, q]`` (the sums
   over all orbital pairs); inverse_energy_per_cell, in the convention of
   ``read_spin_charge`` (spin-up row, no factor 1/2). FREQ and QGRID.
   Fields ``su2_residual`` (dimensionless), ``convention``.

``flex_green``
   ``green`` complex128 ``[block, freq, q, o1, o2]`` inverse_energy; FREQ
   (fermion) and QGRID. Fields ``beta`` (inverse_energy),
   ``spin_orbital``, ``index_convention``.

``flex_sigma``
   ``sigma`` and ``sigma_fluct`` complex128 ``[block, freq, q, o1, o2]``
   energy; ``sigma_static`` energy with the dimensions of its stored shape:
   ``[block, freq_static, q, o1, o2]`` (``freq_static`` of length 1),
   ``[block, freq, q, o1, o2]`` or ``[block, q, o1, o2]``. For a run with
   ``flex_hf_double_counting`` other than ``"none"`` also ``sigma_hf_dc``
   complex128 energy, the matrix subtracted from the Hartree-Fock term to
   form ``sigma_static``, with the dimensions of ``sigma_static``. FREQ and QGRID.
   Fields ``convention``, ``cell_shape``, ``spin_orbital``,
   ``index_convention``, and with ``sigma_hf_dc`` also
   ``hf_double_counting`` (the scheme).

``bond_archive``
   ``delta_r`` int64 ``[channel, basis]`` lattice_vectors. Fields
   ``schema``, ``spin_orbital``, ``layout``, ``block_layout``,
   ``n_channels``, ``norb``, ``nd``, ``nmat``, ``cell_shape``, ``beta``
   (inverse_energy), ``types``, ``scf_converged``, ``scf_iterations``,
   ``member_shapes``. Only the headers of the archive are exported, not its
   susceptibility arrays.

``pairing_eigenvalues``
   One array per column ``c`` of the eigenvalue table: ``table__<c>``
   ``[eig]``; ``index`` and ``match`` int64 index; ``re``, ``im``, ``abs``
   and the weights ``w_psi``, ``w_dx``, ``w_dy``, ``w_dz``, ``w_even_w``,
   ``w_odd_w`` float64 dimensionless. Every column is optional: the table
   is empty with ``solver_mode = "iteration"``, ``match`` is absent in
   spin-orbital and legacy files, and a weight column is there only when
   the file has it. Fields ``leading``, ``leading_imag``, ``iteration_value``
   (dimensionless), ``converged``, ``status``, ``iteration_converged``,
   ``frequency``, ``channel``, ``spin_orbital``, ``header``,
   ``table_columns``.

``pairing_gap``
   ``gap`` complex128 ``[orb_a, orb_b, kx, ky, kz]``, with a trailing
   ``freq`` in dynamic runs, unit arbitrary (an eigenvector; ``orb_a`` and
   ``orb_b`` run over ``2 norb`` spin-block indices ``A = spin * norb +
   orb`` in spin-orbital runs); ``kx_fractional``,
   ``ky_fractional``, ``kz_fractional`` float64 ``[kx]``, ``[ky]``,
   ``[kz]`` reciprocal_fractional (c, range [0, 1)); FREQ (fermion) in
   dynamic runs; with ``with_vectors`` ``eigenvectors`` complex128
   ``[eig, orb_a, orb_b, kx, ky, kz]`` arbitrary. Fields
   ``pairing_type``, ``channel_model``, ``frequency``,
   ``index_convention``, ``spin_orbital``, ``converged``,
   ``spin_weights``, ``sz_report``, ``sector_weights``,
   ``frequency_parity_weights``, ``pauli_leakage``, ``eigenvalue``,
   ``parity_residual`` (the weights and residuals dimensionless). In a
   spin-orbital static run only ``gap.npz`` is read (note "gap.dat is not
   read in spin-orbital runs").

``gap_symmetry``
   No array. Fields ``point_group``, ``weights`` (dimensionless),
   ``dominant``, ``labels``, ``completeness_residual`` (dimensionless),
   ``tied_irreps``, ``parity_consistent``, ``frequency``, ``converged``.

Index conventions: in ``uhfk_green`` the field ``index_convention`` is
``"spin axis, then orbital"``, or in spin-orbital mode ``"interleaved
2*orb+spin (spin-orbital mode; spin axis of length 1)"``. In ``bands`` it
describes the eigenvector rows, which have no spin axis: ``"eigenvector
rows: spin-block index s * norb + orb; columns: the Hamiltonian blocks one
after another, unsorted"``, or in spin-orbital mode ``"eigenvector rows:
interleaved 2*orb+spin (spin-orbital mode); columns: the Hamiltonian
blocks one after another, unsorted"``.

Outputs that are not exported
-----------------------------

These output keys are listed in ``not_exported`` (kind ``"output_key"``)
when the run's input configures them, whether or not their file exists
(nothing reads a missing file; the change report then records it as
``"missing"`` only if an exported entry reads that key):

.. list-table::
   :header-rows: 1
   :widths: 12 35 53

   * - Mode
     - Output key
     - Reason
   * - UHFr
     - ``initial``, ``fij``
     - no reader in this version
   * - UHFk
     - ``initial``, ``rpa``, ``export_hamiltonian``
     - no reader in this version
   * - UHFk
     - ``onebodyg``
     - not read by this version (issue #357)
   * - FLEX
     - ``chiq`` (not spin-orbital, no file)
     - read_chiq reads the FLEX chiq only in spin-orbital mode; the spin
       and charge channels are exported as ``spin_charge``
   * - FLEX
     - ``chiq`` (not spin-orbital, spin-resolved Transfer file, no file)
     - FLEX writes the spinful chiq here, which read_chiq reads only in
       spin-orbital mode; ``chiq_s`` and ``chiq_c`` are not resolved
       (``run.meta["unresolved_outputs"]``)

A FLEX ``chiq`` file that exists is read by ``scf_status`` (its convergence
record), so it is not listed here, unless the run took zero SCF steps
without ``flex_hartree_fock`` and ``longitudinal_bond_channels`` (zero
iterations in the status file, or ``IterationMax`` 0 without one): then
``read_scf_status`` reads no archive, and the file, left over from an
earlier run, is listed with the reason above.

In a run opened without its input file, an output that an entry reads only
with the input file (e.g. ``print_check``) has the reason "needs the input
file".

Units
-----

Every array and field unit is one of these keys (also in
``conventions.units``):

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Key
     - Meaning
   * - ``energy``
     - the energy unit of the Transfer (hopping) file
   * - ``inverse_energy``
     - its inverse (G(iω), β)
   * - ``inverse_energy_per_cell``
     - inverse energy per (super)cell: the orbitals of a supercell are
       counted, so totals scale with the SubShape volume (χ, χ0)
   * - ``hbar``
     - spin in units of ħ, the convention of ``Sz`` in ``energy.dat``
   * - ``electrons``
     - number of electrons
   * - ``dimensionless``
     - a pure number (⟨c†c⟩, eigenvectors of Hermitian matrices, weights,
       λ, residuals, flags)
   * - ``arbitrary``
     - the normalisation of an eigenvector (the ``hwave_sc`` gap)
   * - ``index``
     - an integer index or label
   * - ``reciprocal_fractional``
     - coordinates in the reciprocal basis, 2π excluded (range stated per
       array)
   * - ``inverse_length``
     - Cartesian wave vector, 2π included, inverse of the Geometry length
       unit
   * - ``lattice_fractional``
     - coordinates in units of the lattice vectors
   * - ``lattice_vectors``
     - integer multiples of the lattice vectors

Names
-----

- An array is ``<entry>__<field>[__<component>]``, a dimension
  ``<entry>__dim_<d>``. Every part matches ``[a-z0-9]+(_[a-z0-9]+)*``, so
  ``__`` occurs only as a separator; a field may have two fixed parts
  (``sublattice__green``, ``table__re``).
- No array name ends with the part ``real``, ``imag`` or ``missing``, and
  no entry or field part starts with ``dim_``. A dynamic component (below)
  that would be reserved gets a numbered suffix: ``dim_x`` becomes
  ``dim_x_2``, which cannot collide with a dimension name (an array name
  with a component has three or more parts, a dimension name two).
- Dimensions are never shared across entries: ``chi0q__dim_q`` and
  ``chiq__dim_q`` are two dimensions, even when they have the same length.
  Within an entry a dimension has one length.
- Dynamic components (the UHFr block names) are escaped: lowercased;
  characters outside ``[a-z0-9]`` become ``_``; runs of ``_`` collapse;
  leading and trailing ``_`` are removed; an empty result is ``x``; a
  reserved result or a name already taken gets ``_2``, ``_3``, ... (the
  originals are processed in sorted order). ``arrays[name].component``
  holds the escaped text and ``component_original`` the original whenever
  they differ (``sz-free`` → ``sz_free``).
- Complex arrays: in ``arrays.npz`` they stay complex. In NetCDF the array
  ``<name>`` becomes the two variables ``<name>__real`` and
  ``<name>__imag`` (with the dtype of the real part), which is why the
  final parts ``real`` and ``imag`` are reserved.

NetCDF layout
-------------

``arrays.nc`` is one NetCDF-4/HDF5 file with everything in the root group,
written with h5netcdf (not through xarray):

- Global attributes: ``format``, ``format_version``, ``content``,
  ``metadata_file = "metadata.json"``, ``complex_rule``, ``bool_rule``;
  and ``coordinates`` when needed (below). Attributes are strings or
  integers; there is no empty (None) attribute.
- Dimensions ``<entry>__dim_<d>`` with their lengths. h5netcdf creates a
  dimension of length 0 as *unlimited*; xarray reads it as an ordinary
  dimension of length 0.
- Variables: a bool, integer or real array under its array name; a complex
  array as ``<name>__real`` and ``<name>__imag`` with the attributes
  ``complex_name = "<name>"`` and ``part = "real"`` or ``"imag"``; a bool
  array as int8 with the attribute ``dtype = "bool"`` (xarray decodes it to
  bool, other readers see 0 and 1).
- Attributes of every variable: ``units``, ``entry``, ``field``,
  ``description``; ``dims_note`` on ``values`` of ``chi0q`` and ``chiq``
  (not on their axes); ``component_original`` when the name was escaped.
- Coordinates: every coordinate variable has ``hwave_role =
  "coordinate"``. A data variable lists, in its ``coordinates`` attribute,
  the coordinate variables of its entry whose dimensions are all
  dimensions of the data variable (the CF rule for auxiliary coordinates),
  so xarray makes them non-index coordinates
  (``arrays[name].netcdf_coordinate = "variable"``; e.g. the FREQ axes of
  a susceptibility). A coordinate variable that no data variable lists
  (e.g. ``q_index`` ``[q, basis]``, ``r_index`` ``[r, basis]``, the axes
  of an entry with coordinates only) is named in the file-level
  ``coordinates`` attribute, which xarray also promotes to a coordinate of
  the dataset and does not show in ``ds.attrs`` (``netcdf_coordinate =
  "file"``).
- An export without arrays gives a valid file with the global attributes
  only.

JSON values and limits
----------------------

Outside the embedded ``inventory`` (which keeps the rules of its own
format), values are written by one rule:

- ``null``, booleans, integers and strings as they are; numpy scalars as
  their Python value.
- A finite float as a number; a non-finite float as
  ``{"nonfinite": "nan"}``, ``{"nonfinite": "inf"}`` or
  ``{"nonfinite": "-inf"}``; a complex number as ``{"real": ..., "imag":
  ...}`` by the same rule.
- A fraction as ``"p/q"``; bytes as ``{"bytes_hex": "..."}``; a path as its
  path-map key (`Paths`_).
- A mapping, and a record with named fields, as an object **sorted by
  key** (exception: the energy ``values`` are ``[key, value]`` pairs in
  file order). A list or tuple as a
  list in its order; a set as a list sorted by the compact JSON text of
  each element.
- A small numeric array (at most 4096 elements) as nested lists; a larger
  one, or one that is not numeric, as ``{"omitted_array": {"shape":
  [...], "dtype": "..."}}`` (the arrays of an entry are in
  ``arrays.npz``, not here). This is not a truncation and is not listed in
  ``truncation_notes``.

Limits apply to the ``fields``, ``meta``, ``notes``, ``legacy_notes``,
``provenance`` and ``reader_args`` of the entries, and to ``skipped``,
``inputs`` and ``options``:

- a string longer than 16 384 UTF-8 bytes is cut on a character boundary
  and ends with ``"…[truncated <n> bytes]"``;
- a list over 10 000 items becomes ``{"truncated": {"kind": "list",
  "length": n}}``; a mapping over 1 000 keys ``{"truncated": {"kind":
  "mapping", "keys": n}}``; nesting deeper than 32 levels
  ``{"truncated": {"kind": "depth", "depth": 32}}``;
- when the whole ``metadata.json`` would exceed 64 MiB, the ``meta``
  blocks of the entries, then their ``fields``, are replaced, largest
  first (by their compact JSON size), by ``{"truncated": {"kind": "size",
  "bytes": n}}`` until it fits; a replacement is made only when it makes
  the written file (with its ``truncation_notes`` record) smaller. If it
  still does not fit, the export fails with ``ValueError`` and leaves
  nothing.

Each truncation adds a record to ``truncation_notes``:
``{"json_path": <RFC 6901 JSON pointer, e.g. "/entries/bands/meta/notes/3">,
"kind": "string" | "list" | "mapping" | "depth" | "size", "entry": <entry
name, or null outside entries>}``. A limit never skips an entry.

Free text (``notes``, ``skipped[].message``) has the absolute path of the
run's root directory removed (``<root>/`` becomes empty, ``<root>`` alone
``.``); it may still name a file outside the root by its absolute path.

Paths
-----

Every source path written outside ``inventory`` (``sources``, the input
records, ``options.base_dir``, ``reader_args.base_dir``,
``source.input_path``, provenance sources,
and the path-valued fields of the readers' ``meta`` listed below) is a
**path-map key**: the inventory's form, POSIX relative to the run's
root directory when inside it, absolute POSIX otherwise. ``paths`` maps
these keys to the export:

- ``source_root``: the run's root relative to the export directory
  (POSIX), or ``null`` when it cannot be computed (another drive);
- ``source_root_absolute``: the absolute POSIX root (also the
  inventory's ``path_base``);
- ``files``: ``{key: {"export_relative": <POSIX path relative to the
  export directory, or null on another drive>, "outside_root": bool}}``,
  sorted by key.

The relative forms start from the real directory of the export (its
parent with symlinks resolved), because ``..`` is followed physically;
source paths are taken lexically, as in the inventory. (On macOS ``/tmp``
is a symlink to ``/private/tmp``: an export written under ``/tmp`` gets
relative forms that start from ``/private/tmp``.) Files inside the
export (``arrays.npz``, ``arrays.nc``, ``input/...``) are relative POSIX
to the export directory and appear only in ``files`` and
``inputs[].copied_as``.

The path-valued fields of the readers' ``meta`` (``*`` is every item of
a list, ``{}`` every key of a mapping) are written as path-map keys too:

- ``scf_status``: ``meta.sources.*``, ``meta.residual_from``, and the keys
  (not the values) of ``meta.payload_kind``, ``meta.map_iteration`` and
  ``meta.hf_density_error`` (FLEX runs);
- ``chi0q``, ``chiq``: ``meta.block_layout.file``;
- ``spin_charge``: ``meta.extra_members[].source``;
- ``flex_sigma``: ``meta.green``;
- ``bond_archive``: ``meta.green_file``;
- ``uhfr_order``, ``uhfk_order``: ``meta.order_floor_residual_file``;
- ``uhfk_order``: ``meta.geometry``.

Other reader text (``notes``, ``legacy_notes``, free-text ``meta``
values) is not rewritten.

Input records
-------------

With the input file, ``inputs`` lists the TOML file (role ``toml``) first,
then the interaction files of ``[file.input.interaction]`` (role = the key
in lower case) and the start files of ``[file.input]`` together, sorted by
role (case ignored), then key. Each record has the
keys ``role``, ``key`` (as written in the TOML), ``value``, ``source``
(path-map key of the lexical path), ``resolved`` (path-map key of the real
path, ``null`` when equal), ``symlink``, ``exists``, ``size``, ``sha256``,
``copied_as`` (``"input/..."`` or ``null``), ``status`` and ``note``.

``status`` is one of:

- ``"copied"`` (``copy_inputs=True``) or ``"hashed"``
  (``copy_inputs=False``): size and SHA-256 of the bytes read once from the
  real path (and, when copied, of the bytes written);
- ``"missing"``: no file, or a dangling symlink (``exists`` false). Only
  "does not exist" counts: any other error of looking at the file (no
  permission, a symlink loop, an I/O error) makes the export fail;
- ``"invalid"``: the key cannot be resolved (e.g. its value is not a
  string) or names something other than a regular file (e.g. a
  directory); the reason in ``note``;
- ``"not_copied"``: a start file of ``[file.input]``, recorded with its
  ``key`` and ``value`` and ``note = "a [file.input] file; not resolved
  or copied"``; ``source``, ``resolved``, ``symlink``, ``exists``,
  ``size``, ``sha256`` and ``copied_as`` are ``null``.

A start file whose key the solver reads in any case (``trans_mod``,
``green_init``, ``chi0q_init``) and which is spelled twice (e.g.
``trans_mod`` and ``Trans_Mod``) gives one ``"invalid"`` record with
``key`` and ``value`` ``null`` and the solver's message in ``note``. UHFr
reads the last of two spellings of ``initial`` or ``onebodyg``: that one
is recorded as ``"not_copied"``, the earlier one as ``"invalid"`` with a
note naming the one read.

Start files are looked up as the solver reads them: UHFr ``initial`` and
``onebodyg`` in any case; UHFk, RPA and FLEX the keys of ``[file.input]``
in their exact case; RPA and FLEX also ``trans_mod``, ``green_init`` and
``chi0q_init`` in any case; for an ``hwave_sc`` run whose mode is not one
of these, ``trans_mod`` and ``green_init``, and ``chi0q_init`` with
``chi0q_mode = "calc"``.

The copies are named ``input/<role>__<file name>``, ``.copy`` appended for
the TOML file. Characters outside ``[A-Za-z0-9._-]`` become ``_``; leading
dots and trailing dots and spaces are removed; the role is cut to 40
characters, the file name to 100 (keeping a suffix of at most 16), the
whole name to 160; names are unique when case is ignored (``__2``,
``__3``, ... before the suffix). Two keys naming the same file (the same
device and inode number, or the same real path where the file system has
no inode numbers) share one copy. ``input/`` is created with the first
copy. The TOML record names the resolved input file (``open_run`` resolves
it), so a TOML reached through a symlink is recorded by its target.

A run opened without its input file has ``inputs = []`` and the
``not_exported`` record of kind ``"input"``.

Changed source files
--------------------

Every source file is stat'ed when the export first meets it (the outputs
of the exported entries and the input file at the start, a reader's other
files and the input files when they are read; outputs of entries that are
not exported are not watched) and again before ``metadata.json`` is written.
``changed_during_export`` lists, sorted by ``path`` (a path-map key),
``{"path", "change", "detail"}`` with ``change`` ``"modified"`` (size or
modification time), ``"replaced"`` (another file), ``"deleted"``,
``"missing"`` (absent when first met, ``detail = "missing when first
met"``; e.g. an output the input configures but the run did not write) or
``"unstatable"`` (``detail`` the error name). Any record also gives one
``UserWarning``. This is a best-effort change report, not a consistency
check: a file is compared with its state when it was first met, and
nothing is locked.

Determinism
-----------

With ``deterministic=True``:

- ``created`` and ``environment`` are ``null``; the key order is fixed,
  mappings and sets are sorted, the ``arrays.npz`` members have a fixed
  time stamp;
- an unchanged run at the same absolute location, exported with the same
  version of H-wave and the same options to destinations at the same
  relative position (e.g. ``/tmp/a/out`` and ``/tmp/b/out`` for a run in
  ``/tmp/run``), gives byte-identical ``metadata.json`` and ``arrays.npz``;
  only then: ``paths`` records where the source is (``source_root``,
  ``source_root_absolute``, ``export_relative``), so another source or
  destination position gives other bytes;
- every path inside the run's root, in the typed path fields above and
  in the path-valued reader ``meta`` fields, is relative and does not
  depend on the host.

Not covered: ``arrays.nc`` (HDF5 files are not byte-stable), and the
absolute strings that name the source: ``inventory.path_base``,
``paths.source_root_absolute`` and paths outside the root.

Errors and warnings
-------------------

- **Argument errors** (``ValueError``, ``TypeError``, ``FileExistsError``,
  ``FileNotFoundError``, ``ImportError``) are raised before the run is
  opened. Opening the run raises the errors of ``open_run`` and
  ``discover_run``.
- **Reader refusals** are the only errors an export can skip: a
  ``ResultsError``, ``ValueError`` or ``OSError`` raised inside the public
  reader call of an entry. With ``strict=False`` the entry is recorded in
  ``skipped`` and one ``UserWarning`` names the skipped entries; with
  ``strict=True`` the reader's exception is raised.
- **Everything else propagates** whatever ``strict`` is: an error in the
  export's own processing of a reader result, a write, copy or hashing
  error, a NetCDF error, ``KeyboardInterrupt``. Nothing is left behind:
  ``dest`` does not exist afterwards.
- **Warnings** (``UserWarning``, one each): skipped entries, order options
  no planned entry takes, changed or missing source files. All are emitted
  after ``dest`` is complete; under ``-W error`` the call raises although
  the export is in place. Since a skipped entry is only a warning, pass
  ``strict=True`` or check ``metadata["skipped"]`` when every entry must
  be present.

Destination and staging
-----------------------

``dest`` must be new. The export is written into a sibling directory
``.hwave-export-<16 hex digits>`` (created with the process umask) and
renamed to ``dest`` when ``metadata.json`` has been written. On any error
the staging directory is removed. When ``dest`` is created by someone else
while the export runs, the rename fails and ``FileExistsError`` is raised;
on POSIX the rename replaces a concurrently created *empty* directory, which
is accepted.

The export is **not crash-durable**: nothing is fsynced. After a power loss
or a killed process a ``.hwave-export-*`` directory may remain, or a
renamed ``dest`` may hold incomplete files. Treat an export as complete only
when its ``metadata.json`` parses. A ``.hwave-export-*`` directory left
behind belongs to no export and is safe to delete once no export is
running in that directory.

Platforms
---------

Linux and macOS are supported and tested. Windows is best effort and
untested: the copies get names that are valid there, a path on another
drive has no relative form (``null`` in ``paths``), and the final rename
refuses an existing ``dest``.

Optional packages
-----------------

The extra ``export`` (``pip install "hwave[export]"``) requires:

.. list-table::
   :header-rows: 1
   :widths: 20 25 55

   * - Package
     - Versions
     - Why these bounds
   * - h5netcdf
     - ≥ 1.8.0, < 2
     - writes ``arrays.nc``; xarray ≥ 2026.9 cannot open files with
       h5netcdf < 1.8.0
   * - h5py
     - ≥ 3.11, < 4
     - h5netcdf's HDF5 layer; 3.11 is the first build for numpy 2
   * - xarray
     - ≥ 2024.6, < 2026.12
     - reads ``arrays.nc``; 2024.6 is the first release for numpy 2
   * - pandas
     - ≥ 2.2.2, < 3.1.2
     - needed by xarray; older wheels break under numpy 2

An upper bound excludes the pre-releases of that version too, as pip does
(h5netcdf 2.0.0rc1 does not satisfy ``< 2``). The upper bounds of xarray and
pandas only keep out releases that were younger than two weeks when this
version was prepared (xarray 2026.12.0, released 2026-12-03; pandas 3.1.2,
released 2026-11-30). They will be reviewed after 2026-12-17 (xarray) and
2026-12-14 (pandas) and raised in a later version of H-wave once those
releases are verified; until then the preflight reports such a release as
newer than supported, with the supported range. On Python 3.10 pip
installs xarray 2025.6.1, the last release for that Python.
