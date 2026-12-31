.. _results_scan:

*************************************
Tables of observables across runs
*************************************

``hwave.results.scan`` reads the same observables from many runs and
returns them as one table (a ``ScanTable``): one row per run, one column per
parameter or observable. A value that cannot be read is left missing and the
reason is recorded as a ``Problem``. One run that fails does not stop the
scan.

.. contents::
   :local:
   :depth: 1

A first table
=============

Put each parameter point in its own directory (``sweep/T0.10``,
``sweep/T0.12``, ...), run ``hwave`` and ``hwave_sc`` there, and tabulate
them:

.. code-block:: python

   import hwave.results as hr

   table = hr.scan(hr.find_runs("sweep"), params=["T", "filling"],
                   observables=["lambda", "chi_s_max", "chi_s_max_q"])
   table.to_records()

``find_runs`` lists the input files under ``sweep``, sorted by path. The
rows follow that order. For the input of the superconductivity tutorial
(``docs/tutorial/Hubbard/SC``, an RPA run followed by ``hwave_sc``), on an
8×8 mesh (``CellShape = [8, 8, 1]``, ``Nmat = 64``), a record looks like
this::

   {'path': '/.../sweep/T0.10/input.toml', 'mode': 'RPA', 'T': 0.1,
    'filling': 0.75, 'lambda': 0.722338557, 'chi_s_max': 3.63008476...,
    'chi_s_max_q': (-0.5, 0.0, 0.0)}

``print(table)`` gives a one-line summary, for example ``ScanTable(3 rows × 7
columns; problems: 0 error, 0 warning, 0 info)``. In Jupyter the table is
shown as HTML: the first 500 rows, then the errors and warnings grouped by
message (the first 50 groups, then a "… and N more" line), and the cells
that are undefined for a mode.

Without ``observables=``, ``scan`` reads the 20 built-in observables of
``hr.DEFAULT_OBSERVABLES``. Each built-in observable applies to some modes
only, and its cells in the other rows are simply empty. A default scan is
therefore a quick overview of any set of runs.

Rows and columns
================

``targets`` (the first argument) is a list of runs. Each item can be a ``Run``,
the path of an input TOML file, or a run directory (opened with
``discover_run``). A single path or ``Run`` is refused: wrap it in a list.
The columns are, in order:

- ``path``: the input file, or the run directory for a run opened without
  its input file;
- ``mode``: ``[mode] mode`` (None without the input file);
- the parameters, then the observables, in the order given.

A column name may be used only once. A repeated name raises ``ValueError``
before any run is opened.

Every column has a type (``table.types[name]``, one of
``hr.COLUMN_TYPES``):

.. list-table::
   :header-rows: 1
   :widths: 15 45 40

   * - Type
     - Values
     - Missing value
   * - ``"float"``
     - A float; an int is stored as a float.
     - NaN
   * - ``"int"``
     - An int (a bool is not accepted).
     - None
   * - ``"bool"``
     - True or False.
     - None
   * - ``"str"``
     - A string.
     - None
   * - ``"q"``
     - A wave vector: a tuple of three finite floats, in units of the
       reciprocal lattice vectors.
     - None
   * - ``"object"``
     - Parameters only (not custom observables): a parameter whose values
       have no single simpler type, such as ``CellShape``. None, bool, int,
       float, str, ``Fraction``, date and time values, and tuples of these
       (a list is stored as a tuple). A subclass of ``Fraction`` or of a
       date or time class, and a tzinfo other than ``datetime.timezone``,
       are refused, so that every cell is immutable.
     - None

The table is read-only:

- ``table.names`` gives the column names.
- ``table.columns[name]`` is a 1-d numpy array. A ``"float"`` column is
  ``float64``; every other column is an object array.
- ``table.row(i)`` gives row ``i`` as a dict, and ``table.to_records()``
  gives all the rows. A missing float is NaN in both, so test it with
  ``math.isnan``, not ``is None``.
- ``table.problems`` holds the recorded problems (see `Missing values and problems`_).
- ``table.undefined[name]`` lists the rows where a column does not apply.
- ``table.meta`` records how the table was made: ``legacy``,
  ``order_options``, ``order_options_ignored``, ``point_group``,
  ``lattice_tol`` (see `Point-group columns`_), ``reader_version`` and
  ``builtin_columns``, the tuple of the columns read by built-in
  observables, in table order (a custom observable named like a built-in
  one is not listed). The export of a table (``export_scan``) gives the
  built-in units only to these columns.

Writing into a column raises ``ValueError`` (the arrays are read-only);
take a copy with ``numpy.array(table.columns[name])`` to change values.
``==`` between two tables is identity: two scans of the same runs are
different objects, so compare their ``to_records()`` instead (NaN is not
equal to NaN there).

``lambda`` is a Python keyword, so write ``record["lambda"]``. For pandas,
``pandas.DataFrame(table.to_records())`` gives a data frame; there too use
``df["lambda"]`` (``df.lambda`` is a syntax error).

Parameters
==========

``params`` names ``[mode.param]`` keys. Each key is read with
``Run.param``, as the solver of the run reads it: case-insensitively for
the solver modes, and with the solver default when the input does not set
the key. A bare name gets the type of its values: ``"bool"``, ``"int"``,
``"float"`` (ints and floats mixed), ``"str"``, or else ``"object"``. A column
with no value at all also gets ``"object"``. A ``(name, type)`` pair fixes the
type, for example ``("T", "float")``. A value that does not fit a fixed type
is missing, with an ``error`` problem.

A key that the input does not set and the solver has no default for
gives None. A misspelled name therefore gives a column of None, of type
``"object"``, with no problem; check ``table.types`` after a scan. Fixing
the type, as in ``params=[("U", "float")]``, makes such a column a float
column of NaN. When ``Run.param`` raises, the cell is missing and the
exception is recorded as for any reader (see `Exceptions and strict
mode`_).

A parameter cannot have the name of an observable in the same scan. The
error message suggests reading the parameter through a custom observable
under another name instead.

Values that are not ``[mode.param]`` keys
-----------------------------------------

Some quantities that define a run are not ``[mode.param]`` keys. The
interaction strength, for example, is in the interaction files (here
``CoulombIntra``). Read such a value with a custom observable: a
``(name, type, callable)`` tuple. ``callable(run)`` returns the value of
column ``name`` for that run.

.. code-block:: python

   import hwave.results as hr

   def onsite_u(run):
       """The CoulombIntra value of orbital 1 at R = 0 (the interaction
       file of a UHFk, RPA or FLEX input)."""
       files = run.config["file"]["input"]["interaction"]
       path = run.root / files.get("path_to_input", "") / files["CoulombIntra"]
       for line in path.read_text().splitlines():
           words = line.split()
           if len(words) == 7 and words[:5] == ["0", "0", "0", "1", "1"]:
               return float(words[5])
       raise ValueError("no on-site entry of orbital 1 in {}".format(path))

   table = hr.scan(hr.find_runs("sweep"), params=["T", "filling"],
                   observables=["lambda", ("U_intra", "float", onsite_u)])

The ``U_intra`` column of the tutorial runs holds 0.4.

Custom observables
==================

A custom observable is a ``(name, type, callable)`` tuple. ``type`` is one of
``"str"``, ``"int"``, ``"float"``, ``"bool"`` and ``"q"`` (``"object"`` is
for parameters only). ``scan`` calls the callable once per row, with the
opened ``Run``, also for a run opened without its input file. What it
returns is checked as follows:

- ``None`` gives a missing value, with no problem.
- A value of the wrong type (a bool for an ``"int"`` column, a q with a NaN)
  is missing, with an ``error`` problem.
- A ``"q"`` value must be a Python tuple or list of three finite real
  numbers. A numpy array is refused; return ``tuple(float(x) for x in q)``.
- A float NaN is stored as NaN, which cannot be told from a missing value;
  return None for "no value".
- When the callable raises a ``hr.ResultsError`` or a ``ValueError``, the
  failure is recorded (see `Exceptions and strict mode`_; ``run.param``
  raises ``hr.MissingConfigError``, a ``needs_input`` info, for a run
  opened without its input file). Any other exception, such as
  ``TypeError``, ``KeyError`` or ``OSError``, propagates and stops the
  scan: it usually means a bug in the callable. To have a failure
  recorded instead, raise ``ValueError``.

For example, a column that marks the points past the static RPA pole (see
:ref:`bond_rpa_pole`; there is no built-in column for it yet; for a sweep of
FLEX runs without ``hwave_sc``, read ``hr.read_spin_charge(run).meta``
instead, or ``hr.read_chiq(run).meta`` for a spin-orbital run):

.. code-block:: python

   past = ("rpa_past_pole", "bool",
           lambda run: hr.read_pairing_eigenvalues(run).meta.get("rpa_past_pole", False))
   table = hr.scan(hr.find_runs("sweep"), observables=["lambda", past])

Built-in observables
====================

``hr.OBSERVABLES`` maps the name of every built-in observable to its column
type, in table order. ``hr.DEFAULT_OBSERVABLES`` lists the names that are
read by default (the first 20, in that order). The last two,
``gap_symmetry`` and ``gap_symmetry_weight``, are read only on request and
need ``point_group=`` (see `Point-group columns`_).

.. list-table::
   :header-rows: 1
   :widths: 22 8 18 52

   * - Name
     - Type
     - Modes
     - Definition
   * - ``scf_status``
     - str
     - UHFr, UHFk, FLEX
     - ``read_scf_status(run).status``: ``"converged"``,
       ``"not_converged"``, ``"failed"``, ``"unknown"`` or ``"not_run"``.
   * - ``scf_converged``
     - bool
     - UHFr, UHFk, FLEX
     - True for ``"converged"``, False for ``"not_converged"``, else
       missing.
   * - ``scf_residual``
     - float
     - UHFr, UHFk, FLEX
     - The residual of the last SCF step. When that residual was NaN or
       infinite, NaN with a ``not_converged`` info.
   * - ``scf_iterations``
     - int
     - UHFr, UHFk, FLEX
     - The number of SCF steps performed.
   * - ``energy_total``
     - float
     - UHFr, UHFk
     - ``Energy_Total`` of the energy file. FLEX writes no total energy.
   * - ``ncond``
     - float
     - UHFr, UHFk, FLEX
     - ``NCond`` of the energy file.
   * - ``mu``
     - float
     - UHFr, UHFk, FLEX
     - ``ChemicalPotential`` of the energy file. When the file has several
       (one per group or spin block), missing with a ``multi_valued`` info
       that names them.
   * - ``m_uniform``
     - float
     - UHFr, UHFk, FLEX
     - :math:`|M|`, :math:`M = N_\mathrm{site}^{-1}\sum_s S_s`, the uniform
       magnetization per site. For FLEX, :math:`|(S_x, S_y, S_z)|` of the
       energy file divided by the number of sites of the cell times
       ``prod(CellShape)``. FLEX writes ``Sx`` and ``Sy`` for every run with
       a spin index in its one-body term (``enable_spin_orbital`` or a
       spin-resolved, 9-column Transfer); they are used whenever the file
       has them, and taken as 0 when it has neither (see `The FLEX uniform
       magnetization`_).
   * - ``m_staggered``
     - float
     - UHFr, UHFk
     - :math:`|M(q_\mathrm{AF})|`, with :math:`q_\mathrm{AF} = 1/2` on
       every axis the lattice extends along. It needs a cell that is even
       along those axes; otherwise the cell is missing with an
       ``unavailable`` problem.
   * - ``m_ordering_q``
     - q
     - UHFr, UHFk
     - The :math:`Q` of the magnetic cell (:math:`Q = 0` included) with
       the largest :math:`|M(Q)|`; None up to the order floor (see
       `Order options`_). Range :math:`(-1/2, 1/2]`.
   * - ``mean_local_moment``
     - float
     - UHFr, UHFk
     - :math:`N_\mathrm{site}^{-1}\sum_s |S_s|`.
   * - ``charge_order``
     - float
     - UHFr, UHFk
     - The largest :math:`|\delta n(Q)|` over :math:`Q \ne 0` of the
       magnetic cell.
   * - ``charge_order_q``
     - q
     - UHFr, UHFk
     - The :math:`Q \ne 0` of ``charge_order``; None up to the order floor
       (see `Order options`_). Range :math:`(-1/2, 1/2]`.
   * - ``lambda``
     - float
     - any mode with an ``[eliashberg]`` table
     - The leading eigenvalue of ``hwave_sc``
       (``read_pairing_eigenvalues(run).leading``): the largest real part
       in the configured sector. Defined by a top-level ``[eliashberg]``
       table (exact case) in any mode. NaN, with a ``not_converged``
       warning, when the eigen-solver did not converge or no computed state
       belongs to the channel. A legacy file that
       records no convergence flag gives its value with no warning (only
       the ``legacy`` info).
   * - ``chi_s_max``, ``chi_c_max``
     - float
     - RPA, FLEX
     - The largest real part of the static ``chi_s_total`` (``chi_c_total``)
       over q (``chi_peak(sc, channel=...).value``).
   * - ``chi_s_max_q``, ``chi_c_max_q``
     - q
     - RPA, FLEX
     - The q of that maximum. Range :math:`[-1/2, 1/2)`.
   * - ``chi_s_min_static``, ``chi_c_min_static``
     - float
     - RPA, FLEX
     - The smallest real part of the static total over q. A negative value
       adds an ``instability`` warning.

The order-parameter columns follow ``read_uhfr_order_parameters`` and
``read_uhfk_order_parameters``. The susceptibility columns follow
``read_spin_charge`` and ``chi_peak``. ``lambda`` follows
``read_pairing_eigenvalues``. The definitions and conventions are in the
docstrings of these functions and in :doc:`ho-index`.

Point-group columns
-------------------

.. list-table::
   :header-rows: 1
   :widths: 22 8 18 52

   * - Name
     - Type
     - Modes
     - Definition
   * - ``gap_symmetry``
     - str
     - any mode with an ``[eliashberg]`` table
     - The irrep of largest weight of the ``hwave_sc`` gap
       (``gap_symmetry(run, point_group=...).dominant``, for example
       ``"B1"``).
   * - ``gap_symmetry_weight``
     - float
     - any mode with an ``[eliashberg]`` table
     - Its weight, between 0 and 1.

They are not in ``hr.DEFAULT_OBSERVABLES``. Request them by name and give
``point_group="C4v"`` or ``"C6v"``; ``point_group=`` without either column,
or either column without it, raises ``ValueError`` before any run is
opened. The group is recorded in ``table.meta["point_group"]``.
``lattice_tol=`` (default 1e-6, at most 1e-3) is passed on to
``gap_symmetry``; it is accepted only together with either column and
recorded in ``table.meta["lattice_tol"]``. One-orbital
runs that are not spin-orbital only; other runs give an ``error``. The group
is your choice and the Hamiltonian's symmetry is not checked: see
:doc:`results_symmetry`.

Units
-----

- Spin is in units of :math:`\hbar`, as ``Sz`` in the energy file (a fully
  polarized spin-1/2 site has 1/2).
- ``charge_order`` is in electrons per site. ``ncond`` is ``NCond`` of the
  energy file as written: the total of the cluster for UHFr and of the
  whole lattice (all cells) for UHFk and FLEX.
- ``energy_total`` and ``mu`` are in the units of the Transfer energies.
- The susceptibilities are in inverse Transfer energy, per (super)cell:
  with a ``SubShape``, the totals sum over the orbitals of the supercell.
- ``lambda`` and ``gap_symmetry_weight`` are dimensionless.

The range of q
--------------

The two kinds of q column use different ranges. Each column holds what its
reader returns:

- ``chi_s_max_q`` and ``chi_c_max_q`` lie in :math:`[-1/2, 1/2)`, the
  q mesh of the susceptibility files;
- ``m_ordering_q`` and ``charge_order_q`` lie in :math:`(-1/2, 1/2]`, the
  wave vectors of the magnetic cell.

The antiferromagnetic point of a square lattice is therefore
``(-0.5, -0.5, 0.0)`` in a χ column and ``(0.5, 0.5, 0.0)`` in an order
column. Compare q values modulo 1, for example by mapping both to one
range:

.. code-block:: python

   import numpy as np

   def wrap(q):
       """q in [-1/2, 1/2) on every axis."""
       return tuple(float(x) for x in np.mod(np.add(q, 0.5), 1.0) - 0.5)

   wrap((0.5, 0.5, 0.0)) == wrap((-0.5, -0.5, 0.0))   # True

Order options
-------------

Some order-parameter columns need to know the sites and the lattice. Give
them in ``order_options``, a dict with the keys of
``hr.ORDER_OPTION_KEYS``. Each mode takes only some of the keys:

.. list-table::
   :header-rows: 1
   :widths: 15 35 50

   * - Mode
     - Keys taken
     - Needed for
   * - UHFr
     - ``site_positions``, ``lattice_shape``, ``order_floor``
     - ``m_staggered``, ``m_ordering_q``, ``charge_order``,
       ``charge_order_q`` (without ``site_positions`` and
       ``lattice_shape`` these cells are missing, with one
       ``needs_option`` info per row; ``order_floor`` is optional)
   * - UHFk
     - ``site_of_orbital``, ``site_positions``, ``order_floor``
     - every order column: ``site_of_orbital`` groups the orbitals of a
       cell position into sites (default: one site per orbital),
       ``site_positions`` replaces the Geometry centres of the sites;
       ``order_floor`` is optional (``m_ordering_q``, ``charge_order_q``)
   * - FLEX
     - ``site_of_orbital``
     - ``m_uniform`` of a run with several orbitals per cell (without it,
       one site per orbital is assumed and a ``needs_option`` info says so)
   * - RPA, other
     - none
     - (every given key is listed as ignored)

The same options apply to every row of the scan, so scan runs of one
lattice together. ``table.meta["order_options_ignored"]`` lists, for each
mode in the table, the given keys that the mode does not take. An unknown
key raises ``ValueError``.

``order_floor`` is the amplitude up to which ``m_ordering_q`` (in ħ) and
``charge_order_q`` (in electrons) are None. Without it, the floor follows
from the residual :math:`R` of the last SCF step of each run:

.. math::

   \min\left[\max\left(20 B, 10^{-10}\right), 10^{-3}\right],
   \qquad B = \frac{R\, g}{2} \sqrt{\frac{2m}{N_\mathrm{site}}},

with :math:`g` the number of elements of the Green function
(:math:`4 N^2` for UHFr with :math:`N` sites; for UHFk, the number of
magnetic cells times the square of the number of spin-orbitals of one),
:math:`N_\mathrm{site}` the sites of the magnetic cell and :math:`m` the
largest number of orbitals of a site. :math:`B` is the largest change of an
amplitude in the last step; the factor 20 allows for the distance to the
self-consistent solution, which is larger than one step. The floor is
:math:`10^{-10}` when the residual is not known. Because of the upper limit,
a moment above :math:`10^{-3}` always has its ordering vector, also in a
run that did not converge. Give ``order_floor`` (a number ≥ 0, used exactly
as given) to look for smaller moments, e.g.
``order_options={"order_floor": 1e-6}``. A lower value only changes what is
reported, not the accuracy of the run: raise ``EPS`` to make a small moment
reliable. A run with a given ``order_floor`` gets no ``order_floor`` info. The
amplitudes themselves (``m_staggered``, ``charge_order``, ...) do not depend on
the floor. The readers
``read_uhfr_order_parameters`` and ``read_uhfk_order_parameters`` take the
same ``order_floor`` argument and record the floor in
``meta["order_floor"]`` and ``meta["order_floor_source"]``.

The FLEX uniform magnetization
------------------------------

For a FLEX run,

.. math::

   m_\mathrm{uniform} = \frac{|(S_x, S_y, S_z)|}
   {N_\mathrm{site} \times \mathrm{prod(CellShape)}},

where :math:`S_x, S_y, S_z` are the lattice totals of the energy file and
:math:`N_\mathrm{site}` is the number of sites of the cell. The unit is
:math:`\hbar`, as for UHF (a fully polarized spin-1/2 site has 1/2).
:math:`N_\mathrm{site}` comes from the Geometry file of the input (its
physical orbitals), so the input file is needed. By default every orbital
is a site; for two orbitals that form one site, group them:

.. code-block:: python

   table = hr.scan(hr.find_runs("flex_sweep"), observables=["m_uniform"],
                   order_options={"site_of_orbital": [0, 0]})

An energy file without ``Sz``, a spin-orbital run without ``Sx`` and
``Sy``, and a file with only one of them give an ``error``.

Missing values and problems
===========================

A cell can be empty for three reasons:

- **The observable does not apply.** Examples are a χ column of a UHFk run,
  ``lambda`` without an ``[eliashberg]`` table, and ``energy_total`` of a
  FLEX run. This is not an error: the row is listed in
  ``table.undefined[name]``, and no problem is recorded.
- **The value could not be read.** A ``Problem`` says why.
- **A custom observable returned None.**

A ``Problem`` has the fields ``row``, ``column`` (the first entry of
``columns``), ``columns``, ``kind``, ``severity`` (``"error"``,
``"warning"`` or ``"info"``), ``message`` and ``exception`` (the class of the
exception that was caught, or None). ``columns`` lists every requested
column the problem affects, in table order. For example, one missing
``energy.dat`` gives a single problem that lists ``energy_total``, ``ncond``
and ``mu``; it does not give three. Select the problems of a column with
``col in p.columns``, not ``p.column == col``:

.. code-block:: python

   lam = [p for p in table.problems if "lambda" in p.columns]
   bad = [p for p in table.problems if p.severity != "info"]

The column order is fixed: ``path``, ``mode``, the parameters, then the
observables. The problems are sorted by row (problems of no row first),
then by the position of ``column`` (problems of no column first), then in
the order they were recorded. The HTML view lists only the errors and
warnings; the infos are in ``table.problems``.

The kinds (``hr.PROBLEM_KINDS``), with what happens to the cell:

.. list-table::
   :header-rows: 1
   :widths: 18 13 14 55

   * - Kind
     - Severity
     - Cell
     - When
   * - ``error``
     - error
     - missing
     - A reader, ``Run.param`` or a custom observable raised (see
       `Exceptions and strict mode`_); a value did not fit its column type;
       a target could not be opened (its row has only the path; ``column``
       is None and ``columns`` is empty).
   * - ``missing_output``
     - warning
     - missing
     - An output file is not configured or not written
       (``MissingOutputError``).
   * - ``not_converged``
     - warning
     - kept
     - The SCF of the row did not converge (see below). Also the
       eigen-solver of ``hwave_sc`` did not converge or found no state of
       the channel (``lambda`` is NaN),
       and, as an info, the last SCF residual was not finite
       (``scf_residual`` is NaN).
   * - ``instability``
     - warning
     - kept
     - The static χ of a channel has a negative minimum (see below).
   * - ``unavailable``
     - info or warning
     - missing
     - No staggered magnetization exists for the cell: info for a cell
       with one site along every axis the lattice extends along (the
       ordinary ferromagnetic cell), warning for a cell that is odd along
       such an axis.
   * - ``needs_option``
     - info
     - missing (FLEX ``m_uniform``: kept)
     - An ``order_options`` key is missing (see `Order options`_).
   * - ``needs_input``
     - info
     - missing
     - A run opened without its input file: one problem lists every
       requested column that needs the input. Also a ``MissingConfigError``.
   * - ``no_q_in_cell``
     - info
     - missing
     - The magnetic cell has no :math:`Q \ne 0`, so no charge order can be
       measured (``charge_order``, ``charge_order_q``).
   * - ``multi_valued``
     - info
     - missing
     - Several chemical potentials (``mu``).
   * - ``legacy``
     - info
     - kept
     - A file in an older layout was read (with ``legacy=True``).
   * - ``su2_broken``
     - info
     - kept
     - The spin-up and spin-down blocks of χ differ; the values are those
       of the spin-up row.
   * - ``order_floor``
     - info
     - missing (vector left out), or kept (vector shown, floor at its upper
       limit)
     - The floor derived from the residual left out an ordering vector
       (``m_ordering_q``, ``charge_order_q``) of an amplitude above 1/20 of
       the floor and above :math:`10^{-10}` (at or below either, it is left
       out without an info); or the floor is at its upper limit
       :math:`10^{-3}`, and the vector shown can be noise when its amplitude
       is not much larger (see `Limitations`_).

The values next to a warning are kept. A warning says how to read a value;
it does not hide it.

None and NaN
------------

A missing value is NaN in a ``"float"`` column and None in every other
column. A float NaN that a reader or a custom observable gives (such as
``lambda`` of an eigen-solver that did not converge) is also NaN. To keep
the rows that have a value, test both:

.. code-block:: python

   import math

   def present(value):
       return value is not None and not (isinstance(value, float)
                                         and math.isnan(value))

   rows = [r for r in table.to_records() if present(r["lambda"])]

The problems of a row say why a value is absent.

Runs that did not converge
--------------------------

For a UHFr, UHFk or FLEX run whose status is ``"not_converged"`` or
``"failed"``, ``scan`` records one ``not_converged`` warning per row. It is
attached to the first requested SCF-derived column and lists all of them.
The SCF-derived columns are the ``scf_*``, energy and order columns, and,
for FLEX runs only, ``lambda``, the point-group columns and the χ columns.
The status is read
even when no ``scf_*`` column is requested. The warning is left out when:

- no SCF-derived built-in column is requested (a scan of custom
  observables only; add ``"scf_status"`` to see the status);
- the status cannot be read (the ``scf_*`` columns, when requested, report
  the failure);
- the run is an RPA-mode ``hwave_sc`` input (see below).

``lambda`` is SCF-derived only for a FLEX-mode input with an
``[eliashberg]`` table, where ``hwave_sc`` works on the run's own last
iterate. An RPA-mode ``hwave_sc`` input that loads the FLEX archive of
another run is not covered. ``scan`` cannot see the convergence of that
other run, so check it yourself.

On a run that did not converge, the order columns can also be missing on
their own, with an ``error``. The order reader requires a density that is
Hermitian within 1e-10, and the last iterate of an unconverged run may not
satisfy this. The row then has the ``not_converged`` warning and, in
addition, one ``error`` for the order columns.

Instability
-----------

``chi_s_min_static`` and ``chi_c_min_static`` are the smallest static real
parts over q. For each channel with a negative minimum, ``scan`` adds one
``instability`` warning naming the q of the minimum. Like the ``note`` of
``chi_peak``, this uses an exact ``min < 0``, with no tolerance.

A negative value can signal a pole, but the sign alone does not establish
one. Check convergence in ``Nmat`` and the high-frequency tail. Even a
round-off value such as -1e-16 triggers the warning. When the up and down
spin blocks differ (``su2_broken``), the spin-up row can give a negative
sum even for a positive definite response. Use ``density_block`` on
``read_chiq`` to check all four blocks before interpreting the peak. For
example, the charge response sums both spin rows, whereas ``chi_c_total``
in the spin-up-row convention sums only the first.

Runs without their input file
-----------------------------

A run directory without an input file is opened by ``discover_run`` from
its output files. Such a row reads only the columns that need no input:
``scf_*``, ``energy_total``, ``ncond`` and ``mu``. Its ``mode`` and
parameters are empty. One ``needs_input`` info lists the parameters and the
other requested built-in columns. Custom observables are still called.

Exceptions and strict mode
--------------------------

With ``strict=True``, ``scan`` raises the first caught exception whose
problem would be an error or a warning, instead of recording it:

.. list-table::
   :header-rows: 1
   :widths: 30 34 18 18

   * - Raised by
     - Exception
     - Recorded as
     - ``strict=True``
   * - opening a target
     - ``ResultsError``, ``OSError``, ``ValueError``
     - ``error`` (row with the path only)
     - raises
   * - ``Run.param``, a built-in reader, a custom observable
     - ``MissingOutputError``
     - ``missing_output`` warning
     - raises
   * - the same
     - ``MissingConfigError``
     - ``needs_input`` info
     - recorded
   * - the same
     - any other ``ResultsError``, ``ValueError`` (``LinAlgError``
       included)
     - ``error``
     - raises
   * - a built-in reader only
     - ``OSError``, ``EOFError``, ``zipfile.BadZipFile`` (a damaged file)
     - ``error``
     - raises
   * - anything
     - any other exception (from a custom observable also ``OSError``)
     - not recorded
     - propagates

``Problem.exception`` keeps the class of the caught exception, and
``strict=True`` raises the original object. Problems that come from no
exception are never raised: a value of the wrong type, the
``not_converged`` and ``instability`` warnings, ``unavailable``,
``legacy``, ``su2_broken`` and every other info.

Limitations
-----------

- **Ordering vectors of small moments.** The amplitudes of a state without
  order are not zero but as large as the accuracy of the run, so
  ``m_ordering_q`` and ``charge_order_q`` are None up to a floor (see
  `Order options`_). A real moment below the floor has no ordering vector
  either. The remaining amplitude can exceed the floor in two cases: close
  to a magnetic instability, where the SCF converges slowly, and, also far
  from one, when the floor is at its upper limit :math:`10^{-3}`, as on a
  large lattice with a loose threshold (a paramagnetic 16 × 16 lattice with
  ``EPS = 6`` can keep :math:`1.5\times10^{-3}`). Converged runs with the
  default ``EPS = 6`` can reach the upper limit already on lattices of
  modest size. Read the ordering vectors together with ``m_uniform``,
  ``m_staggered``, ``mean_local_moment`` and ``charge_order``, which do not
  depend on the floor, and lower the SCF threshold (raise ``EPS``) when
  they are small.

  For a floor derived from the residual, an ``order_floor`` info in
  ``table.problems`` marks a vector that is shown while the floor is at its
  upper limit, and a vector that was left out although its amplitude is above
  1/20 of the floor and above :math:`10^{-10}`; at the upper limit, an
  amplitude up to :math:`5\times10^{-5}` is left out without an info. The
  HTML view of the table does not show infos. The readers give no notice at
  all: look at ``meta["order_floor"]`` and ``meta["order_floor_source"]``.
- One ``order_options`` mapping applies to the whole scan.
- ``legacy=True`` is passed to every reader that takes it.
