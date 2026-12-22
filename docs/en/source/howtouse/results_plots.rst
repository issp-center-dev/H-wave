.. _results_plots:

*****************************************
Plotting results
*****************************************

``hwave.results`` draws five kinds of figures from the results of H-wave
runs:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Function
     - What it draws
   * - ``plot_bands``
     - The UHFk bands (``read_bands``) along a path of k points.
   * - ``plot_chi_q``
     - The static spin or charge susceptibility (``read_spin_charge``)
       along a path of q points, or on a plane of the q mesh.
   * - ``plot_order``
     - The sites of a magnetic cell (``read_uhfr_order_parameters``,
       ``read_uhfk_order_parameters``, ``order_parameters_from_density``)
       coloured by their charge, with their spins as arrows.
   * - ``plot_gap``
     - One component of a pairing gap (``read_pairing_gap``) on a plane of
       the k mesh.
   * - ``plot_scan``
     - Columns of a scan table (``scan``) against another column.

Each function returns a :class:`matplotlib.figure.Figure`. The figures are
made without :mod:`matplotlib.pyplot`, and nothing is shown or saved: you
choose where the figure goes (see `Drawing and saving`_).

.. contents::
   :local:
   :depth: 1

Installing the extra
====================

The plots need matplotlib, which is the optional extra ``plot``:

.. code-block:: bash

   pip install "hwave[plot]"

From a source checkout of H-wave, use ``pip install -e ".[plot]"``, or
``poetry install -E plot`` with Poetry. Before it draws anything, every plot
function checks that matplotlib is installed and its version is in the
supported range (without importing it). If not, it raises one
``ImportError`` with the command that installs the extra. The rest of
``hwave.results`` does not need matplotlib. The supported range is listed
under `Optional packages`_.

Drawing and saving
==================

Make the axes with pyplot, pass them as ``ax=``, and save the figure:

.. code-block:: python

   import matplotlib
   matplotlib.use("Agg")                # only when there is no display
   import matplotlib.pyplot as plt
   import hwave.results as hr

   fig, ax = plt.subplots()
   hr.plot_scan(table, "T", "lambda", ax=ax)
   fig.savefig("lambda_T.png")

With ``ax=None`` (the default) a function makes a new ``Figure`` with one
axes and returns it. Such a figure is not registered with pyplot, so
``plt.show()`` does not show it. Save it with ``fig.savefig(...)``, or use
the pattern above, whose figure pyplot does know. With ``ax=``, the plot is
drawn into those axes, and the function returns the figure they belong to
(the root figure when the axes lie in a subfigure). A colour bar is added
next to the given axes.

Rules shared by the five functions:

- Every argument is checked before anything is drawn. An error leaves the
  given ``ax`` and its figure untouched. A wrong reader type, an ``ax``
  that is not a matplotlib ``Axes``, and an integer argument given as
  another type (``bool`` included) raise ``TypeError``. A wrong value
  raises ``ValueError``.
- A value that would be drawn and is not finite (NaN or an infinity)
  raises ``ValueError``. Nothing is skipped silently.
- The arrays of the readers are not changed.
- The axis labels carry units in display form: ``energy``, ``1/energy per
  cell``, ``r.l.u.`` (reciprocal lattice units, 2π excluded), ``1/length``,
  ``ħ``, ``e``. A dimensionless quantity has no unit in its label.

Coordinates
===========

Paths (``plot_bands``, ``plot_chi_q`` with ``corners=``)
   The corners are fractional coordinates of the reciprocal basis of the
   mesh: three numbers each, at least two corners, each on the mesh within
   1e-9 (``ValueError`` otherwise). They are *unwrapped*: any real values,
   so ``(-0.5, 0, 0)`` and ``(0.5, 0, 0)`` are both allowed and give
   different paths. Each segment is stepped through every mesh point on it,
   as in ``q_path``. The x axis is the Cartesian path length, 2π included,
   in the inverse of the length unit of the Geometry file (label ``path
   length (1/length)``). The ticks are at the corners, labelled with the
   corner coordinates as fractions (``(1/2, 0, 0)``) or with ``labels=``,
   one text per corner (``ValueError`` for another number of texts).

The folded mesh of UHFk
   For ``plot_bands`` the mesh is the k mesh of the UHFk run, which with a
   ``SubShape`` is the *folded* mesh ``CellShape // SubShape`` of the
   supercell. Its reciprocal basis is that of the supercell: with
   ``SubShape = [2, 2, 1]`` on a square lattice the basis vectors are half
   the original ones. The corner ``(0.5, 0, 0)`` is then the Cartesian
   point :math:`(\pi/2a, 0)`, which is ``(0.25, 0, 0)`` in the original
   basis, and the X point :math:`(\pi/a, 0)` of the original lattice is
   ``(1, 0, 0)``, equivalent to Γ. Without ``SubShape`` the two bases agree.

Planes (``plot_chi_q`` without ``corners=``, ``plot_gap``)
   A plane of the mesh is drawn in the fractional coordinates of the first
   two reciprocal basis vectors (labels ``q1``, ``q2`` or ``k1``, ``k2`` in
   ``r.l.u.``), rolled so that 0 is in the centre: the mesh points
   ``j / L`` with ``j`` from ``-(L // 2)`` to ``L - 1 - L // 2``, i.e. the
   range [−½, ½). Each point is a cell of width ``1 / L``. On a lattice
   whose reciprocal vectors are not orthogonal (a triangular lattice, say)
   this picture is sheared: the axes are the basis vectors, not Cartesian
   axes.

``kz``
   The plane is chosen by ``kz``, an index of the third mesh axis in FFT
   order: ``kz = 0`` is the coordinate 0, and ``kz = Lz - 1`` is ``-1/Lz``.
   When ``Lz > 1`` the title gives the coordinate (``q3 = -1/2``).

``plot_bands``: bands along a k path
====================================

.. code-block:: python

   hr.plot_bands(bands, corners, *, mesh_shape=None, labels=None, ax=None)

``bands`` is a ``Bands`` from ``read_bands``; the corners are those of the
folded k mesh (see `Coordinates`_). ``mesh_shape`` (three positive integers)
is the folded mesh ``CellShape // SubShape``. By default it is inferred from
the number of distinct values of each column of ``bands.k_index``. Either
way it is checked: when the k points do not form that mesh, ``ValueError``
says so and asks for ``mesh_shape=``.

One line per band. At each k point the eigenvalues are sorted (by
``bands.sort_index``), so the n-th line is the n-th lowest eigenvalue:
bands of different Hamiltonian blocks that cross are drawn as touching, not
crossing. With a single reservoir, the chemical potential is a dashed line
labelled ``μ``; the chemical potentials of mu groups are not drawn. Labels:
``path length (1/length)`` and ``eigenvalue (energy)``.

``ValueError`` for ``k_unit`` or energies that are not finite, a chemical
potential that is not finite when it would be drawn (single reservoir), a
mesh the k points do not form, corners off the mesh, and ``labels`` of the
wrong length; ``TypeError`` for a ``mesh_shape`` of non-integers.

``plot_chi_q``: the static susceptibility
=========================================

.. code-block:: python

   hr.plot_chi_q(spin_charge, *, corners=None, labels=None, channel="s",
                 kz=0, ax=None)

``spin_charge`` is a ``SpinCharge`` from ``read_spin_charge``; ``channel``
is ``"s"`` (spin) or ``"c"`` (charge). The function draws the real part of
the static total ``chi_s_total`` or ``chi_c_total`` (the sum over the
orbital pairs, in the convention of ``read_spin_charge``; the label names
it in brackets, e.g. ``Re χ_s(q, iν = 0) [spin_up_row] (1/energy per
cell)``).

- With ``corners``: along the path, from ``q_path`` (whose errors the
  corners raise), with ``labels`` at the ticks. ``kz`` must stay 0.
- Without ``corners``: on the plane ``kz`` of the q mesh, with a colour bar.
  ``labels`` is refused.

The static frequency must be stored, with or without ``corners``
(``ValueError`` "plot_chi_q needs the static frequency, which these data
do not hold" otherwise; ``plot_chi_q`` checks it before calling
``q_path``). A drawn value that is not finite raises ``ValueError`` naming
its q and its position, before anything is drawn. Only the real part is
drawn. When the largest imaginary part of the drawn values exceeds 1e-8 of
the largest real part, the axes carry the note ``Im χ up to <ratio> of max
|Re χ| is not drawn``. When the drawn real part is zero everywhere, the
note gives the largest modulus instead of a ratio: ``Re χ is zero; Im χ up
to <value> is not drawn``.

``plot_order``: sites, charges and spins
========================================

.. code-block:: python

   hr.plot_order(order_parameters, *, ax=None)

The order parameters need site positions. ``read_uhfk_order_parameters``
sets them from the Geometry file; ``read_uhfr_order_parameters`` and ``order_parameters_from_density`` need
``site_positions=`` (``ValueError`` "plot_order needs site positions ..."
otherwise).

The sites are drawn at ``site_positions[:, :2]``, the fractional
coordinates along the lattice vectors a1 and a2 (labels ``a1
(fractional)``, ``a2 (fractional)``; the third coordinate is dropped),
coloured by their charge, with a colour bar ``charge (e)``. These are
lattice coordinates, not Cartesian ones: on a non-square lattice the
picture is sheared.

The *order floor* is the amplitude up to which a moment counts as zero:
``meta["order_floor"]`` of the order parameters. The readers take it from the
residual of the run (see "Order options" in :doc:`results_scan`),
``order_parameters_from_density`` uses :math:`10^{-10}`; the ``order_floor``
argument of either sets it.

The spins (in ħ) are arrows in one plane of spin space. The plane is spanned
by the two components with the largest :math:`\sum_s |S_s|` over the sites
(ties in the order x, y, z). For collinear spins (the second component at
most the order floor on every site), it is the spin axis and the next axis
cyclically: an x axis gives
(S\ :sup:`x`, S\ :sup:`y`), y gives (S\ :sup:`y`, S\ :sup:`z`), z gives
(S\ :sup:`x`, S\ :sup:`z`). A text names the plane and the largest dropped
component, e.g. ``spins (S^x, S^z) in ħ; dropped S^y: max |S^y| = 0``.
All arrows share one scale: the longest projected spin is 0.4 of the
smallest distance between two distinct projected sites (1 when all sites
project onto one point). When every :math:`|S_s|` is at most the order floor,
no arrow is drawn and the text gives the floor, e.g.
``no spin moment (all |S| ≤ 1e-10)``.

``ValueError`` also for positions, charges or spins that are not finite.

``plot_gap``: a pairing gap on the k mesh
=========================================

.. code-block:: python

   hr.plot_gap(gap, *, kz=0, matsubara=0, pair=None, symmetry=None,
               part="real", ax=None)

``gap`` is a ``PairingGap`` from ``read_pairing_gap``. The function draws
the component ``gap.gap[A, B]`` on the plane ``kz`` of the k mesh (see
`Coordinates`_), with a colour bar ``Re Δ``, ``Im Δ`` or ``|Δ|`` for
``part`` ``"real"``, ``"imag"`` or ``"abs"``.

``pair=(A, B)``
   Needed when the gap has more than one orbital (``ValueError`` "plot_gap
   needs pair=(A, B) for a gap with n = <n> orbitals ..."). In spin-orbital
   runs the index is the reader's **spin-block** index ``A = spin *
   norb_phys + orb`` (``gap.index_convention == "spin_block"``), so ``(0,
   norb_phys)`` pairs orbital 0 up with orbital 0 down. The title then names
   the pairs, e.g. ``Δ_{(0,↑),(0,↓)}``; otherwise ``Δ_{0,0}``.

``matsubara``
   For a dynamic gap, the Matsubara integer m of the frequency drawn,
   :math:`\omega_m = (2m + 1)\pi T`. The default 0 is :math:`\omega = \pi T`.
   It is the integer m, not a position in the stored array (whose position
   0 is the most negative frequency). A value that is not stored raises
   ``ValueError`` with the stored range; a static gap takes only 0. The
   title gives the frequency, ``ω_m = (2m+1)πT = <value> (m = <m>)``.

The phase
   The gap is an eigenvector, so one global phase of the whole gap is free.
   For ``part="real"`` and ``"imag"`` the function fixes that phase once
   for the **whole** array ``gap.gap``: every pair (A, B), every k point and
   every stored frequency are multiplied by one factor
   :math:`\bar r / |r|`. Here :math:`r` is the first element of the whole
   array in C order whose modulus is at least :math:`1 - 10^{-9}` of the
   largest modulus; that element becomes real and positive. The relative
   tolerance 1e-9 makes elements that are equal up to the noise of the
   eigen-solver tie, so the choice does not depend on that noise. The
   relative signs between components, k planes and frequencies are kept:
   the two orbitals of an s± gap are drawn with opposite signs. Which sign
   is positive overall is a convention (the gap times −1 is the same
   eigenvector). For these two parts the whole gap must be finite
   (``ValueError`` naming the first component with a non-finite value).
   ``"abs"`` draws :math:`|\Delta|`, which needs no phase. The reader's
   array is not changed.

The part not drawn
   After the phase is fixed, only the element of reference is sure to be
   real; a gap may be complex (for example d + id, or complex
   inter-orbital components). The rule of ``plot_chi_q`` applies to the
   drawn plane: for ``part="real"``, when the largest imaginary part
   exceeds 1e-8 of the largest real part, the axes carry the note
   ``Im Δ up to <ratio> of max |Re Δ| is not drawn``; for ``part="imag"``,
   symmetrically, ``Re Δ up to <ratio> of max |Im Δ| is not drawn``.
   When the drawn part is zero on the whole plane (``part="imag"`` of a
   real gap, say), the note gives the largest modulus instead of a ratio:
   ``Im Δ is zero; Re Δ up to <value> is not drawn``. ``"abs"`` has no note.

``symmetry``
   A ``GapSymmetry`` of the same gap (from ``gap_symmetry``). The title then
   adds the dominant irrep, its label, its weight and the point group, e.g.
   ``B1 (d_{x²−y²}) weight 1.000, C4v``. For a dynamic gap the weights are
   those of all stored frequencies, and the line ends with ``(all stored
   frequencies)``. A ``GapSymmetry`` of another gap (another frequency
   kind, or sources that do not start with those of ``gap``) raises
   ``ValueError`` "the symmetry belongs to another gap".

The title ends with ``, not converged`` on its first line for a gap whose
eigen-solver did not converge. ``ValueError`` also for a component that is
zero or not finite and ``kz`` outside the mesh; ``TypeError`` for ``kz``,
``matsubara`` or ``pair`` that are not integers.

``plot_scan``: columns of a scan table
======================================

.. code-block:: python

   hr.plot_scan(table, x, y, *, ax=None)

``x`` is the name of an ``int`` or ``float`` column of a ``ScanTable``;
``y`` is one such name or a non-empty list of names. One line is drawn per
name of ``y``, through the rows where both the ``x`` and the ``y`` cells are
present, sorted by ``x`` (a stable sort: equal ``x`` keep the row order).

- A missing cell is skipped: None in an ``int`` column, NaN in a ``float``
  column. A scan table cannot tell a NaN value from a missing one (see
  :doc:`results_scan`), so a NaN is skipped too.
- A present value that is not finite as a float raises ``ValueError``: an
  infinity, or an integer too large for a float.
- A ``y`` column with no such row is not drawn. A note names it: "not drawn
  (no row has both <x> and the column): <names>". When no column has a
  row, ``ValueError`` "no row has both <x> and <names>".
- The points of rows with a problem of severity ``"error"`` are marked again
  with black crosses, labelled "row with an error".
- A legend is shown when more than one line is drawn or when rows with an
  error are marked.
- The axis labels are the column names. A built-in observable listed in
  ``table.meta["builtin_columns"]`` gets its unit (e.g. ``chi_s_max
  (1/energy per cell)``); the y label joins the labels of all ``y`` names.

``ValueError`` for a name that is not a column, a column that is not
``int`` or ``float``, and an empty ``y``; ``TypeError`` for names that are
not strings.

A worked example
================

A temperature scan of the one-orbital model of :doc:`results_symmetry`: a
square lattice with nearest-neighbour hopping :math:`t = 1` and on-site
:math:`U = 2`, reduced RPA at filling 0.4 on an 8×8 mesh with 64 Matsubara
frequencies, then the static singlet ``hwave_sc``, at T = 0.25, 0.30 and
0.35. The files are in ``docs/tutorial/results`` of the H-wave source:
``geom.dat``, ``transfer.dat``, ``coulombintra.dat``, and the two scripts
below.

``make_runs.py`` writes one run directory per temperature, each with a copy
of the three model files and an ``input.toml`` that differs only in ``T``,
and runs ``hwave`` and ``hwave_sc`` there (``--write-only`` writes the
inputs only):

.. literalinclude:: ../../../tutorial/results/make_runs.py
   :language: python

``analyse.py`` reads the three runs into one scan table, exports the table
(see :ref:`results_export_scan`) and the run at the lowest T, and draws the gap of
that run and λ against T:

.. literalinclude:: ../../../tutorial/results/analyse.py
   :language: python

In ``docs/tutorial/results``:

.. code-block:: bash

   python make_runs.py
   python analyse.py

Runs written elsewhere with ``python make_runs.py --dest DIR`` are read
with ``python analyse.py --runs DIR``. T is read as a float column, so a
run whose T cannot be read holds NaN there and is passed over when the
lowest T is chosen; when no run has a T, the script stops with a message.

``analyse.py`` needs the extra ``plot`` (``pip install "hwave[plot]"``);
without matplotlib it stops with that hint. It writes into a fresh output
directory (``analysis`` by default) and never overwrites an export: to run
it again, pass another ``OUT_DIR`` (``python analyse.py OUT_DIR``) or
remove the old one.

The three runs (``hwave`` and ``hwave_sc`` each) took about 3 s in all on a laptop, the analysis under 1 s. Every run converged
and none is past the RPA instability (``chi_s_min_static`` is positive, so
the table has no ``instability`` warning). The numbers below are those of
that run of the scripts; they illustrate the output and are not converged
in the mesh (8×8 k points, 64 frequencies):

.. list-table::
   :header-rows: 1
   :widths: 10 16 26 14 17 17

   * - T
     - ``lambda``
     - ``gap_symmetry``
     - weight
     - ``chi_s_max``
     - ``chi_s_min_static``
   * - 0.25
     - 0.2238
     - B1 (:math:`d_{x^2-y^2}`)
     - 1.000
     - 1.0124
     - 0.2698
   * - 0.30
     - 0.1749
     - B1 (:math:`d_{x^2-y^2}`)
     - 1.000
     - 0.8887
     - 0.2667
   * - 0.35
     - 0.1399
     - B1 (:math:`d_{x^2-y^2}`)
     - 1.000
     - 0.7908
     - 0.2618

λ grows as T falls but stays well below 1: no superconducting transition
in this range. The gap at T = 0.25 (``analysis/gap.png``) changes sign
between the k1 and k2 axes, the :math:`d_{x^2-y^2}` form; its title reads
``Δ_{0,0}`` and ``B1 (d_{x²−y²}) weight 1.000, C4v``.

Optional packages
=================

The extra ``plot`` (``pip install "hwave[plot]"``) requires:

.. list-table::
   :header-rows: 1
   :widths: 20 25 55

   * - Package
     - Versions
     - Why these bounds
   * - matplotlib
     - ≥ 3.8.4, < 4
     - draws the figures; 3.8.4 is the first release built for numpy 2;
       4.x is not known yet

An upper bound excludes the pre-releases of that version too, as pip does.
