.. _results_symmetry:

*******************************************
Point-group decomposition of the gap
*******************************************

``hwave.results.gap_symmetry`` reads the gap of a ``hwave_sc`` run and
gives its weights in the irreducible representations (irreps) of a lattice
point group: how much of the gap is :math:`s`-wave, :math:`d_{x^2-y^2}`-wave,
and so on. ``hwave.results.decompose`` does the same for a gap held in
memory.

.. warning::

   **The symmetry of the Hamiltonian is not checked.** You choose the point
   group. ``scan`` and ``gap_symmetry`` check only that the lattice vectors
   and the k mesh are invariant under the group. A Transfer or interaction
   file that breaks the group (a next-nearest-neighbour hopping on one
   diagonal only, say) is accepted, and the weights then describe the gap
   only, not a symmetry of the model. ``meta["hamiltonian_symmetry"]`` is
   ``"not checked"`` and ``meta["notes"]`` says so in every result.

.. contents::
   :local:
   :depth: 1

A worked example
================

A one-orbital square lattice with nearest-neighbour hopping :math:`t = 1`
and on-site :math:`U = 2`, reduced RPA at :math:`T = 0.3` and filling 0.4 on
an 8×8 mesh, followed by the static singlet ``hwave_sc``. Put the four files
in one directory.

.. code-block:: text
   :caption: geom.dat

   1.0 0.0 0.0
   0.0 1.0 0.0
   0.0 0.0 1.0
   1
   0.0 0.0 0.0

.. code-block:: text
   :caption: transfer.dat

   Transfer (nearest neighbours)
   1
   4
    1 1 1 1
     -1    0    0    1    1  1.0  0.0
      0   -1    0    1    1  1.0  0.0
      0    1    0    1    1  1.0  0.0
      1    0    0    1    1  1.0  0.0

.. code-block:: text
   :caption: coulombintra.dat

   CoulombIntra
   1
   1
    1
      0    0    0    1    1  2.0  0.0

.. code-block:: toml
   :caption: input.toml

   [log]
   print_level = 0

   [mode]
   mode = "RPA"
   calc_scheme = "reduced"

   [mode.param]
   T = 0.3
   filling = 0.4
   CellShape = [8, 8, 1]
   SubShape = [1, 1, 1]
   Nmat = 64

   [file.input]
   path_to_input = "./"

   [file.input.interaction]
   path_to_input = "./"
   Geometry = "geom.dat"
   Transfer = "transfer.dat"
   CoulombIntra = "coulombintra.dat"

   [file.output]
   path_to_output = "output"
   chi0q = "chi0q"
   chiq = "chiq"

   [eliashberg]
   solver_mode = "eigenvalue"
   chi0q_mode = "load"
   pairing_type = "singlet"
   num_eigenvalues = 4

Run both programs in that directory (each takes well under a second)::

   hwave input.toml
   hwave_sc input.toml

Then, in Python, in the same directory:

.. code-block:: python

   import hwave.results as hr

   hr.lattice_point_groups("input.toml")      # ('C4v',)
   sym = hr.gap_symmetry("input.toml", point_group="C4v")
   sym.dominant                               # 'B1'
   sym.labels[sym.dominant]                   # 'd_{x²−y²}'
   sym.weights["B1"]                          # 1.0 (the others are 0.0)
   sym.parity_consistent, sym.converged       # (True, True)
   sym.meta["action_basis"]                   # 'a1,a2'

The leading eigenvalue is :math:`\lambda = 0.1749` and the gap is a pure
:math:`d_{x^2-y^2}` state (B1 of C4v). The same weights from the gap in
memory:

.. code-block:: python

   import numpy as np

   pg = hr.read_pairing_gap("input.toml")
   lattice = np.loadtxt("geom.dat", max_rows=3)   # rows a1, a2, a3
   same = hr.decompose(pg.gap, mesh_shape=pg.gap.shape[2:5],
                       lattice_vectors=lattice, point_group="C4v",
                       k_fractional=pg.k_fractional)
   same.weights["B1"]                         # 1.0

And as columns of a table (see `Scan columns`_):

.. code-block:: python

   table = hr.scan(["input.toml"], point_group="C4v",
                   observables=["lambda", "gap_symmetry", "gap_symmetry_weight"])
   table.row(0)["gap_symmetry"]               # 'B1'

Scope
=====

- **One orbital, not spin-orbital.** The Geometry file must declare one
  orbital, and the run must not use ``enable_spin_orbital``. Other runs are
  refused with ``UnsupportedLayoutError`` naming the Geometry file: a gap
  with several orbitals needs the representation matrices of the orbitals,
  which are not available yet.
- **Static and dynamic gaps** (``[eliashberg] frequency``), as
  ``read_pairing_gap`` reads them; ``legacy=`` is passed on to it.
- **The groups** ``hr.POINT_GROUPS``: ``"C4v"`` (square lattices) and
  ``"C6v"`` (triangular lattices), acting in the plane of a1 and a2. The
  name is exact (``"c4v"`` is refused with ``ValueError``).

Choosing the group
==================

The group is always your choice (``point_group=`` has no default).
``hr.lattice_point_groups(run)`` lists the groups of ``hr.POINT_GROUPS``
under which the lattice vectors of the Geometry file and the k mesh
(``CellShape``) are invariant. It is a suggestion only: the Hamiltonian is
not checked. An empty tuple means that no supported group fits. A square
lattice on an 8×4 mesh, for example, gives ``()``.

The frame and the irrep labels
==============================

The group elements act in a right-handed orthonormal frame anchored to a1:

.. math::

   \hat e_1 = \frac{a_1}{|a_1|}, \qquad
   \hat n = \frac{a_1 \times a_2}{|a_1 \times a_2|}, \qquad
   \hat e_2 = \hat n \times \hat e_1 .

Rotations are counter-clockwise about :math:`\hat n` (from
:math:`\hat e_1` toward :math:`\hat e_2`). A mirror ":math:`\sigma(\varphi)`"
contains :math:`\hat n` and the in-plane direction at angle
:math:`\varphi` from :math:`\hat e_1`. In C4v the mirrors
:math:`\sigma_v` are at 0° and 90° and :math:`\sigma_d` at 45° and 135°; in
C6v :math:`\sigma_v` are at 0°, 60°, 120° and :math:`\sigma_d` at 30°, 90°,
150°. Below, :math:`k_x` and :math:`k_y` are the components of
:math:`k` along :math:`\hat e_1` and :math:`\hat e_2`.

In C6v the class called :math:`\sigma_v` is the one whose mirrors contain
a1 (and the other lattice vectors of the same length); the mirrors at 30°
from a1 are :math:`\sigma_d`. Some tables use the opposite naming, calling
the mirrors at 30° :math:`\sigma_v`. Swapping the two names swaps B1 and B2
(and the labels f and f′), so compare with such a table after exchanging
them.

The labels are relative to this frame, not to the Cartesian axes of the
Geometry file. A rotated or mirrored copy of the same lattice gives the same
labels, and so does swapping a1 and a2 (the frame follows). A cell whose a1
is rotated by 45° from the x axis, for example a1 = (1, 1, 0) and
a2 = (−1, 1, 0), turns the frame by 45°. B1 and B2 then swap relative to
the Cartesian axes: with :math:`k_x, k_y` the Cartesian components, the gap
:math:`\cos 2k_x - \cos 2k_y` (:math:`x^2 - y^2` like) is B2, and
:math:`\sin k_x \sin k_y` (:math:`xy` like) is B1.

The C4v basis functions are those of a square lattice with
:math:`|a_1| = 1`. The labels describe the gap as a function of the in-plane
components :math:`k_x, k_y`. On a mesh with :math:`N_z > 1` the group still
acts in the plane, so a gap such as :math:`\sin k_x \sin k_z` is E
(labelled p) although it is even under :math:`k \to -k`; the parity check
below does not use the labels.

.. list-table:: C4v (classes E, 2C4, C2, 2σv, 2σd)
   :header-rows: 1
   :widths: 10 30 15 45

   * - Irrep
     - Characters
     - Label
     - A basis function
   * - A1
     - 1, 1, 1, 1, 1
     - s
     - :math:`1`, :math:`\cos k_x + \cos k_y`
   * - A2
     - 1, 1, 1, −1, −1
     - g
     - :math:`\sin k_x \sin k_y (\cos k_x - \cos k_y)`
   * - B1
     - 1, −1, 1, 1, −1
     - d_{x²−y²}
     - :math:`\cos k_x - \cos k_y`
   * - B2
     - 1, −1, 1, −1, 1
     - d_{xy}
     - :math:`\sin k_x \sin k_y`
   * - E
     - 2, 0, −2, 0, 0
     - p
     - :math:`(\sin k_x, \sin k_y)`

.. list-table:: C6v (classes E, 2C6, 2C3, C2, 3σv, 3σd)
   :header-rows: 1
   :widths: 10 30 15 45

   * - Irrep
     - Characters
     - Label
     - A basis function (near :math:`k = 0`)
   * - A1
     - 1, 1, 1, 1, 1, 1
     - s
     - :math:`1`, :math:`k_x^2 + k_y^2`
   * - A2
     - 1, 1, 1, 1, −1, −1
     - i
     - :math:`k_x k_y (3k_x^2 - k_y^2)(k_x^2 - 3k_y^2)`
   * - B1
     - 1, −1, 1, −1, 1, −1
     - f
     - :math:`k_x (k_x^2 - 3k_y^2)`
   * - B2
     - 1, −1, 1, −1, −1, 1
     - f′
     - :math:`k_y (3k_x^2 - k_y^2)`
   * - E1
     - 2, 1, −1, −2, 0, 0
     - p
     - :math:`(k_x, k_y)`
   * - E2
     - 2, −1, −1, 2, 0, 0
     - d
     - :math:`(k_x^2 - k_y^2, 2k_x k_y)`

``GapSymmetry.labels`` holds the labels of the table for display only.
``dominant`` and the keys of ``weights`` are the irrep names (``"B1"``).

Lattice and mesh validation
===========================

With :math:`A` the matrix whose columns are a1, a2, a3 and :math:`R` an
element in Cartesian coordinates, the action of the element on the lattice
is :math:`D = A^{-1} R A`. It must be an integer matrix within
``lattice_tol`` (default 1e-6, dimensionless) with determinant ±1. A
Geometry file written with six digits deviates by about 5e-7 on a
triangular lattice and is accepted; the largest deviation found is
``meta["lattice_deviation"]``. ``lattice_tol`` must be at most 1e-3, and a
larger value raises ``ValueError``: a looser tolerance would accept, for
example, a rectangle 5 % longer in one direction as C4v. The deviation
found is reported in ``meta``; it is not bounded further. The tests that
a1 and a2 are not collinear and that the lattice vectors are not singular
use the unit vectors, so they do not depend on the length unit of the
Geometry file. The k mesh must be mapped onto itself: with
:math:`M = (D^{-1})^T`, :math:`M_{ab} N_a / N_b` must be an integer for
every pair of axes, so C4v needs :math:`N_x = N_y`.

On a one-layer mesh (``CellShape`` with :math:`N_z = 1`) only the in-plane
2×2 block of :math:`D` is checked and used, and ``meta["action_basis"]``
is ``"a1,a2"``. A tilted a3 (for example a3 = (1, 0, 1)) then does not
matter, since the mesh has no component along the third reciprocal vector.
With :math:`N_z > 1` the full 3×3 action is used (``"a1,a2,a3"``), and a
tilted a3 can make the mesh not invariant.

A refusal names the element concerned, for example ``C4(90°)``, and comes
as ``UnsupportedLayoutError`` from ``gap_symmetry``: a lattice that does not
have the symmetry of the group names the Geometry file, a mesh that is not
invariant names the input file. Its ``hint`` lists the supported groups
that do fit, if any.

The weights
===========

With the projector
:math:`P_\Gamma = (d_\Gamma/|G|) \sum_g \chi_\Gamma(g)\, O_g`, where
:math:`(O_g \Delta)(k) = \Delta(g^{-1}k)` on the mesh, the weight of the
irrep :math:`\Gamma` is

.. math::

   w_\Gamma = \frac{\sum |P_\Gamma \Delta|^2}{\sum |\Delta|^2},

summed over k (and over frequency for a dynamic gap). The weights are in
the table order of the group.

- **Completeness.** The weights sum to 1; ``completeness_residual``
  (:math:`|1 - \sum_\Gamma w_\Gamma|`) is at most 1e-10.
- **Tie rule.** ``dominant`` is the irrep of the largest weight. When
  several weights are within 1e-12 of the largest, ``dominant`` is the
  first of them in table order, ``tied_irreps`` lists the others, and
  ``meta["notes"]`` says so.
- **Parity.** ``parity_consistent`` compares the gap with the spin parity
  directly, :math:`\Delta(k)` with :math:`\Delta(-k)` on the mesh
  (:math:`-k` reduced to the mesh, on every k axis), without the point
  group. A singlet gap must have its part odd under :math:`k \to -k`
  below 1e-8 of the total weight, and a triplet gap its even part. On a
  one-layer mesh :math:`k \to -k` is the in-plane C2, so the odd part is
  the weight of the irreps odd under C2 (C4v E; C6v B1, B2, E1). On a mesh
  with :math:`N_z > 1` it is not: :math:`\sin k_x \sin k_z` is E and even
  under :math:`k \to -k` (a consistent singlet), :math:`\sin k_z` is A1
  and odd (a consistent triplet). It is None, with ``meta["parity_note"]``, for
  a pairing type other than singlet or triplet and for a dynamic gap whose
  ``sector_selection`` is not ``"channel"``.
- **Convergence.** ``converged`` is that of the gap. A gap that is not
  converged is not certified as an eigenvector of the channel: it is that of a
  power iteration that gave no eigenvalue, or (dynamic solver) a state that is
  not certified for the channel; its note is in ``meta["notes"]``.
- ``sources`` lists the gap files, then the Geometry file.

Dynamic gaps
============

A dynamic gap has a frequency axis. Its weights are summed over all the
stored frequencies with equal weight. ``hwave_sc`` stores the gap on the
uniform fermionic grid :math:`\omega_n = (2n + 1 - N_\mathrm{mat})\pi T`,
:math:`n = 0, \ldots, N_\mathrm{mat} - 1`, and ``read_pairing_gap`` checks the
stored frequencies against that grid. A gap computed with
``matsubara_basis = "ir"`` is stored on the same uniform grid, evaluated
from its IR expansion. The sum therefore runs over the
:math:`N_\mathrm{mat}` uniform frequencies, never over the IR sampling
frequencies.

For the weights at one frequency, decompose one slice:

.. code-block:: python

   pg = hr.read_pairing_gap("input.toml")     # a dynamic run
   lattice = np.loadtxt("geom.dat", max_rows=3)
   per_frequency = [
       hr.decompose(pg.gap[..., i:i + 1], mesh_shape=pg.gap.shape[2:5],
                    lattice_vectors=lattice, point_group="C4v",
                    k_fractional=pg.k_fractional).weights
       for i in range(pg.gap.shape[-1])]

``pg.freq.values[i]`` is the frequency of slice ``i``. A slice that is zero
everywhere is refused (``ValueError``).

A gap in memory
===============

``decompose(gap, *, mesh_shape, lattice_vectors, point_group, k_fractional,
lattice_tol=1e-6)`` takes the gap as ``read_pairing_gap`` gives it:
``(1, 1, Nx, Ny, Nz)`` (static) or ``(1, 1, Nx, Ny, Nz, nω)``
(dynamic). Mesh position ``i`` is the k point
:math:`k = \sum_a (i_a/N_a) b_a`. The k order is that of the writer:

- ``k_fractional`` is required. Each of its three axes must equal
  ``arange(N)/N`` modulo 1 within 1e-12; otherwise ``ValueError`` names the
  axis. Pass ``pg.k_fractional``.
- The gap is never reordered. A gap in another order, such as an
  ``fftshift``-ed one, is refused rather than reinterpreted.
- ``parity_consistent`` and ``converged`` are None and ``sources`` is
  empty: these need the run.

The decomposition keeps one gathered copy of the gap per element (8 in C4v,
12 in C6v), each of 16·Nx·Ny·Nz·nω bytes: a 64×64 dynamic gap with 2048
frequencies needs about 1.8 GB.

Scan columns
============

``scan`` has two columns that read ``gap_symmetry`` once per row:

.. list-table::
   :header-rows: 1
   :widths: 25 10 65

   * - Name
     - Type
     - Value
   * - ``gap_symmetry``
     - str
     - ``dominant``, the irrep name (``"B1"``).
   * - ``gap_symmetry_weight``
     - float
     - ``weights[dominant]``.

- They are not in ``hr.DEFAULT_OBSERVABLES``. Request them by name and give
  ``point_group=`` (``"C4v"`` or ``"C6v"``). ``point_group=`` is accepted
  only together with at least one of them; the weight alone is a valid
  request. A missing or extra ``point_group`` and an unknown group raise
  ``ValueError`` before any run is opened.
- ``lattice_tol=`` of ``scan`` is passed on to ``gap_symmetry`` (default
  1e-6, at most 1e-3), for a Geometry file written with fewer digits. Like
  ``point_group=``, it is accepted only together with one of the columns,
  and a bad value raises ``ValueError`` before any run is opened.
- ``table.meta["point_group"]`` records the group (None when not given),
  ``table.meta["lattice_tol"]`` the tolerance used (None without the
  columns).
- They are defined for runs whose input has a top-level ``[eliashberg]``
  table (exact case), as ``lambda``; other rows are in ``undefined``. A run
  opened without its input file gives a ``needs_input`` info.
- A refusal of ``gap_symmetry`` (two orbitals, a spin-orbital run, a
  lattice or mesh without the symmetry) is one ``error`` listing both
  columns; a missing gap file is a ``missing_output`` warning. With
  ``strict=True`` the exception is raised.
- A gap that is not converged keeps its values and adds a
  ``not_converged`` warning on the requested gap columns. For a FLEX-mode
  input, whose ``hwave_sc`` works on the FLEX run's own last iterate, the
  gap columns are also covered by the SCF warning (see :doc:`results_scan`).
- ``legacy=`` of ``scan`` is passed on to ``gap_symmetry``.

Errors
======

``gap_symmetry`` raises ``ValueError`` for a ``point_group`` not in
``hr.POINT_GROUPS`` and a bad ``lattice_tol`` before any file is read.
Then, in this order:

#. the errors of reading the input file;
#. the Geometry file (missing: ``MissingOutputError``) and the k mesh
   (``CellShape``, ``SubShape``: ``UnsupportedLayoutError``);
#. ``UnsupportedLayoutError`` naming the Geometry file for a spin-orbital
   run or one with more than one orbital;
#. the errors of ``read_pairing_gap``;
#. ``UnsupportedLayoutError`` for the decomposition: lattice vectors that
   are not finite, singular or collinear, or without the symmetry of the
   group (the Geometry file); a mesh the group does not map onto itself
   (the input file); a gap that is zero everywhere or breaks the array
   contract (the gap file).

``decompose`` raises ``ValueError`` for all of these.
