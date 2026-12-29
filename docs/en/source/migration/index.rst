.. _migration_v2:

***************************************
Migration from version 1.0 to 2.0
***************************************

This chapter is for users who have input files, scripts or results of H-wave
v1.0.0 or v1.0.1. Several quantities change for the same input. In some of
these cases the v1.0 value was wrong, and the calculation has to be repeated.

What to check
=============

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - If you used
     - What changes
   * - UHFr or UHFk at :math:`T > 0`
     - Meaning of the total and band energies (:ref:`migration_v2_uhf`)
   * - UHFk with ``Ising``
     - The interaction is four times stronger for the same file
   * - UHFk with off-site interactions between different orbitals and complex
       hopping
     - Interaction energy
   * - UHFk with a sublattice, and ``green.npz``
     - The ``green`` array
   * - UHFk ``onebodyg`` or ``initial_uhf``
     - An old ``greenone.dat`` has to be written again
   * - UHFr with ``InterAll``
     - Terms with :math:`j = k` and :math:`i \neq l`
   * - RPA with two or more orbitals and inter-orbital interactions
     - The scheme chosen by ``calc_scheme = "auto"``, the shape of ``chiq``,
       and its values in the ``general`` scheme (:ref:`migration_v2_rpa_auto`)
   * - RPA without ``matsubara_frequency`` in the input
     - Only the zero frequency of ``chi0q`` and ``chiq`` is written
   * - RPA for a model without inversion symmetry, or with ``SubShape`` larger
       than 1
     - Momentum labels, and ``chiq`` for off-site interactions
   * - RPA with ``enable_spin_orbital``
     - **The input files have to be converted** (:ref:`migration_v2_so`)
   * - RPA with ``coeff_tail`` or ``green_init``
     - ``chi0q`` and ``chiq``

A sublattice means ``SubShape`` larger than 1 in some direction. An input
*without* ``SubShape`` has one too, because ``SubShape`` then equals
``CellShape``. Write ``SubShape = [1, 1, 1]`` unless a sublattice is intended.

Requirements
============

.. list-table::
   :header-rows: 1
   :widths: 25 35 40

   * -
     - v1.0.1
     - v2.0.0
   * - Python
     - 3.7 or later
     - **3.10 or later**
   * - NumPy
     - 1.14 or later, below 2
     - **1.26 or later, below 3**
   * - SciPy
     - 1.7 or later
     - **1.11 or later**
   * - threadpoolctl
     - not used
     - 3.1 or later (installed automatically)

With Python 3.9 or older, ``pip install hwave`` keeps installing v1.0.1.
Create a new environment with Python 3.10 or later before upgrading.
Optional packages are installed with ``pip install "hwave[ir]"`` (IR basis),
``"hwave[export]"`` (NetCDF output) and ``"hwave[plot]"`` (plots).

.. _migration_v2_uhf:

UHFr and UHFk
=============

**Energies at finite temperature.**
``Energy_Total`` and ``Energy_Band`` (``Energy_total`` and ``Energy_band`` in
UHFr) are now the internal energy. v1.0 wrote the free energy under these
names; that number is now in ``FreeEnergy_Total`` and ``FreeEnergy_Band``. Use
these lines to compare with v1.0. Nothing changes at :math:`T = 0`.

**More lines in energy.dat.**
The free energies, ``Sx`` and ``Sy``, and for UHFk also ``ChemicalPotential``,
were added. Read the file by name and not by line number.

**UHFk Ising interaction.**
The term is now :math:`J (n_\uparrow - n_\downarrow)(n_\uparrow -
n_\downarrow)`, as in the RPA; v1.0 used :math:`S^z = (n_\uparrow -
n_\downarrow)/2`. Divide the coefficients by 4 to reproduce old results. UHFr
keeps its definition.

**UHFk interaction energy.**
The energy of off-site ``CoulombInter``, ``Hund``, ``Exchange`` and ``PairHop``
terms between different orbitals was wrong for complex hopping. The Green
function was right.

**UHFk green array with a sublattice.**
The ``green`` array of ``green.npz`` was wrong in v1.0; the energies and the
``green_sublattice`` array were right. Write the file again if you used the
``green`` array, for example as ``green_init`` of the RPA.

**UHFk onebodyg and initial_uhf.**
In v1.0.1 both stopped with an error on NumPy 1.24 or later; they work now. The
content of ``greenone.dat`` changed for some states and the file has no version
marker, so do not read a file of v1.0 with ``initial_uhf``: write it again. See
:ref:`the note on greenone.dat <uhfk-greenone-migration>` for the elements
concerned.

**UHFk with enable_spin_orbital.**
This mode stopped with an array-index error in v1.0.1 for models with
interactions, and works now. The input convention is that of
:ref:`migration_v2_so`.

**UHFr InterAll.**
Terms with :math:`j = k` and :math:`i \neq l` put their one-body part on the
wrong element. Repeat such calculations.

.. _migration_v2_rpa:

RPA
===

.. _migration_v2_rpa_auto:

Scheme and array shape
----------------------

The default ``calc_scheme = "auto"`` now selects ``general`` when orbitals are
mixed by hopping, or when ``Exchange`` or ``PairHop`` is present. ``general``
is exact for the given interactions but needs more time and memory, and the
arrays get more axes. With :math:`n = 2 N_\text{orb}`, ``chiq`` has the shape

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * -
     - v1.0.1
     - v2.0.0
   * - ``CoulombInter``, ``Hund``, ``Ising`` between mixed orbitals
     - ``reduced``: ``(nfreq, nq, n, n)``
     - ``general``: ``(nfreq, nq, n, n, n, n)``
   * - ``Exchange``, or ``PairLift`` between mixed orbitals
     - ``squashed``: ``(nfreq, nq, 2, 2, norb, 2, 2, norb)``
     - ``general``: ``(nfreq, nq, n, n, n, n)``

There are two ways to adapt a script written for the first row:

- set ``calc_scheme = "reduced"`` in ``[mode]``. The array of v1.0.1 is then
  reproduced (apart from the corrections listed below); for mixed orbitals it is
  an approximation, and a warning says so;
- keep ``auto`` and take the density part of the new array:

  .. code-block:: python

     import numpy as np

     data = np.load("output/chiq.npz")
     chiq = data["chiq"]
     if chiq.ndim == 6:                       # general scheme
         chiq = np.einsum("kqaabb->kqab", chiq)

The scheme that was used is recorded in the file as ``calc_scheme``, and the
reason for the choice as ``scheme_resolution``. See
:ref:`the description of calc_scheme <rpa_calc_scheme_auto>`.
``calc_scheme = "squashed"`` was removed.

In the ``general`` scheme, v1.0.1 also left out some components of on-site
inter-orbital interactions (``CoulombInter``, ``Hund``, ``Ising``,
``Exchange``, and ``PairHop`` with a complex coefficient). Repeat such
calculations.

Frequencies
-----------

The default of ``matsubara_frequency`` is ``"center"`` instead of ``"all"``.
``chi0q`` and ``chiq`` keep their frequency axis, with length 1; the values are
the same as before. Set ``matsubara_frequency = "all"`` in ``[mode.param]`` to
write every frequency. A script that reads the static part as
``chiq[Nmat//2]`` has to find the position from ``freq_index``:

.. code-block:: python

   # Nmat is the value of [mode.param] Nmat
   i0 = list(data["freq_index"]).index(Nmat // 2)
   chi_static = data["chiq"][i0]

Momentum labels and off-site interactions
-----------------------------------------

- The Fourier transform is :math:`e^{+i\mathbf{k}\cdot\mathbf{R}}` everywhere.
  For models without inversion symmetry, and for ``1 < SubShape < CellShape``,
  ``chi0q`` and ``chiq`` at :math:`\mathbf{q}` are the v1.0 values at
  :math:`-\mathbf{q}`. New files contain ``momentum_convention =
  "e_plus_ikR"``. A ``chi0q`` file of v1.0 that differs between
  :math:`\mathbf{q}` and :math:`-\mathbf{q}` is refused as an input: compute it
  again.
- ``chiq`` was wrong in v1.0 for off-site interactions between different
  orbitals without inversion symmetry, and for off-site interactions with
  ``1 < SubShape < CellShape``. Repeat these calculations.
- With hopping to both :math:`R = +1` and :math:`R = -1` on a lattice of length
  2, v1.0 kept only one of the two rows.

Other changes
-------------

- With ``coeff_tail`` other than 0, ``chi0q`` and ``chiq`` change, because the
  correction now includes the end point at :math:`\tau = 0`.
- With ``green_init`` and inter-orbital ``CoulombInter``, the Fock term is now
  included in the band.

.. _migration_v2_so:

Spin-orbital input (``enable_spin_orbital``)
============================================

.. warning::

   The numbering of the orbitals in the **Transfer file** changed. A file of
   v1.0 for two or more orbitals is read **without an error or a warning** and
   then describes a different model. Convert the file before you use it.

With :math:`N` physical orbitals (:math:`\alpha = 0, \dots, N-1`) and the spin
:math:`s` (0: up, 1: down):

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * -
     - v1.0
     - v2.0.0
   * - Orbital index in the Transfer file (from 1)
     - :math:`\alpha + N s + 1` (all up, then all down)
     - :math:`2\alpha + s + 1` (up and down alternate)
   * - ``Norbit`` in ``geom.dat``
     - :math:`N`
     - :math:`2N`
   * - Orbital index in the interaction files
     - :math:`1, \dots, N`
     - :math:`1, \dots, N` (unchanged)
   * - Index order of ``chi0q`` and ``chiq``
     - :math:`\alpha + N s`
     - :math:`\alpha + N s` (unchanged)

For two orbitals, the indices 1, 2, 3, 4 of the old Transfer file become 1, 3,
2, 4. The following script converts a Transfer file; the orbital positions in
``geom.dat`` also have to be repeated for each spin, in the new order.

.. code-block:: python

   # convert_transfer.py: python convert_transfer.py N old.dat new.dat
   import sys

   n = int(sys.argv[1])                       # number of physical orbitals

   def new_index(i):
       spin, orb = divmod(int(i) - 1, n)
       return 2 * orb + spin + 1

   with open(sys.argv[2]) as f:
       lines = f.read().splitlines()
   nr = int(lines[2])                         # number of R points
   head = 3 + (nr + 14) // 15                 # degeneracies, 15 per line
   with open(sys.argv[3], "w") as f:
       f.write("\n".join(lines[:head]) + "\n")
       for line in lines[head:]:
           if line.split():
               rx, ry, rz, a, b, *value = line.split()
               print(rx, ry, rz, new_index(a), new_index(b), *value, file=f)

The values of ``chiq`` also change, because the interaction now includes the
exchange part that acts on spin flips. ``spinful_vertex_exchange = false`` in
``[mode.param]`` leaves this part out, as v1.0 did. When the Hamiltonian does
not mix the spins, v1.0 wrote zeros for the spin-flip components of ``chiq``
in the ``general`` scheme; they are now calculated.

.. _migration_v2_refused:

Inputs that are refused now
===========================

These inputs ran in v1.0 and now stop with an error.

- Off-site or inter-orbital interaction rows :math:`(\mathbf{R}, a, b)` without
  the row :math:`(-\mathbf{R}, b, a)` with the complex conjugate value (UHFk
  and RPA). Add the missing rows.
- ``CoulombInter`` of an orbital with itself at :math:`\mathbf{R} = 0`. Use
  ``CoulombIntra``, and add half of the value to the on-site energy.
- ``CoulombIntra`` rows that are off-site or between different orbitals.
- Complex coefficients in UHFk for ``CoulombInter``, ``Hund``, ``Ising``,
  ``Exchange`` and ``PairLift``.
- NaN or infinite coefficients.
- ``calc_scheme = "squashed"``. Use ``"reduced"`` or ``"general"``.
- ``calc_scheme`` or ``enable_spin_orbital`` in ``[mode.param]``. Move them to
  ``[mode]``; v1.0 ignored them there.
- Extra columns in interaction files, such as a comment at the end of a row.
- ``Extern`` files with orbital indices outside the model, a wrong number of
  orbitals in the header, or a table that is not Hermitian.
- Two output names in ``[file.output]`` that refer to the same file. v1.0
  overwrote the first output with the second.

The program ``hwave`` also returns exit status 1 for an unknown ``mode``; v1.0
returned 0.

.. _migration_v2_limits:

Limits of the FLEX and superconductivity solvers
================================================

FLEX (``mode = "FLEX"``), the linearized Eliashberg solver ``hwave_sc`` and the
temperature sweep ``hwave_tsweep`` are new in 2.0. Know the following limits
before you use their results.

**Approximation**

- FLEX describes the paramagnetic metal. It has no ordered state and no Mott
  transition, and it does not include the Aslamazov--Larkin and Maki--Thompson
  vertex corrections (:ref:`flex_scope`).
- Near a magnetic or charge instability the self-consistent loop may stop, or
  reach a solution that depends on the starting point. Check the convergence
  record of the run and see :ref:`flex_near_instability`.
- The Eliashberg equation is linearized: it gives the eigenvalue
  :math:`\lambda` of the pairing kernel and the form of the gap at the
  transition, not the gap amplitude below :math:`T_c`. Only an eigenvalue that
  the output marks as converged can be used (:ref:`sc_eigen_convergence`).

**Interactions and schemes**

- FLEX with ``calc_scheme = "reduced"`` refuses ``Exchange`` and ``PairHop`` and
  is approximate for other inter-orbital interactions. ``auto`` selects
  ``general`` for them.
- The exchange-type contributions of off-site interactions are included only
  with the bond-resolved channels (``longitudinal_bond_channels`` in FLEX,
  ``bond_channels`` in ``hwave_sc``; :ref:`sc_bond_channels_static`).

**Frequency-dependent gap**

- ``frequency = "dynamic"`` needs the output files of a FLEX run. In
  spin-orbital mode ``chi0q_mode = "calc"`` works without them.

**Spin-orbital mode**

- FLEX needs ``calc_scheme = "general"`` and ``flex_hartree_fock = true``
  (:ref:`flex_spin_orbital`).
- Off-site interactions need the bond-resolved channels in FLEX and in
  ``hwave_sc``; without them they are refused (:ref:`flex_so_bond_tutorial`,
  :ref:`sc_so_bond_static`, :ref:`sc_so_bond_dynamic`).
- With bond-resolved channels, ``frequency = "dynamic"`` supports neither the IR
  basis nor ``gpu_required = true``.
- ``hwave_sc`` accepts only ``eigenvalue_method = "arnoldi"``
  (:ref:`sc_spin_orbital`).
- ``hwave_tsweep`` needs ``warm_start = false``, and with bond-resolved channels
  also ``run_eliashberg = false`` (:ref:`sc_tsweep`).

**GPU**

- The automatic tests run on CPUs only. Compare a small case with ``gpu =
  false`` on your machine before a long GPU calculation.

Results of development versions
===============================

FLEX, ``hwave_sc`` and ``hwave_tsweep`` changed many times before the release.
Repeat calculations made with a version installed from the ``develop`` branch.
The notes on individual changes are in the tutorials (for example
:ref:`flex_second_order_tutorial` and :ref:`sc_eigen_convergence`).
