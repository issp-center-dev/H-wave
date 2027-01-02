.. highlight:: none

.. _Ch:Config:

Parameter files
--------------------------------

The parameter file specifies calculation conditions and parameters for H-wave
in TOML format. It is composed of the following three sections.

#. ``mode`` section for specifying calculation conditions,

#. ``log`` section for setting standard outputs,

#. ``file`` section for setting file paths: It contains ``input`` and ``output`` subsections.

An example of the file is shown below:

.. literalinclude:: ../../sample/input.toml


File format
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
TOML format


Parameters
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``mode`` section
================================

The names of sections and keys are read in any case, and a name given twice in
different case is an error. Only the keys ``mode``, ``calc_scheme``, ``calc_type``,
``enable_spin_orbital`` and ``flag_fock`` (those the chosen solver supports,
see below) are written in the ``mode`` table itself; every other solver
parameter goes in ``mode.param``.
``hwave`` stops with an error, before it reads or writes other files, when any
section contains an unknown key or a key of another section; the message names
the right spelling or place where it can. Top-level sections whose name starts
with ``x-`` are not read and can hold your own notes. A key that only other
solvers read gives a warning at the start. At the end of a run ``hwave`` warns
about the ``mode.param`` keys of the solver that the run did not read, because
they have no effect under the current settings.

- ``mode``

  **Type :**
  String

  **Description :**
  This parameter specifies the calculation mode. 
  Set to ``"UHFk"`` for calculations of the wave-number space UHF.


- ``flag_fock``

  **Type :**
  Boolean (Default value is ``true``)

  **Description :**
  If ``true``, include the Fock term in the Hamiltonian, otherwise, exclude it (Hartree approximation).

- ``enable_spin_orbital`` (default value is ``false``)

  **Type :**
  Boolean (a recognized string such as ``"true"`` is accepted with a warning;
  an unrecognized value is an error)

  **Description :**
  This parameter specifies whether to allow spin-orbital interaction.
  If it is set to true, the orbital indices in Transfer term are interpreted in the way that they include the orbital index :math:`\alpha` (from 0 to :math:`N_\text{orb}-1`) and the spin index :math:`s` (0 for up, 1 for down) by :math:`2\alpha + s`, i.e. the spin is the inner (interleaved) index.
  Interaction terms (CoulombIntra, CoulombInter, Coulomb, Hund, Ising, Exchange, PairLift, PairHop) are also supported in spin-orbital mode, handled via a virtual spin decomposition.

``mode.param`` section
================================

``mode.param`` section contains the parameters for the calculation.

- ``CellShape``

  **Type :**
  Integer array

  **Description :**
  This parameter specifies the shape of the lattice Lx, Ly, Lz.

- ``SubShape``

  **Type :**
  Integer array (default value is ``[`` Lx, Ly, Lz ``]``)

  **Description :**
  This parameter specifies the shape of the sublattice Bx, By, Bz.

- ``T``

  **Type :**
  Float (default value is 0)

  **Description :**
  This parameter specifies the temperature.
  It must be greater than or equal to zero.

- ``Ncond``

  **Type :**
  Integer

  **Description :**
  This parameter specifies the number of conduction electrons.
  It must be greater than or equal to one, and not greater than the number of one-particle states
  (``Lx * Ly * Lz * norb * 2``; without the factor 2 when ``enable_spin_orbital = true``,
  where ``norb`` includes the spin). A value outside this range is an error
  (a warning when ``trustme_interaction_range = true``). ``Ncond = 0`` counts as not given: without
  ``filling`` it is always refused, and an empty system is requested with ``filling = 0.0``.

- ``Nelec``

  **Type :**
  Integer

  **Description :**
  Another name of ``Ncond``. If both are specified, ``Ncond`` is used and a warning is shown;
  with ``Ncond = 0``, which counts as not given, ``Nelec`` is used.

- ``filling``

  **Type :**
  Float

  **Description :**
  This parameter specifies the filling ratio of electrons with respect to the number of states.
  It must be between 0 and 1.
  If both ``Ncond`` and ``filling`` are specified, the program will be terminated with error.

- ``Ncond_round_mode``

  **Type :**
  String (default value is ``"strict"``)

  **Description :**
  This parameter specifies how the number of electrons calculated from the ``filling`` parameter is rounded to an integer value. The parameter must take one of the following values.

    - ``as-is``:  the value is not rounded to an integer. (returns a floating-point number) It requires ``T`` greater than zero.
    - ``round-up``:  the value is rounded up.
    - ``round-down`` or ``round-to-zero``:  the value is rounded down.
    - ``round-off``:  the value is rounded to the closest integer. (A fraction of exactly 0.5 is rounded up.)
    - ``round``:  the value is rounded by the ``round`` function of Python. (A fraction of exactly 0.5 is rounded to the even neighbor: 0.5 to 0 and 1.5 to 2.)
    - ``strict``:  if the value is not an integer value, the program terminates with error.
    - ``exact``:  if the value is not an integer value, a warning message will be shown and the value is rounded to an integer as ``round``.

- ``2Sz``

  **Type :**
  Integer, or the string ``"free"`` (default: not set, which is the same as ``"free"``)

  **Description :**
  Twice the :math:`z` component of the total spin, when it is fixed.
  The up and down spin sectors are then solved separately, with
  ``(Ncond + 2Sz)/2`` and ``(Ncond - 2Sz)/2`` electrons, and the spin-off-diagonal
  elements of the mean-field Hamiltonian are not used.
  If this parameter is not given, or it is set to ``"free"``, the spin space is not separated.
  The electrons of each spin must fit into half of the one-particle states, so that ``|2Sz|``
  must not exceed ``Ncond`` nor the number of states minus ``Ncond``.
  ``2Sz`` must have the same parity as ``Ncond`` (so that a fractional number of electrons,
  ``Ncond_round_mode = "as-is"``, is refused). A ``2Sz`` that is not an integer is always refused.
  ``2Sz`` cannot be combined with
  ``enable_spin_orbital = true``. One-body spin-flip terms in ``Transfer`` are an error
  with a fixed ``2Sz``. Interaction terms that do not conserve :math:`S_z` (``PairLift``)
  contribute only spin-off-diagonal elements, so a fixed ``2Sz`` ignores them: the run
  continues and logs one warning that names them. Omit ``2Sz`` (or set ``2Sz = "free"``) to include them.

- ``IterationMax``

  **Type :**
  Integer (default value is 20000)

  **Description :**
  This parameter specifies the maximum number of iterations.
  It must be greater than or equal to zero.

- ``EPS``

  **Type :**
  Integer (default value is 6)

  **Description :**
  This parameter specifies the convergence criterion.
  It is considered convergent when the norm of the difference between the previous and the new Green's function falls below :math:`10^{\rm -EPS}`.
  The residue is defined by
  :math:`R = 2 \sqrt{\sum \left| G^{\rm new} - G^{\rm old} \right|^2} \,/\, \mathrm{size}(G)`,
  where the sum runs over all elements of the Green's function array, that is, over the translation vectors
  and the pairs of spin and orbital, and :math:`\mathrm{size}(G)` is the number of these elements
  (see :ref:`subsec:scf_status_uhfk.dat`).
  It must be greater than or equal to zero.

- ``Mix``

  **Type :**
  Float (default value is 0.5)

  **Description :**
  This parameter specifies the ratio :math:`\alpha` of simple-mixing
  when the Green's function is updated by the previous and the new one.
  It must be between 0 and 1.
  If it is set to 1, the previous value will not be mixed.

  See :ref:`Algorithms <algorithm_uhf_sec>` section for the simple-mixing algorithm.

- ``RndSeed``

  **Type :**
  Integer (default value is 1234)

  **Description :**
  This parameter specifies the seed of the random number generator.

- ``ene_cutoff``

  **Type :**
  Float (default value is 100.0)

  **Description :**
  This parameter specifies the cutoff to avoid overflow in the calculations of the Fermi distribution function: the weight of an energy with :math:`(\epsilon - \mu)/T` larger than the cutoff is zero. **Release note:** an energy exactly at the cutoff, :math:`(\epsilon - \mu)/T =` ``ene_cutoff``, is evaluated (its weight is :math:`1/(1 + e^{c})` for the cutoff :math:`c`, :math:`3.7 \times 10^{-44}` for the default); earlier releases set it to zero. An energy that is not a number (NaN) gives a NaN weight; earlier releases counted it as an empty level, so that the chemical potential was computed without it. The chemical potential search now stops with an error in that case.

- ``strict_hermite``

  **Type :**
  Boolean (default value is false)

  **Description :**
  This parameter specifies the strictness of checking Hermiticity of the interaction definitions when they are read from files.
  If it is true, the program will be terminated with error when there are deviations greater than ``hermite_tolerance``. If it is false, only the warning messages will be shown, and the calculation continues.

- ``hermite_tolerance``

  **Type :**
  Float (default value is :math:`10^{-8}`)

  **Description :**
  This parameter specifies the tolerance for the Hermiticity condition
  :math:`|t_{ij} - t_{ji}^*| < \varepsilon`.

- ``trustme_interaction_range``

  **Type :**
  Boolean (default value is false)

  **Description :**

  Relax the checks that the distances of hopping and interaction are within the halves of ``CellShape``;
  if true, warn and continue execution, otherwise stop.
  The checks of the ranges of the parameters in this section, including ``Ncond`` and ``2Sz``,
  are relaxed in the same way, except for the range of ``filling``, which is always checked.
  When true, a translation vector outside ``CellShape`` is folded back into the cell
  (component-wise modulo ``CellShape``), and entries that fold onto the same vector are summed.
  On the ``CellShape`` k-mesh this gives the same Hamiltonian as the unfolded table.
  The type of each row is still judged on the vector as written: for example, an inter-site
  row whose vector folds to zero remains an inter-site interaction with a periodic image.

``log`` section
================================

- ``print_level``

  **Type :**
  Integer (default value is 1)

  **Description :**
  This parameter specifies the verbosity of the standard output.
  If it is set to 1, a detailed information will be shown.

- ``print_step``

  **Type :**
  Integer (default value is 1)

  **Description :**
  This parameter specifies the interval to write calculation logs to the standard output
  during the iteration.
  It must be greater than or equal to one.

- ``print_check``

  **Type :**
  String (default value is None)

  **Description :**
  This parameter specifies the filename to which the calculation logs are written
  during the iteration besides the standard output.
  If it is not set, no output file will be generated.


``file`` section
================================

This section consists of ``input`` and ``output`` subsections.
The former specifies the settings on the input files (such as locations and name of the files),
and the latter on the output files (such as locations to store).

``file.input`` section
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- ``path_to_input``

  **Type :**
  String (default value is ``""``)

  **Description :**
  This parameter specifies the directory in which the input files are located.

- ``initial``

  **Type :**
  String

  **Description :**
  This parameter specifies the filename of the initial configuration
  of the one-body Green's function.
  The input file is in NumPy binary format that corresponds to the output format of
  ``green`` in ``file.output`` section.

  For a primitive cell, the NPZ archive must contain ``green``.
  For a sublattice, UHFk uses ``green_sublattice`` when present.
  Otherwise it folds ``green`` into the sublattice. If the required data
  are missing, the run stops. To start from zero, omit ``initial`` and
  set ``initial_mode = "zero"``.

  Reuse the original ``CellShape``, ``SubShape`` and ``enable_spin_orbital``
  settings. UHFk and ``python -m hwave.initial check`` reject incomplete
  or mismatched UHFk lattice metadata. UHFk applies the same check to the
  settings recorded in a file written by ``hwave.initial``. A ``green``
  file that UHFk wrote without a sublattice can be read with any ``SubShape``.
  Archives without these markers
  are still accepted if the array layout fits. Shape alone cannot
  distinguish, for example, ``[4, 1, 1]`` from ``[1, 4, 1]`` on a square
  lattice. Matching lattice metadata alone does not verify seed provenance.

- ``initial_mode``

  **Type :**
  String

  **Description :**
  This parameter specifies how the initial value of the Green's function is set when the initial configuration is not given from files. It takes one of the following:

  - ``zero``: set the initial configuration to be zero. (default)

  - ``one`` or ``unity``: set the initial configuration as :math:`G_{\alpha\sigma,\beta\sigma^\prime}(\vec{r}) = \delta_{\vec{r},0}\delta_{\alpha\beta}\delta_{\sigma\sigma^\prime}`.
  
  - ``random``: set the initial configuration by random numbers.

  - ``conventional_random``: as ``random``, but random numbers are drawn for all pairs of cells and each value is their average over the pairs with the same displacement. The memory grows with the square of the number of cells.

- ``geometry_uhf``

  **Type :**
  String

  **Description :**
  This parameter specifies the filename of the geometry in the real-space site representation,
  in the ``geometry.dat`` format written by StdFace of mVMC: three lines with one lattice vector each,
  one line with the three boundary phases (read but not used: UHFk always uses periodic boundaries),
  three lines with one supercell vector each, then one integer ``x y z orbital`` row per site.
  The site rows are numbered from 0, and that number is the site index ``i`` or ``j`` used by
  ``initial_uhf``, ``onebodyg_uhf`` and ``onebodyg``; ``x y z`` are the cell coordinates
  :math:`0 \le x < L_x` (and so on) in ``CellShape``, also when ``SubShape`` is used, and
  ``orbital`` counts from 0.
  It is required by ``initial_uhf`` and by ``onebodyg`` in ``file.output``. It is optional otherwise.

- ``initial_uhf``

  **Type :**
  String

  **Description :**
  This parameter specifies the filename of the initial configuration of the one-body Green's function
  in the real-space site representation. Each line holds one element
  ``i s j t Re Im`` (sites and spins of :math:`\langle c^\dagger_{is} c_{jt}\rangle`), without a header;
  ``i`` and ``j`` are site indices of ``geometry_uhf`` and ``s``, ``t`` are spin indices,
  0 (up) or 1 (down). This is the layout that ``onebodyg`` in ``file.output`` writes, so that output can be fed back here.
  The UHFr outputs ``green`` (headerless) and ``initial`` (five-line header) have the same rows;
  a file whose first line starts with ``=`` is read after skipping five header lines.
  A row with site ``i`` at cell :math:`\vec{R}_i`, orbital :math:`a` and site ``j`` at
  :math:`\vec{R}_j`, orbital :math:`b` sets the ``green.npz`` element
  :math:`G_{sa,tb}(\vec{R}_i-\vec{R}_j)` (displacement taken modulo ``CellShape``).
  By translation invariance only rows whose site ``i`` lies in the cell ``0 0 0`` are used;
  elements without such a row start from zero, so a complete initial state needs every
  ``(i, s, j, t)`` with ``i`` in the cell ``0 0 0`` and ``j`` over all sites.
  The other rows are not used; the number of distinct ``(i, s, j, t)`` among them is reported in one INFO line of the log.
  Rows that give the same element (a repeated ``(i, s, j, t)``, or two sites ``j`` that coincide
  after the displacement is taken modulo ``CellShape``) must agree with the first such row to :math:`10^{-10}` (absolute difference of the complex values);
  rows within this tolerance are accepted (the last one is used), and different values stop the run with an error that names
  the element and both values. A repeated ``(i, s, j, t)`` is checked when the file is read,
  for every row, including the rows that are not used.
  ``geometry_uhf`` in ``file.input`` is required. It cannot be specified together with ``initial``.
  This input requires ``SubShape = [1, 1, 1]``; otherwise the run stops with an error.
  Give sublattice-ordered states through ``initial`` (``green.npz``) instead.
  When neither ``initial`` nor ``initial_uhf`` is set,
  the initial configuration follows ``initial_mode``.

  .. _uhfk-greenone-migration:

  .. note::

     **Release and migration note: greenone.dat and initial_uhf.** ``onebodyg`` now writes
     :math:`\langle c^\dagger_{\vec{R}_i a s} c_{\vec{R}_j b t}\rangle
     = G_{sa,tb}(\vec{R}_i-\vec{R}_j)` (conventionally to ``greenone.dat``), looking the displacement
     up in the same (z-fastest) order as ``green.npz``, and ``initial_uhf`` reads it back the same way.
     Before, the writer
     read :math:`G(\vec{R}_j-\vec{R}_i)` packed x-fastest, and under ``SubShape`` larger than
     ``[1, 1, 1]`` it lost the sublattice resolution (every creation site was treated as the
     first sublattice site). With ``SubShape = [1, 1, 1]`` elements with both sites in the same
     cell are unchanged; the others can change for states without inversion symmetry (for example with
     complex hopping) and for cells extended in more than one direction. With ``SubShape`` larger
     than ``[1, 1, 1]`` any element can change, including same-cell elements on the other sublattice
     sites. The values now agree with UHFr on the same cluster. In earlier releases reading
     ``geometry_uhf`` failed on NumPy 1.24 and later, so neither ``onebodyg`` nor ``initial_uhf``
     could be used on the supported NumPy versions. The file has no version marker: regenerate any old
     ``greenone.dat`` before reusing it with ``initial_uhf``.

.. _uhfk-input-onebodyg-uhf:

- ``onebodyg_uhf``

  **Type :**
  String

  **Description :**
  This parameter specifies the filename of the list of the one-body Green's function elements
  (the ``greenone.def`` format of mVMC and UHFr: five header lines, which are skipped, then one
  ``i s j t`` row per element) to be written by :ref:`onebodyg <uhfk-output-onebodyg>`
  in ``file.output``. It is required when ``onebodyg`` is set, and optional otherwise.

``file.input.interaction`` section
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This section describes the relation of the interaction types and geometry information
to the definition files.
The keys of this section are case-insensitive (``geometry`` is treated as ``Geometry``); giving the same key more than once with different capitalization is an error.

- ``path_to_input``

  **Type :**
  String

  **Description :**
  This parameter specifies the directory in which the input files are located.
  It is independent from ``path_to_input`` in ``file.input`` section.

- ``Geometry``

  **Type :**
  String

  **Description :**
  This parameter specifies the filename for the geometry information.

- ``Transfer``, ``CoulombIntra``, ``CoulombInter``, ``Coulomb``, ``Hund``, ``Ising``, ``Exchange``, ``PairLift``, ``PairHop``

  **Type :**
  String

  **Description :**
  These parameters specify the filenames for the definitions of the corresponding interaction terms.

``file.output`` section
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Two output files of a run must not be the same file. The names are compared as
the files are written, including the ``.npz`` that is appended and the default
names, and names that differ only in case count as equal. A run with such names
is refused before the calculation starts.

- ``path_to_output``

  **Type :**
  String (default value is ``"output"``)

  **Description :**
  This parameter specifies the directory in which the output files are stored.

- ``energy``

  **Type :**
  String

  **Description :**

  This parameter specifies the name of the file to store the energy values.
  If it is not set, no output will be generated.

- ``eigen``

  **Type :**
  String

  **Description :**
  This parameter specifies the name of the file to store the eigenvalues and eigenvectors
  of the Hamiltonian.
  If it is not set, no output will be generated.

- ``green``

  **Type :**
  String (default value is ``"green"``)

  **Description :**
  This parameter specifies the name of the file to store the one-body Green's functions.
  If it is set to an empty string, no output will be generated.

.. _uhfk-output-onebodyg:

- ``onebodyg``

  **Type :**
  String

  **Description :**
  This parameter specifies the name of the file to store the one-body Green's function elements
  listed in :ref:`onebodyg_uhf <uhfk-input-onebodyg-uhf>` in ``file.input``
  in the real-space site representation (``i s j t Re Im`` per line,
  no header). Each row is :math:`\langle c^\dagger_{is} c_{jt}\rangle`, the same quantity and
  layout as the UHFr output ``green``. With ``SubShape = [1, 1, 1]`` the file can be read back
  through ``initial_uhf`` (see the :ref:`migration note <uhfk-greenone-migration>`); for larger
  ``SubShape`` restart from ``green`` through ``initial``.
  ``geometry_uhf`` and ``onebodyg_uhf`` in ``file.input`` are required.
  Under ``SubShape`` larger than ``[1, 1, 1]`` the elements keep the sublattice resolution of the
  converged state. If it is not set, no output will be generated.

- ``scf_status``

  **Type :**
  String (default value is ``"scf_status.dat"``)

  **Description :**
  This parameter specifies the name of the file to store the convergence
  status of the SCF loop (see :ref:`subsec:scf_status_uhfk.dat`). It is
  written by default; if it is set to an empty string, no output will be
  generated. The value must be a string, and the file must not be the same file as
  another result file of the run (as written, including the ``.npz`` suffix
  and generated names, ignoring case) or the ``print_check`` file.

- ``rpa``

  **Type :**
  String

  **Description :**
  This parameter specifies the name of the file to store the one-body term involving the approximated two-body interaction term by UHF method. The output may be used as an initial configuration of the RPA calculation by specifying it in the parameter ``file.input.trans_mod``.
  With a ``SubShape``, the file also carries the matrix of the sublattice (``trans_mod_sublattice``) and the settings of the run (``uhfk_cellshape``, ``uhfk_subshape`` and ``uhfk_spin_orbital``), which RPA uses to keep an order inside the sublattice.
  If it is not set, no output will be generated.

- ``export_hamiltonian``

  **Type :**
  String

  **Description :**
  This parameter specifies the prefix of the files to which the geometry and the one- and two-body terms
  used in the calculation are written, in the format of the input files of UHFk.
  The file names are the prefix followed by the name of the term and ``.dat``: for example, the prefix ``zvo_`` gives
  ``zvo_Geometry.dat``, ``zvo_Transfer.dat`` and ``zvo_CoulombIntra.dat``.
  When ``SubShape`` is larger than ``[1, 1, 1]``, the files describe the enlarged unit cell (the sublattice):
  the orbitals are those of all its sites, and the translation vectors count the enlarged cells.
  The one-body terms then have translation vectors in :math:`0, \ldots, n_i-1` (:math:`n_i` is the number of enlarged cells),
  the two-body terms the ones nearest zero. An interaction at the distance of exactly :math:`n_i/2` cells is written
  half at :math:`+n_i/2` and half at :math:`-n_i/2`. A file with such an entry needs ``trustme_interaction_range = true``
  in ``[mode.param]`` when it is used as input; the program shows a warning when it writes the file.
  A ``CoulombInter`` bond that connects an orbital with itself around the whole cell is written half at :math:`+n_1` and
  half at :math:`-n_1`, and needs the same key.
  Elements with an absolute value of :math:`10^{-12}` or less are not written, except for two-body terms with a sublattice.
  A ``Transfer`` file in the 9-column format is written in the same format.
  If it is not set, no output will be generated.
