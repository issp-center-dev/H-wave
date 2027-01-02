.. highlight:: none

.. _Ch:Config_UHFR:

Parameter file
--------------------------------

The parameter file specifies calculation conditions of H-wave in TOML format.
This file consists of these three sections:

#. ``mode`` section to set calculation mode,

#. ``log`` section to set standard log output,

#. ``file`` section to set file and directory paths.
   This section consists of two subsections, ``input`` and ``output``.

A sample file reads as follows:

::

    [log]
    print_level = 1
    print_step = 20
    [mode]
    mode = "UHFr"
    [mode.param]
    Nsite = 8
    2Sz = 0
    Ncond = 8
    IterationMax = 1000
    EPS = 8
    RndSeed = 123456789
    T = 0.0
    [file]
    [file.input]
    path_to_input = ""
    OneBodyG = "greenone.def"
    [file.input.interaction]
    Trans = "trans.def"
    CoulombIntra = "coulombintra.def"
    [file.output]
    path_to_output = "output"
    energy = "energy.dat"
    eigen = "eigen"
    green = "green.dat"

File format
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
TOML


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
  This parameter specifies calculation mode.
  Set to ``UHFr`` when using coordinate-space UHF.

- ``flag_fock``

  **Type :**
  Boolean (default value is ``true``)

  **Description :**
  When this parameter is ``true``, the Fock term is considered.
  If it is ``false``, only the Hartree term is considered.

.. note::

   The UHFr solver does not support spin-orbital interaction (``enable_spin_orbital``). To handle spin-orbital interaction, use the UHFk solver (wave-number space version).


``mode.param`` section
================================

``mode.param`` section sets parameters of the calculation.

- ``T``

  **Type :**
  Float (default value is ``0``)

  **Description :**
  This parameter specifies temperature. It must be greater than or equal to zero.

- ``2Sz``

  **Type :**
  Integer, String, or None (default value is None)

  **Description :**
  Twice the size of the :math:`z` component of the total spin is specified
  when it is set to a fixed value.
  In this case, the up and down spin components are calculated separately.
  If this parameter is not given, or it is set to ``"free"``, the spin space is
  not separated in the calculation.

  This parameter should not be specified when ``Sz`` is not conserved (e.g. when
  the spin-orbital interaction is present).

  ``2Sz`` takes a value between ``-Nsite`` and ``Nsite``. ``|2Sz|`` must not exceed
  ``Ncond`` nor ``2 * Nsite - Ncond``, and ``2Sz`` must have the same parity as ``Ncond``.
  A fractional number of electrons (``Ncond_round_mode = "as-is"``) cannot be combined with a fixed ``2Sz``.
  A ``2Sz`` that is not an integer is always refused.

- ``Nsite``

  **Type :**
  Integer

  **Description :**
  This parameter specifies the number of sites. It must be greater than or equal to one.

- ``Ncond``

  **Type :**
  Integer

  **Description :**
  This parameter specifies the number of conduction electrons. It must be greater than or equal to one,
  and not greater than ``2 * Nsite``. A value outside this range is an error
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

- ``IterationMax``

  **Type :**
  Integer (default value is ``20000``)

  **Description :**
  This parameter specifies the maximum number of iterations. It must be greater than or equal to zero.


- ``EPS``

  **Type :**
  Integer (default value is ``6``)

  **Description :**
  This parameter specifies the convergence criterion.
  The solver iteration will be terminated when
  the norm of the difference between the previous and new Green's function falls
  below :math:`10^{\rm -EPS}`.
  The residue is defined by
  :math:`R = \sqrt{\sum_{i,j} \left| G_{ij}^{\rm new} - G_{ij}^{\rm old} \right|^2} \,/\, (2N^2)`,
  where :math:`N` is the number of sites and :math:`i`, :math:`j` run over the :math:`2N` pairs of site and spin
  (see :ref:`subsec:scf_status.dat`).
  It must be greater than or equal to zero.

- ``Mix``

  **Type :**
  Float (default value is ``0.5``)

  **Description :**
  This parameter specifies the ratio :math:`\alpha` of simple-mixing
  when the Green's function is updated by the previous and the new one.
  It must be between 0 and 1.
  If it is set to 1, the previous value will not be mixed.
  See :ref:`Algorithms <algorithm_uhf_sec>` section for simple-mixing algorithm.

- ``RndSeed``

  **Type :**
  Integer (default value is ``1234``)

  **Description :**
  This parameter specifies the seed of random numbers.

- ``ene_cutoff``

  **Type :**
  Float (default value is ``100.0``)

  **Description :**
  This parameter specifies a cut-off to avoid overflow when the Fermi distribution function is calculated.

- ``strict_hermite``

  **Type :**
  Boolean (default value is ``false``)

  **Description :**
  This parameter specifies strictness of Hermiticity checks when the interaction definitions are read from files.
  If it is set to ``true``, the program stops when the deviation larger than ``hermite_tolerance`` is detected.
  If it is set to ``false``, a warning message will be shown and the program execution continues. 

- ``hermite_tolerance``

  **Type :**
  Float (default value is :math:`10^{-8}`)

  **Description :**
  This parameter specifies the tolerance of the deviation from Hermiticity condition
  :math:`|t_{ij} - t_{ji}^*| < \varepsilon`.

- ``trustme_interaction_range``

  **Type :**
  Boolean (default value is ``false``)

  **Description :**
  Relax the checks of the ranges of the parameters in this section, including ``Ncond`` and ``2Sz``;
  if ``true``, warn and continue execution, otherwise stop. The range of ``filling`` is always checked.

``log`` section
================================

- ``print_level``

  **Type :**
  Integer (default value is ``1``)

  **Description :**
  This parameter specifies verbosity of the standard log output.
  When it is set to ``1``, the detailed information will be printed.

- ``print_step``

  **Type :**
  Integer (default value is ``1``)

  **Description :**
  This parameter specifies the interval between outputs of calculation logs to the standard output during iterations.
  It must be greater than or equal to one.

- ``print_check``

  **Type :**
  String

  **Description :**
  This parameter specifies the output logfile to which the calculation logs are written during the iterations besides the standard output.
  If it is not given, the logs are not exported to files.

``file`` section
================================

This section consists of ``input`` and ``output`` subsections.
The former specifies settings on input files (e.g. locations and names of files),
while the latter on output files, as described below.

``file.input`` section
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- ``path_to_input``

  **Type :**
  String (default value is ``""``)

  **Description :**
  This parameter specifies the directory in which the input files are located.

- ``Initial``

  **Type :**
  String (default value is ``""``)

  **Description :**
  This parameter specifies the input file for the initial configuration.
  If it is not given, the initial configuration is made of small random numbers generated with ``RndSeed``.

- ``OneBodyG``

  **Type :**
  String (default value is ``""``)

  **Description :**
  This parameter specifies the input file that contains a list of indices of one-body Green's function to export.


``file.input.interaction`` section
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The keys of this section are case-insensitive (``trans`` is treated as ``Trans``); giving the same key more than once with different capitalization is an error.

- ``Trans``

  **Type :**
  String (default value is ``""``)

  **Description :**
  This parameter specifies the input file for general one-body interaction term.

- ``InterAll``

  **Type :**
  String (default value is ``""``)

  **Description :**
  This parameter specifies the input file for generalized two-body interaction term.

- ``CoulombIntra``

  **Type :**
  String (default value is ``""``)

  **Description :**
  This parameter specifies the input file for on-site Coulomb interaction term.

- ``CoulombInter``

  **Type :**
  String (default value is ``""``)

  **Description :**
  This parameter specifies the input file for inter-site Coulomb interaction term.

- ``Hund``

  **Type :**
  String (default value is ``""``)

  **Description :**
  This parameter specifies the input file for Hund interaction term.

- ``PairHop``

  **Type :**
  String (default value is ``""``)

  **Description :**
  This parameter specifies the input file for pair-hopping term.

- ``Exchange``

  **Type :**
  String (default value is ``""``)

  **Description :**
  This parameter specifies the input file for exchange interaction term.

- ``Ising``

  **Type :**
  String (default value is ``""``)

  **Description :**
  This parameter specifies the input file for Ising interaction term.

- ``PairLift``

  **Type :**
  String (default value is ``""``)

  **Description :**
  This parameter specifies the input file for pair-lift interaction term.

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
  This parameter specifies the directory to store the output files.

- ``energy``

  **Type :**
  String

  **Description :**
  This parameter specifies the output file for energies.
  If it is not given, the output is not exported.

- ``eigen``

  **Type :**
  String

  **Description :**
  This parameter specifies the output file for eigenvalues of Hamiltonian.
  If it is not given, the output is not exported.

- ``green``

  **Type :**
  String

  **Description :**
  This parameter specifies the output file for one-body Green's function.
  The elements listed in ``OneBodyG`` of ``file.input`` are written; without ``OneBodyG`` an error message is shown and the file is not written.
  If it is not given, the output is not exported.

- ``initial``

  **Type :**
  String

  **Description :**
  This parameter specifies the output file for one-body Green's function in a format suitable for the initial configuration.
  If it is not given, the output is not exported.

- ``fij``

  **Type :**
  String

  **Description :**
  This parameter specifies the output file for pair-orbital factor :math:`f_{ij}`.
  It is available for ``2Sz = 0`` (the file name is prefixed with ``Sz0_``) and, for an even integer number of electrons, without a fixed ``2Sz`` (prefixed with ``sz-free_``).
  In the other cases a warning is shown and the file is not written.
  If it is not given, the output is not exported.

- ``scf_status``

  **Type :**
  String (default value is ``"scf_status.dat"``)

  **Description :**
  This parameter specifies the output file for the convergence status of
  the SCF loop (see :ref:`subsec:scf_status.dat`). Unlike the other keys of
  this section, it is exported by default; set it to ``""`` to disable the
  output. The value must be a string, and the file must not be the same file as
  another result file of the run (as written, including the ``.npz`` suffix
  and generated names, ignoring case) or the ``print_check`` file.
