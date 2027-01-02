.. _Ch:Troubleshooting:

Troubleshooting: error and warning messages
===========================================

This appendix groups the messages of H-wave by the situation in which they appear, and gives for each the cause and what to do. It is not a complete list: the programs have a few thousand messages, and most of them state the file, the key and the expected value themselves. The entries below are the messages that an ordinary input mistake reaches, and the ones whose remedy is not obvious from the text.

To find a message, search this page for a fixed part of its text. The parts that change from run to run (file names, values) are written in *italics*.

.. _troubleshooting_reading:

How a failure is reported
-------------------------

H-wave reports a problem in one of three forms.

- **A log line with** ``ERROR``. The line has the form

  ::

     2027-01-01 10:58:48,790 ERROR qlms: [mode.param] CellShape must be given for UHFk.

  and the program ends with exit status 1. The name before the colon (``qlms``, ``qlms.uhfk``, ``qlms.read_input``, ``qlms.wan90``, ...) is the part of the program that found the problem. No result file is written unless the entry below says otherwise.

- **A Python traceback.** The last line carries the message, for example

  ::

     ValueError: CoulombIntra in ./coulombintra.dat declares R=(0, 0, 1) orbitals (1, 1) = (8+0j): the documented operator is on-site and same-orbital (R = 0, a == b); off-site or inter-orbital entries belong in CoulombInter

  The lines above it show where in the program the check is; they are not needed to correct the input. The exit status is 1.

- **A log line with** ``WARNING``. The calculation continues and the exit status
  is not affected. A warning names something that the program ignored, replaced
  or could not confirm, so the result may not be the one that was intended.

All of these are written to the standard error, together with the ``INFO`` lines of a normal run.

Two points are easy to miss.

- **The exit status 0 does not mean that the iteration converged.** UHFr, UHFk
  and FLEX write their results also when the self-consistent iteration stops at
  ``IterationMax`` without reaching ``EPS``. Read the file ``scf_status.dat``
  (``converged = true`` or ``false``) after every run; see
  :ref:`troubleshooting_convergence`.

- **A key that the run did not use is reported at the end**, as a warning,
  after the results are written, if it belongs to the solver but not to the
  chosen settings. Read the last lines of the log also when the run has
  finished normally. An unknown key stops the program at the start.

.. _troubleshooting_toml:

The parameter file
------------------

These messages come before any interaction file is read. The line **Program**
names the programs that print them. ``hwave_check`` shows them without a
calculation (:ref:`check_input`).

- ``tomli._parser.TOMLDecodeError:`` *description* ``(at line`` *L*\ ``, column`` *C*\ ``)``

  **Cause :** The parameter file is not valid TOML at the given line and column: for example a key without a value, a string without quotation marks, or the same key or table written twice.

  **What to do :** Correct the line. Strings need quotation marks (``mode = "UHFk"``); booleans are ``true`` and ``false`` in lower case.

  **Program :** hwave, hwave_sc, hwave_tsweep, hwave_dos [error]

- ``mode is not defined in [mode]. The values are UHFr, UHFk, RPA, FLEX.``

  **Cause :** The ``[mode]`` section, or its ``mode`` key, is missing.

  **What to do :** Set ``mode`` to ``"UHFr"``, ``"UHFk"``, ``"RPA"`` or ``"FLEX"``.

  **Program :** hwave [error]

- ``mode is incorrect: mode=``\ *mode*\ ``. Write it as '``\ *name*\ ``'.``

  ``mode is incorrect: mode=``\ *mode*\ ``. The values are UHFr, UHFk, RPA, FLEX.``

  **Cause :** ``mode`` is none of ``UHFr``, ``UHFk``, ``RPA`` and ``FLEX``. The value is case-sensitive, unlike the names of sections and keys.

  **What to do :** Correct the spelling.

  **Program :** hwave [error]

- ``[``\ *table*\ ``] unknown key '``\ *key*\ ``'. Did you mean '``\ *name*\ ``'?``

  ``top level: unknown section '``\ *name*\ ``'.``

  **Cause :** H-wave has no section or key of this name. This and the following messages begin with ``top level:`` instead of a table name when the name is not inside a section. The case of a name does not matter. A similar name is suggested if there is one.

  **What to do :** Correct the spelling or remove the key. For notes of your own, use a top-level section whose name starts with ``x-``, such as ``[x-notes]``; H-wave does not read it.

  **Program :** hwave, hwave_sc, hwave_tsweep, hwave_dos, python -m hwave.initial [error]

- ``[``\ *table*\ ``] '``\ *key*\ ``' is not read here; write it as '``\ *name*\ ``' in [``\ *other table*\ ``].``

  ``[``\ *table*\ ``] '``\ *key*\ ``' is not read here; write it as the section [``\ *section*\ ``].``

  ``[mode.param] 'param': [mode.param] has no nested param table.``

  **Cause :** A key or a section is in the wrong table. For example, ``calc_scheme`` belongs in ``[mode]``, and ``Nmat`` in ``[mode.param]``.

  **What to do :** Move it as the message says.

  **Program :** hwave, hwave_sc, hwave_tsweep, hwave_dos, python -m hwave.initial [error]

- ``[``\ *table*\ ``]`` *name* ``is given more than once with different spellings (``\ *spellings*\ ``); the case of a name does not matter.``

  ``[``\ *table*\ ``]`` *name* ``is given more than once with different spellings (``\ *spellings*\ ``); keys are case-insensitive.``

  **Cause :** Sections and keys are read without regard to case, and a table gives one name twice, for example ``CoulombIntra`` and ``coulombintra``. The second form appears when a solver class is used directly from Python.

  **What to do :** Keep one of them.

  **Program :** hwave, hwave_sc, hwave_tsweep, hwave_dos, python -m hwave.initial [error]

- ``[``\ *table*\ ``]`` *name* ``must be a table, got`` *value*\ ``.``

  **Cause :** The name of a section was given a value, for example ``file = "a.toml"``.

  **What to do :** Write it as a section, such as ``[file]``, with its keys below it.

  **Program :** hwave, hwave_sc, hwave_tsweep, hwave_dos, python -m hwave.initial [error]

- ``[file.input.interaction] '``\ *key*\ ``' is not a key of`` *mode or program*\ ``. Write '``\ *name*\ ``'.``

  **Cause :** The key belongs to the other input format: UHFr reads real-space files (``Trans``, ``InterAll``, ...), the other solvers read Wannier90 files (``Geometry``, ``Transfer``, ...). The second sentence appears if the format of this solver has a corresponding key.

  **What to do :** Use the key of this solver, with a file in its format.

  **Program :** hwave, hwave_sc, hwave_tsweep, hwave_dos, python -m hwave.initial [error]

- ``[``\ *table*\ ``]`` *key* ``must be`` *what is expected*\ ``, got`` *value*\ ``.``

  ``[``\ *table*\ ``]`` *key* ``must be`` *what is expected*\ ``, got`` *value*\ ``. Remove the quotes.``

  **Cause :** The value has the wrong type (a number or a boolean in quotation marks, or a fraction where an integer is needed), is not one of the words the key accepts, or is outside its range. ``hwave`` (for the chosen mode) and ``hwave_sc`` compare every value with the key list before they read a file, also those that the run would not use, and report all the problems at once. FLEX checks ``[eliashberg]`` as well when ``longitudinal_bond_pairing`` is not ``"none"``. ``hwave_tsweep`` checks ``[continuation]``, and the values of FLEX and, when it runs it, of ``hwave_sc`` for every temperature before the first calculation. Nothing is written in this case. An integer may be written as ``8.0``.

  The messages of a solver class on the same values, which are listed in the following sections, appear when the class is used directly from Python or by another program.

  **What to do :** Correct the value. Write numbers and booleans without quotation marks.

  **Program :** hwave, hwave_sc, hwave_tsweep [error]

- ``[``\ *table*\ ``]`` *key* ``must be given for`` *mode or program*\ ``.``

  ``[file.input.interaction] Transfer must be given for`` *mode* ``(or the one-body terms as [file.input] trans_mod).``

  **Cause :** A key without which the calculation cannot run is missing.

  **What to do :** Add the key. See the section on the parameter file of the mode.

  **Program :** hwave, hwave_sc, hwave_tsweep [error]

- ``[``\ *table*\ ``] '``\ *key*\ ``' has no effect in`` *mode*\ ``.``

  **Cause :** The key is valid, but only other solvers read it. The warning is printed at the start.

  **What to do :** Nothing, if the file is shared between solvers. Otherwise remove the key, or choose the solver it belongs to.

  **Program :** hwave [warning]

- ``[mode.param] key(s) not read by this`` *mode* ``run:`` *keys*\ ``. They only apply to other settings of the solver.``

  **Cause :** The listed keys belong to this solver, but the run did not use them, for example keys of another ``calc_scheme``. The warning is printed after the results are written.

  **What to do :** Check the description of each key in the parameter list of the solver. Nothing needs to be changed if the key is not meant for this run.

  **Program :** hwave [warning]

- ``Unknown keyword`` *key*

  **Cause :** The Python class ``hwave.qlmsio.read_input_k.QLMSkInput`` was called directly with an interaction key that it does not know (followed by ``Invalid input.``). The command-line programs refuse such a key earlier, with one of the messages above.

  **What to do :** Correct the key. See the section on the parameter file of the mode for the keys it reads.

  **Program :** QLMSkInput, called from Python [error]

- ``[file.output]`` *key* ``must be a file name (a string), got`` *value*\ ``.``

  ``[file.output] values must be file names (strings); got`` *key = value*

  **Cause :** An output file name of ``[file.output]`` is not a string (for example ``energy = 3`` or ``green = true``). Every name is examined, also that of a file the run would not write.

  **What to do :** Write the name in quotation marks. To suppress an output, omit its key.

  **Program :** UHFr, UHFk, RPA, FLEX, hwave_sc, hwave_tsweep [error]

- ``[``\ *table*\ ``]`` *key* ``(``\ *name*\ ``) is the same file as [``\ *table*\ ``]`` *key* ``(``\ *name*\ ``), so one would overwrite the other; choose different names.``

  ``the outputs`` *A* ``(``\ *path*\ ``) and`` *B* ``(``\ *path*\ ``) resolve to the same file, so one would overwrite the other;`` *remedy*

  **Cause :** Two outputs of the run would be written to the same file, for example ``eigen`` and ``green`` of UHFk given the same name (both receive the extension ``.npz``).

  **What to do :** Give the two outputs different names.

  **Program :** UHFr, UHFk, RPA, FLEX, hwave_sc, hwave_tsweep [error]

- ``[file.output] scf_status must be a file name (a string), or "" to disable the file; got`` *value*

  ``[file.output] scf_status =`` *name* ``is the same file as the output of`` *label* ``(``\ *path*\ ``); choose another name, or "" to disable the status file``

  **Cause :** The name of the convergence record is not a string, or it is the name of another output of the same run.

  **What to do :** Choose another name, omit the key to use ``scf_status.dat``, or set ``scf_status = ""`` to write no record.

  **Program :** UHFr, UHFk, RPA, FLEX [error]

- ``[mode] flag_fock must be a boolean (true or false), got`` *value*\ ``.``

  ``Parameter '``\ *name*\ ``' should be boolean, not string. Use '``\ *name* ``= true' instead of '``\ *name* ``= "``\ *value*\ ``"'``

  ``Parameter '``\ *name*\ ``' has invalid value '``\ *value*\ ``'. Expected boolean (true/false).``

  **Cause :** ``flag_fock`` is not a boolean, for example a string. UHFk accepts ``"true"`` and ``"false"`` (also ``yes`` / ``no``, ``on`` / ``off``, ``1`` / ``0``) with the second message, a warning; any other string stops the run. UHFr accepts no string.

  **What to do :** Write the boolean without quotation marks: ``flag_fock = true``.

  **Program :** UHFr, UHFk [error or warning]

.. _troubleshooting_uhf_param:

Number of electrons, spin and temperature (UHFr, UHFk)
------------------------------------------------------

The checks marked *relaxable* become warnings when ``trustme_interaction_range = true`` is set in ``[mode.param]``; the run then prints ``TRUST-ME mode enabled. parameter checks are relaxed`` at the start. The other checks stop the run in every case.

- ``[mode.param] none of Ncond, Nelec and filling is specified.``

  ``[mode.param] both Ncond (or Nelec) and filling are specified; give one of them.``

  ``Neigher Ncond nor filling is specified.``

  ``Both Ncond and filling are specified.``

  **Cause :** The number of electrons must be given in exactly one way: ``Ncond`` (``Nelec`` is read as the same key) or ``filling``. ``Ncond = 0`` counts as not given. (The third message is printed with this spelling.)

  **What to do :** Give ``Ncond`` or ``filling``, not both. For an empty band use ``filling = 0``.

  **Program :** UHFr, UHFk [error]

- ``Both Ncond and Nelec are specified: Ncond used``

  **Cause :** ``Nelec`` is an alias of ``Ncond``; when both are present the value of ``Ncond`` is used.

  **What to do :** Remove one of them.

  **Program :** UHFr, UHFk [warning]

- ``[mode.param] filling must be >= 0.0 and <= 1.0, got`` *value*\ ``.``

  ``Parameter range check failed for filling``

  **Cause :** ``filling`` is outside the range from 0 to 1. ``filling`` is the number of electrons divided by the number of one-particle states (two per orbital and site), so half filling is ``0.5``.

  **What to do :** Give a value between 0 and 1.

  **Program :** UHFr, UHFk [error]

- ``value not integer``

  ``round_to_int: unknown mode`` *mode*

  **Cause :** With ``filling``, the number of electrons ``filling`` × (number of states) is not an integer. Under the default ``Ncond_round_mode = "strict"`` this stops the run; under ``"exact"`` it is a warning and the value is rounded. The second message means that ``Ncond_round_mode`` is not one of ``as-is``, ``strict``, ``exact``, ``round``, ``round-up``, ``round-down``, ``round-to-zero`` and ``round-off``. (For the same message in RPA and FLEX see :ref:`troubleshooting_rpa`.)

  **What to do :** Choose a ``filling`` that gives an integer on the given lattice, give ``Ncond`` instead, or choose a rounding ``Ncond_round_mode``.

  **Program :** UHFr, UHFk [error or warning]

- ``Ncond must satisfy 0 <= Ncond <= Nstate (``\ *Nstate*\ ``): Ncond=``\ *Ncond*

  **Cause :** The number of electrons is negative or larger than the number of one-particle states *Nstate* (2 × sites × orbitals; in UHFk the sites are those of ``CellShape``). *Relaxable*, except that ``hwave`` always stops for a negative number, with ``[mode.param] Ncond must be >= 0, got`` *value*\ ``.``

  **What to do :** Correct ``Ncond``, or the lattice size if that is what is wrong.

  **Program :** UHFr, UHFk [error]

- ``Ncond must be an integer at T = 0: Ncond=``\ *Ncond*\ ``. Set T > 0, or, with filling, a rounding Ncond_round_mode such as "round"``

  **Cause :** At ``T = 0`` a whole number of states is filled, and the number of electrons is fractional (given as ``Ncond``, or as ``filling`` with ``Ncond_round_mode = "as-is"``).

  **What to do :** Use an integer number of electrons, or set ``T`` greater than zero (``2Sz`` must then be free).

  **Program :** UHFr, UHFk [error]

- ``Ncond must be an integer when 2Sz is fixed: Ncond=``\ *Ncond*\ ``, 2Sz=``\ *2Sz*

  **Cause :** With a fixed ``2Sz`` the electrons are divided between the two spins, which needs an integer total.

  **What to do :** Use an integer number of electrons, or omit ``2Sz`` (or set ``2Sz = "free"``).

  **Program :** UHFr, UHFk [error]

- ``[mode.param] 2Sz must be an integer or 'free', got`` *value*\ ``.``

  ``mode.param.2Sz must be an integer or "free": 2Sz=``\ *value*

  **Cause :** ``2Sz`` is fractional, not a number, or not finite. Note that the key is twice the total :math:`S_z`: one unpaired electron is ``2Sz = 1``.

  **What to do :** Give an integer, or ``"free"``.

  **Program :** UHFr, UHFk [error]

- ``[mode.param] 2Sz must be even(odd) when Ncond is even(odd): Ncond=``\ *Ncond*\ ``, 2Sz=``\ *2Sz*\ ``.``

  ``mode.param.2Sz must be even(odd) when Ncond is even(odd).``

  ``mode.param.2Sz must be even(odd) when Ncond is even(odd): 2Sz=``\ *2Sz*\ ``, Ncond=``\ *Ncond* ``(from filling)``

  **Cause :** ``2Sz`` and the number of electrons differ in parity, so no division into up and down electrons exists. The second message is followed by ``Parameter check failed for param_mod.`` *Relaxable.*

  **What to do :** Change ``2Sz`` or the number of electrons by one.

  **Program :** UHFr, UHFk [error]

- ``2Sz must satisfy |2Sz| <= min(Ncond, Nstate - Ncond) (``\ *max*\ ``): 2Sz=``\ *2Sz*\ ``, Ncond=``\ *Ncond*\ ``, Nstate=``\ *Nstate*

  **Cause :** With the given ``Ncond`` and ``2Sz`` the electrons of one spin would be fewer than zero or more than the states of that spin. *Relaxable.*

  **What to do :** Reduce the magnitude of ``2Sz``.

  **Program :** UHFr, UHFk [error]

- ``[mode.param]`` *key* ``must be >=`` *limit*\ ``, got`` *value*\ ``.``

  ``[mode.param] Mix must be >= 0.0 and <= 1.0, got`` *value*\ ``.``

  ``mode.param.``\ *key* ``must be greater than`` *value*\ ``.``

  ``mode.param.``\ *key* ``must be smaller than`` *value*\ ``.``

  ``Parameter range check failed for param_mod.``

  **Cause :** A parameter is outside its range. ``hwave`` stops with the first or the second message. From a solver class, or with the check relaxed, the lines ``must be greater than`` and ``must be smaller than`` are warnings that name the key; without the relaxation the last line then stops the run. The ranges are ``T`` ≥ 0, ``IterationMax`` ≥ 0, ``EPS`` ≥ 0 and 0 ≤ ``Mix`` ≤ 1; UHFr also needs ``Nsite`` ≥ 1 (its last line is ``parameter range check failed.``). *Relaxable*, except ``Nsite``.

  **What to do :** Correct the value of the key named in the message.

  **Program :** UHFr, UHFk [error]

- ``EPS =`` *value* ``gives no usable convergence threshold 10^(-EPS) (it must be finite and greater than 0)``

  **Cause :** ``EPS`` is the exponent of the threshold: the iteration stops when the residual is below :math:`10^{-\mathrm{EPS}}`. The given value is not a number, not finite, or so large that :math:`10^{-\mathrm{EPS}}` is zero in double precision.

  **What to do :** Give the exponent, for example ``EPS = 8`` for :math:`10^{-8}`.

  **Program :** UHFr, UHFk [error]

- ``2Sz-fixed mode is incompatible with spin-flip one-body terms: Sz is not conserved, so a fixed 2Sz is ill-defined. Use the Sz-free mode (omit 2Sz) for such systems.``

  ``2Sz-fixed mode is not supported with enable_spin_orbital; omit 2Sz (Sz-free mode).``

  ``2Sz-fixed mode found a spin-mixed block coexisting with pure-spin blocks; the per-group electron counts would double-count (sum != Ncond). Use the Sz-free mode (global chemical potential) for such systems.``

  **Cause :** ``2Sz`` is fixed, but the Hamiltonian does not conserve :math:`S_z`: the one-body part has terms between the two spins, or ``enable_spin_orbital = true`` is set.

  **What to do :** Omit ``2Sz``.

  **Program :** UHFk [error]

- ``2Sz-fixed mode: the interaction term(s)`` *terms* ``do not conserve S_z and are ignored under a fixed 2Sz (the spin-block structure removes every spin-off-diagonal element they contribute). Omit 2Sz (or set 2Sz = "free") to include them.``

  **Cause :** With a fixed ``2Sz`` the listed interactions (``PairLift``) contribute only elements between the two spins of the mean-field Hamiltonian, and those are removed. The run continues as if the terms were absent.

  **What to do :** Omit ``2Sz`` (or set ``2Sz = "free"``) if the terms are to act.

  **Program :** UHFk [warning]

- ``2Sz-fixed mode: cross-spin one-body entries up to`` *value* ``(``\ *ratio* ``relative to the transfer scale) are below the noise threshold (1e-8) and are ignored. If they are physical (e.g. weak spin-orbit coupling), use the Sz-free mode.``

  **Cause :** The one-body part has very small terms between the two spins. Under a fixed ``2Sz`` they are dropped.

  **What to do :** If the terms are intended, omit ``2Sz``.

  **Program :** UHFk [warning]

- ``gpu=true is not supported by the UHF solvers and is ignored; GPU execution is available for RPA, FLEX, and the dynamic Eliashberg solver.``

  **Cause :** ``gpu = true`` has no effect in UHFr and UHFk; the run uses the CPU.

  **Program :** UHFr, UHFk [warning]

.. _troubleshooting_lattice:

Lattice (UHFk, RPA, FLEX)
-------------------------

- ``[mode.param] CellShape must be given for`` *mode*\ ``.``

  ``CellShape is missing. abort``

  ``Lattice initialization failed: 'CellShape' not found.``

  **Cause :** ``[mode.param]`` has no ``CellShape``.

  **What to do :** Give the numbers of unit cells along the three lattice vectors, for example ``CellShape = [4, 4, 1]``.

  **Program :** UHFk; RPA, FLEX [error]

- ``[mode.param] SubShape is not compatible with CellShape:`` *SubShape* ``does not divide`` *CellShape*\ ``.``

  ``SubShape is not compatible with CellShape. abort``

  ``SubShape is not compatible with CellShape.``

  **Cause :** A component of ``SubShape`` does not divide the corresponding component of ``CellShape``.

  **What to do :** Choose a ``SubShape`` whose components divide those of ``CellShape`` (``[2, 2, 1]`` for ``[4, 4, 1]``).

  **Program :** UHFk; RPA, FLEX [error]

- ``[mode.param] CellShape must be >= 1, got`` *value*\ ``.`` (the first three messages also name ``SubShape``)

  ``[mode.param] CellShape must have three entries in UHFk, got`` *value*\ ``.``

  ``[mode.param] CellShape must have one, two or three entries, got`` *value*\ ``.``

  ``[mode.param] SubShape =`` *SubShape* ``and CellShape =`` *CellShape* ``must have the same number of entries.``

  ``dimension of CellShape must be one, two, or three.``

  ``invalid CellShape.``

  ``dimension of SubShape does not match with that of CellShape.``

  ``invalid SubShape.``

  **Cause :** ``CellShape`` or ``SubShape`` is not a list of one to three positive integers, or the two lists differ in length.

  **What to do :** Write both as lists of positive integers of the same length; UHFk needs three entries in each.

  **Program :** UHFk, RPA, FLEX [error]

.. _troubleshooting_files:

Interaction and geometry files
------------------------------

UHFr (the .def files)
^^^^^^^^^^^^^^^^^^^^^

- ``read_input: file not found:`` *file*

  **Cause :** A file named in ``[file.input]`` or ``[file.input.interaction]`` cannot be opened. The path is ``path_to_input`` of ``[file.input]`` followed by the name.

  **What to do :** Check the name and ``path_to_input``.

  **Program :** UHFr [error]

- ``incorrect number of lines in`` *file*\ ``: expected=``\ *N*\ ``, found=``\ *M*

  ``incorrect number of lines in`` *file*\ ``: expected=``\ *N*\ ``, found=``\ *M*\ ``; the entries found are used``

  **Cause :** Line 2 of the file declares *N* entries but the file has *M* (lines with the same indices count once). For an interaction file this stops the run. For ``Initial`` and ``OneBodyG`` it is the second message, a warning: the entries that are present are used.

  **What to do :** Correct the number on line 2, or the entries.

  **Program :** UHFr [error or warning]

- ``duplicate items found in`` *file*

  **Cause :** Two lines of an interaction file have the same indices.

  **What to do :** Keep one line for each set of indices; add the values by hand if the sum was intended.

  **Program :** UHFr [error]

- ``malformed line in`` *file*\ ``:`` *line*

  **Cause :** A data line (from line 6 on) has a different number of columns from the first data line, or too few columns.

  **What to do :** Correct the line. Blank lines and lines starting with ``#`` are allowed.

  **Program :** UHFr [error]

- ``Transfer in`` *file* ``declares a non-finite coefficient at entry indices (i, s1, j, s2) =`` *indices*\ ``:`` *value*

  **Cause :** A coefficient of the ``Trans`` file is ``nan`` or ``inf``.

  **What to do :** Correct the value.

  **Program :** UHFr [error]

- ``Range check failed for`` *type*

  ``Range check failed for Transfer``

  **Cause :** A site index of the file is outside 0 ... ``Nsite`` − 1, or a spin index is neither 0 nor 1. Site indices start at 0.

  **What to do :** Correct the indices, or ``Nsite``.

  **Program :** UHFr [error]

- ``Hermite check failed for`` *type*

  **Cause :** The ``Trans`` or ``InterAll`` table is not Hermitian within ``hermite_tolerance`` (default :math:`10^{-8}`). By default this is a warning and the run continues with the table as given; with ``strict_hermite = true`` the run stops.

  **What to do :** Write both directions of every term with complex-conjugate values. A result obtained after this warning should not be used.

  **Program :** UHFr [error or warning]

UHFk, RPA and FLEX (geometry and Wannier90-format files)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``read_geom: file`` *file* ``not found``

  **Cause :** The ``Geometry`` file or an interaction file cannot be opened (the message starts with ``read_geom`` for both). The path is ``path_to_input`` of ``[file.input.interaction]`` followed by the name.

  **What to do :** Check the name and ``path_to_input``.

  **Program :** UHFk, RPA, FLEX [error]

- ``read_geom:`` *file*\ ``, line`` *n*\ ``: expected`` *what*\ ``, found`` *text*

  *file*\ ``: line 2 must be the number of orbitals (a positive integer), got`` *text*

  **Cause :** The ``Geometry`` file (first message) or the header of an interaction file (second message) does not have the expected content on the given line.

  **What to do :** Compare the file with its format: a ``Geometry`` file has three lattice vectors, the number of orbitals, and one position for each orbital.

  **Program :** UHFk, RPA, FLEX [error]

- *file*\ ``: line`` *n* ``has`` *m* ``columns, expected 7 (Rx Ry Rz a b Re Im)``

  *file*\ ``: line`` *n* ``has`` *m* ``columns, expected 7 (Rx Ry Rz a b Re Im); line 1 carries no '``\ *marker*\ ``' marker. Remove any extra tokens from a 7-column row, or, for a spin-resolved Transfer file, declare the format on line 1; an unmarked 9-column file is not guessed at.``

  **Cause :** A data line of an interaction file does not have the seven columns of the format. A ``Transfer`` file with spin indices (nine columns) must declare its format on line 1.

  **What to do :** Correct the line, or add the marker named in the message to line 1 of a nine-column ``Transfer`` file.

  **Program :** UHFk, RPA, FLEX [error]

- *file*\ ``: this file declares the spin-resolved (9-column) Transfer format`` *format*\ ``, which is accepted only for the Transfer file (file.input.interaction.Transfer) of the hwave k-space input; it cannot be read here.``

  *file*\ ``: line`` *n*\ ``: orbital index`` *i* ``is outside 1..``\ *norb* ``(the norb of line 2; spin-resolved rows use physical orbital indices)``

  *file*\ ``: line`` *n*\ ``: spin index`` *s* ``is invalid, expected 0 (up) or 1 (down)``

  *file*\ ``: the spin-resolved Transfer format requires every degeneracy to be 1 (found`` *values*\ ``)``

  **Cause :** These concern the nine-column ``Transfer`` format (columns ``Rx Ry Rz a b s t Re Im``). It is read only for ``Transfer``; its orbital indices run over the orbitals without spin (1 ... norb of line 2), its spin indices are 0 and 1, and all degeneracy factors must be 1.

  **What to do :** Correct the file as the message says. Write the other interaction files in seven columns.

  **Program :** UHFk, RPA, FLEX [error]

- ``read_w90: degeneracy count mismatch in`` *file*\ ``: expected=``\ *N*\ ``, found=``\ *M*

  ``read_w90: more distinct R-points than declared (nr=``\ *N*\ ``) in`` *file*

  ``read_w90: non-unit degeneracies require a dense file listing all`` *N* ``R-points (found`` *M*\ ``) in`` *file*

  **Cause :** The header of the file (line 3: the number of lattice vectors; then the degeneracy factors) does not agree with its body. A file whose degeneracy factors are not all 1, as written by Wannier90, must list every lattice vector.

  **What to do :** Correct the header. In a file written by hand, give one degeneracy factor ``1`` for each lattice vector counted on line 3.

  **Program :** UHFk, RPA, FLEX [error]

- ``read_w90: duplicate (``\ *indices*\ ``) entries found in`` *file*

  **Cause :** Two lines of the file have the same lattice vector and orbital indices.

  **What to do :** Keep one line for each entry.

  **Program :** UHFk, RPA, FLEX [error]

- *type* ``in`` *file* ``declares a non-finite coefficient at R=``\ *R* ``orbitals (``\ *a*\ ``,`` *b*\ ``):`` *value*

  **Cause :** A coefficient of the file is ``nan`` or ``inf``.

  **What to do :** Correct the value.

  **Program :** UHFk, RPA, FLEX, hwave_sc [error]

- ``range check for`` *type* ``failed.``

  ``_check_cellsize failed. interaction range exceeds cell shape.``

  **Cause :** The lattice vectors of the named file span more cells than ``CellShape`` has along some direction, so a term and its periodic image would fall on the same pair of sites. *Relaxable*: with ``trustme_interaction_range = true`` the vectors are folded into the cell and entries that fold onto the same vector are summed.

  **What to do :** Enlarge ``CellShape``, or set ``trustme_interaction_range = true`` if the folded Hamiltonian is intended.

  **Program :** UHFk [error]

- ``orbital index check failed for`` *type*\ ``.``

  ``_check_orbital_index failed. invalid orbital index found in interaction definitions.``

  **Cause :** An orbital index of the named file is larger than the number of orbitals of the ``Geometry`` file. Orbital indices start at 1.

  **What to do :** Correct the indices, or the number of orbitals in the ``Geometry`` file.

  **Program :** UHFk [error]

- ``Hermiticity check failed: |T_ba(-r)^* - T_ab(r)| =`` *value*

  **Cause :** The ``Transfer`` table is not Hermitian within ``hermite_tolerance`` (default :math:`10^{-8}`): an entry :math:`T_{ab}(R)` has no partner :math:`T_{ba}(-R)` with the complex-conjugate value. By default this is a warning and the run continues; with ``strict_hermite = true`` the entries are listed and the run stops.

  **What to do :** Write both directions of every hopping. Run once with ``strict_hermite = true`` to see which entries are concerned. A result obtained after this warning should not be used.

  **Program :** UHFk [error or warning]

- *type* ``in`` *file* ``declares`` *entry* ``=`` *value* ``with NO partner entry at R=``\ *R* ``orbitals (``\ *b*\ ``,`` *a*\ ``): declare both directions (X_ab(R) = conj(X_ba(-R)))``

  *type* ``in`` *file* ``is not Hermitian-closed:`` *entry* ``=`` *value* ``but the partner entry R=``\ *R* ``orbitals (``\ *b*\ ``,`` *a*\ ``) =`` *value2* ``(expected conj =`` *value3*\ ``).``

  **Cause :** A two-body interaction file lists an entry :math:`X_{ab}(R)` without its partner :math:`X_{ba}(-R)`, or the two values are not complex conjugates. The two entries denote the same coupling.

  **What to do :** List both directions with matching values. For an on-site term between different orbitals this means both (a, b) and (b, a).

  **Program :** UHFk, RPA, FLEX, hwave_sc [error]

- ``CoulombIntra in`` *file* ``declares`` *entry* ``=`` *value*\ ``: the documented operator is on-site and same-orbital (R = 0, a == b); off-site or inter-orbital entries belong in CoulombInter``

  ``CoulombInter in`` *file*\ ``: the on-site row of orbital`` *a* ``with itself (R = (0, 0, 0), value V =`` *V*\ ``) is the Hubbard term U = V plus a one-body level shift V/2``

  **Cause :** ``CoulombIntra`` holds only the Hubbard term of one orbital (R = 0, a = b), and ``CoulombInter`` only interactions between different orbitals or sites. An entry is in the wrong file.

  **What to do :** Move the entry to the other file. The second message explains how an on-site same-orbital ``CoulombInter`` row would have to be rewritten (as ``CoulombIntra`` plus a shift of the on-site energy).

  **Program :** UHFk, RPA, FLEX, hwave_sc [error]

- *type* ``coefficient at R=``\ *R* ``orbitals (``\ *a*\ ``,`` *b*\ ``) (1-based) in`` *file* ``is complex:`` *value*\ ``.``

  **Cause :** A two-body coefficient other than ``PairHop`` has an imaginary part. Only ``Transfer`` and ``PairHop`` may be complex. An imaginary part at the level of rounding is accepted as zero.

  **What to do :** Use a real coefficient.

  **Program :** UHFk, RPA, FLEX [error]

- ``Extern in`` *file* ``is not Hermitian: H_ab(R) =`` *value* ``at R=``\ *R* ``orbitals (``\ *a*\ ``,`` *b*\ ``), but the partner H_ba(-R)``

  ``Extern in`` *file* ``has an entry whose magnitude overflows at R=``\ *R* ``orbitals (``\ *a*\ ``,`` *b*\ ``):`` *value*

  **Cause :** The external field file is not Hermitian, or has a value too large to be represented.

  **What to do :** Declare both directions of every entry, :math:`H_{ab}(R) = H_{ba}(-R)^*`.

  **Program :** RPA, FLEX [error]

- *label* ``has`` *n* ``entries with orbital indices outside 1..``\ *norb* ``(1-based file indices; the spin-dependent rows of a spin-orbital-format file) but [mode] enable_spin_orbital is false. These terms are ignored.``

  *label* ``has`` *n* ``entries with orbital indices outside 1..``\ *norb* ``(1-based file indices). These terms are ignored.``

  **Cause :** A one-body file has rows whose orbital indices exceed the number of orbitals. In a file written for ``enable_spin_orbital = true`` these are the rows of the second spin; without that setting they are dropped and the run continues with the remaining rows.

  **What to do :** Set ``enable_spin_orbital = true`` in ``[mode]`` if the file is in the spin-orbital format; otherwise remove the rows.

  **Program :** UHFk, RPA, FLEX [warning]

- ``interaction table has orbital index`` *index* ``>= norb (``\ *norb*\ ``) at irvec=``\ *R*\ ``: two-body interaction tables use physical orbital indices in every mode, so this entry is invalid input (it is not a spin-dependent term that could be ignored).``

  **Cause :** A two-body interaction file has an orbital index larger than the number of orbitals. Two-body files use the orbital indices without spin also when ``enable_spin_orbital = true``.

  **What to do :** Correct the indices.

  **Program :** UHFk, RPA, FLEX [error]

.. _troubleshooting_initial:

Initial state and restart files (UHFr, UHFk)
--------------------------------------------

- ``range check failed for Initial``

  ``hermite check failed for Initial``

  **Cause :** The ``Initial`` file has a site index outside 0 ... ``Nsite`` − 1 or a spin index other than 0 and 1, or the Green function it gives is not Hermitian.

  **What to do :** Correct the file. For every element :math:`G_{i\sigma, j\tau}` the element :math:`G_{j\tau, i\sigma}` must be present with the complex-conjugate value.

  **Program :** UHFr [error]

- ``read_input_k: file`` *file* ``not found``

  ``read_input_k: file not found:`` *file*

  **Cause :** A file named in ``[file.input]`` (``initial``, ``initial_uhf``, ``geometry_uhf``, ``onebodyg_uhf``, ...) cannot be opened. Note that UHFk writes ``green`` with the extension ``.npz`` added: a file written as ``green = "green"`` is read as ``initial = "green.npz"``.

  **What to do :** Check the name, the extension and ``path_to_input`` of ``[file.input]``.

  **Program :** UHFk, RPA, FLEX [error]

- ``initial and initial_uhf can not be specified simultaneously.``

  **Cause :** ``[file.input]`` gives the initial Green function twice.

  **What to do :** Keep ``initial`` (a ``green`` output of UHFk) or ``initial_uhf`` (a text file in the UHFr format).

  **Program :** UHFk [error]

- ``unknown initial_mode`` *value*\ ``: it must be one of "zero", "one", "unity", "random", "conventional_random"``

  **Cause :** ``initial_mode`` of ``[file.input]`` is none of the listed values. It is read only when neither ``initial`` nor ``initial_uhf`` is given.

  **What to do :** Use one of the listed values. To start from an ordered state, write the state to a file (see :ref:`initial_states`) and give it as ``initial``.

  **Program :** UHFk [error]

- ``initial green function:`` *file*\ ``: expected an NPZ archive containing`` *names*

  ``initial green function:`` *file*\ ``:`` *name*\ ``: shape`` *shape* ``does not match`` *expected*

  ``initial green function:`` *file*\ ``:`` *name*\ ``: UHFk CellShape`` *shape* ``does not match`` *expected*

  ``initial green function:`` *file*\ ``:`` *name*\ ``: UHFk SubShape`` *shape* ``does not match`` *expected*

  ``initial green function:`` *file*\ ``:`` *name*\ ``: UHFk enable_spin_orbital`` *flag* ``does not match`` *expected*

  **Cause :** The ``initial`` file is not a Green function of this lattice: it has no ``green`` array (for example it is an ``eigen`` file), or it was written with another ``CellShape``, ``SubShape``, number of orbitals or ``enable_spin_orbital``.

  **What to do :** Give the ``green`` output of a run with the same lattice settings, or start without ``initial``. A state on another ``SubShape`` cannot be reused directly.

  **Program :** UHFk [error]

- ``initial_uhf requires SubShape = [1, 1, 1]; give a sublattice-ordered initial state through initial (green.npz) instead``

  ``initial green function in coord space requires geometry.dat``

  **Cause :** ``initial_uhf`` is read only without a sublattice, and needs ``geometry_uhf`` beside it.

  **What to do :** Add ``geometry_uhf``; with a sublattice, give the initial state as ``initial``.

  **Program :** UHFk [error]

- ``read_input_k:`` *file*\ ``: row`` *i s j t* ``appears twice with different values`` *v1* ``and`` *v2* ``(tolerance`` *tol*\ ``)``

  ``initial_uhf: rows (``\ *i s j t*\ ``) and (``\ *i' s j' t*\ ``) give the same element G[s=``\ *s*\ ``, a=``\ *a*\ ``; t=``\ *t*\ ``, b=``\ *b*\ ``](d=``\ *d*\ ``) with different values`` *v1* ``and`` *v2* ``(tolerance`` *tol*\ ``)``

  **Cause :** The ``initial_uhf`` file gives one element of the initial Green function twice with values that differ by more than :math:`10^{-10}`: the same row is repeated, or two rows describe the same pair of orbitals and the same displacement *d* once the displacement is taken modulo ``CellShape``.

  **What to do :** Check that ``geometry_uhf`` and ``CellShape`` match the file, and keep one value for the element.

  **Program :** UHFk [error]

.. _troubleshooting_convergence:

Convergence and results (UHFr, UHFk)
------------------------------------

The convergence of the self-consistent iteration is recorded in ``scf_status.dat`` in the output directory (:ref:`UHFr <subsec:scf_status.dat>`, :ref:`UHFk <subsec:scf_status_uhfk.dat>`). The run ends normally, with exit status 0 and all result files, whether or not the iteration converged. For FLEX see :ref:`troubleshooting_flex`.

- ``UHFr calculation is failed: rest=``\ *residual*\ ``, eps=``\ *eps*\ ``.``

  ``UHFk calculation failed: rest=``\ *residual*\ ``, eps=``\ *eps*\ ``.``

  **Cause :** The iteration reached ``IterationMax`` with the residual above :math:`10^{-\mathrm{EPS}}`. UHFr prints the first message as a warning; UHFk prints the second as an ``INFO`` line only. ``scf_status.dat`` has ``converged = false``. The files written are those of the last step and are not a solution.

  **What to do :** Raise ``IterationMax``, reduce ``Mix``, or start from another initial state (for UHFk, the ``green`` output of the unconverged run can be given as ``initial`` to continue). If the residual oscillates instead of decreasing, a smaller ``Mix`` is the first thing to try.

  **Program :** UHFr; UHFk [warning]

- ``no SCF step was performed (IterationMax =`` *n*\ ``);`` *consequence*

  **Cause :** ``IterationMax`` is 0, so no step was made. Only ``scf_status.dat`` is written (``converged = false``, ``iterations = 0``).

  **What to do :** Set ``IterationMax`` to at least 1.

  **Program :** UHFr, UHFk [warning]

- ``find mu: not converged. abort``

  **Cause :** At ``T`` > 0 the chemical potential that gives the requested number of electrons was not found.

  **What to do :** Check ``Ncond`` (or ``filling``) and ``T``. The search can fail when the Hamiltonian contains very large or non-finite values; check the interaction files as well.

  **Program :** UHFr, UHFk [error]

- ``OneBodyG is required to output green function.``

  **Cause :** ``[file.output]`` asks for ``green`` but ``[file.input]`` has no ``OneBodyG`` file, which lists the elements to write. The message has the level ``ERROR``, but the run continues and the other files are written; only the Green function is missing.

  **What to do :** Add ``OneBodyG`` to ``[file.input]``.

  **Program :** UHFr [error]

- ``_save_greenone: onebodyg_uhf and geometry_uhf are required``

  ``_save_greenone: one-body Green output (onebodyg) is not supported in spin-orbital mode``

  **Cause :** ``[file.output]`` asks for ``onebodyg`` (the Green function in the UHFr text format), but ``onebodyg_uhf`` and ``geometry_uhf`` are not both given in ``[file.input]``, or ``enable_spin_orbital = true`` is set. The message has the level ``ERROR``, but the run continues; only this file is not written.

  **What to do :** Give both input files (see :ref:`onebodyg <uhfk-output-onebodyg>`).

  **Program :** UHFk [error]

- ``FATAL: Ne=``\ *Ne*\ ``. Ne should be even for calculating fij``

  ``FATAL: 2Sz=``\ *2Sz*\ ``. 2Sz should be even for calculating fij``

  ``NOT IMPLEMENTED: Sz even and Sz != 0: this case will be implemented in near future``

  **Cause :** ``[file.output]`` asks for ``fij``, which is written only for an even number of electrons with ``2Sz = 0`` or with ``2Sz`` free. Despite the word ``FATAL`` these are warnings: the other files are written and only ``fij`` is missing.

  **What to do :** Remove ``fij`` from ``[file.output]``, or change the number of electrons and ``2Sz``.

  **Program :** UHFr [warning]

- ``export`` *type*\ ``: the vectors of the exported terms are wider than the`` *shape* ``enlarged cells. Set trustme_interaction_range = true to use`` *file* ``as input.``

  **Cause :** With ``export_hamiltonian``, an exported interaction file spans more cells than the sublattice lattice has, so reading it back is refused by the range check unless that check is relaxed.

  **What to do :** Set ``trustme_interaction_range = true`` in the run that reads the exported file.

  **Program :** UHFk [warning]

.. _troubleshooting_rpa:

RPA
----

FLEX reads the same parameters and files, so the messages of this section appear in FLEX runs as well.

Parameters
^^^^^^^^^^

- ``none of mu, Ncond, nor filling is specified``

  ``both mu and Ncond or filling are specified``

  ``both Ncond and filling are specified``

  ``[mode.param] both Ncond (or Nelec) and filling are specified; give one of them.``

  **Cause :** The filling must be given in exactly one way: ``mu``, ``Ncond`` (or ``Nelec``), or ``filling``.

  **What to do :** Keep one of the three keys.

  **Program :** RPA, FLEX [error]

- ``[mode.param] T must be given for`` *mode*\ ``.``

  ``[mode.param] T must be > 0, got`` *T*\ ``.``

  ``T must be greater than zero: T=``\ *T*

  **Cause :** ``T`` is zero, negative, or absent. RPA and FLEX work at a finite temperature.

  **What to do :** Set ``T`` greater than zero in ``[mode.param]``.

  **Program :** RPA, FLEX [error]

- ``value not integer``

  **Cause :** In RPA and FLEX this message appears only when the solver class is used directly from Python, with ``filling`` and with ``T`` zero or absent: the number of electrons is then rounded as at zero temperature, before ``T`` itself is examined.

  **What to do :** Set ``T`` greater than zero.

  **Program :** RPA, FLEX [error]

- ``Ncond must satisfy 0 < Ncond < Nstate (``\ *Nstate*\ ``): Ncond=``\ *Ncond*

  ``[mode.param] Ncond must be > 0, got`` *value*\ ``.``

  ``[mode.param] filling must be > 0.0 and < 1.0, got`` *value*\ ``.``

  **Cause :** The band is empty or completely filled (``filling = 0`` or ``1`` included). The chemical potential is searched for, which needs a partially filled band. *Nstate* is 2 × (number of cells) × (number of orbitals).

  **What to do :** Correct ``Ncond`` or ``filling``; or give ``mu`` directly.

  **Program :** RPA, FLEX [error]

- ``Nmat must be even: Nmat=``\ *Nmat*

  ``[mode.param] Nmat must be >= 2, got`` *Nmat*\ ``.``

  ``Nmat must be greater than zero: Nmat=``\ *Nmat*

  **Cause :** ``Nmat``, the number of Matsubara frequencies, must be a positive even integer.

  **What to do :** Correct ``Nmat``.

  **Program :** RPA, FLEX, hwave_sc, hwave_tsweep [error]

- ``[mode.param] SubShape is not set and defaults to CellShape =`` *shape*\ ``: the whole lattice is one supercell with`` *n* ``times the orbitals of the unit cell and 1 k point, and susceptibilities are written at q = 0 of that supercell only.``

  **Cause :** Without ``SubShape`` the whole ``CellShape`` is taken as one cell. The susceptibility is then obtained at one wave vector only, and the calculation is much heavier than on the unit cell.

  **What to do :** Set ``SubShape = [1, 1, 1]`` (with as many entries as ``CellShape``) unless a supercell is intended.

  **Program :** RPA, FLEX [warning]

- ``calc_scheme must be specified for chi0q-only mode.``

  ``calc_type='ring+ladder' requires calc_scheme='general' or 'auto'.``

  ``[mode] calc_type must be one of 'ring', 'ring+ladder', got`` *value*\ ``.``

  ``calc_type must be 'ring' or 'ring+ladder', got '``\ *value*\ ``'``

  **Cause :** The first message appears when no two-body interaction file is given, so that only the irreducible susceptibility is computed: the default ``calc_scheme = "auto"`` then has nothing to choose from. The others concern the value of ``calc_type``.

  **What to do :** For a run without interaction set ``calc_scheme = "reduced"`` or ``"general"`` in ``[mode]``.

  **Program :** RPA [error]

- ``calc_scheme='``\ *scheme*\ ``' solves with the density-diagonal part of the interaction, and the particle-hole vertex of`` *types* ``has no density-diagonal content: the interaction would have exactly zero effect (not an approximation). Use calc_scheme='general', which carries the full vertex.``

  **Cause :** ``calc_scheme = "reduced"`` was requested with ``Exchange`` or ``PairHop``, which it cannot represent.

  **What to do :** Use ``calc_scheme = "general"`` or ``"auto"`` (see :ref:`the description of calc_scheme <rpa_calc_scheme_auto>`).

  **Program :** RPA, FLEX [error]

- ``calc_scheme='auto' resolved to '``\ *scheme*\ ``' (``\ *reason*\ ``); H-wave 1.0.x resolved this input to '``\ *old*\ ``'.``

  **Cause :** ``calc_scheme = "auto"`` chose ``general`` for an input that version 1.0 computed with ``reduced``. The susceptibility is written with six axes instead of four, and memory and time grow accordingly (the message gives an estimate).

  **What to do :** Adapt the scripts that read ``chiq`` to the six-axis array, or request ``calc_scheme = "reduced"`` explicitly to keep the 1.0 behaviour, which is an approximation for such an input (see :ref:`migration_v2_rpa_auto`).

  **Program :** RPA, FLEX [warning]

- ``matsubara_frequency =`` *value* ``is outside the range 0 ..`` *max* ``(Nmat =`` *Nmat*\ ``)``

  ``matsubara_frequency =`` *value* ``is too long: a list is [index], [min, max] or [min, max, step].``

  ``matsubara_frequency =`` *value* ``is wrong: the step must not be zero.``

  ``matsubara_frequency =`` *value*\ ``: a list is [index], [min, max] or [min, max, step]``

  ``matsubara_frequency =`` *value* ``selects no frequency``

  ``invalid value for matsubara_frequency``

  **Cause :** ``matsubara_frequency`` selects the frequencies written to ``chi0q`` and ``chiq``. It is ``"all"``, ``"center"`` (the default of RPA; ``"zero"`` means the same), ``"none"``, one index, or a list of one to three integers; every index must lie in 0 ... ``Nmat`` − 1. FLEX does not apply the key, but a wrong value is refused there as well.

  **What to do :** Correct the value.

  **Program :** RPA, FLEX [error]

- ``[mode.param]`` *keys*\ ``: FLEX-only key(s), ignored in mode '``\ *mode*\ ``'.``

  **Cause :** The listed keys act only in FLEX.

  **What to do :** Remove them, or run with ``mode = "FLEX"``.

  **Program :** RPA [warning]

- ``[mode.param] coeff_tail must be a real number, got`` *value*

  ``[mode.param] spinful_vertex_exchange must be a boolean, got`` *value*

  *key* ``=`` *value* ``is not a recognized boolean; use true/false (or yes/no, on/off, 0/1).``

  **Cause :** A key of ``[mode.param]`` or ``[mode]`` has a value of the wrong type.

  **What to do :** Write numbers and booleans without quotation marks.

  **Program :** RPA, FLEX [error]

- ``HWAVE_RPA_THREADS must be an integer (0 or unset: automatic, 1: serial); got`` *value*

  **Cause :** The environment variable ``HWAVE_RPA_THREADS`` is set to something other than an integer.

  **What to do :** Unset it, or set it to an integer.

  **Program :** RPA, FLEX [error]

Interaction input
^^^^^^^^^^^^^^^^^

- ``Coulomb cannot be specified together with CoulombIntra or CoulombInter``

  **Cause :** ``[file.input.interaction]`` gives ``Coulomb`` together with ``CoulombIntra`` or ``CoulombInter``; ``Coulomb`` already holds both.

  **What to do :** Use ``Coulomb`` alone, or the two separate files.

  **Program :** RPA, FLEX [error]

- ``Transfer not found``

  **Cause :** ``[file.input.interaction]`` has no ``Transfer``. ``hwave`` continues only when the one-body part is supplied by ``trans_mod`` or, in RPA, the susceptibility by ``chi0q_init``; otherwise it has stopped earlier with ``Transfer must be given``. When the solver class is used directly from Python without them, a Python error (``AttributeError``) follows.

  **What to do :** Add ``Transfer``, unless the run is meant to use ``trans_mod`` or ``chi0q_init``.

  **Program :** RPA, FLEX [warning]

- ``PairHop declares`` *n* ``off-site term(s) (irvec != (0,0,0), or between orbitals of different sites per orbital_site) that this solver discards: only the on-site part of PairHop is represented``

  **Cause :** The off-site entries of ``PairHop`` are not used; the run continues with the on-site ones.

  **What to do :** Remove the off-site entries if they were not intended. There is no setting that includes them.

  **Program :** RPA, FLEX [warning]

- *key* ``has`` *n* ``entries but the model has`` *m* ``orbitals (one label per orbital of the original cell``\ *note*\ ``)``

  *key* ``must hold non-negative integers, got`` *value*

  **Cause :** ``orbital_site`` in ``[mode.param]`` must be a list with one non-negative integer (a site label) for each orbital of the ``Geometry`` file.

  **What to do :** Correct the list.

  **Program :** RPA, FLEX [error]

- *solver*\ ``: the R = 0 inter-orbital rows of`` *types* ``are treated as interactions between orbitals of the same site (Kanamori form, with their exchange crossing). If some of these orbitals sit on different sites of the cell, declare [mode.param] orbital_site (one site label per orbital) so that those rows are treated like off-site rows; declare all orbitals on one site to silence this message.``

  **Cause :** The unit cell has several orbitals and an interaction between two of them at R = 0, and ``orbital_site`` is not given. The program assumes that all orbitals sit on one site. For a cell with several atoms this assumption changes the result.

  **What to do :** Give ``orbital_site``: the same label for orbitals of one atom, different labels for different atoms.

  **Program :** RPA, FLEX [warning]

- ``calc_type='ring+ladder' cannot represent an R = 0 interaction between orbitals of different sites ([mode.param] orbital_site):`` *type* ``declares`` *n* ``such row(s), e.g.`` *row*\ ``.``

  ``calc_type='ring+ladder' does not support off-site cross-spin/spin-flip two-body interactions``

  **Cause :** ``calc_type = "ring+ladder"`` treats the transverse (spin-flip) channel with on-site interactions only.

  **What to do :** Use ``calc_type = "ring"``, or ``transverse_bond_channels = true`` where it applies (see :ref:`Ch:Config_rpa`).

  **Program :** RPA [error]

- ``spin-orbital mode requires an even Geometry norb (the spin-orbital count = 2 * physical orbitals); got`` *n* ``in`` *file*

  *detail*\ ``; in spin-orbital mode the norb of the geometry file (the spin-orbital count, 2 x physical) must cover every 1-based Transfer index``

  **Cause :** With ``enable_spin_orbital = true`` the ``Geometry`` file lists the spin-orbitals, twice the number of orbitals, and ``Transfer`` uses these indices. Note that a ``Geometry`` file of version 1.0 with an even number of orbitals is not detected here: it is read as half as many orbitals (see :ref:`migration_v2_so`).

  **What to do :** Write the ``Geometry`` file with one line for each spin-orbital.

  **Program :** RPA, FLEX [error]

- *file*\ ``: the spin-resolved Transfer format (``\ *format*\ ``) carries its own spin columns and physical orbital indices, which contradicts [mode] enable_spin_orbital = true (interleaved spin-orbital indices, Geometry norb = 2 * physical). Use one or the other.``

  *file*\ ``: line 2 of this spin-resolved Transfer file (``\ *format*\ ``) gives norb =`` *n*\ ``, but the Geometry norb is`` *m* ``(``\ *note*\ ``).``

  *file*\ ``: the spin-resolved Transfer declares`` *entry* ``=`` *value* ``with NO partner entry at`` *partner*\ ``: declare both directions (T_as,bt(R) = conj T_bt,as(-R))``

  **Cause :** A nine-column ``Transfer`` file is not consistent with the rest of the input: it is combined with ``enable_spin_orbital = true``, its number of orbitals (line 2) differs from that of the ``Geometry`` file, or an entry has no Hermitian partner.

  **What to do :** Use either the nine-column file or ``enable_spin_orbital = true``, not both; in the nine-column file, line 2 is the number of orbitals without spin.

  **Program :** RPA, FLEX, UHFk [error]

- ``Extern file '``\ *file*\ ``': orbital index`` *i* ``is outside 1..``\ *n*\ ``.`` *note*

  ``Extern file '``\ *file*\ ``': its header declares`` *d* ``orbitals, but norb_phys =`` *n*\ ``.`` *note*

  ``[mode.param] coeff_extern must be a finite real number, got`` *value*

  ``coeff_extern is non-finite:`` *value*

  **Cause :** The ``Extern`` file uses the orbital indices without spin (1 ... number of orbitals) in every mode, also with ``enable_spin_orbital = true``; or ``coeff_extern`` is not a finite number. The file is examined even when ``coeff_extern`` is 0.

  **What to do :** Correct the file or the coefficient.

  **Program :** RPA, FLEX [error]

Files reused from another run
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``chi0q_init``, ``trans_mod`` and ``green_init`` of ``[file.input]`` read files written by an earlier run. Each file records how it was written, and a run refuses a file that does not fit its own settings. The general remedy is to write the file again with the current version and the same lattice, or to remove the key and let the run compute the quantity.

- ``read_chi0q failed:`` *detail*

  ``read_``\ *name* ``failed:`` *detail*

  **Cause :** The file cannot be opened or is not an archive with the expected array. The name is joined with ``path_to_input`` of ``[file.input]``; the files written by H-wave end in ``.npz``.

  **What to do :** Check the name, including the extension.

  **Program :** RPA, FLEX [error]

- ``chi0q from`` *file*\ ``: lattice volume (shape`` *shape*\ ``)``

  ``chi0q from`` *file*\ ``: unexpected shape for general scheme:`` *shape*\ ``.``

  ``chi0q from`` *file*\ ``: unexpected shape for reduced scheme:`` *shape*

  ``file '``\ *file*\ ``': wavevector_index row`` *n* ``is`` *found*\ ``, expected`` *expected* ``modulo the FFT grid`` *grid*\ ``. Regenerate the file on the current grid.``

  **Cause :** The ``chi0q_init`` file was computed on another lattice (``CellShape``, ``SubShape``), with another number of orbitals, or with another ``calc_scheme`` (four axes for ``reduced``, six for ``general``).

  **What to do :** Use the settings of the run that wrote the file, or remove ``chi0q_init``. The number of Matsubara frequencies is not compared: make sure that ``Nmat`` and ``T`` are those of the file.

  **Program :** RPA [error]

- ``file '``\ *file*\ ``' carries no momentum_convention marker and its content is not elementwise even under q -> -q``

  ``chi0q provenance from`` *file* ``records coeff_tail =`` *value* ``but no tail_endpoint marker``

  ``chi0q file '``\ *file*\ ``' lacks an 'index_convention' marker.``

  ``read_green:`` *file* ``has an ambiguous/old fold convention (no green_convention = "green_slot_first").``

  **Cause :** The file was written by an older version of H-wave, before a convention was changed or corrected. Its content cannot be converted.

  **What to do :** Compute the file again with the current version (see :ref:`migration_v2`).

  **Program :** RPA, FLEX [error]

- ``chi0q_init file '``\ *file*\ ``' was produced with coeff_tail =`` *a* ``but the current config uses coeff_tail =`` *b*\ ``; the loaded chi0q keeps the file's tail treatment, which is NOT comparable with a recomputation under this config.``

  **Cause :** The file and the run differ in ``coeff_tail``. The file is used as it is.

  **What to do :** Set ``coeff_tail`` to the value of the file, or recompute.

  **Program :** RPA [warning]

- ``chi0q from`` *file* ``records spin_orbital = False: it was produced by a non-spin-orbital run and cannot be used by a run with [mode] enable_spin_orbital = true.``

  ``chi0q from`` *file* ``carries no spin_resolved marker: it was not produced by a run on a spin-resolved (9-column) Transfer``

  ``chi0q from`` *file* ``records spin_resolved = True: it was produced by a run on a spin-resolved (9-column) Transfer and cannot be used by this run``

  **Cause :** The ``chi0q_init`` file and the run differ in how spin enters the one-body part (``enable_spin_orbital``, nine-column ``Transfer``, or neither).

  **What to do :** Remove ``chi0q_init``.

  **Program :** RPA [error]

- ``chi0q_init file '``\ *file*\ ``' is a compact pair-space archive (chi_orbital_layout = 'pairs'), which RPA cannot read; write the full susceptibilities with [file.output] chi_full = true in the FLEX run that produced it``

  ``file '``\ *file*\ ``' holds sparse-IR node data (frequency_grid=sparse_ir_nodes); chi0q_init requires a uniform-grid file. Re-run FLEX with [mode.param] write_densified = true.``

  **Cause :** The file is an output of FLEX in a compact form that RPA does not read.

  **What to do :** Run FLEX again with the option named in the message.

  **Program :** RPA [error]

- ``spin-diag transverse (ladder) channel cannot be combined with an externally supplied chi0q: the channel needs the Green's functions that produced this exact bubble. Recompute chi0q internally.``

  ``chi0q was supplied for a spin-diagonal band, and the product of the up and down Green's functions cannot be recovered from it: the spin-flip pair components of chiq are not computed and stay zero.``

  **Cause :** A ``chi0q_init`` file does not hold what the transverse (spin-flip) part of the calculation needs. The first message stops the run (``calc_type = "ring+ladder"``); the second is a warning, and the spin-flip components of ``chiq`` are then zero.

  **What to do :** Remove ``chi0q_init``.

  **Program :** RPA [error or warning]

- *name* ``array shape`` *shape* ``does not match expected`` *expected*

  *file*\ ``: UHFk spin-orbital mode mismatch``

  **Cause :** The ``trans_mod`` or ``green_init`` file of a UHFk run was written with another ``CellShape``, ``SubShape``, number of orbitals, or ``enable_spin_orbital``.

  **What to do :** Use the lattice settings of the UHFk run.

  **Program :** RPA, FLEX [error]

During the calculation
^^^^^^^^^^^^^^^^^^^^^^

- ``RPA._find_mu: not converged. abort``

  **Cause :** The chemical potential that gives the requested filling was not found.

  **What to do :** Check ``Ncond`` or ``filling``, ``T`` and the one-body input. Giving ``mu`` directly avoids the search.

  **Program :** RPA, FLEX [error]

.. _troubleshooting_flex:

FLEX
----

The messages of :ref:`troubleshooting_rpa` apply to FLEX as well. Wrong values that ``hwave`` finds before the run starts are reported as ``ERROR`` lines. A later refusal in FLEX is a Python traceback or, for some checks that FLEX shares with RPA, an ``ERROR`` line. All end with exit status 1, and no output file is written. A run that does not converge is not a refusal: it ends with exit status 0 and writes every output file, and only the warning and ``scf_status.dat`` (:ref:`subsec:scf_status_flex.dat`) tell that the files are not a solution.

Convergence and the quality of the solution
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``FLEX did not converge after`` *n* ``iterations (diff=``\ *diff*\ ``, eps=``\ *eps*\ ``)``

  ``FLEX did not converge after`` *n* ``iterations (residuals sigma=``\ *a*\ ``, green=``\ *b*\ ``, component=``\ *c*\ ``, eps=``\ *eps*\ ``)``

  **Cause :** The iteration reached ``IterationMax`` with the change of the self-energy above the threshold. The output files hold the last iterate; ``scf_status.dat`` has ``converged = false``.

  **What to do :** Try, in this order: ``mixing_scheme = "anderson"``; a smaller ``Mix``; a start from the self-energy of a converged run at a higher temperature or weaker interaction (``sigma_init``, see :ref:`flex_sigma_init`); and only then a larger ``IterationMax``. See :ref:`flex_tips` and the FAQ (:ref:`Ch:FAQ`).

  **Program :** FLEX [warning]

- ``FLEX iteration`` *n* ``looks divergent: |dSigma|/|Sigma| =`` *value*

  **Cause :** A Stoner factor has reached 1 and the self-energy has changed by half of its size or more for three iterations in a row, or the change is not finite. The iteration goes on, but it is moving away from a solution. The message lists the likely causes.

  **What to do :** Use a smaller step in temperature or interaction when starting from ``sigma_init``, a smaller ``Mix``, or a start without ``sigma_init`` (see :ref:`flex_stoner_divergence`).

  **Program :** FLEX [warning]

- *where*\ ``: chemical-potential root not bracketed after expansion to [``\ *a*\ ``,`` *b*\ ``] (N-Ncond =`` *x*\ ``,`` *y*\ ``).``

  *where*\ ``: chemical-potential search refused.``

  ``The self-energy has diverged (the self-energy is not finite); this is not a problem of the filling or the temperature.``

  **Cause :** During the iteration, no chemical potential gives the requested filling. The sentence that follows says why: the target filling cannot be reached with these states, the self-energy is no longer finite, or (with the IR basis) ``ir_wmax`` does not cover the spectrum.

  **What to do :** If the self-energy has diverged, treat it as the divergence above. Otherwise check ``Ncond`` or ``filling``, and ``ir_wmax``.

  **Program :** FLEX [error]

- ``FLEX: the final self-energy is not causal: the largest eigenvalue of (Sigma - Sigma^dag)/2i at positive Matsubara frequencies is`` *value* ``(max|Sigma| =`` *scale*\ ``), and it must not be positive.``

  **Cause :** The result violates causality, however small the residual is: it is not a physical solution. All files are written.

  **What to do :** Do not use the files. Start from the self-energy of a causal run at a higher temperature (``sigma_init``) and lower the temperature in steps.

  **Program :** FLEX [warning]

- *solver*\ ``: the static RPA denominator is past its pole in`` *channel*\ ``.``

  **Cause :** With the final Green function, the static RPA susceptibility of the named channel has passed its divergence: the state is unstable towards order in that channel. The outputs carry ``rpa_past_pole = true``.

  **What to do :** Do not use the pairing eigenvalue of such a run in an analysis of :math:`T_c` or of a phase boundary. Reduce the interaction or raise the temperature (see :ref:`the final iterate past the pole <flex_onsite_rpa_pole>` and :ref:`bond_rpa_pole`).

  **Program :** FLEX, hwave_sc, hwave_tsweep [warning]

- ``FLEX iteration`` *n*\ ``: the self-energy settled while flex_stoner_cap was still scaling the interaction (multiplied by`` *factor*\ ``). This is not a solution of the model; the run stops and is reported as not converged.``

  **Cause :** ``flex_stoner_cap`` weakens the interaction whenever the largest Stoner factor is 1 or more, and the iteration became stationary while it was still doing so.

  **What to do :** Raise ``flex_stoner_cap`` towards 1. If the message returns even with a value close to 1, there may be no solution below the RPA pole at these parameters.

  **Program :** FLEX [warning]

- ``non-finite chemical potential at iteration`` *n*

  ``non-finite Green function at iteration`` *n*

  **Cause :** With ``flex_hartree_fock = true`` the iteration produced ``nan`` or ``inf``.

  **What to do :** Treat as a divergence: a weaker interaction, a higher temperature, or a smaller ``Mix``.

  **Program :** FLEX [error]

- ``FLEX IterationMax=0: no SCF step performed; no result other than the convergence status is written.``

  **Cause :** ``IterationMax = 0``. Only ``scf_status.dat`` is written.

  **What to do :** Set ``IterationMax`` to at least 1.

  **Program :** FLEX [warning]

Parameters and scope
^^^^^^^^^^^^^^^^^^^^

- ``FLEX requires calc_scheme='reduced' or 'general', got '``\ *value*\ ``'.``

  ``FLEX does not support calc_type='ring+ladder' (the transverse ladder channel); FLEX general is ring-only. Use the default calc_type='ring' with calc_scheme='general'.``

  ``[mode] calc_type must be 'ring', got`` *value*\ ``.``

  **Cause :** ``calc_scheme`` or ``calc_type`` of ``[mode]`` has a value that FLEX does not offer.

  **What to do :** Use ``calc_scheme = "auto"``, ``"reduced"`` or ``"general"``, and omit ``calc_type``.

  **Program :** FLEX [error]

- ``mixing_scheme must be 'linear' or 'anderson', got '``\ *value*\ ``'.``

  ``[mode.param] IterationMax must be an integer >= 0, got`` *value*

  ``[mode.param]`` *key* ``must be a boolean, got`` *value*

  ``[mode.param] flex_stoner_cap must be a number strictly between 0 and 1, got`` *value*

  **Cause :** A key of ``[mode.param]`` has a value of the wrong type or outside its choices.

  **What to do :** Correct the value (see :ref:`flex_params`).

  **Program :** FLEX [error]

- ``[mode.param]`` *keys* ``set but longitudinal_bond_channels is not true; these bond-only options are ignored (not parsed).``

  ``matsubara_frequency is restricted or reordered, but FLEX does not apply it to its outputs; the option is ignored.``

  **Cause :** A key is present that has no effect in this run. FLEX does not apply ``matsubara_frequency`` to its output files.

  **What to do :** Remove the key, or enable the option it belongs to.

  **Program :** FLEX [warning]

- ``calc_scheme='general' FLEX (v1) supports spin_mode='spin-free' only, got '``\ *mode*\ ``'.``

  ``calc_scheme='reduced' FLEX does not support spin_mode='spinful'; spin-free and spin-diag are supported.``

  **Cause :** The one-body part depends on spin: through a spin-dependent ``Transfer``, an ``Extern`` field, or a ``trans_mod`` / ``green_init`` file of a magnetic UHFk state.

  **What to do :** Use a paramagnetic one-body part. The spin-orbital FLEX (:ref:`flex_spin_orbital`) treats spin-dependent bands under its own conditions.

  **Program :** FLEX [error]

- ``FLEX calc_scheme='general' does not support an off-site '``\ *type*\ ``' entry``

  **Cause :** An off-site ``Exchange`` or ``PairHop`` entry is declared. Off-site ``CoulombInter``, ``Hund`` and ``Ising`` are accepted (see :ref:`flex_scope`).

  **What to do :** Remove the entries, or use ``longitudinal_bond_channels = true`` (see :ref:`flex_bond_hf_tutorial`).

  **Program :** FLEX [error]

- ``[mode.param] Nmat must be a positive even integer when flex_hartree_fock or longitudinal_bond_channels is true``

  ``flex_hartree_fock / longitudinal_bond_channels require calc_scheme='general' (or 'auto' resolving to it), got`` *value*

  ``[mode.param] longitudinal_bond_channels=true in FLEX requires flex_hartree_fock=true``

  ``[mode.param] a sublattice (SubShape=``\ *shape*\ ``) is not supported with flex_hartree_fock / longitudinal_bond_channels; run with SubShape = [1, 1, 1] (as many entries as CellShape)``

  **Cause :** A prerequisite of ``flex_hartree_fock`` or ``longitudinal_bond_channels`` is not met.

  **What to do :** Change the setting named in the message (see :ref:`flex_bond_hf_tutorial`).

  **Program :** FLEX [error]

- *solver* ``requires [mode.param] flex_hartree_fock = true: the spin-orbital FLEX takes its first order from the self-consistent Hartree-Fock of every interaction term.``

  ``[mode] enable_spin_orbital = true (FLEX) does not accept`` *key* ``in this version: the spin-orbital run starts from the bare Hartree-Fock state.``

  **Cause :** FLEX with ``enable_spin_orbital = true`` needs ``flex_hartree_fock = true`` and does not read ``sigma_init``, ``trans_mod`` or ``green_init``.

  **What to do :** See :ref:`flex_spin_orbital` and :ref:`migration_v2_limits`.

  **Program :** FLEX [error]

- ``[mode.param] longitudinal_bond_pairing must be one of 'none', 'singlet', 'triplet', 'both' (case-insensitive), got`` *value*

  ``[mode.param] longitudinal_bond_pairing needs the bond gate (longitudinal_bond_channels = true)``

  ``[eliashberg] pairing_type is not used here: in-process pairing selects its channels with [mode.param] longitudinal_bond_pairing; remove [eliashberg] pairing_type.``

  **Cause :** These concern the pairing step run inside FLEX (:ref:`flex_bond_pairing_tutorial`).

  **What to do :** Correct the keys as the message says.

  **Program :** FLEX [error]

- ``longitudinal_bond_pairing (``\ *channel*\ ``) failed in phase`` *phase*\ ``:`` *detail*

  ``longitudinal_bond_pairing (``\ *channel*\ ``): the eigen-solver did not converge; the eigenvalue is recorded as NaN with eigen_converged = false (the FLEX outputs are unaffected).``

  **Cause :** The pairing step after the FLEX iteration failed. The FLEX outputs are not affected and the exit status is unchanged. In the case of the first message, no pairing file is written for the named channels.

  **What to do :** After the first message, correct the cause named in *detail* and run again; pairing files of these channels in the output directory are from an earlier run. After the second, do not use the eigenvalue: ``eigen_converged = false`` marks it in the output. See :ref:`troubleshooting_sc` for the eigenvalue solver.

  **Program :** FLEX [error or warning]

Restart files
^^^^^^^^^^^^^

- ``sigma_init was written on CellShape`` *a* ``but this run uses`` *b*\ ``; the k-point layout differs even if the total volume matches. Regenerate sigma_init at this CellShape.``

  ``sigma_init shape`` *a* ``does not match this run's`` *b* ``(nblock, Nmat, Nvol, nd, nd); warm-start requires the same k-mesh and Matsubara grid. Regenerate sigma_init at this Nmat/CellShape.``

  **Cause :** The ``sigma_init`` file was written with another ``CellShape``, ``Nmat`` or number of orbitals. The temperature may differ; the grid may not.

  **What to do :** Use the ``CellShape`` and ``Nmat`` of the run that wrote the file.

  **Program :** FLEX [error]

- ``sigma_init file '``\ *file*\ ``' holds sparse-IR node data (frequency_grid=sparse_ir_nodes); an IR-native seed requires [mode.param] matsubara_basis = 'ir' in this run, or re-run the seeding FLEX with [mode.param] write_densified = true.``

  **Cause :** The file was written by a run on the IR basis without ``write_densified = true``, and this run uses the uniform Matsubara grid.

  **What to do :** Use the same ``matsubara_basis`` in both runs, or write the first with ``write_densified = true``.

  **Program :** FLEX [error]

- ``sigma_init '``\ *file*\ ``' carries sigma_convention=``\ *value*\ ``; a run with flex_hartree_fock=true accepts only a "split" archive.``

  ``sigma_init '``\ *file*\ ``' is a split self-energy archive and a mean field (trans_mod/green_init) is also given``

  **Cause :** With ``flex_hartree_fock = true`` the self-energy is stored in two parts (static and dynamic). A file of a run without that option has to be converted, and a converted file replaces ``trans_mod`` and ``green_init``.

  **What to do :** Convert the file with ``hwave_sigma_split`` as the message shows (see :ref:`flex_bond_hf_tutorial`), and remove ``trans_mod`` / ``green_init``.

  **Program :** FLEX [error]

Memory, GPU and optional packages
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``[mode.param] longitudinal_bond_channels=true: the estimated peak host memory`` *x* ``GiB (frequency batch 1) = 1.25 * (persistent + max phase row) exceeds longitudinal_bond_memory_cap_gb =`` *cap* ``GiB``

  ``spin-orbital bond`` *solver* ``needs an estimated peak of`` *x* ``GiB in phase`` *phase*

  **Cause :** Before any large array is allocated, the run estimates its memory and refuses if the estimate exceeds the cap (8 GiB by default for the first message; 80 % of the available memory for the second). The message lists the largest arrays.

  **What to do :** Reduce the k mesh or ``Nmat``, or raise ``longitudinal_bond_memory_cap_gb`` (``bond_memory_cap_gb`` in ``[eliashberg]``) if the machine has the memory.

  **Program :** FLEX, hwave_sc [error]

- ``gpu=true requested but CuPy is not installed; falling back to the numpy (CPU) backend.``

  ``gpu=true requested but no usable CUDA device was found (``\ *detail*\ ``); falling back to the numpy (CPU) backend.``

  ``gpu_required=true but CuPy is not installed.``

  ``gpu_required=true but no usable CUDA device was found (``\ *detail*\ ``). Check the driver/runtime, or unset gpu_required to allow the CPU fallback.``

  ``[mode.param] gpu_required has no effect without gpu = true: the run uses the CPU.``

  **Cause :** ``gpu = true`` was requested but the GPU cannot be used. By default the run warns and computes on the CPU; with ``gpu_required = true`` it stops. The last message is a warning of RPA and FLEX: ``gpu_required = true`` is given without ``gpu = true``.

  **What to do :** Install CuPy for the CUDA version of the machine, or run with ``gpu = false``. For the last message, add ``gpu = true`` or remove ``gpu_required``.

  **Program :** RPA, FLEX, hwave_sc [error or warning]

- *what* ``requires an estimated`` *x* ``GB of GPU memory but only`` *y* ``GB of`` *z* ``GB is free; expect a CuPy OutOfMemoryError. Reduce Nmat / the k-mesh, or run with gpu=false.``

  **Cause :** The estimate of the GPU memory exceeds what is free. The run goes on and will probably fail with an out-of-memory error of CuPy.

  **What to do :** Reduce ``Nmat`` or the k mesh, or run with ``gpu = false``.

  **Program :** RPA, FLEX, hwave_sc [warning]

- ``matsubara_basis='ir' requires the optional 'sparse-ir' package; install it with 'pip install -U "sparse-ir>=2.1.5" "pylibsparseir>=0.10"' (https://sparse-ir.readthedocs.io).``

  **Cause :** The IR basis needs a package that is not installed with H-wave by default.

  **What to do :** Install it with the command in the message.

  **Program :** FLEX, hwave_sc [error]

- *key* ``=`` *value* ``must be a finite number larger than 0``

  ``IR coefficient tail of`` *object* ``is not decaying (ratio`` *r* ``> 10*ir_tol): the object exceeds the basis bandwidth -- raise [mode.param] ir_wmax or tighten [mode.param] ir_tol.``

  **Cause :** The first message refuses a value of ``ir_tol`` or ``ir_wmax``. The second is a warning during the run: the IR basis is too narrow for the quantity, so the result is not accurate.

  **What to do :** Raise ``ir_wmax`` above the width of the spectrum (see :ref:`Hartree-Fock on the IR basis <flex_hf_ir_tutorial>`).

  **Program :** FLEX, hwave_sc [error or warning]

.. _troubleshooting_bond:

Bond-resolved channels (RPA, FLEX, hwave_sc)
--------------------------------------------

These messages appear with ``longitudinal_bond_channels = true`` or ``transverse_bond_channels = true`` in ``[mode.param]``, and with ``bond_channels = true`` in ``[eliashberg]``.

- ``dress_bond: the`` *channel* ``RPA denominator is singular or nearly singular at the q-point index (``\ *i*\ ``,`` *j*\ ``,`` *k*\ ``)``

  ``dress_batch: the`` *channel* ``RPA denominator is singular or nearly singular at bosonic Matsubara index`` *n* ``(grid index l=``\ *l*\ ``) and q-point index (``\ *i*\ ``,`` *j*\ ``,`` *k*\ ``); the bond path has entered the instability region.``

  **Cause :** At the given wave vector the RPA denominator of the named channel (spin or charge) is close to zero: the system is at or beyond an instability, and the dressed interaction is not meaningful there.

  **What to do :** Reduce the interaction or raise the temperature. In FLEX, ``flex_guard_policy = "warn"`` lets the iteration pass through a nearly singular point, but the final state is still examined (see :ref:`flex_near_instability`). With ``enable_spin_orbital = true`` it does not relax this check of the bond channels.

  **Program :** RPA, FLEX, hwave_sc [error]

- *where*\ ``: max_shells=``\ *n* ``requested but this would drop shell(s) carrying declared nonzero off-site content:`` *shells*

  ``so_bond_topology: max_shells=``\ *n* ``would drop bond shell(s) used by nonzero interaction records:`` *shells*\ ``. Use max_shells >=`` *m*\ ``, or remove those declarations.``

  **Cause :** The shell cutoff (``longitudinal_bond_max_shells``, ``transverse_bond_max_shells``, or ``bond_max_shells`` of ``[eliashberg]``) would remove an interaction that the input files declare with a non-zero value.

  **What to do :** Raise or remove the cutoff, or remove the entries from the interaction file.

  **Program :** RPA, FLEX, hwave_sc [error]

- ``validate_topology_against_mesh: channels`` *a* ``(delta_r=``\ *ra*\ ``) and`` *b* ``(delta_r=``\ *rb*\ ``) collide on the mesh`` *mesh*

  **Cause :** Two bonds of the interaction are the same displacement on this lattice because of the periodic boundary: for example +1 and −1 along a direction in which ``CellShape`` is 2.

  **What to do :** Enlarge ``CellShape`` along that direction.

  **Program :** RPA, FLEX, hwave_sc [error]

- ``[mode.param] longitudinal_bond_channels=true and transverse_bond_channels=true cannot be combined``

  ``[mode.param] longitudinal_bond_channels=true is not supported with a sublattice (SubShape other than [1, 1, 1])``

  ``[mode.param] transverse_bond_channels=true needs separate up and down bands, not mixed with each other (an Extern term, or a Transfer that differs between up and down spin)``

  **Cause :** A prerequisite of the bond-resolved channels of RPA is not met: the longitudinal one needs ``calc_type = "ring"``, the transverse one ``calc_type = "ring+ladder"`` and a band that differs between the two spins, and neither works with a sublattice.

  **What to do :** Change the setting named in the message (see :ref:`Ch:Config_rpa`).

  **Program :** RPA [error]

- *type* ``coefficient at R=``\ *R* ``orbitals (``\ *a*\ ``,`` *b*\ ``) has an imaginary part (``\ *im*\ ``). In H-wave's declaration convention the entry and its partner (−R,b,a) multiply the same operator, so the imaginary part has no operator content``

  ``Exchange coefficient at R=``\ *R* ``orbitals (``\ *a*\ ``,`` *b*\ ``) has an imaginary part (``\ *im*\ ``).``

  **Cause :** With ``enable_spin_orbital = true``, a two-body coefficient other than ``PairHop`` has an imaginary part.

  **What to do :** Remove the imaginary part.

  **Program :** RPA, FLEX, hwave_sc [error]

- ``'``\ *file*\ ``' is not a spin-orbital bond archive (bond_archive_schema`` *schema*\ ``, spin_orbital`` *flag*\ ``)``

  ``companion green file '``\ *green*\ ``' named by '``\ *archive*\ ``' is missing (keep the archive, its sidecars and the green file together, or re-run FLEX)``

  **Cause :** The bond archive that ``hwave_sc`` reads from a spin-orbital FLEX run is of another kind, or the files that belong to it (the Green function and the ``.npy`` files beside the archive) are not all present.

  **What to do :** Write the archive with FLEX using the settings named in the message, and keep the output directory of that run complete (see :ref:`flex_so_bond_archive`).

  **Program :** hwave_sc [error]

- ``the Green function '``\ *file*\ ``' breaks S_z (leak = max off-sector |G| / max |G| =`` *x* ``> 1e-12) although this run's input conserves S_z; it was produced from a different Hamiltonian. Regenerate it from this run's input.``

  **Cause :** The ``bond_green`` file mixes the two spins, but the input of this run does not.

  **What to do :** Write the Green function with the interaction files of this run (see :ref:`sc_so_bond_green`).

  **Program :** hwave_sc [error]

- ``the static pair weight w = GG is NOT Hermitian (max |w - w^dag| =`` *x* ``> tol`` *tol*\ ``).``

  ``the static pair weight w = GG is NOT positive semi-definite (min eigenvalue =`` *x* ``< -tol`` *tol*\ ``).``

  **Cause :** With ``bond_channels = true`` the static solver needs a Green function with inversion and time-reversal symmetry. The one supplied (``bond_green``, or the band of this run) does not have it.

  **What to do :** Supply a symmetric Green function, or set ``bond_channels = false`` (see :ref:`sc_bond_channels_static`).

  **Program :** hwave_sc [error]

.. _troubleshooting_sc:

hwave_sc (Eliashberg equation)
------------------------------

``hwave_sc`` first checks the section and key names and the values in the parameter file, and reports all the problems as log lines (``hwave_sc: ...``, without the word ``ERROR``). A missing parameter file, and a check in the file readers or in the RPA step of ``chi0q_mode = "calc"``, give a log line, too (``hwave_sc: ...`` or ``qlms...: ...``). A later refusal is usually a Python traceback. Both end with exit status 1. Exit status 3 has a special meaning: the run finished and wrote its files, but obtained no eigenvalue (see below). The messages of :ref:`troubleshooting_files` for the interaction files apply here, too.

Configuration
^^^^^^^^^^^^^

- ``[eliashberg]`` *key* ``must be`` *what is expected*\ ``, got`` *value*\ ``.``

  ``[eliashberg]`` *key* ``must be one of`` *choices*\ ``, got`` *value*\ ``. Write it as`` *choice*\ ``.``

  ``[eliashberg] spectral_shift needs eigenvalue_method = "arnoldi" or solver_mode = "iteration"; the eigenvalue solver`` *method* ``does not use it. Remove spectral_shift, or change one of them.``

  ``[eliashberg] eigenvalue_method = "subspace" is not available with frequency = "dynamic"; use "arnoldi" or a shift-invert method.``

  ``Unknown pairing_type: '``\ *value*\ ``'. Use 'singlet' or 'triplet'.``

  ``Unknown eigenvalue method:`` *value*

  ``Unknown init_gap mode: '``\ *value*\ ``'. Available:`` *choices*

  **Cause :** A key of ``[eliashberg]`` has a value of the wrong type (for example ``max_iter = "50"`` in quotation marks, or ``num_eigenvalues = 4.5``), outside its range or outside its choices, or two of the values do not go together. The words for ``solver_mode``, ``pairing_type`` and ``eigenvalue_method`` are written in lower case; only the dynamic bond-resolved solver without spin-orbital mode also accepts capital letters. The messages that begin with ``Unknown`` appear only when a function of the solver is called from Python.

  **What to do :** Correct the value.

  **Program :** hwave_sc [error]

- ``[eliashberg] gpu_required has no effect without gpu = true: the run uses the CPU.``

  **Cause :** ``gpu_required`` only decides what happens when ``gpu = true`` cannot be satisfied.

  **What to do :** Set ``gpu = true`` to use the GPU, or remove ``gpu_required``.

  **Program :** hwave_sc [warning]

- ``[mode.param] SubShape (sublattice folding) is not supported by the Eliashberg module: fold the model into the unit cell yourself, or set SubShape = [1, 1, 1] explicitly.``

  ``[mode.param] filling must be specified.``

  ``[mode.param] filling must be specified. Ncond not yet supported in eliashberg. Use filling.``

  **Cause :** ``hwave_sc`` needs ``SubShape = [1, 1, 1]`` written explicitly (an omitted ``SubShape`` means the whole ``CellShape``), and the filling given as ``filling``.

  **What to do :** Write ``SubShape = [1, 1, 1]`` and ``filling`` in ``[mode.param]``. If ``Ncond`` is present, replace it by the equivalent ``filling``; RPA and FLEX refuse a file that has both.

  **Program :** hwave_sc [error]

- ``eliashberg.frequency='dynamic' requires chi0q_mode='flex' (full-frequency chiq_s/chiq_c and a dressed green are only produced by the FLEX path); got chi0q_mode='``\ *value*\ ``'``

  **Cause :** The frequency-dependent solver reads the output of a FLEX run.

  **What to do :** Set ``chi0q_mode = "flex"`` and use the ``Nmat`` of the FLEX run (see :ref:`sc_dynamic_frequency`).

  **Program :** hwave_sc [error]

- *prefix*\ ``: [eliashberg] pairing_type =`` *value* ``has no meaning in spin-orbital mode: the gap is one general 2N x 2N spin-orbital matrix, not a singlet or a triplet channel. Remove pairing_type.``

  *prefix*\ ``: an off-site row (R =`` *R*\ ``, orbitals`` *ab*\ ``) in`` *type* ``needs [eliashberg] bond_channels = true``

  **Cause :** With ``enable_spin_orbital = true`` some keys and inputs of ``hwave_sc`` are not available.

  **What to do :** See the list of refused combinations in :ref:`sc_spin_orbital`.

  **Program :** hwave_sc [error]

- *type*\ ``: an off-site`` *kind* ``row (R =`` *R*\ ``, orbitals`` *ab*\ ``, value`` *v*\ ``) has no density part, so the q-only pairing vertex of bond_channels = false cannot represent it (it would contribute nothing).``

  **Cause :** An off-site ``Exchange`` or ``PairHop`` row is declared, which the default pairing vertex cannot represent.

  **What to do :** Set ``bond_channels = true`` in ``[eliashberg]``, or remove the row (see :ref:`sc_supported_inter`).

  **Program :** hwave_sc [error]

- *file*\ ``: hwave_sc does not accept the spin-resolved (9-column) Transfer format``

  **Cause :** ``hwave_sc`` reads ``Transfer`` in seven columns only.

  **What to do :** Use a seven-column file; for a spin-dependent band use ``enable_spin_orbital = true``.

  **Program :** hwave_sc [error]

Files of the preceding RPA or FLEX run
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``hwave_sc`` reads the susceptibility and, depending on the mode, the Green function of an earlier run from ``path_to_output`` (or ``path_to_flex_output``). A missing ``chi0q`` or ``chiq`` file is reported by Python itself, as ``FileNotFoundError`` with the path.

- ``chi0q file '``\ *file*\ ``' does not contain the zero bosonic frequency (original index Nmat//2 =`` *n*\ ``; stored freq_index =`` *a*\ ``..``\ *b*\ ``). Regenerate chi0q with a matsubara_frequency range covering Nmat//2.``

  **Cause :** The static solver needs the zero-frequency part of ``chi0q``, and the RPA run wrote other frequencies only.

  **What to do :** Run RPA again with the default ``matsubara_frequency`` (``"center"``) or with ``"all"``.

  **Program :** hwave_sc [error]

- ``chi0q file '``\ *file*\ ``': shape`` *shape* ``matches no supported layout for norb =`` *n* ``and CellShape`` *cell*\ ``; the file is malformed or from a different system. Regenerate it with the current version.``

  **Cause :** The ``chi0q`` file was written for another lattice or number of orbitals.

  **What to do :** Use the parameter file of the RPA run for ``hwave_sc`` as well.

  **Program :** hwave_sc [error]

- ``dynamic Eliashberg requires the dressed green.npz from the FLEX run (the pair bubble G2 is built from it); none was found. Check [file.input] path_to_flex_output / [eliashberg] flex_green.``

  ``bond archive not found:`` *file* ``(post-processing needs a FLEX run with longitudinal_bond_channels = true and longitudinal_bond_output_full = true)``

  **Cause :** A file of the FLEX run is not where ``hwave_sc`` looks for it.

  **What to do :** Write the file in the FLEX run (``[file.output] green``, or the options named in the message) and check ``path_to_flex_output``.

  **Program :** hwave_sc [error]

- ``dynamic Eliashberg grid mismatch:`` *name* ``nmat=``\ *a* ``differs from config Nmat=``\ *b*

  ``green file '``\ *file*\ ``' was produced at beta =`` *a* ``but this run uses beta =`` *b*\ ``; the Matsubara grid for the pair bubble would be inconsistent. Use the producing run's temperature or regenerate the file.``

  ``bond archive`` *file*\ ``: nmat`` *a* ``!= this run's Nmat`` *b*

  **Cause :** A file of the FLEX run was written with another ``Nmat`` or temperature than ``hwave_sc`` is run with.

  **What to do :** Run ``hwave_sc`` with the ``T``, ``Nmat`` and ``CellShape`` of the FLEX run; the simplest way is to use the same parameter file for both.

  **Program :** hwave_sc [error]

- ``file '``\ *file*\ ``' holds sparse-IR node data (frequency_grid=sparse_ir_nodes); set [eliashberg] matsubara_basis = "ir" to consume it, or re-run FLEX with [mode.param] write_densified = true.``

  **Cause :** The FLEX run used the IR basis and ``hwave_sc`` uses the uniform Matsubara grid.

  **What to do :** Set ``matsubara_basis = "ir"`` in ``[eliashberg]``, or write the FLEX output with ``write_densified = true``.

  **Program :** hwave_sc [error]

- ``FLEX chi_s and chi_c have different conventions ('``\ *a*\ ``' vs '``\ *b*\ ``'); they must come from the same run. Check flex_chi_s/flex_chi_c.``

  ``bond archive`` *file*\ ``: its bond channels`` *channels* ``are not the ones the interaction files declare; the post-processing must read the interaction files of the FLEX run that wrote the archive``

  ``the interaction files of this run do not reproduce the vertex of the FLEX run that wrote '``\ *file*\ ``'``

  **Cause :** The files read by ``hwave_sc`` do not belong together: they come from different FLEX runs, or the interaction files are not those of the FLEX run.

  **What to do :** Keep the output of one FLEX run in one directory, and run ``hwave_sc`` with the interaction files of that run.

  **Program :** hwave_sc [error]

- *kind* ``'``\ *file*\ ``' was written by a spin-orbital run (spin_orbital = True) and cannot be used without [mode] enable_spin_orbital = true``

  ``chi0q file '``\ *file*\ ``' has no spin_orbital marker, so it cannot be told from a non-spin-orbital chi0q of the same shape.``

  **Cause :** A file of a run with ``enable_spin_orbital = true`` is read by a run without it, or the reverse.

  **What to do :** Use the same ``enable_spin_orbital`` in both runs (see :ref:`sc_so_archive_checks`).

  **Program :** hwave_sc [error]

- ``chi0q file '``\ *file*\ ``' holds a different bubble for each spin (largest difference`` *a*\ ``, largest element`` *b*\ ``): the RPA run that wrote it had a spin-dependent band.``

  ``green file '``\ *file*\ ``' carries`` *n* ``spin blocks whose contents differ (block`` *i* ``!= block 0).``

  **Cause :** Without ``enable_spin_orbital``, ``hwave_sc`` treats a paramagnetic state. The file comes from a run with a spin-dependent band (a magnetic ``trans_mod`` / ``green_init``, or an ``Extern`` field).

  **What to do :** Use a paramagnetic run, or ``enable_spin_orbital = true`` for a magnetic state (see :ref:`sc_spin_polarized`).

  **Program :** hwave_sc [error]

The eigenvalue
^^^^^^^^^^^^^^

- ``The Eliashberg eigen-solver did not converge: no leading eigenvalue was obtained (written as NaN with eigen_converged = false).``

  ``Failed to converge after`` *n* ``iterations: the iteration reports no eigenvalue (NaN).``

  ``arnoldi: no leading eigenvalue is reported (NaN, eigen_converged = false).``

  **Cause :** The solver found no eigenvalue that it can stand behind. The output files are written with the eigenvalue ``NaN`` and ``eigen_converged = false``, and the exit status is 3. A value is never reported as converged when it is not.

  **What to do :** Follow the advice at the end of the message: ``solver_mode = "eigenvalue"`` in place of the iteration, ``spectral_shift = "auto"``, another ``init_gap``, or a larger ``max_iter`` or ``num_eigenvalues`` (see :ref:`sc_eigen_convergence`).

  **Program :** hwave_sc [error]

- ``No computed eigenpair matches the requested '``\ *parity*\ ``' parity; the reported leading gap belongs to the other channel. Increase num_eigenvalues or check the pairing_type.``

  *solver*\ ``: no computed eigenpair passed the '``\ *channel*\ ``' channel match (more than half the weight in the channel).``

  **Cause :** None of the eigenvectors that were computed has the symmetry of the requested ``pairing_type``.

  **What to do :** Increase ``num_eigenvalues``.

  **Program :** hwave_sc [warning]

- ``Leading eigenvalue Re(lambda)=``\ *value* ``is negative; if a positive (attractive) mode is expected, set [eliashberg] spectral_shift="auto" so the largest-REAL eigenvalue is selected instead of the largest-magnitude one.``

  **Cause :** The eigenvalue of largest magnitude is negative (repulsive). An attractive mode with a smaller magnitude may exist and was not looked for.

  **What to do :** Set ``spectral_shift = "auto"``.

  **Program :** hwave_sc [warning]

- ``The leading channel eigenvalues form a complex-conjugate pair to numerical precision. The gap corresponds to the member with positive imaginary part, listed first.``

  **Cause :** The two leading eigenvalues are complex conjugates. This can be physical, or an effect of too few Matsubara frequencies.

  **What to do :** Increase ``Nmat`` and see whether the imaginary part remains (see :ref:`sc_dynamic_channels`).

  **Program :** hwave_sc [warning]

- ``Initial gap has no component in the '``\ *parity*\ ``' parity sector; choose an init_gap of the matching parity (even for singlet, odd for triplet).``

  ``seed_eigenvector has Nmat=``\ *a* ``but this run uses Nmat=``\ *b*\ ``; eigenvector continuation requires the same uniform Matsubara grid and CellShape.``

  **Cause :** The starting vector does not fit: ``init_gap`` has the other parity than ``pairing_type``, or the ``seed_eigenvector`` file is from a run on another grid.

  **What to do :** Choose an ``init_gap`` of the matching parity; see :ref:`sc_seed_eigenvector` for the seed.

  **Program :** hwave_sc [error]

- ``dynamic Eliashberg estimated peak`` *x* ``GiB exceeds the limit`` *y* ``GiB``

  **Cause :** Before allocating, the dynamic solver estimates its memory and refuses above ``mem_limit_gb``, or above 80 % of the memory that is free at that moment. The error type is ``MemoryError``.

  **What to do :** Reduce ``Nmat`` or the k mesh; run fewer jobs on the node at the same time; or set ``mem_limit_gb`` (0 disables the check).

  **Program :** hwave_sc [error]

.. _troubleshooting_tsweep:

hwave_tsweep (temperature sweep)
--------------------------------

``hwave_tsweep`` examines the whole input before the first temperature, so most mistakes stop it at once with a traceback; a wrong name of a section or key, and a wrong value, give log lines instead (:ref:`troubleshooting_toml`) and exit status 1. During the sweep a failure of one temperature is recorded in the summary file (``status = error``) and the exit status is 1; see :ref:`sc_tsweep`.

- ``[continuation] a sweep needs either `temperatures` or `T_start`/`T_stop`/`num` (+ optional `spacing`).``

  ``[continuation] num must be >= 1, got 0.``

  **Cause :** The ``[continuation]`` section does not define the temperatures.

  **What to do :** Give ``temperatures`` as a list, or ``T_start``, ``T_stop`` and ``num``.

  **Program :** hwave_tsweep [error]

- ``run_eliashberg=true but the base config has no [eliashberg] section; add [eliashberg] or set [continuation] run_eliashberg = false.``

  ``[eliashberg] solver_mode =`` *value* ``cannot drive a temperature sweep``

  **Cause :** The sweep solves the Eliashberg equation at each temperature and needs an ``[eliashberg]`` section with ``solver_mode = "eigenvalue"`` (or ``"both"``).

  **What to do :** Correct ``[eliashberg]``, or set ``run_eliashberg = false`` for a sweep of FLEX alone.

  **Program :** hwave_tsweep [error]

- ``A static sweep with chi0q_mode = "load" (the default) reads chi0q from the output of each rung. Set [file.output] chi0q = "chi0q" so FLEX writes it.``

  ``The pairing step reads [eliashberg]`` *key* ``=`` *name* ``in '``\ *dir*\ ``', but the FLEX step does not write it.``

  **Cause :** At each temperature ``hwave_sc`` reads files that the FLEX step of the same temperature writes. ``[file.output]`` does not ask FLEX for a file that ``[eliashberg]`` will read.

  **What to do :** Add the output to ``[file.output]`` with the name that ``[eliashberg]`` uses.

  **Program :** hwave_tsweep [error]

- ``[eliashberg]`` *key* ``=`` *name* ``would overwrite the`` *kind* *file* ``of the FLEX step ([file.output]`` *key2*\ ``) in '``\ *dir*\ ``'; choose a different name.``

  **Cause :** Two files of one temperature would have the same name.

  **What to do :** Choose different names.

  **Program :** hwave_tsweep [error]

- ``resume requested but no`` *file* ``was found in the output directory; cannot prove existing rungs belong to this sweep. Run without resume to start fresh.``

  ``resume ladder mismatch: the existing sweep ran`` *a* ``but this run resolves to`` *b*\ ``. Ladders must be identical (and finite) to resume.``

  **Cause :** ``--resume`` continues a sweep only when the output directory was written by the same input: the same temperatures, parameters and interaction files.

  **What to do :** Start again without ``--resume``, in a new output directory if the old results are to be kept.

  **Program :** hwave_tsweep [error]

- ``rung`` *i* ``T=``\ *T* ``failed at`` *stage*\ ``:`` *detail*

  *n* ``temperature(s) of the sweep failed:`` *list*

  **Cause :** The FLEX or the Eliashberg step of a temperature raised an error; *detail* is the message of that step, to be looked up in the sections above. The sweep stops there unless ``--keep-going`` is given, and the exit status is 1 in both cases. A FLEX step that merely did not converge is not an error: its row has ``status = not_converged`` and ``flex_converged = 0``, and its self-energy is still passed on to the next temperature.

  **What to do :** Correct the cause and resume. Read the ``status`` and ``flex_converged`` columns of the summary before using any row.

  **Program :** hwave_tsweep [error]

- *file* ``records eigen_converged = false: the eigen-solver did not converge or no computed state belongs to the channel (in that case increase num_eigenvalues)``

  **Cause :** At this temperature ``hwave_sc`` obtained no eigenvalue (see :ref:`troubleshooting_sc`). The row is recorded with ``status = error`` and the eigenvalue ``nan``.

  **What to do :** Increase ``num_eigenvalues``, or follow the advice for the eigenvalue solver.

  **Program :** hwave_tsweep [error]

- ``expected sigma`` *name* ``missing or corrupt in`` *dir*\ ``; next rung cold-starts``

  **Cause :** The self-energy of the previous temperature cannot be used as the starting point; the next temperature starts from zero self-energy and may converge to another solution or not at all.

  **What to do :** Look in the log of that temperature for the reason (an interrupted run, a full disk). Compare the temperatures below it with a sweep in which the chain was not broken.

  **Program :** hwave_tsweep [warning]

.. _troubleshooting_tools:

Tools
-----

hwave.results (reading results from Python)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The functions of ``hwave.results`` raise exceptions of their own classes (``MissingOutputError``, ``MissingConfigError``, ``AmbiguousRunError``, ``UnsupportedLayoutError``). The text of an exception ends with a hint in parentheses that says what to pass or change; the same hint is in the attribute ``hint``.

- ``input TOML file not found:`` *path*

  *path* ``is a directory``

  ``no H-wave input and no recognised output in`` *dir*

  *n* ``H-wave input files in`` *dir*\ ``:`` *names*

  **Cause :** ``open_run`` takes the parameter file of a run; ``discover_run`` takes a directory that holds exactly one parameter file (or recognisable output files).

  **What to do :** Pass the parameter file to ``open_run``, or ``input_file=`` to ``discover_run``.

  **Program :** hwave.results [error]

- ``output`` *key* ``is not configured in`` *file* ``(configured outputs:`` *keys*\ ``)``

  ``output`` *key*\ ``: file`` *path* ``does not exist; outputs were resolved against`` *dir* ``(base directory source:`` *source*\ ``)``

  **Cause :** The requested output is not named in ``[file.output]`` of the parameter file, or the file is not where the parameter file says. Relative paths are resolved from the directory in which H-wave was started.

  **What to do :** Add the output to ``[file.output]`` and run again; or pass ``base_dir=`` if H-wave was started from another directory.

  **Program :** hwave.results [error]

- ``this reader needs the input file of the run; the run at`` *dir* ``was opened without one``

  **Cause :** The run was opened from its output directory alone. Only the energy and the convergence status can be read that way; the other readers need the lattice and the parameters.

  **What to do :** Open the run with ``open_run(parameter file)``.

  **Program :** hwave.results [error]

- ``output`` *key* ``is not from this run: the run performed no SCF step, and the solver then writes no output other than the status file``

  ``files from different runs:`` *a* ``and`` *b* *detail*

  **Cause :** The output directory holds files of more than one run, for example the result of an earlier run beside the status file of a run with ``IterationMax = 0``.

  **What to do :** Use one output directory for each parameter point, and run again in an empty directory.

  **Program :** hwave.results [error]

- *file* ``has no momentum_convention marker (written before the marker was added)``

  *file* ``has no eigen_converged marker: it was written before the eigen reporting contract, and its value may not be an eigenvalue``

  **Cause :** The file was written by an older version of H-wave and does not record a convention that the reader needs.

  **What to do :** Pass ``legacy=True`` where the hint offers it, and read the assumptions listed in ``meta``; otherwise compute the file again.

  **Program :** hwave.results [error]

- *file* ``holds an IR-native frequency axis (sampling nodes, no freq_index), which hwave.results does not read``

  *file* ``is a compact pair-space archive, which holds no full orbital legs;`` *hint*

  **Cause :** The file is a compact output of FLEX that ``hwave.results`` does not read.

  **What to do :** Run FLEX with ``write_densified = true`` (first message) or ``[file.output] chi_full = true`` (second).

  **Program :** hwave.results [error]

- *function* ``needs the optional packages of hwave[``\ *extra*\ ``]:`` *problems*\ ``.``

  **Cause :** Plotting needs matplotlib and the NetCDF export needs h5netcdf, h5py and xarray, in the version ranges that the message lists. They are not installed with H-wave by default.

  **What to do :** Run the ``pip install`` command printed in the message (see :ref:`results_plots` and :ref:`results_export`).

  **Program :** hwave.results [error]

- ``the export destination exists; export writes a new directory``

  ``export: entries skipped (their readers refused):`` *names*\ ``; see metadata.json "skipped"``

  **Cause :** ``export`` writes into a directory that does not exist yet (first message, an error). The second message is a warning after the export: some outputs could not be read and are not in the export.

  **What to do :** Give a new destination. For the warning, read ``"skipped"`` in ``metadata.json``, or pass ``strict=True`` to stop at the first such output.

  **Program :** hwave.results [error or warning]

- ``Geometry file`` *file*\ ``: the lattice does not have the symmetry of`` *group*\ ``:`` *detail*

  *file*\ ``: the k mesh (CellShape) is not invariant under`` *group*\ ``:`` *detail*

  **Cause :** ``gap_symmetry`` was asked for a point group that the lattice or the k mesh does not have.

  **What to do :** Choose a group that the lattice has; ``lattice_point_groups`` lists them (see :ref:`results_symmetry`).

  **Program :** hwave.results [error]

python -m hwave.initial (initial states for UHFk)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The command prints ``error:`` followed by the message and ends with exit status 1; ``check`` prints ``refused:`` instead. See :ref:`initial_states`.

- *path*\ ``: expected exactly one *.toml input, found`` *n*

  *path*\ ``: the only *.toml input,`` *file* ``(mode`` *mode*\ ``), is not a UHFk input``

  **Cause :** ``prepare`` takes a UHFk parameter file, or a directory that holds exactly one.

  **What to do :** Pass the UHFk parameter file itself.

  **Program :** hwave.initial [error]

- ``SubShape`` *sub* ``is not compatible with CellShape`` *cell*\ ``: every CellShape component must be a multiple of the SubShape component, and the solver aborts otherwise (``\ *detail*\ ``)``

  ``The input sets no SubShape, so UHFk uses SubShape = CellShape (one supercell, the Gamma point only); give the candidate SubShape list explicitly.``

  **Cause :** The candidate states are built on sublattices, and no usable ``SubShape`` is known.

  **What to do :** Pass ``--subshape Bx,By,Bz`` with values that divide ``CellShape``.

  **Program :** hwave.initial [error]

- *dir*\ ``: not empty and holds no`` *file* ``of hwave.initial; give an empty or new directory``

  *dir*\ ``: written by another prepare command or for other inputs:`` *detail*\ ``. Give a new directory, or repeat the command that wrote it``

  **Cause :** The working directory of ``prepare`` belongs to something else.

  **What to do :** Give a new directory.

  **Program :** hwave.initial [error]

- *file*\ ``: shape`` *shape* ``does not fit this input: expected`` *expected*

  *file*\ ``:`` *key*\ ``: the file was written for`` *key2* *a*\ ``, the input`` *input* ``has`` *b*

  *file*\ ``: trace: the electron number is`` *n*\ ``, the input's Ncond is`` *Ncond*

  **Cause :** ``check`` found that an initial-state file does not belong to the parameter file: another lattice, ``SubShape``, ``enable_spin_orbital`` or number of electrons.

  **What to do :** Write the file again with ``prepare`` for this parameter file.

  **Program :** hwave.initial [error]

hwave_dos and hwave_sigma_split
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``Input file does not exist``

  ``libtetrabz is not installed. Please install libtetrabz and try again.``

  ``matplotlib is not installed. Please install matplotlib and try again.``

  **Cause :** ``hwave_dos`` needs the parameter file of a UHFk run and the package ``libtetrabz``; ``--plot`` also needs ``matplotlib``. Neither is installed with H-wave by default. When only ``matplotlib`` is missing, ``dos.dat`` has already been written.

  **What to do :** Install the package with ``pip``.

  **Program :** hwave_dos [error]

- ``--subtract-mu requested but no ChemicalPotential was found in '``\ *file*\ ``'; proceeding with the raw eigenvalue axis (Fermi level NOT at 0).``

  **Cause :** The energy file of the UHFk run cannot be read or has no ``ChemicalPotential`` line (for example, it was written by an older version), so the energy axis is not shifted.

  **What to do :** Run UHFk again with ``energy`` in ``[file.output]``, or read the density of states with the Fermi level at its own position, not at 0.

  **Program :** hwave_dos [warning]

- ``output '``\ *file*\ ``' exists; pass --force to overwrite``

  ``'``\ *file*\ ``' carries sigma_convention=``\ *value*\ ``; only a total-form archive (no marker or "total") can be converted``

  ``exactly one static source is required (--static, --zero-static or --uhfk-trans-mod)``

  **Cause :** ``hwave_sigma_split`` converts a FLEX self-energy into the form read with ``flex_hartree_fock = true``. It prints one ``ERROR`` line and ends with exit status 1.

  **What to do :** See :ref:`flex_bond_hf_tutorial` for the options.

  **Program :** hwave_sigma_split [error]

.. _troubleshooting_internal:

Messages of the Python interface
--------------------------------

The following messages are not reached from the command line, where the launcher examines the same conditions first. They can appear when the solver classes are used directly from Python.

- ``Neither input_dict nor input_file are passed``

  ``Both input_dict and input_file are passed``

  **Cause :** ``hwave.qlms.run`` takes either a dictionary or the name of a parameter file, not both.

  **Program :** hwave.qlms.run [error]

- ``mode.``\ *key* ``is not defined.``

  ``mode.``\ *key* ``in mode section is incorrect:`` *values*\ ``.``

  ``Parameter check failed for info_mode.``

  **Cause :** The ``[mode]`` table given to a solver class has no ``mode``, or a value other than ``UHFr`` and ``UHFk``.

  **Program :** UHFr, UHFk [error]

- ``Get_param: key must be mod or ham or output.``

  **Cause :** ``get_param`` of the input readers was called with an unknown name.

  **Program :** UHFr, UHFk [error]

- ``key`` *key* ``is wrong!``

  **Cause :** The Hamiltonian given to ``UHFr`` has an interaction type that UHFr does not know.

  **Program :** UHFr [error]

If a message is not on this page and does not itself say what to change in the input, it is probably a consistency check inside the program. Please report it with the parameter file, the input files and the complete log at https://github.com/issp-center-dev/H-wave/issues .
