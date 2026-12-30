List of error messages
======================

- ``mode is not defined in [mode].``

  **description :** ``mode`` parameter is missing in ``[mode]`` section of the input parameter file.

  **mode :** main

- ``Get_param: key must be mod or ham or output.``

  **description :** unsupported keyword is given to ``get_param()``.

  **mode :** UHFr (read_input)

- ``duplicate items found in`` *file*

  **description :** the file *file* contains duplicate entries.

  **mode :** UHFr (read_input)

- ``incorrect number of lines in`` *file* ``: expected=`` *N* ``, found=`` *M*

  **description :** number of lines of the input file does not match the description in the file.

  **mode :** UHFr (read_input)

- ``Unknown keyword`` *keyword*

  **description :** unsupported keyword is found in ``[file.input.interaction]``.

  **mode :** UHFk (read_input_k)

- ``initial and initial_uhf can not be specified simultaneously.``

  **description :** ``initial`` and ``initial_uhf`` cannot be specified simultaneously.

  **mode :** UHFk (read_input_k)

- ``read_input_k: file`` *file* ``not found``

  **description :** the file *file* cannot be found.

  **mode :** UHFk (read_input_k)

- ``read_input_k:`` *file*\ ``: row`` *i s j t* ``appears twice with different values`` *v1* ``and`` *v2* ``(tolerance 1e-10)``

  **description :** the ``initial_uhf`` file *file* repeats the row *i s j t* with values that differ by more than :math:`10^{-10}`. Keep one value for the row.

  **mode :** UHFk (read_input_k)

- ``Get_param: key must be mod or ham or output.``

  **description :** unsupported keyword is given to ``get_param()``.

  **mode :** UHFk (read_input_k)

- ``read_geom: file`` *file* ``not found``

  **description :** the file *file* specified by ``Geometry`` keyword cannot be found.

  **mode :** UHFk (wan90)

- ``Ncond must satisfy 0 <= Ncond <= Nstate (``\ *Nstate*\ ``): Ncond=``\ *Ncond*

  **description :** the number of electrons is negative or exceeds the number of one-particle states
  (a warning when ``trustme_interaction_range = true``).

  **mode :** UHFr, UHFk

- ``mode.param.2Sz must be an integer or "free":`` ...

  **description :** ``2Sz`` is fractional, not finite or not a number. The program stops with
  ``trustme_interaction_range = true``, too.

  **mode :** solver base

- ``Ncond must be an integer when 2Sz is fixed:`` ...

  **description :** a fractional number of electrons (given as ``Ncond``, or as ``filling`` with
  ``Ncond_round_mode = "as-is"``) cannot be divided into the electrons of each spin. The program stops
  with ``trustme_interaction_range = true``, too.

  **mode :** UHFr, UHFk

- ``Ncond must be an integer at T = 0:`` ...

  **description :** at ``T = 0`` a whole number of states is filled. Set ``T`` greater than zero (``2Sz`` must
  then be free) or, with ``filling``, a rounding ``Ncond_round_mode`` such as ``"round"``. The program stops with
  ``trustme_interaction_range = true``, too.

  **mode :** UHFr, UHFk

- ``unknown initial_mode`` ...

  **description :** ``initial_mode`` is none of the values listed in the message.

  **mode :** UHFk

- ``2Sz must satisfy |2Sz| <= min(Ncond, Nstate - Ncond)`` ...

  **description :** with the given ``Ncond`` and ``2Sz``, the electrons of one spin are fewer than zero or exceed its states
  (a warning when ``trustme_interaction_range = true``).

  **mode :** UHFr, UHFk

- ``[file.output] values must be file names (strings); got`` ...

  **description :** an output file name is not a string. The program stops before the calculation.

  **mode :** UHFr, UHFk, RPA, FLEX

- ``mode.param.2Sz must be even(odd) when Ncond is even(odd).``

  **description :** even/odd mismatch between ``2Sz`` and ``Ncond``.

  **mode :** solver base

- ``range check for`` *type* ``failed.``

  **description :** the value of *type* is not appropriate.

  **mode :** UHFk

- ``initial_uhf: rows (``\ *i s j t*\ ``) and (``\ *i' s j' t*\ ``) give the same element G[...](d=[...]) with different values`` *v1* ``and`` *v2* ``(tolerance 1e-10)``

  **description :** two rows of ``initial_uhf`` map to the same element of the initial Green function (for example, the sites ``j`` and ``j'`` are the same after the displacement is taken modulo ``CellShape``) and their values differ by more than :math:`10^{-10}`; ``d`` is that displacement. Check that ``geometry_uhf`` and ``CellShape`` match the file, and keep one value for the element.

  **mode :** UHFk

- ``_check_cellsize failed. interaction range exceeds cell shape.``

  **description :** some of translation vectors of the interaction description do not lie within the CellShape.

  **mode :** UHFk

- ``Hermiticity check failed: |T_ba(-r)^* - T_ab(r)| =`` *val*

  **description :** Transfer term is not Hermite.

  **mode :** UHFk

- ``Parameter range check failed for param_mod.``

  **description :** the parameter value in [mode.param] is out of range.

  **mode :** solver base

- ``Parameter check failed for param_mod.``

  **description :** the parameter value in [mode.param] is inappropriate.

  **mode :** solver base

- ``Hermite check failed for`` *type*

  **description :** *type* is not Hermite.

  **mode :** UHFr

- ``Parameter check failed for info_mode.``

  **description :** the parameter value in [mode] is inappropriate.

  **mode :** solver base

- ``value not integer``

  **description :** the parameter value is not an integer.

  **mode :** RPA

- ``Lattice initialization failed: 'CellShape' not found.``

  **description :** ``CellShape`` is missing in [mode.param].

  **mode :** RPA

- ``Ncond must be greater than zero: Ncond=`` *Ncond*

  **description :** the value of ``Ncond`` is not appropriate.

  **mode :** RPA

- ``Nmat must be greater than zero: Nmat=`` *Nmat*

  **description :** the value of ``Nmat`` is not appropriate.

  **mode :** RPA

- ``RPA._find_mu: not converged. abort``

  **description :** the calculation of ``mu`` does not converge.

  **mode :** RPA

- ``SubShape is not compatible with CellShape.``

  **description :** the value of SubShape does not divide that of CellShape.

  **mode :** RPA

- ``T must be greater than or equal to zero: T=`` *T*

  **description :** the value of ``T`` is not appropriate.

  **mode :** RPA

- ``both mu and Ncond or filling are specified``

  **description :** ``mu` and ``Ncond`` or ``filling`` should not specified simultaneously.

  **mode :** RPA

- ``dimension of CellShape must be one, two, or three.``

  **description :** the dimension of ``CellShape`` is not appropriate.

  **mode :** RPA

- ``dimension of SubShape does not match with that of CellShape.``

  **description :** the dimension of ``SubShape`` is not appropriate.

  **mode :** RPA

- ``invalid CellShape.``

  **description :** the value of ``CellShape`` is not appropriate.

  **mode :** RPA

- ``invalid SubShape.``

  **description :** the value of ``SubShape`` is not appropriate.

  **mode :** RPA

- ``none of mu, Ncond, nor filling is specified``

  **description :** one of ``mu``, ``Ncond``, or ``filling`` should be specified.

  **mode :** RPA

- ``read_chi0q failed:`` *info*

  **description :** reading ``chi0q`` from file was not successful.

  **mode :** RPA

- ``round_to_int: unknown mode`` *mode*

  **description :** unsupported rounding mode is specified.

  **mode :** RPA

- ``unexpected data size`` *error*

  **description :** data size is not as expected.

  **mode :** RPA

- ``mode is not defined in [mode].``

  **description :** the ``mode`` parameter is missing in ``[mode]``.

  **mode :** RPA

- ``orbital index check failed for`` *type*

  **description :** the indices of the orbitals are inappropriate.

  **mode :** UHFk

- ``initial green function in coord space requires geometry.dat``

  **description :** ``geometry.dat`` must also be specified when the coordinate space Green's function.

  **mode :** UHFk

- ``CellShape is missing. abort``

  **description :** ``CellShape`` parameter is missing.

  **mode :** UHFk

- ``Ncond or Nelec is missing. abort``

  **description :** ``Ncond`` or ``Nelec`` parameter is missing.

  **mode :** UHFk

- ``SubShape is not compatible with CellShape. abort``

  **description :** the value of ``SubShape`` does not divide that of ``CellShape``.

  **mode :** UHFk

- ``_check_orbital_index failed. invalid orbital index found in interaction definitions.``

  **description :** the indices of the orbitals in interaction definition files are inappropriate.

  **mode :** UHFk

- ``_save_greenone: onebodyg_uhf and geometry_uhf are required``

  **description :** ``onebodyg_uhf`` and ``geometry_uhf`` are not provided.

  **mode :** UHFk

- ``find mu: not converged. abort``

  **description :** the calculation of ``mu`` does not converge.

  **mode :** UHFk

- ``range check failed for Initial``

  **description :** the values of ``Initial`` are inappropriate.

  **mode :** UHFr

- ``OneBodyG is required to output green function.``

  **description :** ``OneBodyG`` is missing for the output of Green's function.

  **mode :** UHFr

- ``hermite check failed for Initial``

  **description :** ``Initial`` is not Hermite.

  **mode :** UHFr

- ``Range check failed for Transfer``

  **description :** the indices of ``Transfer`` definition file are out of range.

  **mode :** UHFr

- ``Range check failed for`` *type*

  **description :** the indices of *type* definition file are out of range.

  **mode :** UHFr

- ``parameter range check failed.``

  **description :** the value of the parameter is not appropriate.

  **mode :** UHFr

- ``mode is incorrect: mode=`` *mode*

  **description :** ``mode`` parameter is not appropriate.

  **mode :** all (exit status 1)

- ``mode.param.`` *key* ``must be greater than`` *value*

  **description :** the value of parameter *key* in [mode.param] is inappropriate.

  **mode :** solver base [warning]

- ``"mode.param.`` *key* ``must be smaller than`` *value*

  **description :** the value of parameter *key* is [mode.param] is inappropriate.

  **mode :** solver base [warning]

- ``mode.param.`` *key* ``is not defined.``

  **description :** parameter *key* is not found in [mode.param].

  **mode :** solver base [warning]

- ``mode.`` *key* ``in mode section is incorrect:`` *values*

  **description :** ``mode`` parameter in ``[mode]`` section is not valid.

  **mode :** solver base [warning]

- ``mode.`` *key* ``is not defined.``

  **description :** ``mode`` parameter is not found in ``[mode]`` section.

  **mode :** solver base [warning]

- ``TRUST-ME mode enabled. parameter checks are relaxed``

  **description :** ``TRUST-ME`` mode is enabled. the parameter checks will be omitted.

  **mode :** solver base [warning]

- ``value not integer``

  **description :** the specified value is not an integer.

  **mode :** RPA [warning]

- ``mode is incorrect: mode=`` *mode*

  **description :** ``mode`` parameter is not valid.

  **mode :** RPA (``hwave.solver.rpa``, exit status 1)

- ``2Sz-fixed mode: the interaction term(s)`` *terms* ``do not conserve S_z and are ignored under a fixed 2Sz`` ...

  **description :** with ``2Sz`` fixed, the interaction terms *terms* (``PairLift``) contribute only spin-off-diagonal elements of the mean-field Hamiltonian, which the spin-block structure removes; the run continues without them. Omit ``2Sz`` (or set ``2Sz = "free"``) to include them.

  **mode :** UHFk [warning]

- ``FATAL: 2Sz=`` *value* ``. 2Sz should be even for calculating fij``

  **description :** ``2Sz`` must be an even number for the calculation of :math:`f_{ij}`.

  **mode :** UHFr [warning]

- ``FATAL: Ne=`` *value* ``. Ne should be even for calculating fij``

  **description :** ``Ne`` must be an even number for the calculation of :math:`f_{ij}`.

  **mode :** UHFr [warning]

- ``NOT IMPLEMENTED: Sz even and Sz != 0: this case will be implemented in near future``

  **description :** the calculation of :math:`f_{ij}` is not yet supported when ``Sz`` is an even number except zero.

  **mode :** UHFr [warning]

- ``key`` *key* ``is wrong!``

  **description :** the keyword *key* is invalid.

  **mode :** UHFr [warning]

- ``UHFr calculation is failed: rest=`` *residue* ``, eps=`` *eps*

  **description :** the calculation of UHFr does not converge.

  **mode :** UHFr [warning]


- ``dynamic Eliashberg grid mismatch: nmat differs``

  **description :** the Matsubara-frequency count (``Nmat``) stored in a FLEX
  output file (``chiq_s.npz`` / ``chiq_c.npz`` / ``green.npz``) differs from the
  ``[mode.param] Nmat`` of the current run. Regenerate the FLEX output with the
  matching ``Nmat`` or set ``Nmat`` to the stored value.

  **mode :** RPA (hwave_sc, dynamic Eliashberg) [error]

- ``[file.input.interaction] unknown key(s):`` *keys*

  **description :** a key of the table is not a k-space key (the message lists
  the valid ones). Correct its spelling; the case is ignored.

  **mode :** RPA (hwave_sc) [error]

- ``[eliashberg]`` *key* ``is given more than once with different spellings (``\ *spellings*\ ``); keys are case-insensitive.``

  **description :** the ``[eliashberg]`` table writes one key twice in
  different case. Keep one of them. ``hwave_tsweep`` and the in-process
  pairing of FLEX (``longitudinal_bond_pairing``) refuse such a table too. In
  spin-orbital mode ``hwave_sc`` uses the last one instead.

  **mode :** RPA (hwave_sc), FLEX [error]

- ``Configuration keys to correct for hwave_sc:`` *messages*

  **description :** the listed keys of ``[eliashberg]``, ``[mode]`` or
  ``[mode.param]`` have an unknown name, are in the wrong section, or (keys
  of ``[mode.param]``) are written in a case that ``hwave_sc`` does not look
  up. Correct them.

  **mode :** RPA (hwave_sc) [warning]
