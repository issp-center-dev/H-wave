.. highlight:: none

Interaction definition files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The interaction definition files describe the coefficients
:math:`T_{\alpha\beta}(r_{ij})`, :math:`J_{\alpha\beta}(r_{ij})`, :math:`V_{\alpha\beta}(r_{ij})`, or :math:`U_{\alpha}`
of the one-body and two-body Hamiltonian denoted by the following expressions. 
They are given in Wannier90(-like) format.
It is noted that the generalized two-body interaction term (InterAll) is not supported
in the wave-number space UHF.
    
    **Transfer**:
      :math:`\sum_{ij\alpha\beta\sigma} T_{\alpha\beta}(r_{ij})\,c_{i\alpha\sigma}^{\dagger}c_{j\beta\sigma}^{\phantom{\dagger}}`
    **CoulombIntra**:
      :math:`\sum_{i\alpha} U_\alpha\,n_ {i\alpha\uparrow} n_{i\alpha\downarrow}, \quad (n_{i\alpha\sigma}=c_{i\alpha\sigma}^{\dagger}c_{i\alpha\sigma}^{\phantom{\dagger}})`
    **CoulombInter**:
      :math:`\frac{1}{2}\sum_{ij\alpha\beta} V_{\alpha\beta}(r_{ij})\,n_{i\alpha} n_{j\beta}, \quad (n_{i\alpha}=n_{i\alpha\uparrow}+n_{i\alpha\downarrow})`
    **Coulomb**:
      A combined form of CoulombIntra and CoulombInter (intended for RESPACK ``zvo_ur.dat``). The on-site same-orbital components (:math:`r=0` and :math:`\alpha=\beta`) are read as CoulombIntra and the rest as CoulombInter; this is equivalent to specifying CoulombIntra and CoulombInter separately.
    **Hund**:
      :math:`-\frac{1}{2}\sum_{ij\alpha\beta} J_{\alpha\beta}^{\rm Hund}(r_{ij}) \left( n_{i\alpha\uparrow} n_{j\beta\uparrow} + n_{i\alpha\downarrow} n_{j\beta\downarrow} \right)`
    **Ising**:
      :math:`\frac{1}{2}\sum_{ij\alpha\beta} J_{\alpha\beta}^{\rm Ising}(r_{ij}) (n_{i\alpha\uparrow} - n_{i\alpha\downarrow})(n_{j\beta\uparrow} - n_{j\beta\downarrow})`
    **PairHop**:
      :math:`\frac{1}{2}\sum_{ij\alpha\beta} \left[ J_{\alpha\beta}^{\rm PH}(r_{ij})\,c_{i\alpha\uparrow}^{\dagger} c_{j\beta\uparrow}^{\phantom{\dagger}} c_{i\alpha\downarrow}^{\dagger} c_{j\beta\downarrow}^{\phantom{\dagger}} + \textit{h.c.} \right]`
    **Exchange**:
      :math:`\sum_{ij\alpha\beta} J_{\alpha\beta}^{\rm Ex}(r_{ij})\,c_{i\alpha\uparrow}^\dagger c_{j\beta\uparrow}^{\phantom{\dagger}} c_{j\beta\downarrow}^\dagger c_{i\alpha\downarrow}^{\phantom{\dagger}}`
    **PairLift**:
      :math:`\frac{1}{2}\sum_{ij\alpha\beta} \left[ J_{\alpha\beta}^{\rm PairLift}(r_{ij})\,c_{i\alpha\uparrow}^{\dagger} c_{i\alpha\downarrow}^{\phantom{\dagger}} c_{j\beta\uparrow}^{\dagger} c_{j\beta\downarrow}^{\phantom{\dagger}} + \textit{h.c.} \right]`

.. note::

   Some of the expressions above were corrected to match what the solvers
   have always implemented; **no input file needs to be changed**, and no
   numerical result changes.

   - **Factor 1/2** (CoulombInter, Hund, Ising, PairHop, PairLift): the
     sums run over every ordered pair, i.e. over every declared row. Each
     row :math:`(R, \alpha, \beta)` with value :math:`X` must be
     accompanied by its partner :math:`(-R, \beta, \alpha)` with value
     :math:`X^{*}` (see below), and the two describe the same bond. For
     these types the partner row gives the same term as the row itself
     (for PairHop and PairLift, the same Hermitian-completed bracket), so
     each row carries half of it: a bond declared as a CoulombInter pair
     with value :math:`V` contributes :math:`V n_{i\alpha} n_{j\beta}`
     once. This is the convention of RESPACK ``zvo_ur.dat``, which lists
     both orientations of every bond. The factor was missing from earlier
     editions of this page. **Exchange** needs no factor: its summand has
     no explicit ``h.c.``, and the partner row supplies the Hermitian
     conjugate of the row's term, so the sum as written gives the bond
     term once.

   - **Hund**: the implemented convention carries a MINUS sign, as written
     above. A ferromagnetic (same-spin attractive) Hund coupling is
     therefore declared with a POSITIVE coefficient
     :math:`J^{\rm Hund}_{\alpha\beta}(r_{ij})`.
   - **PairLift**: each declared row enters together with its Hermitian
     conjugate, exactly as ``PairHop`` does; the ``+ h.c.`` above was
     missing from earlier editions of this page.

.. _uhfk_interaction_orientation:

.. note::

   **Convention.** In every expression above :math:`r_{ij} = R_j - R_i`: a row
   ``[rx] [ry] [rz] [alpha] [beta] ...`` places the orbital ``[alpha]`` in the
   original cell and ``[beta]`` in the cell displaced by
   :math:`\vec{r} = (r_x, r_y, r_z)`, for the one-body and the two-body files
   alike.

   **Correction of the bond placement (issue #232).** A two-body row and a
   one-body row with the same ``(R, a, b)`` act on the same bond, as the
   Wannier90 ``hr.dat`` and RESPACK ``zvo_*r.dat`` formats define them.
   Earlier versions did not do this everywhere: the RPA solver (released
   versions up to and including v1.0.1 among them), the FLEX vertex
   (including ``flex_second_order = "local"`` and the bond-resolved
   channels) and the Eliashberg vertices put an off-site two-body row on
   the bond OPPOSITE its one-body row. The released ``UHFk`` placed it
   correctly (development versions between issues #193 and #232, which
   were never part of a release, had moved it, and the Hartree-Fock term
   of ``FLEX``, to the opposite bond as well). From the first release that
   includes issue #232, all solvers follow the convention above. Results
   change only for off-site rows that are not symmetric under
   :math:`R \to -R` (:math:`X_{ab}(R) \neq X_{ab}(-R)`), the generic case
   of multi-orbital RESPACK input: a bond between two different orbitals
   :math:`a \neq b` is declared as :math:`X_{ab}(R)` together with its
   partner :math:`X_{ba}(-R)`, and :math:`X_{ab}(-R)` -- the same pair of
   orbitals on the mirrored bond -- is in general a different number;
   every on-site interaction, every real single-orbital input and every
   table with :math:`X_{ab}(R) = X_{ab}(-R)` is unaffected
   (a complex off-site ``PairHop`` is affected even with a single orbital,
   because its coefficient at :math:`-R` is the complex conjugate).
   **No input file needs to be changed.**

   **Reproducing earlier results.** An earlier RPA, FLEX-vertex or
   Eliashberg result is reproduced by negating the displacement of every
   off-site two-body row (``[rx] [ry] [rz]`` -> ``[-rx] [-ry] [-rz]``; not
   the one-body rows such as ``Transfer``, not the on-site rows, and
   without swapping the orbital indices, which is wrong for complex
   couplings) -- that negated file describes the Hamiltonian those versions
   actually solved. The exception is the bond-resolved pairing kernel
   (``longitudinal_bond_pairing`` and the dynamic bond path of
   ``hwave_sc``): with more than one orbital it also coupled the gap to the
   bond channels with a wrong pair geometry, corrected at the same time, so
   multi-orbital results of that kernel can change even for an off-site
   table that is symmetric under :math:`R \to -R`, and cannot be
   reproduced from a modified file. Released ``UHFk`` results are
   unchanged. An earlier
   ``FLEX`` run with ``flex_hartree_fock = true`` evaluated the mean-field
   term and the vertices on different bonds and cannot be reproduced with
   a single file. Keep such reproduction runs in a separate directory:
   their outputs carry the current version stamps although they describe
   the old Hamiltonian. FLEX susceptibility, self-energy and Green-function
   files now carry ``sc_vertex_version = 3`` and the dynamic bond archive
   ``bond_archive_schema = 3``; the Eliashberg solvers and a FLEX
   ``sigma_init`` seed refuse an older file when the interaction declares
   an off-site row that is not symmetric under :math:`R \to -R`, so
   regenerate those files by re-running FLEX. Remove any workaround added
   for the old placement, and restart affected self-consistent runs from
   scratch rather than from earlier seeds.


An example of the file is shown below.

::

   wannier90 format for vmcdry.out or HPhi -sdry
       10
      245
    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1
    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1
   ...
    1    1    1    1    1
   -3   -3   -2    1    1  -0.0000269645  -0.0000000000
   -3   -3   -2    1    2  -0.0000071722  -0.0000018600
   -3   -3   -2    1    3  -0.0000083990   0.0000010972
   -3   -3   -2    1    4  -0.0000000990   0.0000000427
   -3   -3   -2    1    5  -0.0000018628  -0.0000003609
   -3   -3   -2    1    6  -0.0000129504  -0.0000014047
   -3   -3   -2    1    7  -0.0000189169   0.0000024697
   -3   -3   -2    1    8   0.0000238115   0.0000014316
   -3   -3   -2    1    9   0.0000036708  -0.0000003266
   -3   -3   -2    1   10   0.0000361752   0.0000003247
   -3   -3   -2    2    1  -0.0000071722   0.0000018600
   -3   -3   -2    2    2   0.0000105028  -0.0000000000
   ...


File format
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

-  Line 1: Header. Any text is accepted, but in the Transfer file the token ``w90spin/1`` selects the
   spin-resolved 9-column format described below.

-  Line 2: ``[Norbit]``

-  Line 3: ``[Npts]``

-  Lines 4 - :math:`\lceil N_\text{pts} / 15 \rceil + 3`:

      ``[n1] [n2] ...``

-  Line :math:`\lceil N_\text{pts} / 15 \rceil + 4` onwards:

      ``[rx] [ry] [rz] [alpha] [beta]  [J.real] [J.imag]``

Parameters
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

-  ``[Norbit]``

   **Type :**
   Integer

   **Description :**
   This parameter specifies the number of orbitals :math:`N_\text{orbit}` in a unit cell.

-  ``[Npts]``

   **Type :**
   Integer

   **Description :**
   This parameter specifies the number of cells in a rectangular cuboid
   that accommodates entire translation vectors.

-  ``[n1]``, ``[n2]``, ...

   **Type :**
   Integer

   **Description :**
   These parameters specify the multiplicity (degeneracy) of the cells, usually 1,
   with 15 points in a line. The coefficients of a cell are divided by its multiplicity, as in the
   Wannier90 convention: the *i*-th value belongs to the *i*-th different translation
   vector in the order of appearance in the file.
   If any value differs from 1, the file must list all the declared translation vectors.

-  ``[rx]``, ``[ry]``, ``[rz]``

   **Type :**
   Integer

   **Description :**
   These parameters specify the translation vector.
   
-  ``[alpha]``, ``[beta]``

   **Type :**
   Integer

   **Description :**
   These parameters specify the indices of the orbitals.
   ``[alpha]`` corresponds to the orbital :math:`\alpha` in the original cell,
   and ``[beta]`` corresponds to the orbital :math:`\beta` in the cell displaced
   by :math:`\vec{r}`.

-  ``[J.real]``, ``[J.imag]``

   **Type :**
   Float

   **Description :**
   These parameters specify the real and imaginary parts of the coefficient
   :math:`J_{\alpha\beta}(\vec{r})`.


Usage rules
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

-  Header cannot be omitted.

-  Every coefficient row has exactly seven columns, ``[r_x] [r_y] [r_z] [alpha] [beta] [J.real] [J.imag]``. **Release note:** earlier releases ignored any tokens after the seventh column (a trailing comment, for example); such a row is now an error that names the file and the line. Remove the extra tokens.

-  The unspecified elements of the coefficient matrix are assumed to be zero. Note that a declared entry whose Hermitian partner :math:`X_{ba}(-R)` is unspecified is rejected at read time (as of version 2.0): both directions of a coupling must be declared.

-  **Complex coefficients.** Only Transfer and PairHop may carry a complex coefficient. UHFk stops with an error, in normal and spin-orbital mode, on a complex coefficient in CoulombInter, Hund, Ising, Exchange, PairLift or an off-diagonal row of Coulomb, and the message names the interaction type, the entry (:math:`R` and the 1-based orbitals) and the file. A coefficient with :math:`|\mathrm{Im}\,X| \le 10^{-10} + 10^{-8}|X|` counts as real. (CoulombIntra and the diagonal rows of Coulomb must be real in any case; see the note on Hermitian closure below.) **Release note:** earlier releases accepted such a coefficient without an error or warning and built a Hartree-Fock potential that is not Hermitian.

-  The translation vectors need to be enclosed within the CellShape. If the range of ``r_x``, ``r_y``, or ``r_z`` exceeds the extent of ``x``, ``y``, or ``z`` dimension of CellShape, the program terminates with an error.

-  When ``mode.enable_spin_orbital`` is set to ``true``, the orbital indices of Transfer term are interpreted as the extended orbital indices including spin degree of freedom that ranges from 1 to :math:`2 N_\text{orbital}` (the geometry ``Norbit``, which in this mode is the spin-orbital count). The spin is the inner (interleaved) index: the odd indices (1, 3, 5, …) correspond to spin-up of each orbital, and the even indices (2, 4, 6, …) correspond to spin-down (for the orbital :math:`\alpha` starting from 0 and the spin :math:`s` with 0 for up and 1 for down, the file index starting from 1 is :math:`2\alpha + s + 1`). The manual of version 1.0.x described the spin-block order instead; a file written that way must be renumbered (the rule is given in :ref:`the RPA page <rpa_so_index_migration>`). Otherwise, only the entries with the orbital indices from 1 to :math:`N_\text{orbital}` are taken into account. The ignored entries are reported in one warning, with their count, when the solver is set up (**release note:** earlier releases warned without a count when the calculation started).

-  **Non-finite coefficients.** A Transfer coefficient that is not finite (``nan`` or ``inf``) is refused when the file is read, in every solver; the error names the file, :math:`R` and the 1-based orbitals, and the value.

-  In spin-orbital mode the interaction terms (CoulombIntra, CoulombInter, Coulomb, Hund, Ising, Exchange, PairLift, PairHop) are also supported, handled via a virtual spin decomposition. The doubled ``2α+s+1`` index convention applies to the Transfer file only. Interaction definition files use physical-orbital indices (1 .. :math:`N_\text{orbital}`, i.e. half the geometry ``Norbit``).

-  **Spin-resolved (9-column) format.** The Transfer file alone may also carry spin-dependent one-body terms with the spins as separate columns (the format StdFace writes). Line 1, the comment line, contains the token ``w90spin/1``, and every body row has the nine columns ``Rx Ry Rz a b s t Re Im``: ``a``, ``b`` are 1-based **physical** orbital indices (1 .. :math:`N_\text{orbital}`; the geometry ``Norbit`` and the interaction definition files keep their physical indices), ``s``, ``t`` are 0-based spins (0: up, 1: down), and the coefficient is :math:`T_{as,bt}(R)`. Line 2 of the file is the number of **physical** orbitals and must equal the geometry ``Norbit``; the rows are indexed with it, so a different value (for example the doubled spin-orbital count) is an error. A 7-column row is the :math:`s = t`, spin-independent special case of this form. The format is decided by the line-1 marker and the column count is a consistency check: a 9-column file without the marker, a 7-column file with it, mixed 7- and 9-column rows, ``s`` or ``t`` other than 0 and 1, a degeneracy other than 1, the format in an interaction definition file or in Extern, and its combination with ``mode.enable_spin_orbital = true`` are all errors. Whether a fixed ``2Sz`` is allowed is decided from the one-body matrix structure: without spin-off-diagonal (:math:`s \ne t`) entries ``2Sz`` may be set (a Zeeman-like spin-asymmetric diagonal is fine); with a spin-flip entry, setting ``2Sz`` is an error. UHFk, RPA and FLEX consume this format (hwave_sc refuses it with an explicit error); see the RPA interaction-file page for how RPA / FLEX treat it.

   Example: two physical orbitals with a spin-independent hopping between them and an on-site spin flip between orbital 1 (up) and orbital 2 (down), all at :math:`R = 0`. Line 2 is ``2``, the physical orbital count; line 3 is the number of R-points and line 4 their degeneracies, all 1.

   .. code-block:: none

      Transfer, spin-resolved w90spin/1
      2
      1
          1
       0  0  0  1  2  0  0  -0.500000   0.000000
       0  0  0  2  1  0  0  -0.500000   0.000000
       0  0  0  1  2  1  1  -0.500000   0.000000
       0  0  0  2  1  1  1  -0.500000   0.000000
       0  0  0  1  2  0  1   0.000000   0.100000
       0  0  0  2  1  1  0   0.000000  -0.100000

.. note::

   Convention history of the Ising term. (1) Older versions of this
   page defined it as :math:`J S^z S^z` with
   :math:`S^z = (n_\uparrow - n_\downarrow)/2`, and the UHFk solver
   followed that definition (an effective factor 1/4 relative to the
   form above). (2) The RPA/FLEX solvers always read the file in the
   density-difference form above, which is also the operator their
   vertex content was adjudicated against by exact diagonalization.
   (3) The shared convention is now the density-difference form for
   every Wannier90-like k-space solver and page (UHFr's real-space
   reader keeps its own S^z convention); UHFk results computed with older versions
   correspond to a coupling four times smaller than the same file
   gives now.

.. note::

   The two-body declaration files (Coulomb, CoulombIntra,
   CoulombInter, Hund, Exchange, Ising, PairLift, PairHop) must be
   Hermitian-closed:
   each entry :math:`X_{ab}(R)` must be accompanied by its partner
   :math:`X_{ba}(-R) = X_{ab}(R)^{*}`. A missing or disagreeing partner
   is rejected at read time. CoulombIntra additionally requires on-site
   same-orbital entries with finite real values, and CoulombInter refuses
   a nonzero on-site row of an orbital with itself (:math:`R = 0`,
   :math:`a = b`). Each declared row carries half of :math:`V n n`, so such
   a row is the Hubbard term :math:`U = V` plus a one-body level shift
   :math:`V/2`: declare :math:`U = V` in CoulombIntra and add :math:`V/2` to
   the orbital's on-site energy in the Transfer file (or absorb it in the
   chemical potential). (This applies to the wannier90-like
   k-space format read here; the separate UHFr real-space reader keeps
   its own conventions.)
