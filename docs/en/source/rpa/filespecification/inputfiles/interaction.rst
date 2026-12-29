.. highlight:: none

Interaction definition files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The interaction definition files describe the coefficients
:math:`T_{\alpha\beta}(r_{ij})`, :math:`J_{\alpha\beta}(r_{ij})`, :math:`V_{\alpha\beta}(r_{ij})`, or :math:`U_{\alpha}`
of the one-body and two-body Hamiltonian denoted by the following expressions. 
They are given in Wannier90(-like) format.
It is noted that the generalized two-body interaction term (InterAll) is not supported
in the random phase approximation.
    
    **Transfer**:
      :math:`\sum_{ij\alpha\beta\sigma} T_{\alpha\beta}(r_{ij})\,c_{i\alpha\sigma}^{\dagger}c_{j\beta\sigma}^{\phantom{\dagger}}`
    **Extern**:
      :math:`\sum_{ij\alpha\beta\sigma_1\sigma_2} H_{\alpha\beta}(r_{ij})\,\sigma^z_{\sigma_1\sigma_2}\,c_{i\alpha\sigma_1}^{\dagger}c_{j\beta\sigma_2}^{\phantom{\dagger}}, \quad \sigma^z = \text{diag}(1,-1)`
    **CoulombIntra**:
      :math:`\sum_{i\alpha} U_\alpha\,n_ {i\alpha\uparrow} n_{i\alpha\downarrow}, \quad n_{i\alpha\sigma}=c_{i\alpha\sigma}^{\dagger}c_{i\alpha\sigma}^{\phantom{\dagger}}`
    **CoulombInter**:
      :math:`\frac{1}{2}\sum_{ij\alpha\beta} V_{\alpha\beta}(r_{ij})\,n_{i\alpha} n_{j\beta}, \quad n_{i\alpha}=n_{i\alpha\uparrow}+n_{i\alpha\downarrow}`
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

.. _rpa_interaction_orientation:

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
   Values other than 1 are not allowed in a ``Transfer`` file in the 9-column format.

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

-  The unspecified elements of the coefficient matrix are assumed to be zero. Note that a declared entry whose Hermitian partner :math:`X_{ba}(-R)` is unspecified is rejected at read time (as of version 2.0): both directions of a coupling must be declared. A nonzero on-site CoulombInter row of an orbital with itself (:math:`R = 0`, :math:`\alpha = \beta`) is also rejected: each declared row carries half of :math:`V n n`, so such a row is the Hubbard term :math:`U = V` plus a one-body level shift :math:`V/2`; declare :math:`U = V` in CoulombIntra and add :math:`V/2` to the orbital's on-site energy in the Transfer file (or absorb it in the chemical potential).

-  The translation vectors need to be enclosed within the CellShape. RPA and FLEX do not check this for the Transfer and Extern rows: a row whose translation reaches or exceeds the cell size :math:`L_i` of CellShape (:math:`r_i \ge L_i` or :math:`r_i < -L_i`) is taken modulo CellShape, i.e. added to its periodic image, without a message. **Release note:** such a row used to stop the one-body set-up of RPA / FLEX with an ``IndexError``.

-  When ``mode.enable_spin_orbital`` is set to ``true``, the orbital indices of the
   Transfer term use the interleaved spin-orbital convention and range from 1 to
   :math:`2 N_\text{orbital}`.  The combined index is :math:`2\alpha + s + 1`
   (1-based), where :math:`\alpha = 0, \ldots, N_\text{orbital}-1` is the
   physical-orbital index and :math:`s \in \{0,1\}` is the spin index.
   Otherwise, only the entries with the orbital indices from 1 to
   :math:`N_\text{orbital}` are taken into account.
   Extern uses physical orbital indices (1 to :math:`N_\text{orbital}`) in
   every mode. With ``mode.enable_spin_orbital = false``, the ignored
   entries of Transfer are reported with one warning per file, with their
   number (**release note:** earlier releases skipped them without a
   message).

   .. _rpa_so_index_migration:

   .. warning::

      **Migration of RPA spin-orbital input from 1.0.x.** Two things changed, and
      both files must be updated:

      (1) ``geom.dat``: ``Norbit`` is now the spin-orbital count
          (= 2 × physical orbitals). Double it, and give one Wannier-center line
          for each spin orbital.
      (2) Transfer file: the order of the orbital indices changed. Version 1.0.x
          used the spin-block order (:math:`1, \ldots, N_\text{orbital}` for spin
          up and :math:`N_\text{orbital}+1, \ldots, 2N_\text{orbital}` for spin
          down). Renumber both orbital indices of every row: an old index
          :math:`i` stands for :math:`\alpha = (i-1) \bmod N_\text{orbital}` and
          :math:`s = \lfloor (i-1)/N_\text{orbital} \rfloor`, and the new index is
          :math:`2\alpha + s + 1`. For two orbitals, the old indices 1, 2, 3, 4
          become 1, 3, 2, 4. With one orbital nothing changes.

      A file with two or more orbitals in which only ``Norbit`` was doubled is read
      **without a warning** and describes a different model. The other interaction
      files keep the physical orbital indices, and the order of the axes of
      ``chi0q`` and ``chiq`` is the same as in 1.0.x (spin-block). The values of
      ``chiq`` can still differ from 1.0.x, because the vertex now includes the
      on-site exchange (see ``spinful_vertex_exchange`` in
      :doc:`../config/index_config`).

-  **Non-finite coefficients.** A Transfer or Extern coefficient that is not finite (``nan`` or ``inf``) is refused when the file is read, in every solver (RPA, FLEX, ``hwave_sc``); the error names the file, :math:`R` and the 1-based orbitals, and the value. The same Transfer check is made by UHFk and UHFr, and by the ``--bare-transfer`` file of ``hwave_sigma_split``.

-  **Extern checks (every mode).** Without ``mode.enable_spin_orbital`` as well as with it, an Extern row whose orbital index lies outside 1 to :math:`N_\text{orbital}` is refused, and so is an Extern file whose header (line 2) declares an orbital count other than :math:`N_\text{orbital}`. The message names the file and the offending index and the valid range, or, for the header, the header's orbital count and :math:`N_\text{orbital}`. The Extern table must also be Hermitian, :math:`H_{ab}(R) = H_{ba}(-R)^*`, with :math:`R` evaluated modulo CellShape, to within :math:`10^{-8}` times its largest absolute entry (absolute floor :math:`10^{-12}`); otherwise it is refused, naming the file and the first offending :math:`(R, a, b)` (reported modulo CellShape) with both values. These checks run when the file is read, whatever ``coeff_extern`` is. A Python caller that builds the RPA or FLEX solver from an Extern table instead of a file (a table without ``source_files``) gets the checks of the coefficients, the orbital indices and Hermiticity; there is no header to compare, so an orbital count meant by the caller but different from :math:`N_\text{orbital}` is not detected. **Release note:** without ``mode.enable_spin_orbital``, earlier releases dropped out-of-range Extern rows with a warning and did not compare the header's orbital count with :math:`N_\text{orbital}`; earlier releases also did not check the Hermiticity of the Extern table in any mode.

-  **Complex coefficients in spin-orbital mode.** With
   ``mode.enable_spin_orbital = true`` every solver (RPA, FLEX and
   ``hwave_sc``) refuses a nonzero ``[J.imag]`` (``[V.imag]``) on a
   ``CoulombInter``, ``Hund``, ``Ising``, ``Exchange`` or ``PairLift`` row,
   before any calculation. The test is
   :math:`|\mathrm{Im}\,X| > 10^{-10} + 10^{-8}|X|` on the coefficient as
   read. In H-wave's declaration convention a row and its partner
   :math:`(-R, \beta, \alpha)` multiply the same operator, so the imaginary
   part has no operator content and was silently folded before; the message
   reads ``<type> coefficient at R=... orbitals (a, b) has an imaginary part
   (...)`` and asks to remove it. For ``Exchange`` the partner multiplies the
   Hermitian conjugate, so an imaginary part would be a
   Dzyaloshinskii-Moriya-type term; that extension is tracked in issue #302.
   Only ``PairHop`` carries a physical complex phase and is accepted with an
   imaginary part.

-  **Complex coefficients without spin-orbital mode.** Without
   ``mode.enable_spin_orbital``, a complex coefficient on a ``CoulombInter``,
   ``Hund``, ``Ising``, ``Exchange`` or ``PairLift`` row, or on an
   off-diagonal row of ``Coulomb``, is refused (with the test above) where a
   Hartree-Fock potential is built from it: by RPA when a ``green_init``
   file is given (its band is T + Hartree + Fock of that Green function),
   and by FLEX with ``flex_hartree_fock = true``. The message names the
   interaction type, the entry (:math:`R` and the 1-based orbitals) and the
   file. Elsewhere the RPA and FLEX vertex reads only the real part of such
   a coefficient, as before. **Release note:** earlier releases accepted
   these coefficients on those two routes without an error or warning.

-  **Spin-resolved (9-column) Transfer.** A Transfer file whose line 1 contains
   ``w90spin/1`` and whose rows are ``Rx Ry Rz a b s t Re Im`` (``a``, ``b``
   1-based physical orbitals, ``s``, ``t`` 0-based spins) is accepted as well
   (the format rules and an example are on the UHFk interaction-file page).
   Line 2 of the file is the number of physical orbitals and must equal the
   geometry ``norb``; the geometry and the interaction definition files keep
   their physical indices, and combining the format with
   ``mode.enable_spin_orbital = true`` is an error. Every row needs its
   Hermitian partner, :math:`T_{as,bt}(R) = T_{bt,as}(-R)^*`; a missing or
   non-conjugate partner is refused.

   RPA holds the one-body term as a
   :math:`2N_\text{orbital} \times 2N_\text{orbital}` matrix in spin-block
   order and judges its spin structure from the matrix: spin-independent
   -> spin-free (the result of the 7-column file, except that the spin-flip
   pair slots of a ``general`` ``chiq`` are computed as well, see
   :ref:`rpa_which_array`), spin-diagonal but
   asymmetric -> spin-diag, with spin-off-diagonal (:math:`s \ne t`)
   entries -> spinful. ``calc_scheme = "auto"`` applies the same rule as for
   a 7-column file and spin-orbital mode: an inter-orbital hopping or a spin
   flip promotes to general.

   FLEX judges the matrix as well. A Transfer that does not depend on spin
   (up-up and down-down blocks identical value for value, no spin flip) is
   read as the
   equivalent 7-column file, so every scheme and option behaves as for that
   file, ``calc_scheme = "auto"`` included. A Transfer that depends on spin
   (different up-up and down-down blocks, or a spin flip) takes the spinful route of
   spin-orbital mode, with the same conditions: ``calc_scheme = "general"``
   with ``flex_hartree_fock = true``, on-site and in-cell interactions only,
   no ``longitudinal_bond_channels``. For such a Transfer, and in
   spin-orbital mode, FLEX's ``calc_scheme = "auto"`` resolves to
   ``"general"``.

   Extern stays in physical orbital indices and enters as
   :math:`h\sigma^z`, added to whatever spin dependence the Transfer file
   already carries. hwave_sc does not accept this format yet. The chi0q /
   chiq that RPA computes from this format, and FLEX from a spin-dependent
   one, carry a ``spin_resolved = True`` marker, and a ``chi0q_init`` cannot
   be shared between a 7-column run, a 9-column run and a spin-orbital run:
   a file from another kind of run is refused (a spin-free model with 2N
   orbitals has the same array shape). A spin-independent Transfer read by
   FLEX counts as a 7-column run: it shares ``chi0q_init`` with 7-column
   runs, not with RPA on the same 9-column file.

-  **Extern in spin-orbital mode.** With ``mode.enable_spin_orbital = true``
   the Extern file keeps the **physical** orbital indices: an
   :math:`N_\text{orbital} \times N_\text{orbital}` matrix per :math:`R`,
   indices from 1 to :math:`N_\text{orbital}` (half the geometry ``norb``),
   and line 2 of the header is :math:`N_\text{orbital}`. It does **not** use
   the :math:`1, \ldots, 2 N_\text{orbital}` spin-orbital indices of the
   Transfer file. An index outside :math:`1, \ldots, N_\text{orbital}`, or a
   header that declares another orbital count, is rejected with an error
   (the solver does not drop such rows).

   The spin dependence comes from :math:`\sigma^z`. Let
   :math:`\alpha = 0, \ldots, N_\text{orbital}-1` be the physical-orbital
   index of the previous item (Extern file index :math:`\alpha + 1`). An entry
   :math:`H_{\alpha\alpha}(0) = h`, scaled by ``coeff_extern``, shifts the
   up-spin level of orbital :math:`\alpha` by :math:`+h` and the down-spin
   level by :math:`-h`. For :math:`h > 0` the down spin is therefore
   favoured: at fixed filling its occupation grows and :math:`S^z` becomes
   negative.

   The same field can be written into the Transfer file instead, as on-site
   entries :math:`+h` on index :math:`2\alpha + 1` and :math:`-h` on index
   :math:`2\alpha + 2` (1-based Transfer file indices, :math:`\alpha` 0-based as above). Use one route, not both: the two fields add.

   ``coeff_extern`` defaults to 0.0, so an Extern file has no effect until
   ``[mode.param] coeff_extern`` is set (e.g. to 1.0).
