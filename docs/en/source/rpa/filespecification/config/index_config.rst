.. highlight:: none

.. _Ch:Config_rpa:

Parameter files
--------------------------------

The parameter file specifies calculation conditions and parameters for H-wave
in TOML format. It is composed of the following sections.

#. ``mode`` section for specifying calculation conditions,

#. ``log`` section for setting standard outputs (used by UHFr and UHFk only),

#. ``file`` section for setting file paths: It contains ``input`` and ``output`` subsections.

The Eliashberg solver ``hwave_sc`` and the temperature sweep ``hwave_tsweep``
read the same file and use two further sections, ``eliashberg`` and
``continuation``. FLEX also reads ``eliashberg`` when it solves the pairing
problem itself (``longitudinal_bond_pairing``).

An example of the file is shown below:

.. literalinclude:: ../../sample/input.toml


File format
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
TOML format


Parameters
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``mode`` section
================================

Only the keys ``mode``, ``calc_scheme``, ``calc_type``,
``enable_spin_orbital`` and ``flag_fock`` (those the chosen solver supports,
see below) are written in the ``mode`` table itself, with exactly this
spelling and case; every other solver parameter goes in ``mode.param``.
``hwave`` stops with an error when ``mode`` contains any other key or a
differently cased one, and when ``mode.param`` contains one of these keys (in
any case) or a nested ``param`` table. At the end of a run it warns about the
``mode.param`` keys the run did not read: a misspelled name, or a parameter
that has no effect under the current settings.

- ``mode``

  **Type :**
  String

  **Description :**
  This parameter specifies the calculation mode.
  Set to ``"RPA"`` for calculations of the Random Phase Approximation,
  or to ``"FLEX"`` for the Fluctuation Exchange Approximation.

- ``enable_spin_orbital`` (default value is ``false``)

  **Type :**
  Boolean (a recognized string such as ``"true"`` is accepted with a warning;
  an unrecognized value is an error)

  **Description :**
  This parameter specifies whether to allow spin-orbital interaction.
  If it is set to ``true``, the orbital indices in the Transfer term use the interleaved
  spin-orbital convention: the combined index is :math:`2 \alpha + s`, where
  :math:`\alpha` is the physical-orbital index (0-based) and :math:`s \in \{0, 1\}`
  is the spin index.

  In spin-orbital mode, the ``Norbit`` value in the geometry file (``geom.dat``) is
  the **spin-orbital count** (= 2 × the number of physical orbitals = Wannier90
  ``num_wann``), the same convention as UHFk.

  .. note::

     **Migration (RPA):** RPA spin-orbital input written for version 1.0.x needs two
     changes. Double ``Norbit`` in ``geom.dat``, which is now the spin-orbital
     count, **and** renumber the orbital indices of the Transfer file from the
     spin-block to the interleaved order. The second change is not checked by the
     program; see :ref:`the migration of RPA spin-orbital input
     <rpa_so_index_migration>`.

  **FLEX (experimental).** In ``mode = "FLEX"`` the spin-orbital mode runs on
  ``calc_scheme = "general"`` only and requires ``[mode.param]
  flex_hartree_fock = true``: the first order is the self-consistent
  Hartree-Fock term of the full spin-orbital density, and the fluctuation
  part is resummed in one channel with the antisymmetrized spinful vertex
  (see :ref:`flex_spin_orbital`). Requirements and limitations of this
  version:

  - without ``longitudinal_bond_channels``: on-site and in-cell (``R = 0``)
    interactions only (an off-site declaration is refused);
  - ``longitudinal_bond_channels = true`` is supported: off-site rows of
    every type are accepted (a complex coefficient on ``PairHop`` only) and
    their exchange is resolved exactly on the bond channels. With ``gpu =
    true`` it runs on the GPU, with ``gpu_required`` and
    ``longitudinal_bond_store`` (**behaviour change**: earlier versions
    ignored ``gpu = true`` with a warning and ran on the host; see
    :ref:`flex_so_bond_gpu`), writes the
    spin-orbital bond archive (schema 4) of the final Green function with
    ``longitudinal_bond_output_full = true`` (``[file.output] green`` is
    then required; see :ref:`flex_so_bond_archive`), takes no in-process
    pairing (``longitudinal_bond_pairing`` must be ``"none"``) and guards
    every frequency (``longitudinal_bond_guard_freqs = "static"`` is
    refused); ``so_bond_layout`` selects the layout and
    ``longitudinal_bond_memory_cap_gb`` has the spin-orbital meaning; see
    :ref:`flex_so_bond_tutorial`;
  - ``spinful_vertex_exchange`` must stay ``true`` (the default);
  - no seed: ``sigma_init``, ``trans_mod`` and ``green_init`` are refused,
    and the run starts from the bare Hartree-Fock state;
  - the uniform Matsubara grid is required (``matsubara_basis = "ir"`` is
    refused in spin-orbital mode);
  - the other conditions of ``flex_hartree_fock`` apply (no sublattice,
    even ``Nmat``); an Extern field is accepted (in the
    physical orbital indices, scaled by ``coeff_extern``);
  - ``calc_scheme = "reduced"`` refuses spin-orbital input;
  - the static Eliashberg solver (``hwave_sc``) reads the outputs of a run
    without ``longitudinal_bond_channels`` with ``[eliashberg] chi0q_mode =
    "flex"`` (write ``[file.output] chiq``, ``chi0q`` and ``green``); see
    :ref:`sc_spin_orbital`. The on-site dynamic solver (``frequency =
    "dynamic"``) reads them too (see :ref:`sc_spin_orbital_dynamic`). With
    ``chi0q_mode = "flex"`` the outputs of a run with
    ``longitudinal_bond_channels = true`` are refused by the on-site solvers
    of ``hwave_sc``; the
    ``green.npz`` of such a run, in filling mode, is the ``[eliashberg]
    bond_green`` input of the spin-orbital bond paths (see
    :ref:`sc_so_bond_green`), and its bond archive the ``chi0q_mode =
    "flex"`` input of the dynamic one (see :ref:`sc_so_bond_dynamic`).
    Python code reads the bond archive through the function ``hwave.solver.so_bond_archive.load_so_bond_archive``,
    and a script inspects it with ``numpy.load`` (see
    :ref:`flex_so_bond_archive`). ``hwave_tsweep`` runs
    the spin-orbital FLEX and the on-site Eliashberg solvers with
    ``warm_start = false`` (see :ref:`sc_tsweep`).

  **Eliashberg solver.** ``hwave_sc`` solves the static linearized
  Eliashberg equation for a spin-orbital model with one
  :math:`2N \times 2N` gap matrix (no ``pairing_type``), on-site and in-cell
  interactions
  and ``chi0q_mode = "calc"``, ``"load"`` or ``"flex"``; the scope, the
  outputs and the refused combinations are listed in
  :ref:`sc_spin_orbital`. With ``frequency = "dynamic"`` it solves for the
  frequency-resolved gap (uniform grid, ``chi0q_mode = "calc"`` or
  ``"flex"``); see :ref:`sc_spin_orbital_dynamic`. Off-site interactions need
  ``[eliashberg] bond_channels = true``; see :ref:`sc_so_bond_static` and
  :ref:`sc_so_bond_dynamic`.

.. _rpa_calc_scheme_auto:

- ``calc_scheme`` (default value is ``"auto"``)

  **Type :**
  String

  **Description :**
  This parameter specifies how the spin and orbitals are treated in the calculation. The parameter takes one of the following options.

  - ``general``: Generalized orbitals combining spins and orbitals are considered. The susceptibility matrix takes the most general form, with the size of :math:`N_\text{orb}^4 N_\text{spin}^4 N_k N_\omega`.

  - ``reduced``: Generalized orbitals combining spins and orbitals are considered. The components of the susceptibility matrix with :math:`\alpha=\alpha^\prime` and :math:`\beta=\beta^\prime` are considered. The size of the matrix turns to :math:`N_\text{orb}^2 N_\text{spin}^2 N_k N_\omega`. For the two-body interaction terms, only CoulombIntra, CoulombInter, Ising and Hund are allowed. 

  - ``auto``: the scheme is chosen so that the result is **exact for the declared input**, preferring ``reduced`` where exactness is provable ("conservative exact"). ``reduced`` is kept only when every declared interaction is density-only, or when the one-body Hamiltonian (``Transfer``, an active ``Extern``, ``trans_mod`` / ``green_init``) conserves the orbital flavour so the discarded cross-family vertex sectors are unreachable; otherwise ``general`` is selected. ``ring+ladder``, ``Exchange`` and ``PairHop`` always select ``general``. This option is not available when only ``chi0q`` is to be calculated. The decision is recorded in every output file as ``scheme_resolution`` (see the ``chiq`` output page for the token list).

  .. note::

     **Version 2.0 / 1.0.x:** in 1.0.x ``auto`` selected ``reduced`` for CoulombInter/Hund/Ising regardless of orbital hybridisation, which is an approximation for hybridised multi-orbital models (measured 2.3e-4 / 3.3e-4 / 3.2e-4 relative on the reference 2-orbital fixture; unbounded near an RPA instability). Since 2.0 such inputs are promoted to ``general`` and a warning names the reason and the cost (``chiq`` becomes rank-6; memory/solve cost grow from :math:`O(N_d^2)/O(N_d^3)` to :math:`O(N_d^4)/O(N_d^6)` per :math:`(q,\omega)`). **Migration:** (1) to keep the 1.0.x behaviour for an existing post-processor, request ``calc_scheme = "reduced"`` explicitly -- the solver then warns once that the result is an approximation for that input; (2) to adapt a 4-axis density-channel reader to the rank-6 layout, take the density-pair slots ``chiq[:, :, a, a, b, b]`` (``numpy.einsum("kqaabb->kqab", chiq)``), which reproduces the 4-axis array exactly when ``reduced`` was exact. ``auto`` is resolved when the calculation starts (``read_init``/``solve``), not at construction; ``RPA.preview_scheme()`` returns the decision without running.

- ``calc_type`` (default value is ``"ring"``)

  **Type :**
  String

  **Description :**
  This parameter specifies which RPA diagrams to include.

  - ``ring``: Standard RPA (ring diagram only). Computes the longitudinal susceptibility.

  - ``ring+ladder``: Includes the transverse (ladder) susceptibility :math:`\chi_{+-}(\mathbf{q})` in addition to the standard RPA. This requires the ``general`` calculation scheme (automatically selected). See :ref:`Ch:Algorithm` for details.


``mode.param`` section
================================

``mode.param`` section contains the parameters for the calculation.

- ``CellShape``

  **Type :**
  Integer array

  **Description :**
  This parameter specifies the shape of the lattice Lx, Ly, Lz.
  The key is case-insensitive in ``hwave_sc`` and ``hwave_tsweep`` (``cellshape`` is read as ``CellShape``); giving it more than once with different capitalization is an error.

- ``SubShape``

  **Type :**
  Integer array (default value is ``[`` Lx, Ly, Lz ``]``)

  **Description :**
  This parameter specifies the shape of the sublattice Bx, By, Bz.
  The key is case-insensitive in ``hwave_sc`` and ``hwave_tsweep`` (``SUBSHAPE`` is read as ``SubShape``); giving it more than once with different capitalization is an error.
  When the key is omitted, the whole lattice is one supercell: it has Lx Ly Lz
  times the orbitals of the unit cell and a single k point, and the
  susceptibilities are written at that point only. Time and memory grow
  steeply with the number of orbitals (a 16x16 one-orbital lattice becomes a
  256-orbital problem), so set ``SubShape = [1, 1, 1]`` unless a supercell is
  intended. RPA and FLEX log a WARNING when the omitted key folds the lattice;
  FLEX with ``flex_hartree_fock = true`` refuses a sublattice, the omitted key
  included.
  In general FLEX (without ``enable_spin_orbital`` and bond channels) each
  fold copy of an orbital is a site of its own, so a folded run solves on
  the same-site pair space and writes compact susceptibility archives by
  default (see
  ``flex_pair_space`` below and ``chi_full`` in ``file.output``).

- ``T``

  **Type :**
  Float (required)

  **Description :**
  This parameter specifies the temperature.
  It must be greater than zero; RPA and FLEX cannot run at zero temperature.

- ``mu``

  **Type :**
  Float or None (default value is None)

  **Description :**
  This parameter specifies the chemical potential :math:`\mu`.
  If it is not specified, the value of :math:`\mu` will be calculated so that
  the expectation value of the number of electrons equals the one given by ``Ncond`` or ``filling``.
  Exactly one of ``mu``, ``Ncond`` (or ``Nelec``) and ``filling`` must be specified;
  otherwise the program terminates with error.

- ``Ncond``

  **Type :**
  Float

  **Description :**
  This parameter specifies the number of conduction electrons in the whole cell ``CellShape``, both spins together.
  It must lie strictly between zero and the number of states, which is
  :math:`2 N_x N_y N_z N_\text{orbital}` with the number of orbitals in the unit cell :math:`N_\text{orbital}`
  (:math:`N_x N_y N_z N_\text{orbital}` when the Geometry file counts spin orbitals, ``enable_spin_orbital = true``).
  It need not be an integer.

- ``Nelec``

  **Type :**
  Float

  **Description :**
  Another name of ``Ncond``. If both are specified, ``Ncond`` is used.

- ``filling``

  **Type :**
  Float

  **Description :**
  This parameter specifies the filling ratio of electrons with respect to the number of states.
  It must lie strictly between 0 and 1; 0.5 is half filling.
  It cannot be combined with ``mu``, ``Ncond`` or ``Nelec``.
  Use ``filling`` in a file shared with ``hwave_sc`` or ``hwave_tsweep``: ``hwave_sc`` does not read ``Nelec``,
  and neither program supports ``Ncond`` in every mode.

- ``Ncond_round_mode``

  **Description :**
  This parameter has no effect in RPA and FLEX. It is used by UHFr and UHFk (see :ref:`Ch:Config`).

- ``Nmat``

  **Type :**
  Integer (default value is 1024)

  **Description :**
  This parameter specifies the cut-off of Matsubara frequency.
  It must be an even number greater than zero. Matsubara frequency is defined as follows:

      - Boson: :math:`\omega_n = \dfrac{2\pi (n-\texttt{Nmat}/2)}{\beta}`
      - Fermion: :math:`\omega_n = \dfrac{\pi (2n+1-\texttt{Nmat})}{\beta}`

  with the indices :math:`n` between 0 and ``Nmat-1``.

- ``coeff_tail``

  **Type :**
  Float (default value is 0.0)

  **Description :**
  This parameter specifies the magnitude of the correction when correcting the tails of the Fourier transformation.
  After Fourier transforming the diagonalized one-body Green function to the imaginary time representation by subtracting :math:`\texttt{coeff\_tail}/(i \omega_n)`, the term :math:`-\beta/2\cdot\texttt{coeff\_tail}` is added to the one-body Green function.
  In the FLEX solver the same tail treatment is applied to the *dressed* Green function before the bare susceptibility :math:`\chi_0(q)` is computed, so that ``coeff_tail`` accelerates the frequency summation without changing the physical result. (The FLEX self-energy convolution keeps the full Green function and is unaffected.)
  Since version 2.0 the susceptibility kernels also restore the Green
  function's equal-time discontinuity at the bubble's :math:`\tau = 0`
  sample (the tail piece carries the jump; the sample is the mean of the
  two branches), which makes ``coeff_tail = 1.0`` converge at
  :math:`O(1/N_{\rm mat}^2)`. Earlier versions omitted this endpoint and
  ``coeff_tail`` then *slowed* the convergence by a constant factor
  (still :math:`O(1/N_{\rm mat})`); results produced with a nonzero
  ``coeff_tail`` before this fix are not comparable with current ones
  at the same ``Nmat``.
  The value must be a finite real number; ``NaN`` and infinities are
  rejected. Only ``0.0`` (off) and ``1.0`` (the physical :math:`1/i\omega_n`
  coefficient) are recommended: fractional values cancel only part of the
  equal-time jump, remain :math:`O(1/N_{\rm mat})` and can converge more
  slowly than ``coeff_tail = 0.0``.
  ``chi0q.npz`` files written with a nonzero ``coeff_tail`` carry a
  ``tail_endpoint = "branch_mean_v1"`` marker recording the endpoint
  treatment; ``chi0q_init`` and the ``hwave_sc`` chi0q loader refuse a
  nonzero-tail file without it (produced before the fix), since the
  pre-fix error cannot be detected from the array itself. Recompute such
  bubbles instead of reusing the files.

- ``spinful_vertex_exchange``

  **Type :**
  Boolean (default value is ``true``)

  **Description :**
  Under ``calc_scheme = "general"``, calculations whose one-body term is
  declared with a spin index (``enable_spin_orbital``, or a ``Transfer``
  file in the 9-column format), and calculations whose band mixes the
  spins, resum the susceptibility with a single vertex tensor. Since
  version 2.0 that tensor is the antisymmetrized bare particle-hole
  vertex: the direct (ring) wiring plus the exchange wiring of the
  on-site interaction terms. The exchange part is what corrects the
  spin-flip pair components of :math:`\chi(q)` (when the one-body term
  carries no spin index the analogous content is provided separately by
  ``calc_type = "ring+ladder"``); without it those components miss the
  exchange wiring (for ``CoulombIntra`` they stay at the bare bubble at
  any interaction strength), and, when spin is not conserved, the error
  leaks into every component. The construction was verified against
  exact diagonalization at first order in the coupling for CoulombIntra,
  Exchange and PairLift, and reproduces the established transverse
  (ring+ladder) series in the spin-conserving limit. Setting
  ``spinful_vertex_exchange = false`` restores the previous ring-only
  vertex (results produced before this fix): use it only to reproduce
  old runs with a Hamiltonian that mixes the spins. When it does not mix
  them, the spin-flip components are computed without the exchange
  wiring (for ``CoulombIntra`` alone, the bare bubble); they do not
  return to the zeros of older versions. The exchange wiring of OFF-site
  interaction terms depends on both fermionic momenta and is not
  representable in this resummation; it remains excluded (as it is in
  the non-spin-orbital ladder).

- ``orbital_site``

  **Type :**
  List of non-negative integers (default: not set)

  **Description :**
  Assigns each orbital of the original cell to a site (atom or molecule).
  Orbitals with the same label are on the same site. **In spin-orbital mode the
  key is ignored** (``mode.enable_spin_orbital = true``): its value is
  not read (an invalid value is ignored too), one WARNING is logged, and
  every ``R = 0`` row is treated exactly, exchange crossing included (see
  the :ref:`migration note <so_migration_note>`). The rest of this entry
  describes the non-spin-orbital solvers. Read by ``hwave`` (RPA, FLEX)
  and by ``hwave_sc``; the UHF solvers do not use it.

  An ``R = 0`` two-body row between orbitals of DIFFERENT sites -- for
  example the two molecules of a dimer that share a unit cell -- is an
  inter-site interaction. With the key, such a row is treated like an
  off-site row: in the RPA ring, the FLEX general path (vertex and second
  order) and the non-bond ``hwave_sc`` vertex only its density (Hartree)
  part enters, and its exchange crossing does not, as for every ``R != 0``
  row (issue #239). Rows of types without a
  density part follow the off-site rules: between different sites,
  ``Exchange`` and ``PairHop`` are refused in FLEX general and in the
  non-bond ``hwave_sc`` paths (``bond_channels = false``), ``PairHop`` is
  dropped with a warning in RPA, and ``PairLift`` is dropped with a warning in
  ``hwave_sc``.

  Without the key every orbital is taken to be on one site: every ``R = 0``
  row gets the on-site (Kanamori) treatment, exchange crossing included.
  That is correct for orbitals of one atom (``U'``, ``J``) but makes the
  result depend on the choice of unit cell when the orbitals are different
  sites, so a warning names the ``R = 0`` inter-orbital rows when the key is
  absent; for an atomic multi-orbital model declare all orbitals on one site
  (e.g. ``orbital_site = [0, 0]``).

  With several sites, general FLEX solves on the same-site pair space and
  writes compact susceptibility archives by default; see
  ``flex_pair_space`` below and ``chi_full`` in ``file.output``.

  Not affected: the bond-resolved paths (``longitudinal_bond_channels``,
  ``transverse_bond_channels``), which resolve the exchange of every bond,
  the in-cell ones included, and the Hartree-Fock self-energy of
  ``flex_hartree_fock``, which keeps the exchange of every row.
  ``calc_type = "ring+ladder"`` without the bond gate refuses rows between
  different sites.

- ``longitudinal_bond_channels``

  **Type :**
  Boolean (default value is ``false``)

  **Description :**
  **Experimental.** Enables the bond-resolved longitudinal (spin/charge)
  channel for ``calc_type = "ring"`` with ``calc_scheme = "general"`` (or
  ``"auto"`` resolving to it) on a spin-free system (see
  :ref:`rpa_longitudinal_bond`). The exchange (Fock)
  crossing of the off-site ``CoulombInter``, ``Hund``, ``Ising`` and
  ``Exchange`` terms -- which the standard ring omits -- is carried on a bond-enlarged
  pair basis, and the dressed static susceptibilities are written to the
  ``chiq`` file under the ``longitudinal_bond_*`` keys; the ``chiq``
  array inside that file is not overwritten and stays the standard ring
  result. The gate requires at least one
  declared off-site ``CoulombInter``/``Hund``/``Ising``/``Exchange``/``PairHop``
  shell (a declared-zero coefficient counts), real coefficients, an even
  ``Nmat``, no sublattice, no ``chi0q_init`` and no
  ``enable_spin_orbital``. An off-site ``PairHop`` enters through its
  bond entries only (see :ref:`rpa_longitudinal_bond`). An off-site ``Exchange`` enters through its
  bond (Fock) crossing only -- it has no Hartree content -- and its
  spin-flip content is the transverse channel's
  (``transverse_bond_channels``), not this one's. It cannot be combined with
  ``transverse_bond_channels = true``. In ``mode = "FLEX"`` the same key
  enables the self-consistent bond-resolved channel of the Hartree-Fock
  FLEX (experimental; an off-site ``Exchange`` or ``PairHop`` is accepted there too, with
  its second order built exactly and a warning when a bond's spin part is
  not SU(2) symmetric; requires ``flex_hartree_fock = true``,
  ``calc_scheme = "general"``, a spin-free system (or, with
  ``enable_spin_orbital = true``, the spin-orbital FLEX with bond channels
  of :ref:`flex_so_bond_tutorial`, where the pairing options below are
  not available, the GPU path is the one of :ref:`flex_so_bond_gpu` and
  the archive is the spin-orbital bond archive of
  :ref:`flex_so_bond_archive`), the uniform Matsubara grid, no
  sublattice and an even ``Nmat``; see :ref:`flex_bond_hf`).
  In the non-spin-orbital path, with ``longitudinal_bond_channels = true``
  (which requires ``flex_hartree_fock = true``) and ``gpu = true``,
  the dressing, the effective interaction and the self-energy
  transport run on the GPU (CuPy); the bond arrays stay in host memory
  (unless ``longitudinal_bond_store`` puts them on the device)
  and one frequency batch is transferred at a time; the batch is
  chosen against both the host cap and the free device memory
  (``longitudinal_bond_freq_batch`` overrides both, see there). Results
  agree with the CPU path to round-off; the outputs of that path record
  ``longitudinal_bond_device`` and ``longitudinal_bond_nb``. The
  spin-orbital path has its own GPU admission and run members
  (:ref:`flex_so_bond_gpu`). The
  bond-specific companions below keep their meaning;
  ``longitudinal_bond_output_full`` and ``longitudinal_bond_freq_batch``
  are FLEX-only.

- ``longitudinal_bond_max_shells``

  **Type :**
  Integer (default: keep every declared off-site shell)

  **Description :**
  Keeps only the ``longitudinal_bond_max_shells`` shortest off-site
  shells (must be >= 1). This is NOT an approximation knob: a truncation
  that would drop a shell carrying a declared nonzero coefficient is
  rejected, so it can only remove declared-zero (spectator) shells; to
  exclude a physical interaction, set its coefficient to zero in the
  interaction file. In FLEX mode with an off-site ``Exchange``, the
  displacements of nonzero off-site ``PairLift`` rows are needed by the
  exact second order and must be kept as well. Ignored with a warning unless
  ``longitudinal_bond_channels = true``.

- ``longitudinal_bond_memory_cap_gb``

  **Type :**
  Float (default value is ``8.0``; with ``enable_spin_orbital = true``
  (FLEX), unset means ``0.8`` times the available host memory)

  **Description :**
  Cap on the ESTIMATED peak host (CPU) memory of the bond-resolved solve,
  in binary GiB (GPU memory is not covered); the estimate is logged and
  the run is refused before any expensive step when it exceeds the cap.
  The refusal message reports the estimate and the shapes behind it; on
  a machine with enough physical memory, raise the cap to proceed.
  In RPA mode the estimate counts the arrays of the bond channels and those
  the ring calculation leaves in host memory: ``chi0q`` and the ring ``chiq``
  at the frequencies kept by ``matsubara_frequency``, and the Green function
  and its tail at all ``Nmat`` frequencies. On the CPU the Green function and
  a second ``chi0q``, with the spin indices, are held during the bond
  calculation; with ``gpu = true`` the Green function counts only at the end
  of the run, when it is copied back to the host. The workspaces of the ring
  calculation itself are not counted and can need more memory.
  With ``matsubara_frequency = "all"``, a two-orbital model with five bond channels on a
  64 x 64 mesh exceeds the default cap at ``Nmat = 256`` on the CPU and at
  ``Nmat = 512`` on a GPU; with more channels it does so at a smaller ``Nmat``.
  The default ``"center"`` keeps one frequency of ``chi0q`` and ``chiq`` and
  avoids most of this memory; the ``longitudinal_bond_*`` results do not depend
  on this choice.
  Ignored with a warning unless ``longitudinal_bond_channels = true``.
  With ``enable_spin_orbital = true`` (FLEX) the key has the spin-orbital
  meaning instead: unset is ``0.8`` times the available host memory, a
  positive value is that many GiB, ``0`` disables the check (with a
  WARNING), and a negative or non-finite value is refused; see
  :ref:`flex_so_bond_tutorial`.

- ``longitudinal_bond_guard_freqs``

  **Type :**
  String (default value is ``"all"``)

  **Description :**
  Which bosonic Matsubara frequencies the conditioning guard of the
  bond-resolved dressing inspects. ``"all"`` (default) checks every
  ``(nu, q)`` denominator with a singular-value decomposition and
  refuses the run when one is singular or nearly singular (the
  behaviour of previous versions). On the GPU path (``gpu = true``),
  ``"all"`` no longer decomposes every block on the host: rigorous
  two-sided bounds of every block's conditioning are computed on the
  device (matrix norms, an approximate inverse with its residual, a few
  power iterations), and only the blocks that can attain the batch
  minimum are decomposed exactly, so the guard's outputs (the minimum,
  its location, the refusal) are identical to the full decomposition
  while the cost of ``"all"`` roughly halves (measured on an A100 for
  the three-band CuO2 model, 8x8, Nmat 2048: about 55 s per iteration
  before, 23-31 s now, with 30-50 % of the blocks still decomposed
  exactly; ``"static"`` is about 9 s). The outputs record
  ``longitudinal_bond_guard_method`` (``"svd"`` / ``"interval"``) and
  the exact-decomposition counts. The CPU path is unchanged (``"svd"``).
  ``"static"`` checks only the zero
  frequency and validates the other slices by the solve residual
  ``||(1 -/+ chibar V) chi - chibar|| / max(1, ||chibar||) <= 1e-6``; it
  is a reduced diagnostic that removes the dominant CPU cost of the
  guard and is recorded in the outputs (``longitudinal_bond_guard_freqs``
  member). The default does not depend on ``gpu``. Ignored with a
  warning unless ``longitudinal_bond_channels = true``. With
  ``enable_spin_orbital = true`` (FLEX) only ``"all"`` is accepted
  (``"static"`` is refused: the spin-orbital dressing guards every bosonic
  frequency, exactly on the host and with the conditioning interval on the
  device; see :ref:`flex_so_bond_gpu`); see :ref:`flex_so_bond_tutorial`.

- ``longitudinal_bond_guard_exact``

  **Type :**
  String (``"decide"`` or ``"always"``, case-insensitive; default value
  is ``"decide"``)

  **Description :**
  When the conditioning guard of ``longitudinal_bond_guard_freqs =
  "all"`` decomposes blocks exactly on the GPU path. Under ``"decide"``
  (default), a frequency batch whose device-side bounds already prove
  that every block passes -- every block has valid bounds and the
  smallest lower bound of the score exceeds ``2 * longitudinal_bond_cond_tol``
  (plus a round-off allowance of order :math:`10^{-12}`) -- is passed
  without gathering its blocks to the host and without any exact
  singular-value decomposition. Otherwise the batch is decomposed
  exactly as before, so a refusal, a ``flex_guard_policy = "warn"``
  record and every decision are identical to ``"always"``; only the
  per-iteration log and the recorded exact-decomposition counts change. When a map's minimum was not computed
  exactly, the ``guards:`` line reports
  ``bond cond_min spin in bracket [low, up] (interval bound, no exact
  SVD; smallest upper end at flat index i)`` in place of the value: the
  exact minimum lies in ``[low, up]``, and ``i = l * nvol + q`` is the
  flattened (bosonic grid index, q-point) position of the smallest
  upper bound. Every map that can be the last one -- the map of
  ``IterationMax`` and any map that can complete the convergence
  criterion -- runs the exact decomposition, so the
  ``longitudinal_bond_cond_min_s`` / ``_c`` written to the outputs are
  always exact. ``"always"`` decomposes exactly in every map (the
  behaviour of previous versions). The same setting governs the
  re-dressing of the susceptibilities by the in-process pairing
  (``longitudinal_bond_pairing``). The setting changes nothing on the
  CPU path, nor with ``longitudinal_bond_guard_freqs = "static"``.
  Ignored with a warning unless ``longitudinal_bond_channels = true``.
  With ``enable_spin_orbital = true`` (FLEX) the same rule applies to a run
  that computes on the device (in the packed layout the bounds are
  combined over the :math:`S_z` sectors, and the ``guards:`` line reads
  ``bond cond_min spinful in bracket ...``); a run that computes on the
  host decomposes every block exactly and, when the key is set, logs one
  INFO line that it has no effect. See :ref:`flex_so_bond_gpu`.

- ``longitudinal_bond_cond_tol``

  **Type :**
  Float (default value is ``1e-3``)

  **Description :**
  Conditioning floor the guard above compares the enlarged bond RPA
  denominator :math:`1 \mp \bar\chi V` against (must be a finite number
  strictly between 0 and 1). Both the relative
  :math:`\sigma_{\min}/\sigma_{\max}` and the absolute
  :math:`\sigma_{\min}/\max(1, \sigma_{\max})` are required to stay
  above it; the smaller of the two, minimized over the checked
  frequencies and q-points, is the ``cond_min`` value reported on the
  ``guards:`` line of the log per iteration and written to the outputs
  (``longitudinal_bond_cond_min_s`` / ``_c``), and the floor itself is
  recorded as ``longitudinal_bond_cond_tol``. Lower it only to study a
  deliberately stiff regime: below the floor the dressed vertices are
  dominated by amplified round-off. Ignored with a warning unless
  ``longitudinal_bond_channels = true``.

- ``longitudinal_bond_half_grid``

  **Type :**
  Boolean (default value is ``false``; FLEX mode only)

  **Description :**
  Store and dress only the non-negative half of the bosonic Matsubara
  grid in the bond-resolved FLEX. Every bosonic object of the bond map
  (the bubble, the dressed spin and charge channels, the effective
  interaction and the channel-0 collapses) satisfies
  :math:`X(q, \nu_l) = X(q, -\nu_l)^\dagger` on the bond pair matrix at the
  same :math:`q`, so with ``true`` the block store keeps the
  ``Nmat/2 + 1`` frequencies :math:`\nu \ge 0` (the zero frequency and
  the last slot of the grid included) and rebuilds the others where they
  are read: in the self-energy, in the channel-0 susceptibilities and in
  the outputs. The results agree with ``false`` to round-off (about
  :math:`10^{-13}` relative). The conditioning guard still covers the
  whole grid. The denominator at :math:`-\nu` is
  :math:`1 \mp \bar\chi(q, \nu)^\dagger V(q)`, whose singular values in
  general differ from those at :math:`+\nu`, so the negative frequencies
  are guarded on their own, through the same checks as with ``false``
  (the conditioning guard, the exact-singular check and, under
  ``longitudinal_bond_guard_freqs = "static"``, the solve residual). This
  is always the case with ``flex_guard_policy = "warn"`` and with
  ``"static"``. The one exception is ``longitudinal_bond_guard_freqs =
  "all"`` with ``flex_guard_policy = "refuse"`` under time-reversal
  symmetry: when the bubble and the vertices satisfy
  :math:`\bar\chi(q)^T = \bar\chi(-q)` and :math:`V(q)^T = V(-q)` (real
  hopping and interactions; checked on every map, to :math:`10^{-12}`
  relative), the denominator at :math:`(q, -\nu)` is the complex
  conjugate of the one at :math:`(-q, \nu)` and has the same score, so the
  negative frequencies are not decomposed again; a frequency batch whose
  minimum score lies closer to the threshold than the tolerance of that
  symmetry check (:math:`10^{-12}` relative) can resolve is still guarded
  on its own, and a refusal is reported at the
  mirror of the stored violating block. In every case the decision
  (refuse, warn or pass) is that of ``false``, and ``cond_min`` (log and
  ``longitudinal_bond_cond_min_s`` / ``_c``) is the minimum over the whole
  grid. When several blocks violate, the location a refusal names (the
  first violation met) can differ from ``false``, and so can the blocks
  the warnings name (one per frequency batch and channel), because the
  half grid's batches start at the zero frequency and group the
  frequencies differently; an exactly singular denominator is refused on
  both grids, possibly from a different batch. With time reversal the bond store takes about half the
  memory and the dressing with its guard about half the time; with
  broken time reversal the store is still halved but the dressing saves
  only about 20 %. The bubble and the
  self-energy transport are unchanged. The guard statistics
  (``longitudinal_bond_guard_blocks_per_iteration``,
  ``longitudinal_bond_guard_exact_blocks_*``) count the stored
  frequencies only; such outputs carry ``longitudinal_bond_half_grid =
  true``. A ``sigma_init`` seed must satisfy
  :math:`\Sigma(k, -i\omega) = \Sigma(k, i\omega)^\dagger`. With
  ``longitudinal_bond_output_full`` the in-memory dynamic buffers
  (``chi_s_w``, ``chi_c_w``) hold the stored half during the solve; they
  are expanded to the full grid when the results are published, so the
  archive written to disk still holds the full grid and is read by
  ``hwave_sc`` as before. The in-process
  pairing (``longitudinal_bond_pairing``) works on the half grid too: the
  pairing vertex satisfies the same relation, so only the stored
  frequencies are dressed again and accumulated, and the kernel rebuilds
  the others (the IR fit folds them in). The two store slots that the
  pairing keeps (the bubble and the slot that receives the vertex) are then
  halved as well: for ``ND`` = 36, ``nvol`` = 1024 and ``Nmat`` = 1024 they
  take 20.3 GiB instead of 40.5 GiB. The pairing results agree with
  ``false`` to round-off for the vertex; the eigenvalues and gaps agree to
  the eigensolver's convergence. Only booleans are accepted. Refused with
  ``[mode] enable_spin_orbital = true``. Ignored with a warning unless
  ``longitudinal_bond_channels = true``.

- ``longitudinal_bond_store``

  **Type :**
  String (``"auto"``, ``"host"`` or ``"device"``, case-insensitive; default
  value is ``"auto"``; FLEX mode only)

  **Description :**
  Where the bond block store of the bond-resolved FLEX lives on the GPU
  path (``gpu = true``). The store holds the bubble and the effective
  interaction of every frequency and channel pair (with
  ``longitudinal_bond_pairing`` a second slot for the pairing vertex, with
  ``longitudinal_bond_output_full`` two more for the dynamic channels). In
  host memory, every iteration copies the whole store between host and
  device several times (the bubble's blocks out, the frequency batches in,
  the effective interaction out and back in); in device memory these copies
  disappear and only small arrays (the channel-0 collapses, the static
  slices, the self-energy) come back. ``"auto"`` (default) keeps the store
  on the device when it fits there and on the host otherwise; ``"host"``
  always keeps it on the host (the behaviour of previous versions);
  ``"device"`` always keeps it on the device and is refused when it does
  not fit or when the GPU backend is not active (with ``gpu = false``
  already when the input is read).

  The admission is the device table of the bond gate with the store added
  as a persistent row: the store fits when
  ``1.25 * (persistent device rows + store + largest phase) <= 0.9 *
  available device memory``, where the largest phase is
  ``max(bubble, dressing + guard, transport)`` at a frequency batch. Under
  ``"auto"`` the batch is at least ``ceil(4096 / nvol)`` frequencies (but
  not more than the host table admits), so that the store does not push
  the batch so small that the batched solves underfill the device;
  ``"device"`` needs the store to fit at batch 1; a pinned
  ``longitudinal_bond_freq_batch`` is checked as given. With
  ``longitudinal_bond_pairing`` the device-store need also charges the
  pairing's re-dressing (the pair bubble ``norb^4 * nvol * Nmat * 16``
  bytes plus two frequency batches), which a host store left room for.
  After the self-consistency the store leaves device memory before the
  pairing kernel is admitted (the bubble slot is released, or moved to
  host memory when a second pairing channel still needs it, and the vertex
  slot moves to host memory), so the kernel can still keep
  its blocks on the device.
  The memory pool's
  cached blocks are released before the free device memory is measured.
  The decision and its reason are logged with the device table. The store
  takes ``n_slots * Nmat_s * nvol * ND^2 * 16`` bytes, with ``Nmat_s =
  Nmat`` (``Nmat/2 + 1`` with ``longitudinal_bond_half_grid = true``),
  ``ND = B * norb^2`` and ``n_slots`` = 1 without pairing, 2 with it, plus
  2 with ``longitudinal_bond_output_full``. For example, with ``ND`` = 36,
  ``nvol`` = 1024 and ``Nmat`` = 1024 one slot is 20.3 GiB on the full
  grid and 10.1 GiB on the half grid, so a singlet pairing run (two
  slots) fits a 40 GB device only with the half grid. The host memory
  table (``longitudinal_bond_memory_cap_gb``) is not reduced when the store
  goes to the device.

  If allocating the store on the device runs out of memory despite the
  admission (fragmentation, another process), ``"auto"`` logs a warning and
  continues with the store in host memory and the host-store frequency
  batch; nothing has been computed at that point. ``"device"`` stops with
  the error. An out-of-memory error during an iteration is not retried;
  its message suggests ``"host"`` when the store is on the device.

  Copies of the store between host and device memory (every iteration with
  a host store; once, before the pairing kernel, with a device store) go in
  chunks through one reusable page-locked (pinned) staging buffer of at
  most 256 MiB (a frequency slice larger than that is copied in parts);
  this buffer adds to the host memory in use. Host copies of 16 MiB or more
  (the host side of each chunk, and the channel-pair strided copies of a
  host store) run on up to 8 threads (at most the CPUs the process may use),
  on the GPU path only; a CPU run copies in one thread, as before. All of
  this is automatic; there is no key to set. If the pinned buffer cannot be
  allocated (for example under a locked-memory limit, ``ulimit -l``), that
  copy takes the unstaged path and a debug-level log message says so; the
  next copy tries again. The copied values are the same either way.

  Results: only where the store lives changes, not the arithmetic. At the
  same frequency batch (``longitudinal_bond_freq_batch`` pinned), the
  device store gives the results of the host store, bit for bit or, when
  the GPU libraries pick different kernels for the differently aligned
  arrays, to round-off. Under ``"auto"`` the device store can come with a
  smaller frequency batch than the host store (the store takes device
  memory the batch would otherwise use), and a different batch changes
  the results at round-off level. The CPU path is unchanged (the store is
  always in host memory there). Ignored with a warning unless
  ``longitudinal_bond_channels = true``.

  With ``enable_spin_orbital = true`` (FLEX, the spin-orbital FLEX with
  bond channels) the values mean the same, with the admission of
  :ref:`flex_so_bond_gpu`: ``"auto"`` keeps the store in device memory
  when it fits there, otherwise keeps it in host memory and computes on
  the device when that fits, and otherwise computes on the host (with a
  WARNING);
  ``"host"`` keeps the store in host memory and computes on the device,
  and computes on the host (with a WARNING) when the device cannot hold
  the rest of the working set; ``"device"`` is refused when the store
  does not fit. With ``gpu_required = true`` every fallback to host
  compute is refused instead, with the remedies (a smaller
  ``longitudinal_bond_freq_batch``, ``Nmat`` or k grid, or ``gpu_required =
  false``; a raised ``longitudinal_bond_memory_cap_gb`` when the host cap
  is the limit). An out-of-memory failure while the store is
  allocated on the device makes ``"auto"`` re-admit the store in host
  memory with the computation still on the device; that re-admission
  never switches to host compute (the run is refused when the store in
  host memory does not fit either).

- ``longitudinal_bond_pairing``

  **Type :**
  String (``"none"``, ``"singlet"``, ``"triplet"``, ``"both"``;
  case-insensitive; default ``"none"``; FLEX mode only)

  **Description :**
  With ``longitudinal_bond_channels = true`` (required; the key is refused
  otherwise, as it is with ``IterationMax = 0``), solves the linearized
  Eliashberg equation at the end of the FLEX solve with the bond-resolved,
  frequency-resolved pairing vertex built from the same ``S``, ``C`` and
  dressed ``chi_s``, ``chi_c`` the self-energy used (the in-process
  counterpart of ``[eliashberg] bond_channels`` below). The solver controls
  are read from the ``[eliashberg]`` table of the SAME input file (optional;
  every key defaults to the value ``hwave_sc`` uses (``solver_mode =
  "eigenvalue"`` included); ``pairing_type`` is
  refused there -- the channel(s) are selected by this key instead; ``gpu``
  follows the FLEX solve). Results: ``eliashberg_bond_<type>.npz``,
  ``gap_bond_<type>.dat``, ``eigenvalue_bond_<type>.dat`` per requested
  channel (``[file.output]`` keys of the same names, see below). A failure
  of the pairing step is recorded in the log; that channel's files are then
  simply not written (the FLEX outputs are written first and are never lost
  to it). Memory: see :ref:`the FLEX tutorial section on pairing with the
  bond-resolved vertex <flex_bond_pairing_tutorial>`; for large models set
  ``[eliashberg] matsubara_basis = "ir"``. The bond-resolved pairing has no
  ``norb`` restriction; see :ref:`the scope note <sc_bond_channels_static>`
  for how multi-orbital results are validated (issue #239). Combining
  any pairing with ``longitudinal_bond_half_grid = true`` is supported
  (see that key).

- ``flex_hartree_fock``

  **Type :**
  Boolean (default value is ``false``; FLEX mode only)

  **Description :**
  **Experimental.** Adds the self-consistent Hartree-Fock self-energy
  :math:`\Sigma_{\rm HF}[G]` of EVERY accepted interaction term (on-site
  and off-site) to the FLEX self-energy, :math:`\Sigma = \Sigma_{\rm HF}
  + \Sigma_{\rm fluct}`, recomputed from the dressed Green function every
  iteration (see :ref:`flex_bond_hf`). Requires ``calc_scheme =
  "general"`` on a spin-free system (or, with ``enable_spin_orbital =
  true``, the spin-orbital FLEX described under that key), no sublattice
  (``SubShape = [1, 1, 1]``, with as many entries as ``CellShape``; an
  omitted ``SubShape`` is equal to ``CellShape``, hence a sublattice when
  ``CellShape`` has an entry larger than 1),
  no external field (accepted in spin-orbital mode) and an even ``Nmat``.
  ``matsubara_basis = "ir"`` is accepted for the spin-free run without
  ``longitudinal_bond_channels``, on the CPU only (``gpu = true``,
  ``enable_spin_orbital = true``, the bond channels and a spin-resolved
  ``Transfer`` are refused with it; see :ref:`Hartree-Fock on the IR basis <flex_hf_ir_tutorial>`);
  the other combinations need the uniform Matsubara grid. An off-site ``Exchange`` or ``PairHop`` is refused on its
  own (it has no Hartree content, so its first order would enter without
  any higher order); it is accepted together with
  ``longitudinal_bond_channels = true``. ``gpu = true`` is accepted on the uniform grid: on its own
  the ordinary FLEX GPU path applies (see ``gpu`` below); with
  ``longitudinal_bond_channels = true`` the bond-resolved GPU path
  described there applies instead.
  A user mean field (``trans_mod`` / ``green_init``) is taken as the
  initial static self-energy instead of being folded into the band;
  ``sigma.npz`` gains the members ``sigma_static``, ``sigma_fluct``,
  ``sigma_convention = "split"`` and a provenance block, and only a
  ``"split"`` archive is accepted as ``sigma_init`` (see ``sigma_init``
  and ``hwave_sigma_split``). Mandatory (``true``) when
  ``longitudinal_bond_channels = true`` in FLEX mode. With ``false``
  every output is unchanged.

- ``flex_hf_density_tol``

  **Type :**
  Float (default value is ``1e-8``; FLEX mode only)

  **Description :**
  Tolerance of the Hermitian symmetry :math:`\rho_{ab}(r) =
  \rho_{ba}(-r)^{*}` of the equal-time density, as a relative Frobenius
  deviation (must be a finite number greater than zero). The density is
  always projected onto the symmetric part; this key decides how large a
  deviation before that projection is still acceptable. The value is
  reported for every iteration on the ``guards:`` line of the log. Raise
  it only deliberately -- a large deviation means the dressed Green
  function is not the Green function of a Hermitian problem. Ignored
  with a warning unless ``flex_hartree_fock = true``.

- ``flex_hf_double_counting``

  **Type :**
  String (``"none"`` or ``"fll_noninteracting"``; case-insensitive;
  default ``"none"``; FLEX mode only)

  **Description :**
  Double-counting correction of the Hartree-Fock term. With ``"none"``
  nothing changes. With ``"fll_noninteracting"`` the static part of the
  self-energy becomes :math:`\Sigma_{\mathrm{HF}}[\rho[G]] -
  \Sigma_{\mathrm{HF}}[\rho_0]`, where :math:`\rho_0` is the
  :math:`T = 0` equal-time density of the bare band at the filling of the
  run and on the :math:`k` mesh of the run. With ``calc_mu = false`` the
  chemical potential is fixed, and :math:`\rho_0` is the :math:`T = 0`
  density at that chemical potential. A degenerate shell at the Fermi level
  shares its electrons equally. Because :math:`\rho_0` is evaluated
  on the :math:`k` mesh of the run, it depends on that mesh. ``sigma.npz``
  gains the members ``hf_double_counting``, ``sigma_hf_dc``, ``hf_dc_mu0``
  and ``hf_dc_n0``, and for a converged run
  :math:`\Sigma_{\mathrm{HF}}[\rho[G]]` = ``sigma_static + sigma_hf_dc``.
  The static part of a seed is brought to the reference of the run. See
  :ref:`flex_hf_double_counting_tutorial` for the seeds, an external field
  and an example. A value other than ``"none"`` requires
  ``flex_hartree_fock = true``. An unknown scheme or a non-string value is
  refused.

- ``flex_guard_policy``

  **Type :**
  String (``"refuse"`` or ``"warn"``; case-insensitive; default
  ``"refuse"``; FLEX mode only)

  **Description :**
  What a guard violation DURING the self-consistency does.
  ``"refuse"`` (default) ends the run, as in previous versions.
  ``"warn"`` logs the violation with its iteration and its location
  (for the density, the deviation and the tolerance; for the bond
  conditioning guard, the channel, the bosonic Matsubara index, the
  q-point and both conditioning numbers) and continues the iteration.
  It is meant for a strongly coupled run that passes through a
  transient excursion near an instability and recovers; read the
  ``guards:`` lines of the log to confirm that the violation decays
  (see :ref:`flex_near_instability`). The checks of the FINAL state are NOT
  covered by the policy: the equal-time density of the final state is
  still refused at ``flex_hf_density_tol``, and a last map that needed
  the policy to finish is refused as well, because that state lies
  inside the instability region instead of passing through it. A solve
  that is exactly singular, or that produces non-finite numbers, is
  refused under either policy. The number of tolerated violations of a
  run is recorded in the outputs as ``flex_guard_violations``, next to
  ``flex_guard_policy``: these are guard-violation EVENTS, not
  iterations -- one per iteration for the density check, one per
  offending (channel, bosonic frequency, q-point) finding for the bond
  guard, so a single iteration can contribute several. Ignored with a
  warning unless
  ``flex_hartree_fock`` or ``longitudinal_bond_channels`` is true.

- ``longitudinal_bond_output_full``

  **Type :**
  Boolean (default value is ``false``; FLEX mode only)

  **Description :**
  Writes the full dynamic bond-resolved spin and charge susceptibilities
  ``chi_s_w`` / ``chi_c_w`` (``ndarray(l, q, I, J)`` over the bosonic
  frequencies) of the last SCF map into the dedicated archive named by
  ``[file.output] longitudinal_bond`` (default ``longitudinal_bond.npz``).
  Adds two ``(Nmat, nvol, ND, ND)`` complex buffers to the persistent
  memory of the bond-resolved solve, which otherwise holds one such buffer
  (the bubble, overwritten in place by the effective interaction) or two
  with ``longitudinal_bond_pairing``; the archive size is logged before
  writing. Ignored with a warning unless
  ``longitudinal_bond_channels = true``. With ``enable_spin_orbital =
  true`` it writes instead the spin-orbital bond archive (schema 4):
  :math:`\chi_B` of the final Green function from one extra
  susceptibility pass, the bond vertex and their provenance, with
  ``green.npz`` as its companion (``[file.output] green`` is required);
  ``IterationMax = 0`` writes no archive. ``hwave_sc`` reads it
  on the dynamic bond path with ``chi0q_mode = "flex"`` (see
  :ref:`sc_so_bond_dynamic`); the static bond path reads the companion
  ``green.npz`` only, through ``[eliashberg] bond_green`` (see
  :ref:`sc_so_bond_green`). Python code reads the archive with
  ``hwave.solver.so_bond_archive.load_so_bond_archive``, and a script
  inspects it with ``numpy.load``. See :ref:`flex_so_bond_archive`.

- ``longitudinal_bond_output_layout``

  **Type :**
  String (``"npz"`` (default) or ``"sidecar"``; case-insensitive; FLEX
  mode only)

  **Description :**
  On-disk layout of the dynamic bond archive. ``"npz"`` writes a single
  file with ``chi_s_w`` / ``chi_c_w`` inside it. ``"sidecar"`` writes the
  index file (everything except the two channels, plus the fields
  ``bond_archive_layout``, ``chi_s_w_file`` and ``chi_c_w_file``) at the
  same path, and each channel as a raw ``.npy`` file next to it
  (``<name>_chi_s_w.npy`` / ``<name>_chi_c_w.npy``). Post-processing
  memory-maps those ``.npy`` files, reading one frequency batch at a
  time, so a large channel member is never fully resident. Meaningful
  only with ``longitudinal_bond_output_full = true`` (no archive is
  written otherwise); a ``"sidecar"`` request without it is ignored with
  a warning. With ``enable_spin_orbital = true`` the sidecars are
  ``<block>.<archive_nonce>.npy`` (one per ``chi_w`` block), and an unset
  key lets the archive choose: ``"npz"`` unless a ``chi_w`` member is above
  the small-array bound :math:`\min(1\,\mathrm{GiB}, \mathrm{cap}/8)` (cap:
  the resolved host cap, ``longitudinal_bond_memory_cap_gb`` or, unset, 0.8
  times the available host memory; with no cap the bound is 1 GiB), then
  ``"sidecar"`` (an explicit ``"npz"`` above the bound is refused). With
  ``longitudinal_bond_memory_cap_gb`` unset that choice depends on the
  memory available on the host; set this key explicitly for files that do
  not depend on the host. See :ref:`flex_so_bond_archive`.

- ``longitudinal_bond_freq_batch``

  **Type :**
  Integer (default: chosen automatically, with ``enable_spin_orbital =
  true`` the largest of 16, 8, 4, 2, 1 that fits the cap; FLEX mode only)

  **Description :**
  Number of bosonic frequencies dressed at once by the bond-resolved
  FLEX (in ``[1, Nmat]``). By default the largest batch that keeps the
  estimated peak memory under ``longitudinal_bond_memory_cap_gb`` is
  used (and, with ``gpu = true``, under the free device memory as
  well); an explicit value is validated against the same cap(s) --
  the host cap always, and the free device memory measured when the
  bond solve starts when ``gpu = true`` -- and refused when it exceeds
  either. Ignored with a warning unless
  ``longitudinal_bond_channels = true``. With ``enable_spin_orbital =
  true`` the automatic batch is the largest of 16, 8, 4, 2, 1 (not above
  ``Nmat``) that fits the cap.

- ``so_bond_layout``

  **Type :**
  String (default value is ``"auto"``; FLEX mode only)

  **Description :**
  The layout of the bond objects of the spin-orbital FLEX with bond
  channels (``enable_spin_orbital = true`` and
  ``longitudinal_bond_channels = true``): ``"auto"`` stores them in the
  :math:`S_z`-packed layout when the input conserves :math:`S_z` and dense
  otherwise; ``"dense"`` forces the dense layout. ``"sz_packed"`` cannot be
  forced; any other value is refused. Read case-insensitively. Set without
  both switches, the key is ignored with a WARNING. See
  :ref:`flex_so_bond_tutorial`.

- ``flex_second_order``

  **Type :**
  String (default value is ``"local"``, which is also the only accepted
  value; FLEX mode with ``calc_scheme = "general"`` only)

  **Description :**
  The second-order part of the FLEX effective interaction on the general
  (full-vertex) path; see :ref:`flex_second_order_kernel` for the
  formulas.

  - ``"local"`` (default) builds the exact LOCAL second order: the
    complete second order of the on-site interaction (``CoulombIntra``,
    ``CoulombInter``, ``Hund``, ``Ising``, ``Exchange``, ``PairHop``,
    ``PairLift`` at :math:`R = 0`), the direct (bubble) skeleton of the
    off-site density terms (``CoulombInter``, ``Hund``, ``Ising`` at
    :math:`R \neq 0`) and every mixed on-site/off-site diagram (the
    off-site vertex enters those in its crossed placement; see
    :ref:`flex_second_order_kernel`). The only
    second-order class it does not carry is the exchange skeleton of TWO
    off-site vertices, which is not representable by a
    :math:`q`-only vertex: full second-order accuracy for an off-site
    interaction additionally needs ``longitudinal_bond_channels = true``.
  - ``"takimoto"`` is **retired** and refused at start-up with a
    message that names ``"local"``. It selected the Takimoto-Hotta-Ueda
    expression, whose second-order (double-counting subtraction) term
    :math:`-\tfrac{1}{4}(\hat{U}^s + \hat{U}^c)\,\bar\chi\,
    (\hat{U}^s + \hat{U}^c)` is not exact at second order for
    multi-orbital and off-site interactions, and whose ring was contracted
    in a non-conserving pair orientation (see
    :ref:`flex_second_order_kernel`). It was the kernel of development versions
    before 2.0.0, so the results of those versions can no longer be reproduced
    by a setting; use an earlier revision for that. A ``sigma_init`` seed
    recorded with ``"takimoto"`` is still accepted, with a warning: if it
    passes the usual seed checks it is only the initial value, and every
    iteration uses ``"local"`` (a run that does not converge can still
    depend on the seed).

  **Applicability:** The key is meaningful for ``mode = "FLEX"`` with
  ``calc_scheme = "general"`` only. The default is applied AFTER FLEX
  resolves ``calc_scheme = "auto"``, so an absent key never raises
  anywhere. An explicit key with an explicit ``calc_scheme = "reduced"``
  is refused at start-up; an explicit key with ``calc_scheme = "auto"``
  that resolves to ``"reduced"`` for the declared interaction set is
  refused with a message naming that resolution (an explicit key never
  promotes ``auto`` to ``general``). A malformed value is refused before
  applicability is examined. In ``mode = "RPA"`` an explicit key is
  ignored with the usual one-off warning about FLEX-only keys; the UHF
  solvers ignore it silently. The selected value is logged once at
  start-up and recorded in every output archive of a general-scheme FLEX
  run (see :ref:`the output reference <rpa_chiq_provenance>`).

  **Degenerate declarations:** Under ``"local"`` an ON-SITE same-orbital row
  (:math:`R = 0`, :math:`\alpha = \beta`) of ``CoulombInter``, ``Hund``,
  ``Ising``, ``Exchange``, ``PairHop`` or ``PairLift`` is refused at
  start-up -- a row with ``rx = ry = rz = 0`` and identical orbital
  indices :math:`\alpha = \beta`. Such a row is not a two-body term: it
  reduces to a one-body level shift, to an effective ``CoulombIntra``, or
  to identically zero. The error
  message names the row and gives the equivalent declaration for that
  type; rewrite the interaction file as the message says.

  **Cost and memory:** ``"local"`` accumulates the second order in
  frequency batches, so the peak of this step is :math:`V_{\rm eff} +
  C/4 + F`, with :math:`C` the size of :math:`V_{\rm eff}` and :math:`F`
  the small compiled interaction factors. ``tests/sc/second_order_cost.py``
  (run from the repository root) times one assembly of
  :math:`V_{\rm eff}` and one FLEX iteration on a 2-orbital and a
  3-orbital input.

  **Convergence:** Compared with development versions before 2.0.0 (the retired
  ``"takimoto"`` kernel) the SCF trajectory can change. On the 2-orbital
  self-consistency fixture (on-site :math:`U`, :math:`U'`, ``Hund`` plus
  off-site :math:`V`, Anderson mixing) both kernels needed the same
  number of iterations (9 without and 11 with ``flex_hartree_fock =
  true``), but that is one observation, not a guarantee; see the
  :ref:`FLEX tutorial <flex_second_order_tutorial>` for what to do when a
  run that converged before does not.

- ``flex_pair_space``

  **Type :**
  String (default value is ``"auto"``; FLEX mode with
  ``calc_scheme = "general"`` only)

  **Description :**
  The pair space of the general FLEX solve. ``"auto"`` solves on the set
  :math:`P` of same-site orbital pairs (both orbitals on the same site and,
  under ``SubShape`` folding, in the same fold copy) when :math:`P` is
  smaller than the set of all :math:`n_\mathrm{orb}^2` pairs, that is when
  ``orbital_site`` declares several sites or the cell is folded. It applies
  without ``enable_spin_orbital`` and without
  ``longitudinal_bond_channels``; those runs, and runs whose orbitals are
  all on one site, solve on all pairs. The results equal the full-space run
  to round-off; the arrays over pairs shrink by about
  :math:`(|P|/n_\mathrm{orb}^2)^2` and the RPA solve by about
  :math:`(|P|/n_\mathrm{orb}^2)^3`. When an interaction entry reaches a
  pair outside :math:`P`, the run solves on all pairs with a WARNING.
  ``"full"`` always solves on all pairs. The value is read
  case-insensitively; any other value is refused. A restricted run writes
  its susceptibility archives in the compact layout of
  :ref:`rpa_chiq_pair_space` unless ``[file.output] chi_full = true``. See
  :ref:`flex_pair_space`.

- ``matsubara_frequency``

  **Type :**
  Integer, List of Integers, or String (default value is ``"center"`` for
  ``mode = "RPA"``)

  **Description :**
  This parameter specifies the indices of Matsubara frequency for which the susceptibility matrix :math:`\chi(\vec{q})` is calculated.
  The value must be one of the following:

    - *an integer value* : a single index value.
    - ``[`` *index* ``]`` : the same as the integer.
    - ``[`` *min*, *max* (, *step*) ``]`` : every *step* index from *min* to *max*. *max* is included if the
      steps reach it. If *step* is omitted, it is assumed to be 1. With a negative *step* the range runs
      downwards from the first entry, and the frequencies are stored in descending order.
    - ``all`` : all indices
    - ``center`` : the zero frequency only (index ``Nmat/2``). ``zero`` is accepted as another name.
    - ``none`` : no frequency is kept. The run finishes, and the stored ``chi0q`` and ``chiq`` hold no frequency.
      ``hwave_sc`` cannot load such a ``chi0q``.

  An error is raised if a selected index is outside ``0`` to ``Nmat-1``, if a range selects no
  index, if *step* is 0, or if a list is empty, has more than three entries or holds a non-integer.
  RPA and FLEX runs also check a value that they do not use (see below).

  When the susceptibility matrix :math:`\chi(\vec{q})` or the irreducible susceptibility matrix :math:`\chi_0(\vec{q})` are stored to files, the values at the specified frequencies are exported.

  By default an RPA run keeps the zero frequency only, which is the static
  susceptibility, and says so in its log. Set
  ``matsubara_frequency = "all"`` to keep every frequency, for example to study
  the frequency dependence or to sum over it. In version 1.0.x the default
  was ``"all"``. A script that takes the zero frequency as ``chiq[Nmat//2]``
  must find it through ``freq_index`` instead; see
  :doc:`../outputfiles/chiq_rpa`.

  This parameter does not act on a ``chi0q`` read from ``chi0q_init``: the
  frequencies stored in that file are used.

  FLEX ignores this parameter, with a warning unless it selects all
  frequencies in ascending order.


- ``coeff_extern``

  **Type :**
  Float (default value is 0.0)

  **Description :**
  This parameter specifies the coefficient :math:`h` of the external field given by the form :math:`\pm h H_{\alpha\beta}(r_{ij})`. The definition of the matrix :math:`H_{\alpha\beta}(r_{ij})` will be provided by an input file. The sign :math:`+` and :math:`-` correspond to spin up and down, respectively.

  With the default 0.0 an Extern file has no effect; set ``coeff_extern`` (e.g. 1.0) to apply it. A declared Extern file is still validated when it is read (orbital indices, header, finite coefficients, Hermiticity), even with ``coeff_extern = 0.0``; see :doc:`../inputfiles/interaction`.

  In spin-orbital mode (``enable_spin_orbital = true``: RPA, the Hartree-Fock FLEX and the Eliashberg solver ``hwave_sc``) the Extern file keeps the physical orbital indices :math:`1, \ldots, N_\text{orbital}` and the same sign rule applies: spin up is shifted by +\ ``coeff_extern``\ ·\ :math:`H_{\alpha\beta}` and spin down by −\ ``coeff_extern``\ ·\ :math:`H_{\alpha\beta}`. The field can be given either here (Extern + ``coeff_extern``) or as on-site entries in the Transfer file, not both: the two add. See :doc:`../inputfiles/interaction`. In spin-orbital mode a value that is not a finite real number (for example ``true`` or ``nan``) is refused by every solver.
  


- ``RndSeed``

  **Description :**
  This parameter has no effect in RPA and FLEX. It is used by UHFr and UHFk.

- ``ene_cutoff``

  **Type :**
  Float (default value is 100.0)

  **Description :**
  This parameter specifies the upper cutoff of the exponent in the Fermi distribution function to avoid overflow during the calculation: the weight of an energy with :math:`(\epsilon - \mu)/T` larger than the cutoff is zero. **Release note:** an energy exactly at the cutoff, :math:`(\epsilon - \mu)/T =` ``ene_cutoff``, is evaluated (its weight is :math:`1/(1 + e^{c})` for the cutoff :math:`c`, :math:`3.7 \times 10^{-44}` for the default); earlier releases set it to zero. An energy that is not a number (NaN) gives a NaN weight; earlier releases counted it as an empty level, so that the chemical potential was computed without it. The chemical potential search now stops with an error in that case. With ``mode = "FLEX"`` this parameter applies to the chemical potential of the non-interacting bands; the occupations of the interacting Green's function use the fixed cutoff 100.

- ``gpu``

  **Type :**
  Boolean (default value is false)

  **Description :**
  When set to true, the main computation (the Green's function, the chi0q
  FFT pair bubble, the spin inflation, and the batched RPA solve; for FLEX
  the whole SCF loop) runs on a GPU via CuPy. When CuPy or a CUDA device is
  unavailable, the solver warns and falls back to the CPU (numpy) path with
  an identical result. Install CuPy as the precompiled binary wheel matching
  your CUDA version (e.g. ``pip install cupy-cuda12x`` for CUDA 12.x); see
  the `CuPy installation guide <https://docs.cupy.dev/en/stable/install.html>`_.
  On the uniform grid, ``flex_hartree_fock = true`` on its own is accepted
  and uses this ordinary GPU path (with ``matsubara_basis = "ir"`` it runs
  on the CPU only and refuses ``gpu = true``); with ``longitudinal_bond_channels = true`` (which
  requires ``flex_hartree_fock = true``) the bond-resolved GPU path
  described under ``longitudinal_bond_channels`` above applies instead.
  With ``enable_spin_orbital = true`` as well, the spin-orbital bond FLEX
  runs on the GPU (:ref:`flex_so_bond_gpu`). **Behaviour change:** earlier
  versions ignored ``gpu = true`` there with a warning and ran on the host.
  With ``gpu_required = true`` a run of that path that would compute on
  the host is refused.

- ``gpu_required``

  **Type :**
  Boolean (default value is false)

  **Description :**
  Strict GPU mode; it acts only together with ``gpu = true`` (with ``gpu =
  false`` the run uses the CPU and this key has no effect). When CuPy is not
  installed or no usable CUDA device is found, the RPA or FLEX run stops
  with an error instead of falling back to the CPU, so a large batch job
  fails fast rather than running much longer on the CPU. For the
  spin-orbital bond FLEX it also refuses a memory admission that would
  compute on the host (:ref:`flex_so_bond_gpu`).

- ``fft_workers``

  **Type :**
  Integer (default value is 1)

  **Description :**
  Number of worker threads for the spatial FFTs (parallelized via
  ``scipy.fft``). The default 1 keeps the serial numpy path, unchanged
  from previous releases (opt-in); -1 uses all cores. The GPU path
  ignores it for the FFTs and the on-device work (the one exception is
  described below). Set a smaller number when running several calculations
  concurrently.
  With ``longitudinal_bond_channels`` the same number also threads the
  host-side batched dressing (solve, conditioning guard, products) of the
  bond channels, including the host-side exact decomposition of the GPU
  conditioning guard; this uses ``threadpoolctl``, which is installed with
  H-wave (without it that work stays serial, with a warning). The results
  agree with the serial ones to rounding error.

  The default is 1 so that results stay bit for bit those of earlier
  releases: ``scipy.fft`` and ``numpy.fft`` round differently, so with any
  other value the results can differ in the last digits (at the level of
  rounding error). For a large RPA or FLEX run on the CPU, set it to the
  number of cores given to the job (for example ``fft_workers = 32`` on a
  32-core allocation; ``-1`` takes every core the operating system
  reports, which can exceed a batch-system allocation). The worker cap
  described below also applies to the host-side bond dressing of
  ``longitudinal_bond_channels``. A negative value follows ``scipy.fft``
  for the FFTs and the bond dressing alike: ``-k`` uses the number of cores
  plus 1 minus ``k`` (``-1`` every core, ``-2`` one fewer), for ``k`` up to
  the number of cores; ``0`` is serial, like ``1``; a value below minus the
  number of cores is refused when the input is read, before any
  computation. FLEX logs the resolved value at the start of the run, in
  the line ``CPU threads: fft_workers = ..., RPA solve pool: up to ...
  workers`` (on the GPU, with bond channels, as the threads of the
  host-side conditioning guard).

  The other CPU thread setting of RPA and FLEX is the environment variable
  ``HWAVE_RPA_THREADS``: the number of threads of the batched RPA solve
  :math:`[1 + \chi_0 W]^{-1}\chi_0`, which is split along the Matsubara
  frequency axis. Unset, empty or 0, it is the smaller of the number of
  cores and 4; any value of 1 or below other than 0 makes the solve serial
  (``-1`` does not mean every core here); a value that is not an integer
  is an error. The pool is used only when the problem is large: the
  matrices of the solve have dimension ``ndx >= 16`` (for example 4
  orbitals in the general scheme, or 8 orbitals in the reduced one) and
  ``nmat * nvol * ndx^2`` is at least :math:`10^6`; smaller solves run
  serially. The pool takes at most ``nmat // 4`` workers, so that every
  worker has at least four frequencies. The same setting also gives the
  threads of the transforms between Matsubara frequency and imaginary time
  (for complex arrays of at least :math:`2^{20}` elements; ``fft_workers``
  covers only the spatial FFTs) and, in FLEX, of the effective interaction
  of the general scheme and of the eigenvalues used in the search for the
  chemical potential (for blocks of dimension 3 or more; these are computed
  on the CPU in GPU runs too). The transforms of the dynamic Eliashberg
  solver of ``hwave_sc``, and of its static solver with ``chi0q_mode =
  "calc"``, use it as well (a GPU run does its transforms on the device). The worker count in the start-up
  log line is the configured upper bound. The threads give the serial
  result bit for bit, except on macOS (arm64) with numpy older than 2, where
  the transforms agree up to rounding. The number of workers is also capped one
  below the thread limit of the loaded OpenBLAS build (its ``MAX_THREADS`` build
  option, for example 64 in the numpy 1.26 wheel): OpenBLAS limits the
  number of threads that call it at once, and a pool above that limit
  crashed it (128 workers did, 64 did not). A request that is reduced logs
  a warning. When the limit cannot be read (another BLAS, or an OpenBLAS
  that does not report it), the cap is 32. The pool and the pinning
  described next need ``threadpoolctl`` 3.1 or later; without it they are
  off and a warning says so.

  ``OMP_NUM_THREADS`` and ``OPENBLAS_NUM_THREADS`` do not set
  ``fft_workers`` or the RPA solve pool. They set the threads of the BLAS
  itself. Around the batched solves and inversions of many small matrices
  (the RPA solve, the Dyson inversion and the chemical-potential search of
  FLEX), H-wave pins the BLAS to one thread, since a multithreaded BLAS
  makes these calls several times slower; there is no need to set
  ``OPENBLAS_NUM_THREADS=1`` for the whole run.

- ``IterationMax``, ``Mix``, ``EPS``

  **Type :**
  Integer (default value is 100), Float (default value is 0.2), and Integer or
  Float (default value is 6); FLEX mode only

  **Description :**
  The maximum number of iterations, the mixing ratio of the new self-energy, and
  the convergence criterion of the FLEX SCF loop. The threshold is
  :math:`10^{-\texttt{EPS}}`, where the fractional part of ``EPS`` is dropped; a
  float smaller than 1 is used as the threshold itself (``EPS = 1.0e-6`` is the
  same as ``EPS = 6``). See :ref:`flex_params`
  and :ref:`subsec:scf_status_flex.dat`.

- ``matsubara_basis``, ``ir_tol``, ``ir_wmax``

  **Type :**
  String (default value is ``"uniform"``), Float (default value is 1e-8), and
  Float (estimated by default); FLEX mode only

  **Description :**
  ``matsubara_basis`` selects the Matsubara axis of the SCF loop: the uniform
  grid of ``Nmat`` frequencies (``"uniform"``) or the sparse intermediate
  representation (``"ir"``, which needs the ``sparse-ir`` package). ``ir_tol``
  (strictly between 0 and 1) and ``ir_wmax`` (positive, in the energy units of the
  Hamiltonian) are the accuracy and the bandwidth of the latter, and are used
  only with ``"ir"``. See :ref:`flex_params`.

- ``sigma_init_on_error``

  **Type :**
  String (default value is ``"warn"``); FLEX mode only

  **Description :**
  What to do when the self-energy of ``sigma_init`` cannot be represented well
  on the IR basis: ``"warn"`` uses it with a warning, ``"abort"`` stops, and
  ``"zero"`` starts from zero. It has an effect only with
  ``matsubara_basis = "ir"``, but any other value is refused on both grids. See
  :ref:`flex_params`.

- ``write_densified``

  **Type :**
  Boolean (default value is true; FLEX mode with ``matsubara_basis = "ir"`` only)

  **Description :**
  ``true`` writes the output files on the uniform grid of ``Nmat``
  frequencies; ``false`` writes them on the sparse nodes. ``false`` with
  ``matsubara_basis = "uniform"`` is refused. See :ref:`flex_params`.

- ``transverse_bond_channels``

  **Type :**
  Boolean (default value is false); RPA mode with ``calc_type = "ring+ladder"`` only

  **Description :**
  ``true`` adds bond channels for the off-site interactions to the transverse
  (ladder) channel. With another ``calc_type`` the key is ignored with a
  warning. See :ref:`algorithm_rpa_sec` for the supported interactions. The
  one-body part must have separate blocks for the two spins without mixing
  them, for example from an ``Extern`` file (``coeff_extern`` may be ``0``);
  a spin-independent one stops with an error.

- ``transverse_bond_max_shells``

  **Type :**
  Integer (not set by default)

  **Description :**
  With ``transverse_bond_channels = true``, the number of off-site shells kept,
  ordered by bond length. By default every shell of the declared interactions is
  kept. A shell with a non-zero coefficient cannot be dropped, and at least one
  such shell must remain; otherwise the run stops with an error.

- ``transverse_bond_memory_cap_gb``

  **Type :**
  Float (default value is 8.0)

  **Description :**
  With ``transverse_bond_channels = true``, the upper limit of the estimated
  memory of the bond channels in GiB. A calculation that would exceed it is
  refused.

- ``mixing_scheme``

  **Type :**
  String (default value is "linear"; FLEX mode only)

  **Description :**
  Self-energy update scheme of the FLEX SCF loop. ``"linear"`` is the
  conventional linear mixing; ``"anderson"`` enables Anderson acceleration
  (Pulay/DIIS-type extrapolation over a short iterate/residual history),
  which reaches the same fixed point in far fewer iterations. Anderson
  acceleration is less sensitive to step-size instability than linear
  mixing, so a somewhat larger ``Mix`` (e.g. 0.3--0.5) can reduce the
  iteration count further. Falls back to a plain linear step automatically
  if the history becomes degenerate. With either scheme the loop can
  converge to a non-causal, unphysical solution; the run then logs a WARNING
  (see :ref:`flex_causality`).

- ``anderson_depth``

  **Type :**
  Integer (default value is 5; FLEX mode only)

  **Description :**
  History depth of the Anderson acceleration. Memory grows by 2*depth
  sigma-sized arrays (kept on the device under GPU execution).

- ``flex_stoner_cap``

  **Type :**
  Float, strictly between 0 and 1 (not set by default; FLEX mode only)

  **Description :**
  Weakens the interaction while an iterate is past the RPA pole. The first
  iterations of a run from :math:`\Sigma = 0` can have a Stoner factor
  :math:`\lambda` (the largest real eigenvalue of
  :math:`-\chi_0(\mathbf{q}, 0) W(\mathbf{q})` over :math:`\mathbf{q}` and
  the channels) above 1 although the solution lies below. The ladders then
  have the wrong sign near the pole, and the loop can need many iterations or
  end on another, non-causal solution (see :ref:`flex_causality`). With this
  option, every iteration with :math:`\lambda \ge 1` multiplies the
  interaction in the RPA ladders of all channels by
  ``flex_stoner_cap``\ :math:`/\lambda`. The second-order term and the
  Hartree-Fock term keep the full interaction. An iteration with
  :math:`\lambda < 1` is not changed, also when :math:`\lambda` exceeds the
  value given here, so a run that never reaches 1 gives the same result as
  without the option.

  ``0.98`` is a good first choice, together with
  ``mixing_scheme = "anderson"``. The value must lie above the Stoner factor
  of the solution, so a value close to 1 also covers solutions near the pole;
  in return, the ladders of a scaled iteration, enhanced by
  :math:`1/(1 - c)` for ``flex_stoner_cap`` :math:`= c`, grow as the value
  approaches 1 (a factor of 50 at ``0.98``).

  The run counts as converged only when the convergence criterion is met with
  the full interaction (with ``flex_hartree_fock = true``, in all three
  consecutive steps). It can fail to get there in two ways:

  - The self-energy settles while the interaction is still scaled. The run
    then stops with a WARNING and ``converged = false``. Either the value is
    too low (the Stoner factor of the solution lies above it or close to it),
    and one closer to 1, such as ``0.995``, may reach the solution, or there
    is no solution below the pole.
  - The interaction is still scaled in some or all of the last iterations
    before ``IterationMax``, without settling. A WARNING says so. Besides a value closer to 1, a
    larger ``IterationMax``, a smaller ``Mix`` or Anderson mixing may help;
    there may also be no solution below the pole.

  When the last iteration of a run was still scaled, none of its results
  should be used: ``sigma`` and ``green`` belong to the scaled interaction,
  and the susceptibilities, which are always written for the full
  interaction, are past the RPA pole.

  Not supported with ``longitudinal_bond_channels = true``.

- ``flex_sigma_hermitian_projection``

  **Type :**
  Boolean (default value is true; FLEX mode only)

  **Description :**
  Projects the self-energy onto
  :math:`\Sigma(\mathbf{k}, i\omega_n) = \Sigma(\mathbf{k}, -i\omega_n)^\dagger`
  after every update of the SCF loop (linear or Anderson mixing, with or
  without ``flex_hartree_fock``) and on a ``sigma_init`` seed:
  :math:`\Sigma \leftarrow [\Sigma(i\omega_n) + \Sigma(-i\omega_n)^\dagger]/2`
  at every :math:`\mathbf{k}`, on the uniform grid or the IR nodes. The
  relation holds exactly for the self-energy of a Hermitian problem and the
  FLEX map preserves it, so a run that is already symmetric changes only at
  rounding level. Without it, a cold start past the bare Stoner instability
  can leave a slowly decaying asymmetric remnant in ``sigma.npz``, or
  converge to a symmetry-broken, non-causal branch
  that is not the self-energy of the Hermitian problem; a
  ``flex_hartree_fock = true`` run refuses such an archive as
  ``sigma_init``. ``false`` restores the unprojected update, and the run
  then warns at its end when the final relative deviation exceeds
  :math:`10^{-6}`. Archives written without the projection (including by
  earlier versions) can be audited with ``hwave_sigma_split --check
  sigma.npz``.


.. _eliashberg_bond_dynamic_config:

``eliashberg`` section
================================

This section is read by ``hwave_sc`` (the linearized Eliashberg equation
solver) and by ``hwave`` itself when ``[mode.param] longitudinal_bond_pairing``
(above) requests the pairing calculation at the end of a FLEX run
("in-process" below).
All its keys are read in any case. A table that writes one of the keys known to
H-wave twice in different case is refused, except by ``hwave_sc`` in spin-orbital mode, which
uses the last one.

The following table lists the general keys. Each of them is described in detail
in :doc:`the tutorial of the Eliashberg solver <../../tutorial/sc-index>`, in
the section linked in the table where there is one.

.. list-table::
   :header-rows: 1
   :widths: 24 24 52

   * - Key
     - Type (default)
     - Description
   * - ``frequency``
     - String (``"static"``)
     - ``"static"`` solves with the interaction at zero frequency,
       ``"dynamic"`` with the frequency-dependent interaction
       (:ref:`sc_dynamic_frequency`).
   * - ``chi0q_mode``
     - String (``"load"``)
     - Origin of the susceptibilities: ``"load"``, ``"calc"`` or ``"flex"``.
       The dynamic solver needs ``"flex"`` (in spin-orbital mode ``"calc"``
       also works), so the key must be set there.
   * - ``chi0q_tensor``
     - String (``"auto"``)
     - How the orbital structure is treated: ``"general"`` (all orbital pairs),
       ``"reduced"`` (orbital-diagonal, an approximation) or ``"auto"``.
   * - ``pairing_type``
     - String (``"singlet"``)
     - ``"singlet"`` or ``"triplet"``. Refused in spin-orbital mode
       (:ref:`sc_spin_orbital`).
   * - ``init_gap``
     - String (``"cos"`` (singlet), ``"p_x"`` (triplet), ``"random"`` (dynamic solver in spin-orbital mode))
     - Form of the starting gap function: ``cos``, ``s``, ``s_ext``,
       ``s_ext_2d``, ``d_x2y2``, ``d_y2z2``, ``d_xy``, ``d_xz``, ``d_yz``,
       ``d_z2``, ``p_x``, ``p_y``, ``p_z``, ``f_x``, ``f_y`` or ``random``.
   * - ``solver_mode``
     - String (``"eigenvalue"``)
     - ``"eigenvalue"``, ``"iteration"`` (power iteration) or ``"both"``.
   * - ``eigenvalue_method``
     - String (``"arnoldi"``)
     - ``"arnoldi"``, ``"subspace"``, ``"shift-invert-gmres"``,
       ``"shift-invert-bicgstab"`` or ``"shift-invert-lgmres"``. Spin-orbital
       mode supports ``"arnoldi"`` only.
   * - ``num_eigenvalues``
     - Integer (10)
     - Number of eigenvalues to compute.
   * - ``max_iter``
     - Integer (1000)
     - Maximum number of iterations.
   * - ``convergence_tol``
     - Float (1e-5)
     - Convergence criterion of the power iteration
       (:ref:`sc_eigen_convergence`).
   * - ``alpha``
     - Float (0.5)
     - Mixing parameter of the power iteration: the weight of the previous
       vector. Used only with ``spectral_shift = "none"``.
   * - ``spectral_shift``
     - Float or string (``"auto"`` for the power iteration, none otherwise)
     - Shift of the spectrum that brings the largest real part to the front: a
       positive number, ``"auto"`` or ``"none"``.
   * - ``sigma_shift``
     - Float (chosen by the solver)
     - Target value of the shift-invert methods.
   * - ``seed_eigenvector``
     - String (not set)
     - ``gap_dynamic.npz`` of an earlier run used as the starting vector;
       dynamic solver only (:ref:`sc_seed_eigenvector`).
   * - ``output_gap``
     - String (``"gap.dat"``)
     - Name of the text file of the gap function, for the static and the dynamic
       solver.
   * - ``output_eigenvalue``
     - String (``"eigenvalue.dat"``)
     - Name of the eigenvalue file, for the static and the dynamic solver
       (:ref:`sc_eigenvalue_dat`).
   * - ``flex_chi_s``, ``flex_chi_c``
     - String (``"chiq_s.npz"``, ``"chiq_c.npz"``)
     - Spin and charge susceptibilities of the FLEX run, read with ``chi0q_mode
       = "flex"``. Refused in spin-orbital mode, which uses ``flex_chiq`` and
       ``flex_chi0q``.
   * - ``flex_green``
     - String (``"green.npz"``)
     - Dressed Green function of the FLEX run, read with ``chi0q_mode =
       "flex"``.
   * - ``flex_sigma``
     - String (``"sigma.npz"``)
     - Self-energy of the FLEX run, read with ``chi0q_mode = "flex"`` in
       spin-orbital mode only
       (:ref:`sc_spin_orbital`).
   * - ``g2_tail``
     - Boolean (true)
     - Static solver: add the high-frequency tail to the frequency sum of the
       pair propagator.
   * - ``spin_free_tol``
     - Float (1e-10)
     - Tolerance, in energy units, of the check that the mean-field band does
       not depend on spin (:ref:`note on mean-field bands <sc_mean_field_band_note>`).
   * - ``accept_up_block_only``
     - Boolean (false)
     - Accept a susceptibility file that holds only the spin-up block
       (:ref:`sc_supported_inter`).
   * - ``zero_chi_s``, ``zero_chi_c``
     - Boolean (false)
     - Set the spin or charge fluctuations to zero to see the contribution of
       the other channel; dynamic on-site solver only
       (:ref:`sc_channel_decomposition`).
   * - ``matsubara_basis``, ``ir_tol``, ``ir_wmax``
     - String, float, float (``"uniform"``, 1e-8, estimated)
     - Frequency grid of the dynamic solver, uniform or ``"ir"``, and the
       accuracy and the bandwidth of the IR basis (:ref:`sc_dynamic_ir_en`).
   * - ``ir_keep_static_chi``
     - Boolean (false)
     - With ``matsubara_basis = "ir"``, treat the frequency-independent part of
       the susceptibilities separately (:ref:`sc_dynamic_ir_en`).
   * - ``gpu``, ``gpu_required``
     - Boolean (false)
     - Run the kernel on a GPU; ``gpu_required = true`` stops the run instead
       of falling back to the CPU (:ref:`sc_dynamic_gpu_en`).
   * - ``fft_workers``
     - Integer (1)
     - Number of threads of the spatial FFTs of the dynamic solver, with the
       same rules as ``[mode.param] fft_workers``.
   * - ``mem_limit_gb``
     - Float (80% of the available memory)
     - Memory limit in GiB of the dynamic solver without bond channels; 0
       removes the limit (:ref:`sc_dynamic_memory_packing`).
   * - ``bond_max_shells``
     - Integer (no limit)
     - With ``bond_channels = true``, the number of off-site shells kept (0
       keeps the on-site channel only) (:ref:`sc_bond_channels_static`). A shell
       with a non-zero coefficient cannot be dropped. Refused
       by the dynamic solver without spin-orbital mode.
   * - ``bond_green``
     - String (not set)
     - Path of the dressed Green function used by the bond calculation; without
       it the static calculation uses the mean-field one
       (:ref:`sc_bond_channels_static`, :ref:`sc_so_bond_green`). Refused by the
       dynamic solver without spin-orbital mode, which reads the FLEX output.
   * - ``bond_diagnostics``
     - Boolean (false)
     - Write additional diagnostics of the static bond calculation; refused in
       spin-orbital mode (:ref:`sc_bond_channels_static`).
   * - ``bond_precondition_atol``, ``bond_precondition_rtol``, ``bond_precondition_dense_limit``
     - Float, float, integer (1e-8, 1e-8, 1024)
     - Tolerances of the consistency check made before the static bond
       calculation, and the matrix size up to which the norm is computed
       exactly; refused in spin-orbital mode (:ref:`sc_bond_channels_static`).
   * - ``bond_coeff_tail``
     - Float (1.0)
     - Weight of the high-frequency tail correction in the static bond
       calculation (:ref:`sc_bond_channels_static`, :ref:`sc_so_bond_static`).
       Without spin-orbital mode the correction is not applied to a Green function
       given by ``bond_green``. The dynamic solver in spin-orbital mode uses it
       with ``chi0q_mode = "calc"``.
   * - ``so_bond_layout``
     - String (``"auto"``)
     - Matrix layout of the spin-orbital bond calculation, ``"auto"`` or
       ``"dense"`` (:ref:`sc_so_bond_static`).

The keys below are described here: first the two keys of the spin-orbital path
(static and dynamic), ``flex_chiq`` and ``flex_chi0q``, then those of the
bond-resolved pairing calculation. ``flex_chiq`` and ``flex_chi0q`` are read
with ``chi0q_mode = "flex"`` by the static path (``frequency = "static"``) and
by the dynamic path (``frequency = "dynamic"``) alike. The estimated peak
memory of the dynamic path is checked against ``[eliashberg] mem_limit_gb``
(see :ref:`sc_spin_orbital_dynamic_memory`); with ``bond_channels = true``
``bond_memory_cap_gb`` is used instead.

- ``flex_chiq``

  **Type :**
  String (default value is ``"chiq.npz"``; ``hwave_sc`` with
  ``[mode] enable_spin_orbital = true`` only)

  **Description :**
  With ``chi0q_mode = "flex"``, the archive of the spinful susceptibility
  :math:`\chi` written by a spin-orbital FLEX run (``[file.output] chiq`` of
  that run), read from ``[file.input] path_to_flex_output`` (falling back to
  ``[file.output] path_to_output``). The key is case-insensitive. The archive
  must carry the spin-orbital tags (``chi_convention = "spin_orbital"``,
  ``index_convention = "spin_block"``); the output of a non-spin-orbital or
  ``calc_scheme = "reduced"`` run is refused. A FLEX run that recorded
  ``scf_converged = false`` gives a WARNING. ``flex_chi_s`` / ``flex_chi_c``
  are refused in spin-orbital mode. See :ref:`sc_spin_orbital`.

- ``flex_chi0q``

  **Type :**
  String (default value is ``"chi0q.npz"``; ``hwave_sc`` with
  ``[mode] enable_spin_orbital = true`` only)

  **Description :**
  With ``chi0q_mode = "flex"``, the :math:`\chi_0` archive of the same FLEX
  run (``[file.output] chi0q`` of that run). Required: a missing archive is
  refused. It is used to check that the vertex of this input reproduces the
  stored :math:`\chi`; a mismatch is refused. The key is case-insensitive.

- ``bond_channels``

  **Type :**
  Boolean (default value is ``false``; post-processing, ``hwave_sc`` only)

  **Description :**
  With ``frequency = "dynamic"`` and ``chi0q_mode = "flex"``, replaces the
  on-site dynamic pairing kernel by the bond-resolved one: the pairing
  vertex is built from a FLEX run's dynamic bond-resolved susceptibilities
  (``S_bond``, ``C_bond`` and the bond-resolved ``chi_s_w`` / ``chi_c_w``)
  instead of ``chiq_s.npz`` / ``chiq_c.npz``. The producing FLEX run must
  have used ``longitudinal_bond_channels = true`` AND
  ``longitudinal_bond_output_full = true`` under a version writing archive
  schema 3 (see the description of ``longitudinal_bond`` in
  ``file.output`` and :ref:`the archive reference <subsec:chiq_rpa>`); an
  older schema-1 archive is refused with a message asking for a re-run, and
  a schema-2 archive is accepted only when the declared off-site
  interactions are symmetric under :math:`R \to -R` on the run's grid.
  Refused together with ``bond_green`` / ``bond_max_shells`` (the Green
  function and the bond topology come from ``path_to_flex_output`` and the
  archive, not from these static-bond-path keys) and ``zero_chi_s`` /
  ``zero_chi_c`` (not implemented on the bond path). Exactly one
  ``pairing_type`` (``"singlet"`` or ``"triplet"``) is solved per
  ``hwave_sc`` run, as on the on-site dynamic path; a second channel is a
  second run with its own ``path_to_output``. See :ref:`the FLEX tutorial
  section on pairing with the bond-resolved vertex
  <flex_bond_pairing_tutorial>` for the memory model, the sparse-ir
  dependency and worked examples. The bond-resolved pairing has no
  ``norb`` restriction; see :ref:`the scope note <sc_bond_channels_static>`
  for how multi-orbital results are validated (issue #239).

  The dynamic path above is that of runs without ``enable_spin_orbital``. In
  spin-orbital mode the archive is the schema-4 one of the spin-orbital FLEX
  (``flex_bond_archive``), ``chi0q_mode = "calc"`` is available as well,
  ``pairing_type`` is refused, and ``bond_max_shells`` is accepted, but with
  ``"flex"`` the resulting channels must be those of the archive; see
  :ref:`sc_so_bond_dynamic`.

  With ``frequency = "static"`` (the default) the key selects the static
  bond-resolved path instead, described in :ref:`the Eliashberg solver
  tutorial <sc_bond_channels_static>`: ``hwave_sc`` builds the bond-resolved
  bubble from a Green function itself (the bare one, or the file named by
  ``bond_green``), with the same bond topology, bond-resolved spin/charge
  vertices and pairing kernel as the FLEX bond gate and the dynamic path
  above. Every off-site ``CoulombInter``, ``Hund``, ``Ising``, ``Exchange``
  and ``PairHop`` row is bond-resolved; ``bond_max_shells`` keeps that many
  off-site shells and refuses a cutoff that would drop a declared nonzero
  coefficient; a nonzero ``R = 0`` ``CoulombInter`` row of an orbital with
  itself is refused (declare it as ``CoulombIntra``). The static path has no
  ``norb`` restriction (single-orbital only before issue #239).

  In spin-orbital mode (``[mode] enable_spin_orbital = true``)
  ``bond_green`` names the ``green.npz`` of a spin-orbital FLEX run with
  ``[mode.param] longitudinal_bond_channels = true``. The path is used as
  given, relative to the working directory (neither ``path_to_input`` nor
  ``path_to_flex_output`` is prepended). The file must be written in
  filling mode (``filling`` set, no ``mu``: the Green function of a fixed-μ
  run is refused because its recorded state differs from this run's) at
  the identical state point of this run:
  the same ``Nmat``, ``T``, ``filling``, band, interaction rows and
  declared bond topology (a row declared with a zero coupling counts).
  ``bond_max_shells`` may differ from the FLEX run's
  ``longitudinal_bond_max_shells`` as long as the resolved bond channels
  agree. When the input conserves :math:`S_z`, a spin-off-diagonal part
  of the file's Green function up to :math:`10^{-12}` (relative to its
  largest entry) is projected out with a WARNING, and a larger one is
  refused. The file's Green function replaces the band's in the bond bubble
  and in the pair propagator of the gap equation. ``bond_coeff_tail``
  (default ``1.0``) controls the bubble tail. Set it to ``0.0`` for the
  earlier uncorrected bubble. The pair propagator has its own ``g2_tail``
  setting. The spin-orbital dynamic bond path takes ``bond_green`` with
  ``chi0q_mode = "calc"`` and refuses it with ``"flex"``, where the Green
  function is the companion of the bond archive. See :ref:`sc_so_bond_green`
  and :ref:`sc_so_bond_dynamic`.

  With ``bond_channels = false`` (both frequencies) an off-site row keeps its
  density (Hartree) part only, as in the RPA ring and the FLEX general path:
  its exchange (Fock) crossing has no exact place in the q-only vertex and is
  left out (earlier versions collapsed it into the vertex, an approximation;
  issue #239). An off-site inter-orbital ``CoulombInter``, ``Hund`` or
  ``Ising`` is named in one WARNING; an off-site ``Exchange`` or ``PairHop``,
  which has no density part, is refused. ``bond_channels = true`` treats every
  off-site row on its bond exactly.

- ``flex_bond_archive``

  **Type :**
  String (default value is ``"longitudinal_bond.npz"``; post-processing
  only)

  **Description :**
  Filename of the dynamic bond archive read by the ``bond_channels = true``
  dynamic path. A relative name is joined to ``[file.input]
  path_to_flex_output`` (falling back to ``[file.output] path_to_output``); an absolute path is used as given
  (``bond_green``, by contrast, is always used as given, relative to the
  working directory).
  The interaction files of ``[file.input.interaction]`` must be those of the
  FLEX run that wrote the archive: the bond vertices they give on the
  archive's channels are checked against the archive's, and a difference is
  refused (the off-site Exchange/PairHop bare pairing term is read from the
  files, the fluctuations from the archive). A ``longitudinal_bond_max_shells``
  of the FLEX run needs no setting here: the shell count is taken from the
  archive's channels.
  In spin-orbital mode the key names the spin-orbital bond archive (schema 4)
  read with ``chi0q_mode = "flex"``, whose companion ``green.npz`` is read with
  it. Band, state, ``Nmat``, interaction and bond channels must all be those of
  this run, so a shell cutoff of the FLEX run must be repeated as
  ``bond_max_shells``. See :ref:`sc_so_bond_dynamic`.

- ``ir_fit_tol``

  **Type :**
  Float (default value is ``0.5``; both entries)

  **Description :**
  With ``matsubara_basis = "ir"``, refusal threshold of the componentwise
  relative residual of fitting the uniform-grid bond vertex onto the IR
  basis (evaluated separately for the spin and the charge contribution of
  every bond-channel block, then maximized). A residual in
  ``[0.1 * ir_fit_tol, ir_fit_tol)`` warns; ``ir_fit_tol = 0`` skips the
  check entirely (the outputs then record the residual as ``nan``). Real
  uniform-FFT archives typically give a 0.1-0.2 componentwise residual with
  the constant retained (``ir_keep_static_chi = true``); independent of
  ``ir_tol``.

- ``parity_leakage_tol``

  **Type :**
  Float (default: unset -- resolves to ``1e-8`` on the uniform grid and
  ``2e-2`` with ``matsubara_basis = "ir"``; both entries)

  **Description :**
  Refusal threshold of the test, made before every solve, that the bond kernel
  commutes with parity (the direct-term-only kernel is the physical one only
  on a definite-parity subspace, so a leakage above this threshold is
  refused rather than silently solved). The IR representation of a
  uniform-FFT archive carries a parity asymmetry of its own, decaying as
  ``Nmat^-2`` (measured 7.6e-3 / 1.3e-3 at Nmat 64 / 128 on a single-band
  test model), which is why the IR default is looser than the uniform
  one. A leakage above ``0.1 * parity_leakage_tol`` warns; the measured
  value is recorded in the outputs as ``bond_parity_leakage``.

- ``bond_memory_cap_gb``

  **Type :**
  Float (default: 80% of the measured free host memory; 8 in the static
  calculation without spin-orbital mode; both entries)

  **Description :**
  Host memory cap of the dynamic bond-resolved pairing step, in binary
  GiB (the existing static-bond key of the same name, reused here as the
  host cap of this path; GPU memory is not covered). Admission is checked
  before the vertex is built and again before the kernel's largest arrays;
  the run (or, in-process, the requested channel) is refused with the full
  memory table when even the streaming residency does not fit. In-process,
  admission also runs once BEFORE the first FLEX map so that a long FLEX
  run is not lost to a pairing-step allocation failure after the fact.

**In-process pairing** (``[mode.param] longitudinal_bond_pairing``, see the
``mode.param`` section above): when a FLEX input sets
``longitudinal_bond_pairing`` to something other than ``"none"``, an
``[eliashberg]`` table in the SAME input file is optional and configures
the pairing step at the end of the FLEX solve; every key of the general
table not listed as post-processing-only above (``num_eigenvalues``,
``max_iter``, ``alpha``, ``convergence_tol``, ``spectral_shift``,
``matsubara_basis``, ``ir_tol``, ``ir_wmax``, ``ir_keep_static_chi``,
``fft_workers``, ``solver_mode``, ...) defaults exactly as it does for
``hwave_sc``; the default ``solver_mode`` of both is ``"eigenvalue"`` (the
singlet kernel of a repulsive model has a negative dominant eigenvalue,
which defeats an unshifted power iteration). A power iteration
(``solver_mode = "iteration"``, opt-in) that does not converge records
``eigen_converged = false`` and ``NaN`` for the eigenvalue (see the
Eliashberg tutorial's "Eigen-solver convergence" section). The same is
recorded when it converges to a state outside the requested channel, when an
eigenvalue solve fails, and when none of the ``num_eigenvalues`` computed
states belongs to the channel (``sector_selection = none``; increase
``num_eigenvalues``). The FLEX run itself still exits normally. In ``eigenvalue_bond_<type>.dat`` the line is
written ``# eigen_converged=<true|false>`` (no spaces; the static
``eigenvalue.dat`` uses ``# eigen_converged = ...``), so test it
whitespace-tolerantly.
``pairing_type`` is refused (the channel(s) are selected by
``longitudinal_bond_pairing`` instead); ``gpu`` / ``gpu_required`` are
ignored (the kernel runs on the FLEX solve's own backend); ``bond_channels``,
``chi0q_mode``, ``frequency``, ``flex_bond_archive``, ``bond_green``,
``bond_max_shells`` are ignored too (an INFO line lists any that are
present -- a shared input file for ``hwave`` then ``hwave_sc`` is a normal
workflow, not a mistake). The ``[file.output]`` keys of the resulting files
are documented under ``file.output`` below.


``continuation`` section
================================

This section is read by ``hwave_tsweep``, which repeats FLEX and
``hwave_sc`` over a series of temperatures (see :ref:`sc_tsweep`). Its
keys are case-sensitive and must be written in the case shown here.

.. list-table::
   :header-rows: 1
   :widths: 24 24 52

   * - Key
     - Type (default)
     - Description
   * - ``temperatures``
     - List of floats (not set)
     - The temperatures, visited in the order written. It takes precedence over
       ``T_start``, ``T_stop`` and ``num``.
   * - ``T_start``, ``T_stop``, ``num``
     - Float, float, integer (required without ``temperatures``)
     - First and last temperature and the number of temperatures.
   * - ``spacing``
     - String (``"linear"``)
     - Spacing between ``T_start`` and ``T_stop``: ``"linear"`` or ``"log"``.
   * - ``warm_start``
     - Boolean (true)
     - Start each FLEX run from the self-energy of the preceding temperature.
       Must be ``false`` in spin-orbital mode.
   * - ``seed_gap``
     - Boolean (true)
     - Pass the gap function of the preceding temperature to each dynamic
       Eliashberg solve as ``seed_eigenvector`` (:ref:`sc_seed_eigenvector`). The
       power iteration (``solver_mode = "iteration"``) and a full diagonalization
       do not use it.
   * - ``run_eliashberg``
     - Boolean (true)
     - Run ``hwave_sc`` after each FLEX run. It needs an ``[eliashberg]``
       section.
   * - ``output_dir``
     - String (``"tsweep"``)
     - Directory of the results; a relative path starts from the directory of
       the input file.
   * - ``summary_file``
     - String (``"lambda_vs_T.dat"``)
     - Name of the summary table in ``output_dir``.
   * - ``resume``
     - Boolean (false)
     - Skip the temperatures already finished; the same as the option
       ``--resume``.


``log`` section
================================

The keys of this section (``print_level``, ``print_step``, ``print_check``) are
used by UHFr and UHFk only. They have no effect in RPA, FLEX, ``hwave_sc`` and
``hwave_tsweep``, and the section can be omitted.


``file`` section
================================

This section consists of ``input`` and ``output`` subsections.
They specify the settings of the input and output files, respectively, on the types of files, the directories to be located or stored, and the names of the files.


``file.input`` section
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The keys ``chi0q_init``, ``trans_mod``, ``green_init`` and ``sigma_init`` (FLEX mode) are case-insensitive (``Trans_Mod`` is read as ``trans_mod``); giving one of them twice with different spellings is an error.

- ``path_to_input``

  **Type :**
  String (default value is ``""`` (blank string))

  **Description :**
  This parameter specifies the directory in which the input files are located.

- ``path_to_flex_output``

  **Type :**
  String (default value is ``path_to_output`` of the ``file.output`` section; ``hwave_sc`` only)

  **Description :**
  This parameter specifies the directory of the FLEX output files that
  ``hwave_sc`` reads with ``chi0q_mode = "flex"``. ``hwave_tsweep`` sets it for
  each temperature.

- ``chi0q_init``

  **Type :**
  String

  **Description :**
  This parameter specifies the filename of the pre-calculated irreducible susceptibility
  :math:`\chi_0(\vec{q})` to be used for the calculation of the susceptibility matrix.
  The input file is in NumPy binary format that corresponds to the output format of
  ``chi0q`` in ``file.output`` section.
  The susceptibility is calculated at the frequencies stored in the file. By
  default an RPA run stores the zero frequency only; write the file with
  ``matsubara_frequency = "all"`` if the others are needed. A compact ``chi0q`` written by a
  general FLEX run on the same-site pair space
  (``chi_orbital_layout = "pairs"``) is refused; write it with
  ``[file.output] chi_full = true`` in that FLEX run.
  The file of a spin-diagonal band does not contain what the spin-flip
  pair slots of a ``general`` ``chiq`` need; a run whose one-body term is
  declared with a spin index leaves them at zero and logs a warning
  (:ref:`rpa_which_array`).

- ``trans_mod``

  **Type :**
  String

  **Description :**
  This parameter specifies the filename of the initial configuration exported from UHFk by the parameter ``file.output.rpa``. It contains the one-body interaction term involving the approximated two-body interaction terms via UHF method. For a UHFk run with a ``SubShape``, see the note under ``green_init``.

  The Eliashberg solver ``hwave_sc`` uses the same band for :math:`\chi_0(\mathbf{q})`, the chemical potential and the Green function of the pairing kernel. It accepts only a spin-independent assembled band (absolute tolerance :math:`10^{-10}` in energy units, adjustable with ``[eliashberg] spin_free_tol``, in which case a band within that tolerance is spin-averaged, but only when ``hwave_sc`` computes :math:`\chi_0(\mathbf{q})` itself, i.e. with ``chi0q_mode = "calc"`` or on the bond path) and refuses a spin-dependent one (issue #88). With ``chi0q_mode = "load"`` the band is not spin-averaged. Outside spin-orbital mode, a loaded ``chi0q`` with separate up and down blocks is averaged if their largest difference is at most :math:`10^{-6}` of the largest element, and refused otherwise. With an external ``bond_green`` the band is not used for the Green function. The same rules apply when the band is built from ``green_init`` or includes an ``Extern`` field. In spin-orbital mode (:ref:`sc_so_bond_green`) the band is still compared with the band recorded in the ``bond_green`` file, and it decides, with the interaction rows, whether the input conserves :math:`S_z`. See the ``chi0q_mode`` notes in the Eliashberg tutorial.

- ``green_init``

  **Type :**
  String

  **Description :**
  This parameter specifies the filename of the initial Green's function for RPA calculation. The file format corresponds to the output file of ``green`` of UHFk. When ``trans_mod`` is specified, ``green_init`` is not used. The one-body band is the ``Transfer`` band plus the Hartree-Fock mean field of the Green function (Hartree and Fock terms of every interaction, built as UHFk builds its mean-field Hamiltonian with ``flag_fock = true``), so it equals the band of the ``trans_mod`` that a UHFk run with ``flag_fock = true`` (the default) writes for the same solution (see :ref:`the mean-field band note of the Eliashberg tutorial <sc_mean_field_band_note>`). For a UHFk solution obtained with ``flag_fock = false``, use its ``trans_mod`` (a Hartree-only band); ``green_init`` would add the Fock term. Before issue #278 the Fock term was left out.

  .. note::

     For both ``green_init`` and ``trans_mod``, use the same ``CellShape``,
     ``SubShape`` and ``enable_spin_orbital`` as UHFk. RPA then reads
     ``green_sublattice`` or ``trans_mod_sublattice`` directly, preserving
     order such as staggered magnetization that the primitive-cell array
     cannot represent (issue #294).

     UHFk sublattice files, and ``green`` files without a sublattice, record
     these settings as ``uhfk_cellshape``,
     ``uhfk_subshape`` and ``uhfk_spin_orbital``; a file written by
     ``hwave.initial`` records the same settings. RPA rejects a different
     cell or spin mode. A different ``SubShape`` requires the primitive
     array to reproduce the full matrix when folded back to the source
     cell. RPA rejects the file when the largest difference exceeds
     :math:`10^{-3}` of the scale of the matrix (an ordered state). The
     scale is 1 for ``green_init``; for ``trans_mod`` it is the largest
     matrix element in real space after removing the mean on-site energy.
     A smaller difference, such as the asymmetry that a converged
     symmetric state keeps at the level of ``EPS``, is dropped with a
     warning. A weak order below this limit is also dropped; keep the
     UHFk ``SubShape`` to retain it.

     A file written without a sublattice has no full matrix to compare
     with. In a run with a ``SubShape``, RPA folds such a file of
     ``hwave.initial``, and refuses that of UHFk, which has no
     ``green_convention``.

     Older files have a sublattice array but no lattice metadata. RPA then
     finds the ``SubShape`` for which the sublattice array gives the primitive
     array, assuming the current ``CellShape`` and ``enable_spin_orbital``,
     reports it in a warning, and applies the same check of the order. If
     more than one ``SubShape`` fits, RPA lists them all and reads the
     primitive array, which for ``green`` requires the ``green_convention``
     marker described below. RPA rejects the file in these cases:

     - no ``SubShape`` fits;
     - more than one fits, and the state is not symmetric for all of them
       within the limit above;
     - the arrays also fit the other setting of ``enable_spin_orbital``, and
       the spin-block order and the spin-orbital order of the indices give
       different matrices;
     - the primitive array is missing.

     Write such a file again with the current UHFk, which records the
     settings.

     Here a ``SubShape`` means a sublattice with more than one cell. This
     includes a ``SubShape`` that is omitted, because it then defaults to
     ``CellShape``.

     The ``green_convention = "green_slot_first"`` marker is required when
     the primitive ``green`` is read and either the UHFk run or the RPA run
     has a ``SubShape``, and for any spin-orbital ``green_init`` on a
     sublattice. Without it the within-cell offsets may be on the other
     orbital, and RPA rejects the file. UHFk writes the marker only when it
     runs with a ``SubShape``: for an RPA run on a sublattice, run the
     current UHFk with the same ``SubShape``.

- ``sigma_init``

  **Type :**
  String (FLEX mode only)

  **Description :**
  This parameter specifies the filename of a ``sigma.npz`` (written by an
  earlier FLEX run) used to seed the FLEX SCF loop instead of Sigma = 0. The
  path is resolved relative to ``path_to_input``. The recorded ``CellShape``
  must match the current run, and so must the array's ``Nmat`` for an
  archive on the uniform grid (an IR-native archive carries its own nodes);
  a mismatch is a fail-fast error. See the FLEX tutorial section "Warm-starting the SCF
  loop" for the sweep workflow. With ``flex_hartree_fock = true`` only a
  ``sigma.npz`` written by such a run (``sigma_convention = "split"``,
  carrying ``sigma_static`` and ``sigma_fluct``) is accepted, the two
  components seed the loop as stored (apart from the projection of
  ``flex_sigma_hermitian_projection``, and from the static part when the
  double-counting correction or its reference differs between the file and
  the run, see
  :ref:`flex_hf_double_counting_tutorial`), and a mean field
  (``trans_mod`` / ``green_init``) given at the same time is refused; a
  legacy or ``"total"`` archive is converted with ``hwave_sigma_split``
  (see :ref:`flex_bond_hf`). On the IR basis (``matsubara_basis = "ir"``)
  a split archive written on the uniform grid or on the IR nodes (any node
  set) is accepted: ``sigma_static`` is carried over exactly and only
  ``sigma_fluct`` is refitted onto the run's nodes (``sigma_init_on_error``
  applies to that fit). An IR run without ``flex_hartree_fock`` seeded from
  a split archive does the same.

  The seed's relative deviation from :math:`\Sigma(\mathbf{k}, i\omega_n) =
  \Sigma(\mathbf{k}, -i\omega_n)^\dagger` is measured on loading, and two
  cases are distinguished. (1) A deviation above :math:`10^{-3}` produces a
  warning, whether ``flex_sigma_hermitian_projection`` is on (the seed is
  projected and the deviation removed is logged) or off (the seed is used
  as is). (2) A non-causal, strongly asymmetric archive that is used as is
  (projection off) with ``flex_hartree_fock = true`` fails the Hermiticity
  check of the equal-time density: it is refused at ``flex_hf_density_tol``
  under ``flex_guard_policy = "refuse"``, and gives a warning under
  ``"warn"``. Audit an archive beforehand with ``hwave_sigma_split --check``.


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

- ``Transfer``, ``CoulombIntra``, ``CoulombInter``, ``Coulomb``, ``Hund``, ``Ising``, ``Exchange``, ``PairLift``, ``PairHop``, ``Extern``

  **Type :**
  String

  **Description :**
  These parameters specify the filenames for the definitions of the corresponding interaction terms. ``Coulomb`` gives ``CoulombIntra`` and ``CoulombInter`` in one file: its rows at :math:`R = 0` on the same orbital are read as ``CoulombIntra``, all others as ``CoulombInter``. It cannot be combined with these two keys. In RPA mode, if none of the two-body interaction terms (CoulombIntra, CoulombInter, Coulomb, Hund, Ising, Exchange, PairLift, or PairHop) is specified, the program only calculates ``chi0q`` and exits.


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

- ``chi0q``

  **Type :**
  String

  **Description :**

  This parameter specifies the name of the file to store the irreducible susceptibility matrix
  :math:`\chi_0(\vec{q})`.
  If it is not set, no output will be generated.

- ``chiq``

  **Type :**
  String

  **Description :**
  This parameter specifies the name of the file to store the susceptibility matrix
  :math:`\chi(\vec{q})`.
  If it is not set, no output will be generated.

- ``chi_full``

  **Type :**
  Boolean (default value is ``false``; FLEX mode only)

  **Description :**
  For a general FLEX run on the same-site pair space (``[mode.param]
  flex_pair_space``), ``true`` rebuilds the full susceptibilities after the
  last iteration and writes ``chi0q``, ``chiq_s``, ``chiq_c`` and ``chiq``
  in the full orbital layout. The rebuild is exact and costs one full
  :math:`\chi_0` and the full-size memory at the end of the run. With
  ``false`` such a run writes the compact layout of
  :ref:`rpa_chiq_pair_space`. Runs on all pairs always write the full
  layout. The key is matched case-insensitively and the value must be a
  boolean. See :ref:`flex_pair_space`.

- ``chiq_s``, ``chiq_c``

  **Type :**
  String (default values are ``"chiq_s"`` and ``"chiq_c"``; FLEX mode only)

  **Description :**
  Names of the files of the spin and charge susceptibilities. FLEX writes both
  files also when the keys are not set. A FLEX run with
  ``enable_spin_orbital = true``, or with a 9-column ``Transfer`` file whose values
  depend on the spin, has no separate spin and charge channels and does not write
  them; nor does a run without iterations (``IterationMax = 0``). See :ref:`subsec:chiq_rpa`.

- ``sigma``, ``green``

  **Type :**
  String (FLEX mode only)

  **Description :**
  Names of the files of the self-energy and of the dressed Green function. If a
  key is not set, that file is not written. ``hwave_sc`` reads the ``green``
  file with ``chi0q_mode = "flex"``, and ``sigma_init`` reads a ``sigma``
  file. In spin-orbital mode ``hwave_sc`` also reads the ``sigma`` file. See :ref:`flex_sigma_npz`.

- ``energy``

  **Type :**
  String (FLEX mode only)

  **Description :**
  Name of the text file with the number of electrons, the spin and the chemical
  potential. FLEX writes no total energy to it. If it is not set, no output
  will be generated.

- ``longitudinal_bond``

  **Type :**
  String (default value is ``longitudinal_bond.npz``; FLEX mode only)

  **Description :**
  Name of the dedicated archive of the dynamic bond-resolved
  susceptibilities, written only when ``longitudinal_bond_channels =
  true`` and ``longitudinal_bond_output_full = true`` in FLEX mode (see
  :ref:`flex_bond_hf`). A name without the ``.npz`` suffix gets it
  appended, as for the other ``.npz`` outputs. It must not resolve to the
  same file as any other output of the run (the collision is refused
  before the calculation starts). With ``enable_spin_orbital = true`` it
  names the spin-orbital bond archive (:ref:`flex_so_bond_archive`):
  ``[file.output] green`` is then required with
  ``longitudinal_bond_output_full = true`` (the archive names that file as
  its companion), the ``green`` file must be in the same directory or
  below it, and without ``longitudinal_bond_output_full = true`` the key
  is ignored with an INFO line.

- ``eliashberg_bond_singlet``, ``eliashberg_bond_triplet``,
  ``eigenvalue_bond_singlet``, ``eigenvalue_bond_triplet``,
  ``gap_bond_singlet``, ``gap_bond_triplet``

  **Type :**
  String (defaults ``eliashberg_bond_singlet.npz``,
  ``eliashberg_bond_triplet.npz``, ``eigenvalue_bond_singlet.dat``,
  ``eigenvalue_bond_triplet.dat``, ``gap_bond_singlet.dat``,
  ``gap_bond_triplet.dat``; FLEX mode only)

  **Description :**
  Output filenames of the in-process bond-resolved pairing step
  (``[mode.param] longitudinal_bond_pairing``, see the ``mode.param``
  section above): the frequency-resolved gap archive, the leading-eigenvalue
  file and the single-frequency gap slice of each requested channel (see
  :ref:`the output reference <subsec:eliashberg_bond_outputs>`). Archive
  names without a ``.npz`` suffix get one appended, as for the other
  ``.npz`` outputs. Each name must not resolve to the same file as any
  other output of the run (the collision is refused before the calculation
  starts).

- ``scf_status``

  **Type :**
  String (default value is ``"scf_status.dat"``; FLEX mode only, RPA does not write it)

  **Description :**
  This parameter specifies the name of the file to store the convergence
  status of the SCF loop (see :ref:`subsec:scf_status_flex.dat`). It is
  written by default, also when the loop did not converge; if it is set to
  an empty string, no output will be generated. The value must be a string,
  and the file must not be the same file as another result file of the run
  (as written, including the ``.npz`` suffix and the default names, ignoring
  case). An input whose other output is named like the status file (for
  example ``energy = "scf_status.dat"``) is refused before any calculation:
  set ``scf_status`` to another name or to ``""``. The key is matched
  exactly.
