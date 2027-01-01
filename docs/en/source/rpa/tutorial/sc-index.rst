==========================================
Tutorial: Eliashberg equation solver
==========================================

This tutorial demonstrates how to use ``hwave_sc``,
the linearized Eliashberg equation solver included in H-wave.
The tool analyzes superconducting instabilities by computing
the leading eigenvalue of the linearized Eliashberg equation
using the bare susceptibility :math:`\chi_0(\mathbf{q})` from H-wave's RPA solver.

The sample files for this tutorial are located in
``docs/en/source/rpa/sample_sc`` directory.


Overview of the workflow
----------------------------

The calculation proceeds in two steps:

1. **RPA calculation** (``hwave``): Compute the bare susceptibility
   :math:`\chi_0(\mathbf{q})` and save it to ``chi0q.npz``.
2. **Eliashberg solver** (``hwave_sc``): Load ``chi0q.npz``, reconstruct
   the Green's function, compute RPA vertices, and solve the
   linearized Eliashberg equation.


Model
----------------------------

This tutorial uses a **two-orbital tight-binding model** on a
two-dimensional square lattice at 3/4 filling.
The Hamiltonian is:

.. math::

   H = \sum_{\mathbf{k},\alpha,\beta,\sigma}
       \varepsilon_{\alpha\beta}(\mathbf{k})\,
       c^\dagger_{\mathbf{k}\alpha\sigma} c_{\mathbf{k}\beta\sigma}
     + U \sum_{i,\alpha} n_{i\alpha\uparrow} n_{i\alpha\downarrow}
     + \frac{1}{2}\sum_{i,\mathbf{R},\alpha,\beta}
       V_{\alpha\beta}(\mathbf{R})\,n_{i\alpha} n_{i+\mathbf{R},\beta}

The on-site repulsion is :math:`U = 0.4`. The inter-site interaction
:math:`V` couples molecules both within and between cells. For example,
``coulombinter.dat`` gives 0.32 between the two molecules in the same
cell and 0.2048 between copies of the same orbital in adjacent cells
along :math:`x`. Each bond is listed in both directions, hence the factor
:math:`1/2`. The on-site terms :math:`V_{\alpha\alpha}(0)` vanish.

This sample is based on the conduction layer model of the organic conductor
:math:`\beta`\ -(meso-DMBEDT-TTF)\ :math:`_2`\ PF\ :math:`_6`,
with transfer integrals obtained from extended Huckel calculations. [1]_


Theory
----------------------------

Spin and charge susceptibilities
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The formulas below use the sample's momentum-only pairing vertex with
``orbital_site = [0, 1]``. See :ref:`sc_bond_site_example` for the effect
of including the exchange of inter-site interactions.

The RPA charge susceptibility :math:`\hat{X}^c` and spin susceptibility
:math:`\hat{X}^s` are given by:

.. math::

   \hat{X}^c = (\hat{I} + \hat{X}^{(0)} (\hat{U} + 2\hat{V}))^{-1} \hat{X}^{(0)}

.. math::

   \hat{X}^s = (\hat{I} - \hat{X}^{(0)} \hat{U})^{-1} \hat{X}^{(0)}

where :math:`\hat{X}^{(0)}` is the bare susceptibility,
:math:`\hat{U}` the on-site interaction matrix,
and :math:`\hat{V}` the inter-site interaction matrix.

Linearized Eliashberg equation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The linearized Eliashberg equation for singlet superconductivity reads:

.. math::

   \lambda_S \Sigma^a_{\alpha\sigma;\beta\bar{\sigma}}(\mathbf{k})
   = -\frac{T}{N_L} \sum_{\mathbf{k}',n',\alpha',\beta'}
   P^S_{\alpha\sigma;\beta\bar{\sigma}}(\mathbf{k} - \mathbf{k}')
   G^{(0)}_{\alpha\alpha'}(\mathbf{k}', i\varepsilon_{n'})
   G^{(0)}_{\beta\beta'}(-\mathbf{k}', -i\varepsilon_{n'})
   \Sigma^a_{\alpha'\sigma;\beta'\bar{\sigma}}(\mathbf{k}')

The pairing interaction for the singlet channel is:

.. math::

   \hat{P}^S = \hat{U} + \hat{V}
   + \frac{3}{2} \hat{U} \hat{X}^s \hat{U}
   - \frac{1}{2} (\hat{U} + 2\hat{V}) \hat{X}^c (\hat{U} + 2\hat{V})

For the triplet channel:

.. math::

   \hat{P}^T = \hat{V}
   - \frac{1}{2} \hat{U} \hat{X}^s \hat{U}
   - \frac{1}{2} (\hat{U} + 2\hat{V}) \hat{X}^c (\hat{U} + 2\hat{V})

For a physical mode in the chosen pairing channel, the linearized
self-consistency condition :math:`\Delta = K\Delta` requires
:math:`\lambda = 1` at the transition. A value :math:`\lambda > 1` signals
an instability of the normal state in that channel. The sign of
:math:`\lambda` alone does not determine the relative signs of the gap components.

``hwave_sc`` implements Arnoldi eigenvalue analysis and self-consistent
power iteration. The symmetry of the initial gap can restrict which
modes the iteration reaches (see :ref:`sc_eigen_convergence`).

.. [1] K. Yoshimi, M. Nakamura, and H. Mori,
   J. Phys. Soc. Jpn. **76**, 024706 (2007);
   `arXiv:cond-mat/0608466 <https://arxiv.org/abs/cond-mat/0608466>`_.


Prepare input files
----------------------------

Parameter file
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Create a TOML parameter file ``input.toml``:

.. literalinclude:: ../sample_sc/input.toml

The file contains the following sections:

``[mode.param]`` section
""""""""""""""""""""""""""""""""

- ``T``: Temperature.
- ``CellShape``: Size of the k-point mesh (32 x 32 x 1 for a 2D system).
- ``Nmat``: Number of Matsubara frequencies (512).
- ``filling``: Electron filling per orbital per spin (0.75 = 3/4 filling).

``[file]`` section
""""""""""""""""""""""""""""""""

- ``[file.input.interaction]``: Specifies files for geometry, transfer integrals,
  and interaction parameters. These files are shared with the RPA step.
  A key that this table does not have (in any case), such as ``CoulombIntr``,
  is refused with an error that lists the valid keys.
- ``[file.output]``: Output directory and filenames for :math:`\chi_0(\mathbf{q})`
  and :math:`\chi(\mathbf{q})`.

``[eliashberg]`` section
""""""""""""""""""""""""""""""""

This section controls the Eliashberg solver. ``hwave_sc`` warns, under
``Configuration keys to correct for hwave_sc``, about the keys of
``[eliashberg]``, ``[mode]`` and ``[mode.param]`` that it does not find: an
unknown name, a key in the wrong section, or a ``[mode.param]`` key written
in another case. The ``[eliashberg]`` keys are read in any case (outside
spin-orbital mode this is new in this version: a key such as
``Bond_Channels`` used to be ignored). A table that writes one key twice in
different case is refused with ``[eliashberg]`` *key* ``is given more than
once with different spellings``, except in spin-orbital mode, where the last
one is used. The in-process pairing of FLEX (``[mode.param]
longitudinal_bond_pairing``) reads this table by the same rule and refuses
such a table too. ``T``, ``Nmat``, ``filling``, ``mu`` and ``coeff_tail`` of
``[mode.param]`` are case-sensitive in every mode. Correct such a key: with
``chi0q_mode = "calc"`` the calculation of :math:`\chi_0(\mathbf{q})`
ignores case and may use the value that the rest of ``hwave_sc`` misses. A
valid key that has no effect in the chosen mode is not listed. Key
parameters:

- ``solver_mode``: ``"eigenvalue"`` (Arnoldi eigenvalue analysis; the
  default -- of ``hwave_sc`` since this version, and of the in-process FLEX
  bond pairing step, ``[mode.param] longitudinal_bond_pairing``),
  ``"iteration"`` (self-consistent power iteration; opt-in, to follow one
  symmetry sector deliberately), or ``"both"``. Any other value is refused
  before the calculation starts (it used to end without a result). The power iteration runs
  with ``spectral_shift = "auto"`` unless told otherwise, and reports an
  eigenvalue only when it converged; see :ref:`sc_eigen_convergence`.
- ``chi0q_mode``: ``"load"`` reads :math:`\chi_0(\mathbf{q})` from the RPA output
  file; ``"calc"`` computes it internally; ``"flex"`` reads the dressed
  susceptibilities from a FLEX run (required for ``frequency = "dynamic"``
  outside spin-orbital mode; see :ref:`sc_spin_orbital_dynamic`).
  ``"calc"`` evaluates :math:`\chi_0(\mathbf{q})` at the zero bosonic
  frequency only, the one frequency the static solve uses, so its memory is
  :math:`O(N_k\,n_d^4)` instead of :math:`O(N_\mathrm{mat} N_k\,n_d^4)`
  (:math:`N_k` k points, :math:`n_d` orbitals, :math:`2N` in spin-orbital
  mode); the result equals the zero-frequency slice of the full-frequency
  bubble to round-off. It writes no chi0q file.

  .. note::

     ``"calc"`` recomputes :math:`\chi_0(\mathbf{q})` with the parameters in
     ``mode.param`` of **this** input file. For the result to be comparable
     with a ``"load"`` run, these must match the run that produced the chi0q
     file — in particular ``coeff_tail`` (Matsubara high-frequency tail
     correction), which changes :math:`\chi_0(\mathbf{q})` at :math:`O(1)`
     for moderate ``Nmat``. Its default ``coeff_tail = 0.0`` (no correction)
     can be poorly converged; production RPA/FLEX runs typically use
     ``coeff_tail = 1.0``. The chi0q file records the value it was produced
     with, and ``hwave_sc`` warns on a mismatch when loading.

  ``hwave_sc`` applies the same Transfer and Extern file checks as RPA
  (non-finite coefficients; for Extern also the orbital indices, the header
  and Hermiticity); see :doc:`/rpa/filespecification/inputfiles/interaction`.

  .. _sc_mean_field_band_note:

  .. note::

     **Mean-field one-body band: assembly.** ``[file.input] trans_mod`` (the
     one-body Hamiltonian written by UHFk) replaces the ``Transfer`` band;
     ``green_init`` adds the Hartree-Fock mean field of its Green function to
     the ``Transfer`` band; an
     ``Extern`` field (``coeff_extern`` times the table) is added on top. With
     ``chi0q_mode = "calc"`` or ``"load"`` (including
     ``bond_channels = true`` without an external ``bond_green``),
     ``hwave_sc`` uses this assembled band for
     :math:`\chi_0(\mathbf{q})`, for the chemical potential and for the Green
     function of the pairing kernel, so all three describe the same
     Hamiltonian. The keys are case-insensitive. Only a spin-independent band
     is supported, because the singlet/triplet pairing kernel has no spin
     index.

     **Spin check and** ``spin_free_tol``. A spin-dependent band (a magnetic
     ``trans_mod`` or ``green_init``, or a finite ``Extern`` field) is refused
     with an error before :math:`\chi_0(\mathbf{q})` is computed or loaded.
     The check is made on the assembled one-body band (``trans_mod``, or the
     ``Transfer`` band plus the Hartree-Fock term of ``green_init``, plus
     ``coeff_extern`` times ``Extern``): its up-up and down-down blocks may
     differ, and its spin-mixing blocks may be nonzero, by at most an
     absolute :math:`10^{-10}` in energy units. This tolerance is the default
     of ``spin_free_tol`` (below), which can raise or lower it. All entries
     must be finite. A band whose :math:`\max|H - H^\dagger|` exceeds
     :math:`\max(10^{-10}, 10^{-6}\max|H|)` is refused; a smaller deviation
     above :math:`10^{-10}` (for example :math:`\pm R` rows rounded
     independently) is replaced by the Hermitian part
     :math:`(H + H^\dagger)/2`, with a warning. The ``green_init`` Green
     function itself must also be spin-independent in every cell (up-up equal
     to down-down, no spin-mixing block) within
     :math:`\max(10^{-10}, \texttt{spin\_free\_tol})` on its dimensionless
     entries: a magnetic ``green_init`` describes a magnetic state, whatever
     the spin direction, and is refused (a magnetic mean-field input is not
     supported by the spin-orbital route either yet, issue #273). A paramagnetic UHF
     solution converged only loosely (for example ``EPS = 6`` from a random
     start) can retain a splitting of order :math:`10^{-5}`; tighten the UHF
     convergence, start UHF from a spin-symmetric state, or raise
     ``spin_free_tol``. A state polarized by a Zeeman field runs with
     ``[mode] enable_spin_orbital = true``; see :ref:`sc_spin_polarized`.

     **Behaviour with** ``load``, **bond and FLEX inputs.** For ``"load"``,
     give the same ``trans_mod`` / ``green_init`` / ``Extern`` as the RPA run
     that wrote the chi0q file; there any deviation from Hermiticity above
     :math:`10^{-10}` is refused instead of being replaced by the Hermitian
     part, because the loaded chi0q was computed on the raw band. Without
     spin-orbital mode, a chi0q file with separate up and down blocks is
     spin-averaged if the largest difference is at most :math:`10^{-6}` of the largest element; a larger
     difference, or a chi0q of a spin-mixing band, is refused. With
     ``chi0q_mode = "flex"``, with ``frequency = "dynamic"``, and with an
     external ``bond_green``, these keys are not used and a warning says so:
     the susceptibilities and the Green function come from the FLEX run or
     from the ``bond_green`` file.

     ``green_init`` **and** ``trans_mod``. The ``green_init`` band is
     :math:`T + \Sigma_{\rm HF}[G]`, the Hartree and Fock terms of every
     interaction built exactly as UHFk builds its mean-field Hamiltonian
     (with ``flag_fock = true``), so ``green_init`` and the ``trans_mod``
     that a UHFk run with ``flag_fock = true`` (the default) writes for the
     same solution define the same band. For a UHFk solution obtained with
     ``flag_fock = false``, use its ``trans_mod`` (a Hartree-only band):
     ``green_init`` would add the Fock term.
     To preserve order that breaks primitive-cell translation symmetry,
     keep UHFk's ``CellShape``, ``SubShape`` and ``enable_spin_orbital``
     settings. Both inputs then use the full sublattice matrices (issue #294).
     (Before issue #278 the ``green_init``
     band left out the Fock term, and ``hwave_sc`` warned when a
     Fock-carrying interaction was present.)

  .. warning::

     **Inputs from a pre-fix** ``calc_scheme = "general"`` **FLEX run.** That
     path built its self-energy from an orbital-pair-transposed bubble, so its
     ``sigma.npz`` and ``green.npz`` are wrong off the orbital diagonal for a
     multi-orbital model. ``chi0q_mode = "flex"`` is not affected — it consumes
     the susceptibilities, which are not — but ``bond_green`` is: it takes the
     FLEX ``green.npz``, so regenerate that from a fixed build. Single-orbital
     runs and the ``"reduced"`` scheme are unaffected. See
     :ref:`the migration warning <flex_general_transpose_fix>`.
- ``frequency``: pairing-vertex frequency treatment. ``"static"`` (default)
  evaluates the pairing vertex at zero bosonic frequency (the Nakano--Kuroki
  Eq. 9 static approximation) and gives a frequency-independent gap.
  ``"dynamic"`` solves the full Matsubara-frequency-dependent Eliashberg
  equation with a frequency-dependent pairing vertex
  :math:`V(\mathbf{q}, i\omega_l)` and gap :math:`\phi(\mathbf{k}, i\omega_n)`;
  it requires ``chi0q_mode = "flex"`` (see
  :ref:`the dynamic-frequency section <sc_dynamic_frequency>` below), except
  in spin-orbital mode, which also accepts ``"calc"`` (see
  :ref:`sc_spin_orbital_dynamic`).
- ``pairing_type``: ``"singlet"`` or ``"triplet"``. Not set in spin-orbital
  mode, where the gap is one spin-orbital matrix (see :ref:`sc_spin_orbital`).
- ``init_gap``: Initial gap symmetry for iteration. The power iteration
  stays in the lattice-symmetry sector of this seed and reports the largest
  real part *of that sector* (see :ref:`sc_eigen_convergence`): set it to
  the form factor of the symmetry you want to follow (``"d_x2y2"`` for a
  :math:`d_{x^2-y^2}` singlet, ``"p_x"``/``"p_y"`` for a triplet, ...), or
  use ``solver_mode = "eigenvalue"``, which is seed-independent, when the
  leading symmetry is not known in advance. A form factor that is itself an
  exact eigenvector of the kernel (possible on small or highly symmetric
  lattices) gives ``NaN`` with the iteration, because the iteration then
  cannot search its sector (see :ref:`sc_eigen_convergence`); use another
  form factor, ``"random"``, or the eigenvalue solver.
  Options include ``"cos"`` (:math:`\cos(k_x+k_y+k_z)`),
  ``"d_x2y2"`` (:math:`\cos k_x - \cos k_y`), ``"random"``, etc.
  The full set of valid form factors is
  ``"cos"``, ``"s"``, ``"s_ext"``, ``"s_ext_2d"``, ``"d_x2y2"``,
  ``"d_y2z2"`` (:math:`\cos k_y - \cos k_z`),
  ``"d_xy"``, ``"d_xz"``, ``"d_yz"``, ``"d_z2"``,
  ``"p_x"``, ``"p_y"``, ``"p_z"``, ``"f_x"``, ``"f_y"``, and ``"random"``.
  For a quasi-two-dimensional cell ``CellShape = [1, Ny, Nz]``
  (:math:`k_x = 0`) the seeds built from :math:`\sin k_x`
  (``"p_x"``, ``"f_x"``, ``"d_xy"``, ``"d_xz"``) vanish identically; use
  ``"p_y"``/``"p_z"`` for the triplet channel, and ``"d_y2z2"`` — which has
  opposite-sign anti-nodes at :math:`(\pi,0)` and :math:`(0,\pi)`, unlike the
  nodal ``"d_yz"`` that vanishes there — for the in-plane :math:`d`-wave.
- ``max_iter``: Maximum number of self-consistent iterations, an integer
  (default ``1000``). A power iteration that reaches it without converging reports no
  eigenvalue (``NaN`` with ``eigen_converged = false``, see
  :ref:`sc_eigen_convergence`). The shifted iteration (the default
  ``spectral_shift = "auto"``) converges more slowly when the leading
  eigenvalue is close to the next one relative to the spectral radius; raise
  ``max_iter`` or use ``solver_mode = "eigenvalue"`` then.
- ``alpha``: Mixing parameter of the power iteration (0 = no mixing, 1 = full
  mixing of old solution). It is applied only without a spectral shift
  (``spectral_shift = "none"``). With a shift (``"auto"``, the iteration's
  default, or a number) it is not applied: the mixing acts as a second
  shift and only slows the run (about twice as many steps at
  ``alpha = 0.5``).
- ``convergence_tol``: Convergence criterion on the gap function.
- ``num_eigenvalues``: Number of eigenvalues to compute in eigenvalue mode,
  an integer (``4`` or ``4.0``; ``"4"`` and ``4.5`` are refused at the start).
  Except for the last case below, it controls only how many eigenvalues are
  listed, not which one is reported as leading. On the dynamic path, when the kernel conserves the
  channel's even-frequency sector, the leading eigenvalue is taken from a
  symmetry-valid solve restricted to that sector (see ``spectral_shift``
  below). On the static non-spin-orbital path, when the kernel commutes with
  parity, it is taken from a solve on the channel's parity sector; a
  successful sector solve prepends that leader as one row to the global
  eigenpairs, which follow parity-reordered (channel parity first) and not
  merged -- normally ``num_eigenvalues`` of them, fewer when the operator
  dimension limits the count (at most the dimension minus 2), so the leader's
  state may appear twice. In both cases the leading largest-real
  eigenvalue does not depend on ``num_eigenvalues``. When the kernel does
  not conserve the sector, the leader is chosen among the computed states, so
  too small a value can leave no state of the channel (``NaN``).
- ``eigenvalue_method``: ``"arnoldi"`` (default), ``"subspace"``, or
  ``"shift-invert-gmres"`` / ``"shift-invert-bicgstab"`` / ``"shift-invert-lgmres"``.
- ``spin_free_tol``: absolute tolerance, in energy units, of the
  spin-independence check of the mean-field one-body band (see the
  ``chi0q_mode`` note above; default ``1e-10``, a finite number
  :math:`\geq 0`). When the measured up/down difference or spin mixing lies
  above ``1e-10`` but within ``spin_free_tol``, ``hwave_sc`` uses the
  spin-averaged band :math:`(H_\uparrow + H_\downarrow)/2`, drops the
  spin-mixing blocks, and logs a warning with both discarded magnitudes.
  Above ``spin_free_tol`` the band is refused. The spin-averaged band is
  available only when ``hwave_sc`` computes :math:`\chi_0(\mathbf{q})` itself
  (``chi0q_mode = "calc"``, or ``bond_channels = true``); with
  ``chi0q_mode = "load"`` a band beyond ``1e-10`` is refused, because the
  loaded chi0q was computed by the RPA run on its own band (use
  ``"calc"``, or regenerate chi0q from a spin-symmetric band). A value
  below ``1e-10`` (for example ``0``) tightens this band check.
  ``spin_free_tol`` has a second use with ``green_init``: the Green function
  itself is checked on its dimensionless entries with the tolerance
  :math:`\max(10^{-10}, \texttt{spin\_free\_tol})`, so the G check is
  floored at ``1e-10`` and is never tightened below it. A ``green_init``
  within that tolerance can still give a band whose spin splitting exceeds
  the band tolerance at large interaction strengths; such a band is refused
  with the band-level message.
- ``g2_tail``: Apply the analytic Matsubara tail correction to the pair
  bubble :math:`G^{(2)}` (default ``true``; as of version 2.0). The bare truncated
  frequency sum misses the leading identity tail (an
  :math:`O(1/N_{\rm mat})` error) and can be slightly indefinite, which
  injects spurious imaginary parts into the reported eigenvalues at small
  ``Nmat``. The correction is asymptotic: it helps when the largest
  retained frequency exceeds the relevant energy scales (the solver warns
  when the Green function still deviates strongly from its tail at the
  window edge -- in that regime the correction can overshoot and passing
  the positivity check does not certify accuracy). Because the added term
  is the identity only at the pair-bubble stage -- not a scalar shift of
  the assembled kernel -- enabling it can legitimately change which
  eigenvalue leads or its distance from a shift-invert target; that is
  corrected physics, not a solver defect. ``false`` reproduces
  results computed before the correction existed.
- ``sigma_shift`` (shift-invert ``eigenvalue_method`` only): the real target
  :math:`\sigma` for the shift-invert eigensolver. In a dynamic run this
  target applies only with ``seed_eigenvector`` (which the ``seed_gap`` of
  ``hwave_tsweep`` sets on each rung that the preceding rung can seed). Without a seed the
  solver warns and uses Arnoldi for the largest real parts (see
  :ref:`sc_dynamic_channels`). In a static run the eigenvalues near
  :math:`\sigma` only fill the
  eigenvalue table: the reported leader is the largest real part of the
  channel, and for a kernel that does not commute with parity the table is
  replaced as well (see :ref:`sc_eigen_convergence`). Ignored (with a
  warning) for the plain
  ``"arnoldi"`` method -- use ``spectral_shift`` there instead.
- ``spectral_shift`` (used by the Arnoldi eigenvalue solver,
  ``eigenvalue_method = "arnoldi"``; and by the power iteration,
  ``solver_mode = "iteration"`` / ``"both"``): a positive number, ``"auto"``, or
  ``"none"``. **Default:** ``"auto"`` for the power iteration
  (``solver_mode = "iteration"``, and the iteration leg of ``"both"``); no
  shift for the eigenvalue solver. ``"none"`` switches the shift off for
  both (the unshifted power iteration of earlier versions, which follows the
  eigenvalue of largest *magnitude* and cannot converge when that eigenvalue
  is negative). The plain ARPACK selection (``which='LM'``) returns the
  eigenvalues of largest *magnitude*; far from a pairing instability, a small
  positive (attractive) leading eigenvalue can be masked by much larger negative
  (repulsive) eigenvalues. Without ``spectral_shift`` the solver checks whether
  the returned set can contain the largest real part (its largest real part
  must not be below its smallest magnitude) and otherwise re-solves for it
  (``eigenvalue_selection = "LR_retry"``). Setting ``spectral_shift`` makes
  the solver request the eigenvalue of largest *real* part directly
  (``which='LR'``; the physical SC eigenvalue,
  :math:`\lambda \to 1` at :math:`T_c`) on the shifted operator
  :math:`A + \sigma I`; the shift is subtracted internally, so the eigenvalues
  you receive/save are the true unshifted ones. In the power iteration the
  shift moves the whole spectrum into the right half-plane so that the
  largest-real-part eigenvalue becomes the dominant one; ``"auto"`` sets
  :math:`\sigma = 1.05\,\rho` from a short power estimate of the spectral
  radius :math:`\rho`. For a strongly complex spectrum (eigenvalues with
  :math:`|\mathrm{Im}\,\lambda|` comparable to :math:`\rho`) a shift of that
  size does not guarantee the largest real part dominates; use
  ``solver_mode = "eigenvalue"`` there. Use ``"auto"`` to set
  :math:`\sigma` from the spectral radius automatically, or give an explicit
  positive :math:`\sigma` larger than the *absolute value* of the most negative
  eigenvalue (so :math:`A + \sigma I` has an all-positive-real spectrum).
  Recommended whenever the leading eigenvalue comes out negative or you scan
  weakly-pairing systems (low pressure, quasi-1D). Note this differs from
  ``sigma_shift`` above (a shift-invert *target*, not a spectral shift). On the
  dynamic path (``frequency = "dynamic"``) the largest-real selection is applied
  automatically for the channel (issue #202): when the kernel conserves the
  channel's even-frequency sector, the leading eigenvalue comes from a
  symmetry-valid solve on that sector's own coordinates (``eigenvalue_selection =
  "LR_projected"``), whose largest-real eigenvalue is num_eigenvalues-
  independent; when it does not conserve the sector and a plain ``arnoldi`` set
  holds no positive channel eigenvalue, or its channel leader's real part is
  below the set's smallest magnitude (so a channel eigenvalue with a larger
  real part may lie outside the set), the solver instead re-solves once with
  ``spectral_shift = "auto"`` (``"LR_retry"``). Both are recorded in
  ``eigenvalue_selection`` (see below). A user-supplied ``spectral_shift``
  applies to the projected and the unprojected solve alike. A seeded
  (eigenvector-continuation, ``seed_eigenvector``) ``arnoldi`` run, such as
  every rung after the first of ``hwave_tsweep``, gets the same projected
  solve and the same automatic re-solve: the seed is only the ARPACK start
  vector and does not change which eigenvalue is reported, the largest real
  part. For a repulsive-dominant temperature scan, a *number* for
  ``spectral_shift`` (the warning of the re-solve prints the shift it used)
  saves the extra solve; ``"auto"`` does not, because sizing its shift takes a
  largest-magnitude solve as well.
- ``gpu``: ``true`` runs the kernel-apply (matvec/matmat, the FFT convolution)
  on the GPU (CuPy) for **both** ``frequency = "dynamic"`` and
  ``frequency = "static"`` (default ``false``). The eigensolver itself (ARPACK
  Arnoldi, power iteration, subspace iteration, shift-invert) always runs on the
  host, because CuPy has no general non-Hermitian eigensolver; only the gap
  vector crosses to the device per iteration. Without a usable CuPy/CUDA device
  the run falls back to CPU with a warning (see the
  :ref:`GPU-execution section <sc_dynamic_gpu_en>` below). ``fft_workers`` is
  ignored on the GPU path.
- ``gpu_required``: Set ``true`` to make ``gpu = true`` strict -- the solver
  raises instead of silently falling back to CPU when CuPy/CUDA is unavailable
  (default ``false``). Honored by the dynamic Eliashberg solver (set it in
  ``[eliashberg]``) and by the FLEX and RPA solvers (set it in
  ``[mode.param]``, alongside their ``gpu`` flag).
- ``fft_workers``: Number of FFT worker threads for the dynamic-mode spatial
  FFTs (default ``1`` = the serial numpy path, unchanged from previous
  releases; ``-1`` uses all cores; ignored on the GPU).
- ``mem_limit_gb``: Host-memory limit (GiB) of the dynamic mode's memory
  guard. By default the guard refuses a run whose estimated peak exceeds 80 %
  of the available memory (the smaller of the node's and the room under the
  job's cgroup limit); a value replaces that limit as given, and ``0``
  disables the guard. See :ref:`sc_dynamic_memory_packing`.
- ``matsubara_basis``: Matsubara-axis representation of the dynamic mode:
  ``"uniform"`` (default, unchanged) or ``"ir"`` (the sparse-ir intermediate
  representation; see :ref:`the IR section <sc_dynamic_ir_en>` below).
- ``ir_tol``: IR basis cutoff accuracy (default 1e-8).
- ``ir_wmax``: real-frequency bandwidth of the IR basis, in the same energy
  units as the Hamiltonian (auto-estimated from the dispersion spectral range
  ``max|eps_k - mu|`` and the interaction scale when omitted; if the estimate
  cannot be formed, the solver fails fast and asks for an explicit value).
  The auto estimate is ``3*(max|eps_k - mu| + interaction)`` -- the spectral
  half-range measured about the chemical potential plus the largest interaction
  scale. The FLEX solver now uses the identical estimator, so a FLEX ->
  Eliashberg pair with an auto ``ir_wmax`` lands on the same IR basis.
- ``ir_keep_static_chi``: ``true`` / ``false`` (default ``false``). When the
  spin/charge susceptibility is static-dominated (large and nearly frequency-
  independent within the sampled window, i.e. the near-critical regime), the
  frequency-independent component the IR compression would otherwise discard as
  the small :math:`O(\beta/N_\mathrm{mat})` :math:`\delta(\tau)` artifact instead
  carries physical weight; dropping it corrupts the leading eigenvalue. If that discarded
  component exceeds the data scale the solver aborts with guidance. Set this to
  ``true`` to retain the static component instead of aborting (alternatively
  lower ``ir_wmax`` or increase the FLEX ``Nmat``).

.. note::

   **Keep** :math:`\beta\,\omega_\mathrm{max}` **above the truncation floor.**
   The ill-conditioning guard on the IR fit only catches a bandwidth that is
   too *large* for the sampling grid; it cannot see the opposite failure. At
   *small* :math:`\Lambda = \beta\,\omega_\mathrm{max}` the fit stays perfectly
   well-conditioned yet the basis is simply too narrow to represent the
   Green function's band edges, so it carries a silent basis-truncation error
   -- of order 1% once :math:`\omega_\mathrm{max}` no longer reaches a
   band-edge single-pole Green function to the requested ``ir_tol``. Keep
   :math:`\beta\,\omega_\mathrm{max}` above that floor: use the automatic
   ``ir_wmax`` estimate (which targets it by construction) or set an explicit
   ``ir_wmax`` :math:`\ge 3\,(\text{bandwidth} + \text{interaction})` as the
   safe lower bound.

Interaction definition files
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The interaction definition files use the Wannier90-like format,
shared with the RPA solver. See :ref:`Ch:Config_rpa` for details.

``Geometry`` (``geom.dat``):

.. literalinclude:: ../sample_sc/geom.dat

Defines a unit cell with 2 orbitals.

``Transfer`` (``transfer.dat``):

.. literalinclude:: ../sample_sc/transfer.dat

Defines the hopping integrals for the two-orbital model.

``CoulombIntra`` (``coulombintra.dat``):

.. literalinclude:: ../sample_sc/coulombintra.dat

On-site Coulomb repulsion :math:`U = 0.4` on each orbital.

``CoulombInter`` (``coulombinter.dat``):

.. literalinclude:: ../sample_sc/coulombinter.dat

Inter-orbital and inter-site Coulomb interactions.


Step 1: Run RPA calculation
----------------------------

First, compute the bare susceptibility by running the RPA solver:

.. code-block:: bash

    $ hwave input.toml

This generates ``output/chi0q.npz`` and ``output/chiq.npz``.
The RPA step takes a few seconds for a 32 x 32 mesh.


Step 2: Run Eliashberg solver
---------------------------------

Next, run the Eliashberg equation solver using the same input file:

.. code-block:: bash

    $ hwave_sc input.toml

The solver performs the following steps:

1. Loads :math:`\chi_0(\mathbf{q})` from ``output/chi0q.npz``.
2. Reads the interaction files and builds the Hamiltonian.
3. Constructs the non-interacting Green's function :math:`G(\mathbf{k}, i\omega_n)`.
4. Computes the RPA charge and spin vertices
   :math:`V_c(\mathbf{q})` and :math:`V_s(\mathbf{q})`.
5. Solves the linearized Eliashberg equation by self-consistent
   iteration and/or eigenvalue analysis.

The output log shows the iteration progress:

.. code-block:: text

    hwave_sc: === Self-consistent iteration ===
    ...
    hwave_sc: Iteration    0: iterate norm = 0.889973, diff = 1.393550e-01
    hwave_sc: Iteration    1: iterate norm = 0.848402, diff = 4.511370e-02
    ...
    hwave_sc: Iteration  284: iterate norm = 0.961079, diff = 4.920622e-07
    hwave_sc: Converged at iteration 285 (contraction rate 0.9485, estimated remaining distance 9.55e-06)
    ...
    hwave_sc: Iteration result: eigenvalue = 0.961079, converged = True, n_iter = 285

followed by the eigenvalue analysis:

.. code-block:: text

    hwave_sc: === Eigenvalue analysis ===
    ...
    hwave_sc: Leading eigenvalues:
    hwave_sc:     0: 0.961079 (|ev| = 0.961079)
    hwave_sc:     1: 0.961079 (|ev| = 0.961079)
    hwave_sc:     2: 0.837896 (|ev| = 0.837896)
    hwave_sc:     3: 0.812195 (|ev| = 0.812195)
    hwave_sc:     4: -0.889340 (|ev| = 0.889340)
    hwave_sc:     5: -1.072771 (|ev| = 1.072771)
    hwave_sc:     6: -1.351573 (|ev| = 1.351573)
    hwave_sc:     7: 0.977706 (|ev| = 0.977706)  [opposite-parity sector]
    hwave_sc:     8: 0.824931 (|ev| = 0.824931)  [opposite-parity sector]
    ...

Here the singlet leader in row 0 agrees with the converged iteration.
Its value :math:`0.961079` is below the instability threshold. The
eigenvalue in row 6, :math:`-1.351573`, has a larger magnitude but is
negative, so it does not signal an instability.

On the static non-spin-orbital path with a parity-commuting kernel
a successful parity-sector solve (see :ref:`sc_eigen_convergence`) puts the
reported leader in row 0 (``match`` 1), and the following rows are the same
global eigenpairs, parity-reordered and not merged -- normally
``num_eigenvalues`` rows, fewer when the operator dimension limits the count
-- so the leader may appear twice; when the sector solve fails, no row is
prepended. The global eigenpairs are listed with those of the **channel
parity** (even for singlet, odd for triplet) first. Eigenvalues tagged
``[opposite-parity sector]`` belong to the other parity sector; for a given
spin channel they are forbidden by the Pauli principle and do **not** represent
a physical instability (see the note on parity below). The last column of
``eigenvalue.dat`` records this as ``match`` (``1`` = channel parity, ``0`` =
spurious).

The triplet channel is computed in the same way with ``input_triplet.toml``,
which uses the same susceptibility and writes ``gap_triplet.dat`` and
``eigenvalue_triplet.dat``:

.. code-block:: bash

    $ hwave_sc input_triplet.toml


Results
----------------------------

Gap function
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The following figures show the gap function :math:`\Sigma_{\alpha\beta}(\mathbf{k})`
in momentum space. With the sample's ``solver_mode = "both"``, the gap file
and its plot use the leading eigenvector from the converged eigenvalue
analysis. The title gives the real part of ``leading_eigenvalue``. If this
analysis fails but the iteration converges, the script warns and uses
the iteration result saved in the gap file. If neither method converges,
the script stops before plotting.

**Singlet channel** (:math:`\lambda \approx 0.96`):

.. figure:: ../sample_sc/gap_singlet.png
   :width: 90%
   :align: center

   Singlet gap function in k-space. Left: intra-orbital component
   :math:`\mathrm{Re}\,\Sigma_{00}(\mathbf{k})`.
   Right: inter-orbital component :math:`\mathrm{Re}\,\Sigma_{01}(\mathbf{k})`.
   The inter-orbital component is about 5 times larger than the intra-orbital one,
   indicating that inter-orbital pairing is dominant.

**Triplet channel** (:math:`\lambda \approx 0.97`):

.. figure:: ../sample_sc/gap_triplet.png
   :width: 90%
   :align: center

   Triplet gap function in k-space. Left: intra-orbital component
   :math:`\mathrm{Re}\,\Sigma_{00}(\mathbf{k})`.
   Right: inter-orbital component :math:`\mathrm{Re}\,\Sigma_{01}(\mathbf{k})`.
   The gap is **odd** under :math:`\mathbf{k} \to -\mathbf{k}` (with the orbital
   transpose), as required for spin-triplet pairing; the inter-orbital component
   is again the larger one.

Eigenvalue spectrum
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The eigenvalue spectrum of the linearized Eliashberg equation is shown below
for both singlet and triplet channels.

.. figure:: ../sample_sc/eigenvalue_spectrum.png
   :width: 70%
   :align: center

   Positive eigenvalue spectrum :math:`\lambda` of the linearized Eliashberg equation.
   The dashed red line indicates :math:`\lambda = 1` (SC instability criterion).
   Filled markers are the **physical** eigenvalues (the gap has the channel
   parity: even for singlet, odd for triplet); open markers are **spurious**
   opposite-parity modes. All physical eigenvalues lie below 1. The two open
   markers above 1 are even-parity solutions of the
   *triplet* kernel, which the Pauli principle forbids for spin-triplet pairing
   (see the parity note below).

The Arnoldi eigenvalue analysis finds multiple eigenvalues.
The figure shows only positive eigenvalues, which are relevant for the
SC instability criterion :math:`\lambda = 1`.
For the singlet channel, the leading **physical** (even-parity) eigenvalue is
:math:`\lambda_S \approx 0.96 < 1`, matching the self-consistent iteration
result for the supplied frequency cutoff.

For the triplet channel, the leading **physical** (odd-parity) eigenvalue is
:math:`\lambda_T \approx 0.97 < 1`. The larger values near
:math:`1.58` and :math:`1.10` that appear in the triplet calculation are
even-parity (spurious) modes and are **not** triplet instabilities. The triplet
leads narrowly (:math:`\lambda_T > \lambda_S`) in the supplied example.

.. note::

   **Check the frequency cutoff before interpreting a crossing.**
   Both solvers can agree for a given kernel while that kernel still
   depends on the number of Matsubara frequencies. At :math:`T = 0.1`
   on the same :math:`32 \times 32 \times 1` grid, doubling ``Nmat`` from
   512 to 1024 moves the triplet eigenvalue across :math:`+1`.

   .. list-table::
      :header-rows: 1

      * - ``Nmat``
        - ``coeff_tail``
        - :math:`\lambda_S`
        - :math:`\lambda_T`
      * - 512
        - 0.0
        - 0.96108
        - 0.97430
      * - 1024
        - 0.0
        - 0.98784
        - 1.00157
      * - 2048
        - 0.0
        - 1.00207
        - 1.01608
      * - 512
        - 1.0
        - 1.01722
        - 1.03152
      * - 1024
        - 1.0
        - 1.01701
        - 1.03130
      * - 2048
        - 1.0
        - 1.01696
        - 1.03125

   To reproduce each row, set ``Nmat`` and ``coeff_tail`` in
   ``[mode.param]`` in **both** input files. Regenerate the static
   susceptibility with ``hwave input.toml``, then run ``hwave_sc`` on
   each input and read the real part of ``leading_eigenvalue``.
   The first row uses the supplied settings. The high-frequency
   correction for :math:`\chi_0` (``coeff_tail = 1.0``) reduces the
   cutoff dependence here. The separate pair-bubble correction
   (``g2_tail``) stays enabled throughout.

Plotting script
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The above figures can be reproduced using the plotting script included
in the sample directory, after both the singlet and the triplet calculations.
The global phase of the gap function is arbitrary; the script chooses it so that
:math:`\Sigma_{00}(\mathbf{k})` is real:

.. code-block:: bash

    $ python plot_results.py


Output files
----------------------------

The solver produces the following files in the ``output`` directory:

``gap.dat``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The converged gap function :math:`\Delta_{\alpha\beta}(\mathbf{k})` in k-space.
Each line contains:

.. code-block:: text

    kx  ky  kz  Re(Δ_00)  Im(Δ_00)  Re(Δ_01)  Im(Δ_01)  Re(Δ_10)  Im(Δ_10)  Re(Δ_11)  Im(Δ_11)

where :math:`\alpha, \beta` are orbital indices.

.. _sc_eigenvalue_dat:

``eigenvalue.dat``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The eigenvalues of the linearized Eliashberg equation:

.. code-block:: text

    # Iteration eigenvalue
    # iteration_converged = true
    # solver_mode='both' with spectral_shift='auto': ... (abridged)
    9.61078565e-01
    # eigen_converged = true
    # leading value: the largest real part of the 'singlet' parity sector, ...
    # leading_eigenvalue = 9.61078596e-01 -3.64203336e-12
    # Eigenvalue analysis
    # index  Re(eigenvalue)  Im(eigenvalue)  |eigenvalue|  match(1=channel-parity)
       0  9.61078596e-01 -3.64203336e-12  9.61078596e-01 1
       1  9.61078596e-01 -3.64174908e-12  9.61078596e-01 1
       2  8.37896272e-01 -3.65082177e-12  8.37896272e-01 1
       ...

(``solver_mode = "both"``: the scalar under ``# Iteration eigenvalue`` is the
iteration's value; the reported leader is the ``# leading_eigenvalue`` line,
i.e. row 0 of the table.) The ``# leading_eigenvalue = <Re> <Im>`` line uses
the static file's ``key = value`` style with spaces; ``hwave_tsweep`` reads it
first and falls back to row 0 for files without it (dynamic files, older
outputs). The trailing ``match`` column is ``1`` when the eigenvector has the channel's
parity (a physical singlet/triplet gap) and ``0`` for a spurious opposite-parity
mode (see the parity note above). Older output files without this column are
read unchanged. The ``# eigen_converged = <true|false>`` line follows the
first header line; see :ref:`sc_eigen_convergence`.

.. _sc_eigen_convergence:

Eigen-solver convergence (``eigen_converged``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Every solver path -- static and dynamic ``hwave_sc``, the bond entries
(``bond_channels = true``, and the in-process FLEX pairing step), the IR
basis and the spin-orbital solvers -- reports the leading eigenvalue under one
contract.

**What is reported.**

- **The largest real part** of the kernel's spectrum (the physical pairing
  eigenvalue, :math:`\lambda \to 1` at :math:`T_c`), not the largest
  magnitude. The eigenvalue solver (``solver_mode = "eigenvalue"``) re-solves
  for it when its largest-magnitude set cannot contain it
  (``eigenvalue_selection = "LR_retry"``). If an ARPACK solve fails (does
  not converge, stops with another ARPACK error, or returns non-finite
  eigenvalues) -- the first largest-magnitude solve, the shift-invert
  preliminary or solve, or the largest-real-part (re-)solve with its auto
  shift probe -- an operator of dimension at most 2000 is diagonalized
  densely (``"dense-LR"``); a larger one reports ``NaN`` with
  ``eigen_converged = false`` and ``eigenvalue_selection = "not-converged"``
  -- the largest-magnitude value is never passed off as the leading one. The
  dynamic projected channel solve follows the same contract on the channel
  sector's own coordinates (the dense fallback diagonalizes the sector, whose
  dimension is about a quarter of the full one). An exactly zero kernel is not a
  failure. Depending on the build, ARPACK can stop with its "starting
  vector is zero" error or return only zeros from the unshifted
  largest-magnitude solve. In either case, and before a solve with an explicit
  shift, the solver checks the unshifted operator itself: independent random
  vectors must all have exactly zero images and, up to dimension 2000, so must
  every column of the matrix. For an exactly zero operator the static,
  spin-orbital and projected dynamic eigenvalue solvers report every
  eigenvalue as 0 and converged at any dimension, provided that the requested
  channel has states. The selection is ``"null-operator"`` (a projected
  dynamic run keeps ``"LR_projected"`` and says so in its
  ``# eigenvalue listing`` line; a static spin-orbital run without bond
  channels does not print the label). The power iteration
  (``solver_mode = "iteration"``) cannot start on such a kernel and
  reports ``NaN`` with ``eigen_converged = false``; only a static
  spin-orbital run with bond channels that iterates each :math:`S_z` sector
  separately reports a zero sector as 0 and converged. An unprojected dynamic
  eigenvalue run on such a kernel reports ``NaN`` with ``eigen_converged = false`` and
  ``"not-converged"``: a shift-invert run with ``seed_eigenvector`` cannot
  track a branch with the arbitrary placeholder vectors, and a requested
  channel with no states (e.g. a one-orbital triplet at a single k-point) has
  no eigenvector to report. On
  the static non-spin-orbital path with a parity-commuting kernel a failed
  global solve only empties the listing: the leader still comes from the
  parity-sector solve. When that kernel does not commute with parity, a failed
  shift-invert solve is replaced by an Arnoldi solve for the largest real
  parts, and ``NaN`` is reported only if that fails too or finds no
  eigenvector of the channel. A seeded shift-invert run (``seed_eigenvector``)
  reports the seed-tracked branch by design and says so in its outputs (see
  :ref:`sc_seed_eigenvector`); a seeded ``arnoldi`` run reports the largest
  real part like an unseeded one.
- **The requested channel** (``pairing_type``). On the static
  non-spin-orbital path, when the kernel commutes with parity (the
  centrosymmetric case):

  *How the leader is obtained.* The reported leader and its gap always come
  from a separate solve on the channel's parity sector, in that sector's
  own coordinates, with the same largest-real-part rules -- whatever the
  global eigen-analysis set holds (it may contain a channel eigenpair of
  large magnitude but not the channel's leader). The sector solve is a
  largest-real-part Arnoldi solve that honours ``spectral_shift``; with
  ``eigenvalue_method = "subspace"`` or a shift-invert method, only the
  global table uses that method.

  *How it is recorded.* The leader is written as row 0 of the table of
  ``eigenvalue.dat`` (``match`` 1) and as the machine-readable line
  ``# leading_eigenvalue = <Re> <Im>``; the ``# leading value: ...`` comment
  line says where it comes from. The global eigenpairs follow with their
  ``match`` column, parity-reordered (channel parity first) and not merged:
  normally ``num_eigenvalues`` rows, fewer when the operator dimension
  limits the count, so the leader's state appears again when the global set
  contains it. When the sector solve fails, no row is prepended.

  When the kernel does not commute with parity, the sector cannot be
  solved on its own. The static solver looks for the leading eigenpair
  with predominantly the requested parity. For a largest-magnitude
  Arnoldi set, it retries by largest real part if no eigenpair matches
  or if the best match's real part is below the smallest magnitude in
  the set. The sets of ``eigenvalue_method = "subspace"`` and of the
  shift-invert methods cannot rule out a larger real part among the
  eigenvalues they leave out, so the solver always replaces them with an
  Arnoldi solve for the largest real parts. Such a retry replaces the
  whole table, including the eigenvalues found near ``sigma_shift``; a
  WARNING and an ``# eigenvalue listing: ...`` comment line in
  ``eigenvalue.dat`` say so. A shift-invert solve that failed is replaced in
  the same way. If the final set has no match,
  the result is ``NaN`` with ``eigen_converged = false``.
  The dynamic solvers select within
  the channel as described in :ref:`sc_dynamic_channels` (an eigenvalue
  run whose computed eigenpairs include none of the channel reports
  ``NaN``), and the
  spin-orbital solvers work on the antisymmetric space.
- **A power iteration reports a value only when it converged.** The value is
  the *signed* Rayleigh quotient
  :math:`\langle\phi|K\phi\rangle/\langle\phi|\phi\rangle` of the converged
  iterate (validated by its residual), equal to the eigenvalue solver's
  result to the iteration's tolerance -- never the unsigned norm of the
  iterate. The stopping rule takes the contraction rate into account: the
  remaining distance to the fixed point is estimated as
  ``diff / (1 - rate)`` from the last few iterate differences, and the run
  stops only when that estimate is below ``convergence_tol`` (a difference
  that is not shrinking -- a slow drift -- never stops it). A residual
  check scaled by the kernel's spectral radius, not by the value being
  checked, rejects Rayleigh values that are not eigenvalues; a value beyond
  the spectral radius is never reported.
- **The initial gap must be able to search its sector.** If ``init_gap``
  (after the channel's parity projection) is an exact eigenvector of the
  kernel (residual below ``1e-8`` of the spectral radius) or is annihilated
  by it, the power iteration can never leave that mode and cannot tell
  whether another mode of the same symmetry has a larger real part. It is
  not perturbed (a perturbation would leave the lattice-symmetry sector of
  ``init_gap``); the run reports ``NaN`` with ``eigen_converged = false``
  and the WARNING "the iteration seed is an eigenvector of the kernel
  (lambda = ...), so the power iteration cannot search its symmetry sector
  for the largest real part".
  Use ``solver_mode = "eigenvalue"`` or a different ``init_gap`` (one that
  mixes several modes of the symmetry, e.g. ``"random"``, or a form factor
  that is not an exact eigenvector). No power iteration runs then, and the
  comment line of ``eigenvalue.dat`` says so ("no power iteration ran,
  because the initial gap is an eigenvector of the kernel ..."). In a
  static run with ``solver_mode = "both"`` the eigenvalue analysis is not
  affected: only the iteration's block of ``eigenvalue.dat`` records ``NaN``,
  with ``iteration_converged = false``, while ``eigen_converged`` is that of
  the analysis, and so is the written gap if the analysis succeeds (the
  dynamic solver runs only the eigenvalue analysis for ``"both"``). This is
  common on small cells: on a 2x2 cell ``"d_x2y2"`` is the only function of
  its symmetry. A converged vector that the kernel
  annihilates is not a pairing eigenvalue either and is reported as ``NaN``.
- **When the power iteration does not converge** -- it reached ``max_iter``,
  or the converged vector failed the residual check -- the eigenvalue is
  written as ``NaN`` and ``eigen_converged = false`` is recorded. Where it
  is recorded:

  * static ``eigenvalue.dat``: the line ``# eigen_converged = false`` (with
    spaces around ``=``);
  * dynamic ``eigenvalue.dat`` (on-site, bond and spin-orbital) and the
    in-process ``eigenvalue_bond_<type>.dat``: the line
    ``# eigen_converged=false`` (no spaces), and the token
    ``eigen_converged=false`` in the first line of the dynamic ``gap.dat``;
  * the npz key ``eigen_converged`` of ``gap_dynamic.npz``,
    ``eliashberg_bond_<type>.npz`` and the spin-orbital ``gap.npz``;
  * the in-process FLEX pairing step: ``pairing_<type>_eigen_converged``
    next to ``pairing_<type>_eigenvalue``.

  A run that determined an eigenvalue of the channel records ``true`` in the
  same places. Because the static
  and dynamic text files differ in spacing, test the line with a
  whitespace-tolerant check: take the text after ``eigen_converged``, strip
  ``=`` and blanks, and compare with ``true``/``false``.
- **What the WARNING and the written gap mean.** The WARNING states why no
  value was reported, and a comment line in ``eigenvalue.dat`` repeats it.
  With ``solver_mode = "iteration"`` the gap written with a ``NaN`` is the
  last iterate, **not a converged eigenvector** of the requested channel. If
  no iteration ran, it is the initial gap: either because ``max_iter = 0``
  (which the bond-resolved solvers refuse, except the static one without
  spin-orbital coupling), or
  because the initial gap is itself an eigenvector (see above; it is then a
  mode of its symmetry sector, not necessarily the leading one). In a
  static ``"both"`` run the gap is that of the eigenvalue analysis when the
  analysis succeeds, whatever the iteration did, and the iteration's (its
  converged gap, last iterate or initial gap) when the analysis fails. When ``max_iter`` ran out while the iterate was still
  converging, the WARNING gives the estimated number of steps needed (from
  the observed convergence rate); when it was not converging at all, it says
  so -- a leading eigenvalue that is itself complex (a complex-conjugate
  pair) can never be reached by a power iteration, and ends in ``NaN`` at
  ``max_iter`` whatever its value. If the iterate was then in a
  sign-alternating two-cycle, the WARNING says so: the dominant eigenvalue of
  the iterated operator is negative. This only happens without a sufficient
  shift (``spectral_shift = "none"`` or a small explicit one); the run is
  not stopped early on it, because a tiny component of a positive dominant
  mode may still be growing. Use ``solver_mode = "eigenvalue"`` in these
  cases.

**Defaults and why.** ``hwave_sc`` and the in-process FLEX bond pairing
step both default to ``solver_mode = "eigenvalue"`` (``hwave_sc``'s default
was ``"iteration"`` before this version). The ARPACK solver searches the
whole spectrum for the largest real part and needs no shift, no seed and no
iteration budget. The power iteration is kept as an opt-in. When used, it
runs with ``spectral_shift = "auto"`` by default: without a shift it follows
the eigenvalue of largest *magnitude*, which for a repulsive interaction is
a negative mode, so it either never converges or converges to the wrong
mode. The shift :math:`\sigma \approx 1.05\,\rho` (:math:`\rho` the
spectral radius) makes the largest real part dominant, at the cost of a
slower iteration when the leading eigenvalue is close to the next one
compared with :math:`\rho` (roughly
:math:`(\lambda_1+\sigma)/(\lambda_1-\lambda_2)\,\ln(1/\mathrm{tol})` steps;
``alpha`` is not applied on top of a shift).

In the dynamic solver a converged iteration also has to end in a state of the
requested channel. When it converges to a state without more than half of its
weight in the channel, the value is ``NaN`` with ``eigen_converged = false``
(see :ref:`sc_dynamic_channels`).

**What the power iteration guarantees.** A value it reports with
``eigen_converged = true`` is the largest real part of the kernel *within
the symmetry sector of its initial gap*, to the stated tolerance -- except
when a mode with a larger real part is present in the seed only at a tiny
level and grows slowly (a small gap, a large shift, or a strongly
non-normal kernel): no finite number of steps can exclude such a
component. The way to hit this is a seed that is already close to an
eigenvector of a *non-leading* mode (but not an exact one): on randomized
test kernels, 4--6 % of the runs started from such near-eigenvector seeds
(residuals between 1e-10 and 1e-1) converged to the seed's mode instead of
the largest real part at ``convergence_tol = 1e-5`` (8--9 % at ``1e-3``).
Near-eigenvector seeds of a non-leading mode are the main risk; from generic
seeds a wrong value is rare and limited to a nearly degenerate pair or a
slowly growing component -- for example the second member of a nearly
degenerate pair, within about ``10 * convergence_tol`` of the leader.
Whenever the iteration cannot certify its value by the rules above (exact
eigenvector seed, no convergence by ``max_iter``, failed residual check, or in
the dynamic solver a state outside the channel), it reports ``NaN``.

**Iteration or eigenvalue solver?** Use ``solver_mode = "eigenvalue"`` (the
default) for production values of :math:`\lambda` and for :math:`T_c` scans
(``hwave_tsweep`` requires it). It searches the whole spectrum. The power
iteration finds the largest real part **only within the symmetry sector of
its initial gap** (``init_gap``): a mode of another lattice symmetry is never
reached from that seed, and an ``init_gap`` that is itself an eigenvector
gives ``NaN`` (see above). Example: on the static test model of
``tests/sc/legacy_golden`` -- one orbital on a 4x4 square lattice with
nearest-neighbour hopping 1 and a diagonal hopping 0.5 along (1, 1), on-site
``U = 4``, half filling, ``T = 1``, ``Nmat = 128``, singlet channel -- the
default ``init_gap = "cos"`` makes the iteration converge to 0.17551, while
the eigenvalue solver reports 0.23771, the singlet leader of another lattice
symmetry. Use the iteration to follow one symmetry deliberately: set
``init_gap`` to that symmetry's form factor (``"d_x2y2"``, ``"p_x"``, ...;
see ``init_gap`` above), and check its result against ``solver_mode =
"both"`` or ``"eigenvalue"`` once. Only the channel parity is re-projected
at every step; for a kernel with the lattice's point-group symmetry, the
point-group symmetry of ``init_gap`` is also preserved in exact arithmetic,
but round-off can seed another irreducible representation, which then grows
if its eigenvalue is larger. In practice the seed's symmetry decides: on a
two-orbital 32x32 model
the default s-like seed (``"cos"``) has no overlap with the
:math:`d_{x^2-y^2}`-like singlet leader 36.82, so the iteration converged to
34.108, the second eigenvalue of the even (singlet) parity; started from
``init_gap = "d_x2y2"`` it gives 36.82.

**Exit status.** The ``hwave_sc`` command exits with status ``3`` when the
reported leading eigenvalue is ``NaN`` -- after writing every output. One
``hwave_sc`` run solves exactly one pairing channel (``pairing_type``), so
the status refers to that channel. With the default ``solver_mode =
"eigenvalue"`` the status is ``3`` only when an ARPACK solve (the first
largest-magnitude solve or the largest-real-part solve) failed on an
operator too large for the dense fallback, or no eigenpair of the channel
could be obtained (for the dynamic solver: no computed eigenpair of the
channel, ``sector_selection = "none"``). With
``solver_mode = "iteration"`` it is
``3`` whenever the iteration could not certify a value. In a static run
with ``solver_mode = "both"`` the reported value, ``eigen_converged`` and the
exit status follow the eigenvalue analysis (its leading eigenvector is the
written gap when it succeeds, the iteration's gap when it fails); the
iteration's own verdict is recorded as ``# iteration_converged =
<true|false>`` in its block, and a non-converged iteration alone does not
change the exit status. ``hwave_tsweep`` treats a rung whose leading
eigenvalue is ``NaN`` (or that records ``eigen_converged = false``) as an
Eliashberg error and does not chain its gap as the next rung's seed. To
solve singlet and triplet, run ``hwave_sc`` once per channel and test each
status. The ``hwave`` command of a FLEX run with the in-process pairing step
keeps exit status ``0`` whatever the pairing result -- the FLEX results are
valid -- even when one or both requested channels
(``longitudinal_bond_pairing = "both"``) did not converge: each channel then
records its own ``eigen_converged`` and logs its WARNING, and a pipeline
must test ``eigen_converged`` per channel.

**Blocks of the static** ``eigenvalue.dat`` **per solver_mode** (as written
by this version):

- ``"eigenvalue"`` (the default): ``# Iteration eigenvalue`` (kept for
  compatibility; the value under it is the eigenvalue analysis' leader),
  ``# eigen_converged = ...``, on the static non-spin-orbital path a
  ``# leading value: ...`` line naming the channel's parity-sector solve
  (for a kernel that does not commute with parity, instead an
  ``# eigenvalue listing: ...`` line if the table was replaced),
  the value (the leader from the eigenvalue analysis), ``# leading_eigenvalue = <Re> <Im>``, then
  ``# Eigenvalue analysis`` and the spectrum table (row 0 = the leader).
- ``"iteration"``: ``# Iteration eigenvalue``, ``# eigen_converged = ...``,
  comment lines describing the value (shift, convergence), the value. No
  spectrum table.
- ``"both"``: ``# Iteration eigenvalue``, ``# iteration_converged = ...``,
  the iteration's comment lines and value, then ``# eigen_converged = ...``
  (the eigenvalue analysis'), the ``# leading value: ...`` or
  ``# eigenvalue listing: ...`` line as above,
  ``# leading_eigenvalue = <Re> <Im>``, ``# Eigenvalue analysis`` and the
  spectrum table (row 0 = the leader). With bond channels, the
  ``lambda_rayleigh_gap_source`` provenance line says which gap
  ``lambda_rayleigh`` was evaluated at.

The dynamic ``eigenvalue.dat`` files (on-site, bond, spin-orbital) and
``eigenvalue_bond_<type>.dat`` have one layout for every solver_mode:
``# Dynamic Eliashberg leading eigenvalue``, ``# eigen_converged=...``,
further ``#`` header and comment lines, the leading value, and the spectrum
table only for the eigenvalue solver.

.. important::

   **Migration and default changes**

   Earlier versions reported the *unsigned norm* of the last power iterate as
   the eigenvalue even when the iteration did not converge. On a
   repulsive-dominant kernel -- the singlet channel of the repulsive Hubbard
   model, whose largest-magnitude eigenvalue is a negative on-site s-wave
   mode -- the unshifted damped iteration falls into a sign-alternating
   two-cycle and wrote :math:`|\lambda_-|\,(1-\alpha)/(1+\alpha)` (one third
   of the negative mode's magnitude at the default ``alpha = 0.5``) with the
   repulsive mode as the gap.

   **Affected results.** Runs with ``solver_mode = "iteration"`` -- before
   this version the default of ``hwave_sc`` and of the in-process FLEX bond
   pairing step, so every input without an explicit ``solver_mode`` -- and
   no ``spectral_shift``. Indicators in old output files: no
   ``eigen_converged`` entry at all (every output written before this
   version); a log line ``Failed to converge after N iterations`` (with
   ``N = max_iter``); a gap whose on-site (``R = 0``) component is large and
   does not decay at high Matsubara frequency, or whose sign pattern is that
   of the repulsive s-wave mode; and a value close to one third of the
   magnitude of the most negative eigenvalue (compare with an ``solver_mode
   = "eigenvalue"`` run with ``num_eigenvalues`` large enough to list it).
   Results from ``solver_mode = "eigenvalue"`` (or ``"both"``, whose
   eigenvalue block is independent) are unaffected.

   **What to rerun.** The ``hwave_sc`` step (or, for the in-process step,
   the FLEX run with its ``[eliashberg]`` table) with ``solver_mode =
   "eigenvalue"`` -- now the default, so rerunning an input that does not
   set ``solver_mode`` is enough. The FLEX outputs themselves are not
   affected and can be reused through ``hwave_sc`` (``bond_channels = true``
   with ``frequency = "dynamic"`` for the bond kernel).

   **Default change.** ``hwave_sc``'s default ``solver_mode`` is now
   ``"eigenvalue"``. An input that relied on the old default and wants the
   power iteration (to follow one symmetry from its ``init_gap``) must set
   ``solver_mode = "iteration"`` explicitly. The static ``eigenvalue.dat``
   keeps its ``# Iteration eigenvalue`` header line under every solver_mode
   (see the block list above), so a script that reads the first value after
   it keeps working; with the eigenvalue solver that value is now the
   eigenvalue analysis' leader, and the ``# Eigenvalue analysis`` table
   follows.

   **Exit status 3.** ``hwave_sc`` now exits with status ``3`` when no
   leading eigenvalue was obtained (see "Exit status" above); job scripts
   that treat any non-zero status as a crash should check the written
   outputs first.

   **Mixing with a spectral shift.** ``alpha`` is no longer applied when a
   spectral shift is active, including the power iteration's default
   ``spectral_shift = "auto"``: the mixing only slowed the shifted iteration
   (about twice as many steps). To get the ``alpha`` damping, set
   ``spectral_shift = "none"``.

   **Static table layout.** On the static non-spin-orbital path with a
   parity-commuting kernel, the ``# Eigenvalue analysis`` table of
   ``eigenvalue.dat`` starts with one extra row: row 0 is the reported
   leader (``match`` 1), followed by the same global eigenpairs,
   parity-reordered (channel parity first) and not merged -- normally
   ``num_eigenvalues + 1`` rows in all, fewer when the operator dimension
   limits the count -- so the leader may appear twice. Scripts that
   assumed ``num_eigenvalues`` rows, or that row 0 is the first global
   eigenpair, should read ``# leading_eigenvalue`` instead.

   **Dynamic eigenvalue solver without a channel eigenpair.** Earlier
   versions could report a value that is not a channel eigenvalue as the
   leading eigenvalue of the dynamic eigenvalue solver when no computed
   eigenpair passed the requested channel match (``sector_selection =
   "none"``). Such a run now reports ``NaN`` with ``eigen_converged = false``
   and ``eigenvalue_selection = "not-converged"`` (seeded or not), and
   ``hwave_sc`` exits with status ``3``. Increase
   ``num_eigenvalues`` or check ``pairing_type`` (see :ref:`sc_dynamic_channels`).

   **Seeded dynamic runs (issue #392).** With ``eigenvalue_method =
   "arnoldi"`` (the default) a ``seed_eigenvector`` is now only the ARPACK
   start vector: the reported eigenvalue is always the largest real part,
   exactly as in an unseeded run. Earlier versions let the seed pick the
   eigenpair it overlapped and skipped the projected channel solve and the
   automatic largest-real re-solve, so a seeded run -- every rung after the
   first of ``hwave_tsweep`` -- could report a negative leader while a
   positive channel eigenvalue existed. **Rerun** dynamic ``hwave_tsweep``
   ladders computed before this fix, standalone seeded ``arnoldi`` dynamic
   runs made without a ``spectral_shift``, and unprojected dynamic runs
   labelled ``eigenvalue_selection = "LM"`` (seeded or not: the per-channel
   bound below can change their value). For sweeps that solve the dynamic
   Eliashberg equation (in-process pairing included) with manifests older
   than version 5 (version 6 for dynamic shift-invert eigenvalue runs,
   issue #439), start in a fresh ``output_dir`` without
   ``--resume`` and with ``[continuation] resume = false``. Other
   static and FLEX-only sweeps older than version 4 cannot be resumed either.
   To track one branch by its overlap with the seed, use a shift-invert method (see
   :ref:`sc_seed_eigenvector`). A seeded shift-invert run without a channel
   eigenpair now reports ``NaN`` as well. The spin-orbital dynamic solver's
   ``eigenvalue_selection`` no longer carries the ``_seed_overlap`` suffix.
   Seeded or not, an unprojected ``which='LM'`` set whose channel leader has
   a real part below the set's smallest magnitude is now re-solved for the
   largest real part (``"LR_retry"``); earlier versions could report a
   positive channel eigenvalue that was not the channel's largest real
   part.

   **Dynamic projected listing.** For dynamic runs with ``eigenvalue_selection
   = "LR_projected"``, no ``spectral_shift`` and no automatic re-solve (the
   largest-magnitude set is re-solved for the largest real parts when its
   largest real part is below its smallest magnitude), the rows of the
   ``eigenvalue.dat`` listing are now the ``num_eigenvalues``
   largest-magnitude eigenvalues of the channel sector (ordered by real
   part); earlier versions listed its ``num_eigenvalues`` largest real parts,
   so rows after the leader can differ (for example a negative channel
   eigenvalue of large magnitude now appears). The leading eigenvalue and the
   gap are unchanged. A comment line ``# eigenvalue listing: ...`` in
   ``eigenvalue.dat`` names the set each run listed. Set ``spectral_shift =
   "auto"`` to list the largest real parts.

   **Python API.** ``hwave.sc.calc_eliashberg`` now returns the reported
   leading eigenvalue on the static path as well (it returned ``None``
   there before). The value can be ``NaN``: test it with ``math.isnan`` or
   ``numpy.isnan``, not by truthiness or ``is None``.

   **Python API: module layout.** This affects Python scripts only; the
   ``hwave_sc`` command, its input and its output files are unchanged. The
   implementation of ``hwave_sc`` moved from the module ``hwave.sc`` into
   the package ``hwave.solver.eliashberg``, split into submodules by
   responsibility (``config``, ``band``, ``vertex``, ``kernel``, ``eigen``,
   ``io``, ``output``, ``bond``, ``so_solve``, ``static`` and the dynamic
   solvers). ``hwave.sc`` now re-exports only the public API:
   ``calc_eliashberg``, ``main``, ``reject_spin_orbital_mode`` and the
   constants ``DEFAULT_SOLVER_MODE``, ``IN_PROCESS_DEFAULT_SOLVER_MODE`` and
   ``EXIT_EIGEN_NOT_CONVERGED``. A script that accessed a private helper
   through ``hwave.sc`` (for example ``hwave.sc._load_chi0q``) must import
   it from the submodule that defines it
   (``hwave.solver.eliashberg.io._load_chi0q``). Four old module names can
   still be imported, as aliases of the moved modules, for one release;
   they emit no warning and will then be removed:

   - ``hwave.solver.eliashberg_dynamic`` → ``hwave.solver.eliashberg.dynamic``
   - ``hwave.solver.eliashberg_dynamic_so`` → ``hwave.solver.eliashberg.dynamic_so``
   - ``hwave.solver.eliashberg_bond`` → ``hwave.solver.eliashberg.bond_dynamic``
   - ``hwave.solver.eliashberg_bond_io`` → ``hwave.solver.eliashberg.bond_io``


Physical interpretation
----------------------------

To estimate :math:`T_c`, follow the largest physical eigenvalue of the
chosen channel as the temperature decreases. The transition occurs when
it reaches :math:`+1`. A negative eigenvalue reverses the overall sign of
the gap under one application of :math:`K`, regardless of whether the gap
changes sign between different parts of the Fermi surface.

For example, consider two Fermi pockets with equal weights and a constant
gap on each. For repulsive scattering only between pockets, take

.. math::

   K(\Delta_1,\Delta_2) = -g(\Delta_2,\Delta_1), \qquad g > 0.

The same-sign gap :math:`(1,1)` has eigenvalue :math:`-g`. The
sign-changing gap :math:`(1,-1)` has eigenvalue :math:`+g` and satisfies
:math:`\Delta = K\Delta` at :math:`g = 1`.

With the supplied cutoff (``Nmat = 512``, ``coeff_tail = 0.0``) at
:math:`T = 0.1`, both physical channels are below the
instability threshold, with :math:`\lambda_S \approx 0.96` (singlet, even) and
:math:`\lambda_T \approx 0.97` (triplet, odd); the triplet leads narrowly.

.. note::

   **Parity and the Pauli principle.**
   A Cooper pair must be antisymmetric under exchange of the two electrons,
   i.e. under the combined operation of spin exchange, orbital exchange, and
   :math:`\mathbf{k} \to -\mathbf{k}`. For an (even-frequency) gap
   :math:`\Sigma_{\alpha\beta}(\mathbf{k})` this fixes the spatial parity
   :math:`P:\ \Sigma_{\alpha\beta}(\mathbf{k}) \to \Sigma_{\beta\alpha}(-\mathbf{k})`:
   spin-singlet gaps are **even** (:math:`P = +1`) and spin-triplet gaps are
   **odd** (:math:`P = -1`). The Eliashberg kernel acts on the full gap space and
   is not restricted to one parity, so each channel's kernel also has
   opposite-parity eigenvectors. These are mathematical solutions with no
   physical meaning for that spin channel (e.g. an even-parity eigenvalue of the
   triplet kernel would be a totally symmetric pair state, forbidden by Pauli).
   ``hwave_sc`` therefore projects each self-consistent iterate onto the
   channel's parity sector, and the eigenvalue analysis labels each mode as
   physical (``match = 1``) or spurious (``match = 0``). The large values
   :math:`\lambda \approx 1.58,\ 1.10` seen in the triplet calculation are such
   spurious even-parity modes, **not** triplet instabilities.

Singlet vs. triplet comparison
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

By changing ``pairing_type`` to ``"triplet"`` in the input file,
one can compare the singlet and triplet channels.
When switching to the triplet channel, ``init_gap`` must also be set to an
odd-parity (triplet) seed such as ``"p_x"`` (the ready-made
``input_triplet.toml`` does this); the default ``init_gap = "cos"`` is an even
(singlet) seed, and the solver now rejects a seed of the wrong parity with an
error rather than converging to an unphysical sector. Equivalently, omit
``init_gap`` entirely to let the solver pick the channel's parity automatically.
At :math:`T = 0.1` with the same parameters, the leading physical eigenvalues are
:math:`\lambda_T \approx 0.97` (triplet) and :math:`\lambda_S \approx 0.96`
(singlet): the triplet leads narrowly, in line with Ref. [1]_, where the
triplet SC state competes with the singlet for :math:`T > 0.05`.

The two molecules of the unit cell are different sites, which the input
declares with ``orbital_site = [0, 1]``. With the momentum-only vertex
(see :ref:`sc_bond_site_example` for a comparison), their in-cell interaction (the
``R = 0`` inter-orbital ``CoulombInter`` row) then enters, like every other
inter-molecule interaction, through its density-density (Hartree) part only,
as in Ref. [1]_. Without the key it would be treated as an interaction within
one site, with its exchange crossing (see ``orbital_site`` in the
configuration reference). Since issue #239 the pairing vertex of
``hwave_sc`` (``bond_channels = false``) also keeps only the Hartree part of
the inter-cell interactions, as Ref. [1]_ does; earlier versions added their
exchange in an approximate, collapsed form. The numbers quoted in this section
are computed with the current treatment (earlier versions gave
:math:`\lambda_S \approx 0.94` and :math:`\lambda_T \approx 1.00`).


.. _sc_pair_space_archives:

Compact FLEX archives (same-site pair space)
--------------------------------------------

A general-scheme FLEX run whose orbitals form several sites solves on the
same-site orbital pairs and, by default, writes its susceptibility archives
in a compact layout that holds only those pairs (see
:ref:`flex_pair_space` and :ref:`rpa_chiq_pair_space`). ``hwave_sc``
without ``enable_spin_orbital`` and without ``bond_channels`` reads these
archives in the static solver (``chi0q_mode = "flex"``, and
``chi0q_mode = "load"`` for a compact ``chi0q``) and in the dynamic solver
(uniform grid and IR-native files). The results equal those from the full
archives (``[file.output] chi_full = true``) to round-off; for folded runs,
once ``orbital_site`` is set to the folded site labels when the full
archive is read (see the note below).

How it reads them:

- Both solvers keep the susceptibilities and the vertex on the same-site
  pairs :math:`P`, also through the spatial transform and, in the dynamic
  solver, the frequency transform (uniform grid and IR basis). This is
  exact because the spin and charge interaction matrices vanish outside
  :math:`P \times P`.
- The solvers use the same-site pairs only when the archive itself
  is compact (``chi_orbital_layout = "pairs"``). For an archive in the full
  or reduced layout (written with ``chi_full = true`` or ``flex_pair_space =
  "full"``, by a ``calc_scheme = "reduced"`` run, or by an earlier version)
  they still hold :math:`N_{\mathrm{orb}}^4` elements per momentum (and
  frequency in the dynamic solver), even if ``orbital_site`` is set.
- The gap still spans **all** orbital pairs. A vertex element
  :math:`V_{(a,b),(c,d)}` couples the pair amplitude on :math:`(b,c)`
  to the gap on :math:`(a,d)`. Orbitals :math:`a` and :math:`d` may
  belong to different sites. The kernel contracts the vertex by pairs of
  sites on both CPU and GPU. The dynamic kernel applies the two Green
  functions separately; the static kernel keeps their frequency sum,
  :math:`N_{\mathrm{orb}}^4` elements per momentum. The interaction matrices
  are also built on all orbital pairs before they are restricted to :math:`P`.
- ``hwave_sc`` therefore takes the archive's ``pair_site_labels`` as
  ``[mode.param] orbital_site`` (one INFO line says so). An
  ``orbital_site`` in the input that groups the orbitals in the same way is
  accepted; one that groups them differently is refused with a message
  naming the archive.
- An interaction of the ``hwave_sc`` input whose spin or charge matrix
  reaches a pair outside the archive's pairs is refused: the archive holds
  no susceptibility there. The message asks for the full layout
  (``chi_full = true`` in the FLEX run).
- The spin-orbital mode of ``hwave_sc`` refuses a compact archive (a
  spin-orbital FLEX run never writes one).

.. note::

   **Behaviour change for archives of folded runs.** ``hwave_sc`` does not
   support sublattice folding (a ``SubShape`` other than ``[1, 1, 1]``); the archive of a folded FLEX run is read through a
   hand-built model of the folded cell, whose orbitals are the fold copies
   of the original ones. For such a FLEX run each fold copy is a site of
   its own, and the compact archive records these labels. Reading it,
   ``hwave_sc`` treats the in-cell (:math:`\mathbf{R} = 0`) rows of the
   folded model between different fold copies as rows between sites:
   only their density (Hartree) part enters, as in the FLEX run. Reading a
   full archive (written with ``chi_full = true`` or by an earlier
   version) without ``orbital_site``, ``hwave_sc`` keeps its previous
   treatment and handles those rows as rows within one site (Kanamori,
   exchange crossing included). To give a full archive the treatment of
   the FLEX run, set ``orbital_site`` to the labels of the folded orbitals:
   the folded orbital ``r * norb_orig + a`` has the label
   ``r * nsite + orbital_site[a]`` with ``nsite = max(orbital_site) + 1``,
   or simply ``r`` when the FLEX run had no ``orbital_site``.


.. _sc_dynamic_frequency:

Dynamic (frequency-dependent) Eliashberg equation
--------------------------------------------------

By default ``hwave_sc`` solves the Eliashberg equation in the **static
approximation**: the pairing vertex is evaluated at zero bosonic Matsubara
frequency (the Nakano--Kuroki Eq. 9 static approximation) and the gap
:math:`\Sigma(\mathbf{k})` carries no frequency dependence. Setting
``frequency = "dynamic"`` in the ``[eliashberg]`` section instead solves the
**full frequency-dependent** linearized Eliashberg equation,

.. math::

   \lambda\, \phi_{\alpha\beta}(\mathbf{k}, i\omega_n)
   = -\frac{T}{N_L} \sum_{\mathbf{k}', n'}
     V_{\alpha\beta}(\mathbf{k}-\mathbf{k}', i\omega_n - i\omega_{n'})\,
     [G G](\mathbf{k}', i\omega_{n'})\,
     \phi(\mathbf{k}', i\omega_{n'}),

keeping the full fermionic Matsubara axis of the gap
:math:`\phi(\mathbf{k}, i\omega_n)` together with a frequency-dependent pairing
vertex :math:`V(\mathbf{q}, i\omega_l)`. The vertex is applied as an
imaginary-time product (not as a static prefactor), so the kernel couples
different Matsubara frequencies.

FLEX prerequisite
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

This section describes the dynamic solver without ``enable_spin_orbital``.
In spin-orbital mode the dynamic solver also accepts ``chi0q_mode =
"calc"``, which builds the Green function and :math:`\chi_0` from the band
and needs no FLEX output, and with ``"flex"`` it reads the ``chiq``,
``chi0q``, ``green`` and ``sigma`` archives of a spin-orbital FLEX run
instead of the files below (see :ref:`sc_spin_orbital_dynamic`).

Without ``enable_spin_orbital``, the dynamic mode needs frequency-resolved
input that only the FLEX solver produces, so it **must** be run with
``chi0q_mode = "flex"``. Before calling
``hwave_sc`` you must run a FLEX calculation (``mode = "FLEX"``) that writes,
into the directory read by the Eliashberg step:

- ``chiq_s.npz`` and ``chiq_c.npz`` -- the spin and charge susceptibilities on
  the **full** bosonic Matsubara axis (all ``Nmat`` frequencies), and
- ``green.npz`` -- the **dressed** Green's function
  :math:`G(\mathbf{k}, i\omega_n)`, from which the pair bubble is built.

.. note::

   The FLEX susceptibility files carry a ``chi_convention`` tag (``"kuroki"``
   for the reduced scheme, ``"myo"`` for the general full-vertex
   scheme) that the Eliashberg loader uses to interpret their orbital layout.
   For **two-orbital** systems (``norb = 2``) the reduced spin-orbital
   dimension and the orbital-pair dimension coincide (both ``4``), so this tag
   is what distinguishes them. H-wave versions before this fix inferred the
   layout from shape alone and mislabeled a ``norb = 2`` reduced (kuroki) chi
   as orbital-pair, corrupting the pairing vertex; Eliashberg eigenvalues and
   gap functions for such runs are **corrected (and therefore change)** in this
   version. Single-orbital and general (myo) results are unaffected.

.. warning::

   **Results may change for multi-orbital reduced-scheme FLEX runs.**
   The matrix index of a reduced (kuroki) susceptibility is a *density pair*:
   the stored :math:`X[a,b]` is :math:`\chi_{(a,a),(b,b)}`. Earlier versions
   embedded it into the :math:`n_\text{orb}^2` orbital-pair space as
   :math:`\text{out}[(l_1,l_2),(l_3,l_2)] = X[l_1,l_3]`, which dropped the
   inter-orbital density coupling :math:`\chi_{(0,0),(1,1)}` -- a component the
   pairing vertex :math:`S \chi S` genuinely references -- and scattered
   :math:`X` onto pair indices the reduced scheme never computed. This version
   embeds it correctly, as
   :math:`\text{out}[(a,a),(b,b)] = X[a,b]` with every other component zero.

   Consequently, **static and dynamic** ``chi0q_mode = "flex"`` results change
   for runs with ``norb >= 2`` whose FLEX used ``calc_scheme = "reduced"``.
   Two independent effects contribute, so a vanishing
   inter-orbital density component is not enough to be safe: the old placement
   both dropped :math:`\chi_{(a,a),(b,b)}` with :math:`a \neq b`, and -- when
   the interaction reaches the off-density blocks -- fabricated dressing there
   out of the diagonal :math:`\chi_{(a,a),(a,a)}`. Treat every such stored
   eigenvalue and gap function as needing recomputation. Single-orbital (``norb = 1``) results are bit-identical
   (both placements coincide), as are all general (myo) results. With the fix,
   a ``CoulombIntra``-only reduced run reproduces the equivalent
   ``chi0q_mode = "load"`` and general-scheme results exactly **for identical**
   :math:`\Sigma = 0` **physics** (FLEX with ``Mix = 0``, ``IterationMax = 1``);
   before the fix it did not. This is a statement about the pairing vertex
   only. It does not imply the two schemes are interchangeable at full
   self-consistency, where they also differ in how the self-energy is built.

   As of this version, IR-native susceptibility files (``write_densified =
   false``) must carry this ``chi_convention`` tag, and the loader also
   rejects a ``chi_convention`` that contradicts the tensor's shape-inferred
   layout, failing fast with an explicit message instead of silently building
   a wrong pairing vertex. Files written by current H-wave always carry a
   consistent tag, so this only affects hand-edited or externally produced
   susceptibility files.

``Nmat`` must be even and must match between the FLEX output and the
``[mode.param]`` value. If ``frequency = "dynamic"`` is requested without
``chi0q_mode = "flex"``, with an odd ``Nmat``, or without a dressed
``green.npz``, the solver aborts with an explanatory error rather than falling
back silently. The FLEX output directory can be selected with
``[file.input] path_to_flex_output`` (default: the ``[file.output]``
directory), and the individual filenames overridden with the ``[eliashberg]``
keys ``flex_chi_s`` / ``flex_chi_c`` / ``flex_green``.

Outputs
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

In addition to ``eigenvalue.dat`` (the leading :math:`\lambda`), the dynamic
mode writes:

``gap_dynamic.npz``
   The full frequency-resolved gap and its metadata. Keys:

   - ``gap``: complex array of shape ``(norb, norb, Nx, Ny, Nz, Nmat)`` --
     :math:`\phi_{\alpha\beta}(\mathbf{k}, i\omega_n)`.
   - ``iomega``: the centered fermionic Matsubara frequencies
     :math:`\omega_n = (2n + 1 - N_{\mathrm{mat}})\pi T`.
   - ``T``: temperature.
   - ``pairing_type``: ``"singlet"`` or ``"triplet"``.
   - ``frequency``: ``"dynamic"``.
   - ``eigenvalue``: the leading :math:`\lambda` (``NaN`` when
     ``eigen_converged`` is false).
   - ``eigen_converged``: ``True`` when an eigenvalue of the channel was
     determined; ``False`` (the eigenvalue is ``NaN`` and ``gap`` is not
     certified as an eigenvector of the channel) when the solve failed or no computed state
     belongs to the channel. See :ref:`sc_eigen_convergence` and
     :ref:`sc_dynamic_channels`.
   - ``axis_order``: ``"(orb1, orb2, kx, ky, kz, iomega)"``.
   - ``normalization``: the gauge convention -- the gap is L2-normalized over
     all components and its largest-magnitude component is rotated
     real-positive, so the stored gap is reproducible across runs and
     linear-algebra backends.
   - ``gap_sector_weights``: four real numbers summing to 1 -- the fraction of
     :math:`\|\phi\|^2` in each momentum/frequency parity sector of the
     returned gap (see
     :ref:`Pairing channels of the dynamic solver <sc_dynamic_channels>`).
   - ``gap_sector_labels``: the names of those four sectors, in the same
     order: ``"even_k_even_w"``, ``"odd_k_even_w"``, ``"even_k_odd_w"``,
     ``"odd_k_odd_w"``.
   - ``sector_selection``: the sector this run selected in -- ``"channel"``,
     ``"combined_parity"`` or ``"none"``. On the power-iteration path it is
     the sector the iterates were projected onto. In eigenvalue solves it is
     ``"channel"`` for a match and ``"none"`` if no pair qualifies.
     See :ref:`sc_dynamic_channels`.
   - ``eigenvalue_selection``: which selection criterion produced the reported
     leading eigenvalue -- ``"LR_projected"`` (a symmetry-valid solve restricted
     to a conserved channel sector, the num_eigenvalues-independent criterion),
     ``"LM"`` (plain ``arnoldi``, largest magnitude), ``"LR"`` (shifted
     Arnoldi, largest real part), ``"LR_retry"`` (the automatic
     largest-real re-solve when an unprojected ``"LM"`` set held no positive
     channel eigenvalue, or could not certify the channel's largest real part:
     its channel leader's real part was below the set's smallest magnitude),
     ``"dense-LR"`` (the tiny-operator dense largest-real
     path), ``"shift-invert"`` (seeded branch), ``"iteration"`` (the power iteration), or
     ``"not-converged"`` (no certified leader: a failed solve, or no
     computed eigenpair of the channel; the value is ``NaN``). Also
     written as the ``# eigenvalue_selection: ...`` header line of
     ``eigenvalue.dat``. A power iteration that converged to a state outside
     the channel is recorded as ``"not-converged"`` too.
   - ``eigenvalue_seed_branch`` (only in a seeded shift-invert run): a note
     that the reported eigenpair is the seed-tracked branch, not necessarily
     the largest real part; ``eigenvalue.dat`` carries the same note as a
     comment line. See :ref:`sc_seed_eigenvector`.
   - ``rpa_past_pole``, ``rpa_pole_indicator_<channel>``,
     ``rpa_pole_q_<channel>`` (``spin``, ``charge``; only when the FLEX
     susceptibilities the run reads are past the static RPA pole):
     the run logs one WARNING, and ``eigenvalue.dat`` carries the same keys
     as ``# key=value`` header lines. The values are those FLEX recorded in
     its ``chiq_s`` / ``chiq_c`` archive; for an archive without them (written
     before the check) the indicator is recovered from the archived dressed
     susceptibility and the run's spin and charge vertices. A static run
     (``frequency = "static"``, ``chi0q_mode = "flex"``) writes the same
     keys into ``eigenvalue.dat`` as ``# key = value`` lines (its ``gap.dat``
     is unchanged). :math:`\lambda` and ``eigen_converged`` are unchanged,
     but such a :math:`\lambda` describes no physical state. See
     :ref:`bond_rpa_pole` and :ref:`the final iterate past the pole <flex_onsite_rpa_pole>`.

``gap.dat``
   A single-frequency slice of the gap at the lowest positive Matsubara
   frequency (index ``Nmat//2``), in the same column layout as the static
   ``gap.dat`` (``kx ky kz`` then ``Re``/``Im`` per orbital pair). Its first
   line is a ``#``-prefixed header carrying ``frequency=dynamic`` together with
   the slice index and its :math:`\omega_n`, the eigenvalue and
   ``eigen_converged=<true|false>``.

Channel-parity selection
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Like the static solver, the dynamic mode reports the leading eigenpair **of the
requested pairing channel**, not merely the algebraically largest eigenvalue.
Fermion antisymmetry fixes the combined parity of the gap under
:math:`\phi_{\alpha\beta}(\mathbf{k}, i\omega_n) \to
\phi_{\beta\alpha}(-\mathbf{k}, -i\omega_n)`: even for ``singlet`` and odd for
``triplet``. The eigenvalue solver counts a state as a channel match only
when **more than half** of its total gap weight lies in the requested
even-frequency sector. The ``match`` column in ``eigenvalue.dat`` marks
each qualifying pair with ``1``.
If none of the ``num_eigenvalues`` computed eigenpairs qualifies, the solver
warns and reports ``NaN`` with ``eigen_converged = false`` (see below).
Increase ``num_eigenvalues`` or check ``pairing_type`` in that case.
The power-iteration path (``solver_mode =
"iteration"``) likewise projects every iterate onto the channel sector when the
kernel preserves it, onto the wider combined-parity sector when it preserves
only that, and not at all when it preserves neither (each fallback is warned
about). Both paths record what they used as ``sector_selection``.

.. _sc_dynamic_channels:

Pairing channels of the dynamic solver
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The combined parity above is only the antisymmetry *constraint*; each of its
two eigenspaces still contains two frequency parities. The solver targets
the conventional **even-frequency** channels.

- ``singlet``: even in :math:`\mathbf{k}`, even in frequency;
- ``triplet``: odd in :math:`\mathbf{k}`, even in frequency.

Even frequency means invariance under
:math:`\phi_{\alpha\beta}(\mathbf{k}, i\omega_n) \to
\phi_{\alpha\beta}(\mathbf{k}, -i\omega_n)` (the frequency alone, orbitals
untouched); the momentum parity carries the orbital transpose,
:math:`\phi_{\alpha\beta}(\mathbf{k}, i\omega_n) \to
\phi_{\beta\alpha}(-\mathbf{k}, i\omega_n)`, exactly as on the static path.
Their product is the combined parity above.

**Odd-frequency pairing is not solved for.** The remaining two sectors --
odd :math:`\mathbf{k}` with odd frequency (combined parity :math:`+1`) and
even :math:`\mathbf{k}` with odd frequency (combined parity :math:`-1`) --
are annihilated by both channel projectors.

Each run records what it actually returned: the four sector weights
(squared-norm fractions, summing to 1) are written to ``gap_dynamic.npz`` /
``eliashberg_bond_<type>.npz`` as ``gap_sector_weights`` with their names in
``gap_sector_labels``, and as a header line

.. code-block::

   # gap_sector_weights even_k_even_w=1.000000 odd_k_even_w=0.000000 even_k_odd_w=0.000000 odd_k_odd_w=0.000000

in ``eigenvalue.dat`` (and in the bond entries' ``eigenvalue_bond_<type>.dat``).
The solver logs the channel's own weight at ``INFO`` and warns when it falls
below ``0.999`` -- the returned gap is then not a pure even-frequency state of
the requested channel. Use the full-precision npz weights for components
rounded in the text header. Even a weight just above one half
qualifies, so a reported eigenvalue does not imply a pure state.

.. note::

   **The channel projection is applied only where the kernel conserves the
   frequency parity.** Check the kernel symmetry even in a single-orbital
   model, where a complex hopping can mix the frequency sectors. If only
   the product of the two parities is conserved, projecting the iteration onto the
   narrower even-frequency sector would turn the eigenproblem into a restriction of
   itself, whose leading value is not an eigenvalue of the kernel. In that case
   the iteration projects onto the combined-parity sector instead, with a
   warning, so a reported :math:`\lambda` is always a genuine eigenvalue and
   the sector weights show the composition of the gap that produced it. Which
   case applied is recorded per run as ``sector_selection``
   (``"channel"``, ``"combined_parity"`` or ``"none"``) -- an npz key and the
   ``# sector_selection=...`` header line of the eigenvalue file.
   When the kernel conserves the channel's even-frequency sector, ``arnoldi``
   solves in that sector (``sector_selection = "channel"``, issue #202).

   **Channel eigenvalue (issue #404).** For ``arnoldi`` the channel
   eigenvalue is the largest real part among states whose channel weight
   is strictly greater than 1/2. The weight is the squared norm of the
   channel projection divided by the squared norm of the whole gap.
   The channel sector is ``even_k_even_w`` for singlet and
   ``odd_k_even_w`` for triplet.
   A tie within roundoff fails. IR runs use the same uniform grid as the
   archived weights. A large odd-frequency partner with a tiny
   even-frequency component cannot lead the channel. This rule applies
   whether or not the kernel conserves the channel. Seeded shift-invert
   tracks a branch among matches (see :ref:`sc_seed_eigenvector`).
   Power iteration still uses the projection described above, and its
   converged gap must fulfill the same condition. In the combined-parity
   sector it can converge to an odd-frequency state. The channel's leader is
   then a smaller eigenvalue that the iteration cannot reach, so the solver
   warns and reports ``NaN``, ``eigen_converged = false`` and
   ``eigenvalue_selection = "not-converged"``. Use
   ``solver_mode = "eigenvalue"`` in that case.

   If no pair qualifies (``sector_selection = "none"``), seeded and unseeded
   runs warn and report ``NaN``, ``eigen_converged = false`` and
   ``eigenvalue_selection = "not-converged"`` (exit status ``3``).
   This can occur with a short list, for example ``num_eigenvalues = 4``
   in the IR basis. Increase ``num_eigenvalues`` and check ``pairing_type``.
   A missing result does not establish the absence of pairing.

**Comparing frequency cutoffs.** At fixed temperature, increasing
``Nmat`` adds high frequencies to both the numerator and denominator of
each weight. For example, if the even part stays appreciable at high
frequencies while the odd part decays, the odd fraction can decrease
even when the low-frequency gap has converged.

For a dynamic bond gap on a centered uniform grid, compare the odd
fraction on the whole grid and on the lowest pair
:math:`\omega_n = \pm\pi T`. Use the same temperature, momentum mesh
and eigenmode across runs.

.. code-block:: python

   import numpy as np

   with np.load("eliashberg_bond_triplet.npz") as data:
       gap = data["gap"]
       w = data["iomega"]
       assert data["scf_converged"] and data["eigen_converged"]
       np.testing.assert_allclose(w, (2*np.arange(w.size) + 1 - w.size)
                                  * np.pi * data["T"])

   assert gap.shape[-1] == w.size and w.size % 2 == 0
   mid = w.size // 2
   for pairs in (mid, 1):
       g = gap[..., mid-pairs:mid+pairs]
       odd = (g - g[..., ::-1]) / 2
       print(pairs, np.sum(abs(odd)**2) / np.sum(abs(g)**2))

The first fraction equals the sum of ``even_k_odd_w`` and
``odd_k_odd_w`` in ``gap_sector_weights``. The second describes just the
lowest pair. Only the full grid enters the channel selection above.
A large fraction on the lowest pair alone does not establish an
odd-frequency instability.

.. note::

   **Dynamic shift-invert without a seed (issue #439).** An eigenvalue
   near a target can converge accurately while another state of the
   same channel has a larger real part. Without ``seed_eigenvector``,
   the solver therefore uses Arnoldi with an automatic spectral shift
   for both the leader and the listing. It solves on the channel
   sector if conserved, otherwise on the full kernel. A warning and a
   note in ``eigenvalue.dat`` explain why ``sigma_shift`` is ignored.
   Rerun earlier unseeded dynamic shift-invert calculations, including
   those that used the automatic target. To follow a specific branch,
   provide a seed (see :ref:`sc_seed_eigenvector`).

   **How** ``num_eigenvalues`` **affects the search.** The plain
   ``arnoldi`` method asks ARPACK for the eigenvalues of largest *magnitude*
   (``which='LM'``), so a small positive (attractive) channel eigenvalue can be
   absent from a short list dominated by larger-real opposite-sector or repulsive
   modes -- and the reported leading value would then depend on
   ``num_eigenvalues``. When the kernel conserves the channel's even-frequency
   sector, the dynamic solver instead solves the kernel *restricted to that
   sector* (the sector of the projector the power iteration uses), in the
   sector's own orthonormal coordinates, with the shared largest-real-part
   driver: the reported leader is the sector's largest real part (without a
   ``spectral_shift``, a largest-magnitude set whose largest real part is
   below its smallest magnitude is re-solved for the largest real parts, as
   described under ``spectral_shift``), the channel's Tc eigenvalue
   independent of ``num_eigenvalues``; if that sector is repulsive the answer
   is its least-repulsive (largest-real) eigenvalue. The listing of
   ``eigenvalue.dat`` holds the ``num_eigenvalues`` largest-magnitude
   eigenvalues of the sector, ordered by real part (the largest real parts
   instead with a ``spectral_shift``, after the re-solve, or from a dense
   diagonalization), as on the static sector solve; the comment line
   ``# eigenvalue listing: ...`` above the listing names which set it is. When the kernel does not conserve the sector, an unprojected
   ``"LM"`` set is re-solved **once** with ``spectral_shift = "auto"``
   (largest real part) when it holds no positive channel eigenvalue or when
   its channel leader's real part is below the set's smallest magnitude (the
   per-channel form of the bound above: every eigenvalue outside the set has
   a smaller magnitude, hence a smaller real part). Which
   criterion was used is recorded as ``eigenvalue_selection`` --
   ``"LR_projected"``, ``"LM"``, ``"LR"`` (shifted Arnoldi),
   ``"LR_retry"`` (the automatic re-solve), ``"dense-LR"``, ``"shift-invert"``,
   ``"iteration"`` or ``"not-converged"`` (no certified leader, the value is
   ``NaN``) -- both as an npz key and as the
   ``# eigenvalue_selection: ...`` header line of ``eigenvalue.dat``. Setting
   ``spectral_shift`` to a number up front (the warning of the re-solve prints
   the shift it used) avoids the extra solve on the unprojected path. Power iteration does not use ``num_eigenvalues``.
   When it projects onto a wider sector or not at all, it reports an
   eigenvalue only if the converged state has more than half of its weight
   in the channel, and ``NaN`` otherwise. Inspect the weights to see how
   pure that state is.

   **Leading complex-conjugate pair (issue #293).** In a dynamic singlet
   or triplet solve with ``solver_mode = "eigenvalue"`` and
   ``num_eigenvalues`` of at least 2, the two leading channel matches can form a non-real
   conjugate pair with equal real parts to numerical precision. If both
   are listed and no other listed channel state shares the tie, the solver
   lists the member with positive imaginary part first and writes its gap, so
   the first two rows can differ from real-part order by round-off.
   The scalar result remains the largest real part of the two. A warning and
   a comment in the eigenvalue file identify this convention. If the two agree
   within :math:`10^{-8}` but not within :math:`10^{-12}`, relative to their modulus, the order is
   kept and the same places say that round-off may decide which member's gap
   is written. Seeded shift-invert still follows the branch with the largest
   overlap with the seed.

.. warning::

   **Recompute earlier dynamic triplet results.** Versions that selected
   by combined parity alone could report an odd-frequency state with
   even momentum as ``triplet``. More rarely, they could report an
   odd-momentum, odd-frequency state as ``singlet``. Rerun earlier
   unprojected dynamic eigenvalue calculations in both channels (issue
   #404), and earlier dynamic power iterations whose ``sector_selection`` is
   ``combined_parity`` or ``none``. Changing the listing length could change which sector led.

.. _sc_channel_decomposition:

Channel decomposition (diagnostic)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The pairing vertex is a sum of a spin-fluctuation, a charge-fluctuation, and an
instantaneous bare term. For the singlet and triplet channels,

.. math::

   V^{\mathrm s} &= \tfrac{3}{2}\, \hat S\, \chi_{\mathrm s}\, \hat S
       - \tfrac{1}{2}\, \hat C\, \chi_{\mathrm c}\, \hat C
       + \tfrac{1}{2}(\hat S + \hat C), \\
   V^{\mathrm t} &= -\tfrac{1}{2}\, \hat S\, \chi_{\mathrm s}\, \hat S
       - \tfrac{1}{2}\, \hat C\, \chi_{\mathrm c}\, \hat C
       + \tfrac{1}{2}(\hat C - \hat S),

both of which are linear in the spin (:math:`\chi_{\mathrm s}`) and charge
(:math:`\chi_{\mathrm c}`) susceptibilities (only the coefficients and the bare
term differ). The decomposition therefore applies to either ``pairing_type``.
Two optional booleans in the ``[eliashberg]`` section zero one channel before
the vertex is built, to attribute the pairing strength to spin vs. charge
fluctuations:

- ``zero_chi_c`` (default ``false``): zero :math:`\chi_{\mathrm c}`; the vertex
  keeps the spin-fluctuation term plus the bare term (spin channel).
- ``zero_chi_s`` (default ``false``): zero :math:`\chi_{\mathrm s}`; the vertex
  keeps the charge-fluctuation term plus the bare term (charge channel).

.. note::

   These flags apply only to the dynamic vertex (``frequency = "dynamic"``).
   The static solver (``frequency = "static"``, the default) builds its kernel
   from the RPA/FLEX static susceptibility and does not use them when
   constructing the kernel; setting one with ``frequency = "static"`` has no
   effect and logs a warning.

.. note::

   **Triplet bare term (issue #262).** In :math:`\tfrac{1}{2}(\hat C - \hat S)`
   the cross elements :math:`(ab, ab)`, :math:`a \neq b`, are left out. There an
   inter-orbital density-type term (``CoulombInter``, ``Hund`` or ``Ising``)
   is the exchange image of its density element :math:`(aa, bb)`, and on a gap
   of triplet parity the two would count it twice. Earlier versions kept those
   elements: the first-order triplet pairing of an on-site inter-orbital
   ``CoulombInter`` (:math:`U'`), ``Hund`` or ``Ising`` term was twice its value, and that of an
   off-site inter-orbital one on the non-bond path (``bond_channels = false``,
   which collapses its Fock content onto these elements) was off by up to a
   factor of three. Multi-orbital triplet results with such terms change (the
   singlet channel and single-orbital models are unaffected) and should be
   recomputed.

For example, a spin-channel diagnostic uses:

.. code-block:: toml

   [eliashberg]
   zero_chi_c = true

Only the dynamic susceptibility function is zeroed; the static interaction
matrices :math:`\hat S` and :math:`\hat C` in the bare term are not changed.
Setting both to ``true`` leaves only the instantaneous bare vertex. Both default
off, so a production run is unaffected, and each zeroed channel logs a warning.
These are **diagnostics**: the instantaneous bare term is retained in every case,
and because the linearized-gap eigenvalue problem is nonlinear in the vertex, the
eigenvalues from separately zeroed runs are **not additive**
(:math:`\lambda_{\mathrm s} + \lambda_{\mathrm c} \neq \lambda_{\mathrm{full}}`
in general).
Enabled flags are recorded in ``gap_dynamic.npz``, ``gap.dat``, and
``eigenvalue.dat``. Keep both flags off for production runs.

.. _sc_seed_eigenvector:

Eigenvector continuation (``seed_eigenvector``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The reported leading eigenpair is normally the algebraically largest one. For a
frequency-dependent (non-Hermitian) kernel this can be fragile near an
*exceptional point* — where two real eigenvalues collide and split into a
complex-conjugate pair — so the "leading" branch may jump discontinuously
between neighbouring temperatures even when the FLEX self-energy varies
smoothly. Set ``[eliashberg] seed_eigenvector`` to a ``gap_dynamic.npz``
written by a neighbouring run (e.g. the next-higher temperature) to start
the eigensolver from that gap. With ``eigenvalue_method = "arnoldi"`` (the
default) the seed is **only** the ARPACK start vector, mixed with a small
generic vector so that the seed cannot confine the solve to one symmetry
sector. The reported eigenvalue is the largest real part, chosen exactly as
in an unseeded run -- the projected channel solve, the automatic
largest-real re-solve (``eigenvalue_selection = "LR_retry"``) and the
``NaN`` of a run without a channel eigenpair all apply -- and the log says
at INFO that the seed is used only as the start vector. A start vector may
or may not speed up the solve; do not count on it. With a shift-invert
method (``eigenvalue_method = "shift-invert-*"``) the seed is the start
vector **and**, among the eigenpairs actually *returned* by the eigensolver
(governed by ``num_eigenvalues`` and ``sigma_shift``), selects the
channel-matched one whose eigenvector maximally overlaps it, rather than the
algebraically largest one. Such a run keeps ``eigenvalue_selection = "shift-invert"`` and records
that the value is the seed-tracked branch: a comment line in
``eigenvalue.dat`` and the ``eigenvalue_seed_branch`` member of
``gap_dynamic.npz``. If no returned eigenpair passes the channel match, it
reports ``NaN`` with ``eigen_converged = false`` like every other run. If
the physical branch is not among the returned eigenpairs at all, increase
``num_eigenvalues`` or move ``sigma_shift`` near it. With a shift-invert
method, stepping temperature down and feeding each run the previous
``gap_dynamic.npz`` helps track the same gap symmetry (e.g. the d-wave mode)
across the sweep, though it is not a guarantee: too large a step between
temperatures can still lose the physical branch. With ``arnoldi`` the
reported leader can change branch between temperatures without any signal
in the selection label. ``gap_sector_weights`` and the ``match`` column
catch only a switch between parity sectors; to detect a switch within a
sector, compare the overlap
:math:`|\langle\Delta_i, \Delta_{i+1}\rangle| / (\|\Delta_i\|\,\|\Delta_{i+1}\|)`
of consecutive ``gap_dynamic.npz`` files, the symmetry decomposition of
``hwave.results.gap_symmetry`` (:ref:`results_symmetry`), or ``gap.dat``.
``solver_mode = "iteration"`` ignores ``seed_eigenvector`` (the iteration
starts from ``init_gap``) and logs so. The seed must
share the run's ``CellShape`` and ``Nmat`` (a mismatch is a fail-fast error), so
keep ``Nmat`` fixed across a continuation sweep; on the IR path the seed gap is
refit onto the IR nodes automatically. ``[eliashberg] sigma_shift`` sets an
explicit shift-invert target (otherwise estimated from a preliminary Arnoldi);
combining ``sigma_shift`` near the branch with ``seed_eigenvector`` helps
resolve a masked or complexifying eigenvalue.

.. _sc_tsweep:

Temperature continuation (``hwave_tsweep``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Chaining ``sigma_init`` and ``seed_eigenvector`` by hand across a temperature
sweep, as described above, means re-running ``hwave``/``hwave_sc`` once per
temperature and wiring each step's output into the next step's input. The
``hwave_tsweep`` command (installed alongside ``hwave`` and ``hwave_sc``)
automates this: given one base TOML -- the same
``[mode]``/``[mode.param]``/``[file]``/``[eliashberg]`` configuration used
for a single FLEX+Eliashberg run -- plus a ``[continuation]`` section, it
runs FLEX (and, unless disabled, the Eliashberg solver) across a descending
ladder of temperatures. At each rung it feeds the previous rung's final
saved self-energy into this rung's FLEX via ``sigma_init`` (warm start) and
the previous rung's dynamic gap into this rung's Eliashberg solve via
``seed_eigenvector`` (eigenvector continuation) -- automating the whole
warm-start chain instead of cold-starting (and potentially landing on a
different metastable solution) at every rung. With the default
``eigenvalue_method = "arnoldi"`` the chained gap is only the next rung's
start vector, so each rung reports its largest real part; with a
shift-invert method it also selects the eigenpair that overlaps the
previous rung's gap (one branch followed down the ladder, logged once at
INFO and recorded in each rung's outputs). This chaining does not
require the previous rung to have converged: any non-error rung whose seed
files are present is used as the next rung's seed regardless of its FLEX
convergence status, so inspect the summary's ``flex_converged`` column
(below) rather than assuming every warm start came from a converged
self-energy.

Only ``mode.param.T`` is varied between rungs; ``CellShape``, ``Nmat``, and
every other shape-determining field are held fixed across the ladder, which
is what keeps each rung's ``sigma_init``/``seed_eigenvector`` files
shape-compatible with the next rung.

Check the files passed from FLEX to the pairing step before reusing an
output directory. Even a fresh sweep can otherwise pick up an old
susceptibility from a previous calculation at the same temperature.

* For ordinary (non-spin-orbital) ``chi0q_mode = "flex"``, the default
  inputs are ``chiq_s.npz``, ``chiq_c.npz`` and ``green.npz``. If you rename
  a FLEX output, match its input name, e.g. ``[file.output] chiq_s = "spin"``
  and ``[eliashberg] flex_chi_s = "spin.npz"``. The other pairs are
  ``chiq_c`` / ``flex_chi_c`` and ``green`` / ``flex_green``. Dynamic bond
  pairing reads ``flex_bond_archive`` in place of the two susceptibilities.
* A sweep checks these names before the first rung. To use an existing
  file that FLEX will not write, name it explicitly in ``[eliashberg]``
  and place it at the specified path for every temperature. Check its
  physical origin yourself. With no Green file the ordinary static solver
  can still use the bare Green function. Dynamic pairing needs the file.
* For the ordinary static ``chi0q_mode = "load"`` path, set
  ``[file.output] chi0q = "chi0q"``. The optional ``.npz`` suffix is
  added only once. A pairing step that reads the susceptibilities of a
  FLEX rung requires ``[mode.param] IterationMax >= 1``. A zero-step FLEX
  run produces no new susceptibilities.

.. note::

   A general FLEX sweep whose orbitals form several sites (or a folded one)
   writes compact susceptibility archives by default
   (:ref:`sc_pair_space_archives`). Keep ``[file.output] chi_full`` the same
   on every rung: it is not part of the resume check, so changing it
   between the original run and ``--resume`` gives rungs of both layouts.
   Before resuming a sweep that was started with an earlier version, which
   wrote the 6-axis layout, set ``chi_full = true`` if downstream scripts
   expect 6-axis files on every rung. Writing the default
   ``flex_pair_space = "auto"`` explicitly does not change the resume
   check; ``"full"`` does.

.. note::

   Spin-orbital models (``[mode] enable_spin_orbital = true``) are supported
   with ``warm_start = false``, for the static (:ref:`sc_spin_orbital`) and
   the on-site dynamic (:ref:`sc_spin_orbital_dynamic`) solver. Set
   ``filling`` (not ``Ncond``) and ``[eliashberg] chi0q_mode = "flex"``, and
   name ``chiq``, ``chi0q``, ``green`` and ``sigma`` in ``[file.output]``:
   the Eliashberg step reads all four. The four names must differ and be
   plain file names, which are placed in the directory of the rung; an
   absolute name, or one that leaves the directory through ``..``, would be
   shared by the temperatures and is refused, and so is a subdirectory, which
   the FLEX step does not create. In every sweep with
   ``run_eliashberg = true``, ``[eliashberg] output_gap`` and
   ``output_eigenvalue`` are checked before the first FLEX step as well: they
   must differ from each other, from the gap archive (``gap_dynamic.npz`` with
   ``frequency = "dynamic"``) and from the files the FLEX step writes: its
   archives, ``energy`` and ``scf_status`` (names that differ only in case
   count as equal). Every sweep, also one with FLEX only, refuses output names
   that are the same file for two outputs or for two temperatures (an absolute
   name), and a ``summary_file`` that is another file of the sweep.
   ``"load"`` (the default) is refused;
   ``"calc"`` runs with a warning, because it recomputes the bare quantities
   and does not use the FLEX solution. The bond
   channels (``[mode.param] longitudinal_bond_channels`` and
   ``[eliashberg] bond_channels``) are refused with ``run_eliashberg = true``:
   run a FLEX-only sweep, then ``hwave_sc`` on each rung, with
   ``[eliashberg] bond_green`` (:ref:`sc_so_bond_green`) or, when the sweep
   wrote the bond archives, with ``frequency = "dynamic"`` and ``chi0q_mode =
   "flex"`` (:ref:`sc_so_bond_dynamic`). A FLEX-only
   spin-orbital sweep recorded by an earlier version cannot be continued with
   ``--resume``; start it again.

The ``[continuation]`` section
""""""""""""""""""""""""""""""

.. code-block:: toml

    [continuation]
      temperatures   = [0.02, 0.015, 0.01, 0.008, 0.006]  # explicit ladder
      # or, if `temperatures` is absent, a generated ladder:
      #   T_start = 0.02
      #   T_stop  = 0.006
      #   num     = 5
      #   spacing = "linear"          # "linear" (default) or "log"
      output_dir     = "tsweep"       # default
      run_eliashberg = true           # default
      warm_start     = true           # default
      seed_gap       = true           # default
      resume         = false          # default; or pass --resume
      summary_file   = "lambda_vs_T.dat"  # default

- ``temperatures``: an explicit list of temperatures, run in the order given.
  If present it takes precedence over ``T_start``/``T_stop``/``num``.
- ``T_start`` / ``T_stop`` / ``num`` / ``spacing``: used to generate the
  ladder when ``temperatures`` is absent -- ``num`` points between
  ``T_start`` and ``T_stop``, with ``spacing`` ``"linear"`` (default) or
  ``"log"``. Supplying neither ``temperatures`` nor the ``T_start``/``T_stop``/``num``
  triple is a pre-flight error.
- ``output_dir`` (default ``"tsweep"``): the parent directory for the sweep.
  Rung ``idx`` at temperature ``T`` writes to
  ``<output_dir>/<idx>_T<T>/output/`` (``idx`` zero-padded to 3 digits, ``T``
  ``%g``-formatted). This directory replaces ``[file.output]
  path_to_output``. Keep ``[eliashberg] output_gap`` and
  ``output_eigenvalue`` plain file names: an absolute path would be shared by
  the temperatures.
- ``run_eliashberg`` (default ``true``): also run the Eliashberg solver at
  each rung. This requires the base TOML to already have an ``[eliashberg]``
  section -- pre-flight raises an error otherwise, naming the missing
  section. Pre-flight also refuses, before the first FLEX step, a
  ``num_eigenvalues`` that is not an integer,
  a wrong ``fft_workers`` of the dynamic solver, and ``Ncond`` with the static
  solver, which needs ``filling``. Set to ``false`` to run a FLEX-only sweep that chains only
  ``sigma_init``.
- ``warm_start`` (default ``true``): chain each rung's final self-energy
  (converged or not) into the next rung's ``sigma_init``. With
  ``[mode] enable_spin_orbital = true`` it must be set to ``false``: the
  spin-orbital FLEX accepts no ``sigma_init``, so every rung starts from the
  bare state.
- ``seed_gap`` (default ``true``): chain each rung's gap into the next
  rung's ``seed_eigenvector``. This is only active for the dynamic
  Eliashberg solver (``[eliashberg] frequency = "dynamic"``); for a static
  ladder it has no effect, since ``seed_eigenvector`` itself is dynamic-only.
  Under ``arnoldi`` the seed is only the start vector (the largest real part
  is reported at every rung); under a shift-invert method it also selects
  the eigenpair by its overlap with the previous rung's gap (see
  :ref:`sc_seed_eigenvector`).
- ``summary_file`` (default ``"lambda_vs_T.dat"``): filename of the summary
  table written to ``<output_dir>/<summary_file>``.

Running the sweep
""""""""""""""""""""""""""""""

.. code-block:: bash

    $ hwave_tsweep input.toml

Three flags control the run:

- ``--dry-run``: resolve and print the temperature ladder, each rung's
  output directory, and the ``sigma_init``/``seed_eigenvector`` paths that
  would be wired up -- without invoking either solver. The pre-flight checks
  run as in a real sweep. The summary and the manifest are still written: in
  an ``output_dir`` that holds an earlier sweep they replace those of that
  sweep, so use another ``output_dir`` there. Use this to validate
  a ``[continuation]`` config before committing to a long sweep.
- ``--keep-going``: by default a rung whose solver raises an error stops the
  sweep (a broken rung would otherwise poison every downstream seed, and the
  partial summary is still written); with ``--keep-going`` the next rung is
  instead cold-started, and if it succeeds it becomes the seed for
  subsequent rungs again. This is *error continuation within one process*,
  not a restart after the process itself was interrupted.
- ``--resume`` (or ``[continuation] resume = true``): *job-level restart*.
  When a sweep is rerun with resume, ``hwave_tsweep`` skips the longest
  contiguous prefix of already-completed, seedable rungs and restarts at the
  first incomplete one -- seeded from the last valid rung's ``sigma`` and
  dynamic gap, exactly as if the sweep had never stopped. Use it after a
  wall-clock/scheduler kill, a crash, or a manual interrupt.

  A rung counts as completed only when its recorded summary row is non-error
  **and** its on-disk outputs are actually present and parseable (a
  half-written or corrupt ``eigenvalue.dat`` is detected and that rung, plus
  every rung after it, is recomputed). Resume is guarded by a small manifest
  (``tsweep_manifest.json``, written on the first run) recording the resolved
  ladder and a fingerprint of the shape/physics configuration
  (``CellShape``/``SubShape``/``Nmat``/``filling``/``Ncond``/interaction
  files/``[eliashberg]`` frequency/pairing). Resuming against a different
  ladder or configuration **fails fast** rather than mixing incompatible
  results. A sweep started by an earlier version whose ``[eliashberg]`` table
  has a known key not in lower case may be refused too: that version recorded
  the keys as written, and its ``hwave_sc`` ignored such a key outside
  spin-orbital mode. Start it again in a fresh ``output_dir``. Sweeps that solve the dynamic Eliashberg equation require manifest
  version **5** for the channel selection change (#404), or **6** if they
  use a shift-invert eigenvalue method (#439). Even with ``seed_gap = true``,
  the first rung has no seed. This applies both to ``run_eliashberg = true``
  with ``frequency = "dynamic"`` and to pairing within FLEX
  (``longitudinal_bond_pairing``). Other static and
  FLEX-only sweeps still use and resume version **4**. If the version is incompatible,
  start in a fresh ``output_dir`` without ``--resume`` and with
  ``[continuation] resume = false``.
  The summary is written atomically after every rung and the
  manifest when the sweep is established,
  so an interruption can never leave a truncated checkpoint. Without
  resume (neither ``--resume`` nor ``[continuation] resume = true``) a rerun
  starts fresh and overwrites the existing sweep
  rung-by-rung (a warning is logged when it detects an existing sweep).

When reusing a rung, ``--resume`` compares the leading eigenvalue in its
file with the summary at the summary's precision (six decimal places)
and checks the parity match. Seed arrays must be nonempty and finite.
A dynamic gap's stored ``T``, if present, must match the rung that
**produced** it. A gap marked ``eigen_converged = false`` cannot seed the
next rung. If a check fails, the sweep recomputes that rung and all
subsequent rungs.

The exit status is ``1`` when at least one rung has the status ``error`` in the
summary, also with ``--keep-going``, or when the input is refused before the
first rung, and ``0`` otherwise. A rung whose FLEX step did not converge
(status ``not_converged``) is not an error.

The three are distinct: **warm start** (``warm_start``/``seed_gap``) chains
one rung's result into the *next* rung's seed within a single run;
**--keep-going** decides what happens *after a rung errors* within one run;
**--resume** decides what happens when a *whole run* is restarted.

Summary file
""""""""""""""""""""""""""""""

Each run writes ``<output_dir>/<summary_file>`` (default
``tsweep/lambda_vs_T.dat``), one row per rung:

.. code-block:: text

    # idx  T  status  error_stage  Re_lambda  Im_lambda  parity_match  flex_converged  flex_iter  sector_selection  eigenvalue_selection  seed_branch  rpa_past_pole
    # ... (comment lines describing the last four columns)
    0 0.02   ok    none 0.845000 0.000000 1 1 18 channel         LR 0  0
    1 0.015  ok    none 0.902000 0.000000 1 1 22 channel         LR 0  1
    2 0.01   error flex nan      nan      -1 0 -1 -               -  -1 -1
    ...

``status`` is one of:

- ``ok`` -- FLEX converged and, if ``run_eliashberg``, the leading eigenpair
  was parsed from this rung's ``eigenvalue.dat``.
- ``not_converged`` -- FLEX ran to ``IterationMax`` without meeting ``EPS``,
  but still wrote a usable self-energy (and gap, if Eliashberg ran); such a
  rung is still eligible to seed the next one.
- ``error`` -- a solver raised, or (with ``run_eliashberg``) ``eigenvalue.dat``
  was missing or unparseable; ``error_stage`` then records which solver
  failed (``flex`` or ``eliashberg``).
- ``dry`` -- a row produced by ``--dry-run``; no solver was invoked.

Missing floats (``Re_lambda``/``Im_lambda`` when Eliashberg did not run or
failed) print as ``nan``; missing integer fields (``parity_match``,
``flex_converged``, ``flex_iter``, ``seed_branch``, ``rpa_past_pole``) print as ``-1``. ``error_stage`` is
``none`` unless ``status = error``. ``parity_match`` records the leader's
``match`` flag from the rung's ``eigenvalue.dat``. It
does not show whether the leader stayed on the same branch as the previous
rung (see :ref:`sc_seed_eigenvector` for how to check that).

Columns 10-12 are copied from the header of the rung's
``eigenvalue.dat``:

- ``sector_selection`` -- the sector in which the parity match was found
  (the dynamic file's ``# sector_selection`` line): ``channel`` (the
  requested even-frequency sector), ``combined_parity`` (only in a listing
  written by an earlier version), or ``none``. Require ``sector_selection = channel`` as well as
  ``parity_match = 1`` to select the even-frequency channel.
- ``eigenvalue_selection`` -- the criterion that produced the reported value
  (the ``# eigenvalue_selection`` line, e.g. ``LR_projected``, ``LM``,
  ``LR``, ``LR_retry``, ``shift-invert``; the full list is under
  ``eigenvalue_selection`` in the Outputs of
  :ref:`sc_dynamic_frequency`).
- ``seed_branch`` -- ``1`` when the file carries the seed-tracked-branch note
  of a seeded shift-invert run (the reported value is the branch that
  overlaps the seed most, not necessarily the largest real part), ``0`` when
  it does not, ``-1`` when the file records no ``eigenvalue_selection`` or
  the row has no eigenvalue.

For the two string columns ``sector_selection`` and ``eigenvalue_selection``,
``unknown`` means that the eigenvalue file does not record the field (static
runs, and files written before the field existed) and ``-`` means that the
row has no eigenvalue. The first nine columns keep their positions.

Column 13, ``rpa_past_pole``, says whether the rung is past the static RPA
pole of a channel (:ref:`the final iterate past the pole <flex_onsite_rpa_pole>`, :ref:`bond_rpa_pole`): its
FLEX state, and every :math:`\lambda` computed from it, then describes no
stable state, so do not use that rung in a :math:`T_c` or phase-boundary
analysis.

- ``1`` -- the rung's FLEX run flagged it (``"rpa_past_pole": True`` in the
  result of ``hwave.qlms.run``), or its ``eigenvalue.dat`` carries a
  ``# rpa_past_pole`` line set to ``true`` (``# rpa_past_pole = true`` from
  the static solver, ``# rpa_past_pole=true`` from the dynamic one;
  ``hwave_sc`` reads the flag from the FLEX archives or recomputes it). ``hwave_tsweep`` also logs one WARNING for
  each such rung, naming its temperature.
- ``0`` -- the rung's FLEX run checked every channel and found it below
  the pole (``"rpa_past_pole": False`` in the result of
  ``hwave.qlms.run``), and its ``eigenvalue.dat`` (if any) does not flag
  it.
- ``-1`` -- unknown: the FLEX check could not run (``IterationMax = 0``, an
  IR bosonic axis without the :math:`i\nu = 0` node, an indicator that
  could not be computed, a final bond map without indicators; see
  :ref:`the final iterate past the pole <flex_onsite_rpa_pole>`;
  ``hwave.qlms.run`` then returns no ``rpa_past_pole`` key), a dry-run row, a rung whose FLEX run failed, or a
  rung reused by ``--resume`` from a summary written before this column
  whose files carry no pole keys. The pole keys are written only past the
  pole, so their absence cannot tell a rung below the pole from one
  computed before the check existed; such a rung stays ``-1``. A reused
  rung whose ``eigenvalue.dat`` or FLEX archives (``rpa_past_pole`` or a
  bond-prefixed ``*_rpa_past_pole`` member) carry the flag reads ``1``,
  also in a FLEX-only sweep, and a recorded ``0`` or ``1`` is kept.

The header spans several ``#`` lines. A downstream parser should skip every
``#`` line (``comment='#'``, ``numpy.loadtxt``, ``awk '!/^#/'``), not a fixed
number of lines; ``hwave.tsweep.read_summary_rows`` reads the current
13-column summaries and the older 12- and 9-column ones (``rpa_past_pole``
reads ``-1`` for these). Column 13 is read as ``rpa_past_pole`` only when
the file's column-name line (``# idx ...``) names it as its 13th column and
every such line of the file is the same; the schema is decided once for
the whole file. In a summary without such a line, with conflicting ones, or
naming the flag in another column, a 13th column is a downstream field and
is ignored (``-1``, which ``--resume`` back-fills). A summary written before these columns existed is still read
by ``--resume`` if its manifest is compatible. The selection of
each reused rung is then taken from that rung's ``eigenvalue.dat``, or is
``- - -1`` in a FLEX-only sweep, and ``rpa_past_pole`` as described above.

**Selecting rungs for a** :math:`T_c` **or phase-boundary analysis.** Use
only rows with ``status = ok``, ``parity_match = 1``,
``sector_selection = channel`` (dynamic runs; static runs record
``unknown``) and ``rpa_past_pole = 0``. A ``-1`` is not "below the pole":
for such a rung, check its log (the FLEX WARNING) or its archives, or
rerun it.

.. code-block:: python

    from hwave.tsweep import read_summary_rows

    rows = read_summary_rows("tsweep/lambda_vs_T.dat")
    usable = [r for r in rows
              if r["status"] == "ok" and r["match"] == 1
              and r["sector_selection"] in ("channel", "unknown")  # "unknown": static
              and r["rpa_past_pole"] == 0]
    unchecked = [r["T"] for r in rows if r["rpa_past_pole"] == -1]
    T, lam = [r["T"] for r in usable], [r["re"] for r in usable]

The row keys are those of the summary columns, with ``match`` for
``parity_match`` and ``re`` / ``im`` for ``Re_lambda`` / ``Im_lambda``.

Example
""""""""""""""""""""""""""""""

.. code-block:: toml

    [mode]
      mode        = "FLEX"
      calc_scheme = "reduced"   # required here: see the note below

    [mode.param]
      T         = 0.02
      CellShape = [32, 32, 1]
      SubShape  = [1, 1, 1]
      Nmat      = 512
      filling   = 0.75

    [file]
    [file.input]
      path_to_input = "."

    [file.input.interaction]
      path_to_input = "."
      Geometry      = "geom.dat"
      Transfer      = "transfer.dat"
      CoulombIntra  = "coulombintra.dat"
      CoulombInter  = "coulombinter.dat"

    [file.output]
      path_to_output = "output"
      green          = "green"   # required by the dynamic pairing step

    [eliashberg]
      frequency     = "dynamic"
      chi0q_mode    = "flex"
      pairing_type  = "singlet"
      solver_mode   = "eigenvalue"   # required by hwave_tsweep pre-flight

    [continuation]
      T_start        = 0.02
      T_stop         = 0.005
      num            = 6
      spacing        = "log"
      run_eliashberg = true
      warm_start     = true
      seed_gap       = true

.. note::

   **Why this example pins** ``calc_scheme = "reduced"``. Since version 2.0
   the default is ``calc_scheme = "auto"``, which promotes ``CoulombInter``
   (and ``Hund``, ``Ising``, the aggregate ``Coulomb``) to ``general``. The
   ``general`` FLEX path accepts the off-site ``CoulombInter`` this
   workflow uses (as its Hartree vertex only, with a warning; it is
   spin-free only), so under the default the sweep would run on the
   ``general`` path and produce different susceptibilities. Requesting
   ``reduced`` explicitly keeps the scheme that H-wave 1.0.x used for this
   input:

   .. code-block:: toml

      [mode]
        mode        = "FLEX"
        calc_scheme = "reduced"

   ``reduced`` is a documented approximation, so it is warned about once at
   construction, and the Eliashberg step **will** print the approximation
   warning described in
   :ref:`Supported interactions <sc_supported_inter>`. Both are expected here
   and not a misconfiguration. Drop the ``calc_scheme`` line (or set
   ``general``) when you need the inter-orbital channels dressed as well;
   off-site ``Exchange`` / ``PairHop`` are the only two-body terms the
   ``general`` path still rejects.

This descends from :math:`T = 0.02` to :math:`T = 0.005` over 6
log-spaced rungs, running FLEX + dynamic Eliashberg at each, chaining both
``sigma_init`` and ``seed_eigenvector``, and writing
``tsweep/lambda_vs_T.dat`` -- a :math:`\lambda(T)` table from which
:math:`T_c` can be estimated as the point where the leading physical
eigenvalue crosses 1.

Memory note
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The dynamic solver stores several full-frequency tensors (the pairing vertex,
the pair bubble, and the gap), so its peak memory scales roughly as
:math:`\mathcal{O}(N_{\mathrm{orb}}^4\, N_k\, N_{\mathrm{mat}})` and grows
quickly with the orbital count, k-mesh, and number of Matsubara frequencies
(for archives in the full or reduced layout; a compact archive needs less,
see the stage tables in :ref:`sc_dynamic_memory_packing`).
Before allocating, ``hwave_sc`` estimates the peak requirement and aborts if it
would exceed the limit; set ``[eliashberg] mem_limit_gb`` to cap it explicitly
(``0`` disables the guard), otherwise a fraction of the available RAM is used
(see :ref:`sc_dynamic_memory_packing` for that figure and for running several
cases on one node).
The estimate reads the stored ``Nmat`` (the Matsubara-frequency axis) from the
on-disk file headers (``chiq_s.npz`` / ``chiq_c.npz`` / ``green.npz``) rather
than trusting only the configured value, so a file whose stored ``Nmat`` differs
from the configuration is rejected up front (before allocation) instead of
causing an out-of-memory crash mid-load. (The k-mesh and orbital count are taken
from the configuration; a mismatch there surfaces as a reshape error from the
loader.)

.. _sc_dynamic_memory_packing:

Several runs on one node
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**What the guard sees.** The guard compares the estimate with 80 % of the
memory available *at the moment of the check*, just before the solver reads
the FLEX archives. That figure is the smaller of the node's available memory
and, when the process runs under a cgroup memory limit (PBS and Slurm jobs
that confine memory with cgroups do), the limit minus the current usage of
that cgroup. Every level from the process's cgroup up to the root is read
(cgroup v2 ``memory.max`` / ``memory.current``, cgroup v1
``memory.limit_in_bytes`` / ``memory.usage_in_bytes``) and the tightest one
wins; reclaimable page cache (``inactive_file``, e.g. the archives the FLEX
step just wrote) is not counted as used, and an unlimited level (``max``) is
skipped. Where these files do not exist (e.g. macOS), or when the scheduler
enforces memory without cgroups, only the node figure is used; set
``[eliashberg] mem_limit_gb`` then. An INFO line names the bound that was
used (once per bound and process; repeated checks log it at DEBUG), for
example

.. code-block:: text

   available memory 61.20 GiB, bounded by the cgroup limit
   /sys/fs/cgroup/.../memory.max minus its usage (node available 230.40 GiB)

An explicit ``[eliashberg] mem_limit_gb`` replaces this figure: it is used as
given (not multiplied by 0.8), and neither the node nor the cgroup is read.
The guard covers the Eliashberg step only; nothing guards the FLEX step.

The guard checks once. It cannot see runs that share the node or the job and
will start allocating later: several runs that each pass the check while the
others are still in their FLEX step can later be in their Eliashberg step at
the same time and together exhaust the memory (an ``Unable to allocate``
error, or the process killed by the system).

**Per-case peak.** ``hwave_tsweep`` runs FLEX and then Eliashberg for each
rung in one process. The FLEX solver of the rung is released before the
Eliashberg step (the next rung's warm start reads ``sigma.npz`` from disk),
and the Eliashberg step drops the archived :math:`\chi_s`, :math:`\chi_c` and
:math:`G` as soon as the vertex and the pair bubble are built. Before the step
one INFO line reports the FLEX arrays still resident in the process (0 once
they are released), the estimated Eliashberg peak and their sum, which is the
peak to budget for the Eliashberg step (while FLEX itself runs, its own peak
applies instead):

.. code-block:: text

   dynamic Eliashberg per-case memory: FLEX arrays still resident 0.00 GiB +
   estimated Eliashberg peak 40.52 GiB = sum 40.52 GiB (...)

The peak of a run is the larger of the FLEX step's peak and this sum. The
estimate is the largest of the stages of the solve, and the preceding INFO
line lists them (``dynamic Eliashberg memory by stage``). With
:math:`T_4 = 16\, N_{\mathrm{orb}}^4 N_k N_{\mathrm{mat}}` bytes (one complex
four-leg tensor: :math:`\chi_s`, :math:`\chi_c`, the vertex, its
:math:`(\mathbf{r}, \tau)` form, the pair bubble) and :math:`T_2 = T_4 /
N_{\mathrm{orb}}^2` (one gap vector, or the Green function), the stages of the
uniform-grid solve for archives in the full or reduced layout are

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - stage (log key)
     - resident at its peak
   * - load (``load``)
     - :math:`\chi_s`, :math:`\chi_c`, :math:`G`, and the two archives as
       read: :math:`2\,T_4 + T_2 + 2R` with :math:`R = 16\, d^2 N_k
       N_{\mathrm{mat}}`, :math:`d` the last axis of the stored
       :math:`\chi`: :math:`2 N_{\mathrm{orb}}` for a ``calc_scheme =
       "reduced"`` archive (:math:`R = 64\, N_{\mathrm{orb}}^2 N_k
       N_{\mathrm{mat}}`), :math:`N_{\mathrm{orb}}` for a full
       ``"general"`` archive (:math:`R = T_2`; its expansion is a view, so
       this slightly over-counts)
   * - vertex (``vertex``)
     - :math:`\chi_s`, :math:`\chi_c`, :math:`G` and the vertex:
       :math:`3\,T_4 + T_2`
   * - pair bubble (``pair bubble``)
     - the vertex, :math:`G`, its reversal and the pair bubble:
       :math:`2\,T_4 + 2\,T_2`
   * - transform of the vertex to :math:`(\mathbf{r}, \tau)` (``transform``)
     - the vertex, the pair bubble, three FFT buffers and the start gap:
       :math:`5\,T_4 + T_2`
   * - eigen solve (``eigen solve``)
     - the transformed vertex, the pair bubble, the start gap, the seed
       (:math:`s = 1` with ``seed_eigenvector``, else 0) and the solver's
       vectors: :math:`2\,T_4 + (1 + s + E)\,T_2`

For a **compact** archive (``chi_orbital_layout = "pairs"``,
:ref:`sc_pair_space_archives`), let :math:`U = 16\, |P|^2 N_k N_{\mathrm{mat}}`
be the bytes of one compact vertex. The uniform-grid stages change as follows.
The gap size :math:`T_2` and solver vector count :math:`E` stay the same.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - stage (log key)
     - resident at its peak
   * - ``interaction``
     - Two full, frequency-independent spin and charge matrices plus
       workspace for construction, checking support and gathering the
       compact blocks. This stage precedes the archive load.
   * - ``load``
     - :math:`2U + 2T_2` for the two stored blocks and the Green function
       during conversion
   * - ``vertex``
     - :math:`3U + T_2` plus temporary single-frequency slices
   * - ``pair bubble``
     - :math:`U + 2T_2` for the vertex and the two Green functions
   * - ``transform``
     - :math:`4U + (3 + s)T_2` including the initial gap and optional seed
   * - ``eigen solve``
     - :math:`U + (3 + s + E)T_2` plus one block of vertex elements
       (up to 16 MiB or one row if larger, zero for one orbital per site)

For compact IR runs, the susceptibility and vertex buffers use
:math:`|P|^2` elements per momentum and frequency or time node, including
the fit and refit stages. The two Green functions, seed, solver vectors
and output still use :math:`N_{\mathrm{orb}}^2` elements per momentum and
frequency. The log includes the single-frequency buffers in each estimate.
The ``interaction`` stage precedes the archive load in these runs too. Its
two full matrices hold :math:`N_{\mathrm{orb}}^4` elements per momentum
whatever the number of frequency nodes. It can be the largest stage for
IR-native archives with many orbitals on many sites, few nodes and a
moderate ``Nmat``.

:math:`E` counts the vectors of the eigen solver, as the largest over the
paths the settings allow (which one runs is decided inside the solve). With
``num_eigenvalues`` :math:`= k` and the 6 work vectors of one kernel
application, one ARPACK solve for :math:`m` eigenvalues holds
:math:`A(m) = \max(n_{cv} + 11, X)` vectors, with the basis
:math:`n_{cv} = \max(2m+1, 20)` and its extraction of the eigenvectors
:math:`X = n_{cv} + m + 5` (scipy 1.17 and later) or :math:`X = 2 n_{cv} + 5`
(earlier releases, which keep a second basis while extracting; measured on
scipy 1.15 and 1.16). Arnoldi (the default) holds at most
:math:`k + 1 + \max(A(k), A(6))` vectors (the re-solve for the largest real
part keeps the first :math:`k` vectors; :math:`A(6)` is its spectral-radius
probe), e.g. 47 for :math:`k = 10` and 34 for :math:`k = 2` (58 and 48 with
scipy before 1.17); ``solver_mode = "iteration"`` holds 13; a
shift-invert run with a seed holds :math:`n_{cv} + 13` plus the inner solver's
workspace (GMRES 26, LGMRES 80, BiCGSTAB 8) while the operator is applied, or
:math:`1 + X` while the eigenvectors are extracted or :math:`1 + A(6)` in its
spectral-radius solve when one of these is larger. Without a seed a shift-invert
method runs Arnoldi instead, which needs less, and the estimate keeps the
larger number. The dense fallback of a failed ARPACK solve is counted too: it
holds about :math:`4d^2` elements, up to about 244 MiB, and runs when the
dimension :math:`d` of the solved operator is at most 2000. That operator is
the full kernel (:math:`d = n`, the length of a gap vector) or, for a kernel
that conserves the channel, its projection on the channel sector, with
:math:`d \approx n/4`; the seeded shift-invert solve is never projected. The
estimate does not know which one runs and counts the larger
(for :math:`n \approx 8000` this is the 244 MiB). Every stage adds the S and C matrices,
the two static slices of the pole check and 1 MiB. For a compact archive
these matrices and slices hold :math:`|P|^2` elements per momentum, and the
``interaction`` stage, which counts its own matrices, adds only the 1 MiB.

On the IR basis, uniform archives are fitted first (``compress``:
:math:`3\,T_4 + T_2` plus the fit's buffers), IR-native archives are refit
from their stored nodes onto the run's (``refit``), and the later stages hold
tensors on the IR nodes only. Two stages scale with the configured ``Nmat``
:math:`N_c` (the output grid) rather than the nodes: the fit of a
``seed_eigenvector`` (``seed``, :math:`2.25\, T_2(N_c)`) and the densified
output gap with its gauge-fixed copy and four sector reflections
(``output``, :math:`6\, T_2(N_c)`). The ``output`` stage also counts the
matrix from the :math:`n_F` fermionic nodes to the output grid
(:math:`16\, N_c\, n_F` bytes) and the :math:`k` eigenvectors on the IR nodes twice, as returned and as reordered
(none for the power iteration). The IR axes also keep the fit and
evaluation matrices of the uniform grid for the rest of the solve, complex
and of size :math:`N_c \times L`: with uniform archives the bosonic pairs
(:math:`16\, N_c (4 L_B + 1)` bytes) and the fermionic pair
(:math:`32\, N_c L_F` bytes), with IR-native archives the fermionic pair
only; with one orbital, a small k grid and a large ``Nmat`` they can
dominate. For IR runs the peak is usually the fit of uniform archives, or the
output stage for IR-native archives with a large ``Nmat``.

Measured with ``tracemalloc`` (1 to 4 orbitals; uniform, IR and IR-native
archives; arnoldi with ``num_eigenvalues`` 2 and 10, the re-solve for the
largest real part, shift-invert, iteration) on scipy 1.15.3 with numpy 2.2.6
and on scipy 1.17.1 with numpy 1.26.4 and 2.4.6, the estimate lies between
1.0 and about 1.35 times the measured peak. It is known to be higher in two
cases: a kernel that conserves the channel's frequency parity (e.g. one
orbital) is solved on the projected sector, where the estimate can be about
twice the peak; and small runs (:math:`n` up to about 8000), where the
dense-fallback term (up to about 244 MiB) can dominate.

For a 4-orbital model with :math:`16 \times 16 \times 4` k points and
``Nmat = 2048``, :math:`T_4 = 8` GiB: the stages are load 20.52, vertex 24.52,
pair bubble 17.02, transform 40.52 and eigen solve 40.02 GiB (default arnoldi,
``num_eigenvalues = 10``), so the transform stage is the peak at 40.52 GiB;
with scipy before 1.17 the eigen solve, 45.52 GiB, is the peak.
The FLEX step's own peak depends on the scheme and the options; measure it
once on one case (the job's maximum resident memory, e.g.
``resources_used.mem`` of PBS or ``MaxRSS`` of Slurm's ``sacct``) rather than
estimating it.

.. note::

   Runs that passed the guard before issue #393 was fixed may now be refused,
   for two reasons: the estimate is now the stage-based one above (it was
   :math:`1.5\,(2\,T_4 + 4\,T_2)`, 27 GiB instead of about 40 GiB in the
   example), and the default limit is now also bounded by the job's cgroup
   limit. Many such runs were at risk of running out of memory in the
   transform or the eigen solve. A run known to fit (one between 80 % and
   100 % of the memory, or the one-orbital case where the estimate is about
   twice the peak) can still set ``[eliashberg] mem_limit_gb``.

**Packing runs.** To run :math:`n` cases on one node or in one job:

- budget each case at the larger of its measured FLEX peak and the
  estimated Eliashberg peak (the INFO line), and keep :math:`n` times that
  below the memory of the node or the job;
- give each run its share with ``[eliashberg] mem_limit_gb``, leaving
  headroom because the value is used as given: for example
  :math:`0.8 \times` (the memory of the node or job) :math:`/ n`, in GiB. A
  run whose estimate exceeds its share is refused before it allocates,
  whatever the other runs are doing at that moment. This guards the
  Eliashberg step only, not FLEX;
- better still, submit each case as its own job with its own memory request:
  the scheduler then enforces the limit through the job's cgroup, and the
  guard reads that limit. Request about 25 % above the logged estimate plus
  the process's baseline usage (the 0.8 factor of the guard), or set
  ``mem_limit_gb`` explicitly.

When the guard refuses a run, its message says which limit was used; reduce
``Nmat`` or the k grid, run fewer cases at the same time, or set
``mem_limit_gb``.

Performance note
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The eigenvalue solve is dominated by repeated applications of the kernel. Two
optimizations keep this cheap: the vertex's imaginary-time transform (the
kernel's most expensive step) is precomputed once instead of on every matvec,
and the spatial FFTs are run in parallel via ``scipy.fft``. ``[eliashberg]
fft_workers`` sets the number of FFT worker threads: ``1`` (default) keeps the
serial numpy path unchanged from previous releases, ``-1`` uses all cores
(opt-in); set a smaller number (e.g. matching ``OMP_NUM_THREADS``) when running
several dynamic solves concurrently to avoid oversubscribing the CPU. Together
these give roughly a 4x speedup at ``norb = 2``, ``N_k = 1024``,
``N_{mat} = 1024``. On the GPU (``gpu = true``) the FFTs already run on the
device and ``fft_workers`` is ignored.

.. _sc_dynamic_ir_en:

IR-basis (sparse-ir) compression of the Matsubara axis
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``matsubara_basis = "ir"`` replaces the dynamic mode's uniform Matsubara grid
(``Nmat`` points) by the sparse sampling nodes of the intermediate
representation (IR) basis -- typically 50-100 nodes, improving with lower
temperature. Requires the optional
`sparse-ir <https://sparse-ir.readthedocs.io>`_ package
(``pip install -U "sparse-ir>=2.1.5" "pylibsparseir>=0.10"``). The kernel, the eigen-iteration, and the parity
filtering all run on the sparse nodes, cutting the frequency-axis memory and
compute by ``Nmat/L`` (20-40x). Note that ``Nmat`` keeps its role: the
preceding FLEX run still produces (and must converge on) the uniform
``Nmat`` grid that the IR loader reads, and the outputs below are densified
back onto it -- IR compresses the dynamic solver's INTERNAL frequency axis,
whose node count is set by ``beta * ir_wmax`` and ``ir_tol``, not by
``Nmat``. Composes with GPU execution (``gpu = true``, which still requires
CuPy; ``fft_workers`` keeps its meaning for the CPU spatial FFTs and is
ignored on the GPU).

Outputs (``gap_dynamic.npz`` / ``gap.dat``) are densified back to the uniform
grid, so downstream analysis works unchanged (the npz gains provenance
metadata such as ``matsubara_basis``).

When the FLEX run itself uses ``[mode.param] matsubara_basis = "ir"`` with
``write_densified = false`` (IR-native output files, recognizable by their
``frequency_grid = "sparse_ir_nodes"`` key), the dynamic solver with
``matsubara_basis = "ir"`` consumes them directly: the stored node values
are used as-is when the node sets coincide (the common case), or refit onto
this run's basis otherwise (logged, with a residual check). The temperature
must match the FLEX run (a mismatch is an error — the susceptibilities are
physics input). With ``matsubara_basis = "uniform"``, IR-native inputs are
rejected with an explicit error; either switch this solver to ``"ir"`` or
re-run FLEX with ``write_densified = true``.

.. note::

   FLEX outputs computed on the uniform FFT grid (``chiq_s.npz`` etc.) carry
   ``O(beta/Nmat)`` discretization artifacts (a delta(tau)-derived constant
   offset plus aliasing images). The IR loader isolates and discards the
   constant when it is small (logged); if the fitted constant is
   COMPARABLE to the data scale it cannot be the discretization artifact,
   and the run stops with an error instead of silently corrupting the
   result (remedies, also printed by the error: use the automatic
   ``ir_wmax`` or a value near ``3*(bandwidth + max interaction)``;
   increase the FLEX ``Nmat``; set ``ir_keep_static_chi = true`` to
   retain a genuinely static component; or fall back to
   ``matsubara_basis = "uniform"``). The eigenvalue difference between
   the IR and uniform paths is bounded by this input-data quality
   (measured ~1.5e-2 relative at ``Nmat=128`` and ~4e-3 at ``Nmat=512``
   on the small test fixture with the dispersion-based automatic
   ``ir_wmax``; these numbers are fixture-specific, not a general
   guarantee); both converge to the same continuum limit as ``Nmat``
   grows. For production use, validate once per model: raise the FLEX
   ``Nmat`` (or compare a uniform run against the IR run at the same
   ``Nmat``) and check that the leading eigenvalue shift is within your
   tolerance.

.. warning::

   Dynamic IR results computed with H-wave 1.0.x can carry a
   frequency-independent (instantaneous) part of the pairing vertex
   incorrectly: 1.0.x fitted that constant into the bosonic IR basis,
   where a :math:`\delta(\tau)` component is aliased, instead of keeping
   it as a flat operator. How much the reported leading eigenvalue moves
   depends on how large that constant is *relative to the dynamic
   vertex*. It is large — and ``lambda`` shifts substantially — for a
   model with a large static susceptibility, i.e. off-site
   ``CoulombInter`` near a charge instability. For a **pure on-site
   Hubbard model** the constant is present (the bare singlet term is
   :math:`+U`, not zero — see the change note below) but small next to the
   dynamic part, and the singlet **leading eigenvalue is reproduced** on
   the IR basis to basis-truncation accuracy: a check on the shipped
   single-band fixture (:math:`U = 2.5`, :math:`4\times4`, :math:`T = 0.5`,
   ``Nmat = 64``) gives a uniform-vs-IR relative difference of
   :math:`1.8\times10^{-4}` at a pinned ``ir_wmax``. So recompute a 1.0.x IR
   run when it declared an off-site ``CoulombInter`` (large ``lambda``
   changes are expected there — they were the bug, not a physics change);
   a pure on-site run's leading eigenvalue was already right, though its
   gap eigenvector and any unprojected iteration were affected by the
   separate instantaneous-prescription defect described in the change note
   below. The automatic ``ir_wmax`` estimate also changed to a
   dispersion-based bound and is now much smaller (and correct) on
   realistic multi-hopping models.

.. _sc_dynamic_ir_instantaneous_en:

.. warning::

   **Changed in this version.** With ``matsubara_basis = "ir"``, the
   frequency-independent (instantaneous) part of the pairing vertex now
   multiplies the exact Matsubara sum of the pair bubble, i.e. the midpoint
   :math:`\tfrac12\bigl(F(0^+)-F(\beta^-)\bigr)` of its jump at
   :math:`\tau = 0`, instead of the one-sided value :math:`F(0^+)` used
   before. This applies to the ordinary (on-site) dynamic solver as much as
   to the bond-resolved one; the uniform-grid path is unaffected.

   What it changes. On a frequency-even pair amplitude the two
   prescriptions coincide (its even-:math:`l` IR coefficients vanish). The
   old prescription additionally mapped odd-frequency components into the
   even sector; since it never acted the other way, the old operator was
   block-triangular with respect to frequency parity and had the SAME
   spectrum as the new one -- so the leading eigenvalue of a
   parity-projected solve and the eigenvalues returned by the eigenvalue
   solver are unchanged, while eigenvectors and the behaviour of an
   unprojected iteration were affected. Two practical consequences of that
   are now gone: the parity guard of the power iteration reported a leakage
   of order :math:`10^{-1}` and switched to the unprojected iteration,
   which in a triplet run can converge to the even-parity (singlet-sector)
   eigenvalue; and the gap function of the odd-parity channel returned by
   the eigenvalue solver carried an even-parity admixture.

   Who is affected. Any ``matsubara_basis = "ir"`` run whose instantaneous
   vertex is nonzero. In the singlet channel the bare term is
   :math:`\tfrac12(S+C)` of the Kuroki spin and charge matrices, nonzero
   for essentially every density-type model (a pure Hubbard model gives
   :math:`+U`). In the triplet channel the bare term is
   :math:`\tfrac12(C-S)`, zero for a pure Hubbard model and nonzero
   wherever the assembled matrices differ -- the generic outcome of an
   inter-orbital :math:`U'`, a Hund or Ising term (on-site or off-site) or
   an off-site density interaction (particular combinations can cancel).
   Re-run an earlier IR run if its log carried the "does not
   commute with parity" warning (its projection was off) or if its gap
   function is used, in particular triplet runs; eigenvalues of
   parity-projected singlet runs are unchanged.

.. warning::

   **Changed in this version.** With ``matsubara_basis = "ir"``, the gap
   function written on the ``Nmat`` grid (``gap_dynamic.npz``, and
   ``gap.dat`` taken from it) is now right when the gap has a
   frequency-independent part, as it does for a frequency-independent
   attraction or, more weakly, for any instantaneous part of the vertex.
   The IR basis cannot represent a constant, so earlier files are right at
   the IR nodes only and oscillate between them with an error of the size of
   the constant. Eigenvalues are not affected. Recompute an earlier IR run
   if its gap function is used.

   The values on the uniform grid are a regularized reconstruction from the
   values at the nodes, which alone do not determine the constant uniquely.
   Its error is of the order of ``ir_tol`` only when the spectrum of the
   frequency-dependent part lies inside ``ir_wmax``. A warning is given when
   the coefficients at the end of the basis still hold more than 1 % of the
   gap (more than 30 times ``ir_tol`` if that is larger); the written values are then wrong by about that much. The usual
   reason is the finite ``Nmat`` of the susceptibilities: increase ``Nmat`` of
   the run that wrote them and of ``hwave_sc``. If that does not help, raise
   ``ir_wmax``.

   sparse-ir with a backend (pylibsparseir) older than 0.10 returns wrong basis functions at Matsubara
   indices :math:`|n| \ge 40\,\beta\,\omega_{\max}`. A run that needs such
   frequencies, i.e. a large ``Nmat`` at high temperature, now stops with a
   message instead of using them. Upgrading sparse-ir alone may keep the old
   backend, so upgrade both with the command above.

.. _sc_dynamic_gpu_en:

GPU execution (CuPy)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Setting ``gpu = true`` in the ``[eliashberg]`` section runs the kernel
applications (the eigensolver's matvec) on a GPU. The two large
invariant tensors (the pair bubble :math:`[GG]` and the pairing vertex) are
moved to the device once before the iteration starts; each iteration then only
transfers the gap vector. For a compact archive
(:ref:`sc_pair_space_archives`) the vertex holds only the same-site pairs, and
the dynamic solver keeps the pair bubble as two Green functions. The result is numerically
identical to the CPU run (within double-precision round-off).

- Applies to ``frequency = "dynamic"`` and ``frequency = "static"``. The
  memory formulas and the reference point below are for the dynamic solver.
  Without ``bond_channels``, the static solver holds one vertex and one pair
  bubble with no frequency axis, at most
  :math:`2 \times 16\, N_{\mathrm{orb}}^4\, N_k` bytes, and about twice that
  while the kernel is built, plus workspace.
- Requires `CuPy <https://cupy.dev/>`_ and a usable CUDA device. When CuPy is
  missing or no device is found, the solver warns and falls back to the CPU
  (numpy) path automatically -- same result, only slower.
- ``gpu_required = true`` (default ``false``) turns the silent CPU fallback
  into a hard error: if ``gpu = true`` is requested but no usable CuPy/CUDA
  backend exists, the solver raises instead of quietly running on the CPU, so
  a large scheduler job fails fast rather than turning a short GPU run into a
  very long CPU run. The same flag is honored by the FLEX and RPA solvers.
- Before the large device allocation, the FLEX, RPA and dynamic
  Eliashberg GPU paths run an advisory VRAM preflight: if the estimated
  resident tensors exceed the free device memory, they log a warning naming
  the solver and the estimated/free amounts (CuPy still raises a hard out-of-memory error on the actual
  allocation).
- For an archive in the full or reduced layout, the GPU memory requirement is
  roughly the two resident tensors,
  :math:`2 \times 16\, N_{\mathrm{orb}}^4\, N_k\, N_{\mathrm{mat}}` bytes,
  plus workspace. For a compact archive the device holds the compact vertex,
  :math:`U = 16\, |P|^2 N_k N_{\mathrm{mat}}` bytes with :math:`|P|`
  the number of same-site orbital pairs, and two Green functions of
  :math:`T_2 = 16\, N_{\mathrm{orb}}^2 N_k N_{\mathrm{mat}}` bytes each; with the
  workspace of the vertex transform and of the kernel, the preflight on the
  uniform grid estimates :math:`2T_2 + \max(4U,\, 2U + 7T_2)`. With
  ``matsubara_basis = "ir"``, for either layout, the arrays are held on IR
  nodes instead of the :math:`N_{\mathrm{mat}}` frequencies: the vertex on the
  bosonic frequency nodes and then, once transformed, on the :math:`\tau`
  nodes, and the Green functions or the pair bubble on the fermionic frequency
  nodes. The numbers of nodes differ, and for a compact archive the preflight
  also counts the buffers on the :math:`\tau` nodes and the instantaneous
  vertex, so do not put a single node count into the formula above. If
  the memory does not suffice, CuPy aborts with an explicit out-of-memory error.
- Reference point: :math:`N_{\mathrm{orb}}=2`, a :math:`64\times 64` k-mesh,
  and :math:`N_{\mathrm{mat}}=2048` give roughly a 16x per-matvec speedup over
  the CPU path (NVIDIA RTX 6000 Ada, about 5 GB of GPU memory).

.. _sc_supported_inter:

Supported interactions
----------------------------

The Eliashberg solver supports all interaction types available in H-wave:

- ``CoulombIntra`` (:math:`U`): Intra-orbital Coulomb repulsion
- ``CoulombInter`` (:math:`V`): Inter-orbital Coulomb repulsion
- ``Hund`` (:math:`J`): Hund's coupling
- ``Exchange`` (:math:`J'`): Pair-hopping (exchange)
- ``Ising`` (:math:`I`): Ising-type spin interaction
- ``PairHop`` (:math:`P`): Pair hopping

For systems with ``Hund``, ``Exchange``, ``Ising``, or ``PairHop``
interactions, the solver automatically uses the generalized
:math:`S`/:math:`C` matrix formulation (Kuroki et al., PRB 79, 224511)
with four-index vertex structure.

.. note::

   **Caveat for** ``chi0q_mode = "flex"`` **with a reduced-scheme FLEX run.**
   A reduced (``calc_scheme = "reduced"``) FLEX run stores
   only the density-density components :math:`\chi_{(a,a),(b,b)}`. For
   ``CoulombIntra`` alone the :math:`S`/:math:`C` matrices live entirely on
   that density-pair block, so the reduced route is exact.
   ``CoulombInter``, ``Hund`` and ``Ising`` also put weight on the
   off-density blocks :math:`S/C[(a,b),(a,b)]` with :math:`a \neq b`,
   where the reduced run computed no susceptibility at all: those channels
   then enter the pairing vertex **undressed** (the bare
   :math:`\tfrac{1}{2}(S+C)` term only), so :math:`\lambda` is an
   approximation, and the solver emits a warning naming the offending
   terms. ``Exchange`` and ``PairHop`` have **no** density-diagonal vertex
   content at all -- nothing of them would be dressed -- and are
   **rejected** with a reduced susceptibility (consistently with the
   FLEX/RPA scheme policy, which refuses to produce such runs).

   This is a limitation of the stored data, not of the loader, and cannot be
   repaired on the Eliashberg side. Re-run FLEX with
   ``calc_scheme = "general"`` (which stores the full orbital-pair
   susceptibility) for the complete vertex. Note that ``chi0q_mode =
   "load"`` is **not** an escape unless the chi0q it reads is itself a
   general (four-index) one: a reduced two-index chi0q is missing exactly
   the same off-density components.
   Single-orbital models are unaffected -- there is no off-density pair index.

.. note::

   **The Eliashberg step assumes a paramagnetic background.** The Kuroki
   :math:`S`/:math:`C` matrices carry no spin index, so a reduced FLEX
   susceptibility is consumed by keeping only its spin-up block. That is
   exact for a paramagnetic run, where the discarded blocks are redundant
   (the down block equals the up block and the cross-spin blocks vanish).
   A spin-polarized run -- ``spin_mode`` is auto-detected, so an ``Extern``
   field with ``coeff_extern`` is enough -- generally does not satisfy it.
   The solver inspects the STORED DATA rather than classifying the run
   (the file records no ``spin_mode``). Any non-redundancy is reported; if it
   exceeds a few hundred ulp of double precision relative to the kept block,
   the run is **refused** rather than returning an eigenvalue that would not
   approximate the spin-resolved problem. A file whose
   down-spin and cross-spin blocks are identically zero is ambiguous -- it may be
   a legacy layout in which only the consumed block was ever populated, or a
   fully polarized sector -- so it is refused unless it is
   declared to be the former -- either by the file itself
   (``chi_spin_blocks = "up_only"``) or, for files written before this check
   existed and which therefore cannot carry a tag, by setting
   ``[eliashberg] accept_up_block_only = true``.

   The same setting also authorizes the **dressed Green's function** loader:
   a ``green.npz`` whose spin blocks genuinely differ is otherwise refused
   (the pair bubble is built from the up block only, so the discarded block
   is real physics), and with ``accept_up_block_only = true`` it proceeds
   with a warning. Unlike the legacy-layout case above, this is an
   **uncontrolled approximation** -- the option authorizes discarding real
   spin-resolved content, and the responsibility is the user's.


.. _sc_bond_channels_static:

Bond-resolved static pairing (``bond_channels``)
--------------------------------------------------

The pairing vertex of the default path depends on the momentum transfer
:math:`\mathbf{q}` only. The exchange (Fock) crossing of an off-site
interaction pairs a particle-hole pair on the bond :math:`(i, i+R)`, which
has no exact place in such a vertex. ``[eliashberg] bond_channels = true``
(with the default ``frequency = "static"``) gives every off-site bond its own
channel instead: the pairing vertex is built on the enlarged
(orbital-pair) :math:`\times` (bond) basis, and the exchange crossing of
each off-site row acts on the bond it was declared on.

- **Which interactions are bond-resolved.** Every off-site ``CoulombInter``,
  ``Hund``, ``Ising``, ``Exchange`` and ``PairHop`` row: its exchange
  crossing (for ``PairHop``, its pair-hopping entry) sits on its bond
  channel, while the Hartree part of the density types ``CoulombInter``,
  ``Hund`` and ``Ising`` stays in the momentum-dependent on-site block. An
  off-site ``PairLift`` carries no spin/charge content and is not part of
  the bond channels. A nonzero ``R = 0`` ``CoulombInter`` row of an orbital
  with itself is refused: declare an on-site same-orbital interaction as
  ``CoulombIntra``. The topology, the bond-resolved spin/charge vertices
  and the pairing kernel are the ones of the FLEX bond gate
  (``longitudinal_bond_channels``) and of the dynamic bond pairing, so the
  static path is their zero-bosonic-frequency member.
- **The bubble.** ``hwave_sc`` builds the bond-resolved bubble itself from a
  Green function: the bare one built from the transfer integrals, or the
  file named by ``bond_green`` (for example a FLEX ``green.npz``; in
  spin-orbital mode the ``green.npz`` of a spin-orbital FLEX run with bond
  channels, see :ref:`sc_so_bond_green`).
  ``chi0q_mode`` and ``chi0q_tensor`` are not used, and
  ``chi0q_mode = "flex"`` is refused. ``bond_coeff_tail`` (default ``1.0``)
  controls the bubble tail for the bare Green function and for a validated
  spin-orbital bond FLEX file. In non-spin-orbital mode the tail remains
  off for external files.
  In this mode the file sets the frequency count, even when it differs
  from ``Nmat``. A stored ``beta`` must agree with ``1/T``. Files without
  ``beta`` are accepted with a warning, so check the temperature yourself.
  If present, ``freq_index`` must enumerate the full centered grid in order
  and ``momentum_convention`` must be ``e_plus_ikR``.
  When the interactions have an off-site part that is not symmetric under
  :math:`R \to -R` on the lattice of the run (displacements are compared
  modulo ``CellShape``), the file must also carry ``sc_vertex_version``
  of 3 or later, which a FLEX ``green.npz`` has: an older
  FLEX run put such a row on the opposite bond. Run FLEX again for an old
  file. Add this member to a file of another program only if its Green
  function belongs to the interactions of the run, with each off-site row
  on the bond of the Transfer row with the same ``(R, a, b)``.
- **Keys.** ``bond_max_shells`` keeps that many off-site shells (ordered by
  bond length; shell 0 is the on-site point) and refuses a cutoff that would
  drop a declared nonzero coefficient (declared-zero shells may be cut).
  ``bond_memory_cap_gb`` (default 8 GB on this path) caps the estimated
  peak memory.
  ``bond_diagnostics = true`` adds the character analysis of the leading
  state to ``eigenvalue.dat``; its degeneracy
  (``bond_diagnostics_leading_cluster``) is read off the spectrum of the
  channel's parity-sector solve when the leader came from it
  (``bond_diagnostics_leading_cluster_source``), and is ``n/a`` when no
  leader was obtained. ``bond_precondition_atol`` /
  ``bond_precondition_rtol`` / ``bond_precondition_dense_limit`` tune the
  Hermiticity check of the kernel.
- **Outputs.** ``eigenvalue.dat`` carries the bond provenance (number of
  channels, displacements, the Green function used) and the split
  :math:`\lambda = \lambda^{pp} + \lambda^{fl}` of the leading eigenvalue
  into its bare and its fluctuation part.
- **The static RPA pole.** The run logs the indicator
  :math:`\max_{\mathbf{q}}\mathrm{eig}[-s\,\bar\chi W]` of the spin and
  charge denominators at INFO level. Past the pole (indicator
  :math:`\ge 1`), which the conditioning guard does not refuse, it logs one
  WARNING and ``eigenvalue.dat`` gains ``# rpa_past_pole = true``,
  ``# rpa_pole_indicator_<channel> = ...`` and ``# rpa_pole_q_<channel> =
  (...)``; :math:`\lambda` and ``eigen_converged`` are unchanged. See
  :ref:`bond_rpa_pole`.
- **Scope.** The static and the dynamic bond pairing (``frequency =
  "dynamic"``, and the in-process ``longitudinal_bond_pairing`` of FLEX) no
  longer restrict ``norb`` (earlier versions refused ``norb > 1`` on the
  static path and warned on the dynamic one). Two-orbital results are
  validated by supercell equivalence -- a single-band model written on a
  two-site cell reproduces the single-band static and dynamic kernels to
  machine precision for every bond-resolved type and both channels
  (``tests/test_bond_supercell.py``, issue #239) -- and by the first-order and
  exact-diagonalization oracles of genuinely inequivalent two-orbital chains.
  Every model remains subject to the documented topology, memory, parity and
  Hermiticity checks.

.. note::

   **Limitations of the bond pairing kernel** (static and dynamic alike).
   Its bare (first-order) pairing vertex is exact for every bond-resolved
   off-site type (``CoulombInter``, ``Hund``, ``Ising``, ``Exchange``,
   ``PairHop``; an off-site ``PairLift`` is not part of the bond channels):
   the density content of the off-site rows (``CoulombInter``, ``Hund``,
   ``Ising``), plus, in the singlet channel, the pairing of an off-site
   ``Exchange`` (spin flip, on the bond of the row) and ``PairHop``
   (transfer of an on-site pair along the bond), which have no density
   content (included since issue #239; earlier versions left it out). Its
   triplet channel is the equal-spin component, where ``Exchange`` and
   ``PairHop`` have no first-order pairing. The spin and charge fluctuations are combined with the coefficients
   of a spin-rotation-invariant interaction, so for a coupling that breaks
   that symmetry on its own (an off-site ``Hund`` or ``Ising`` without the
   matching ``Exchange``) the fluctuation part is an approximation. The
   static bond path, the dynamic bond path and the in-process
   ``longitudinal_bond_pairing`` of FLEX log a WARNING reporting the bonds
   (the first four by name) where ``J_Exchange != J_Hund - 2 J_Ising`` (each row taken with its
   partner); the run is not refused and no number changes. The
   spin-orbital route (:ref:`sc_spin_orbital`) treats such couplings
   exactly, for on-site interactions and, with ``bond_channels = true``,
   for off-site rows as well (:ref:`sc_so_bond_static`,
   :ref:`sc_so_bond_dynamic`). These
   statements are pinned against an independent spin-orbital construction
   in ``tests/test_sc_bond_pairing_oracle.py``.

.. note::

   **Migration.** Before this version the static bond path resolved only
   off-site ``CoulombInter``; the other off-site types entered the on-site
   block in the momentum-only form, which for a single-orbital model left
   them out entirely. Results for input with off-site ``Hund``, ``Ising``,
   ``Exchange`` or ``PairHop`` therefore change; results for
   ``CoulombInter``-only input are unchanged (they agree to round-off). A
   ``bond_max_shells`` cutoff that drops a declared nonzero shell, which was
   silently applied before, is now refused, and so is a nonzero ``R = 0``
   ``CoulombInter`` row of an orbital with itself.


.. _sc_bond_site_example:

Comparing the two treatments on the same lattice
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Which pairing channel leads can depend on how exchange is treated.
Use copies of the two tutorial inputs (``input.toml`` and
``input_triplet.toml``) with the supplied hopping and interaction files.
Set ``T = 0.12`` in ``[mode.param]`` and ``solver_mode = "eigenvalue"``
in ``[eliashberg]``. Keep the :math:`32 \times 32 \times 1` grid,
``Nmat = 512`` and the default ``g2_tail = true``.

* For the momentum-only vertex, set ``chi0q_mode = "calc"`` in
  ``[eliashberg]`` and ``coeff_tail = 1.0`` in ``[mode.param]``.
* For the bond vertex, replace the ``chi0q_mode`` line in the sample with
  ``bond_channels = true`` and set ``bond_coeff_tail = 1.0`` in
  ``[eliashberg]``.

Run ``hwave_sc input.toml`` and ``hwave_sc input_triplet.toml`` for each
row. Both paths compute their own static bubble. Read the real part of
``leading_eigenvalue`` in each eigenvalue file.

.. list-table::
   :header-rows: 1

   * - Vertex
     - ``orbital_site``
     - :math:`\lambda_S`
     - :math:`\lambda_T`
   * - Momentum only
     - ``[0, 1]``
     - 0.569726
     - 0.575253
   * - Momentum only
     - omitted
     - 0.616619
     - 0.606384
   * - Bond-resolved
     - ``[0, 1]``
     - 0.725880
     - 0.714125

The first row treats the two molecules as distinct sites. Omitting the
site labels in the second row makes the momentum-only vertex include the
exchange of the inter-orbital :math:`R=0` interaction. This change alone
reverses the order of the channels. The bond vertex includes exchange
both within and between cells, independently of the site labels.
Both channels stay below the instability threshold at this temperature.

As a check, moving the second molecule's representative by two cells
along :math:`x` and updating the hopping and interaction displacements
leaves the first and third rows unchanged. The second row depends on
which interactions fall inside the chosen cell. A smaller version of
this check runs in ``tests/test_tutorial_inputs.py``.


What each mode accepts
----------------------------

Consolidated from the constraints the solvers actually enforce. Every cell below
was checked by running the combination.

``calc_scheme`` (FLEX)

.. list-table::
   :header-rows: 1
   :widths: 26 24 24 26

   * -
     - ``reduced``
     - ``general``
     - note
   * - two-body range
     - on-site and **off-site**
     - on-site; off-site ``CoulombInter``, ``Hund``, ``Ising``
       (Hartree vertex only, with or without sublattice folding)
     - off-site ``Exchange`` / ``PairHop`` raise ``ValueError`` on the
       general path; the exchange crossing of an off-site term is
       omitted there (a warning says so)
   * - spin structure
     - spin-free, spin-diag, spinful
     - **spin-free only**
     - general raises for a polarized one-body Hamiltonian
   * - ``enable_spin_orbital``
     - rejected
     - accepted with ``flex_hartree_fock = true`` (on-site and in-cell
       interactions; off-site rows with ``longitudinal_bond_channels = true``)
     - the static and the on-site dynamic ``hwave_sc`` read the output of
       a run without ``longitudinal_bond_channels`` with ``chi0q_mode =
       "flex"`` (see :ref:`sc_spin_orbital` and
       :ref:`sc_spin_orbital_dynamic`); the outputs of a run with bond
       channels are refused (see :ref:`flex_so_bond_archive`)
   * - susceptibility stored
     - density-density only, ``chi_{(a,a),(b,b)}``
     - full orbital-pair
     - --

``calc_type``

.. list-table::
   :header-rows: 1
   :widths: 26 24 50

   * -
     - ``ring`` (default)
     - ``ring+ladder``
   * - RPA
     - every ``calc_scheme``
     - ``calc_scheme = "general"`` only; adds ``chiq_pm``, leaves ``chiq`` untouched
   * - FLEX
     - every ``calc_scheme``
     - **not supported on any scheme**

For a paramagnetic system no susceptibility content is lost by omitting the
separate transverse channel: SU(2) symmetry makes the transverse and
longitudinal spin susceptibilities equal, and the ``3/2 * chi_s`` factor in the
FLEX effective interaction is exactly the count of one longitudinal and two
transverse components. (Running ``ring+ladder`` in RPA is not free -- it solves
and stores an additional ``chiq_pm`` -- but it adds no information in the
paramagnetic case.) The ladder channel becomes distinct only once the spins are
split.

Interactions reaching the Eliashberg vertex

.. list-table::
   :header-rows: 1
   :widths: 30 34 36

   * - susceptibility supplied
     - ``CoulombIntra`` only
     - with ``CoulombInter`` / ``Hund`` / ``Ising``
   * - reduced
     - exact
     - approximate, and warned about: the off-density S/C blocks have no
       susceptibility to dress them. ``Exchange``/``PairHop`` are
       **rejected** instead (no density-diagonal vertex content at all)
   * - general (four-index)
     - exact
     - exact

``PairLift`` contributes ``S = C = 0`` to the particle-hole vertex and is inert
on every route (ignored with a warning).

Interaction rows in spin-orbital mode (``enable_spin_orbital = true``)

.. list-table::
   :header-rows: 1
   :widths: 28 24 24 24

   * - interaction rows
     - RPA
     - FLEX (``general``, ``flex_hartree_fock = true``)
     - ``hwave_sc`` (static and dynamic)
   * - on-site rows, and in-cell (:math:`\mathbf{R} = 0`) rows between
       different orbitals, whatever ``orbital_site`` says
     - accepted; direct part and exchange crossing, exactly
     - accepted; direct part and exchange crossing, exactly
     - accepted; direct part and exchange crossing, exactly
   * - ``[mode.param] orbital_site``
     - ignored; one WARNING per run
     - ignored; one WARNING per run
     - ignored; one WARNING per run
   * - off-site rows (:math:`\mathbf{R} \neq 0`)
     - accepted through their direct (Hartree-like) part only; an INFO line
       names the types (see :ref:`off-site rows in spin-orbital RPA <rpa_so_offsite>`)
     - refused
     - with ``bond_channels = true``: accepted, static and dynamic; direct
       part and exchange crossing, exactly, each on its bond
       (:ref:`sc_so_bond_static`, :ref:`sc_so_bond_dynamic`). Without bond
       channels: refused; the message names ``bond_channels = true``
   * - imaginary part on ``CoulombInter``, ``Hund``, ``Ising``, ``Exchange``
       or ``PairLift``
     - refused
     - refused
     - refused
   * - imaginary part on ``PairHop``
     - not refused by this check
     - as for RPA
     - as for RPA

Spin-orbital FLEX accepts the bond-resolved channels
(``longitudinal_bond_channels = true``, :ref:`flex_so_bond_tutorial`);
the dynamic bond path of ``hwave_sc`` reads its bond archive
(``longitudinal_bond.npz``) with ``chi0q_mode = "flex"``
(:ref:`sc_so_bond_dynamic`), and both bond paths read its ``green.npz``
through ``[eliashberg] bond_green`` (:ref:`sc_so_bond_green`). Spin-orbital
``hwave_sc`` accepts ``bond_channels = true`` with ``frequency = "static"``
(:ref:`sc_so_bond_static`) and ``"dynamic"`` (:ref:`sc_so_bond_dynamic`).


Spin structure
----------------------------

The Eliashberg pairing vertex is **paramagnetic**: the Kuroki :math:`S`/:math:`C`
matrices are :math:`n_\text{orb}^2`-sized and carry no spin index, and the
singlet/triplet decomposition assumes spin-rotational symmetry. What happens for
a spin-polarized or spin-mixing model is therefore not a matter of
configuration.

``spin_mode`` below is **not an input parameter** -- there is no such key in the
TOML file. It is determined internally from the Hamiltonian: from whether the
transfer term has spin-off-diagonal blocks (in ``enable_spin_orbital`` mode) and
from whether an external field is present. It is also **independent of**
``calc_scheme``, which selects the orbital tensor rank rather than the spin
structure; the one link between them is that ``calc_scheme = "general"`` FLEX
accepts ``spin-free`` only without ``enable_spin_orbital`` (with it, the
spin-orbital FLEX of ``flex_hartree_fock = true`` keeps every model in the
full ``spinful`` form; see :ref:`flex_spin_orbital`).


- **Paramagnetic** (``spin_mode = "spin-free"``) -- fully supported. A reduced
  FLEX susceptibility stores its two spin blocks bit-identically with zero
  cross-spin blocks, so keeping only the spin-up block is exact.

- **Spin-polarized without spin mixing** (``spin_mode = "spin-diag"``; e.g. an
  ``Extern`` field with ``coeff_extern``) -- **refused.** Only the spin-up block
  would survive the embedding, so the eigenvalue would not approximate the
  spin-resolved problem at all; the loader raises rather than returning a
  number. (Content at the floating-point round-off scale -- at or below
  ``256 * eps`` relative to the kept block, about ``6e-14`` -- is reported as
  round-off and
  allowed through, so a backend rounding asymmetry cannot abort a genuinely
  paramagnetic run.)

- **Spin-orbital representation** (``mode.enable_spin_orbital = true``,
  whatever spin mode the Hamiltonian then classifies as -- a spin-diagonal
  or even spin-free model can be written in this representation) --
  **supported by the static solver and by the on-site dynamic solver**
  (``frequency = "dynamic"``), with a full spin-matrix gap function and the
  spinful (charge, longitudinal and transverse spin) susceptibility; see
  :ref:`sc_spin_orbital` and :ref:`sc_spin_orbital_dynamic` for the scope.
  The bond paths (``bond_channels = true``) support it as well
  (:ref:`sc_so_bond_static`, :ref:`sc_so_bond_dynamic`). ``hwave_tsweep`` runs the static and the on-site
  dynamic solver with ``warm_start = false`` (see :ref:`sc_tsweep`).

Supporting a spin-polarized model in the singlet/triplet channels would
require an :math:`S_z`-resolved pairing vertex together with the transverse
susceptibility :math:`\chi^{+-}`, which the reduced scheme does not store.
That is a feature addition rather than a configuration change; the
spin-orbital representation above is the route for spin-mixing models and
for spin-polarized (Zeeman-field) models (see :ref:`sc_spin_polarized`).


.. _sc_spin_orbital:

Spin-orbital models (``enable_spin_orbital``)
--------------------------------------------------

With ``[mode] enable_spin_orbital = true`` the solver treats the gap
as one general matrix :math:`\Delta_{AB}(\mathbf{k})` over the :math:`2N`
spin-orbitals (:math:`N` physical orbitals) instead of separate singlet and
triplet channels. Spin-orbit coupling and other spin-mixing one-body terms in
the Transfer file are then included exactly, and the singlet and triplet
components of the gap mix as the model dictates.

.. important::

   **Release and migration note: spin-orbital mode.** In spin-orbital mode:

   (1) ``[mode.param] orbital_site`` is ignored. The exchange of every
       R = 0 row, including rows between orbitals labelled as different
       sites, is included exactly. SO RPA, SO FLEX and SO hwave_sc results
       change for inputs that combine ``orbital_site`` with such rows;
       inputs without such rows give the same numbers as before. Removing
       ``orbital_site`` from the input silences the WARNING below.
   (2) An imaginary part on any coefficient other than PairHop is refused
       (it was silently folded before; see issue #302 for complex
       Exchange).
   (3) Spin-orbital archives written before this version (fingerprint
       version 1 or none) must be regenerated (which command writes which
       file: see :ref:`sc_so_archive_checks`).
   (4) Off-site rows (:math:`\mathbf{R} \neq 0`) are accepted by
       ``hwave_sc`` with ``[eliashberg] bond_channels = true``, static
       (:ref:`sc_so_bond_static`) and dynamic
       (:ref:`sc_so_bond_dynamic`); earlier versions refused ``bond_channels
       = true`` and every off-site row in spin-orbital mode. Without bond
       channels an off-site row is still refused, and the message now
       names ``bond_channels = true``.

   To reproduce an earlier result, remove the affected rows or imaginary
   parts, or run the non-spin-orbital solver.

   In spin-orbital mode the value of ``orbital_site`` is not read; an
   invalid value is ignored too. One WARNING is logged per run when the key
   is present: ``orbital_site is ignored in spin-orbital mode; all R=0 rows
   are treated exactly (see migration note)``.

Scope
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``frequency = "static"`` (the default; this section) or ``"dynamic"``
  (the frequency-resolved gap of :ref:`sc_spin_orbital_dynamic`);
- on-site and in-cell (:math:`\mathbf{R} = 0`) two-body interactions: a
  row between two different orbitals of the cell is treated exactly,
  exchange crossing included, whatever ``orbital_site`` says. Off-site rows
  (:math:`\mathbf{R} \neq 0`) need the bond-resolved channels below and are
  refused otherwise (see *Refused combinations*);
- ``bond_channels = false`` (the default) for the on-site path described in
  this section, or ``bond_channels = true`` for the bond-resolved paths of
  :ref:`sc_so_bond_static` and :ref:`sc_so_bond_dynamic`, which also take
  the off-site rows;
- ``chi0q_mode = "calc"`` (the spinful :math:`\chi_0` is computed
  internally), ``"load"`` (the general four-index chi0q written by a
  spin-orbital RPA run; **static only**) or ``"flex"`` (the outputs of a
  spin-orbital FLEX run, which must be a ``calc_scheme = "general"`` run with
  ``[mode.param] flex_hartree_fock = true`` and without
  ``longitudinal_bond_channels``; see :ref:`flex_spin_orbital`). The dynamic solver needs ``chi0q_mode`` set
  explicitly to ``"flex"`` or ``"calc"``: ``"load"`` and an unset key (whose
  default is ``"load"``) are refused;
- ``solver_mode = "iteration"``, ``"eigenvalue"`` or ``"both"`` with
  ``eigenvalue_method = "arnoldi"``.

The input files follow the spin-orbital conventions of RPA and FLEX: the
Geometry ``norb`` is the spin-orbital count :math:`2N`, the Transfer file
uses the interleaved index :math:`2\alpha + s`, and the interaction files use
the **physical** orbital indices :math:`1 \ldots N`. ``pairing_type`` is not
set: there is only one gap.

Pairing vertex
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The pairing vertex is built from the antisymmetrized spinful vertex
:math:`\Gamma` (the direct term plus its on-site exchange crossing) -- the
same :math:`\Gamma` that spin-orbital RPA and FLEX use, which is why
``[mode.param] spinful_vertex_exchange`` must stay ``true`` -- and the
spinful susceptibility :math:`\chi`:

.. math::

   V = \tfrac{1}{2}\,\Gamma \;-\; \Gamma\,\chi(\mathbf{q})\,\Gamma ,
   \qquad
   \chi = \left[1 + \chi_0 \Gamma\right]^{-1} \chi_0 ,

at zero bosonic frequency. For ``"calc"`` and ``"load"`` :math:`\chi` is the
RPA expression on the right; for ``"flex"`` it is the susceptibility stored
by the FLEX run. :math:`\chi` carries the charge, longitudinal and
transverse spin channels and their mixing in one object.

Pauli projection
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A gap must be fermion-antisymmetric,
:math:`\Delta_{AB}(\mathbf{k}) = -\Delta_{BA}(-\mathbf{k})`. The solver
works in an orthonormal basis of this subspace: one coordinate per pair
:math:`\{(A, B, \mathbf{k}), (B, A, -\mathbf{k})\}` (the elements with
:math:`A = B` and :math:`\mathbf{k} = -\mathbf{k}` are forced to zero),
and both the power iteration and the Arnoldi solver, with or without
``spectral_shift``, act on the kernel restricted to it (the initial gap is
projected as well). The Pauli-forbidden modes of the symmetric sector,
which would otherwise appear in the spectrum and could be selected, are
therefore not part of the problem; the eigenvalues of the antisymmetric
sector are not changed. Every reported eigenvector is checked to be
antisymmetric to round-off.

Gap convention and spin decomposition
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The spin-orbital index of the gap is in **spin-block** order,
:math:`A = s N + \alpha` (spin :math:`s = 0` is up, :math:`s = 1` down;
``index_convention = spin_block``), not the interleaved order of the
Transfer file. For each orbital pair :math:`(a, b)` the :math:`2\times 2`
spin block :math:`[\Delta_{ab}]_{st} = \Delta_{(s,a),(t,b)}` is decomposed as

.. math::

   \Delta_{ab}(\mathbf{k}) =
   \left[\psi_{ab}(\mathbf{k}) + \mathbf{d}_{ab}(\mathbf{k})\cdot
   \boldsymbol{\sigma}\right] i\sigma_y ,

that is
:math:`\psi = (\Delta_{\uparrow\downarrow} - \Delta_{\downarrow\uparrow})/2`,
:math:`d_x = (\Delta_{\downarrow\downarrow} - \Delta_{\uparrow\uparrow})/2`,
:math:`d_y = (\Delta_{\uparrow\uparrow} + \Delta_{\downarrow\downarrow})/(2i)`,
:math:`d_z = (\Delta_{\uparrow\downarrow} + \Delta_{\downarrow\uparrow})/2`.
:math:`\psi` is the spin-singlet and :math:`\mathbf{d}` the spin-triplet
component. The four spin weights are

.. math::

   w_\psi = \frac{1}{W}\sum_{\mathbf{k},a,b} |\psi_{ab}(\mathbf{k})|^2 ,
   \qquad
   w_{d_j} = \frac{1}{W}\sum_{\mathbf{k},a,b} |d_{ab,j}(\mathbf{k})|^2 ,
   \qquad
   W = \sum_{\mathbf{k},a,b}
   \left(|\psi_{ab}(\mathbf{k})|^2 + |\mathbf{d}_{ab}(\mathbf{k})|^2\right),

so that :math:`w_\psi + w_{d_x} + w_{d_y} + w_{d_z} = 1`. Without spin-orbit
coupling a pure singlet gives :math:`w_\psi = 1` and a pure triplet
:math:`w_{d_x} + w_{d_y} + w_{d_z} = 1`; spin-orbit coupling mixes them. The
weights do not depend on the phase or the normalization of the gap.

Outputs
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``gap.dat`` has the usual layout over the :math:`2N` spin-orbital indices
  (``sigma_ij`` is :math:`\Delta_{ij}` in spin-block order), preceded by the
  comment lines ``# spin_orbital = true``, ``# index_convention =
  spin_block`` and ``# gap_layout = ...``.

- ``eigenvalue.dat`` starts with ``# key = value`` comment lines, among them
  ``# spin_orbital = true``, ``# index_convention = spin_block``, the gap
  layout, the decomposition formula and ``gap_spin_weights`` (the weights of
  the gap written to ``gap.dat``). Each eigenpair row carries the four
  weights after the ``match`` column, which is ``1`` for a
  fermion-antisymmetric eigenvector:

  .. code-block:: text

     # index  Re(eigenvalue)  Im(eigenvalue)  |eigenvalue|  match(1=fermion-antisymmetric)  w_psi  w_dx  w_dy  w_dz
        0  3.15509804e-01  7.35115141e-15  3.15509804e-01 1  1.00000000e+00  1.58260973e-33  2.03409188e-33  2.94567224e-32
        ...
        4 -1.06188646e-01 -3.28383154e-15  1.06188646e-01 1  7.10085111e-31  5.45001702e-01  2.16795802e-01  2.38202496e-01

  (In the spin-rotation invariant limit a triplet eigenvalue is threefold
  degenerate, so how its weight splits among :math:`d_x, d_y, d_z` depends
  on the eigenvector the solver returns; only the sum is meaningful.)

- ``gap.npz`` (the gap file name with its extension replaced by ``.npz``)
  holds the gap at full precision:

  .. list-table::
     :header-rows: 1
     :widths: 30 70

     * - key
       - content
     * - ``gap``
       - :math:`\Delta_{AB}(\mathbf{k})`, shape ``(2N, 2N, Nx, Ny, Nz)``,
         spin-block order (the gap of ``gap.dat``)
     * - ``index_convention``
       - ``"spin_block"``
     * - ``spin_orbital``, ``norb_phys``
       - ``True``; the number :math:`N` of physical orbitals
     * - ``kx``, ``ky``, ``kz``
       - the k grid
     * - ``spin_components``, ``gap_spin_weights``
       - ``["psi", "dx", "dy", "dz"]`` and the four weights of ``gap``
     * - ``eigenvalues``, ``eigenvectors``, ``eigenvector_spin_weights``,
         ``eigenvalue_match``
       - with an eigenvalue analysis only: the eigenvalues, the eigenvectors
         (shape ``(n, 2N, 2N, Nx, Ny, Nz)``), their weights ``(n, 4)`` and
         the ``match`` flags

Reading the outputs of a spin-orbital FLEX run
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

With ``chi0q_mode = "flex"`` the solver reads four archives of a FLEX run
with ``enable_spin_orbital = true``, ``calc_scheme = "general"`` and
``[mode.param] flex_hartree_fock = true`` (a run with
``longitudinal_bond_channels = true`` is refused: its archives carry
``producer_stage = "flex_so_bond"`` and describe the bond-resolved run; the
message names the file, see the troubleshooting table of
:ref:`sc_so_archive_checks` and :ref:`flex_so_bond_archive`), from ``[file.input]
path_to_flex_output`` (falling back to ``[file.output] path_to_output``):

- ``[eliashberg] flex_chiq`` (default ``"chiq.npz"``): the spinful
  susceptibility :math:`\chi`; the FLEX run writes it when ``[file.output]
  chiq`` is set;
- ``[eliashberg] flex_chi0q`` (default ``"chi0q.npz"``): the FLEX
  :math:`\chi_0`; **required** -- write it with ``[file.output] chi0q`` in
  the FLEX run. It is used to check that the vertex of this input reproduces
  the stored :math:`\chi`, :math:`(1 + \chi_0\Gamma)\chi = \chi_0`; a
  mismatch is refused (a changed interaction file is already caught by the
  interaction check of :ref:`sc_so_archive_checks`);
- ``[eliashberg] flex_green`` (default ``"green.npz"``): the dressed Green
  function, also required; the FLEX run writes it only when ``[file.output]
  green`` is set. A spin-orbital FLEX run records ``green_layout =
  "b_f_k_o_o_v1"`` and ``spin_orbital = True`` in it;
- ``[eliashberg] flex_sigma`` (default ``"sigma.npz"``): the self-energy of
  the same FLEX run, also required (write it with ``[file.output] sigma``;
  it carries ``spin_orbital = True``). Its static part gives the closure density of the borrowed Green function,
  which the gap archive records (see :ref:`sc_so_archive_checks`).

All four archives must be written by a run of this version (fingerprint
version 2); older ones are refused with a message that asks to regenerate
them (see :ref:`sc_so_archive_checks`).

``flex_chiq``, ``flex_chi0q`` and ``flex_sigma`` are used only in
spin-orbital mode; the keys are case-insensitive. ``flex_chi_s`` and ``flex_chi_c`` are refused,
because a spin-orbital FLEX run stores one spinful channel rather than
separate spin and charge channels. If the FLEX archive records
``scf_converged = false``, a WARNING is logged: the stored :math:`\chi` and
Green function agree only at convergence.

.. _sc_spin_polarized:

Spin-polarized states (Zeeman field)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A spin-orbital ``hwave_sc`` run (static or dynamic) can be put in a Zeeman
field :math:`h`. One sign convention holds throughout: the field shifts the
up-spin level by :math:`+h` and the down-spin level by :math:`-h` (the
:math:`\sigma^z` sign of the Extern term). Both routes below need
``[mode] enable_spin_orbital = true``, the Geometry ``norb`` equal to
:math:`2N`, and the Transfer file in the interleaved spin-orbital indices
(1-based file index :math:`2a + s + 1`, :math:`s = 0` for up and
:math:`s = 1` for down).

- **Route 1: Zeeman in Transfer.** Add on-site entries for each orbital
  :math:`a` (1-based file indices)::

     0 0 0  2a+1 2a+1  +h 0.0     # up:   +h
     0 0 0  2a+2 2a+2  -h 0.0     # down: -h

- **Route 2: Extern + coeff_extern.** The Extern file uses the
  **physical** orbital indices: an :math:`N \times N` matrix per
  :math:`R`, indices :math:`1, \ldots, N`, in the same Wannier90 format as
  without ``enable_spin_orbital``. It does not use the
  :math:`1, \ldots, 2N` spin-orbital indices of the Transfer file; an index
  outside the physical range, a header (line 2) that declares another
  orbital count, a malformed header, or a non-Hermitian table is rejected
  before any calculation,
  in every ``chi0q_mode``. The operator is
  :math:`\sum H_{ab}(R)\,\sigma^z_{ss'}\,c^\dagger_{as} c_{bs'}`, scaled by
  ``[mode.param] coeff_extern`` (default 0.0, so the Extern file has no
  effect until ``coeff_extern`` is set, e.g. to 1.0); :math:`H_{aa}(0) = h`
  with ``coeff_extern = 1.0`` equals Route 1. The band of ``hwave_sc`` then
  equals the band of the spin-orbital RPA and FLEX runs with the same
  input.

Side by side, for two orbitals and :math:`h = 0.1`::

   # Route 1 -- Transfer, spin-orbital indices 1..4       # Route 2 -- Extern, physical indices 1..2; coeff_extern = 1.0
   0 0 0  1 1   0.1 0.0     # orbital 1 up   +h           0 0 0  1 1   0.1 0.0
   0 0 0  2 2  -0.1 0.0     # orbital 1 down -h           0 0 0  2 2   0.1 0.0
   0 0 0  3 3   0.1 0.0     # orbital 2 up   +h           # down gets -h from sigma^z
   0 0 0  4 4  -0.1 0.0     # orbital 2 down -h

Use one route, not both: the two fields add (a WARNING is logged when an
active Extern field meets spin-dependent on-site Transfer entries). For
:math:`h > 0` the down spin is favoured, so at fixed filling the field
polarizes the electrons toward spin down; the log states the convention
(``Zeeman sign: +h raises spin-up (favours spin-down occupation)``).

The field enters every input the solver uses:

- ``chi0q_mode = "calc"``: the band, the chemical potential, the Green
  function and the internally computed spinful :math:`\chi_0` all include
  it;
- ``chi0q_mode = "flex"``: run the spin-orbital FLEX with the same field
  (see :ref:`flex_spin_orbital`); its :math:`\chi` and Green function
  already include it;
- ``chi0q_mode = "load"`` needs spin-mixing hopping: without it the
  spin-orbital RPA reduces the model to the spin-diagonal form and writes a
  physical-orbital chi0q, which this mode refuses. For Zeeman-only models
  use ``"calc"`` or ``"flex"``. With spin-mixing hopping, give the same
  field as the RPA run that wrote the chi0q file.

A producer (RPA or FLEX) and the ``hwave_sc`` run that reuses its archives
must use the same route: both Transfer, or both Extern with the same file
and ``coeff_extern``. The archive check compares the Transfer and Extern
tables and ``coeff_extern``, not the resulting band, so the same field
written along the other route is refused as a band difference.

Each field value is its own state point. An RPA or FLEX archive written at
another field value (another ``coeff_extern`` or Extern table) describes
another state and is refused (see :ref:`sc_so_archive_checks`): for a field
sweep, rerun the RPA or FLEX producer at every value. Spontaneous magnetic order (a ferro- or antiferromagnetic mean
field) is not covered: ``trans_mod`` and ``green_init`` are refused in
spin-orbital mode (issue #273).

**S_z-resolved weights.** Every spin-orbital run (static and dynamic) also
reports the :math:`S_z` content of each eigenvector. Up and down refer to the
**input quantization axis**: the :math:`\sigma^z` basis of the spin-block
index, which is the axis of the Transfer spin labels and of Extern's
:math:`\sigma^z`. The weights are not rotated to a field or magnetization
axis. With the spin blocks :math:`D_{st}` of the gap,
:math:`\psi = (D_{\uparrow\downarrow} - D_{\downarrow\uparrow})/2` and
:math:`d_z = (D_{\uparrow\downarrow} + D_{\downarrow\uparrow})/2`,

.. math::

   w_{\uparrow\uparrow} = \frac{\sum |D_{\uparrow\uparrow}|^2}{W_\text{tot}},\quad
   w_{\downarrow\downarrow} = \frac{\sum |D_{\downarrow\downarrow}|^2}{W_\text{tot}},\quad
   w^{S_z=0}_\text{singlet} = \frac{2\sum |\psi|^2}{W_\text{tot}},\quad
   w^{S_z=0}_\text{triplet} = \frac{2\sum |d_z|^2}{W_\text{tot}},\qquad
   W_\text{tot} = \sum |\Delta|^2 ,

summed over the orbital pairs, k (and the Matsubara frequencies of a dynamic
run). The four weights sum to 1. They refine the weights above:
:math:`w^{S_z=0}_\text{singlet} = w_\psi`,
:math:`w^{S_z=0}_\text{triplet} = w_{d_z}` and
:math:`w_{\uparrow\uparrow} + w_{\downarrow\downarrow} = w_{d_x} + w_{d_y}`.
The log has one line per eigenvector (in ``solver_mode = "iteration"``, the
one gap as eigenvector 0; in ``solver_mode = "both"``, the eigenvectors of the
eigenvalue analysis, not the iterated gap, unless a run with bond channels
obtains no eigenvector: then the gap it writes)::

   S_z decomposition of eigenvector 0: up-up = 0.000000, down-down = 0.000000, S_z=0 singlet = 0.999999, S_z=0 triplet = 0.000001 (the four sum to 1)

The gap archive (``gap.npz``, or ``gap_dynamic.npz`` for a dynamic run)
holds ``sz_weight_upup``, ``sz_weight_dndn``, ``sz_weight_singlet0`` and
``sz_weight_triplet0`` (float64, one entry per line of the log, in the same order),
``sz_conservation_residual`` and ``sz_conserved``. The residual measures
whether the inputs conserve :math:`S_z`:
:math:`r = \max(r_V, r_G)`, where :math:`r_V` is
:math:`\max|V_\text{off}| / \max|V|` over the pairing-vertex entries
:math:`V_{abcd}` with :math:`S_z(a) + S_z(d) \neq S_z(b) + S_z(c)` (all k
and frequencies), :math:`r_G` the same ratio for the spin-off-diagonal
blocks of the Green function, and ``sz_conserved`` is :math:`r \le 10^{-12}`.
A Zeeman field without spin-orbit coupling gives exactly 0. When
:math:`S_z` is not conserved (spin-orbit coupling, a spin-flip hopping) the
weights are still an exact decomposition, and one WARNING is logged::

   S_z is not conserved (residual 5.215e-01): the S_z weights describe the composition of each eigenvector in the input quantization axis, not separate pairing channels.

.. _sc_so_archive_checks:

Archive checks: exact state-point reuse only
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**An archive is reused only at the identical state point.** It is not a
warm start across a sweep: a chi0q, chiq, green or sigma archive written at
another field, filling, temperature, band or interaction is refused, and the
producer has to be rerun with this input. The one exception is ``Nmat`` in
``chi0q_mode = "load"`` (the state check below): there a chi0q archive from another
``Nmat`` is accepted with a WARNING.

Every spin-orbital archive is written with version-2 provenance members:
``chi0q.npz`` and ``chiq.npz`` by the spin-orbital RPA and FLEX runs,
``green.npz`` and ``sigma.npz`` by the spin-orbital FLEX run, the
spin-orbital bond archive (``longitudinal_bond.npz``,
:ref:`flex_so_bond_archive`) by the spin-orbital FLEX with bond channels, and
``gap.npz`` / ``gap_dynamic.npz`` by ``hwave_sc``. The members are

- ``fingerprint_version = 2``, ``producer_stage``, ``producer_label`` and
  ``producer_version``;
- the band digests ``fp_transfer``, ``fp_extern``, ``fp_meta`` and
  ``fp_band``, and the Green-function digest ``fp_green``; the
  ``green.npz`` of an on-site FLEX run also has ``fp_green_map``, the
  ``fp_green`` of its ``chi0q.npz`` and ``chiq.npz`` (the *Green function*
  check below);
- the interaction digest ``fp_interaction`` (over the interaction rows of
  the input, compiled to operator terms) and the topology digest
  ``fp_topology`` (over the declared displacements of those rows);
- ``fp_capability`` (``"so_onsite"``: the archive does not resolve bond
  channels) and ``fp_resolved_topology`` (the literal ``"none:onsite"``);
- the copies ``prov_*`` of the band and interaction input, and the realized
  state ``state_*``.

The archives of a FLEX run with ``flex_hf_double_counting`` other than
``"none"`` also carry the double-counting correction,
``hf_double_counting``, ``sigma_hf_dc``, ``hf_dc_mu0`` and ``hf_dc_n0``
(:ref:`flex_hf_double_counting_tutorial`), and its digest ``fp_hf_dc``. The
gap archives do not. When an archive has any of these five members,
``hwave_sc`` checks that all five are present and that ``fp_hf_dc`` is the
digest of the scheme and the matrix;
``hf_dc_mu0`` and ``hf_dc_n0`` are not covered by the digest. ``hwave_sc``
does not compare ``flex_hf_double_counting`` with anything in its own input:
after changing the key, rerun FLEX before ``hwave_sc``.

The gap archive of a bond-resolved run (``producer_stage =
"sc_so_bond_static"``, :ref:`sc_so_bond_static`, or
``"sc_so_bond_dynamic"``, :ref:`sc_so_bond_dynamic`) records ``fp_capability =
"so_bond"`` and, as ``fp_resolved_topology``, the digest of its resolved
bond channels, and adds the members ``delta_r``, ``reverse``,
``slot_convention`` and ``max_shells`` (``-1`` without a
``bond_max_shells`` cutoff) and ``block_layout`` (``"dense"`` or
``"sz_packed"``).

In ``chi0q_mode = "load"`` and ``"flex"``, and with ``bond_green`` on the
bond paths, the spin-orbital ``hwave_sc`` checks each archive it reads against its own input, before any large array
is read. The ``prov_*`` copies only word the difference in a message: no
digest is recomputed from them. The stored digests are compared with the
digests of **this run's own** Transfer, Extern and interaction input.

**Version.** Within this check the version is read first (the loader's
own tag checks, such as ``chi_convention`` and the ``spin_orbital``
marker, can refuse a file before it). A ``fingerprint_version`` of 2 is
required: an archive of version 1 and an archive without
``fingerprint_version`` are refused with a message that says to regenerate
them (see the table below), and are never reported as malformed. There is
no conversion and no recompute: the archive has to be written again by the
producer of this version.

**Regenerating an archive.** An archive of version 1 or without a version
cannot be converted. Rerun the run that writes it, with this version and the
same input, and with the ``[file.output]`` key (or ``[eliashberg]`` key) that
writes the file:

.. list-table::
   :header-rows: 1
   :widths: 24 46 30

   * - Archive
     - Regenerate with
     - Key that writes it
   * - ``chi0q.npz``, ``chiq.npz``
     - ``hwave <input.toml>``, a spin-orbital RPA or FLEX run
       (``enable_spin_orbital = true``)
     - ``[file.output] chi0q``, ``chiq``
   * - ``green.npz``, ``sigma.npz``
     - ``hwave <input.toml>``, a spin-orbital FLEX run
     - ``[file.output] green``, ``sigma``
   * - ``longitudinal_bond.npz`` (spin-orbital bond archive) and its
       companion ``green.npz``
     - ``hwave <input.toml>``, a spin-orbital FLEX run with
       ``longitudinal_bond_channels = true`` and
       ``longitudinal_bond_output_full = true`` (the ``green.npz`` alone, as
       the ``bond_green`` input, needs only ``longitudinal_bond_channels =
       true`` and ``[file.output] green``)
     - ``[file.output] longitudinal_bond``, ``green``
   * - ``gap.npz``, ``gap_dynamic.npz``
     - ``hwave_sc <input.toml>``
     - ``gap.npz``: ``[eliashberg] output_gap`` (the archive name is the gap
       file name with the extension ``.npz``; ``.npz`` is appended to a name
       that already ends in it); ``gap_dynamic.npz``: fixed name

In the messages of the table below, ``<producer>`` is the run named here.

The check then runs in two steps.

1. **Structure.** Three conditions, none of which reads a payload array.

   - *Provenance members.* ``producer_stage`` is a stage that writes this
     kind of archive; every member is present with its exact dtype
     (``int64``, ``float64``, ``complex128`` or ``bool``, in either byte
     order; a string of any width) and shape; the digests are 64 lowercase
     hexadecimal characters; ``fp_capability`` and
     ``fp_resolved_topology`` agree with the stage; the duplicated fields
     agree (``beta`` = ``state_beta``, ``nmat`` = ``state_nmat``); the
     members of a double-counting correction are present all together or not
     at all, and ``fp_hf_dc`` matches the scheme and the matrix; and the
     recorded density residual is consistent and at most
     :math:`10^{-8}\max(1, |t|)` electrons per cell (:math:`t` the target).
   - *Payload members and markers.* The payload of the kind is present
     (below) together with the markers ``index_convention`` and
     ``spin_orbital = True``; ``green.npz`` also carries ``green_layout =
     "b_f_k_o_o_v1"``.
   - *Payload headers.* The npy header of each payload member says
     ``complex128``, C order and a rank that the kind allows, and the
     member's stored size is the header plus the data the header declares
     (a truncated member is refused). Only the header and the zip directory
     are read.

   .. list-table::
      :header-rows: 1
      :widths: 20 40 40

      * - Archive
        - ``producer_stage`` that writes it
        - Payload members
      * - ``chi0q.npz``
        - ``rpa_so``, ``flex_so_onsite``, ``flex_so_bond``
        - ``chi0q``
      * - ``chiq.npz``
        - ``rpa_so``, ``flex_so_onsite``, ``flex_so_bond``
        - ``chiq``
      * - ``green.npz``
        - ``flex_so_onsite``, ``flex_so_bond``
        - ``green``, ``green_layout``
      * - ``sigma.npz``
        - ``flex_so_onsite``, ``flex_so_bond``
        - ``sigma_static``
      * - ``gap.npz``, ``gap_dynamic.npz``
        - ``sc_so_static``, ``sc_so_dynamic``, ``sc_so_bond_static``,
          ``sc_so_bond_dynamic``
        - ``gap``
      * - spin-orbital bond archive
        - ``flex_so_bond``
        - ``Gamma_bond`` and ``chi_w`` (dense) or their ``@0``, ``@+1``,
          ``@-1`` blocks (packed); ``chi_w`` in the index or as sidecar
          files (:ref:`flex_so_bond_archive`)

   For a sidecar block the header is read from the sidecar file, whose
   name must be a file name without a directory part, in the archive's
   directory, carrying the archive's ``archive_nonce``, and whose size must equal both the recorded
   ``<block>_nbytes`` and the header plus the data; a block stored both in
   the index and as a sidecar is refused.

   The bond archive of ``flex_so_bond`` is read by
   ``load_so_bond_archive`` only, with its companion green file; the
   dynamic bond path of ``hwave_sc`` reads it that way with ``chi0q_mode =
   "flex"`` (:ref:`sc_so_bond_dynamic`). The ``green.npz`` of
   ``flex_so_bond`` is also the ``bond_green`` input of the bond paths of
   ``hwave_sc`` (:ref:`sc_so_bond_green`); the on-site consumers of
   ``hwave_sc`` refuse every output of ``flex_so_bond`` (see the table
   below).

   *Layout members.* An archive of a bond-resolved stage
   (``sc_so_bond_static``, ``sc_so_bond_dynamic``, and every archive of
   ``flex_so_bond``: chi0q,
   chiq, green, sigma and the bond archive) must record ``block_layout``,
   a string that is ``"dense"`` or ``"sz_packed"``; an archive of an
   on-site stage carries no ``block_layout``. The member-name prefix
   ``sz_sector_`` is reserved: only a packed spin-orbital bond archive
   carries the three sector-map members ``sz_sector_order``,
   ``sz_sector_offsets`` and ``sz_sector_index`` (and must carry all
   three); any other archive with a member whose name starts with it (a gap
   archive, stored as the full gap in either layout, an archive of an
   on-site stage, a chi0q, chiq, green or sigma archive of
   ``flex_so_bond``, or a dense bond archive), and a packed bond archive
   with any other such member, is refused as malformed.

2. **Compatibility with this run**, in this order; the first difference is
   reported.

   1. *Band.* The Transfer table, the Extern table (and whether there is
      one) and the metadata (``coeff_extern``, the index convention, the
      orbital counts, ``CellShape`` and ``SubShape``) must be identical.
      The message lists each difference, e.g. ``coeff_extern: file 0.0, run
      0.1`` or ``Transfer: file 12 rows, run 12 rows; first differing row
      (R=(1, 0, 0), a=1, b=2): file (0.1+0j), run (0.11+0j)`` (orbitals
      1-based).
   2. *Interaction.* The interaction rows must be identical, compared on
      the input before any sublattice folding. The message gives the record
      counts and the first differing record, e.g. ``file 3 records, run 4
      records; first differing record CoulombIntra modes (...) cells
      (...): file ..., run ...``.
   3. *Capability.* The archive's ``fp_capability`` must equal the
      capability the run consumes. The on-site spin-orbital paths (the
      ``"load"`` and ``"flex"`` inputs above) consume ``"so_onsite"``
      artifacts; an archive that resolves bond channels (``"so_bond"``) is
      refused. The bond-resolved paths write a ``"so_bond"`` gap archive.
      The static one (:ref:`sc_so_bond_static`) reads no susceptibility
      archive (``chi0q_mode = "flex"`` is refused); the dynamic one
      (:ref:`sc_so_bond_dynamic`) reads the spin-orbital bond archive
      (``"so_bond"``) with ``chi0q_mode = "flex"``. With ``bond_green`` both
      read
      the ``green.npz`` of a spin-orbital FLEX run with bond channels
      (``"so_bond"``), and refuse the ``green.npz`` of the on-site
      spin-orbital FLEX (``"so_onsite"``) with a remedy
      (:ref:`sc_so_bond_green`). The declared and resolved bond topologies
      are compared only by a bond-resolved consumer: the Python function
      ``load_so_bond_archive`` of the spin-orbital bond archive
      (:ref:`flex_so_bond_archive`) and the ``bond_green`` reader of the
      bond paths. Both consume ``"so_bond"`` and require ``Nmat`` to be
      identical. A declared row counts even with a zero coupling.
   4. *State.* :math:`\beta` (relative :math:`10^{-12}`); the μ-search mode
      (``hwave_sc`` always searches μ, so a fixed-μ archive is refused);
      the target ``filling * 2N`` electrons per cell (relative
      :math:`10^{-12}`); the producer's closure density against that
      target (tolerance :math:`\max(10^{-8}\max(1,|t|), 10\,r)` with
      :math:`r` the file's residual); ``Nmat`` exactly when the Green
      function is borrowed (``"flex"`` and ``bond_green``). In ``"load"``
      mode ``Nmat`` may
      differ: the existing rule locates the zero bosonic frequency through
      the file's ``nmat``. The loaded :math:`\chi_0` was then summed on
      another Matsubara grid, so its frequency truncation differs from this
      run's (the difference shrinks as ``Nmat`` grows but can reach the
      percent level), and a WARNING says so; the same ``Nmat`` as the
      producer reproduces it. μ itself is not compared: with the band
      identical, the density decides.
   5. *Green function.* In ``"flex"`` mode the digest of the Green function
      as loaded must equal the ``fp_green`` of ``green.npz``, and the sigma
      archive must record the same ``fp_green``. The chiq archive (and its
      chi0q companion, which is checked like chiq) was built from the Green
      function of the last map, not from the final one in ``green.npz``, and
      records the digest of the former; it must equal the ``fp_green_map``
      of ``green.npz``. In archives written before ``green.npz`` had
      ``fp_green_map``, chiq and chi0q record the ``fp_green`` of
      ``green.npz``, and that is what is required of them: they can still be
      used. (The reverse does not hold: an earlier version of ``hwave_sc``
      refuses the archives of this version with ``fp_green mismatch``.)
      ``green.npz`` and ``sigma.npz`` go through the whole check (structure,
      band, interaction, capability and state) before any array is read.
      With ``bond_green`` the ``fp_green`` of the file must equal the
      digest of its ``green`` member as stored; this compare runs once the
      Green function is read, after the state step and the marker and
      shape checks (:ref:`sc_so_bond_green`).
      In ``"load"`` mode no Green function is borrowed, and the archive's
      ``fp_green`` is logged as a producer assertion (INFO).

**Outputs that cannot be consumed.** A spin-orbital RPA run writes no
fingerprint members when the one-body band includes ``[file.input]
trans_mod`` or ``green_init`` (the fingerprints do not cover them), or when
it is given a chi0q (``chi0q_init`` or an in-memory chi0q), whose band it
did not build. The run logs an INFO line saying so; the archives are then
unversioned, and a spin-orbital ``hwave_sc`` refuses them with the
"no fingerprint_version" message of the table below, whether or not the run
has an Extern field. (A run given a chi0q also lacks the marker
``spin_orbital = True``, which ``hwave_sc`` refuses first.) To use such a
run's susceptibility, rerun the spin-orbital RPA from the Transfer and
Extern input alone. An unversioned archive of an earlier version was
accepted with a WARNING when the run had no Extern field; it is now always
refused.

**What the gap archive records.** ``gap.npz`` (``producer_stage =
"sc_so_static"``, or ``"sc_so_bond_static"`` for a bond-resolved run) and
``gap_dynamic.npz`` (``"sc_so_dynamic"``, or ``"sc_so_bond_dynamic"``) carry the
same version-2 members, describing what *this* run's kernel used; nothing
is copied from the producer except the state of a Green function read
with ``bond_green`` (below):

- ``"calc"`` and ``"load"``, and every bond-resolved run on the
  band's Green function: the run's own Green function, built from its
  band and its own μ; ``state_density`` is the Fermi count of the band at that
  μ per cell, ``state_mu_tol = |state_density - state_target|``;
- ``"flex"``: ``fp_green`` is the digest of the borrowed Green function as
  consumed, ``state_mu`` the FLEX μ it was built at (that of
  ``green.npz``; chiq records the μ of the last map), and ``state_density``
  its closure density, computed with the routine FLEX uses (the static
  self-energy from ``flex_sigma``, on this run's band);
- a bond-resolved run with ``bond_green``, or with the spin-orbital bond
  archive (its companion ``green.npz``): ``fp_green`` is the digest of
  the Green function as consumed (after the :math:`S_z` projection, when
  one was applied), ``fp_green_source`` the file's ``fp_green``, written
  only when the Green function was projected, and the ``state_*``
  members are copied from ``green.npz``: the producer's recorded state of
  the same Green function (:ref:`sc_so_bond_green`).

The interaction digests (``fp_interaction``, ``fp_topology``) are those of
this run's input. The scalar members also appear as ``# key = value`` lines
in ``eigenvalue.dat``. Accepted limitations: the sigma archive is bound to
the Green function only through its ``fp_green``; a producer must close its
density to :math:`10^{-8}\max(1,|t|)` electrons per cell. The μ searches of
RPA and FLEX normally do. FLEX itself accepts a search residual up to
:math:`10^{-6}` in the same measure, which can remain where the density is
very steep in μ; its chi0q and chiq record the residual of the last map, so
they can be refused although ``green.npz`` closes. Running FLEX to
convergence, or with a different ``IterationMax`` or ``Mix``, moves the last
map away from such a point. (The search finds μ to about :math:`10^{-12}`,
so what remains is about :math:`10^{-12}\, dN/d\mu`. It reaches the limit only
for :math:`dN/d\mu \gtrsim 10^4`, which was seen in unconverged iterations
where the Green function has a pole close to a Matsubara frequency, not in
converged ones.) A run at fixed ``[mode.param] mu`` is no way around this
limit: ``hwave_sc`` needs archives of a run at given ``filling``.

**Troubleshooting.** Every refusal is one line naming the file and the
producer:

.. list-table::
   :header-rows: 1
   :widths: 30 40 30

   * - Message
     - Cause and remedy
     - Keys to align or regenerate
   * - ``'<file>' carries fingerprint_version 1 (written before interaction
       fingerprints existed); this version requires fingerprint_version 2.
       Regenerate it by re-running <producer> with this version (the run
       and the [file.output] key that write each archive are listed under
       'Archive checks' in the hwave_sc documentation).``
     - A spin-orbital archive written by an earlier version. It cannot be
       converted. Rerun the producer with this version.
     - the producer's ``[file.output]`` archives
   * - ``'<file>' has no fingerprint_version (written before this version, or
       by a run whose band the fingerprints do not cover: trans_mod,
       green_init or a supplied chi0q; such outputs cannot be read by a
       spin-orbital consumer); this version requires fingerprint_version 2.
       Regenerate it by re-running <producer> with this version, from the
       Transfer/Extern input (the run and the [file.output] key that write
       each archive are listed under 'Archive checks' in the hwave_sc
       documentation).``
     - Either an archive written before this version, or the output of a
       spin-orbital RPA run with ``trans_mod``, ``green_init`` or a supplied
       chi0q. Rerun the producer with this version; for RPA, without those
       inputs.
     - the producer's ``[file.output]`` archives; remove ``[file.input]
       trans_mod``, ``green_init`` and ``chi0q_init`` from the RPA run
   * - ``... does not match this run: band differs: coeff_extern: file 0.0,
       run 0.1 ... Archives are reused only at the identical state point``
     - The archive was written for another band (another field, Transfer or
       Extern table), or the producer and this run give the same field along
       different routes (Transfer in one, Extern in the other): the check
       compares the tables, not the band. Rerun the producer at the matching
       field, with this input and the same route.
     - ``Transfer``, ``Extern``, ``[mode.param] coeff_extern`` (also
       ``CellShape``, ``SubShape``)
   * - ``... does not match this run: interaction differs: file 3 records,
       run 4 records; first differing record ... Archives are reused only at
       the identical state point ...``
     - The producer used other interaction definitions (an added, removed or
       changed row, in any interaction file). Rerun the producer with the
       interaction files of this input.
     - the interaction files (``CoulombIntra``, ``CoulombInter``,
       ``Hund``, ``Ising``, ``Exchange``, ``PairLift``, ``PairHop``,
       ``Coulomb``)
   * - ``<file> was produced by <producer> (so_bond), but this run needs a
       so_onsite artifact``
     - The archive resolves bond channels, which this run does not use.
       The gap archive of a bond-resolved run (``sc_so_bond_static``,
       ``sc_so_bond_dynamic``) is refused by the stage check before this step. With ``chi0q_mode =
       "flex"`` the on-site FLEX loader refuses the outputs of
       ``flex_so_bond`` first, and ``chi0q_mode = "load"`` refuses a
       ``chi0q.npz`` written by the spin-orbital FLEX with bond channels
       from its header, each with its own message (below). Give a chi0q
       written by a spin-orbital RPA (``rpa_so``) or an on-site
       spin-orbital FLEX (``flex_so_onsite``) run, or, for the bond-resolved
       path, use the ``green.npz`` of that FLEX run through ``bond_green``
       (:ref:`sc_so_bond_green`).
     - ``[file.output] chi0q`` (``"load"``); ``[eliashberg] bond_channels``,
       ``bond_green``
   * - ``state differs: calc_mu: file False, run True``
     - The producer ran at a fixed μ (fixed-μ mismatch); ``hwave_sc`` always
       searches μ from ``filling``. Rerun the producer with ``filling``
       instead of ``mu``.
     - ``[mode.param] filling`` (remove ``mu``)
   * - ``state differs: target ... (file) vs ... (run) ...; density ...
       (file) vs target ... (run, tol ...)``
     - The FLEX (or RPA) run was at another filling, or its density did not
       reach the filling (FLEX density mismatch). Rerun it at this filling.
     - ``[mode.param] filling``
   * - ``state differs: beta ... (file) vs ... (run)``
     - Another temperature (relative tolerance :math:`10^{-12}`). Rerun the
       producer at this ``T``.
     - ``[mode.param] T``
   * - ``state differs: nmat ... (file) vs ... (run)``
     - ``"flex"`` reuses the Green function on its own grid. Use the FLEX
       run's ``Nmat``.
     - ``[mode.param] Nmat``
   * - ``state_nmat ... (file) vs Nmat ... (run)`` (WARNING, ``"load"``
       mode)
     - The chi0q archive was summed on another Matsubara grid; it is used,
       but its frequency truncation differs. Set ``Nmat`` to the producer's
       value to reproduce it.
     - ``[mode.param] Nmat``
   * - ``fp_green mismatch`` / ``sigma.npz and green.npz come from different
       runs``
     - The Green function, the self-energy and the susceptibilities are not
       of one FLEX run: a modified or mixed-up file. Use the archives of one
       FLEX run, or rerun it.
     - ``[eliashberg] flex_green``, ``flex_sigma``, ``flex_chiq``
   * - ``[mode] enable_spin_orbital = true (hwave_sc, issue #83): '<file>'
       was written by the spin-orbital FLEX with bond channels ([mode.param]
       longitudinal_bond_channels = true): the chi0q, chiq and green of that
       run describe the bond-resolved run, which [eliashberg] chi0q_mode =
       "flex" cannot use. Re-run FLEX with longitudinal_bond_channels = false
       for this mode.``
     - The FLEX run used the bond channels (any :math:`B`, also
       :math:`B = 1`); its chi0q/chiq are channel-0 blocks of the
       bond-resolved susceptibility. Rerun FLEX without the bond channels
       for the on-site solver.
     - ``[mode.param] longitudinal_bond_channels`` of the FLEX run;
       ``[file.input] path_to_flex_output``, ``[eliashberg] flex_chiq``,
       ``flex_chi0q``, ``flex_green``, ``flex_sigma`` of this run
   * - ``[mode] enable_spin_orbital = true with [eliashberg] chi0q_mode =
       "load": '<file>' was written by the spin-orbital FLEX with bond
       channels ([mode.param] longitudinal_bond_channels = true); its chi0q
       describes the bond-resolved run and cannot be loaded as an on-site
       chi0q. Load the chi0q.npz of a spin-orbital RPA run or of a
       spin-orbital FLEX run with longitudinal_bond_channels = false. For
       the bond model set [eliashberg] bond_channels = true with
       bond_green.`` (in a run without ``enable_spin_orbital`` the message
       starts with ``[eliashberg] chi0q_mode = "load"`` and names an RPA or
       FLEX run). A real spin-orbital bond archive carries ``spin_orbital =
       True``; without ``enable_spin_orbital`` the non-spin-orbital
       preflight refuses it first, with the ``spin_orbital = True`` message
       above. This message is for an archive that carries only the
       ``block_layout`` / ``producer_stage`` markers, or for any archive in
       a spin-orbital run
     - The ``chi0q.npz`` given with ``chi0q_mode = "load"`` carries a
       ``block_layout`` member or ``producer_stage = "flex_so_bond"``: it
       was written by the FLEX with bond channels. The file is refused
       from its header (member names and the 0-d marker) before any array is
       read. Load the chi0q of a
       spin-orbital RPA run or of a FLEX run without the bond channels, or
       use the bond-resolved path with ``bond_green``
       (:ref:`sc_so_bond_green`).
     - ``[file.output] chi0q`` (``"load"``); ``[mode.param]
       longitudinal_bond_channels`` of the FLEX run; ``[eliashberg]
       bond_channels``, ``bond_green``
   * - ``bond archive <file>: this is a spin-orbital bond archive (written by
       the spin-orbital FLEX with bond channels); the non-spin-orbital bond
       consumers cannot read it. Set [mode] enable_spin_orbital = true in the
       input of hwave_sc to read it.``
     - A schema-4 archive given to the non-spin-orbital bond pairing
       (``hwave_sc`` with ``bond_channels = true`` and ``frequency =
       "dynamic"``). Run ``hwave_sc`` in spin-orbital mode
       (:ref:`sc_so_bond_dynamic`). There is no conversion to the schema-3
       archive of the non-spin-orbital mode; that one needs a
       non-spin-orbital FLEX run.
     - ``[mode] enable_spin_orbital``; ``[eliashberg] flex_bond_archive``,
       ``bond_channels``
   * - ``'<file>' is not a spin-orbital bond archive (bond_archive_schema
       <schema>, spin_orbital <so>); write it with FLEX, [mode]
       enable_spin_orbital = true, [mode.param] longitudinal_bond_channels =
       true and longitudinal_bond_output_full = true.``
     - ``load_so_bond_archive`` was given another file (for example a
       non-spin-orbital schema-3 archive). ``absent`` stands for a missing
       member.
     - ``[mode] enable_spin_orbital``, ``[mode.param]
       longitudinal_bond_channels``, ``longitudinal_bond_output_full``,
       ``[file.output] longitudinal_bond``
   * - ``'<path>' cannot be read as an npz archive (<error>); re-run FLEX to
       regenerate the bond archive.``
     - The index given to ``load_so_bond_archive`` is empty, truncated or
       not an npz file (``<error>`` names the exception). Rerun FLEX.
     - ``[file.output] longitudinal_bond``
   * - ``companion green file '<green>' named by '<archive>' is missing
       (keep the archive, its sidecars and the green file together, or
       re-run FLEX)``
     - The archive was moved or copied without its green file, or the
       green file was removed. Move the index, any sidecars and the green
       file together, keeping the green file at the relative path
       ``green_file`` records (:ref:`flex_so_bond_archive`), or rerun FLEX.
     - ``[file.output] green``, ``longitudinal_bond``
   * - ``companion green file '<green>' named by '<archive>' cannot be read
       as an npz archive (<error>); keep the archive, its sidecars and the
       green file together, or re-run FLEX.``
     - The green file is empty, truncated, or not an npz file (``<error>``
       is ``a single .npy array`` for a ``.npy``). Restore the green file
       of the same run, or rerun FLEX.
     - ``[file.output] green``
   * - ``'<archive>': the sidecar file '<name>' is a symbolic link; the
       reader reads sidecars only as regular files next to the index (copy
       the file in place of the link, or re-run FLEX).``
     - A sidecar was replaced by a symbolic link (also one pointing into
       the same directory). Copy the file itself.
     - ``[file.output] longitudinal_bond``
   * - ``'<archive>': the <what> '<name>' resolves to '<real>', outside the
       archive directory '<dir>'; keep the index, its sidecars and the
       companion green file in that directory (the green file may be below
       it), or re-run FLEX.``
     - A sidecar (``<what>`` = ``sidecar file``) or the green file
       (``companion green file``) resolves, through a symbolic link, to a
       place outside the archive's directory. Copy the file to ``<name>``
       in (or, for the green file, below) that directory.
     - ``[file.output] green``, ``longitudinal_bond``
   * - ``'<archive>' (written by <producer>): fp_green mismatch: the Green
       function this run loaded has digest ..., the archive records ...;
       the Green function and the susceptibility do not come from the same
       run. ...``
     - The companion green file is not the Green function of the
       archive: it was replaced, a write failed between the commit of the
       green file and that of the index and left a stale index (see
       *When writing fails* in :ref:`flex_so_bond_archive`), a later run
       with ``longitudinal_bond_output_full = false`` or ``IterationMax =
       0`` overwrote the green file and left the old index (the WARNING
       ``spin-orbital bond archive '<path>': this run wrote the green file
       '<green>' but no bond archive ...``), or the index is a copy in the
       same directory as a re-run (a copy there is no backup; see *Moving
       and re-running* in :ref:`flex_so_bond_archive`). Rerun FLEX with
       ``longitudinal_bond_output_full = true`` (and ``IterationMax > 0``),
       or remove the stale archive.
     - ``[file.output] green``, ``longitudinal_bond``
   * - ``'<archive>' is malformed or truncated: sidecar member <block> has
       the wrong size (...)``, ``... sidecar member <block> file '<name>' is
       missing ...``, ``... sidecar file name of <block> does not carry the
       archive_nonce ...``, ``... payload member <block> has an unreadable
       npy header ...`` (also wrong dtype, rank or slot shape, and ``...
       is stored both inline and as a sidecar ...``)
     - A sidecar is truncated, missing, replaced by the sidecar of another
       archive, or damaged. Every check reads the header and the file size
       only. Rerun FLEX (a re-run into the same path removes the replaced
       archive's sidecars).
     - ``[file.output] longitudinal_bond``
   * - ``... member block_layout is missing ...``
     - An output of the spin-orbital FLEX with bond channels written before
       this version (it lacks ``block_layout``). Regenerate it with this
       version.
     - ``[file.output] chi0q``, ``chiq``, ``green``, ``sigma``,
       ``longitudinal_bond`` of the FLEX run
   * - ``<head>: longitudinal_bond_output_full = true needs [file.output]
       green ...`` (``<head>`` = ``[mode] enable_spin_orbital = true with
       [mode.param] longitudinal_bond_channels = true (FLEX)``)
     - The bond archive needs its companion green file; the ``[file.output]``
       keys are case-sensitive.
     - ``[file.output] green``
   * - ``<head>: the bond archive '<archive>' and its companion green file
       '<green>' must be in the same directory or the green file below it
       ...``
     - ``green_file`` is stored as a relative path without ``..``.
     - ``[file.output] green``, ``longitudinal_bond``
   * - ``<head>: longitudinal_bond_output_layout = "npz" cannot hold the
       bond archive member <member> (<size>, above the small-array bound
       <bound> = min(1 GiB, cap / 8)); ...``
     - A ``chi_w`` member is too large for the single file. Set
       ``"sidecar"`` or remove the key.
     - ``[mode.param] longitudinal_bond_output_layout``
   * - ``spin-orbital bond FLEX needs an estimated peak of ... in phase
       archive_... ... longitudinal_bond_output_full = true adds the archive
       phases (archive_bubble, archive_dressing, archive_write); setting it
       to false removes them. ...``
     - The pre-flight memory check refused a phase of the bond archive.
       Raise the cap, reduce ``Nmat`` or the k grid, or set
       ``longitudinal_bond_output_full = false``.
     - ``[mode.param] longitudinal_bond_memory_cap_gb``,
       ``longitudinal_bond_output_full``
   * - ``... This happened in the final susceptibility pass of the bond
       archive; set longitudinal_bond_output_full = false to skip that
       pass.``
     - The dressing guard refused in the pass of the bond archive; no
       output of the run is written. Lower ``longitudinal_bond_cond_tol``,
       or set ``longitudinal_bond_output_full = false`` to get the
       standard outputs.
     - ``[mode.param] longitudinal_bond_cond_tol``,
       ``longitudinal_bond_output_full``
   * - ``... needs the general (4-index) spinful chi0q ...`` (load mode,
       Zeeman field without spin-mixing hopping)
     - The spin-orbital RPA reduces a Zeeman-only model to the spin-diagonal
       form. Use ``chi0q_mode = "calc"`` or ``"flex"``.
     - ``[eliashberg] chi0q_mode``
   * - ``'<file>' is malformed or truncated: <check> (<stored> vs
       <expected>). Regenerate it with <producer>.`` (also ``the producer
       did not reach its filling``)
     - A damaged, truncated or hand-edited archive, or a producer whose
       density did not close. Rerun the producer.
     - the producer's ``[file.output]`` archives

Refused combinations
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Each of the following raises an error that names the key or file to change,
before any calculation:

- a ``frequency`` other than ``"static"`` or ``"dynamic"`` (the refusals
  specific to ``"dynamic"`` are listed in :ref:`sc_spin_orbital_dynamic`);
- ``bond_channels = true`` is not refused: it selects the bond-resolved
  paths (:ref:`sc_so_bond_static`, :ref:`sc_so_bond_dynamic`), which have
  refusals of their own (listed there);
- an off-site two-body row (:math:`\mathbf{R} \neq 0`) without
  ``bond_channels = true``, including off-site rows inside a ``Coulomb``
  aggregate file. The message names the row and the key that accepts it::

     [mode] enable_spin_orbital = true (hwave_sc, issue #83): an off-site row (R = <R>, orbitals <orbitals>) in <file> needs [eliashberg] bond_channels = true: the exchange crossing of an off-site term depends on k + k', which only the bond-resolved pairing path treats. Set bond_channels = true, or remove the off-site rows.

  Every :math:`\mathbf{R} = 0`
  row is accepted, also between
  orbitals that ``orbital_site`` would label as different sites
  (``orbital_site`` is ignored in spin-orbital mode);
- an imaginary part on a ``CoulombInter``, ``Hund``, ``Ising``, ``Exchange``
  or ``PairLift`` coefficient, on every spin-orbital path (RPA, FLEX and
  ``hwave_sc``). A complex ``PairHop`` is accepted. The message names the
  row and asks to remove the imaginary part; for ``Exchange`` it points to
  issue #302;
- an interaction file with an orbital index outside :math:`1 \ldots N`
  (an index larger than :math:`N` means the file was written in
  spin-orbital indices; an index 0 is never valid);
- ``chi0q_tensor`` other than ``"auto"`` or ``"general"`` (on the
  bond-resolved path it is unused and gets a WARNING instead), a reduced
  (two-index) chi0q file, a chi0q file without the ``index_convention``
  tag, and a chi0q file without the marker ``spin_orbital = True`` (only a
  spin-orbital run writes it, so a non-spin-orbital RPA chi0q has no
  marker; over :math:`2N` orbitals it has the same shape as a spin-orbital
  one over :math:`N`; regenerate the file with a spin-orbital RPA run,
  ``[mode] enable_spin_orbital = true``);
- FLEX outputs of a run without ``enable_spin_orbital``, of a
  ``calc_scheme = "reduced"`` run, or without the ``chi_convention`` /
  ``index_convention`` tags; a FLEX archive whose ``chi_orbital_layout`` is
  not ``"acbd"``; non-finite FLEX values;
- ``flex_chi_s`` / ``flex_chi_c`` (on the bond-resolved path they are
  unused and get a WARNING instead);
- a missing FLEX chi0q archive (write ``[file.output] chi0q`` in the FLEX
  run), a FLEX chi0q archive without the marker ``spin_orbital = True``
  (written only by a spin-orbital FLEX run), a missing FLEX Green function
  or self-energy archive, an archive that fails the checks of
  :ref:`sc_so_archive_checks`, and a FLEX :math:`\chi` that the vertex of this input does not
  reproduce (checked per wavevector, so the bound does not loosen with the
  lattice size; the marker alone does not show that the interactions
  match);
- ``eigenvalue_method`` other than ``"arnoldi"``;
- an ``init_gap`` with no fermion-antisymmetric component;
- an explicit ``pairing_type``;
- ``output_gap``, its gap archive (see *Outputs*) and ``output_eigenvalue``
  that are not three different files;
- an odd spin-orbital count (Geometry ``norb``);
- an ``Extern`` file with an orbital index outside :math:`1 \ldots N`, a
  header that does not declare :math:`N` orbitals, or a non-Hermitian
  ``Extern`` table (see
  :ref:`sc_spin_polarized`);
- ``[file.input] trans_mod`` and ``green_init`` (a mean-field one-body input is not
  supported yet; see issue #273);
- ``[mode.param] spinful_vertex_exchange = false``.

``hwave_tsweep`` applies the refusals that need no input file before its
first rung (for both frequencies; see :ref:`sc_tsweep`).

Conversely, ``hwave_sc`` without ``enable_spin_orbital`` refuses a chi0q or
FLEX archive that carries ``spin_orbital = True`` (or a FLEX
``chi_convention = "spin_orbital"``) or a malformed marker, before any work:
its shape would otherwise be misread as a non-spin-orbital file over
:math:`2N` orbitals. Enable ``[mode] enable_spin_orbital`` or regenerate the
archive with a non-spin-orbital run; archives without the marker load as
before. With ``chi0q_mode = "flex"`` the FLEX ``green.npz`` is checked in the
same way, before any work, in the static and the dynamic solver, and so is a
Green file that carries only ``index_convention = "spin_block"``; the
message is the one of the bond path's ``bond_green``.

Practical advice
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- The spin-orbital solve works in the antisymmetric subspace (see "Pauli
  projection" above), whose dimension is about half of
  :math:`(2N)^2 N_k`; at most that many eigenvalues exist, and a
  ``num_eigenvalues`` at or above it returns all of them (the small reduced
  operator is then diagonalized densely, keeping the eigenvalues of largest
  real part). Without ``spectral_shift`` the Arnoldi solver selects by
  magnitude, so large repulsive (negative) eigenvalues can mask the
  physical leading one; when the returned set cannot contain the largest
  real part (its largest real part is below its smallest magnitude) the
  solver re-solves for it (:ref:`sc_eigen_convergence`). A set that holds
  a positive eigenvalue above that bound is kept, so in the SU(2)-limit
  test model ``num_eigenvalues = 4`` could still miss it where ``8`` found
  it; ``spectral_shift = "auto"`` (largest real part) found it already
  with ``num_eigenvalues = 1``.
- The default ``init_gap = "cos"`` seed is singlet-structured
  (:math:`\phi(\mathbf{k}) \otimes i\sigma_y`). In a centrosymmetric model
  the power iteration cannot leave the parity sector of its seed, so it
  cannot reach a triplet-led state from this seed. Use ``solver_mode =
  "eigenvalue"`` (Arnoldi), or an odd seed (``"p_x"``, ``"p_y"``, ...,
  which gives the :math:`d_z` triplet; ``"random"`` spans every spin block).
- Memory. With ``frequency = "static"``, ``chi0q_mode = "calc"`` computes
  the spinful chi0q at the zero bosonic frequency only:
  :math:`N_k (2N)^4` complex numbers, i.e. :math:`16\,N_k (2N)^4` bytes,
  with :math:`N_k` the number of k points (about 64 MiB for :math:`N = 4` on
  a :math:`32 \times 32` grid). What still grows with ``Nmat`` is the Green
  function, :math:`O(N_\mathrm{mat} N_k (2N)^2)`. ``"load"`` and ``"flex"``
  read the whole file. A file of an RPA run holds the zero frequency only by
  default. A file with all frequencies (FLEX on the uniform
  grid, or RPA with
  ``matsubara_frequency = "all"``) takes :math:`16\,N_\mathrm{mat} N_k (2N)^4`
  bytes: about 64 GiB for the same model with ``Nmat = 1024``, against about
  4 GiB for a non-spin-orbital general chi0q (:math:`N^4` orbital indices) of
  the same physical :math:`N`. ``frequency = "dynamic"`` needs every
  frequency; see :ref:`sc_spin_orbital_dynamic_memory`. The bond-resolved
  path has its own estimate and admission check (:ref:`sc_so_bond_memory`).
- ``gpu = true`` with ``frequency = "static"`` in spin-orbital mode is
  validated against ``gpu = false`` on an A100 GPU: the full spectrum of an
  SU(2) model and the Arnoldi solve of a complex-SOC model agree to
  :math:`10^{-10}` in the eigenvalues, and the power-iteration solve agrees
  within its converged residual (``tests/test_sc_spin_orbital_gpu.py``; for
  ``"dynamic"`` see :ref:`sc_spin_orbital_dynamic`). The bond-resolved path
  runs on the CPU only: there ``gpu = true`` is ignored with a WARNING and
  ``gpu_required = true`` is refused (:ref:`sc_so_bond_static`).

Validation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- **SU(2) limit.** With spin-independent hopping and spin-rotation
  invariant interactions, every eigenvalue of the non-spin-orbital singlet
  kernel appears once in the spin-orbital spectrum and every eigenvalue of
  the triplet kernel three times, to a relative accuracy of
  :math:`10^{-8}`; the Pauli-forbidden modes are absent.
- **First order with spin-orbit coupling.** The bare part of the vertex
  equals an independent first-order construction in the spin-orbital basis
  for every on-site interaction type.
- **Second order with spin-orbit coupling.** The static pair
  susceptibility built from the vertex agrees with exact diagonalization of
  a small chain in the first- and second-order coefficients of the
  interaction.
- **Agreement between inputs.** ``chi0q_mode = "calc"`` and ``"load"`` give
  the same eigenvalues, and ``"flex"`` reproduces the spectrum built
  directly from the stored FLEX :math:`\chi` and Green function.
- **Zeeman field.** The Extern route and the Transfer route give the same
  band (equal to the spin-orbital RPA band, also with spin-orbit coupling)
  and the same spectrum, static and dynamic. Without spin-orbit coupling
  the field conserves :math:`S_z`, and the static spectrum equals the
  union of the spectra of the three pair-:math:`S_z` sectors (up-up,
  up-down, down-down); the field splits the up-up and down-down sectors.

Relation to the non-spin-orbital singlet and triplet
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The non-spin-orbital singlet and triplet formulas assume a spin-rotation
invariant interaction. ``Hund`` alone or ``Exchange`` alone conserves
:math:`S_z` but is not rotation invariant, so for them those formulas are an
approximation, whereas the spin-orbital path treats these
terms exactly. Its singlet eigenvalues can therefore differ from those of a
non-spin-orbital run for such models; the equal-spin triplet agrees.
Rotation-invariant combinations (for example ``Hund`` and ``Exchange`` in
the Kanamori form) agree in both channels.


.. _sc_so_bond_static:

Bond-resolved spin-orbital pairing (``bond_channels``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

With ``frequency = "static"`` (the default), ``[eliashberg] bond_channels =
true`` gives the spin-orbital solver the bond-resolved channels of
:ref:`sc_bond_channels_static`. Off-site rows (:math:`\mathbf{R} \neq 0`) of
every interaction type are then accepted, and the exchange crossing of each
row acts on the bond it was declared on. The pairing vertex is built on the
(spin-orbital pair) :math:`\times` (bond) basis: :math:`B` bond channels
(channel 0 is the on-site point, then the off-site shells by bond length,
closed under reversal) give ``ND = B (2N)^2`` slots. The input files follow
the spin-orbital conventions of the *Scope* above.

.. code-block:: toml

   [mode]
   enable_spin_orbital = true

   [eliashberg]
   bond_channels = true          # frequency = "static", the default
   # so_bond_layout = "auto"     # the default; "dense" forces the dense layout
   # bond_memory_cap_gb = 32.0   # GiB; unset: 0.8 x the available memory

What is exact
"""""""""""""

The bond vertex :math:`\Gamma_B` is the antisymmetrized spinful vertex of
the on-site path (the direct term plus its exchange crossing), with every
row placed on its own bond: the direct part of an off-site row in the
on-site channel, as a function of :math:`\mathbf{q}`, and its exchange
crossing in the channel of its displacement. No spin-rotation symmetry is
assumed: each row enters with its own spin structure, so ``Hund`` or
``Ising`` without the matching ``Exchange``, a spin-orbit coupled band and a
Zeeman field need none of the approximations of the non-spin-orbital bond
kernel (its singlet/triplet combination and the ``J_Exchange != J_Hund - 2
J_Ising`` WARNING do not apply here). The pairing vertex is

.. math::

   V = \tfrac{1}{4}\left(\Gamma_B + \Gamma_B^{P}\right)
       \;-\; \Gamma_B\,\chi_B\,\Gamma_B ,
   \qquad
   \chi_B = \left[1 + \bar\chi_B \Gamma_B\right]^{-1} \bar\chi_B ,

at zero bosonic frequency, with :math:`\Gamma_B^{P}` the exchange image of
:math:`\Gamma_B` (equal to it; the solver checks this, so the first term is
:math:`\Gamma_B/2`, as on site) and :math:`\bar\chi_B` the bond-resolved
bubble of the **bare** Green function built from the Transfer (and Extern)
input. The bare part is exact at first order for every interaction type.
The fluctuation part is a static RPA-ladder dressing, not a conserving
(FLEX) result, and every run says so with one WARNING::

   [eliashberg] bond_channels=true in spin-orbital mode is a STATIC RPA-ladder bond dressing on the BARE Green function built from the Transfer (and Extern) input. It demonstrates the qualitative V-dependence of the pairing eigenvalue; it is NOT a conserving FLEX result (the bond chi-bar is built here at RPA-ladder level), so absolute lambda values are not comparable with FLEX/dynamic references.

With ``bond_green`` (:ref:`sc_so_bond_green`), the Green function read
from the file replaces the band's in both :math:`\bar\chi_B` and the pair
propagator :math:`G(k)G(-k)` of the gap equation, and the WARNING names the
file instead::

   [eliashberg] bond_channels=true in spin-orbital mode is a STATIC RPA-ladder bond dressing on the Green function read from bond_green = '<path>' (its approximation level, e.g. FLEX-dressed, is that of the file). The bond chi-bar is built here from that Green function at RPA-ladder level; it is NOT the bond susceptibility of the run that wrote the file, so absolute lambda values are not comparable with FLEX/dynamic references.

.. note::

   **Off-site PairLift.** The non-spin-orbital bond paths leave an off-site
   ``PairLift`` out (it has no spin/charge content). The spin-orbital bond
   vertex includes it, and the run logs at INFO level::

      off-site PairLift is included in the spin-orbital bond vertex (the non-spin-orbital bond paths omit it: it has no spin/charge content)

   A nonzero ``PairLift`` row (on-site or off-site) changes :math:`S_z` and
   so selects the dense layout (see *Layout* below). A model with an
   off-site ``PairLift`` can therefore give different eigenvalues on the
   spin-orbital and the non-spin-orbital bond paths.

**One channel.** With ``bond_channels = true`` and no off-site row the run
has :math:`B = 1` and logs at INFO level::

   bond_channels = true: no off-site row is declared, so B = 1 and the bond vertex is the on-site spin-orbital vertex

It is accepted (the non-spin-orbital bond path refuses ``bond_channels =
true`` without a declared off-site interaction). With the same Matsubara tail on
both bubbles (``bond_coeff_tail = 0``, and the default ``[mode.param]
coeff_tail = 0`` of the on-site bubble) it gives the eigenvalues of the
on-site path with ``chi0q_mode = "calc"``. Off-site rows that are all
declared with zero coupling keep their channels and give the leading
eigenvalue of the :math:`B = 1` run.

Keys
""""

Keys are case-insensitive. The keys of the spin-orbital solver apply as on
site (``solver_mode``, ``num_eigenvalues``, ``spectral_shift``,
``max_iter``, ``init_gap``, ...); the bond keys are:

- ``bond_channels`` (default ``false``): ``true`` selects this path.
- ``so_bond_layout``: ``"auto"`` (the default) or ``"dense"``, read
  case-insensitively (see *Layout*). ``"sz_packed"`` cannot be forced:
  ``[eliashberg] so_bond_layout = "sz_packed" cannot be forced: the S_z-packed
  layout is chosen automatically when the input conserves S_z (no spin-flip
  Transfer entry, no S_z-changing interaction). Use "auto" (the default) or
  "dense".`` Any other value is refused. With ``bond_channels = false`` the
  key is ignored with a WARNING: ``[eliashberg] so_bond_layout set but
  bond_channels=false; it only applies to the spin-orbital bond path and is
  ignored here.``
- ``bond_max_shells`` (an integer :math:`\ge 0`; default: every declared
  shell) keeps the first ``bond_max_shells`` off-site shells. A cutoff that
  would drop a shell used by a nonzero row is refused, naming the shells and
  the smallest admissible value (``so_bond_topology: max_shells=<m> would drop
  bond shell(s) used by nonzero interaction records: shell <k> with
  displacements [...]. Use max_shells >= <n>, or remove those
  declarations.``); shells declared only with zero coupling may be dropped.
- ``bond_memory_cap_gb``: the host-memory cap of the admission check, in
  GiB (see :ref:`sc_so_bond_memory`). Unset: ``0.8`` times the available
  memory. A positive value: that many GiB. ``0``: the check is disabled,
  with a WARNING. A negative or non-finite value (or a boolean) is refused:
  ``[eliashberg] bond_memory_cap_gb must be a finite number >= 0 in
  spin-orbital mode (0 disables the check), got <value>``.
- ``bond_green``: the ``green.npz`` of a spin-orbital FLEX run with bond
  channels, used in place of the bare Green function in the bond bubble and
  in the pair propagator of the gap equation (:ref:`sc_so_bond_green`).
- ``bond_coeff_tail`` (default ``1.0``): the Matsubara tail coefficient of
  the bond bubble for both the band Green function and ``bond_green``.
  Set it to ``0.0`` to disable this correction.
- ``g2_tail`` (default ``true``): the Matsubara tail correction of the pair
  propagator (applied with ``bond_green`` too).

``eigenvalue_method`` must be ``"arnoldi"`` (or unset), as in every
spin-orbital run; another value is refused before any file is read. Use
``spectral_shift`` (not ``sigma_shift``) to bias the Arnoldi selection. The
keys that are accepted but not used on this path, the keys that are
refused, and their messages are listed in *Switching a non-spin-orbital
bond configuration* below.

Layout
""""""

The bond objects (:math:`\Gamma_B`, :math:`\bar\chi_B`, :math:`\chi_B`,
:math:`V`) and the pairing kernel are stored in one of two layouts:

- ``"sz_packed"``: when the input conserves :math:`S_z`, every object is
  block-diagonal in the pair-:math:`S_z` sectors :math:`(+1, 0, -1)`; only
  the blocks are stored (:math:`\sum_\sigma n_\sigma^2 = (6/16)\,ND^2`
  entries per :math:`ND \times ND` matrix instead of :math:`ND^2`), and the
  eigenvalue problem is solved sector by sector;
- ``"dense"``: the full matrices and one kernel on the whole gap.

``so_bond_layout = "auto"`` selects the layout from the input, in this
order: ``"dense"`` when the key forces it; else ``"dense"`` at the first
spin-flip Transfer entry (in the interleaved index, an entry between
different spins); else ``"dense"`` at the first interaction row that
changes :math:`S_z` (a nonzero ``PairLift``); else ``"sz_packed"``. An
Extern field (:math:`\sigma^z`) never breaks :math:`S_z`, so a Zeeman-only
model is packed. The selection is **exact**: a spin-flip entry of
``1e-14`` selects the dense layout, so the layout, and the memory estimate
with it, jump between a value of exactly zero and any nonzero value. The
reason is logged at INFO level and written to ``eigenvalue.dat``
(``so_bond_layout_reason``), one of::

   so bond layout: sz_packed (S_z conserved: no spin-flip transfer, no S_z-changing interaction)
   so bond layout: dense (reason: forced by so_bond_layout = "dense")
   so bond layout: dense (reason: spin-flip transfer entry R=(<Rx>, <Ry>, <Rz>) (<i>, <j>) = <value>)
   so bond layout: dense (reason: PairLift declared)
   so bond layout: dense (reason: S_z-changing interaction record of type <type>)

(``<i>``, ``<j>`` are the 1-based interleaved spin-orbital indices of the
Transfer file. The last line is for an :math:`S_z`-changing record of a type
other than ``PairLift``; no such type exists yet.) Both layouts give the same leading eigenvalue and gap
within round-off; the packed listing is the union of the per-sector
solves, so with a small ``num_eigenvalues`` it can list other eigenvalues
below the leading one than the dense listing.
The packed layout is the cheaper one; ``"dense"`` is for debugging and for
cross-checking a packed run.

Outputs
"""""""

``gap.dat`` and ``eigenvalue.dat`` have the layout of the on-site path
(*Outputs* above). ``eigenvalue.dat`` adds the comment lines
``bond_channels``, ``bond_n_channels`` (:math:`B`), ``bond_delta_r`` (the
channel displacements), ``bond_max_shells``, ``so_bond_layout``,
``so_bond_layout_reason``, ``bond_memory_cap`` (the cap in force and where
it came from), ``g2_tail``, ``bond_coeff_tail``, ``bond_coeff_tail_source``,
``approximation = static RPA-ladder bond dressing`` (with ``bond_green``:
``static RPA-ladder bond dressing on a borrowed Green function``, and the
lines listed in :ref:`sc_so_bond_green`), ``gap_status``,
``pp_sector`` and ``selection`` (the eigen-selection, per sector in the
packed layout, e.g. ``+1:dense-LR;0:LR;-1:null-operator``), plus the scalar
provenance members of the gap archive. Past the static RPA pole of the
spinful channel (:ref:`bond_rpa_pole`; the indicator
:math:`\max_{\mathbf{q}}\mathrm{eig}[-\bar\chi\Gamma]`, over the
:math:`S_z` sectors in the packed layout, is logged at INFO level on every
run) one WARNING is logged and both files also carry ``rpa_past_pole``,
``rpa_pole_indicator_spinful`` and ``rpa_pole_q_spinful``; these three
``gap.npz`` members are written only then. There is **no** split :math:`\lambda
= \lambda^{pp} + \lambda^{fl}` of the leading eigenvalue and no
``bond_diagnostics`` record (both belong to the non-spin-orbital bond
path).

``gap.npz`` (``producer_stage = "sc_so_bond_static"``) holds the members of
the on-site table above and the provenance of :ref:`sc_so_archive_checks`
(with ``fp_capability = "so_bond"``, ``delta_r``, ``reverse``,
``slot_convention`` and ``max_shells``), and in addition:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - key
     - content
   * - ``gap_status``
     - ``"certified"`` (the reported eigenvalue is finite), ``"uncertified"``
       (a gap is written, but no eigenvalue was certified: the reported
       value is NaN) or ``"none"`` (no gap; ``gap`` is zeros)
   * - ``pp_sector``
     - int8: the pair-:math:`S_z` sector (``1``, ``0``, ``-1``) of the
       written gap in the packed layout; ``2`` for a dense result or when
       no gap is written
   * - ``pp_sectors``
     - int8, one entry per listed eigenvalue: its sector (``2`` in the
       dense layout)
   * - ``block_layout``
     - ``"dense"`` or ``"sz_packed"``
   * - ``eigen_converged``
     - whether the reported eigenvalue was certified
   * - ``sz_weight_upup``, ``sz_weight_dndn``, ``sz_weight_singlet0``,
       ``sz_weight_triplet0``, ``sz_conservation_residual``, ``sz_conserved``
     - the :math:`S_z` report of :ref:`sc_spin_polarized`; the residual is
       that of the bond vertex and of the Green function (``0`` for the
       vertex in the packed layout)

The listing members ``eigenvalues``, ``eigenvectors``,
``eigenvector_spin_weights``, ``eigenvalue_match`` and ``pp_sectors`` are
written exactly when the eigenvalue listing is not empty: never in
``solver_mode = "iteration"`` (the gap and its weights are then those of the
one iterate), and not when the eigenvalue analysis returned no pair. The
gap-level members (``gap``, ``gap_spin_weights`` and the :math:`S_z`
weights) are always written; with ``gap_status = "none"`` the gap is zeros
and its spin and :math:`S_z` weights are NaN. When no pair-:math:`S_z`
sector has a fermion-antisymmetric gap space on the k grid, one WARNING
says so::

   spin-orbital bond pairing: no pair-S_z sector has a fermion-antisymmetric gap space on this k grid; no gap is reported (gap_status = "none")

**Iteration at the default** ``max_iter``. ``solver_mode = "iteration"``
(and the iteration leg of ``"both"``) runs a power iteration (with
``spectral_shift = "auto"`` unless set). On a slowly converging model the
default ``max_iter = 1000`` may not be enough: a run in ``"iteration"`` then
reports no eigenvalue (NaN, ``gap_status = "uncertified"``,
``eigen_converged = false``; ``hwave_sc`` exits with status 3), while in
``"both"`` the iteration's own value is NaN (``iteration_converged =
false``) and the reported eigenvalue is still that of the eigenvalue
analysis. The WARNING names the ``max_iter`` it needs, e.g.::

   Failed to converge after 1000 iterations: the iteration reports no eigenvalue (NaN). The iterate difference was still decreasing by a factor 0.9949 per step (now 9.56e-05; the stopping rule needs diff / (1 - rate) < convergence_tol 1.0e-05): about 1473 more steps are needed, i.e. max_iter of about 2473 -- or use solver_mode="eigenvalue", which does not depend on the eigenvalue gap this way.

Raise ``max_iter`` to the value named, or keep the default ``solver_mode =
"eigenvalue"``, which is not affected.

Scope
"""""

- this section describes ``frequency = "static"``; for ``"dynamic"`` see
  :ref:`sc_so_bond_dynamic`;
- the bond bubble is built from the bare Green function of the band, or
  from the ``green.npz`` of a spin-orbital FLEX run with bond channels
  named by ``bond_green`` (:ref:`sc_so_bond_green`); no chi0q and no FLEX
  susceptibility is read (``chi0q_mode`` is not used, ``chi0q_mode =
  "flex"`` is refused, and the bond archive ``longitudinal_bond.npz`` is
  not read);
- CPU only (``gpu = true`` is ignored with a WARNING, ``gpu_required =
  true`` is refused);
- ``eigenvalue_method = "arnoldi"`` only;
- the memory of the whole run is admitted once, before any bond array is
  built (:ref:`sc_so_bond_memory`).

.. _sc_so_bond_green:

A FLEX Green function (``bond_green``)
""""""""""""""""""""""""""""""""""""""

``[eliashberg] bond_green`` replaces the bare Green function of the bond
bubble by the Green function of a file: the ``green.npz`` of a spin-orbital
FLEX run with ``[mode.param] longitudinal_bond_channels = true``
(:ref:`flex_so_bond_tutorial`, written with ``[file.output] green``). The
key is read case-insensitively (``Bond_Green`` works); its value is a path,
used as given, relative to the working directory (neither
``path_to_input`` nor ``path_to_flex_output`` is prepended). The bare
vertex :math:`\Gamma_B` and the topology are those of the bare-band run. The
file's Green function replaces the band's in both the bond bubble
:math:`\bar\chi_B` and the pair propagator :math:`G(k)G(-k)` of the gap
equation (with ``g2_tail``, whose :math:`1/(i\omega_n)` asymptote a dressed
Green function shares). The dynamic bond path takes ``bond_green`` with
``chi0q_mode = "calc"``, under the same requirements; with ``"flex"`` it uses
the Green function recorded with the bond archive and refuses ``bond_green``
(:ref:`sc_so_bond_dynamic`).

**The producing FLEX run.** The file is accepted only at the identical
state point of this run: the same ``Nmat`` (exactly), ``T``, ``filling``,
band (Transfer, Extern, ``coeff_extern``, ``CellShape``, ``SubShape``),
interaction rows and declared bond topology. ``bond_max_shells`` may differ
from the FLEX run's ``longitudinal_bond_max_shells`` as long as both keep
the same bond channels. ``hwave_sc`` always determines μ from ``filling``,
so the FLEX run must run in filling mode: set ``filling`` and do not set
``mu`` in its ``[mode.param]``. A Green function of a fixed-μ FLEX run is
refused by the state check (``state differs: calc_mu: file False, run
True``; see the table below).

**Example.** The FLEX run, with the input files of
:ref:`flex_so_bond_tutorial` (``hwave flex.toml``):

.. code-block:: toml

   [mode]
     mode = "FLEX"
     enable_spin_orbital = true
     calc_scheme = "general"
   [mode.param]
     T = 0.05
     filling = 0.4                 # filling mode: do not set mu
     CellShape = [16, 16, 1]
     SubShape = [1, 1, 1]
     Nmat = 512
     mixing_scheme = "anderson"
     anderson_depth = 8
     Mix = 0.2
     EPS = 8
     flex_hartree_fock = true
     longitudinal_bond_channels = true
   [file.input]
     path_to_input = "."
   [file.input.interaction]
     path_to_input = "."
     Geometry = "geom.dat"
     Transfer = "transfer.dat"
     CoulombIntra = "coulombintra.dat"
     CoulombInter = "coulombinter.dat"
   [file.output]
     path_to_output = "output"
     green = "green"

then ``hwave_sc`` with the same state point and the same input files
(``hwave_sc sc.toml``):

.. code-block:: toml

   [mode]
     mode = "RPA"
     enable_spin_orbital = true
   [mode.param]
     T = 0.05
     filling = 0.4
     CellShape = [16, 16, 1]
     SubShape = [1, 1, 1]
     Nmat = 512                    # the FLEX run's Nmat
   [file.input]
     path_to_input = "."
   [file.input.interaction]
     path_to_input = "."
     Geometry = "geom.dat"
     Transfer = "transfer.dat"
     CoulombIntra = "coulombintra.dat"
     CoulombInter = "coulombinter.dat"
   [file.output]
     path_to_output = "output_sc"
   [eliashberg]
     bond_channels = true          # frequency = "static", the default
     bond_green = "output/green.npz"

**The checks**, in this order; the first failure is reported. The file
must exist and be an npz archive; a spin-orbital bond archive
(``longitudinal_bond.npz``), a non-spin-orbital bond archive, or another
output file of a FLEX run (``sigma.npz``, ``chi0q.npz``, ``chiq*.npz``: a
file without a ``green`` member) is refused with a pointer to the Green
function. Then come the archive checks of
:ref:`sc_so_archive_checks`, for ``producer_stage = "flex_so_bond"`` and the
capability ``"so_bond"``: structure, the producer's density residual, band,
interaction, capability, declared topology, resolved topology (the bond
channels after ``bond_max_shells``) and state, with ``Nmat`` exact. Then the
markers ``scf_converged`` (optional; when present it must be a 0-d
boolean), ``momentum_convention``, ``wavevector_index`` (it must be the k
grid of this run: ``CellShape``, or ``SubShape`` when set) and
``sc_vertex_version``, and the shape of the stored Green function, ``(1,
Nmat, nvol, 2N, 2N)``; the Green function is then read once, must be
finite, and its digest must equal the file's ``fp_green``. Last, when the
input conserves :math:`S_z`, the leakage rule below.

**The** :math:`S_z` **leakage rule.** When the input conserves :math:`S_z`
(no spin-flip Transfer entry and no :math:`S_z`-changing interaction row;
the rule that selects the packed layout, see *Layout*), the Green function
must be block-diagonal in spin. With :math:`\mathrm{leak} =
\max|G_{\mathrm{off}}| / \max|G|` (:math:`G_{\mathrm{off}}` the
spin-off-diagonal blocks): a leak
of exactly zero uses the file as stored; :math:`0 < \mathrm{leak} \le
10^{-12}` (round-off of the producer) sets the off-diagonal blocks to zero
with one WARNING::

   the Green function '<path>' has S_z-off-sector entries at the round-off level (leak = max off-sector |G| / max |G| = <leak> <= 1e-12: numerical leakage from a non-canonical producer); they are projected to exact zeros

and a larger leak is refused (see the table below). When the input does not
conserve :math:`S_z`, the leak is neither measured nor reported and the
Green function is used as stored. An accepted file is reported at INFO
level::

   [eliashberg] bond_green: '<path>' (written by hwave FLEX (spin-orbital, bond channels)) passed the archive checks; S_z leak <leak>; projected: <yes|no>.

with ``not checked (the input does not conserve S_z)`` in place of the leak
for an input that does not conserve :math:`S_z`. A file that records
``scf_converged = false`` and passes every check above (the density
residual of the FLEX run included) is accepted with one WARNING::

   [eliashberg] bond_green '<path>' records scf_converged = false: the FLEX run did not converge; its Green function is used as stored.

**Matsubara tail (issue #362).** A spin-orbital bond FLEX Green function
has the same leading term :math:`I/(i\omega_n)` as the band Green function.
For the bond bubble, ``hwave_sc`` subtracts :math:`cI/(i\omega_n)` before
the frequency transform and includes its analytic imaginary-time contribution,
where :math:`c` is ``bond_coeff_tail`` (default ``1.0``). The pair
propagator uses the full Green function and its own ``g2_tail`` setting.
The stored state and the Green function digest are unchanged.

Earlier versions always used ``0.0`` for this bubble when reading
``bond_green``. Set ``bond_coeff_tail = 0.0`` to reproduce that calculation.
Check convergence by increasing ``Nmat`` in both FLEX and ``hwave_sc``.
The correction reduces the truncation error of the bubble. The FLEX
self-energy and chemical potential can also change with ``Nmat``.

**What the kernel is.** :math:`\bar\chi_B` is the bubble of the Green
function read from the file, the pair propagator :math:`G(k)G(-k)` is built
from the same Green function, and the pairing vertex is dressed with
:math:`\bar\chi_B` at static RPA-ladder level. The kernel is therefore not the one of the FLEX
run: its bond susceptibility (the bond archive ``longitudinal_bond.npz``)
is read only by the dynamic path with ``chi0q_mode = "flex"``
(:ref:`sc_so_bond_dynamic`). Every run says so with one WARNING, in place
of the bare-band WARNING of *What is exact*::

   [eliashberg] bond_channels=true in spin-orbital mode is a STATIC RPA-ladder bond dressing on the Green function read from bond_green = '<path>' (its approximation level, e.g. FLEX-dressed, is that of the file). The bond chi-bar is built here from that Green function at RPA-ladder level; it is NOT the bond susceptibility of the run that wrote the file, so absolute lambda values are not comparable with FLEX/dynamic references.

**Outputs.** ``eigenvalue.dat`` carries the lines of *Outputs* above, with
``approximation = static RPA-ladder bond dressing on a borrowed Green
function``, and in addition:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - key
     - value
   * - ``bond_green``
     - the path as configured
   * - ``bond_coeff_tail``
     - the requested value (with ``bond_coeff_tail_source``), as on the
       bare-band path
   * - ``bond_coeff_tail_applied``
     - the coefficient used for this bubble (``0.0`` disables the correction)
   * - ``bond_green_leak``
     - the measured leak (``%.3e``); only when the input conserves
       :math:`S_z`
   * - ``bond_green_scf_converged``
     - ``true`` or ``false``; only when the file records ``scf_converged``

``gap.npz`` records the Green function it consumed: ``fp_green``
is the digest of the Green function used by the kernel (after the
projection, when one was applied); ``fp_green_source`` is the file's
``fp_green`` and is written only when the Green function was projected
(the two then differ); the state members (``state_mu``,
``state_density``, ``state_calc_mu``, ``state_target``,
``state_mu_tol``) are copied from ``green.npz``: the producer's recorded
state of the same Green function (:math:`\beta` and ``Nmat`` equal this
run's by the state check). The band, interaction and topology digests are
this run's, as on the bare-band path.

**Memory.** The admission check (:ref:`sc_so_bond_memory`) adds a
resident row ``file_read`` for the read of the file: 256 KiB plus four
times the bytes of the file's members other than ``green`` (the provenance
tables among them, whose size grows with the input). These bytes are taken
from the zip records and array headers of the file without reading a
member, so a run over the cap is refused before any member of the file is read. The
Green function rows are those of the bare-band path.

**Troubleshooting.** The table groups the common mistakes; it is not in
the order of the checks. ``<producer>`` is ``hwave FLEX (spin-orbital, bond
channels)`` for a file that passed the structure check. The refusals of the
structure check are listed in :ref:`sc_so_archive_checks` (for example
``marker spin_orbital is missing`` for the ``green.npz`` of a
non-spin-orbital FLEX run).

.. list-table::
   :header-rows: 1
   :widths: 40 40 20

   * - Message
     - Cause and remedy
     - Keys
   * - ``[eliashberg] bond_green file not found: <path>``
     - The path does not exist. It is used as given, relative to the
       working directory of ``hwave_sc`` (neither ``path_to_input`` nor
       ``path_to_flex_output`` is prepended).
     - ``[eliashberg] bond_green``
   * - ``[eliashberg] bond_green file '<path>' is not an npz archive (it
       holds a single .npy array); point the configuration at the .npz file
       the FLEX run wrote.``
     - A ``.npy`` file. Use the ``green.npz`` of the FLEX run.
     - ``[eliashberg] bond_green``
   * - ``[mode] enable_spin_orbital = true (hwave_sc, issue #83):
       [eliashberg] bond_green = '<path>' is the bond archive of a
       spin-orbital FLEX run, not a Green function; set bond_green to its
       companion green file '<green>'.``
     - The spin-orbital bond archive was named. Set ``bond_green`` to the
       companion file the message names (it is named only when it is a
       readable regular file).
     - ``[eliashberg] bond_green``
   * - ``[mode] enable_spin_orbital = true (hwave_sc, issue #83):
       [eliashberg] bond_green = '<path>' is the bond archive of a
       spin-orbital FLEX run, not a Green function, and it records no
       readable companion green file; set bond_green to the green.npz
       written by that FLEX run ([file.output] green).``
     - As above, for an archive whose ``green_file`` is absent, empty, or
       not a readable regular file.
     - ``[eliashberg] bond_green``
   * - ``[mode] enable_spin_orbital = true (hwave_sc, issue #83):
       [eliashberg] bond_green = '<path>' is a bond archive, not a Green
       function; set bond_green to the green.npz of a spin-orbital FLEX run
       with [mode.param] longitudinal_bond_channels = true.``
     - A non-spin-orbital bond archive was named. Run the spin-orbital bond
       FLEX and use its ``green.npz``.
     - ``[eliashberg] bond_green``
   * - ``[mode] enable_spin_orbital = true (hwave_sc, issue #83):
       [eliashberg] bond_green = '<path>' is the <kind> file of a FLEX run,
       not a Green function; set bond_green to the green.npz written by
       that run ([file.output] green).``
     - Another output file of the FLEX run was named (``<kind>`` is
       ``sigma``, ``chi0q``, ``chiq``, ``chiq_s`` or ``chiq_c``). Set
       ``bond_green`` to the ``green.npz`` of the same run.
     - ``[eliashberg] bond_green``
   * - ``<path> was produced by <producer> (so_onsite), but this run needs
       a so_bond artifact. [eliashberg] bond_green needs the green.npz of a
       spin-orbital FLEX run with [mode.param] longitudinal_bond_channels =
       true (the bond-resolved run); re-run FLEX with it.``
     - The ``green.npz`` of the on-site spin-orbital FLEX. Rerun FLEX with
       ``longitudinal_bond_channels = true``.
     - ``[mode.param] longitudinal_bond_channels`` of the FLEX run
   * - ``'<path>' (written by <producer>) does not match this run: state
       differs: calc_mu: file False, run True. Archives are reused only at
       the identical state point; re-run <producer> at this filling and
       temperature.``
     - The FLEX run fixed μ (``mu`` set). ``hwave_sc`` determines μ from
       ``filling``. Rerun the FLEX in filling mode: set ``filling`` to this
       run's value and remove ``mu``.
     - ``[mode.param] filling``, ``mu`` of the FLEX run
   * - ``... state differs: nmat <n> (file) vs <m> (run). Archives are
       reused only at the identical state point; set [mode.param] Nmat =
       <n> (the producer's grid).``
     - The Green function is used on its own Matsubara grid. Set ``Nmat``
       to the FLEX run's value.
     - ``[mode.param] Nmat``
   * - ``... state differs: beta ... (file) vs ... (run)`` /
       ``... state differs: target ... (file) vs ... (run) electrons per
       cell; density ... (file) vs target ... (run, tol ...) electrons per
       cell``
     - Another temperature or filling. Rerun the FLEX at this ``T`` and
       ``filling`` (or set them to the FLEX run's values).
     - ``[mode.param] T``, ``filling``
   * - ``'<path>' cannot be reused: the producer did not reach its filling
       (residual ... electrons per cell > 1e-8·max(1,|t|) = ...).
       Regenerate it with <producer> so that its density closes to that
       tolerance: ...``
     - The FLEX density did not close to its filling. Rerun the FLEX to
       convergence.
     - ``[mode.param] IterationMax``, ``EPS``, ``Mix`` of the FLEX run
   * - ``... does not match this run: band differs: ...`` /
       ``... interaction differs: ...``
     - Another band or other interaction rows (see the table of
       :ref:`sc_so_archive_checks`). Use the input files of the FLEX run.
       The off-site interaction rows reach the FLEX Green function only
       through its bond channels: run the FLEX with
       ``longitudinal_bond_channels = true``.
     - ``Transfer``, ``Extern``, ``coeff_extern``, the interaction files
   * - ``... does not match this run: declared topology differs: file <n>
       displacements, run <m> displacements. ...``
     - The interaction files declare other bond displacements. A declared
       row counts even with a zero coupling: a ``CoulombInter`` row of
       value 0 in one run and not in the other changes the declared
       topology. Use the same interaction files, zero rows included.
     - the interaction files
   * - ``... does not match this run: resolved bond topology differs: file
       delta_r ... reverse ... (max_shells ...), run delta_r ... reverse ...
       (max_shells ...). ...``
     - ``bond_max_shells`` keeps other bond channels than the FLEX run's
       ``longitudinal_bond_max_shells``. Keep the same channels (the
       numbers may differ when the channels agree).
     - ``[eliashberg] bond_max_shells``, ``longitudinal_bond_max_shells``
   * - ``'<path>' is malformed or truncated: <member> is missing or older
       than this build requires. Regenerate it with <producer>.`` /
       ``'<path>' is malformed or truncated: wavevector_index is not the k
       grid [...] of this run (CellShape / SubShape). Regenerate it with
       <producer>.``
     - A missing or older marker (``momentum_convention``,
       ``wavevector_index``, ``sc_vertex_version``), or a wavevector index
       of another k grid. Rerun the FLEX with this version.
     - the FLEX run
   * - ``'<path>' is malformed or truncated: scf_converged is not a 0-d
       boolean. Regenerate it with <producer>.``
     - The ``scf_converged`` marker is not a single boolean (the file was
       edited or written by another tool). Rerun the FLEX.
     - the FLEX run
   * - ``'<path>' is malformed or truncated: green shape differs from this
       run ((...) vs (...)). Regenerate it with <producer>.``
     - The stored Green function does not have the shape ``(1, Nmat, nvol,
       2N, 2N)`` of this run. Rerun the FLEX.
     - the FLEX run
   * - ``'<path>' is malformed or truncated: green has non-finite values at
       frequency index <n>. Regenerate it with <producer>.``
     - A NaN or infinite entry. Rerun the FLEX.
     - the FLEX run
   * - ``'<path>' (written by <producer>): fp_green mismatch: the Green
       function read from it has digest ..., the file records ... (both at
       fingerprint_version 2); its green member is not the one the run that
       wrote it recorded. Regenerate it with <producer>.``
     - The ``green`` member was modified after the FLEX run wrote it.
       Rerun the FLEX.
     - the FLEX run
   * - ``the Green function '<path>' breaks S_z (leak = max off-sector |G| /
       max |G| = <leak> > 1e-12) although this run's input conserves S_z;
       it was produced from a different Hamiltonian. Regenerate it from this
       run's input.``
     - The input conserves :math:`S_z` but the Green function does not
       (leak above :math:`10^{-12}`). Rerun the FLEX with this input.
     - the FLEX run

Switching a non-spin-orbital bond configuration
"""""""""""""""""""""""""""""""""""""""""""""""

A non-spin-orbital ``bond_channels = true`` input needs, besides the
spin-orbital input files (*Scope* above: Geometry ``norb = 2N``, the
interleaved Transfer file, interaction files in physical orbital indices),
these changes to its ``[eliashberg]`` table. Each item gives the message the
change avoids.

- **Remove** ``pairing_type`` (there is one gap)::

     [mode] enable_spin_orbital = true (hwave_sc, issue #83): [eliashberg] pairing_type = <value> has no meaning in spin-orbital mode: the gap is one general 2N x 2N spin-orbital matrix, not a singlet or a triplet channel. Remove pairing_type.

- ``bond_green``: in spin-orbital mode it names the ``green.npz`` of a
  spin-orbital FLEX run with ``longitudinal_bond_channels = true``, written in
  filling mode at this run's state point (:ref:`sc_so_bond_green`). The
  ``green.npz`` of a non-spin-orbital FLEX run is refused by the structure
  check (``marker spin_orbital is missing``): remove the key, or point it at
  such a file.

- **Remove** ``bond_diagnostics`` and every ``bond_precondition_*`` key
  (``bond_precondition_atol``, ``bond_precondition_rtol``,
  ``bond_precondition_dense_limit``). They are refused **whatever their
  value, false included**: delete them rather than switching them off::

     [mode] enable_spin_orbital = true (hwave_sc, issue #83): [eliashberg] bond_diagnostics is not available in spin-orbital mode (its character analysis is the singlet/triplet one of the non-spin-orbital bond path); the gap.npz S_z and spin decompositions describe the leading state. Remove bond_diagnostics.
     [mode] enable_spin_orbital = true (hwave_sc, issue #83): [eliashberg] <key> tunes the Hermiticity check of the non-spin-orbital bond kernel; the spin-orbital kernel is not Hermitian and has no such check. Remove <key>.

- **Remove** ``chi0q_mode = "flex"`` (remove the key; it is not used
  here)::

     [mode] enable_spin_orbital = true (hwave_sc, issue #83): [eliashberg] chi0q_mode = "flex" with bond_channels = true and frequency = "static" is not available: the static spin-orbital bond path builds its bond bubble from a Green function (the band's, or the file named by bond_green) and reads no FLEX susceptibility. Remove chi0q_mode (or leave it unset); to use a FLEX Green function, set bond_green to the green.npz of a spin-orbital FLEX run with [mode.param] longitudinal_bond_channels = true. (With frequency = "dynamic", chi0q_mode = "flex" reads the bond susceptibility of that run.)

  The value check of every spin-orbital run still applies first: a value
  other than ``"calc"``, ``"load"`` or ``"flex"`` (``"FLEX"`` included,
  the value is case-sensitive) is refused with that check's message. Any
  other ``chi0q_mode`` or ``chi0q_tensor`` is accepted but not used, with
  one WARNING (``unset`` stands for a key that is not given)::

     [eliashberg] bond_channels=true in spin-orbital mode builds its own bond-resolved bubble directly from the Green function, so chi0q_mode = '<value>' and chi0q_tensor = '<value>' are not used: no chi0q file is read or computed on this path.

  ``flex_chi_s`` / ``flex_chi_c`` (refused on the on-site spin-orbital path)
  get one WARNING here::

     [eliashberg] <keys>: not used for bond_channels=true in spin-orbital mode (the spin-orbital bond path reads no FLEX susceptibility).

- ``eigenvalue_method``: only ``"arnoldi"``; another value is refused::

     [mode] enable_spin_orbital = true (hwave_sc, issue #83): [eliashberg] eigenvalue_method = <value> is not supported; only "arnoldi" is. Set eigenvalue_method = "arnoldi" (or remove the key).

  With the eigenvalue analysis (``solver_mode = "eigenvalue"``, the
  default, or ``"both"``) ``sigma_shift`` is ignored with a WARNING; the
  power iteration does not read it. Use ``spectral_shift`` to bias the
  Arnoldi selection::

     [eliashberg] sigma_shift is ignored for eigenvalue_method='arnoldi' (it targets the shift-invert methods); use spectral_shift to bias the arnoldi selection.

- ``gpu = true`` is ignored with a WARNING (the path runs on the CPU), and
  ``gpu_required = true`` is refused::

     [eliashberg] gpu=true is ignored for bond_channels=true in spin-orbital mode: the spin-orbital bond-resolved kernel is CPU-only (GPU support is a deferred follow-up).
     [mode] enable_spin_orbital = true (hwave_sc, issue #83): [eliashberg] gpu_required = true is not available with bond_channels = true: the spin-orbital bond-resolved kernel runs on the CPU only. Remove gpu_required (gpu = true alone is ignored with a warning).

- **Complex couplings** are accepted on ``PairHop`` rows only, as in every
  spin-orbital run; an imaginary part on a ``CoulombInter``, ``Hund``,
  ``Ising``, ``Exchange`` or ``PairLift`` row is refused, naming the row
  (the non-spin-orbital bond path refuses every complex off-site
  coefficient).
- **Declared-zero outer shells.** Off-site shells declared only with zero
  coupling keep their channels and count in the memory estimate. When the
  run is over the cap, the refusal names the ``bond_max_shells`` value that
  drops them (``<n> outer shell(s) declared only with zero coupling;
  [eliashberg] bond_max_shells = <m> removes them``); set it, or remove the
  rows.
- ``bond_memory_cap_gb``: unset means ``0.8`` times the available memory
  (the non-spin-orbital default is a fixed 8 GB); a positive value is in
  GiB; ``0`` disables the check, with a WARNING (the non-spin-orbital path
  refuses ``0``); a negative or non-finite value is refused.
- **Outputs.** ``gap.npz`` differs from the non-spin-orbital bond archive:
  it carries ``pp_sector``, ``pp_sectors``, ``gap_status``,
  ``block_layout`` and the :math:`S_z` weights; the listing members are not
  written in ``solver_mode = "iteration"``; there is no singlet/triplet
  ``bond_diagnostics`` record and no :math:`\lambda^{pp} + \lambda^{fl}`
  attribution in ``eigenvalue.dat`` (*Outputs* above).

.. _sc_so_bond_memory:

Memory
""""""

The run is admitted once, from an estimate made before the Green function
or any bond array is built; an admitted run is not refused later. The
estimate is :math:`1.25\times` the largest phase total (the arrays resident
for the whole run plus those of one phase). With :math:`P = (2N)^2`,
:math:`N_k` k points and ``ND = B P``, the estimate includes the following rows.

- The static bubble needs ``16 N_k (5 n P + 4 P^2 + 8 P)`` bytes in the
  pairing phase. It sums the fermionic frequencies ``n`` at a time, where
  ``n`` is the larger of 64 and the number of frequencies whose Green
  functions fit in 8 MiB, and at most ``Nmat``. The workspace therefore grows
  with ``Nmat`` only up to ``n``: for :math:`N = 2` and a
  :math:`32 \times 32` grid it stays at about 0.1 GiB from ``Nmat = 64`` on
  (64 frequencies take 16 MiB there, more than the 8 MiB). It is independent
  of :math:`B` and the layout.
- the Green function, ``G = 16 Nmat N_k P`` bytes: ``4 G`` while it is
  built, then ``3 G`` resident to the end of the solve, and ``4 G`` again
  while the pair propagator is built (phase ``g2_static``). ``G`` is 0.25 GiB
  in the same example with ``Nmat = 1024``;
- the :math:`(N_k, ND, ND)` arrays. Each takes ``16 N_k ND^2`` bytes
  in the dense layout (about 0.32 GiB for :math:`32 \times 32` k points
  and ``ND = 144``, with :math:`B = 9` and :math:`N = 2`) and
  :math:`6/16` of that packed. :math:`\Gamma_B` is resident. The pairing
  phase includes :math:`\bar\chi_B`, :math:`\chi_B`, the bare and fluctuation
  parts of :math:`V` and a bubble temporary that is always dense.
- the static CPU dressing workspace with the SVD guard. The estimate
  allows four arrays in the selected layout plus space for per-block
  linear algebra, singular values, score vectors and fixed overhead.
  It is capped at the size of seven arrays in that layout.
- the eigensolver: the Arnoldi work arrays, the room for its dense
  fallback with the LAPACK workspace included (operators up to dimension
  2000), and above dimension 2000 a second Arnoldi working set;
  ``spectral_shift = "auto"`` or unset adds the few vectors of the
  spectral-radius estimate that sizes the shift. These rows grow with the
  reduced gap dimension ``dim`` (about ``N_k (2N)^2 / 2``): linearly, times
  ``num_eigenvalues``, for Arnoldi, as ``dim^2`` for the dense fallback
  (``dim <= 2000``), and with ``max_iter`` for the power iteration; they
  depend on the layout and on ``spectral_shift``. With few k points and a
  small ``Nmat`` the dense fallback can be the largest row;
- the kernel workspace: the hoisted vertex blocks (proportional to
  :math:`N_k\,ND^2`) and the gap and matvec work arrays, independent of
  ``Nmat``.

For this example with :math:`B = 9` and ``Nmat = 1024``, the estimated peak
is about 5.0 GiB dense and 2.8 GiB packed. Reducing ``Nmat`` to 256
brings the dense estimate to about 4.3 GiB. A smaller k grid also reduces
the vertex and dressing arrays, whose sizes stay fixed when only ``Nmat`` changes.
``bond_max_shells`` lowers :math:`B` only by the shells whose coupling is
zero (a cutoff that drops a nonzero shell is refused), so it helps only for
declared-zero shells.

**The cap.** ``bond_memory_cap_gb`` unset: ``0.8`` times the available host
memory, logged as ``spin-orbital bond memory cap: <c> GiB = 0.8 x available
<a> GiB (source: <source>)``. The available memory is the minimum over the
sources that give a value:

- ``psutil`` (``virtual_memory().available``), else the ``MemAvailable``
  line of ``/proc/meminfo``;
- a finite soft ``RLIMIT_AS`` minus the process's virtual size, and a
  finite soft ``RLIMIT_DATA`` minus its data size;
- the job's own cgroup (v2, else v1): at every level from the process's
  cgroup up to the mount point, the remaining amount is the limit minus the
  working set, the working set being the usage minus the inactive file
  cache (v2 ``memory.stat`` ``inactive_file``, v1 ``total_inactive_file``),
  as the kernel counts it, so reclaimable cache of earlier output files is
  not counted as used. The minimum over the levels and over every mount
  that shows the job's cgroup is taken.

A batch-system limit enforced outside these (for example a PBS memory
limit that is not a cgroup of the job) is invisible to the estimate: set
``bond_memory_cap_gb`` to the job's limit. When no source gives a value, a
WARNING says ``no memory limit could be determined; the admission check is
disabled; set [eliashberg] bond_memory_cap_gb to enable it`` and the run
continues. ``bond_memory_cap_gb = 0`` disables the check with the WARNING
``[eliashberg] bond_memory_cap_gb = 0: the memory admission check of the
spin-orbital bond path is disabled``.

**The refusal.** An estimate above the cap is refused before the Green
function and :math:`\Gamma_B` are built::

   spin-orbital bond Eliashberg needs an estimated peak of <peak> GiB in phase <phase> (B = <B> channels, ND = B·(2·norb_phys)² = <ND>, nvol = <nvol>, Nmat = <nmat>; largest row in that phase: <row> = <bytes> GiB) but the cap is <cap> GiB ([eliashberg] bond_memory_cap_gb). Memory grows as Nmat · nvol · norb_phys² for the Green function and the pair propagator. The vertex arrays and the kernel workspace scale as nvol · B² · norb_phys⁴, independent of Nmat; the bubble workspace grows with Nmat only up to one frequency chunk. The eigensolver rows grow with the reduced gap dimension dim (about nvol · (2·norb_phys)² / 2): linearly times num_eigenvalues for Arnoldi, as dim² for the dense fallback (dim <= 2000), with max_iter for the power iteration, and they depend on the layout and spectral_shift. Reduce Nmat or the k grid, or raise [eliashberg] bond_memory_cap_gb (0 disables the check); pruning bond shells helps only for shells the per-shell table below shows with negligible coupling.
   rows (phase  name  bytes):
     ...
   admitted cases (machine | path | admitted):
     ...
   shells (shell  |dr|  max|v|):
     ...

The row table lists every row of the estimate; the first paragraph names
the largest of them in the peak phase. The table of admitted cases gives,
for this static path on the CPU, the largest power-of-two ``Nmat``
admitted on a 64 GiB and a 256 GiB host at the default cap (``0.8`` times
the host memory) and the default solver settings, for a few model sizes
(one table per layout, the layout of this run marked ``<- this run``). The per-shell table gives, for every off-site
shell, its bond length and the largest coupling of its rows; when the outer
shells carry only zero couplings it ends with the clause naming the
``bond_max_shells`` value that removes them.

Validation
""""""""""

- **SU(2) limit.** With spin-independent hopping and a spin-rotation
  invariant interaction (``CoulombIntra``, ``CoulombInter``, ``PairHop`` and
  ``J_Exchange = J_Hund - 2 J_Ising`` on every bond), the spectrum is that
  of the non-spin-orbital singlet bond kernel once and of the triplet bond
  kernel three times, in both layouts, to a relative accuracy of about
  :math:`10^{-8}`.
- **One channel.** At :math:`B = 1` the whole eigenvalue listing equals that
  of the on-site path (``chi0q_mode = "calc"``), for a spin-orbit coupled
  model (dense) and a Zeeman model (packed).
- **S_z-conserving, not rotation invariant.** For ``Hund``, ``Ising`` or
  ``Exchange`` alone on the bonds, each equal-spin sector (pair
  :math:`S_z = \pm 1`) reproduces the non-spin-orbital triplet bond
  spectrum, where the non-spin-orbital vertex is exact.
- **Zeeman field.** On an SU(2) model a weak Extern field moves the
  eigenvalues linearly: a triplet splits by its pair :math:`S_z` (the
  :math:`S_z = 0` component with a slope near zero, the two equal-spin
  components with opposite slopes), and a singlet does not move at first
  order.
- **Exact diagonalization.** The pair susceptibility built from the bond
  vertex agrees with exact diagonalization of a two-orbital chain with
  complex spin-flip hopping in the first- and second-order coefficients of
  the interaction (``tests/test_so_bond_pairing_ed.py``).
- **Kernel.** The pairing kernel of a run equals a reference kernel built
  from an independently constructed Green function, in both layouts.


.. _sc_spin_orbital_dynamic:

Frequency-resolved gap (``frequency = "dynamic"``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

With ``[eliashberg] frequency = "dynamic"`` the spin-orbital gap carries the
fermionic Matsubara frequency as well,
:math:`\Delta_{AB}(\mathbf{k}, i\omega_n)` on the uniform grid
:math:`\omega_n = (2n + 1 - N_\mathrm{mat})\pi T`,
:math:`n = 0, \ldots, N_\mathrm{mat} - 1`, and the pairing vertex is used at
every bosonic frequency :math:`\nu_m = (2m - N_\mathrm{mat})\pi T`:

.. math::

   V(\mathbf{q}, i\nu_m) = \tfrac{1}{2}\,\Gamma \;-\;
   \Gamma\,\chi(\mathbf{q}, i\nu_m)\,\Gamma .

The bare part :math:`\tfrac{1}{2}\Gamma` does not depend on frequency. The
fluctuation part is read at :math:`+\mathbf{q}` and at the same bosonic index
as :math:`\chi`. This is the orientation that exact diagonalization fixes at
nonzero frequency; the opposite reading agrees only at :math:`\nu = 0`. The
kernel is the frequency-resolved kernel of the non-spin-orbital dynamic
solver (see :ref:`sc_dynamic_frequency`) at :math:`2N` spin-orbitals.

**Pauli projection.** A gap must satisfy
:math:`\Delta_{AB}(\mathbf{k}, i\omega_n) = -\Delta_{BA}(-\mathbf{k},
-i\omega_n)`, where :math:`-i\omega_n` is the index
:math:`N_\mathrm{mat} - 1 - n`. A fermionic frequency is never zero, so no
element is paired with itself, and the antisymmetric space has exactly half
the dimension :math:`(2N)^2 N_k N_\mathrm{mat}` of the gap. The solver works
in an orthonormal basis of that space, as the static solver does.

**Both frequency parities are solved together.** The non-spin-orbital
dynamic solver selects the even-frequency singlet or triplet channel. In
spin-orbital mode there is no singlet/triplet label, and the frequency parity
:math:`\Delta(i\omega_n) \to \Delta(-i\omega_n)` is not a symmetry of the
kernel in general (without inversion symmetry or with spin-orbit coupling).
The spectrum therefore contains even- and odd-frequency gaps, and the
even/odd content of every eigenvector is reported, not selected.

Scope
"""""

- ``matsubara_basis = "uniform"`` (the default) or ``"ir"`` (see
  *IR basis* below);
- ``chi0q_mode`` set explicitly to ``"flex"`` or ``"calc"`` (never
  ``"load"``). A minimal ``[eliashberg]`` table, to be used with
  ``[mode] enable_spin_orbital = true``:

  .. code-block:: toml

     [eliashberg]
     frequency         = "dynamic"
     chi0q_mode        = "flex"        # or "calc"
     solver_mode       = "eigenvalue"
     eigenvalue_method = "arnoldi"

- ``chi0q_mode = "flex"``: the ``chiq``, ``chi0q``, ``green`` and ``sigma``
  archives of a spin-orbital FLEX run, on the full bosonic and fermionic grid of the
  configured ``Nmat`` (see "Reading the outputs of a spin-orbital FLEX run"
  above). The check that the vertex of this input reproduces the stored
  :math:`\chi`, :math:`(1 + \chi_0\Gamma)\chi = \chi_0`, runs at **every**
  bosonic frequency, not only at :math:`\nu = 0`;
- ``chi0q_mode = "calc"``: the spinful bubble of the bare Green function is
  computed at every bosonic frequency, and
  :math:`\chi = [1 + \chi_0\Gamma]^{-1}\chi_0`;
- on-site and in-cell interactions; with ``bond_channels = true`` off-site
  rows as well, on the path of :ref:`sc_so_bond_dynamic`;
- ``[mode.param] filling``, in both modes (the archive checks compare the
  filling target);
- an even ``Nmat``;
- ``solver_mode = "iteration"`` or ``"eigenvalue"`` with
  ``eigenvalue_method = "arnoldi"``. ``"both"`` runs the eigenvalue leg only,
  as in the non-spin-orbital dynamic solver. ``spectral_shift`` and
  ``seed_eigenvector`` (a ``gap_dynamic.npz`` of another spin-orbital dynamic
  run on the same grid; the Matsubara basis of that run does not matter) are
  supported. The seed is only the ARPACK start
  vector: the reported eigenvalue is the largest real part, as in an
  unseeded run, and on the dense branch (``num_eigenvalues`` at least the
  antisymmetric dimension minus one) the seed is ignored.

Refused combinations
""""""""""""""""""""

In addition to the static refusals above (``pairing_type``,
``eigenvalue_method`` other than ``"arnoldi"``, ...), and to off-site
rows without ``bond_channels = true`` (see *Refused combinations* of the static
solver), the
following are refused before any file is read. Each error names the key:

- ``chi0q_mode = "load"`` and a missing ``chi0q_mode`` (its default is
  ``"load"``);
- ``zero_chi_s = true`` and ``zero_chi_c = true`` (``false`` is accepted).
  The vertex is built from the single spinful channel, which has no
  spin/charge split;
- ``parity_leakage_tol``, which is a key of the bond-resolved dynamic path;
- an odd ``Nmat``, and FLEX archives on a different grid;
- a ``seed_eigenvector`` without the ``spin_orbital = True`` marker. A
  non-spin-orbital gap over :math:`2N` orbitals has the same shape. Likewise a
  spin-orbital gap is refused as the seed of a non-spin-orbital run;
- an estimated peak memory above ``[eliashberg] mem_limit_gb`` (see
  *Memory* below; this raises ``MemoryError``).

``hwave_tsweep`` runs this solver with ``warm_start = false`` and passes
each rung's gap to the next one as its ``seed_eigenvector`` (see
:ref:`sc_tsweep`).

.. _sc_spin_orbital_dynamic_ir:

IR basis
""""""""

With ``matsubara_basis = "ir"`` the vertex, the pair bubble, the gap and the
eigensolver live on the sparse sampling nodes of the intermediate
representation described in :ref:`sc_dynamic_ir_en`, with the same keys
``ir_tol``, ``ir_wmax`` (automatic when omitted) and
``ir_keep_static_chi``. The optional ``sparse-ir`` package is needed, and
``gpu = true`` can be used with it.

- The input stays on the uniform ``Nmat`` grid. A spin-orbital FLEX run has no
  IR basis, and ``chi0q_mode = "calc"`` computes the bubble on the uniform
  grid. ``Nmat`` therefore controls the quality of the input, and the memory
  needed to read it. It must also be large enough to determine the
  coefficients of the IR basis. The smallest usable ``Nmat`` grows roughly as
  :math:`\beta` times ``ir_wmax``, much faster than the basis itself: with
  ``ir_wmax = 30`` and ``ir_tol = 1e-6`` it is about 200 at
  :math:`\beta = 100` (41 functions) and about 1700 at :math:`\beta = 1000`
  (54 functions); with the default ``ir_tol = 1e-8`` about 310 and 3200. A value
  that is too small is refused at the start.
- The log reports how well the basis reproduces the susceptibility on the
  uniform grid. This residual is mostly the error of the finite ``Nmat`` of the
  input, so it stays far above ``ir_tol``, and the warning about it is common.
  Increase ``Nmat`` to reduce it; a larger ``ir_wmax`` hardly helps once it
  covers the band.
- The bare vertex :math:`\tfrac{1}{2}\Gamma` is a :math:`\delta(\tau)` and is
  applied separately. Only the susceptibility is fitted.
- The nodes are symmetric under :math:`\omega_n \to -\omega_n`, and the fit of
  the susceptibility is made symmetric as well (the uniform bosonic grid holds
  :math:`\nu = -N_\mathrm{mat}\pi T` without its partner). The Pauli
  projection is therefore as exact as on the uniform grid.
- ``gap_dynamic.npz`` and ``gap.dat`` hold the gap on the uniform grid. The
  gap contains a frequency-independent part from the bare vertex, which the IR
  basis does not contain; the expansion treats it as a separate term. The
  weights are those of the expanded gap.
- ``gap_dynamic.npz`` and ``eigenvalue.dat`` record ``matsubara_basis``, ``ir_tol``,
  ``ir_wmax``, ``ir_L`` and ``ir_keep_static_chi`` (whether the constant part of the fit was kept).

The IR basis reduces the memory and time of the vertex and of the eigenvalue
problem. It does not remove the error of a finite ``Nmat``, because the input
of both bases comes from the uniform grid. The eigenvalues of the two bases
have the same limit as ``Nmat`` grows. On the spin-mixing chain of the tests
(:math:`\beta = 2`, ``ir_wmax = 10``, ``ir_tol = 1e-8``) the limit of the
leading eigenvalue is about 0.048008. The error at ``Nmat`` = 64 was
:math:`6.9\times10^{-5}` on the uniform grid and :math:`1.2\times10^{-4}` in the
IR basis, and at ``Nmat`` = 512 :math:`1.1\times10^{-5}` and
:math:`1.5\times10^{-5}`. How closely the two bases agree at a finite ``Nmat``
depends on the model, on the bandwidth ``ir_wmax`` of the fit and on the
frequencies that the uniform grid leaves out. These numbers are not a general
accuracy bound; check the convergence in ``Nmat`` and ``ir_wmax`` for your model.

Initial gap
"""""""""""

The power iteration (``solver_mode = "iteration"``) starts by default from
``init_gap = "random"``: a fixed-seed random gap over every
:math:`(A, B, \mathbf{k}, \omega_n)`, projected onto the antisymmetric space,
so both frequency parities are present. A named form factor (``"cos"``,
``"p_x"``, ...) gives the static spin-orbital seed copied to every frequency.
That seed is purely even in frequency. If the kernel happens to conserve the
frequency parity (for example a centrosymmetric model without spin-orbit
coupling), a power iteration started there cannot reach an odd-frequency
leading state. Keep the random default unless you want to follow a specific
even-frequency state. The Arnoldi solver does not use ``init_gap``.

Outputs
"""""""

The file names are those of the dynamic solver: ``eigenvalue.dat``,
``gap.dat`` and ``gap_dynamic.npz``. The conventions are those of the static
spin-orbital solver (spin-block order, ``index_convention = spin_block``, no
``pairing_type``).

- ``eigenvalue.dat``: the first line is
  ``# Dynamic Eliashberg leading eigenvalue``. It is followed by
  ``# key = value`` lines: ``spin_orbital = true``, ``index_convention``, the
  gap layout, the definition of the weights, ``gap_spin_weights``,
  ``gap_frequency_parity_weights``, ``gap_spin_frequency_weights`` (the
  :math:`4 \times 2` table below), ``pauli_leakage``, ``chi0q_mode`` and, in
  flex mode, ``flex_vertex_backward_error_max``. Then come
  ``# eigenvalue_selection: LM`` (``LR`` with ``spectral_shift``,
  ``iteration`` for the power iteration, ``LR_retry`` and ``dense-LR`` as
  described below, ``null-operator`` for an exactly zero kernel,
  ``not-converged`` for a failed solve;
  a ``seed_eigenvector`` is only the start vector and does not change the
  label; earlier versions appended ``_seed_overlap`` to the label of a
  seeded run), the leading
  eigenvalue, and the table. The column layout is compatible with the table
  of the non-spin-orbital dynamic solver: the match column is the fifth
  column in both:

  .. code-block:: text

     # index  Re(eigenvalue)  Im(eigenvalue)  |eigenvalue|  match(1=fermion-antisymmetric)  w_psi  w_dx  w_dy  w_dz  w_even_w  w_odd_w

  ``w_psi`` ... ``w_dz`` are the spin weights of the static solver, summed
  over frequency as well:
  :math:`w_X = \sum_{n,\mathbf{k},a,b} |X_{ab}(\mathbf{k}, i\omega_n)|^2 / W`.
  ``w_even_w`` and ``w_odd_w`` are the weights
  :math:`\|\Delta^{(\pm)}\|^2 / \|\Delta\|^2` of the even and odd halves
  :math:`\Delta^{(\pm)} = [\Delta(i\omega_n) \pm \Delta(-i\omega_n)]/2`.
  On the antisymmetric space the momentum parity is minus the frequency
  parity, so these two sectors are the only ones.

- ``gap.dat``: the slice at :math:`n_0 = N_\mathrm{mat}/2` (the smallest
  positive :math:`\omega_n`). Its first line is the dynamic header
  ``# frequency=dynamic index=... iomega_n=... eigenvalue=... T=...``,
  followed by the spin-orbital comment lines of the static solver.

- ``gap_dynamic.npz``:

  .. list-table::
     :header-rows: 1
     :widths: 34 66

     * - key
       - content
     * - ``gap``
       - :math:`\Delta_{AB}(\mathbf{k}, i\omega_n)`, shape
         ``(2N, 2N, Nx, Ny, Nz, Nmat)``, spin-block order, normalized with a
         fixed global phase
     * - ``iomega``, ``T``, ``frequency``, ``eigenvalue``, ``axis_order``,
         ``normalization``, ``momentum_convention``
       - as in the non-spin-orbital dynamic solver (no ``pairing_type``)
     * - ``spin_orbital``, ``index_convention``, ``norb_phys``, ``kx``,
         ``ky``, ``kz``, ``spin_components``
       - as in the static ``gap.npz``
     * - ``matsubara_basis``, ``ir_tol``, ``ir_wmax``, ``ir_L``,
         ``ir_keep_static_chi``
       - only with ``matsubara_basis = "ir"``: the basis and its parameters
     * - ``gap_spin_weights``
       - ``(4,)``: the weights :math:`w_\psi, w_{d_x}, w_{d_y}, w_{d_z}`
     * - ``gap_spin_weights_w``
       - ``(Nmat, 4)``: the same weights per frequency, normalized by the
         same :math:`W`, so that the whole array sums to 1
     * - ``gap_frequency_parity_labels``, ``gap_frequency_parity_weights``
       - ``["even_w", "odd_w"]`` and their weights ``(2,)``
     * - ``gap_spin_frequency_weights``
       - ``(4, 2)``: the spin weights of the even and odd halves (sums to 1).
         In the SU(2) limit, :math:`(\psi, \text{even})` is the
         even-frequency singlet, :math:`(\mathbf{d}, \text{even})` the
         even-frequency triplet, and :math:`(\psi, \text{odd})` and
         :math:`(\mathbf{d}, \text{odd})` are the two odd-frequency states
     * - ``eigenvalues``, ``eigenvector_spin_weights``,
         ``eigenvector_frequency_parity_weights``, ``eigenvalue_match``
       - with an eigenvalue analysis: the eigenvalues and the per-eigenpair
         weights ``(n, 4)`` and ``(n, 2)``. The eigenvectors themselves are
         **not** stored, because each one is as large as ``gap``; only the
         leading one is written, as ``gap``
     * - ``eigenvalue_selection``, ``pauli_leakage``
       - as in ``eigenvalue.dat``
     * - ``rpa_past_pole``, ``rpa_pole_indicator_spinful``,
         ``rpa_pole_q_spinful``
       - only past the static RPA pole of the spinful channel
         (:math:`\max_{\mathbf{q}}\mathrm{eig}[-\chi_0(\mathbf{q}, 0)\Gamma]
         \ge 1`; with ``chi0q_mode = "flex"`` the values FLEX recorded in
         ``chiq``, compared with the archived bubble ``chi0q``; with
         ``"calc"`` the bare bubble); the run then logs one WARNING and
         ``eigenvalue.dat`` carries the same keys as ``# key = value``
         lines. The static spin-orbital run on FLEX archives writes them
         into its ``gap.npz`` and ``eigenvalue.dat`` too. :math:`\lambda`
         and ``eigen_converged`` are unchanged. See :ref:`bond_rpa_pole`

**Largest-magnitude selection.** Without ``spectral_shift`` the Arnoldi
solver selects the ``num_eigenvalues`` eigenvalues of largest magnitude. The
repulsive (negative) dynamic eigenvalues grow with ``Nmat`` and can fill that
set. As in the non-spin-orbital dynamic solver, when that set cannot contain
the largest real part (its largest real part is below its smallest
magnitude; in particular when its leading eigenvalue is negative), the
solver, seeded or not, re-solves once with ``spectral_shift = "auto"``
(largest real part), logs a WARNING, writes ``eigenvalue_selection:
LR_retry`` and a note in ``eigenvalue.dat``. Set ``spectral_shift`` to
a number (the WARNING prints the shift it used) to avoid the extra solve. When ``num_eigenvalues`` reaches the
dimension of the antisymmetric space minus one, the reduced operator is
diagonalized densely and the eigenvalues of largest real part are kept
(``eigenvalue_selection: dense-LR``, or ``LR`` with a ``spectral_shift``, and
``null-operator`` when that matrix is exactly zero). The power iteration follows
:ref:`sc_eigen_convergence` (``eigen_converged`` in ``eigenvalue.dat`` and
``gap_dynamic.npz``).

``pauli_leakage`` measures how far the kernel maps antisymmetric gaps out of
the antisymmetric space. It is the largest
:math:`\|\mathrm{sym}(K E c)\| / \|K E c\|` over three fixed random probes.
In both Matsubara bases it is at round-off level (about :math:`10^{-15}`), and a
WARNING is logged above :math:`10^{-8}`. The solve is restricted to the
antisymmetric space in either case.

.. _sc_spin_orbital_dynamic_memory:

Memory and time
"""""""""""""""

Every four-leg tensor (:math:`\chi`, :math:`\chi_0`, the vertex, its
:math:`(\mathbf{r}, \tau)` form and the pair bubble) holds
:math:`T_4 = 16\,(2N)^4 N_k N_\mathrm{mat}` bytes, 16 times the
non-spin-orbital tensor of the same :math:`N`. The solver frees each one as
soon as it is used, and transforms the vertex one orbital-pair slab at a
time, so that at most two such tensors are alive at once. The exception is
the internal bubble of ``chi0q_mode = "calc"``, which peaks at about
:math:`4.5\,T_4`. Before reading anything, the solver estimates the peak.
The estimate is the largest of the stages (input, vertex, transform, pair
bubble, solve), and the solve stage includes the ARPACK basis,
:math:`(\max(2k+1, 20) + 4)` vectors of half the gap length for
``num_eigenvalues`` :math:`= k`. The run is refused when the estimate exceeds
``[eliashberg] mem_limit_gb`` (default: 80 % of the available memory, the
smaller of the node's and the room under the job's cgroup memory limit, see
:ref:`sc_dynamic_memory_packing`; ``0`` disables the guard). With
``matsubara_basis = "ir"`` only the input is held at ``Nmat`` frequencies; the
vertex, the pair bubble and the solve scale with the number of nodes. The
table is for the uniform grid.

.. list-table::
   :header-rows: 1
   :widths: 40 15 15 15

   * - :math:`N`, grid, ``Nmat``
     - :math:`T_4`
     - estimate (flex)
     - estimate (calc)
   * - 2, :math:`32 \times 32`, 512
     - 2.0 GiB
     - 7.2 GiB
     - 10.0 GiB
   * - 3, :math:`32 \times 32`, 512
     - 10.1 GiB
     - 28.5 GiB
     - --

For the first row (``num_eigenvalues = 10``, ``chi0q_mode = "calc"``, a
10-core CPU, ``fft_workers = -1``) the whole run took 81 s, 68 s of them in
the Arnoldi solve, and the measured peak resident memory was 7.8 GiB against
the estimate of 10.0 GiB. Reduce ``Nmat`` or the k grid when the estimate is
too large.

GPU
"""

``gpu = true`` moves the vertex and the pair bubble to the device. The kernel
is the shared, backend-independent kernel of the dynamic solver; the basis
and the eigensolver stay on the host. The host and device kernel
applications are checked against each other to :math:`10^{-12}`, and the
leading eigenvalue is compared as well (this check requires CuPy). On an
A100 GPU the full-spectrum and Arnoldi solves with ``gpu = true`` agree with
``gpu = false`` to :math:`10^{-10}` in the eigenvalues, and the power-iteration
solve agrees within its converged residual; for a degenerate leading
eigenvalue the gaps are compared as subspaces
(``tests/test_sc_spin_orbital_gpu.py``).

Validation
""""""""""

- **Against exact diagonalization.** On the spin-mixing chain of the static
  validation, the production operator equals, to round-off, the kernel
  application whose pair susceptibility agrees with exact diagonalization at
  first and second order in the interaction.
- **SU(2) limit.** With spin-independent hopping and a rotation-invariant
  interaction, the spectrum on the antisymmetric space is every eigenvalue of
  the non-spin-orbital dynamic singlet kernel once and every eigenvalue of
  the triplet kernel three times, each in its combined-parity sector (which
  contains both frequency parities), and nothing else.
- **Static limit.** A frequency-independent :math:`\chi` reproduces the
  spectrum of the static spin-orbital solver (with ``g2_tail = false``),
  with frequency-independent gaps.
- **IR basis.** In the SU(2) limit the spectrum on the nodes is the one of the
  non-spin-orbital IR kernel, singlet once and triplet three times. With
  spin-orbit coupling the eigenvalues and the leading gap approach those of
  the uniform grid as ``Nmat`` grows.
- **Inputs.** ``"flex"`` reproduces the spectrum built directly from the
  stored archives, and ``"calc"`` the spectrum built from an independent
  bubble of the same Green function.

.. _sc_so_bond_dynamic:

Bond-resolved frequency-dependent pairing (``bond_channels`` with ``frequency = "dynamic"``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``[eliashberg] bond_channels = true`` with ``frequency = "dynamic"`` solves
the gap equation of :ref:`sc_spin_orbital_dynamic` with the bond channels of
:ref:`sc_so_bond_static`, so off-site rows (:math:`\mathbf{R} \neq 0`) are
treated exactly on their bonds at every Matsubara frequency. The pairing
vertex is, at every bosonic frequency,

.. math::

   V(\mathbf{q}, i\nu_m) = \tfrac{1}{4}\left(\Gamma_B + \Gamma_B^{P}\right)
   \;-\; \Gamma_B\,\chi_B(\mathbf{q}, i\nu_m)\,\Gamma_B ,

with the bond vertex :math:`\Gamma_B` and its exchanged form
:math:`\Gamma_B^{P}` of the static path, and the kernel is

.. math::

   \lambda\,\Delta_{AD}(\mathbf{k}, i\omega_n) = -\frac{T}{N_k}
   \sum_{\alpha\beta} e^{-i\mathbf{k}\cdot\mathbf{R}_\beta}
   \sum_{\mathbf{k}' n' BC}
   V_{\alpha\beta;ABCD}(\mathbf{k}-\mathbf{k}', i\omega_n - i\omega_{n'})\,
   e^{-i\mathbf{k}'\cdot\mathbf{R}_\alpha}\,F_{BC}(\mathbf{k}', i\omega_{n'}) ,

where :math:`F = G\,\Delta\,G^{T}` is the pair amplitude,
:math:`F_{BC}(k) = \sum_{B'C'} G_{BB'}(k)\,\Delta_{B'C'}(k)\,G_{CC'}(-k)`.
The gap is solved in the antisymmetric space
:math:`\Delta_{AB}(\mathbf{k}, i\omega_n) = -\Delta_{BA}(-\mathbf{k},
-i\omega_n)`, both frequency parities together, as on the on-site path.

**Where** :math:`\chi_B` **comes from.** ``chi0q_mode`` must be set:

- ``"flex"``: the dressed bond susceptibility of a spin-orbital FLEX run with
  bond channels, read from its bond archive (:ref:`flex_so_bond_archive`)
  together with the ``green.npz`` written beside it. This is the vertex of
  the converged FLEX solution. The FLEX run needs ``[mode.param]
  longitudinal_bond_channels = true`` and ``longitudinal_bond_output_full =
  true``, ``[file.output] green``, and the filling mode (``filling`` set, no
  ``mu``);
- ``"calc"``: the RPA ladder :math:`\chi_B = [1 + \bar\chi_B\Gamma_B]^{-1}
  \bar\chi_B` at every bosonic frequency, where :math:`\bar\chi_B` is the
  bond bubble of the band's Green function, or of the ``green.npz`` named by
  ``bond_green`` (the same file, with the same requirements, as on the static
  path: :ref:`sc_so_bond_green`). It is not a conserving FLEX result, and one
  WARNING says so::

     [eliashberg] bond_channels=true with chi0q_mode = "calc" is an RPA-ladder bond dressing, at every bosonic frequency, on the Green function <built from the Transfer (and Extern) input|read from bond_green = '<path>'>. It is NOT a conserving FLEX result, so absolute lambda values are not comparable with those of chi0q_mode = "flex".

.. code-block:: toml

   [mode]
   enable_spin_orbital = true

   [file.input]
   path_to_flex_output = "flex_output"

   [eliashberg]
   frequency     = "dynamic"
   bond_channels = true
   chi0q_mode    = "flex"        # or "calc"
   # flex_bond_archive = "longitudinal_bond.npz"   # the default
   solver_mode   = "eigenvalue"

Archive and Green function must be those of this run's state point: the same
``Nmat``, ``T``, ``filling``, band, interaction rows and bond channels. Any
difference is refused, naming the file and the quantity
(:ref:`sc_so_archive_checks`). An archive that records
``scf_converged = false``, or a FLEX run that ended past the static RPA pole
(``rpa_past_pole``), is accepted with one WARNING each.

Keys
""""

- ``flex_bond_archive`` (default ``"longitudinal_bond.npz"``): the archive of
  ``chi0q_mode = "flex"``. A relative name is joined to ``[file.input]
  path_to_flex_output`` (falling back to ``[file.output] path_to_output``); an
  absolute path is used as given.
- ``bond_green``, ``bond_coeff_tail`` (both for ``chi0q_mode = "calc"``),
  ``bond_max_shells``, ``so_bond_layout`` and ``bond_memory_cap_gb``: as on
  the static path. The layout (dense or :math:`S_z`-packed) is chosen by the
  same rule and changes the cost only: in either layout one problem is solved
  for the full gap, not one per :math:`S_z` sector.
- ``solver_mode``, ``num_eigenvalues``, ``spectral_shift``,
  ``seed_eigenvector`` and ``init_gap``: as in
  :ref:`sc_spin_orbital_dynamic`.

The pair propagator is the sum over the ``Nmat`` fermionic frequencies
without a tail correction: ``g2_tail`` belongs to the static path. Check the
convergence in ``Nmat``.

Keys that this path does not use (``chi0q_tensor``, ``flex_chi_s``,
``flex_chi_c``, ``flex_chiq``, ``flex_chi0q``, ``flex_green``,
``flex_sigma``, ``g2_tail``, ``mem_limit_gb``, ``fft_workers``; also
``bond_coeff_tail`` with ``"flex"`` and ``flex_bond_archive`` with ``"calc"``) are named in one WARNING, and
``gpu = true`` is ignored with a WARNING.

Refused, besides the combinations refused on the static bond path and by the
on-site dynamic solver:

- ``bond_green`` with ``chi0q_mode = "flex"`` (the Green function is the one
  written with the archive)::

     [mode] enable_spin_orbital = true (hwave_sc, issue #83): [eliashberg] bond_green with chi0q_mode = "flex" is not available: the Green function is the one recorded with the bond susceptibility archive (flex_bond_archive). Remove bond_green, or set chi0q_mode = "calc" to build the bond susceptibility from the Green function of bond_green.

- ``matsubara_basis = "ir"``: the bond-resolved kernel runs on the uniform
  grid;
- ``gpu_required = true``: the path runs on the CPU only.

``hwave_tsweep`` does not run this path (:ref:`sc_tsweep`): run FLEX and
``hwave_sc`` temperature by temperature.

Outputs
"""""""

``eigenvalue.dat``, ``gap.dat`` and ``gap_dynamic.npz`` have the format of
:ref:`sc_spin_orbital_dynamic`, including the weights and the selection of
the leading eigenvalue. ``gap_dynamic.npz`` records ``producer_stage =
"sc_so_bond_dynamic"``, ``fp_capability = "so_bond"``, the bond channels
(``delta_r``, ``reverse``, ``slot_convention``, ``max_shells``) and
``block_layout``. ``eigenvalue.dat`` adds these ``# key = value`` lines:

- ``bond_channels``, ``bond_n_channels``, ``bond_delta_r``,
  ``bond_max_shells``, ``so_bond_layout``, ``so_bond_layout_reason``,
  ``bond_memory_cap`` and ``approximation`` (``FLEX bond susceptibility``, or
  ``RPA-ladder bond dressing at every bosonic frequency``, followed by ``on a
  borrowed Green function`` with ``bond_green``);
- ``"flex"``: ``flex_bond_archive`` and ``flex_bond_archive_green``;
- ``"calc"``: ``bond_coeff_tail``, ``bond_coeff_tail_source`` and, with
  ``bond_green``, ``bond_green`` and ``bond_coeff_tail_applied``;
- with a Green function read from a file: ``bond_green_scf_converged`` when
  the file records it, and ``bond_green_leak`` when its :math:`S_z` leakage
  was measured.

With ``chi0q_mode = "calc"`` a run past the static RPA pole of the bond bubble
logs one WARNING, and ``eigenvalue.dat`` and ``gap_dynamic.npz`` carry the
``rpa_past_pole`` keys (:ref:`bond_rpa_pole`). With ``"flex"`` the archive holds no
bubble to check; when the FLEX run recorded that it ended past the pole, the
WARNING gives the recorded indicator, and the same two files carry it in the
same keys.

``hwave.results`` reads the gap (``read_pairing_gap``) and the eigenvalues
(``read_pairing_eigenvalues``); ``detect_kind`` classifies
``gap_dynamic.npz`` as ``sc_gap_dynamic`` with ``meta["bond"] = True``.

Memory
""""""

The vertex is held at all ``Nmat`` bosonic frequencies, so every large array
grows as :math:`N_\mathrm{mat} N_k`: with ``ND = B (2N)^2`` the vertex takes
``16 Nmat N_k ND^2`` bytes in the dense layout and about 3/8 of that packed,
and the kernel a copy of the same size plus its work arrays. The run is
admitted once, before any bond array is allocated, against
``bond_memory_cap_gb`` (see :ref:`sc_so_bond_memory` for the default cap); a
run over the cap is refused with the table of the estimate. With ``chi0q_mode
= "flex"``, an archive in the ``"npz"`` layout adds one copy of the largest
susceptibility block to the susceptibility stage of the estimate, which a
``"sidecar"`` archive does not. If the refusal shows that stage as the peak,
set ``longitudinal_bond_output_layout = "sidecar"`` in the FLEX run (when the
key is not set, FLEX itself chooses ``"sidecar"`` for a large archive). Estimated peaks,
for ``chi0q_mode = "calc"``, ``num_eigenvalues = 10`` and :math:`B = 5`
channels (nearest neighbours of the square lattice):

.. list-table::
   :header-rows: 1
   :widths: 40 20 20 20

   * - :math:`N`, grid, ``Nmat``
     - vertex (dense)
     - peak (dense)
     - peak (packed)
   * - 1, :math:`16 \times 16`, 128
     - 0.2 GiB
     - 0.8 GiB
     - 0.5 GiB
   * - 1, :math:`32 \times 32`, 256
     - 1.6 GiB
     - 6.3 GiB
     - 3.7 GiB
   * - 2, :math:`16 \times 16`, 128
     - 3.1 GiB
     - 9.5 GiB
     - 4.4 GiB
   * - 2, :math:`32 \times 32`, 256
     - 25 GiB
     - 76 GiB
     - 35 GiB

Validation
""""""""""

The operator is compared with the solvers it reduces to
(``tests/test_so_bond_dynamic.py``):

- **SU(2) limit.** On the output of a spin-rotation invariant FLEX run with
  off-site interactions the spectrum is every eigenvalue of the
  non-spin-orbital dynamic bond solver, each singlet eigenvalue once and
  each triplet eigenvalue three times.
- **On-site interactions** (:math:`B = 1`): the operator of the on-site
  dynamic solver, to round-off.
- **Frequency-independent vertex**: the static bond kernel, to round-off.
- **Layouts**: packed equals dense, to round-off.
- **Archive**: the susceptibility read from a FLEX archive gives the same
  operator as the ladder of the bubble of its companion Green function, to
  :math:`10^{-9}`.

There is no exact-diagonalization test of this path by itself: the bond
vertex is tested on the static path, and the frequency structure on the
on-site dynamic path.

Tips
----------------------------

- For large systems, set ``chi0q_mode = "calc"`` to compute
  :math:`\chi_0(\mathbf{q})` internally and avoid loading
  a large file.
- The ``"arnoldi"`` eigenvalue method is fastest for finding
  a few leading eigenvalues. For degenerate eigenvalues,
  ``"subspace"`` (static runs without spin-orbital mode only) may be more
  robust, but it only affects the eigenvalue table: the reported leader comes from an Arnoldi solve,
  and for a kernel that does not commute with parity so does the table
  (see :ref:`sc_eigen_convergence`).
- Different ``init_gap`` symmetries can be used to target
  specific pairing channels in iteration mode.
  The eigenvalue mode finds all leading symmetries automatically.
- The ``pairing_type = "triplet"`` option analyzes triplet
  pairing instabilities using the appropriate vertex.
