.. highlight:: none

.. _subsec:chiq_rpa:

chiq and chi0q
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The susceptibility matrix and the irreducible susceptibility matrix are exported
in NumPy zip (npz) format.
Using the string (referred to as *chiq_str*) specified by the keyword ``chiq`` or ``chi0q``
in ``file.output`` section in the parameter file,
the filename is chosen as *chiq_str*\ ``.npz``.

The file contains several arrays bound to the following keys:

- ``chiq`` or ``chi0q``:

  The susceptibility matrix or the irreducible susceptibility matrix. Their data layout is described in the following sections.

- ``momentum_convention``:

  The Fourier-sign provenance marker, ``"e_plus_ikR"`` (as of version 2.0): the
  momentum labels follow :math:`M(k) = \sum_R M(R) e^{+ikR}`. Loaders
  reject files recording a different value; files written before this
  field existed are accepted only when their content is elementwise even
  under :math:`q \to -q` (for which the two conventions coincide).

- ``freq_index``:

  The value or the range of Matsubara frequency is specified by ``matsubara_frequency`` parameter. The array bound to ``freq_index`` relates the index of the output data and the label of the actual Matsubara frequency. By default an RPA run stores only the zero frequency, so the frequency axis has length 1 and ``freq_index`` is ``[Nmat/2]``. The file stores ``Nmat`` as ``nmat``.

- ``wavevector_unit`` and ``wavevector_index``:

  These arrays refer to the information of the wave number vectors. See :ref:`Output files of UHFk <Subsec:eigen_uhfk.dat>` for details.

  When reusing ``chi0q`` with ``chi0q_init`` or ``hwave_sc``, keep the
  original momentum grid and row order. If present, ``wavevector_index``
  must list the current FFT grid in C order (last axis fastest), modulo
  each grid dimension. For a sublattice use the grid **after** folding.
  For example, a :math:`32 \times 32` grid and a :math:`64 \times 16`
  grid have the same number of points but different momenta. Regenerate
  the file after changing the grid. With older files that lack the index
  the solver cannot check the row order.

- ``index_convention``:

  A string marker (always ``"spin_block"``) recording that the spin-orbital axes are ordered as spin*norb+orb (spin-block), distinct from UHFk's interleaved 2*orb+spin output. A ``chi0q`` file lacking this marker (for example a file written by 1.0.x) is rejected when reloaded in spin-orbital mode. The order of the axes itself is the same as in 1.0.x; what changed is the order of the indices in the Transfer file (see :ref:`the migration of RPA spin-orbital input <rpa_so_index_migration>`).

- ``spin_orbital``:

  A boolean marker ``spin_orbital = True``, written ONLY by a run with ``enable_spin_orbital = true``; a non-spin-orbital run does not write the key, so its archive has the same members as before the marker existed. A spin-orbital run that reads its chi0q (``chi0q_init``, or a chi0q passed on in memory) propagates the marker instead of asserting it: it writes ``spin_orbital = True`` only if that chi0q carries ``spin_orbital = True``. With an unmarked chi0q the run proceeds but writes no marker (an INFO line says so). With ``spin_orbital = False`` or a malformed marker it stops with an error before solving. The ``index_convention`` marker is written by every run, so it cannot distinguish a spin-orbital file from a non-spin-orbital one whose orbital count happens to match (:math:`2N` orbitals versus :math:`N` orbitals with spin). ``hwave_sc`` in spin-orbital mode with ``chi0q_mode = "load"`` requires ``spin_orbital = True`` and refuses a file without it. Files written before this marker existed lack it and must be regenerated for that use. Conversely, ``hwave_sc`` without ``enable_spin_orbital`` refuses a file carrying ``spin_orbital = True`` (or a malformed marker) before any work; enable ``[mode] enable_spin_orbital`` or regenerate the file with a non-spin-orbital run.

- ``coeff_tail``:

  The value of the ``coeff_tail`` parameter (Matsubara high-frequency tail correction) used when the susceptibility was computed. The tail correction changes :math:`\chi_0(\mathbf{q})` at :math:`O(1)` for moderate ``Nmat``, so runs that consume this file (e.g. ``hwave_sc``) warn when their own ``coeff_tail`` setting differs from the recorded value. When a pre-computed ``chi0q_init`` file is passed through, the input file's value is re-saved. The key is omitted when the producing run did not record one (older versions) and for FLEX output on the IR Matsubara basis (``matsubara_basis = "ir"``, including densified output), where the uniform-grid tail correction does not apply.

- ``tail_endpoint``:

  The string ``"branch_mean_v1"``, written beside ``coeff_tail``. It records how the tail correction treats the equal-time point. A file with a non-zero ``coeff_tail`` and without this marker was written before that treatment was corrected; it is refused as ``chi0q_init`` and by ``hwave_sc``.

- ``spin_resolved``:

  A boolean marker ``spin_resolved = True``, written by a run on a ``Transfer`` file in the 9-column format (see :ref:`Interaction definition files <Ch:HowToWannier90_rpa>`). In RPA mode the format of the file decides, whatever its values are; FLEX treats a 9-column file whose values do not depend on the spin like a 7-column one, and writes no marker. A run that reads ``chi0q_init`` writes the marker only if that file has it. A run on a 9-column file accepts only a marked ``chi0q_init``, and other runs refuse a marked one.

- ``fingerprint_version``, ``producer_*``, ``fp_*``, ``prov_*``, ``state_*``:

  Written only with ``enable_spin_orbital = true``: the record of the input and of the state point with which ``hwave_sc`` checks that a file belongs to its own input. See :ref:`sc_so_archive_checks`.

- ``block_layout``:

  Written only by the spin-orbital FLEX with bond channels (``[mode]
  enable_spin_orbital = true`` with ``[mode.param]
  longitudinal_bond_channels = true``): the layout of the solve,
  ``"dense"`` or ``"sz_packed"`` (a 0-d string). The arrays have the dense
  on-site shape in both cases, and the spin-orbital readers refuse a file
  of that path without it (see :ref:`flex_so_bond_tutorial`). The non-bond
  ``hwave_sc`` loaders (``chi0q_mode = "load"`` and ``"flex"``) refuse an
  archive that carries it. Other runs do not write the key.

When the sublattice is considered, the indices of the wave numbers and the orbitals are
regarded as those of the sublattice.

The output file of ``chi0q`` can be used as a pre-calculated input of the irreducible
susceptibility by specifying the file to ``chi0q_init`` in ``file.input`` section.


.. _rpa_chiq_provenance:

Scheme provenance
^^^^^^^^^^^^^^^^^

Every ``chiq``/``chi0q`` file written by RPA and FLEX (2.0 and later) carries three plain-string fields, loaded as 0-d arrays (use ``.item()``):

- ``calc_scheme``: the scheme the file was computed with (``reduced`` | ``general``).
- ``calc_scheme_requested``: the value in the input (``auto`` | ``reduced`` | ``general``).
- ``scheme_resolution``: how it was decided. Closed vocabulary (changing it is an output-format change): ``explicit``, ``auto:ring_ladder``, ``auto:general_only``, ``auto:no_discarded_content``, ``auto:exact:diagonal_transfer``, ``auto:exact:folded_diagonal``, ``auto:mixed:transfer``, ``auto:mixed:extern``, ``auto:mixed:trans_mod``, ``auto:mixed:green_init``, ``auto:flex_forcing``.

Files written by 1.0.x lack these fields; readers do not require them.

A FLEX run with ``calc_scheme = "general"`` writes two further fields into
every archive it produces (``chi0q.npz``, ``chiq.npz``, ``chiq_s.npz``,
``chiq_c.npz``, ``sigma.npz``, ``green.npz`` and the dedicated bond
archive; IR-native and densified variants alike):

- ``flex_second_order``: the second-order kernel of the effective
  interaction the run used (always ``local``; archives of earlier
  development versions may carry the retired ``takimoto``), stored as a 0-d
  ``<U8`` string array (use ``str(...)`` or ``.item()``). See
  ``flex_second_order`` in the ``[mode.param]`` section of the
  configuration reference and :ref:`flex_second_order_kernel`.
- ``flex_second_order_schema``: the schema version of that record,
  currently ``1`` (0-d ``int64``).

Both fields are ABSENT from ``calc_scheme = "reduced"`` archives, from RPA
archives, and from any archive written before this key was introduced
(development versions before 2.0.0). A missing field is
never an error: every H-wave reader accepts such a file. When the initial
self-energy given by ``sigma_init`` (the seed) records the retired
``takimoto`` kernel, the seed is still accepted (if it passes the usual
seed checks it is the initial value only, and every iteration uses
``local``), and the solver
logs one warning at WARNING level saying so (and one message at INFO level
when the seed carries no record at all); scripts
that compare the member list of an archive strictly (the ``files``
attribute of the object returned by ``numpy.load``) must allow the two
additional names.

**The static RPA pole of an on-site FLEX run.** When the final iterate of a
FLEX run without bond channels is past the static RPA pole, and only then,
its dressed-susceptibility archives (``chiq_s.npz``, ``chiq_c.npz`` and the
combined ``chiq.npz``; a spin-orbital run writes ``chiq.npz`` only with
``[file.output] chiq``) also carry ``rpa_past_pole`` (0-d ``bool`` True),
``rpa_pole_indicator_<channel>`` (0-d ``float64``) and
``rpa_pole_q_<channel>`` (``float64`` ``(3,)``), with ``<channel>`` ``spin``
and ``charge``, or ``spinful``. ``chi0q.npz``, ``green.npz`` and
``sigma.npz`` never carry them. See :ref:`bond_rpa_pole`.

.. _rpa_chiq_pair_space:

Compact pair-space layout (general FLEX)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A general-scheme FLEX run that solves on the same-site pair space
(``[mode.param] flex_pair_space``, see :ref:`flex_pair_space`) writes
``chi0q.npz``, ``chiq_s.npz``, ``chiq_c.npz`` and the combined ``chiq.npz``
in a compact layout, unless ``[file.output] chi_full = true``.

.. warning::

   Multi-site and folded general FLEX runs write these 4-axis compact
   archives by default. A script that tells the general layout from the
   reduced one by ``ndim == 6`` does **not** fail on them (both are 4-axis)
   but silently sums the wrong elements: test ``chi_orbital_layout ==
   "pairs"`` instead. Remedies: ``[file.output] chi_full = true`` (the
   FLEX iterations do not change; the full susceptibilities are rebuilt for
   the output, at the cost of one full :math:`\chi_0` and the full-size
   memory, and a dynamic ``hwave_sc`` run that reads them needs the memory
   of the full layout),
   ``hwave.results``
   (``read_spin_charge``), or the density-block extraction from
   ``pair_index`` shown in :ref:`flex_pair_space`. For folded runs read
   into ``hwave_sc``, a full archive without ``orbital_site`` is treated
   differently from a compact one (:ref:`sc_pair_space_archives`).

The arrays
``chi0q``, ``chiq_s`` and ``chiq_c`` then hold only the block of the
same-site pairs :math:`P`, shape ``(nmat, nvol, n, n)`` with
:math:`n = |P|`, in place of ``(nmat, nvol, norb, norb, norb, norb)``. The
archive carries these members:

- ``chi_orbital_layout``: ``"pairs"`` (in place of ``"acbd"``).
- ``pair_index``: ``int64`` array ``(n, 2)``. Row ``i`` is the orbital pair
  ``(a, a')`` of row and column ``i`` of the block, in ascending order of
  ``a * norb + a'``: element ``[l, q, i, j]`` is the element
  ``[l, q, a, a', b, b']`` of the full layout with
  ``(a, a') = pair_index[i]`` and ``(b, b') = pair_index[j]``.
- ``pair_site_labels``: ``int64`` array ``(norb,)``, the site label of each
  (folded) orbital that defined :math:`P`; :math:`P` is every pair of
  orbitals with equal labels. For a folded run the label of the folded
  orbital ``r * norb_orig + a`` is ``r * nsite + orbital_site[a]``, with
  ``nsite = max(orbital_site) + 1`` (``nsite = 1`` and label ``r`` when
  the key is absent).
- ``norb``: ``int64`` scalar, the number of (folded) orbitals.
- ``pair_space_version``: ``int64`` scalar, currently ``1``.

For an IR-native archive (``matsubara_basis = "ir"`` with
``write_densified = false``) the leading axis is the number of bosonic IR
nodes, as for the full layout.

All other members (frequencies, wave vectors, ``chi_convention``, the
provenance fields and, past the pole, the ``rpa_pole_*`` fields) are
unchanged. The susceptibility outside :math:`P \times P` is not zero; it is
not computed, so the block must not be padded with zeros. ``[file.output]
chi_full = true`` writes the full layout instead. ``hwave_sc`` and
``hwave.results`` read both layouts; the RPA solver refuses a compact
``chi0q_init``. Earlier H-wave versions stop on the unknown layout or on the
array shape.


Data format of chi0q
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The data format of ``chi0q`` written by RPA depends on the one-body term and on the value of
``mode.calc_scheme``. When the one-body term is given without a spin index, the presence of the
``Extern`` file selects between the first two cases below. When it carries a spin index
(``enable_spin_orbital = true``, a ``Transfer`` file in the 9-column format, ``trans_mod``
or ``green_init``), the case is judged from the matrix
:math:`H_{\tilde\alpha\tilde\beta}(k)`, the external field included, not from the input keys;
spin-mixing elements and differences between the spins smaller than :math:`10^{-8}\,T` count as zero. The files of FLEX are described
at the end of this section.

- "spin-free" case:

  There is no spin index and no ``Extern`` file, or :math:`H_{\tilde\alpha\tilde\beta}(k)` is diagonal in the spin and equal for both spins. The spin-independent irreducible susceptibility matrix is exported.
  
  - When ``calc_scheme = general``, the array format takes the form of ``ndarray(l,q,a,ap,b,bp)`` (the full layout) whose indices are given as follows. A general FLEX run on the same-site pair space writes the compact ``ndarray(l,q,i,j)`` with ``chi_orbital_layout = "pairs"`` instead, unless ``chi_full = true`` (see :ref:`rpa_chiq_pair_space`):

    - ``l``: label of Matsubara frequency. The map from the label to the index is provided by the aforementioned array ``freq_index``.

    - ``q``: linearized index of wave-number indices :math:`[ q_x\ q_y\ q_z ]`, where :math:`q = q_z + N_z\cdot(q_y + N_y\cdot q_x)`.

    - ``a``, ``ap``, ``b``, ``bp``: indices of the orbitals not including spin degree of freedom. They correspond to :math:`\alpha`, :math:`\alpha^\prime`, :math:`\beta`, :math:`\beta^\prime`. 

  - When ``calc_scheme = reduced``, the array format takes the form of ``ndarray(l,q,a,b)`` whose indices are same as the above.

- "spin-diagonal" case:

  There is no spin index and an ``Extern`` file is given (also with ``coeff_extern = 0``), or :math:`H_{\tilde\alpha\tilde\beta}(k)` is diagonal in the spin and differs between the spins. The spin-up and spin-down components of the irreducible susceptibility matrix are exported.

  - When ``calc_scheme = general``, the array format takes the form of ``ndarray(s,l,q,a,ap,b,bp)``, where ``s = 0`` denotes spin-up component and ``s = 1`` does spin-down component. The other indices are same as the above.

  - When ``calc_scheme = reduced``, the array format takes the form of ``ndarray(s,l,q,a,b)``. The indices are same as above.

- "spinful" case:

  The one-body term carries a spin index and :math:`H_{\tilde\alpha\tilde\beta}(k)` mixes the spins. The irreducible susceptibility matrix with the generalized orbital indices is exported.

  - When ``calc_scheme = general``, the array format takes the form of ``ndarray(l,q,a,ap,b,bp)``, where ``a``, ``ap``, ``b``, and ``bp`` corresponding to the generalized orbital indices including spin degree of freedom denoted by :math:`\tilde\alpha`, :math:`\tilde\alpha^\prime`, :math:`\tilde\beta`, and :math:`\tilde\beta^\prime`, respectively.

  - When ``calc_scheme = reduced``, the array format takes the form of ``ndarray(l,q,a,b)``, where ``a`` and ``b`` corresponding to the generalized orbital indices :math:`\tilde\alpha` and :math:`\tilde\beta`, respectively.

The files of a FLEX run differ from the above in the following points (see also
*Output file format* in :ref:`the FLEX tutorial <flex_sigma_npz>` and :ref:`flex_so_output_files`):

- the frequency axis covers all ``Nmat`` bosonic frequencies by default;

- without ``enable_spin_orbital`` and without a spin-dependent ``Transfer`` file in the 9-column format
  (``reduced`` runs with an ``Extern`` file included), ``chi0q`` has the form ``ndarray(l,q,a,ap,b,bp)`` over the
  orbitals (``general``, or the compact layout of :ref:`rpa_chiq_pair_space`) or ``ndarray(l,q,a,b)`` over the generalized orbital indices
  :math:`\tilde\alpha` including the spin (``reduced``);

- in the same case, the dressed susceptibilities are ``chiq_s`` (spin) and
  ``chiq_c`` (charge), of the same shape as ``chi0q``. They are written to ``chiq_s.npz`` and
  ``chiq_c.npz``, and the file of the keyword ``chiq`` holds both of them; there is no array ``chiq``;

- with ``enable_spin_orbital`` (also for a Hamiltonian that conserves the spin), and with a ``Transfer``
  file in the 9-column format whose values depend on the spin, ``chi0q`` has the "spinful" form and the
  file of the keyword ``chiq`` holds one array ``chiq`` of the same shape. ``chiq_s`` and ``chiq_c`` are not written;

- a run without iterations (``IterationMax = 0``) writes no susceptibility files.


Data format of chiq
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The data format of ``chiq`` written by RPA takes the following form depending on the value of ``calc_scheme`` parameter:

- When ``calc_scheme = general``, the array format takes the form of ``ndarray(l,q,a,ap,b,bp)``, where ``a``, ``ap``, ``b``, and ``bp`` correspond to the generalized orbital indices including spin degree of freedom denoted by :math:`\tilde\alpha`, :math:`\tilde\alpha^\prime`, :math:`\tilde\beta`, and :math:`\tilde\beta^\prime`, respectively. This is the full layout (``chi_orbital_layout = "acbd"`` in FLEX archives); a general FLEX run on the same-site pair space writes the compact ``ndarray(l,q,i,j)`` with ``chi_orbital_layout = "pairs"`` instead, unless ``chi_full = true`` (see :ref:`rpa_chiq_pair_space`).

- When ``calc_scheme = reduced``, the array format takes the form of ``ndarray(l,q,a,b)``, where ``a`` and ``b`` correspond to the generalized orbital indices :math:`\tilde\alpha` and :math:`\tilde\beta`, respectively.

``chiq`` holds the longitudinal (ring) susceptibility. Under ``calc_scheme = general`` it has slots in which a pair of indices is spin-off-diagonal; ``reduced`` stores density-pair components only and has no such slots. When the input of the one-body term carries no spin index (and no ``trans_mod`` or ``green_init`` mixes the spins), these slots are **not computed** -- only the same-spin slots are built, leaving the rest identically zero. Do not read those zeros as a computed transverse response. When the one-body term is declared with a spin index (``enable_spin_orbital``, or a ``Transfer`` file in the 9-column format), they are computed whether or not the Hamiltonian mixes the spins; the one exception is a spin-diagonal bubble supplied through ``chi0q_init``, for which they stay zero and a warning is logged. The array to use for the transverse susceptibility is ``chiq_pm``. See :ref:`Algorithm<rpa_which_array>` for how to obtain the transverse channel.

.. admonition:: Migrating from ``calc_scheme = "squashed"`` (removed in 2.0)
   :class: note

   ``squashed`` computed the same susceptibility as ``reduced`` at several
   times the cost; the slots of its 8-axis output in which a pair of spin
   indices differed were structurally zero. Configurations now fail with an
   error at start-up; use ``calc_scheme = "reduced"``.

   Analysis scripts reading a legacy 8-axis file can convert it::

       chiq8 = data["chiq"]           # (l, q, s1, s2, a, s3, s4, b)
       l, q, _, _, norb, _, _, _ = chiq8.shape
       nd = 2 * norb
       chiq4 = np.zeros(chiq8.shape[:2] + (nd, nd), dtype=chiq8.dtype)
       for s1 in (0, 1):
           for s3 in (0, 1):
               chiq4[:, :, s1*norb:(s1+1)*norb, s3*norb:(s3+1)*norb] = \
                   chiq8[:, :, s1, s1, :, s3, s3, :]

   Only the pair-diagonal slots (``s1 == s2``, ``s3 == s4``) carry data;
   every other slot of the 8-axis array is exactly zero. Susceptibility
   files produced by older ``squashed`` runs remain loadable as
   ``chi0q_init`` under ``reduced``, subject to the same provenance
   validation as any legacy file (e.g. the momentum-convention marker):
   the two schemes always shared one bubble representation.

When ``calc_type = ring+ladder``, the ``chiq`` file additionally contains the array ``chiq_pm``, which holds the transverse susceptibility :math:`\chi_{+-}(q)`. Its layout is ``ndarray(l,q,a,ap,b,bp)`` where ``a``, ``ap``, ``b``, ``bp`` are **orbital** indices :math:`\alpha`, :math:`\gamma`, :math:`\beta`, :math:`\delta` that do *not* include the spin degree of freedom -- the spin structure is fixed by the :math:`+-` labels. It is therefore smaller than ``chiq``, whose corresponding axes run over the generalized (spin-orbital) indices. The longitudinal ``chiq`` is unaffected by the presence of the ladder: on identical input it is bit-identical to the ``calc_type = ring`` result.

When ``transverse_bond_channels = true`` (``calc_type = "ring+ladder"``), the
``chiq`` file contains the bond-resolved static transverse susceptibility
instead of ``chiq_pm``. With :math:`B` bond channels (channel 0 is the on-site
one, and :math:`\pm R` count separately):

- ``chiq_pm_bond_static``: complex ``ndarray(q, I, J)`` with the index
  :math:`I = m\, n_{\rm orb}^2 + a\, n_{\rm orb} + b` of the channel :math:`m` and
  the orbitals (``transverse_bond_index_order`` records this rule as a string).
- ``chiq_pm_static``: its :math:`(m = 0, m' = 0)` block, complex
  ``ndarray(q, a, ap, b, bp)``.
- ``transverse_bond_delta_r`` (integer ``(B, 3)``, the displacements),
  ``transverse_bond_reverse`` (integer ``(B,)``, the channel of :math:`-R`),
  ``transverse_bond_max_shells`` (integer, ``-1`` when unset),
  ``transverse_spatial_shape``, ``transverse_q_convention``,
  ``transverse_spin_mode``, ``transverse_normalization``,
  ``transverse_output_kind`` (``"bond_static"``) and
  ``transverse_bond_schema_version`` (``2``).

When ``longitudinal_bond_channels = true`` (experimental, ``calc_type = "ring"``,
see :ref:`rpa_longitudinal_bond`), the ``chiq`` file additionally contains the
bond-resolved longitudinal objects, all under the ``longitudinal_bond_`` prefix.
The ``chiq`` array inside the file is NOT overwritten: it keeps the standard
(Hartree-only) ring result; the exchange-corrected static susceptibilities live
exclusively under the new keys. With :math:`B` bond channels (channel 0 is the
on-site :math:`R = 0`), :math:`n_d = n_{\rm orb}^2` and :math:`N_D = B\, n_d`:

- ``longitudinal_bond_chi_s``, ``longitudinal_bond_chi_c``: the dressed static
  spin and charge susceptibilities, complex ``ndarray(q, I, J)`` with the
  bond-major indices :math:`I = m\, n_d + l_1 n_{\rm orb} + l_2` and
  :math:`J = m'\, n_d + l_3 n_{\rm orb} + l_4` (``longitudinal_bond_index_order``
  records this rule as a string).
- ``longitudinal_bond_chiq_s_static``, ``longitudinal_bond_chiq_c_static``: their
  :math:`(m = 0, m' = 0)` blocks, complex ``ndarray(q, a, b, c, d)`` over orbital
  indices -- the static spin/charge channels of the standard ring with the
  off-site exchange crossing included.
- ``longitudinal_bond_delta_r`` (integer ``(B, 3)`` displacements, channel 0
  first), ``longitudinal_bond_reverse`` (integer ``(B,)``, the channel of
  :math:`-R`), ``longitudinal_bond_spatial_shape`` (integer ``(3,)``, the
  ``CellShape``), ``longitudinal_bond_q_convention`` (string:
  ``q = 2*pi*(n_x/N_x, n_y/N_y, n_z/N_z), C-order flattened``),
  ``longitudinal_bond_spin_mode`` (string, ``spin-free``),
  ``longitudinal_bond_normalization`` (string: ``chi_bar = -(T/N) sum_k G G,
  per site``), ``longitudinal_bond_types`` (string array,
  ``CoulombInter, Hund, Ising`` -- the types whose bond blocks the channel
  builds, declared or not; an undeclared type contributes zero blocks --
  followed by ``Exchange`` in RPA mode when an off-site Exchange is
  declared),
  ``longitudinal_bond_max_shells`` (integer, ``-1`` when unset),
  ``longitudinal_bond_cond_min_s`` / ``longitudinal_bond_cond_min_c`` (float:
  the smallest conditioning score of the spin / charge RPA denominator over
  :math:`q`; the run is refused when it reaches the instability floor; with
  ``longitudinal_bond_guard_freqs = "static"`` these report the minimum over
  the zero-frequency slice only) and ``longitudinal_bond_schema`` (integer,
  ``2``; ``1`` before the bond-placement correction of issue #232, under
  which channel ``m`` carried the rows declared at ``+delta_r[m]`` instead
  of ``-delta_r[m]``; the keys and array shapes are the same, and no H-wave
  reader checks this stamp -- it is there for external post-processing).

In ``mode = "FLEX"`` with ``longitudinal_bond_channels = true`` (the
Hartree-Fock FLEX of :ref:`flex_bond_hf`) the same sixteen keys describe the
LAST self-consistent map (``longitudinal_bond_source = "last_map"``) and are
written into the combined ``chiq`` file when ``[file.output] chiq`` is set,
otherwise into the ``chiq_s`` file (which always exists; the charge-channel
static keys are then found in ``chiq_s.npz`` -- an INFO line says so). The
archive additionally carries ``longitudinal_bond_guard_freqs`` (string:
``"all"`` or ``"static"``, the frequency coverage of the bond dressing's
conditioning guard), ``longitudinal_bond_cond_tol`` (float: the
conditioning floor that guard compared ``longitudinal_bond_cond_min_s`` /
``_c`` against, ``[mode.param] longitudinal_bond_cond_tol``),
``longitudinal_bond_device`` (string: ``"cupy"`` or
``"numpy"``, the backend that ran the bond solve),
``longitudinal_bond_nb`` (integer, the frequency batch actually used),
``longitudinal_bond_guard_method`` (string: ``"svd"`` or ``"interval"``,
how the conditioning guard scored its blocks -- ``"svd"`` decomposes every
guarded block on the host, ``"interval"`` bounds every block's
conditioning on the device and decomposes exactly only the blocks that
can attain the minimum, with outputs identical to ``"svd"``; the GPU
default is ``"interval"``, the CPU one ``"svd"``),
``longitudinal_bond_guard_exact_blocks_total`` (integer, the running total
of blocks decomposed exactly over the whole solve),
``longitudinal_bond_guard_exact_blocks_max`` (integer, the largest such
count reached in any one iteration) and
``longitudinal_bond_guard_blocks_per_iteration`` (integer, the number of
blocks the guard covers in one iteration -- the denominator the previous
two counts are measured against). When the final map is past the static
RPA pole, and only then, it also carries ``longitudinal_bond_rpa_past_pole``
(``True``), ``longitudinal_bond_rpa_pole_indicator_spin`` /
``_charge`` (float) and ``longitudinal_bond_rpa_pole_q_spin`` / ``_charge``
(float ``(3,)``, in units of the reciprocal lattice vectors); see
:ref:`bond_rpa_pole`. The
ordinary ``chi0q``, ``chiq_s`` and ``chiq_c`` arrays of such a run are the
:math:`(m = 0, m' = 0)` blocks of the bond-resolved objects at every bosonic
frequency. Every archive of a run with ``flex_hartree_fock = true`` (``chi0q``,
``chiq_s``, ``chiq_c``, ``chiq``, ``sigma`` and ``green``) -- which includes
every run with ``longitudinal_bond_channels = true``, since the bond gate
requires the Hartree-Fock term -- also carries the
provenance block ``scf_converged``, ``scf_iterations``, ``map_iteration``,
``state_iteration``, ``scf_sigma_residual``, ``scf_green_residual``,
``scf_component_residual``, ``payload_kind`` (``"last_map"`` for the
susceptibilities, ``"final_state"`` for ``sigma`` / ``green``),
``hf_density_error`` (the density-closure error of the state the payload
describes, with ``hf_density_source``), ``density_target_enforced``,
``flex_guard_policy`` (string: ``"refuse"`` or ``"warn"``, the policy
``[mode.param] flex_guard_policy`` requested) and
``flex_guard_violations`` (integer: how many guard-violation EVENTS the run
was allowed to pass under ``"warn"`` -- one per iteration for the
equal-time density check and one per offending (channel, bosonic frequency,
q-point) finding of the bond guard, so a single iteration can contribute
several; ``0`` when no violation occurred, and always ``0`` under
``"refuse"``, which ends the run at the first one).
With ``longitudinal_bond_output_full = true`` the dedicated archive
(``[file.output] longitudinal_bond``, default ``longitudinal_bond.npz``)
holds ``bond_archive_schema`` (``3``; ``2`` before the bond-placement
correction of issue #232, ``1`` before the bond-resolved dynamic Eliashberg
pairing solver below was added; see the note at the end of this paragraph),
the full dynamic ``chi_s_w`` and ``chi_c_w`` (``ndarray(l, q, I,
J)``, ``freq_axis = "bosonic l -> 2l - nmat"``), the instantaneous bond
vertices ``S_bond`` and ``C_bond`` (complex ``ndarray(nvol, ND, ND)``, the
same bond-major layout as ``chi_s_w`` / ``chi_c_w``) and ``norb``, ``beta``,
``T``, ``nmat``, ``cell_shape``, the momentum-convention markers,
``index_order``, ``delta_r``, ``reverse``, ``types``, the sixteen static
keys, the ``longitudinal_bond_guard_freqs`` /
``longitudinal_bond_cond_tol`` / ``longitudinal_bond_device``
/ ``longitudinal_bond_nb`` / ``longitudinal_bond_guard_method`` /
``longitudinal_bond_guard_exact_blocks_total`` /
``longitudinal_bond_guard_exact_blocks_max`` /
``longitudinal_bond_guard_blocks_per_iteration`` members and the
provenance block; nothing else
duplicates these arrays. ``S_bond`` and ``C_bond`` are the input the
bond-resolved dynamic Eliashberg pairing solver needs in addition to
``chi_s_w`` / ``chi_c_w`` (see below); an archive written by an earlier
version (``bond_archive_schema = 1``, without ``S_bond`` / ``C_bond`` /
``norb``) is refused by that solver with a message asking for a re-run
under this version. Every schema-1 key keeps its value and meaning
unchanged under schema 2, and schema 3 has the same keys and array shapes
as schema 2. A schema-2 archive filed each off-site row on the channel of
the bond opposite its transfer row; the pairing solver refuses it, with a
message asking for a re-run of FLEX, when the interaction declares an
off-site row that is not symmetric under :math:`R \to -R` on the run's
grid, and accepts it otherwise.

The archive also records ``bond_archive_layout`` (string), the on-disk
layout selected by ``[mode.param] longitudinal_bond_output_layout``. With
the default ``"npz"`` layout ``chi_s_w`` and ``chi_c_w`` live inside this
single file. With the ``"sidecar"`` layout the two channel members are
written instead as raw ``.npy`` files next to the index
(``<name>_chi_s_w.npy`` and ``<name>_chi_c_w.npy``), and this file omits
them, carrying instead ``chi_s_w_file`` and ``chi_c_w_file`` (strings, the
sidecar basenames, resolved relative to the index's directory).
Post-processing memory-maps the ``.npy`` files, reading one frequency
batch at a time, so a large channel member is never fully resident. An
archive with no ``bond_archive_layout`` member (written before this field
existed) is read as ``"npz"``.
With ``IterationMax = 0`` no map is executed and every last-map archive is
omitted (an INFO line lists them); only ``sigma``, ``green`` and ``energy``
of the seed state are written.

**Spin-orbital bond archive (schema 4).** With ``[mode]
enable_spin_orbital = true``, ``longitudinal_bond_channels = true`` and
``longitudinal_bond_output_full = true`` (which requires ``[file.output]
green``, the archive's companion) the same ``[file.output] longitudinal_bond`` file is a different archive:
``bond_archive_schema = 4`` and ``spin_orbital = True``. It holds
``chi_w``, :math:`\chi_B` of the **final** Green function from one extra
susceptibility pass (not of the last SCF iteration), and ``Gamma_bond``, in the
dense (``chi_w``, ``Gamma_bond``) or the :math:`S_z`-packed
(``chi_w@0``, ``chi_w@+1``, ``chi_w@-1`` and the same for ``Gamma_bond``)
layout recorded by ``block_layout``. In the ``"sidecar"`` layout the
``chi_w`` blocks are the files ``<block>.<archive_nonce>.npy``, named by
``<block>_file`` with their size ``<block>_nbytes``; ``Gamma_bond`` is
always stored in the index. ``green_file`` names the companion ``green.npz``
relative to the index's directory, and the archive's ``fp_green`` equals
that file's. There is no ``chi_s_w``, ``chi_c_w``, ``S_bond`` or
``C_bond``, and the non-spin-orbital bond consumers refuse the archive. The
spin-orbital dynamic bond path of ``hwave_sc`` reads it with ``chi0q_mode =
"flex"`` (:ref:`sc_so_bond_dynamic`).
A run that computed on the device (``gpu = true``) also writes the
``longitudinal_bond_device``, ``longitudinal_bond_guard_method``,
``longitudinal_bond_guard_exact``, ``longitudinal_bond_nb`` and
``longitudinal_bond_store_resident`` run members (absent on host runs; see
:ref:`flex_so_bond_gpu`). The full member list, the layout rule, moving and re-running, and the
behaviour on a failed write are in :ref:`flex_so_bond_archive`.


.. _subsec:eliashberg_bond_outputs:

Bond-resolved dynamic Eliashberg pairing outputs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Two entries solve the linearized Eliashberg equation with the bond-resolved,
dynamic pairing vertex built from ``longitudinal_bond.npz`` (schema 3,
above): ``hwave_sc`` (post-processing, ``[eliashberg] bond_channels = true``
with ``frequency = "dynamic"``) and ``hwave`` itself at the end of a FLEX
solve (``[mode.param] longitudinal_bond_pairing``, see the configuration
reference). See :ref:`the FLEX tutorial section on pairing with the
bond-resolved vertex <flex_bond_pairing_tutorial>` for the workflow and
worked examples.

**Post-processing entry** (``hwave_sc``). Writes the same three files
as the on-site dynamic solver -- ``gap_dynamic.npz``, ``gap.dat`` and
``eigenvalue.dat`` (``[eliashberg] output_gap`` / ``output_eigenvalue``
override the names of ``gap.dat`` and ``eigenvalue.dat``; the three files must
differ) -- for the single
``pairing_type`` the run solves. ``gap_dynamic.npz`` gains, in addition to its base key set (``gap``,
``iomega``, ``T``, ``pairing_type``, ``frequency``, ``eigenvalue``,
``axis_order``, ``normalization``, ``momentum_convention``,
``gap_sector_weights``, ``gap_sector_labels``, ``sector_selection`` and
``eigenvalue_selection`` --
the returned gap's four momentum/frequency parity-sector weights, their names,
the sector the run selected in (``"channel"``, ``"combined_parity"`` or
``"none"``: the sector the power iteration projected onto, or on the
eigenvalue solver modes ``"channel"`` when a computed state belongs to the
channel and ``"none"`` when none does), and
the selection criterion that produced the reported leading eigenvalue
(``"LR_projected"`` = a symmetry-valid solve restricted to a conserved channel
sector, the num_eigenvalues-independent criterion; ``"LM"`` = plain ``arnoldi``
largest magnitude; ``"LR"`` = shifted Arnoldi, largest real part;
``"LR_retry"`` = the automatic largest-real re-solve when an unprojected
``"LM"`` set held no positive channel eigenvalue, or its channel leader's
real part was below the set's smallest magnitude (so the channel's largest
real part was not certified); ``"dense-LR"`` = the
tiny-operator dense largest-real path; ``"shift-invert"`` = seeded branch;
``"iteration"``; or ``"not-converged"`` = no certified leader, the value is
``NaN``); see
:ref:`Pairing channels of the dynamic solver <sc_dynamic_channels>`):
``bond_channels``
(``true``), ``bond_delta_r`` / ``bond_reverse`` (the archive's bond
topology, matching ``longitudinal_bond_delta_r`` / ``longitudinal_bond_reverse``
above), ``bond_archive`` (the resolved archive path), ``bond_residency``
(``"device"``, ``"host"`` or ``"stream"``, the memory residency the kernel
chose), ``bond_parity_leakage`` (the measured parity-commutation leakage;
see ``[eliashberg] parity_leakage_tol``) and ``gap_bond_projection`` -- the
gap projected onto each bond form factor, complex ``ndarray(B, norb, norb,
Nmat)``: ``gap_bond_projection[m, a, b]`` is the real-space gap amplitude
:math:`\Delta_{ab}(+R_m)` of the pair with orbital ``a`` in the origin cell
and orbital ``b`` in the cell at :math:`+R_m` (``R_m = delta_r[m]``), i.e.
on the bond of the transfer row :math:`(+R_m, a, b)`, with
:math:`\Delta_{ab}(\mathbf{k}) = \sum_R e^{+i\mathbf{k}\cdot R}
\Delta_{ab}(R)`. With ``matsubara_basis = "ir"`` it additionally carries
``matsubara_basis``, ``ir_tol``, ``ir_wmax``, ``ir_L`` and
``bond_ir_fit_residual_rel`` (the componentwise IR fit residual of the bond
vertex, real ``ndarray(B, B)``; see ``[eliashberg] ir_fit_tol``).
``eigenvalue.dat`` gains the header lines ``# bond_channels=true``,
``# residency=<...>`` and, when computed, ``# parity_leakage=<...>``.
When the archive's state is past the static RPA pole, and only then, both
files also carry ``rpa_past_pole``, ``rpa_pole_indicator_spin`` /
``_charge`` and ``rpa_pole_q_spin`` / ``_charge`` (npz keys, and
``# key=value`` header lines of ``eigenvalue.dat``), recovered from the
archived dressed susceptibilities; see :ref:`bond_rpa_pole`.
The on-site dynamic run (no ``bond_channels``, ``chi0q_mode = "flex"``)
writes the same keys into the same two files past the pole: the values its
FLEX archives ``chiq_s`` / ``chiq_c`` record, or, for an archive written
before the check, recovered from the archived dressed susceptibilities. The
spin-orbital dynamic run writes ``rpa_*_spinful`` (``# key = value`` lines
in ``eigenvalue.dat``).

Every dynamic-solver ``eigenvalue.dat`` -- the on-site one included -- also
carries one ``# gap_sector_weights even_k_even_w=... odd_k_even_w=...
even_k_odd_w=... odd_k_odd_w=...`` header line (six decimals), the same four
numbers as the ``gap_sector_weights`` npz key, followed by
``# sector_selection=<channel|combined_parity|none>`` and
``# eigenvalue_selection: <LR_projected|LM|LR|LR_retry|dense-LR|shift-invert|iteration|not-converged>``.
A seeded shift-invert run (``seed_eigenvector`` with ``eigenvalue_method =
"shift-invert-*"``), where the seed selects the reported eigenpair by its
overlap, also writes a note as a comment line of ``eigenvalue.dat`` and,
with the same text, in the npz key ``eigenvalue_seed_branch``: the value is
the seed-tracked branch, not necessarily the largest real part (see
:ref:`sc_seed_eigenvector`). Both are written only when a finite
channel-matched leader is reported, and never by other runs.
The ``match(1=channel even-frequency sector)`` column marks each pair
with more than half of its total weight in the requested even-frequency
channel with ``1`` (see :ref:`sc_dynamic_channels`).
When no pair qualifies (``sector_selection`` is ``none``) the
column keeps the historical label ``match(1=channel-parity)`` and every entry
is ``0``.

**In-process entry** (``[mode.param] longitudinal_bond_pairing``). For
each requested channel (``singlet`` and/or ``triplet``) writes three files
under the ``[file.output]`` names of the configuration reference (default
``eliashberg_bond_<type>.npz``, ``gap_bond_<type>.dat``,
``eigenvalue_bond_<type>.dat``), AFTER every FLEX output file so a failure
of the pairing step never costs the FLEX results:

- ``eliashberg_bond_<type>.npz`` carries the same key set as
  ``gap_dynamic.npz`` above (including ``gap_bond_projection`` and, on IR,
  ``bond_ir_fit_residual_rel``) except ``bond_archive`` (the vertex is built
  from the FLEX solve's own arrays, not a file), plus ``eigenvalues_all``
  (the full spectrum returned by the eigensolver, when available),
  ``scf_converged`` and ``scf_iterations`` (the FLEX solve's own
  convergence state) and ``state`` -- ``"last_map_chi / final_green"`` when
  the FLEX solve converged, or ``"mixed: last-map chi, final green"`` when
  it did not: the pairing step still runs on a non-converged FLEX solve
  (the cost is sunk), and this label, together with
  ``scf_converged = false``, marks the result as a diagnostic of the SCF
  trajectory rather than a self-consistent pairing eigenvalue. Like every
  dynamic gap archive it also carries ``eigen_converged``: ``False`` when no
  eigenvalue of the channel was determined, and ``eigenvalue`` is then ``NaN``.
  Either the solve failed (for a power iteration, ``solver_mode =
  "iteration"``, ``gap`` is then not certified as an eigenvector of the
  channel), or no computed state belongs to the channel (see
  :ref:`sc_dynamic_channels`).
- ``gap_bond_<type>.dat`` is the same single-frequency text slice as
  ``gap.dat``.
- ``eigenvalue_bond_<type>.dat`` is the same format as ``eigenvalue.dat``,
  with header lines ``# eigen_converged=<true|false>``,
  ``# bond_channels=true``,
  ``# scf_converged=<true|false>``, ``# state=<...>``,
  ``# residency=<...>``, when computed ``# parity_leakage=<...>``, and the
  ``# gap_sector_weights ...`` / ``# sector_selection=...`` lines
  described above. When the final FLEX map is past the static RPA pole,
  both ``eliashberg_bond_<type>.npz`` and this header also carry
  ``rpa_past_pole``, ``rpa_pole_indicator_<channel>`` and
  ``rpa_pole_q_<channel>`` (see :ref:`bond_rpa_pole`).
  ``# eigen_converged=<true|false>`` has no spaces around
  ``=``, while the static ``eigenvalue.dat`` writes
  ``# eigen_converged = true``; a pipeline should test it
  whitespace-tolerantly (take the text after ``eigen_converged``, strip
  ``=`` and blanks).

A channel that fails (a memory refusal, a conditioning or IR-fit refusal,
an eigensolver failure, a write failure) writes none of its three files;
the failure is logged, and the next requested channel (if any) is still
attempted.


Example for reading data
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The following code is an example for reading the data from the output file.

.. code-block:: python

    import numpy as np
    data = np.load("chiq_str.npz")

    chiq = data["chiq"]
    freq_index = data["freq_index"]

    # position of the zero frequency (IndexError if it is not stored)
    static = np.flatnonzero(freq_index == data["nmat"] // 2)[0]
    chiq_static = chiq[static]
