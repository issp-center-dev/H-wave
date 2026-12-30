***********************************
Basic usage
***********************************

- Prerequisite

  H-wave requires the following programs and libraries:

  - python 3.10 or later
  - numpy module (1.26 or later and below 3; CI tests numpy 1.26 and 2.x)
  - scipy module
  - requests module
  - tomli module
  - threadpoolctl module (3.1 or later; keeps the BLAS single-threaded
    around the batched small-matrix solves of RPA and FLEX and enables
    their thread-parallel versions. Without it those run serially, with a
    warning. It is installed with H-wave, so the former extra
    ``pip install "hwave[threads]"`` is no longer needed; it is still
    accepted.)
  - cupy module (optional; only for GPU execution with ``gpu = true`` --
    RPA/FLEX via ``[mode.param]`` and the dynamic Eliashberg solver via
    ``[eliashberg]``. Install the precompiled wheel matching your CUDA
    version, e.g. ``pip install cupy-cuda12x`` for CUDA 12.x -- see the
    `CuPy installation guide <https://docs.cupy.dev/en/stable/install.html>`_.
    Without CuPy, ``gpu = true`` falls back to the CPU path with a warning.)
  - sparse-ir module (optional; only for the IR-basis Matsubara axis of the
    dynamic Eliashberg solver, ``[eliashberg] matsubara_basis = "ir"``, and
    of the FLEX solver, ``[mode.param] matsubara_basis = "ir"``.
    Requires sparse-ir 2.1.5 or later and its backend pylibsparseir 0.10 or
    later. Install with ``pip install "hwave[ir]"``
    (or ``pip install "sparse-ir>=2.1.5" "pylibsparseir>=0.10"``); without it, ``"ir"`` is a
    fail-fast error with this install hint.)
  - h5netcdf, h5py, xarray and pandas modules (optional; only for the
    NetCDF output of ``hwave.results.export`` and ``export_scan``,
    ``fmt="netcdf"``. Install with ``pip install "hwave[export]"``; see
    :doc:`results_export`.)
  - matplotlib module (optional; only for the plot functions of
    ``hwave.results``. Install with ``pip install "hwave[plot]"``; see
    :doc:`results_plots`.)

  Note that `numpy.fft <https://numpy.org/doc/stable/reference/generated/numpy.fft.fft.html>`_ is used for FFT calculations in H-wave UHFk, RPA, and FLEX modes.
  The spatial FFTs of the RPA/FLEX/dynamic-Eliashberg solvers switch to
  `scipy.fft <https://docs.scipy.org/doc/scipy/reference/fft.html>`_ when the
  opt-in ``fft_workers`` parameter requests parallel FFT worker threads, and to
  cuFFT on the GPU.

- Reading results from Python

  The ``hwave.results`` package reads the output files of H-wave runs from
  Python. A run is opened from its input TOML file, from its directory, or,
  for one output file, from that file alone. For example,

  .. code-block:: python

     import hwave.results as hr

     run = hr.open_run("input.toml")
     status = hr.read_scf_status(run)   # converged, residual, iterations
     energy = hr.read_energy(run)

  The readers check the convention tags stored in the output files and the
  run settings, and raise an error with a hint instead of guessing when an
  output is missing, was not written by this run, or has an unknown layout. The functions and result
  types are documented in their docstrings, e.g. ``help(hr)``.

  Which function to start from:

  .. list-table::
     :header-rows: 1
     :widths: 30 70

     * - Function
       - What it opens
     * - ``open_run(path)``
       - An input TOML file: the run as the solver configured it. Every
         reader accepts it.
     * - ``discover_run(directory)``
       - A run directory. With one input file, the run of that file; with
         several, an error unless ``input_file=`` names one; with none, the
         output files found there by their content (a run opened without
         its input file).
     * - ``find_runs(root)``
       - A tree of runs: the input files under ``root``, sorted.
     * - ``open_output(path)``
       - One output file, without the input file of its run.
     * - ``inventory(target)``
       - What a run (or one file) wrote, listed without loading an array.
     * - ``detect_kind(path)``
       - What one file holds, from its content.

  Two rules hold throughout. Files are identified by their content, never by
  their names. A run opened without its input file can be read only by
  ``read_energy``, ``read_scf_status`` and ``inventory``: the other readers
  need the lattice, orbitals and parameters of the input, and refuse such a
  run with a hint. Finding runs and listing their outputs is described at
  the end of this item.

  The same package reads the outputs of RPA and FLEX runs and of ``hwave_sc``:

  - RPA and FLEX susceptibilities: ``read_chi0q`` and ``read_chiq`` return
    the stored arrays, ``density_block`` their density-density block of two
    spins, and ``read_spin_charge`` the spin and charge susceptibilities in
    one fixed convention (below). ``chi_peak``, ``q_path`` and ``on_grid``
    give the static peak over q, the static values along a path of q points,
    and the values on the q mesh.
  - FLEX: ``read_flex_green`` and ``read_flex_sigma`` read the Green function
    and the self-energy, ``read_bond_archive_summary`` describes the
    ``longitudinal_bond`` archive from its headers, and ``read_scf_status``
    and ``read_energy`` also accept FLEX runs. A FLEX file kept on the IR
    nodes (``write_densified = false``) is refused, with a hint to write the
    densified output; the densified split ``sigma.npz`` of a Hartree-Fock
    run on the IR basis is read like a uniform one.
  - ``hwave_sc``: ``read_pairing_eigenvalues`` reads the eigenvalue file and
    ``read_pairing_gap`` the gap (``gap.dat``, ``gap.npz`` in spin-orbital
    runs with on-site interactions, or ``gap_dynamic.npz`` in dynamic runs;
    the static off-site (bond) spin-orbital gap is not read). Open the run with the
    input file given to ``hwave_sc``.

  For example, after ``hwave input.toml`` and ``hwave_sc input.toml`` in the
  directory of the superconductivity tutorial (``docs/tutorial/Hubbard/SC``):

  .. code-block:: python

     import hwave.results as hr

     run = hr.open_run("input.toml")
     sc = hr.read_spin_charge(run)        # chi_s, chi_c (convention below)
     peak = hr.chi_peak(sc, channel="s")  # largest static chi_s_total over q
     print(peak.q_fractional, peak.value, peak.ties)
     path = hr.q_path(sc, [(0, 0, 0), (0.5, 0, 0), (0.5, 0.5, 0), (0, 0, 0)])
     grid = hr.on_grid(sc)                # shape (nfreq, Lx, Ly, Lz)
     # q_path and on_grid read channel="s" unless channel="c" is given

     eig = hr.read_pairing_eigenvalues(run)
     print(eig.leading, eig.status)
     gap = hr.read_pairing_gap(run)
     print(gap.gap.shape, gap.parity_residual)

  The points to know when using these readers:

  - **Spin and charge convention.** With :math:`\chi^{\sigma\sigma'}_{ab}`
    the density-density block of the spins :math:`\sigma, \sigma'` and the
    orbitals :math:`a, b`, ``read_spin_charge`` reads the spin-up row:
    :math:`\chi_{s,ab} = \chi^{\uparrow\uparrow}_{ab} - \chi^{\uparrow\downarrow}_{ab}`
    and
    :math:`\chi_{c,ab} = \chi^{\uparrow\uparrow}_{ab} + \chi^{\uparrow\downarrow}_{ab}`,
    with no factor 1/2. In the SU(2) limit :math:`\chi_s = 2\chi_{zz}` and
    :math:`\chi_c = \chi_{nn}/2`. The factor 1/2 is left out so that RPA and
    FLEX numbers compare directly: for the Hubbard interaction these values
    equal :math:`\chi_0/(1 \mp U\chi_0)`, which is what FLEX stores as its
    spin and charge channels. ``chi_s_total`` and ``chi_c_total`` are the sums
    over all orbital pairs :math:`(a, b)`, not the trace. The bare bubble
    :math:`\chi_0 = -(T/N)\sum GG` is positive at the static frequency, and
    every susceptibility is returned in the sign convention of this
    definition (no reader flips a sign; past an instability a static value
    can turn negative, which ``chi_peak`` notes). The values are in inverse units
    of the Transfer energies, per (super)cell: with a ``SubShape``, the
    orbitals of the supercell are counted, q runs over the supercell zone,
    and the totals scale with the supercell volume.
    ``su2_residual`` compares :math:`\chi^{\downarrow\downarrow}` with
    :math:`\chi^{\uparrow\uparrow}` and :math:`\chi^{\downarrow\uparrow}`
    with :math:`\chi^{\uparrow\downarrow}`. It tests only this up/down
    symmetry, not full SU(2) (:math:`\chi_{xx} = \chi_{zz}` is not tested, and
    a field in the xy plane can give 0), and it is ``None`` for the FLEX
    channel files, which hold no spin resolution. When the up/down symmetry
    is broken (a Zeeman field), the spin-up-row values are still returned,
    with a warning and ``meta["su2_note"]``; ``density_block`` gives the four
    spin blocks.
  - **Matsubara frequencies.** The member ``freq_index`` of a file
    (``freq.index`` of a result) holds the stored indices
    :math:`n` of the full grid of ``Nmat`` points: bosonic
    :math:`\nu_n = (2n - N_\mathrm{mat})\pi T`, fermionic
    :math:`\omega_n = (2n + 1 - N_\mathrm{mat})\pi T`. The static slice is at
    ``freq.index == Nmat // 2``, whose position depends on
    ``matsubara_frequency``: an RPA run stores only this slice by default, and
    the full grid with ``"all"``. Index the arrays with
    ``freq.static_position``, which is ``None`` when the file holds no
    static slice (and always on a fermionic axis). ``chi_peak`` and
    ``q_path`` need the static slice.
  - **Indices of q and k.** ``q.fractional`` lies in :math:`[-1/2, 1/2)`.
    ``on_grid`` puts the values on the mesh in unshifted FFT order: q = 0 at
    ``[:, 0, 0, 0]``, and :math:`(-1/2, -1/2, 0)` at
    ``[:, Lx//2, Ly//2, 0]`` when ``Lx`` and ``Ly`` are even (for an odd
    length no point lies at :math:`-1/2`). The gap's ``k_fractional`` lies in
    :math:`[0, 1)`, the k mesh of ``hwave_sc``. ``ChiPeak.ties > 1`` means
    that several q points share the maximum within :math:`10^{-12}` of it
    (e.g. points related by symmetry); the first in stored q order is
    returned.
  - **The eigenvalue.** The eigenvalue reported is the largest real part of
    the requested channel, or NaN when ``hwave_sc`` did not converge (exit
    status 3). ``status`` is then ``"not_converged"``. One exception: a
    dynamic run with a ``seed_eigenvector`` and a shift-invert method reports
    the seed-tracked branch, and both readers (``read_pairing_eigenvalues``
    and ``read_pairing_gap``) then set
    ``meta["seed_tracked_branch"] = True`` (see :ref:`sc_seed_eigenvector`).
    It is never the table
    maximum, whose rows may be of the other parity. ``parity_residual`` is a
    k-parity check of the gap only; no point-group (s/d) decomposition is
    made.
  - **FLEX convergence.** FLEX writes its convergence status file
    ``scf_status.dat`` (also when not converged), and ``read_scf_status``
    reads it (see :ref:`subsec:scf_status_flex.dat`). Outputs written before
    that, and runs with ``scf_status = ""``, are read as before: from the
    convergence record in the archives with ``flex_hartree_fock`` or
    ``longitudinal_bond_channels``, otherwise ``unknown`` (the run log has
    it). Use one output directory per parameter point: a run that fails
    leaves the status file of an earlier run in place. ``read_scf_status``
    refuses a status file whose ``solver``, ``residual_definition``, ``eps``
    or ``iteration_max`` differs from the input, and, with
    ``flex_hartree_fock`` or ``longitudinal_bond_channels``, one that
    disagrees with the archives; it does not detect a changed ``T``, ``U``
    or filling, and a plain run has no archive to compare with. A converged
    solution can be non-causal, which is not physical: then
    ``meta["sigma_max_im_eigenvalue"]`` is positive beyond rounding (see
    :ref:`flex_causality`). It is NaN when it could not be evaluated, and the
    key is absent when the file does not record it.
  - **Past the static RPA pole.** A converged status does not say that the
    state is stable. An on-site FLEX run whose final iterate is past the
    static RPA pole, and a ``hwave_sc`` run that has the pole check, mark
    their outputs (see :ref:`bond_rpa_pole`), and the readers then set
    ``meta["rpa_past_pole"] = True`` and ``meta["rpa_pole"]`` (per channel
    the indicator and its q): ``read_pairing_eigenvalues`` for every checked
    ``hwave_sc`` run; ``read_pairing_gap`` from ``gap_dynamic.npz`` and the
    spin-orbital ``gap.npz``; ``read_spin_charge`` for an on-site FLEX run and
    ``read_chiq`` for a spin-orbital on-site FLEX run. The prefixed keys of a
    bond FLEX archive are not read into ``meta``, ``read_scf_status`` does
    not report the pole, and the plain RPA solver has no check. The keys are
    absent below the pole and in outputs written before the check. Do not
    use such a point in a :math:`T_c` or phase-boundary analysis.
  - **Compact FLEX archives.** A general FLEX run on the same-site pair
    space (see :ref:`flex_pair_space`) writes its susceptibilities as the
    block of the same-site pairs only (:ref:`rpa_chiq_pair_space`).
    ``read_chi0q`` then returns that block, ``values`` of shape ``(nfreq,
    nq, n, n)``, with ``meta["chi_orbital_layout"] = "pairs"``,
    ``meta["pair_index"]`` (the orbital pair of each row and column) and
    ``meta["pair_site_labels"]``, and ``meta["pair_note"]`` (a one-line
    description of the block); its ``nd`` is :math:`|P|`. ``read_spin_charge``
    carries the first three keys. The spin and charge susceptibilities, ``chi_peak``,
    ``q_path``, ``on_grid`` and the scans are the same as for the full
    layout, since the density pairs :math:`(a, a)` are always in the block.
    The block is never padded with zeros: ``density_block`` and the exports
    of ``chi0q`` and ``chiq``, which need the four orbital legs, refuse a
    compact archive with a hint to rerun the FLEX calculation with
    ``[file.output] chi_full = true`` (the ``spin_charge`` export works).
  - **Older files and special runs.** A file written by an older H-wave
    without a convention marker is refused with a hint. ``legacy=True``
    reads it with the stated assumption, recorded in ``meta["legacy_notes"]``.
    This includes eigenvalue files written before ``hwave_sc`` reported
    ``eigen_converged`` (H-wave PR #316): ``converged`` is then ``None``, and
    the value may be the norm of a power iteration that did not converge, not
    an eigenvalue. Runs on the IR basis (``matsubara_basis = "ir"``) are read
    only from the densified output: set ``[mode.param] write_densified =
    true``. In an RPA run started from ``[file.input] chi0q_init`` the
    temperature of the stored frequencies is not recorded, so ``freq.values``
    and ``freq.T`` are ``None``; ``freq.index`` and ``freq.static_position``
    stay valid. When that ``chi0q_init`` file records no ``nmat``, its
    frequencies are read only when their number equals ``[mode.param]
    Nmat`` (as ``hwave_sc`` reads them), and refused otherwise.
    ``read_scf_status`` takes no ``legacy`` argument and reads current
    files only: a FLEX file that needs ``legacy=True`` is refused with a hint
    naming the reader of that file that takes it (e.g.
    ``read_bond_archive_summary`` for a bond archive of schema 2).
  - **Key case of hwave_sc.** ``hwave_sc``, ``hwave.results`` and
    ``hwave_tsweep`` read the ``[mode.param]`` keys ``CellShape`` and
    ``SubShape`` case-insensitively (``hwave_sc`` and ``hwave_tsweep`` refuse
    a file that writes one of them twice in different case, and so do the
    ``hwave.results`` readers of ``hwave_sc`` runs, with an
    ``UnsupportedLayoutError`` naming the input). The
    ``hwave_sc`` readers of ``hwave.results`` look up the ``[mode.param]``
    keys ``T`` and ``Nmat`` with their exact case, as ``hwave_sc`` does
    (which reads ``filling`` with its exact case too, as does the
    ``hwave_tsweep`` pre-flight). Such a key in another case is not used, as
    in ``hwave_sc``'s own lookups (``hwave_sc`` warns about it), and is named
    in the error.
    ``run.param`` follows the same rule for a mode no solver has (such as
    ``mode = "SC"``), whose only reader is ``hwave_sc`` (``CellShape`` and
    ``SubShape`` excepted: ``run.param`` ignores their case in every mode); for the solver modes
    it ignores case, as the solvers do. An input
    that writes one key twice in different case (e.g. both ``T`` and ``t``)
    cannot be told apart from an input with the last of them only; avoid such
    inputs.
    The ``[eliashberg]`` keys are read in any case by ``hwave_sc``,
    ``hwave.results`` and ``hwave_tsweep``. A table that writes one of them
    twice in different case is refused by ``hwave_tsweep`` and, outside
    spin-orbital mode, by ``hwave_sc``; ``hwave.results`` then
    refuses to read the ``hwave_sc`` outputs of the run
    (``UnsupportedLayoutError``), while the outputs of the solver itself stay
    readable. For a spin-orbital run it reads the last one, as ``hwave_sc``
    does, and reports the others in ``run.meta["ignored_keys"]``.
    Earlier versions of ``hwave_sc`` ignored, outside spin-orbital mode, most
    ``[eliashberg]`` keys not in lower case, while ``hwave.results`` now applies
    them (the output names and ``frequency``, for example). Before opening a run
    made by an earlier version, remove such a key from the TOML file or comment
    it out, so that the file describes the run that was made.

  **Finding runs and listing their outputs.** In this example a sweep has one
  directory per parameter point, here two copies of ``tests/uhfk/CoulombIntra``
  with U = 4 and U = 8, each run with ``hwave input.toml``; ``old/U8`` is a
  copy of ``sweep/U8`` whose ``input.toml`` was removed:

  .. code-block:: python

     import json
     import hwave.results as hr

     for path in hr.find_runs("sweep"):     # sweep/U4/input.toml, sweep/U8/input.toml
         inv = hr.inventory(path)           # headers and markers only, no array
         converged = inv.status.converged if inv.status else None
         print(path.parent.name, converged,
               [(e.key, e.kind.kind if e.kind else None) for e in inv.entries])
         # U4 True [('eigen', 'uhfk_eigen'), ('energy', 'energy'),
         #          ('green', 'uhfk_green'), ('scf_status', 'scf_status')]
         with open(path.parent.name + "_inventory.json", "w") as fh:
             json.dump(inv.to_dict(), fh, indent=1, allow_nan=False)

     run = hr.discover_run("old/U8")        # no input file: found by content
     print(run.config_source, run.mode, sorted(run.outputs))
     # none None ['eigen', 'energy', 'green', 'scf_status']
     print(hr.read_energy(run).total, hr.read_scf_status(run).converged)

     one = hr.open_output("old/U8/output/energy.dat")
     print(sorted(one.outputs))             # ['energy', 'scf_status']

  The points to know when finding runs and listing their outputs:

  - **File kinds.** ``detect_kind`` returns a ``FileKind``: the ``kind``, the
    output ``key`` it maps to (as in ``run.outputs``), the ``producers``
    (the programs that write files of this kind: ``UHFr``, ``UHFk``,
    ``RPA``, ``FLEX``, ``hwave_sc``), the ``format`` (``npz``, ``npy``,
    ``text``, ``empty``, ``binary`` or ``unreadable``), the ``evidence``
    (the members or lines that decided it) and ``meta``. Only the ``.npy``
    headers, the 0-d members of an archive (plain bool, integer, float,
    complex or string members of at most 4096 bytes, at most 64 KiB read
    from each) and the first 64 KiB of a text file are read; no array is
    loaded and no pickle is unpickled. File names never decide a kind or a
    key: the block prefix UHFr puts in front of its eigen and fij files
    (``sz-free_``, ``spin-up_``, ``spin-down_``, ``Sz0_``) is only recorded
    as a hint in ``meta["name_prefix"]``. ``hr.kinds.KIND_SIGNATURES`` states
    the rule of every kind in words. A file whose content matches no rule
    is ``npz_unknown`` or ``text_unknown``, one that matches several is
    ``ambiguous`` (``meta["matches"]`` names them), an ``.npy`` file is
    ``npy`` (a FLEX bond sidecar belongs to the archive that names it), and
    a file that cannot be read is ``unreadable``, ``npz_unreadable`` or
    ``npy_unreadable`` with ``meta["error"]``. Some kinds are recognised
    but have no key (``key`` is None), because the content does not tell
    which output it is or because no reader exists yet for it:

    - ``gap_text``: the gap text of ``hwave_sc`` (``gap.dat``) and the gap
      text of the in-process FLEX bond pairing (``gap_bond_<eta>.dat``)
      have the same layout, and nothing in the content tells them apart;
    - ``index_value_text``: a UHFr green function or a UHFk ``onebodyg``
      text;
    - ``two_index_value_text`` (a UHFr fij text) and ``uhfr_eigen`` (a UHFr
      eigen archive): the content does not tell the fij output or the
      eigen block;
    - ``flex_bond_pairing_gap`` and ``flex_bond_pairing_eigenvalue``: the
      in-process FLEX bond-pairing archive ``eliashberg_bond_<eta>.npz``
      and eigenvalue file ``eigenvalue_bond_<eta>.dat``;
    - ``sc_so_bond_gap``: the static spin-orbital bond gap of ``hwave_sc``
      (the dynamic one is read as ``sc_gap_dynamic``).

    These files are listed by ``inventory`` and never mapped to a key by
    discovery. A run opened from its input file maps them by its
    configuration. The in-process FLEX bond-pairing files and
    ``sc_so_bond_gap`` have no reader yet.
  - **One output file.** ``open_output(path, output_key=None)`` maps the
    file to the output key of its content. ``output_key`` names the output
    only where the content cannot: ``"green"`` or ``"onebodyg"`` for an
    ``index_value_text``, ``"fij"`` for a ``two_index_value_text``,
    ``"eigen:sz-free"``, ``"eigen:spin-up"`` or ``"eigen:spin-down"`` for a
    ``uhfr_eigen``, ``"eliashberg:gap"`` for a ``gap_text``. It never
    overrides the content: a key the content contradicts is refused, and so
    are an input file (a text file of at most 1 MiB that parses as TOML with
    a ``[mode]`` table; hint ``open_run``), a directory (hint
    ``discover_run``) and a file whose content tells no output. The file
    keeps the name it was given: a symlink is not resolved, so
    ``run.outputs`` names it as ``discover_run`` and ``inventory`` do. The
    regular files next to it (at most 64 KiB each, not in subdirectories)
    are read for the status file of the run, by content: exactly one is
    attached as ``outputs["scf_status"]``; several make the readers raise
    ``AmbiguousRunError``; with none, ``run.meta["steps_unchecked"]`` is
    set. When its directory cannot be listed, or holds more than 1000
    other files, no status file is used: ``run.meta["sibling_search"]`` is
    ``"unlisted"`` or ``"incomplete"`` and ``run.meta["problems"]`` says
    why. ``run.meta`` has the same shape as for ``discover_run`` below. The
    run reads its energy file and its status file; every other reader,
    ``run.param`` and ``run.eliashberg`` raise ``MissingConfigError``.
  - **Discovery of a directory.** ``discover_run(directory, input_file=None,
    base_dir=None)`` resolves ``directory`` (a symlink to a directory is
    followed; a broken one is an error) and reads every ``*.toml`` file
    directly in it. An input file has a ``[mode]`` table with this exact
    case, as the solver requires (``[Mode]`` is ignored, and the reason is
    recorded). One input file gives its run (``open_run``); two or more
    raise ``AmbiguousRunError`` unless ``input_file=`` names one, whose
    path must lie inside ``directory``, either as written (through
    ``directory`` as given or as resolved, so a symlink inside
    ``directory`` is read through its link) or once resolved; otherwise
    ``ValueError`` (open other inputs with ``open_run``). No other TOML
    file is then read. A ``*.toml`` file that cannot be read, is not valid TOML or UTF-8,
    or is larger than 1 MiB (it is then not opened) stops the discovery
    with ``UnsupportedLayoutError`` naming it, since it could be the input;
    fix it or pass ``input_file=``. Without an input file, every regular
    file of ``directory`` and of its ``output`` subdirectory (the default
    ``path_to_output``; also when it is a symlink to a directory, unless it
    resolves to ``directory`` itself; no other subdirectory is entered) is
    read by content, a symlinked file through its link. Every file whose
    kind has a key is a candidate for it (``run.candidates``);
    ``run.outputs`` holds the keys with exactly one candidate, and a reader
    asked for a key with several raises ``AmbiguousRunError``.
    ``run.meta`` records ``searched_dirs``, ``kinds`` (``{str(path):
    kind}``), ``unmapped`` (the files whose kind has no key),
    ``ignored_toml``, ``producers`` (a tuple), ``producer_conflict`` and
    ``steps_unchecked`` (no status file). ``producer_conflict`` is
    diagnostic metadata: it is set when the solver's own outputs,
    ``energy``, ``scf_status``, ``print_check``, ``eigen`` and ``green``,
    name no common program, and no reader refuses the run for it. The one
    producer check of the readers is narrower: ``read_energy`` refuses an
    energy file whose producer the status file of the run contradicts
    ("files from different runs").
  - **A tree of runs.** ``find_runs(root, recursive=True)`` returns the
    input files under ``root`` (the same rule), sorted. ``root`` may be a
    symlink to a directory; below it, symlinked directories are never
    entered (so a symlink loop ends the search), and a symlinked TOML file
    is read through its link. Paths that lead to the same file are reported
    once: the first that is not a symlink, else the first symlink. It is a
    search, not a choice of run: a TOML file that cannot be read or parsed
    or is larger than 1 MiB, and a subdirectory that cannot be listed, are
    logged at WARNING (logger ``hwave.results.discovery``) and skipped.
  - **Inventory.** ``inventory(target, base_dir=None, input_file=None)``
    takes a ``Run``, an input TOML file, a directory (through
    ``discover_run``) or one file (listed from its content alone, so an
    unreadable file is listed, not refused). ``entries`` holds the
    configured outputs of the run (or, without the input file, every
    candidate), ``unclaimed`` every other regular file of the searched
    directories (the sidecars of a listed FLEX bond archive excepted; for a
    run of ``open_output``, every file of its directory, also beyond the
    1000 files its status search reads). A ``*.toml`` file that is not an
    input file is listed as a single file, with an ``info:`` problem saying
    why. Each
    entry gives the size, modification time, symlink target, kind, the
    shape and dtype of each archive member (from its header), the 0-d
    members, the FLEX bond sidecars and the problems found: a configured
    file not written, content of another output or another program, a file
    that cannot be read or is ambiguous, a missing sidecar, a symlink out of
    the run directory, a 0-d member not read, a file that changed while it
    was read (its size, modification time or inode before and after; files
    are not locked). Problems are recorded, never raised. The inventory is
    payload-free: no array is loaded (``meta["payload_loaded"]`` is
    False); the data read are the 0-d members, the first 64 KiB of each
    text file, the status file and the input file. The status is read by
    ``read_scf_status`` for UHFr and UHFk runs and for runs without their
    input file that have a status file. For FLEX runs only the status file
    is read and checked against the input: the convergence records of the
    archives are not cross-checked, since that reads their axes, so
    ``status.meta["archives_unchecked"]`` is True and ``meta["status_note"]``
    says so; ``read_scf_status`` makes the full check. A FLEX run without a
    status file, an RPA run and a single file have no status here
    (``meta["status_note"]`` says why); an error of the status reader is
    kept in ``status_error``.
  - **The inventory format.** ``inv.to_dict()`` gives the inventory as JSON
    types in the versioned format ``hwave-results-inventory``, version 1
    (``hr.INVENTORY_SCHEMA``, ``hr.INVENTORY_SCHEMA_VERSION``). Any change
    of the layout increases the version. The keys, in this order:

    - ``schema``, ``schema_version``, ``reader_version``, ``path_base``;
    - ``run`` (null for a single file): ``input_path``, ``mode``,
      ``spin_orbital``, ``config_source`` (``"toml"`` or ``"none"``),
      ``base_dir_source``, ``root``, ``output_dir``, ``outputs`` (key ->
      path), ``candidates`` (key -> list of paths; empty for a run opened
      from its input file), ``run_record_path``, ``ignored_keys``,
      ``producer_conflict`` (list or null);
    - ``entries`` and ``unclaimed``, lists of: ``key``, ``path``,
      ``outside_base``, ``target``, ``exists``, ``size``, ``mtime_ns``,
      ``kind`` (null for an absent file, else ``kind``, ``key``,
      ``producers``, ``format``, ``evidence``, ``meta``), ``members`` (name
      -> ``shape``, ``dtype``, ``structured``), ``scalars``, ``sidecars``,
      ``problems``;
    - ``status`` (null, or the fields of ``ScfStatus``: ``status``,
      ``converged``, ``residual``, ``eps``, ``iterations``,
      ``iteration_max``, ``residual_definition``, ``source_kind``,
      ``note``, ``source``, ``meta``, then ``outside_base``);
    - ``status_error``;
    - ``meta``: ``reader_version``, ``payload_loaded``, ``status_note``,
      ``searched_dirs`` (the directories whose files are listed),
      ``unlisted_dirs`` (searched directory -> why it could not be listed;
      usually empty).

    Paths are strings. ``path_base`` (the run root, or the directory of a
    single file) is absolute; every other path is relative to it, in POSIX
    form, when it lies inside it (taken lexically, without resolving
    symlinks), and absolute otherwise. ``outside_base`` is true when the
    path or its symlink target lies outside. Absolute paths inside the base
    that appear in free text (problems, ``kind.meta``, the status record,
    ``status_error``) are rewritten by the same rule. The input
    configuration and the run record are not included.
    ``hr.to_jsonable(value)`` converts values the same way: NaN and
    infinities become ``"nan"``, ``"inf"``, ``"-inf"``; a complex number
    ``{"real": ..., "imag": ...}``; bytes ``{"bytes_hex": ...}``; numpy
    scalars their Python value; a dataclass a dict of its fields; mapping
    keys ``str(key)`` (two keys equal after ``str()`` raise ``ValueError``);
    anything else ``{"unsupported": <type>, "repr": ...}``. The result
    passes ``json.dumps(..., allow_nan=False)``.
  - **Runs without their input file.** Without the input file, files are
    grouped by directory and content only: nothing proves that they come
    from one execution of H-wave (``run.meta["note"]`` says so). A status
    file left by an earlier run in the same directory is taken as the
    status of the current files; keep one output directory per parameter
    point.
  - **Tables across runs.** ``scan`` reads parameters and observables of many
    runs into one table; see :doc:`results_scan`.
  - **Point-group decomposition of the gap.** ``gap_symmetry`` gives the
    weights of a one-orbital ``hwave_sc`` gap in the irreps of C4v or C6v
    (the group is your choice; the Hamiltonian's symmetry is not checked);
    see :doc:`results_symmetry`.
  - **Exporting a run.** ``export`` writes one run as ``metadata.json`` and
    ``arrays.npz`` (optionally also NetCDF, with ``pip install
    "hwave[export]"``), a documented format that numpy, json and xarray read
    without H-wave; see :doc:`results_export`.
  - **Exporting a scan table.** ``export_scan`` writes a table of ``scan``
    in the same format: float, bool and q columns, and int columns within
    int64, as arrays, the other columns in the metadata; see
    :ref:`results_export_scan`.
  - **Plots.** ``plot_bands``, ``plot_chi_q``, ``plot_order``, ``plot_gap``
    and ``plot_scan`` draw bands, susceptibilities, order parameters, gaps
    and scan columns as matplotlib figures (``pip install "hwave[plot]"``);
    see :doc:`results_plots`.

- Candidate initial states (preview)

  ``python -m hwave.initial`` prepares a set of candidate initial states for a
  UHFk input, one run directory each, and after the ``hwave`` runs collects
  and ranks the results (``prepare``, ``check``, ``collect``; see
  ``python -m hwave.initial --help``). ``--tier small`` adds orbital
  patterns and instability rows from a preliminary paramagnetic
  Hartree-Fock run (``--para-check`` also starts that run from the uniform
  orbital occupation; with ``--stage0`` it runs as a job of its own and
  ``prepare`` exits with code 3 until it has run). It is a preview until its
  full documentation; see :doc:`initial_states`. The selected state is the
  lowest free energy among the candidates tried. It is not a proof of the
  ground state.

- Official Page

    - `GitHub repository <https://github.com/issp-center-dev/H-wave>`_

    - `Sample/Tutorial <https://isspns-gitlab.issp.u-tokyo.ac.jp/hwave-dev/hwave-gallery>`_

- Installation

  - From PyPI:

    H-wave is available from PyPI package repository as follows:

    .. code-block:: bash

       $ pip install hwave

  - From source:

    H-wave source archive can be obtained from the release site:

    https://github.com/issp-center-dev/H-wave/releases

    The latest version is available from the development site using git:

    .. code-block:: bash

       $ git clone https://github.com/issp-center-dev/H-wave.git

    Once the source files are obtained, you can install H-wave by running the
    following command. The required libraries will also be installed at the same time.

    .. code-block:: bash

       $ cd ./H-wave
       $ pip install .

- Directory structure

    ::

      .
      |-- LICENSE
      |-- README.md
      |-- pyproject.toml
      |-- docs/
      |   |-- en/
      |   |-- ja/
      |   |-- tutorial/
      |
      |-- src/
      |   |-- qlms.py
      |   |-- hwave/
      |       |-- __init__.py
      |       |-- qlms.py
      |       |-- dos.py
      |       |-- sc.py
      |       |-- qlmsio/
      |       |   |-- __init__.py
      |       |   |-- read_input.py
      |       |   |-- read_input_k.py
      |       |   |-- wan90.py
      |       |-- solver/
      |           |-- __init__.py
      |           |-- base.py
      |           |-- uhfr.py
      |           |-- uhfk.py
      |           |-- rpa.py
      |           |-- flex.py
      |           |-- perf.py
      |-- tests/
       
- Basic usage

  #. Prepare input files

     First, you need to create input files for H-wave that are an input file that specify calculation conditions, and the definition files for the Hamiltonian.
     To generate the definition files, it will be convenient to use `StdFace library <https://github.com/issp-center-dev/StdFace>`_. 
     A brief description of these files is given in Tutorial section.
     You may consult File format sections for the details.

  #. Run

     Run the H-wave program by typing the following command in the directory where the input files are placed, and the calculation will be launched.

     .. code-block:: bash

        $ hwave input.toml

     or

     .. code-block:: bash

        $ python3 path_to_H-wave/src/qlms.py input.toml

     When the calculation is completed, the results will be written in the output directory.
     See File format sections for the details of the output files.

     The package also provides the post-processing tools ``hwave_dos`` (density of states)
     and ``hwave_sc`` (Eliashberg / superconducting analysis), which take the same input file.
     The standalone converter ``hwave_sigma_split total.npz out.npz ...`` (positional
     arguments, no input file) turns a total-form FLEX self-energy archive into the split
     form that a run with ``flex_hartree_fock = true`` accepts as ``sigma_init``.

.. toctree::
   :hidden:

   initial_states
   results_scan
   results_symmetry
   results_export
   results_plots
