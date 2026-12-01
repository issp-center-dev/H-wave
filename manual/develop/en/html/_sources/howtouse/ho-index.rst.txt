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
  - cupy module (optional; only for GPU execution with ``gpu = true`` --
    RPA/FLEX via ``[mode.param]`` and the dynamic Eliashberg solver via
    ``[eliashberg]``. Install the precompiled wheel matching your CUDA
    version, e.g. ``pip install cupy-cuda12x`` for CUDA 12.x -- see the
    `CuPy installation guide <https://docs.cupy.dev/en/stable/install.html>`_.
    Without CuPy, ``gpu = true`` falls back to the CPU path with a warning.)
  - sparse-ir module (optional; only for the IR-basis Matsubara axis of the
    dynamic Eliashberg solver, ``[eliashberg] matsubara_basis = "ir"``, and
    of the FLEX solver, ``[mode.param] matsubara_basis = "ir"``.
    Requires sparse-ir 2.0 or later. Install with ``pip install "hwave[ir]"``
    (or ``pip install "sparse-ir>=2"``); without it, ``"ir"`` is a
    fail-fast error with this install hint.)
  - threadpoolctl module (optional; with ``longitudinal_bond_channels`` and
    ``fft_workers`` larger than 1 it threads the host-side batched linear
    algebra of the bond channels. Install with ``pip install "hwave[threads]"``
    (or ``pip install threadpoolctl``); without it that work runs serially,
    with a warning.)

  Note that `numpy.fft <https://numpy.org/doc/stable/reference/generated/numpy.fft.fft.html>`_ is used for FFT calculations in H-wave UHFk, RPA, and FLEX modes.
  The spatial FFTs of the RPA/FLEX/dynamic-Eliashberg solvers switch to
  `scipy.fft <https://docs.scipy.org/doc/scipy/reference/fft.html>`_ when the
  opt-in ``fft_workers`` parameter requests parallel FFT worker threads, and to
  cuFFT on the GPU.

- Reading results from Python

  The ``hwave.results`` package reads the output files of a UHFr or UHFk run
  from Python, starting from the run's input TOML file. For example,

  .. code-block:: python

     import hwave.results as hr

     run = hr.open_run("input.toml")
     status = hr.read_scf_status(run)   # converged, residual, iterations
     energy = hr.read_energy(run)

  The readers check the convention tags stored in the output files and the
  run settings, and raise an error with a hint instead of guessing when an
  output is missing, was not written by this run, or has an unknown layout. The functions and result
  types are documented in their docstrings, e.g. ``help(hr)``.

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
    and ``read_energy`` also accept FLEX runs.
  - ``hwave_sc``: ``read_pairing_eigenvalues`` reads the eigenvalue file and
    ``read_pairing_gap`` the gap (``gap.dat``, ``gap.npz`` in spin-orbital
    runs with on-site interactions, or ``gap_dynamic.npz`` in dynamic runs;
    the off-site (bond) spin-orbital gap is not read). Open the run with the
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
    ``freq.index == Nmat // 2``, which is not position 0 and moves when
    ``matsubara_frequency`` selects a window. Index the arrays with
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
    status 3). ``status`` is then ``"not_converged"``. It is never the table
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
    or filling, and a plain run has no archive to compare with.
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
  - **Key case of hwave_sc.** The ``hwave_sc`` readers look up the
    ``[mode.param]`` keys ``T``, ``Nmat``, ``CellShape`` and ``SubShape``
    with this exact case, as ``hwave_sc`` does, and the ``[eliashberg]``
    keys with their exact case too, except in spin-orbital runs, where case
    is ignored. A key in another case is not used, as in ``hwave_sc``, and is
    reported in ``run.meta["ignored_keys"]`` or named in the error.
    ``run.param`` follows the same rule for a mode no solver has (such as
    ``mode = "SC"``), whose only reader is ``hwave_sc``; for the solver modes
    it ignores case, as the solvers do. An input
    that writes one key twice in different case (e.g. both ``T`` and ``t``)
    cannot be told apart from an input with the last of them only; avoid such
    inputs.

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

        $ python3 path_to_H-wave/qlms.py input.toml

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
