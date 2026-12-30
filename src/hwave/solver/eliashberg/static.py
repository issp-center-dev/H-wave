"""The static entry of hwave_sc: calc_eliashberg as stages over an
EliashbergRun record, the command line, and the public constants.

Moved verbatim from hwave.sc. hwave.sc re-exports the public API defined
here (calc_eliashberg, main, reject_spin_orbital_mode and the public
constants); import the other names here from this module.
"""
from __future__ import annotations

import os
import sys
import logging
from dataclasses import dataclass
from typing import Any
import numpy as np

import hwave
from hwave.solver import backend
from hwave.solver import bond_channels
from hwave.solver.pair_space import restrict
from hwave.solver.eliashberg.vertex import (
    _nonbond_site,
    _build_interaction_k_for_sites,
    _declarations_partner_closed,
    _compute_vertices,
    _build_vertex_sc_matrices,
    _build_sc_matrices_all_q,
    _reject_reduced_flex_unsupported,
    _warn_reduced_flex_missing_components,
    _compute_vertices_flex)
from hwave.solver.eliashberg.config import (
    _bond_bool_option,
    _eliashberg_frequency,
    _validate_dynamic_prereqs,
    _warn_if_static_ignores_channel_flags,
    _resolve_bond_coeff_tail,
    _read_bond_config,
    _read_so_bond_config,
    _so_bond_entry_warnings,
    _validate_bond_prereqs,
    _check_nonbond_offsite,
    _validate_bond_green_nmat,
    _coerce_run_beta,
    _unconverged_advice,
    _coerce_g2_tail,
    _resolve_spin_orbital_flag,
    canonicalize_shape_keys,
    _warn_if_g2_tail_outside_asymptotic_regime,
    _warn_if_g2_indefinite,
    _resolve_init_gap)
from hwave.solver.eliashberg.band import (
    _one_body_band_sources,
    _warn_one_body_band_ignored,
    _build_hamiltonian_k,
    _calc_eigenvalues,
    _determine_mu)
from hwave.solver.eliashberg.kernel import _calc_g2, _make_kernel_operator
from hwave.solver.eliashberg.eigen import (
    _initialize_gap,
    _solve_iteration,
    _project_gap_parity,
    _is_gap_parity,
    _reorder_eigenpairs_by_parity,
    _listing_with_leader,
    _channel_eigenpairs,
    _resolve_spectral_shift,
    _solve_eigenvalue,
    _SOAntisymmetricBasis,
    _SIGMA_SHIFT_IGNORED)
from hwave.solver.eliashberg.io import (
    _refuse_so_green_file,
    _preflight_refuse_so_archives,
    _archive_pair_space,
    _require_vertex_in_pair_space,
    _load_chi0q,
    _calc_chi0q_internal,
    _chi0q_tensor_scheme,
    _read_spin_free_tol,
    _mean_field_band,
    _read_interaction_files,
    _read_so_extern,
    _so_green_fp,
    _peek_green_npz_nfreq,
    _load_flex_susceptibilities,
    _convert_chi0q_to_ref_format,
    _load_flex_so,
    _DEFAULT_NMAT)
from hwave.solver.eliashberg.input_keys import (
    canonicalize_eliashberg_keys,
    read_max_iter,
    read_num_eigenvalues,
    read_solver_mode,
    check_interaction_keys,
    unused_key_messages,
)
from hwave.solver.eliashberg.output import (
    _save_results,
    _last_iterate_text,
    _no_step_ran,
    _seed_mode_text,
    _shifted_eigenvalue_note,
    _unconverged_iteration_cause,
    _unconverged_iteration_remedy)
from hwave.solver.eliashberg.bond import (
    _bond_resource_preflight,
    _resolve_bond_topology,
    _build_bond_operator,
    _build_bond_green,
    _bond_diagnostics_record,
    _so_bond_green,
    _admit_so_bond_static,
    _build_so_bond_operator)
from hwave.solver.eliashberg.so_solve import (
    EigenLeg,
    IterationLeg,
    _pp_label,
    _so_bond_run,
    _so_run_inputs,
    _so_own_state,
    _so_writer_members,
    _so_epsilon_k,
    _so_rpa_vertex,
    _so_gap_npz_name,
    _so_flex_writer_members,
    _so_output_record,
    _so_static_vertex_from_chi,
    _so_static_chi0,
    _so_static_vertex,
    _check_so_flex_vertex,
    _so_is_antisymmetric,
    _so_solve_iteration,
    _so_solve_eigenvalue,
    _so_solve_sectors,
    _so_iterate_sectors,
    _so_bond_report,
    _so_check_antisymmetric_eigenpairs)

logger = logging.getLogger("hwave_sc")


# Exit status of the hwave_sc command when the eigen-solver did not converge
# (the reported leading eigenvalue is NaN; the outputs are still written).
EXIT_EIGEN_NOT_CONVERGED = 3


#: producer labels of the hwave_sc spin-orbital gap archives (#88)
_SO_STATIC_LABEL = "hwave_sc (spin-orbital, static)"


# Default [eliashberg] solver_mode of hwave_sc (static, dynamic, spin-orbital
# and the bond file entry) and of the in-process FLEX bond pairing step. Both
# are the ARPACK eigenvalue solver: it searches the whole spectrum for the
# largest real part, while the power iteration ("iteration", opt-in) follows
# one symmetry sector and can only report what it can certify.
DEFAULT_SOLVER_MODE = "eigenvalue"


_SO_DYNAMIC_LABEL = "hwave_sc (spin-orbital, dynamic)"


_SO_BOND_STATIC_LABEL = "hwave_sc (spin-orbital, bond, static)"


_SO_BOND_DYNAMIC_LABEL = "hwave_sc (spin-orbital, bond, dynamic)"


IN_PROCESS_DEFAULT_SOLVER_MODE = "eigenvalue"


def reject_spin_orbital_mode(input_dict):
    """Raise when [mode] enable_spin_orbital is set, for the Eliashberg
    entry that does not support it: the dynamic bond path
    (``eliashberg_bond_io.solve_dynamic_bond``).
    The static entry (:func:`calc_eliashberg`, issue #83) and the on-site
    dynamic solver (``frequency = "dynamic"``, issue #284) support
    spin-orbital models and refuse only their unsupported combinations
    (:func:`hwave.solver.so_pairing.check_so_supported`).

    Until issue #83 a spin-orbital config RAN through these entries and
    printed eigenvalues built on four internal inconsistencies (norb never
    halved to the physical count; the internally computed chi0q in
    interleaved order against spin-block consumers; interaction files read
    at the spin-orbital dimension; paramagnetic orbital-space S/C rules
    applied to spin-orbital indices). A silent wrong result, not an
    approximation.

    Resolution is strict (shared _resolve_spin_orbital_flag): recognized
    false forms proceed as non-SO, unrecognized values raise -- a user who
    misspells "true" must not silently get a non-SO run that then
    misreads spin-orbital-formatted inputs.
    """
    if _resolve_spin_orbital_flag(input_dict):
        raise ValueError(
            "[mode] enable_spin_orbital = true is not supported by this "
            "Eliashberg entry (the dynamic bond path, bond_channels = true): "
            "it would produce silently wrong eigenvalues (issue #83). "
            "hwave_sc supports spin-orbital models "
            "with frequency = \"static\" (chi0q_mode = \"calc\", \"load\" "
            "or \"flex\") and with frequency = \"dynamic\" (chi0q_mode = "
            "\"calc\" or \"flex\"), both with bond_channels = true for "
            "off-site interactions.")


@dataclass
class EliashbergRun:
    """The state of one static hwave_sc run, filled stage by stage by the
    functions below. Every attribute is a
    former local variable of calc_eliashberg that more than one stage reads;
    a stage sets what it computes and leaves the rest untouched.
    """
    input_dict: dict
    spin_orbital_mode: bool
    T: Any = None
    beta: Any = None
    nmat: Any = None
    n_filling: Any = None
    Lx: Any = None
    Ly: Any = None
    Lz: Any = None
    Bx: Any = None
    Bz: Any = None
    By: Any = None
    Nz: Any = None
    Nx: Any = None
    Ny: Any = None
    eli_param: Any = None
    so_bond_cfg: Any = None
    use_gpu: Any = None
    gpu_active: Any = None
    xp: Any = None
    solver_mode: Any = None
    max_iter: Any = None
    alpha: Any = None
    tol: Any = None
    num_eigenvalues: Any = None
    eigenvalue_method: Any = None
    pairing_type: Any = None
    init_gap_mode: Any = None
    chi0q_mode: Any = None
    chi0q_tensor: Any = None
    bond_max_shells: Any = None
    bond_memory_cap_gb: Any = None
    bond_green: Any = None
    use_bond_channels: Any = None
    bond_precondition_opts: Any = None
    bond_diagnostics: Any = None
    g2_tail: Any = None
    gap_file: Any = None
    eigenvalue_file: Any = None
    output_dir: Any = None
    interactions: Any = None
    hr: Any = None
    geom_info: Any = None
    norb: Any = None
    norb_phys: Any = None
    so_extern_table: Any = None
    so_run: Any = None
    band: Any = None
    kx_array: Any = None
    ky_array: Any = None
    kz_array: Any = None
    epsilon_k: Any = None
    eigenvectors: Any = None
    eigenvalues: Any = None
    mu: Any = None
    inter_k: Any = None
    bond_operator: Any = None
    bond_provenance: Any = None
    bond_attribution: Any = None
    so_members: Any = None
    chi0q_raw: Any = None
    static_index: Any = None
    green_kw: Any = None
    G2: Any = None
    sigma_init: Any = None
    so_sz_residual: Any = None
    Vs_q: Any = None
    sigma_result: Any = None
    eigenvalue_iter: Any = None
    eigenvalues_eig: Any = None
    eigenvectors_eig: Any = None
    eigenvalue_match: Any = None
    converged: Any = None
    n_iter: Any = None
    iteration_spectral_shift: Any = None
    eigen_spectral_shift: Any = None
    pair_space: Any = None
    iteration_info: Any = None
    so_basis: Any = None
    A_so: Any = None
    kernel_operator: Any = None
    parity_channel: Any = None
    eigen_leg_ok: Any = None
    eigen_leading: Any = None
    channel_lead: Any = None
    analysis_note: Any = None
    sector_eigenvalues: Any = None
    channel_found_flag: Any = None
    #: the static RPA pole report of the FLEX archives (issue #397)
    pole: Any = None


def _read_mode_params(input_dict, spin_orbital_mode):
    """Stage 1: [mode.param] and [eliashberg] of a static run -- temperature,
    cell, filling, the (case-insensitive) [eliashberg] table.
    """
    run = EliashbergRun(input_dict=input_dict, spin_orbital_mode=spin_orbital_mode)
    mode_param = run.input_dict["mode"]["param"]
    run.T = mode_param["T"]
    run.beta = _coerce_run_beta(run.T)
    cell_shape = mode_param["CellShape"]
    # Resolve SubShape by the PACKAGE convention (documented default:
    # CellShape, i.e. the whole cell as one supercell) and guard the
    # RESOLVED value: a guard keyed on the explicit key alone let an
    # omitted SubShape default to a fully folded configuration and reach
    # the file reader with the very mismatch the guard exists to stop
    # (round-7 review).
    if isinstance(cell_shape, (list, tuple)):
        _cs = list(cell_shape)
    else:
        _cs = [cell_shape]
    while len(_cs) < 3:
        _cs.append(1)
    _ss = list(mode_param.get("SubShape", _cs))
    while len(_ss) < 3:
        _ss.append(1)
    if _ss != [1, 1, 1]:
        # supported nowhere in this module: the geometry and
        # interactions are consumed UNFOLDED here, so a folded
        # susceptibility mismatches the expected orbital count and an
        # off-site bond would fold onto an on-site supercell entry
        # (round-4 review); failing late produced an unhelpful shape
        # error instead of this actionable one
        raise ValueError(
            "SubShape (sublattice folding) is not supported by the "
            "Eliashberg module: fold the model into the unit cell "
            "yourself, or set SubShape = [1, 1, 1] explicitly. (Note: "
            "omitting SubShape defaults it to CellShape -- the whole "
            "cell as one supercell -- per the package convention, so it "
            "must be set explicitly here.)")
    sub_shape = _ss
    run.nmat = mode_param.get("Nmat", _DEFAULT_NMAT)

    # Filling
    if "filling" in mode_param:
        run.n_filling = mode_param["filling"]
    elif "Ncond" in mode_param:
        raise ValueError("Ncond not yet supported in eliashberg. Use filling.")
    else:
        raise ValueError("filling must be specified.")

    # Lattice dimensions
    if isinstance(cell_shape, list):
        while len(cell_shape) < 3:
            cell_shape.append(1)
    run.Lx, run.Ly, run.Lz = cell_shape
    if isinstance(sub_shape, list):
        while len(sub_shape) < 3:
            sub_shape.append(1)
    run.Bx, run.By, run.Bz = sub_shape
    run.Nx, run.Ny, run.Nz = run.Lx // run.Bx, run.Ly // run.By, run.Lz // run.Bz
    nvol = run.Nx * run.Ny * run.Nz

    # Eliashberg parameters
    run.eli_param = run.input_dict.get("eliashberg", {})
    if run.spin_orbital_mode:
        # the spin-orbital checks read [eliashberg] case-insensitively, so the
        # run must too (a key the checks see must be the key the run uses)
        from requests.structures import CaseInsensitiveDict
        run.eli_param = CaseInsensitiveDict(run.eli_param or {})
    return run


def _read_static_options(run):
    """Stage 2: the static solver options -- backend, solver mode, chi0q mode,
    bond configuration, output files; the run banner in the log.
    """
    run.solver_mode = read_solver_mode(run.eli_param)
    # Static path from here on: the channel-decomposition flags only affect the
    # dynamic vertex, so warn rather than silently ignore them.
    _warn_if_static_ignores_channel_flags(run.eli_param)

    # The bond options of a spin-orbital run are read here, before the
    # backend is selected (the spin-orbital bond path runs on the CPU).
    run.so_bond_cfg = _read_so_bond_config(run.eli_param) if run.spin_orbital_mode else None

    # GPU backend for the static kernel (the dynamic branch returned from
    # calc_eliashberg before this stage and handles its own gpu flag). get_backend falls back to numpy with a warning
    # when CuPy/CUDA is unusable, unless gpu_required=true (then it raises).
    run.use_gpu = backend.as_bool(run.eli_param.get("gpu", False))
    gpu_required = backend.as_bool(run.eli_param.get("gpu_required", False))
    if run.so_bond_cfg is not None and run.so_bond_cfg.use_bond:
        # the spin-orbital bond path runs on the CPU: no backend is selected
        # (gpu_required was refused by _read_so_bond_config, gpu warns here)
        run.xp, run.gpu_active = np, False
        _so_bond_entry_warnings(run.eli_param, logger)
    else:
        run.xp, run.gpu_active = backend.get_backend(run.use_gpu, logger, required=gpu_required)

    run.max_iter = read_max_iter(run.eli_param)
    run.alpha = run.eli_param.get("alpha", 0.5)
    run.tol = run.eli_param.get("convergence_tol", 1.0e-5)
    run.num_eigenvalues = read_num_eigenvalues(run.eli_param)
    run.eigenvalue_method = run.eli_param.get("eigenvalue_method", "arnoldi")
    run.pairing_type = run.eli_param.get("pairing_type", "singlet")
    # Default the initial gap to the channel's parity (even for singlet, odd
    # for triplet) when the user did not specify one. For a centrosymmetric
    # system the kernel preserves parity in exact arithmetic, but numerical
    # noise leaks the wrong parity; _solve_iteration projects every iterate back
    # onto the channel's sector (pairing_type, handed to it by _iteration_leg), so the seed stays in -- and
    # converges within -- the physical sector. (For a non-centrosymmetric kernel
    # _solve_iteration detects [A,P] != 0 and disables the projection.)
    run.init_gap_mode = _resolve_init_gap(run.eli_param.get("init_gap"), run.pairing_type)
    run.chi0q_mode = run.eli_param.get("chi0q_mode", "load")
    run.chi0q_tensor = run.eli_param.get("chi0q_tensor", "auto")
    # Bond-resolved interaction channels (opt-in, spec S5). The options are
    # ignored with a warning when the flag is off; the guards themselves run
    # right after the interaction files are read (_check_bond_and_archives),
    # before any chi0q/FLEX data is touched.
    # In spin-orbital mode the bond options were read above
    # (_read_so_bond_config); the non-spin-orbital bond path stays off.
    if run.spin_orbital_mode:
        (run.use_bond_channels, run.bond_green, run.bond_max_shells, run.bond_memory_cap_gb,
         run.bond_precondition_opts, run.bond_diagnostics) = (False, None, None, None, {}, False)
    else:
        (run.use_bond_channels, run.bond_green, run.bond_max_shells, run.bond_memory_cap_gb,
         run.bond_precondition_opts, run.bond_diagnostics) = _read_bond_config(run.eli_param)
    from requests.structures import CaseInsensitiveDict
    run.g2_tail = _coerce_g2_tail(
        CaseInsensitiveDict(run.eli_param).get("g2_tail", True))
    run.gap_file = run.eli_param.get("output_gap", "gap.dat")
    run.eigenvalue_file = run.eli_param.get("output_eigenvalue", "eigenvalue.dat")

    run.output_dir = run.input_dict["file"]["output"]["path_to_output"]
    if run.spin_orbital_mode:
        so_npz = _so_gap_npz_name(run.gap_file)
        if os.path.normpath(so_npz) == os.path.normpath(run.eigenvalue_file):
            raise ValueError(
                "[mode] enable_spin_orbital = true (hwave_sc, issue #83): the "
                "spin-orbital gap archive '{}' (derived from [eliashberg] "
                "output_gap = {!r}) would overwrite [eliashberg] "
                "output_eigenvalue = {!r}. Change output_gap or "
                "output_eigenvalue.".format(so_npz, run.gap_file, run.eigenvalue_file))

    logger.info("=== Linearized Eliashberg Equation Solver ===")
    logger.info("T = {}, beta = {:.4f}".format(run.T, run.beta))
    logger.info("Cell: {}x{}x{}, Sub: {}x{}x{}, Grid: {}x{}x{}".format(
        run.Lx, run.Ly, run.Lz, run.Bx, run.By, run.Bz, run.Nx, run.Ny, run.Nz))
    logger.info("Nmat = {}, filling = {}".format(run.nmat, run.n_filling))
    logger.info("solver_mode = {}, chi0q_mode = {}".format(run.solver_mode, run.chi0q_mode))


def _read_model(run):
    """Stage 3: the interaction files, and the spin-orbital entry context,
    Extern field and run record.
    """
    # --- Step 2: Read input files ---
    run.geom_info, run.hr, run.interactions = _read_interaction_files(run.input_dict)
    run.norb = run.geom_info["norb"]
    if run.spin_orbital_mode:
        # Geometry norb and the Transfer file count SPIN-ORBITALS (interleaved
        # 2*orb+spin); the interaction files use PHYSICAL orbital indices. The
        # gap, the Green function and the vertex run over nd = norb spin-
        # orbitals in spin-block order (spin_orbital.INDEX_CONVENTION).
        from hwave.solver import spin_orbital
        from hwave.solver import so_pairing
        run.norb_phys = spin_orbital.physical_norb(
            run.norb, True, source="the Geometry file ({})".format(
                run.input_dict["file"]["input"]["interaction"].get("Geometry", "")))
        # every R = 0 row is treated exactly; [mode.param] orbital_site is
        # never parsed (one WARNING when given, from the entry context)
        so_pairing.check_so_supported(run.input_dict, run.interactions, norb_phys=run.norb_phys)
        # the entry context: the interaction compiled once for the whole
        # run (the nested RPA runs reuse it)
        so_context = spin_orbital.build_so_entry_context(
            run.input_dict["mode"].get("param"), run.interactions, run.norb_phys, logger)
        # the Zeeman field sigma^z H_ab(R) of an Extern file (issue #88),
        # read and checked in every chi0q_mode before any heavy work
        run.so_extern_table, _so_extern_file = _read_so_extern(run.input_dict, run.norb_phys)
        logger.info("enable_spin_orbital: %d physical orbitals, nd = %d "
                    "spin-orbitals (spin-block order)", run.norb_phys, run.norb)
        # the bond topology of a bond run, resolved once (a shell cutoff that
        # drops a used shell is refused here, before any heavy work)
        so_bond_run = (_so_bond_run(so_context, run.geom_info["rvec"], run.so_bond_cfg.max_shells)
                       if run.so_bond_cfg.use_bond else None)
        # this run's band and state, for the archive checks (#88)
        run.so_run = _so_run_inputs(run.input_dict, run.hr, run.so_extern_table, run.norb_phys,
                                run.beta, run.nmat, run.n_filling, context=so_context,
                                bond=so_bond_run)


def _check_bond_and_archives(run):
    """Stage 4: the bond-channel guards and warnings, and the spin-orbital
    archive preflight of a non-spin-orbital run.
    """
    if run.use_bond_channels:
        # Every guard raises before any susceptibility/Green data is built, so
        # a misconfigured bond run fails fast and never emits numbers from a
        # path it is not validated for (spec S5).
        _validate_bond_prereqs(run.chi0q_mode, run.norb, run.interactions)
        logger.info(
            "bond_channels=true: using the bond-resolved (Z+1)x(Z+1) "
            "interaction channels for the static Eliashberg vertex.")
        logger.warning(
            "[eliashberg] bond_channels=true is a STATIC RPA-ladder bond "
            "dressing on %s. It demonstrates the qualitative V-dependence of "
            "the pairing eigenvalue; it is NOT a conserving FLEX result "
            "(the bond chi-bar is built here at RPA-ladder level), so "
            "absolute lambda values are not comparable with FLEX/dynamic "
            "references.",
            ("the EXTERNAL Green function '{}' ([eliashberg] bond_green)"
             .format(run.bond_green) if run.bond_green else
             "the Green function of the mean-field one-body band ({})"
             .format(" / ".join(_one_body_band_sources(run.input_dict)))
             if _one_body_band_sources(run.input_dict) else
             "the BARE Green function built from the transfer Hamiltonian "
             "(set [eliashberg] bond_green to feed an external/FLEX green)"))
        logger.warning(
            "[eliashberg] bond_channels=true builds its own bond-resolved "
            "bubble directly from the Green function (the m=m'=0 block IS the "
            "ordinary chi0q), so chi0q_mode='%s' and chi0q_tensor are not "
            "used: no chi0q file is read or computed on this path.",
            run.chi0q_mode)
        if run.use_gpu:
            logger.warning(
                "[eliashberg] gpu=true is ignored for bond_channels=true: the "
                "bond-resolved kernel is CPU-only in v1 (GPU support is a "
                "deferred follow-up).")

    if not run.spin_orbital_mode and not run.use_bond_channels:
        # a spin-orbital archive is refused before any heavy work (#271)
        _preflight_refuse_so_archives(run.input_dict, run.chi0q_mode)
        # a compact pair-space archive (#394) brings the site labels that
        # split the locality of the interaction
        run.input_dict, run.pair_space = _archive_pair_space(
            run.input_dict, run.chi0q_mode, run.norb)


def _prepare_band(run):
    """Stage 5: the mean-field one-body band (issue #273), when a source
    replaces the bare Transfer band.
    """
    # --- One-body band (issue #273) ---
    # trans_mod / green_init / an active Extern replace the bare Transfer
    # band. The internal chi0q has always been built on that band; mu and
    # every kernel Green function must come from the SAME band, or the run
    # mixes two Hamiltonians. Built (and a spin-dependent band refused)
    # before any chi0q is computed or loaded. The FLEX path takes chi and G
    # from the FLEX run, whose outputs already include its one-body band.
    run.band = None
    spin_free_tol = _read_spin_free_tol(run.eli_param)
    if run.spin_orbital_mode:
        # spin-orbital mode refuses trans_mod / green_init; an Extern field
        # enters its band directly (_so_epsilon_k, Step 4), as it enters the
        # spin-orbital RPA and FLEX bands, so nothing here applies to it
        pass
    elif run.chi0q_mode == "flex":
        _warn_one_body_band_ignored(run.input_dict, "chi0q_mode = 'flex'")
    elif run.use_bond_channels and run.bond_green is not None:
        # the external Green function replaces the band entirely: the bond
        # path builds its bubble and kernel from bond_green
        _warn_one_body_band_ignored(
            run.input_dict, "bond_channels with an external bond_green",
            "the Green function of the pairing kernel and of the bond bubble "
            "is read from bond_green = '{}'".format(run.bond_green))
    else:
        band_sources = _one_body_band_sources(run.input_dict)
        if band_sources:
            if run.chi0q_mode == "calc" and not run.use_bond_channels:
                # the same solver computes chi0q in _vertex_rpa
                band_scheme = _chi0q_tensor_scheme(
                    run.chi0q_tensor,
                    run.input_dict["file"]["input"].get("interaction", {}))
            else:
                # band only; 'general' keeps the RPA reader from issuing its
                # reduced-scheme advisory for a chi0q that is never built
                band_scheme = "general"
            # spin averaging and hermitization need hwave_sc to build chi0q
            # itself (calc, or the bond path's own bubble); a loaded chi0q
            # was built by an external RPA run on the raw band
            own_chi0q = (run.chi0q_mode == "calc") or run.use_bond_channels
            run.band = _mean_field_band(run.input_dict, band_sources, band_scheme,
                                    (run.Nx, run.Ny, run.Nz), run.norb,
                                    spin_free_tol=spin_free_tol,
                                    allow_average=own_chi0q,
                                    allow_hermitize=own_chi0q)
            if run.chi0q_mode != "calc" or run.use_bond_channels:
                run.band = run.band._replace(solver=None)


def _build_hamiltonian(run):
    """Stage 6a: the k mesh and H(k). (The static spin-orbital bond path
    leaves calc_eliashberg right after this stage.)
    """
    # --- Step 3: Setup k-mesh ---
    run.kx_array = np.linspace(0, 2.0 * np.pi, run.Nx, endpoint=False)
    run.ky_array = np.linspace(0, 2.0 * np.pi, run.Ny, endpoint=False)
    run.kz_array = np.linspace(0, 2.0 * np.pi, run.Nz, endpoint=False)

    # --- Step 4: Build Hamiltonian and diagonalize ---
    if run.spin_orbital_mode:
        # the Transfer file is interleaved; everything downstream is
        # spin-block. Extern adds coeff_extern * sigma^z H_ab(k), exactly as
        # in the spin-orbital RPA band (spin-orbital mode refuses trans_mod /
        # green_init, so it never takes the mean-field band of the branch below)
        logger.info("Building Hamiltonian in k-space...")
        run.epsilon_k = _so_epsilon_k(run.input_dict, run.kx_array, run.ky_array, run.kz_array,
                                  run.hr, run.so_extern_table, run.norb_phys)
    elif run.band is None or run.band.same_as_bare:
        if run.band is not None:
            logger.info("The one-body band from {} equals the Transfer band "
                        "exactly".format(", ".join(run.band.sources)))
        logger.info("Building Hamiltonian in k-space...")
        run.epsilon_k = _build_hamiltonian_k(run.kx_array, run.ky_array, run.kz_array, run.hr, run.norb)
    else:
        logger.info("Using the mean-field one-body band ({}) as the "
                    "Hamiltonian in k-space".format(", ".join(run.band.sources)))
        run.epsilon_k = run.band.epsilon_k


def _build_one_body(run):
    """Stage 6b: the eigenpairs of H(k), the chemical potential and the
    k-space interaction table.
    """
    logger.info("Diagonalizing Hamiltonian...")
    run.eigenvalues, run.eigenvectors = _calc_eigenvalues(run.epsilon_k)

    # --- Step 5: Determine chemical potential ---
    logger.info("Determining chemical potential...")
    run.mu = _determine_mu(run.eigenvalues, run.beta, run.n_filling, run.norb)
    logger.info("mu = {:.6f}".format(run.mu))

    # --- Step 7: Build interaction in k-space ---
    logger.info("Building interactions in k-space...")
    # only the non-bond paths read the k-space table; the bond path builds its
    # vertices from the declarations themselves
    run.inter_k = None
    if not run.use_bond_channels and not run.spin_orbital_mode:
        _check_nonbond_offsite(run.interactions, "hwave_sc (bond_channels = false)",
                               _nonbond_site(run.input_dict, run.norb))
        run.inter_k = _build_interaction_k_for_sites(run.kx_array, run.ky_array, run.kz_array, run.interactions,
                                                 run.norb, run.input_dict)


def _vertex_spin_orbital(run):
    """Stage 7, spin-orbital mode: the spinful pairing vertex from the FLEX
    archives or from this run's chi0q.
    """
    # --- Spin-orbital mode (issue #83): one spinful channel ---
    if run.chi0q_mode == "flex":
        # the stored chi and G of a spin-orbital FLEX run (tags checked
        # before any heavy work); Gamma from the interaction files, checked
        # against the run's through its (required) chi0q archive
        chi_so, run.green_kw, chi0_so, chi_path, so_borrowed = _load_flex_so(
            run.input_dict, run.norb, run.Nx, run.Ny, run.Nz, interactions=run.interactions,
            so_run=run.so_run)
        logger.info("Using the spin-orbital FLEX chiq and dressed Green's "
                    "function")
        run.so_members = _so_flex_writer_members(
            "sc_so_static", _SO_STATIC_LABEL, run.so_run, so_borrowed, run.green_kw,
            run.epsilon_k, run.beta)
        gam = _so_rpa_vertex(run.input_dict, so_context=run.so_run.context)
        _check_so_flex_vertex(gam, chi_so, chi0_so, chi_path)
        # issue #397: the static RPA pole of the FLEX run's final iterate
        from hwave.solver.eliashberg.dynamic_so import _check_static_pole
        run.pole = _check_static_pole(
            chi0_so, gam, (run.Nx, run.Ny, run.Nz), "flex", archive=chi_path,
            where="hwave_sc static spin-orbital (chi0q_mode = flex)")
        del chi0_so
        run.Vs_q = _so_static_vertex_from_chi(gam, chi_so, run.norb, (run.Nx, run.Ny, run.Nz))
        del chi_so, gam
    else:
        if run.chi0q_mode == "calc":
            # only the zero bosonic frequency is read (issue #272)
            run.chi0q_raw = _calc_chi0q_internal(run.input_dict, chi0q_tensor="general",
                                             precomputed_mu=run.mu,
                                             static_only=True,
                                             so_context=run.so_run.context)
            run.static_index = 0
        else:
            from hwave.solver.fingerprint import SOArchiveError
            try:
                run.chi0q_raw, run.static_index, _so_info = _load_chi0q(
                    run.input_dict, norb=run.norb, so_run=run.so_run)
            except SOArchiveError:
                raise       # a provenance refusal is not a layout error
            except ValueError as err:
                raise ValueError(
                    "{} ([mode] enable_spin_orbital = true with chi0q_mode = "
                    "\"load\" needs the general (4-index) spinful chi0q of a "
                    "spin-orbital RPA run over nd = {} spin-orbitals; a model the "
                    "RPA reduces to spin-free or spin-diagonal form writes a "
                    "physical-orbital chi0q instead -- use chi0q_mode = \"calc\" "
                    "for it.)".format(err, run.norb)) from err
            # refuse a reduced / non-spinful layout before any further work
            # (_so_static_vertex re-checks it)
            _so_static_chi0(run.chi0q_raw, run.norb, run.Nx, run.Ny, run.Nz, run.static_index)
        logger.info("Calculating Green's function G(k, iwn) (spin-orbital)...")
        run.green_kw = _build_bond_green(
            run.eigenvalues, run.eigenvectors, run.mu, run.beta, run.nmat, 0.0, None).full_sc
        # the kernel's own G and state (in load mode only chi0 is borrowed)
        run.so_members = _so_writer_members(
            "sc_so_static", _SO_STATIC_LABEL, run.so_run, _so_green_fp(run.green_kw),
            _so_own_state(run.eigenvalues, run.beta, run.mu, run.nmat, run.so_run.state.target))
        logger.info("Computing the spin-orbital pairing vertex...")
        run.Vs_q = _so_static_vertex(run.input_dict, run.chi0q_raw, run.norb_phys,
                                 run.Nx, run.Ny, run.Nz, run.static_index,
                                 so_context=run.so_run.context)
        del run.chi0q_raw
    logger.info("Spin-orbital vertex shape: {}".format(run.Vs_q.shape))


def _vertex_flex(run):
    """Stage 7, chi0q_mode = "flex": the pairing vertex from the FLEX dressed
    susceptibilities.
    """
    # --- FLEX mode: use pre-computed dressed susceptibilities ---
    logger.info("FLEX mode: loading dressed susceptibilities and Green's function")

    chis, chic, green_dressed, chi_convention = _load_flex_susceptibilities(
        run.input_dict, run.norb, run.Nx, run.Ny, run.Nz, interactions=run.interactions,
        keep_pairs=run.pair_space is not None)
    logger.info("FLEX susceptibility convention: {}".format(chi_convention))

    # Use dressed Green's function if available, otherwise use bare
    if green_dressed is not None:
        run.green_kw = green_dressed
        logger.info("Using FLEX dressed Green's function")
    else:
        logger.info("Calculating bare Green's function G(k, iwn)...")
        # Only ``full_sc`` is read on this path (no bond bubble here),
        # and ``full_sc`` is numerically independent of the tail
        # coefficient (build_green's full = deflated + tail add-back
        # recovers the plain bare Green function regardless of
        # ``coeff_tail``), so 0.0 is passed to skip the extra
        # tail-buffer construction rather than because it is the
        # physically meaningful choice here. At tail_off,
        # _build_bond_green transiently holds the canonical build_green
        # output and its sc-layout conversion (``full_sc``) at once
        # before releasing the canonical array -- unlike the bond
        # branch, no ``_bond_resource_preflight`` covers this transient
        # here (this path has no memory cap of its own).
        run.green_kw = _build_bond_green(
            run.eigenvalues, run.eigenvectors, run.mu, run.beta, run.nmat, 0.0, None).full_sc

    # Compute pairing vertex from FLEX susceptibilities
    logger.info("Computing FLEX vertices (pairing_type={})...".format(run.pairing_type))
    # Reject BEFORE the S/C build: the pair is O(Nq * norb^4) and an
    # unsupported calculation must not allocate heavily on its way to
    # the validation error (round-10 review).
    _reject_reduced_flex_unsupported(run.inter_k, chi_convention)
    # One S/C build for the run: the pair feeds the missing-component
    # diagnostic AND the vertex contraction (round-9 review; previously
    # each built its own full-grid pair).
    sc_mats = _build_vertex_sc_matrices(chi_convention, run.inter_k,
                                        run.norb, run.Nx, run.Ny, run.Nz)
    _require_vertex_in_pair_space(sc_mats, run.pair_space,
                                  "hwave_sc static (chi0q_mode = flex)")
    _warn_reduced_flex_missing_components(
        run.inter_k, run.norb, run.Nx, run.Ny, run.Nz, chi_convention,
        sc_matrices=(sc_mats if str(chi_convention).lower() == "kuroki"
                     else None))
    if run.pair_space is not None:
        # the vertex stays on the pairs of the compact archive
        sc_mats = tuple(restrict(mat, run.pair_space) for mat in sc_mats)
    # issue #397: the static RPA pole of the FLEX archives (their recorded
    # keys preferred)
    from hwave.solver.eliashberg.dynamic import check_archive_pole
    from hwave.solver.eliashberg.io import _resolve_flex_paths
    run.pole = check_archive_pole(
        {"spin": chis, "charge": chic}, sc_mats, (run.Nx, run.Ny, run.Nz),
        "hwave_sc static (chi0q_mode = flex, FLEX archives)",
        archive_paths=_resolve_flex_paths(run.input_dict)[:2],
        pair_space=run.pair_space)
    run.Vs_q = _compute_vertices_flex(chis, chic, run.inter_k, run.norb, run.Nx, run.Ny, run.Nz,
                                  pairing_type=run.pairing_type,
                                  convention=chi_convention,
                                  sc_matrices=sc_mats,
                                  pair_space=run.pair_space)
    logger.info("FLEX vertex shape: {}".format(run.Vs_q.shape))


def _vertex_bond(run):
    """Stage 7, bond_channels = true: the bond-resolved operator from the
    (external or bare) Green function.
    """
    # --- Bond-resolved mode: the enlarged (orbital-pair)x(bond) ladder ---
    # This path builds its own bubble (bond_bubble_static) directly from the
    # Green function, so no chi0q file/tensor is read: the m=m'=0 block of
    # chi-bar IS the ordinary chi0q, and the m!=0 blocks (which no chi0q
    # file carries) are what the bond channels add.
    #
    # Resolve the bond topology and run the resource preflight (S3.2)
    # BEFORE building the Green carrier (review fix I-2: the carrier's
    # own bytes are folded into the preflight's estimate, and a
    # large-Nmat run must be refused here, not after the (possibly
    # large) Green-function allocation has already happened --
    # unified-bubble-kernel spec/test_sc_bond.py:382-399 pin this
    # ordering across the carrier switch too).
    bond_topo, bond_set, bond_split = _resolve_bond_topology(
        run.interactions, run.geom_info, run.norb, run.bond_max_shells)
    logger.info("Bond channels: B = %d, Delta r = %s, types = %s",
                bond_set.n_channels, list(bond_set.delta_r),
                list(bond_topo.coeffs))
    bond_channels.warn_pairing_approximations(
        bond_topo, "[eliashberg] bond_channels=true", log=logger)

    bond_coeff_tail_requested, bond_coeff_tail_source = (
        _resolve_bond_coeff_tail(run.eli_param))

    # The frequency grid the bond bubble will really be built on: for an
    # external bond_green that is the FILE's Nmat, which therefore has to
    # be known BEFORE the cap is applied -- otherwise an over-large
    # configured Nmat could refuse a run that fits comfortably (the file
    # is never reached). The header peek reads the npz member's shape
    # only, so the preflight still precedes every large allocation.
    nmat_bond = run.nmat
    if run.bond_green is not None:
        _refuse_so_green_file(run.bond_green)
        nmat_peek = _peek_green_npz_nfreq(run.bond_green, label="bond_green")
        if nmat_peek is not None:
            # Validate the EFFECTIVE (file) Nmat before the preflight: an
            # odd or non-positive grid is a silent-wrong-result, and it
            # must not even be used to size the cap check.
            nmat_bond = _validate_bond_green_nmat(nmat_peek, run.bond_green)
            if nmat_peek != run.nmat:
                logger.warning(
                    "[eliashberg] bond_green %s carries %d Matsubara "
                    "frequencies while [mode.param] Nmat = %d; the FILE "
                    "wins (the Green function defines the frequency grid "
                    "the bond bubble is built on). The resource preflight "
                    "uses the file's Nmat.",
                    run.bond_green, nmat_peek, run.nmat)
    # tail_on = coeff_tail_applied != 0: known before the carrier is
    # built because an external bond_green ALWAYS resolves
    # coeff_tail_applied = 0.0 regardless of what was requested (see
    # _build_bond_green).
    tail_on = (run.bond_green is None) and (bond_coeff_tail_requested != 0.0)
    _bond_resource_preflight(run.norb, bond_set, run.Nx, run.Ny, run.Nz, nmat_bond,
                             run.bond_memory_cap_gb, tail_on=tail_on)

    if run.bond_green is not None:
        logger.info(
            "Loading external Green's function from bond_green=%s...",
            run.bond_green)
    else:
        logger.info("Calculating Green's function G(k, iwn)...")
    # Externally supplied Green function (spec Goal): the milestone
    # green is FLEX-dressed and self-consistent, which the bare
    # transfer-Hamiltonian green is not. The bond path never reads a
    # chi file, so this is the only external input it takes. Built
    # AFTER the preflight above (review fix I-2 / the ordering pin).
    green_carrier = _build_bond_green(
        run.eigenvalues, run.eigenvectors, run.mu, run.beta, run.nmat,
        bond_coeff_tail_requested, run.bond_green,
        spin_orbital_mode=False)
    run.green_kw = green_carrier.full_sc
    if run.bond_green is not None:
        nmat_green = run.green_kw.shape[-1]
        if nmat_green != nmat_bond:
            # The header peek could not resolve the count (unusual npz
            # layout); the preflight above therefore ran with the
            # configured Nmat, so re-run it with the authoritative one.
            logger.warning(
                "[eliashberg] bond_green %s carries %d Matsubara "
                "frequencies while [mode.param] Nmat = %d; the FILE wins "
                "(the Green function defines the frequency grid the bond "
                "bubble is built on). Re-running the resource preflight "
                "with the file's Nmat.", run.bond_green, nmat_green, run.nmat)
            _bond_resource_preflight(run.norb, bond_set, run.Nx, run.Ny, run.Nz,
                                     nmat_green, run.bond_memory_cap_gb,
                                     tail_on=tail_on)
    logger.info("g2_tail = %s (Matsubara tail correction for the pair "
                "bubble); bond_coeff_tail = %s (source=%s, applied=%s); "
                "Green frequency axis = %d points", run.g2_tail,
                bond_coeff_tail_requested, bond_coeff_tail_source,
                green_carrier.coeff_tail_applied, run.green_kw.shape[-1])
    if run.g2_tail:
        _warn_if_g2_tail_outside_asymptotic_regime(run.green_kw, run.beta)
    run.bond_operator, run.bond_provenance, run.bond_attribution = _build_bond_operator(
        bond_topo, bond_split, green_carrier, run.norb,
        run.kx_array, run.ky_array, run.kz_array, run.beta, run.pairing_type,
        bond_max_shells=run.bond_max_shells,
        bond_memory_cap_gb=run.bond_memory_cap_gb,
        precondition_opts=run.bond_precondition_opts,
        green_source=run.bond_green,
        g2_tail=run.g2_tail,
        bond_coeff_tail_source=bond_coeff_tail_source)
    run.Vs_q = None


def _vertex_rpa(run):
    """Stage 7, standard RPA: the bare Green function, chi0q (computed or
    loaded) and the RPA pairing vertex.
    """
    # --- Standard RPA mode ---

    # Step 6: Calculate bare Green's function
    logger.info("Calculating Green's function G(k, iwn)...")
    # Same rationale as the FLEX-fallback branch (_vertex_flex): only full_sc is
    # consumed here, and it is independent of coeff_tail. Also same
    # transient-memory caveat: _build_bond_green briefly holds the
    # canonical build_green output alongside its sc-layout conversion
    # before releasing the former, and no resource preflight covers
    # this Standard-RPA path.
    run.green_kw = _build_bond_green(
        run.eigenvalues, run.eigenvectors, run.mu, run.beta, run.nmat, 0.0, None).full_sc

    # Step 1: Load or compute chi0q
    if run.chi0q_mode == "calc":
        # the static solve reads only the zero bosonic frequency, so only
        # that slice is computed (one-frequency axis, issue #272)
        run.chi0q_raw = _calc_chi0q_internal(run.input_dict, chi0q_tensor=run.chi0q_tensor,
                                            precomputed_mu=run.mu,
                                            prepared=run.band,
                                            static_only=True)
        run.band = None
        run.static_index = 0
    else:
        if run.pair_space is not None:
            _vertex_rpa_pairs(run)
            return
        run.chi0q_raw, run.static_index = _load_chi0q(run.input_dict, norb=run.norb)

    # Step 8: Convert chi0q format; the frequency axis is last in the
    # reference format, so read its length after the conversion (a 6D
    # input can be either raw H-wave (nmat first) or ref (nmat last))
    chi0q = _convert_chi0q_to_ref_format(run.chi0q_raw, run.norb, run.Nx, run.Ny, run.Nz)
    nmat_chi0q = chi0q.shape[-1]
    logger.info("chi0q converted to shape: {}".format(chi0q.shape))

    # Step 9: Compute RPA vertices
    logger.info("Computing RPA vertices (pairing_type={})...".format(run.pairing_type))
    vertex_result = _compute_vertices(
        chi0q, run.inter_k, run.norb, run.Nx, run.Ny, run.Nz, nmat_chi0q,
        pairing_type=run.pairing_type, static_index=run.static_index,
        declarations_closed=_declarations_partner_closed(
            run.interactions, run.Nx, run.Ny, run.Nz, run.norb))
    if isinstance(vertex_result, tuple):
        Pc_q, Ps_q = vertex_result
        run.Vs_q = Pc_q + Ps_q
        logger.info("Simple mode: Pc + Ps vertex, shape {}".format(run.Vs_q.shape))
    else:
        run.Vs_q = vertex_result
        logger.info("General mode: 4-index V^s vertex, shape {}".format(run.Vs_q.shape))


def _vertex_rpa_pairs(run):
    """The RPA pairing vertex of a compact pair-space chi0q archive (#394),
    dressed and kept on the pairs of the archive.
    """
    ps = run.pair_space
    # the vertex must stay on the pairs (checked before the archive is read)
    sc_mats = _build_sc_matrices_all_q(run.inter_k, run.norb, run.Nx, run.Ny, run.Nz)
    _require_vertex_in_pair_space(sc_mats, ps, "hwave_sc static (chi0q_mode = load)")
    sc_mats = tuple(restrict(mat, ps) for mat in sc_mats)
    chi0q, static_index = _load_chi0q(run.input_dict, norb=run.norb, pair_space=ps)
    if static_index is None:
        static_index = chi0q.shape[0] // 2
    chi0_static = chi0q[static_index].reshape(run.Nx, run.Ny, run.Nz, ps.n, ps.n).copy()
    del chi0q

    logger.info("Computing RPA vertices (pairing_type={})...".format(run.pairing_type))
    # as in _compute_vertices_general: no conditioning guard on this path
    chis, chic = bond_channels.dress_bond(chi0_static, *sc_mats, cond_tol=None)
    # "myo": a four-index susceptibility, no reduced-scheme restriction
    run.Vs_q = _compute_vertices_flex(
        chis, chic, run.inter_k, run.norb, run.Nx, run.Ny, run.Nz,
        pairing_type=run.pairing_type, convention="myo", sc_matrices=sc_mats,
        pair_space=ps)
    logger.info("Pair-space mode: V^s vertex, shape {}".format(run.Vs_q.shape))


def _build_pairing_vertex(run):
    """Stage 7: the pairing vertex (or the bond operator) of the run, by mode."""
    # Pre-built Eliashberg operator + provenance record; only the bond path
    # sets them (every other path builds its operator from Vs_q/G2 as before).
    run.bond_operator = None
    run.bond_provenance = None
    run.bond_attribution = None

    if run.spin_orbital_mode:
        _vertex_spin_orbital(run)
    elif run.chi0q_mode == "flex":
        _vertex_flex(run)
    elif run.use_bond_channels:
        _vertex_bond(run)
    else:
        _vertex_rpa(run)


def _build_g2_and_seed(run):
    """Stage 8: the pair bubble G2, the initial gap, the S_z residual, and the
    device transfer of the kernel's invariants.
    """
    # --- Step 10: Compute G2 ---
    # The bond operator carries its own pair bubble (the same construction as
    # _calc_g2, ``bond_channels._g2_from_green`` inside
    # _build_bond_operator), so G2 is not
    # needed -- and must not be built -- on that path.
    if run.use_bond_channels:
        run.G2 = None
    else:
        logger.info("Computing G2...")
        # New config keys are read case-insensitively (the config layers
        # disagree on case handling; see the PR #128 sweep) and through the
        # strict parser: a misspelled value must fail, not silently flip the
        # physics.
        logger.info("g2_tail = %s (Matsubara tail correction for the pair "
                    "bubble); Green frequency axis = %d points", run.g2_tail,
                    run.green_kw.shape[-1])
        if run.g2_tail:
            _warn_if_g2_tail_outside_asymptotic_regime(run.green_kw, run.beta)
        run.G2 = _calc_g2(run.green_kw, run.beta, tail=run.g2_tail)
        _warn_if_g2_indefinite(run.G2, run.norb, run.g2_tail)

    # --- Step 11: Initialize gap function ---
    if run.spin_orbital_mode:
        from hwave.solver import so_pairing
        run.sigma_init = so_pairing.so_initial_gap(
            run.init_gap_mode, run.norb_phys, run.kx_array, run.ky_array, run.kz_array)
        run.sigma_init = _project_gap_parity(run.sigma_init, "triplet")
        if np.linalg.norm(run.sigma_init) == 0.0:
            raise ValueError(
                "[eliashberg] init_gap = {!r} has no fermion-antisymmetric "
                "component on this k grid; choose another init_gap.".format(
                    run.init_gap_mode))
        run.sigma_init = run.sigma_init / np.linalg.norm(run.sigma_init)
    else:
        run.sigma_init = _initialize_gap(run.init_gap_mode, run.norb, run.kx_array, run.ky_array, run.kz_array)

    # S_z-conservation residual of the spin-orbital vertex and Green function
    # (issue #88), once per run, on the host before any device transfer
    run.so_sz_residual = None
    if run.spin_orbital_mode:
        from hwave.solver import so_pairing
        run.so_sz_residual = so_pairing.sz_conservation_residual(
            V=run.Vs_q, green=run.green_kw, norb_phys=run.norb_phys)

    # GPU: park the two large invariants (pairing vertex and pair bubble) on the
    # device once; each matvec then only moves the gap vector across PCIe. The
    # kernel operator (_prepare_solvers) derives its backend from them, so no
    # other change is needed here.
    if run.gpu_active and not run.use_bond_channels:
        # The peak is the build of the operator: next to the two inputs it
        # holds V in real space and its rearranged copy (~2 Vs_q; on a pair
        # space one more, for the gathered elements), then the rearranged V
        # and that of G2 (~Vs_q + G2). Only the last two stay for the solve.
        # The per-matmat block workspace (gap-sized x num columns) and the FFT
        # work area are not counted. It is only a pre-warning -- CuPy raises a
        # clear OutOfMemoryError regardless.
        v_bytes, g_bytes = run.Vs_q.nbytes, run.G2.nbytes
        v_copies = 2 if run.pair_space is None else 3
        est_bytes = v_bytes + g_bytes + max(v_copies * v_bytes, v_bytes + g_bytes)
        backend.warn_if_device_memory_short(
            est_bytes, logger, label="the static Eliashberg kernel")
        logger.info("GPU backend active (CuPy): moving the pairing vertex and "
                    "G2 to the device (%.2f GB).",
                    (run.Vs_q.nbytes + run.G2.nbytes) / 1e9)
        run.Vs_q = run.xp.asarray(run.Vs_q)
        run.G2 = run.xp.asarray(run.G2)


def _prepare_solvers(run):
    """Stage 9: the solver legs' shared state -- the spectral shifts, the
    antisymmetric basis and operator of a spin-orbital run, the channel
    parity.
    """
    # --- Step 12: Solve ---
    run.sigma_result = None
    run.eigenvalue_iter = None
    run.eigenvalues_eig = None
    run.eigenvectors_eig = None
    run.eigenvalue_match = None
    # Live only on the iteration path; kept on the run record so that _write_results can
    # record WHICH quantity the written number is and whether it converged
    # (review fix C1).
    run.converged = None
    run.n_iter = None

    # Spectral shift of the POWER ITERATION (None unless requested). When set,
    # the iteration runs on K + sigma*I and its reported eigenvalue is the
    # signed eigenvalue of K, which changes how the result must be labelled
    # in _write_results; it is kept on the run record for that.
    # An absent spectral_shift means "auto" for the power iteration
    # (_resolve_spectral_shift); "none" keeps it unshifted.
    run.iteration_spectral_shift = (
        _resolve_spectral_shift(run.eli_param.get("spectral_shift"), "iteration")
        if run.solver_mode in ("iteration", "both") else None)
    run.eigen_spectral_shift = _resolve_spectral_shift(
        run.eli_param.get("spectral_shift"), "eigenvalue")

    # Rayleigh-validation record of a SHIFTED power iteration (empty on the
    # unshifted default path); decides whether the number written to
    # eigenvalue.dat may be called an eigenvalue at all.
    run.iteration_info = {}

    # G2 is built; neither solver leg reads the Green function
    run.green_kw = None
    if run.spin_orbital_mode:
        # both solver legs (_iteration_leg, _eigenvalue_leg) work on the antisymmetric coordinates of the
        # gap (E^dagger K E): the Pauli-forbidden sector is not in the space
        run.so_basis = _SOAntisymmetricBasis((run.norb, run.norb, run.Nx, run.Ny, run.Nz))
        run.A_so, _ = _make_kernel_operator(run.Vs_q, run.G2, run.norb, run.Nx, run.Ny, run.Nz)
        run.kernel_operator = None
        run.Vs_q = run.G2 = None
        # the gap is one spin-orbital matrix: the iteration's channel parity
        # projection/leakage probe does not apply (P is in the operator), and
        # the eigenpairs are tagged by fermion antisymmetry
        run.pairing_type = None
        run.parity_channel = "triplet"
    else:
        if run.use_bond_channels:
            run.kernel_operator = run.bond_operator
        else:
            # one operator for both solver legs; it keeps its own arrays
            run.kernel_operator = _make_kernel_operator(
                run.Vs_q, run.G2, run.norb, run.Nx, run.Ny, run.Nz,
                pair_space=run.pair_space)
            run.Vs_q = run.G2 = None
        run.parity_channel = run.pairing_type


def _iteration_leg(run):
    """Stage 10: the power iteration (solver_mode = "iteration" or "both")."""
    if run.solver_mode in ("iteration", "both"):
        logger.info("=== Self-consistent iteration ===")
        if run.spin_orbital_mode:
            run.sigma_result, run.eigenvalue_iter, run.converged, run.n_iter = (
                _so_solve_iteration(
                    run.A_so, run.so_basis, run.sigma_init, run.max_iter, run.alpha, run.tol,
                    spectral_shift=run.iteration_spectral_shift,
                    info_out=run.iteration_info))
        else:
            run.sigma_result, run.eigenvalue_iter, run.converged, run.n_iter = _solve_iteration(
                run.green_kw, run.Vs_q, run.G2, run.sigma_init, run.norb,
                max_iter=run.max_iter, alpha=run.alpha, tol=run.tol,
                pairing_type=run.pairing_type,
                operator=run.kernel_operator,
                spectral_shift=run.iteration_spectral_shift,
                info_out=run.iteration_info,
            )
        logger.info("Iteration result: eigenvalue = {:.6f}, converged = {}, n_iter = {}".format(
            run.eigenvalue_iter, run.converged, run.n_iter))
        # in "both", eigen_converged and the gap file are the eigenvalue
        # analysis' (which runs next)
        both = run.solver_mode == "both"
        flag = "iteration_converged" if both else "eigen_converged"
        if not run.converged and run.iteration_info.get("seed_is_eigenvector"):
            logger.warning(
                "[eliashberg] no power iteration ran: %s. The iteration "
                "eigenvalue is written as NaN with %s = false. "
                "Use solver_mode = \"eigenvalue\" or another init_gap.",
                _seed_mode_text(run.iteration_info), flag)
        elif not run.converged and _no_step_ran(run.iteration_info):
            logger.warning(
                "[eliashberg] no power iteration ran (max_iter = %d): the "
                "iteration eigenvalue is written as NaN with %s = false, and "
                "the gap file holds %s. Raise max_iter or use solver_mode = "
                "\"eigenvalue\".", run.n_iter, flag,
                "the gap of the eigenvalue analysis (the initial gap only if "
                "that analysis fails)" if both else "the initial gap")
        elif not run.converged:
            logger.warning(
                "[eliashberg] the power iteration %s: the "
                "iteration eigenvalue is written as NaN with %s "
                "= false, and the gap file holds %s. Use %s.",
                _unconverged_iteration_cause(run.iteration_info, run.n_iter), flag,
                "the gap of the eigenvalue analysis (the last iterate only if "
                "that analysis fails)" if both
                else _last_iterate_text(run.iteration_info),
                _unconverged_iteration_remedy(run.iteration_info))
        if run.spin_orbital_mode and not _so_is_antisymmetric(run.sigma_result):
            raise ValueError(
                "[mode] enable_spin_orbital = true: the power iteration "
                "returned a gap that is not fermion-antisymmetric "
                "(Delta_AB(k) = -Delta_BA(-k)) to round-off; it is not "
                "written.")


def _eigenvalue_leg(run):
    """Stage 11: the eigenvalue analysis (solver_mode = "eigenvalue" or "both")
    and the reported leader.
    """
    run.eigen_leg_ok = True
    run.eigen_leading = None
    run.channel_lead = None
    channel_lead_gap = None
    run.analysis_note = None
    run.sector_eigenvalues = None
    run.channel_found_flag = False
    if run.solver_mode in ("eigenvalue", "both"):
        logger.info("=== Eigenvalue analysis ===")
        if run.spin_orbital_mode:
            run.eigenvalues_eig, run.eigenvectors_eig = _so_solve_eigenvalue(
                run.A_so, run.so_basis, run.num_eigenvalues, run.eigenvalue_method,
                sigma_shift=run.eli_param.get("sigma_shift"),
                spectral_shift=run.eigen_spectral_shift)
        else:
            analysis_info = {}
            run.eigenvalues_eig, run.eigenvectors_eig = _solve_eigenvalue(
                run.Vs_q, run.G2, run.norb, run.Nx, run.Ny, run.Nz,
                num_eigenvalues=run.num_eigenvalues,
                method=run.eigenvalue_method,
                sigma_shift=run.eli_param.get("sigma_shift"),
                spectral_shift=run.eigen_spectral_shift,
                operator=run.kernel_operator,
                info_out=analysis_info,
            )
        # The kernel preserves parity; promote the eigenpairs whose gap has the
        # requested channel parity (singlet even / triplet odd). On the
        # non-spin-orbital path with a parity-commuting kernel the reported
        # leader comes from a solve on the channel's parity sector and is
        # prepended to the table as row 0 (_channel_eigenpairs,
        # _listing_with_leader); a non-commuting kernel reports the eigenpair
        # of (dominantly) the requested parity, or NaN, from this set or from
        # the largest-real-part solve that replaces it.
        if run.spin_orbital_mode:
            run.eigenvalues_eig, run.eigenvectors_eig = _reorder_eigenpairs_by_parity(
                run.eigenvalues_eig, run.eigenvectors_eig, run.parity_channel)
        else:
            (run.eigenvalues_eig, run.eigenvectors_eig, run.channel_lead,
             channel_lead_gap, channel_found, run.analysis_note,
             run.sector_eigenvalues) = \
                _channel_eigenpairs(run.eigenvalues_eig, run.eigenvectors_eig,
                                    run.kernel_operator, (run.norb, run.norb, run.Nx, run.Ny, run.Nz),
                                    run.parity_channel, run.num_eigenvalues,
                                    spectral_shift=run.eigen_spectral_shift,
                                    selection=analysis_info.get("selection"),
                                    method=run.eigenvalue_method)
            run.channel_found_flag = bool(channel_found
                                      and run.sector_eigenvalues is not None)
            if not channel_found:
                run.eigen_leg_ok = False
            elif run.sector_eigenvalues is not None:
                # a failed global solve (its NaN sentinel, placeholder
                # vectors) lists nothing; the sector solve's leader stands
                listed = np.isfinite(np.asarray(run.eigenvalues_eig))
                if not np.all(listed):
                    logger.warning(
                        "The global eigen-analysis set could not be "
                        "computed; the table lists only the '%s' leader of "
                        "the parity-sector solve.", run.parity_channel)
                    run.eigenvalues_eig = np.asarray(run.eigenvalues_eig)[listed]
                    run.eigenvectors_eig = np.asarray(run.eigenvectors_eig)[listed]
                run.eigenvalues_eig, run.eigenvectors_eig = _listing_with_leader(
                    run.eigenvalues_eig, run.eigenvectors_eig, run.channel_lead,
                    channel_lead_gap)
        # Flag whether each eigenvector lies (dominantly) in the channel's
        # parity sector (even for singlet, odd for triplet). _is_gap_parity is a
        # threshold test, so this is "dominantly the channel parity" rather than
        # an exact label; for a centrosymmetric model parity is an exact kernel
        # symmetry and the opposite-parity modes are unphysical for the channel
        # (e.g. an even mode in the triplet kernel is Pauli-forbidden).
        if run.spin_orbital_mode:
            # round-off criterion, not the dominant-sector test
            run.eigenvalue_match = np.array(
                [_so_is_antisymmetric(g) for g in run.eigenvectors_eig])
            _so_check_antisymmetric_eigenpairs(run.eigenvalues_eig,
                                               run.eigenvalue_match)
        else:
            run.eigenvalue_match = np.array(
                [_is_gap_parity(g, run.parity_channel) for g in run.eigenvectors_eig])
        logger.info("Leading eigenvalues:")
        for i, ev in enumerate(run.eigenvalues_eig):
            tag = "" if run.eigenvalue_match[i] else "  [opposite-parity sector]"
            logger.info("  {:3d}: {:.6f} (|ev| = {:.6f}){}".format(
                i, ev.real, abs(ev), tag))

        # the reported leader: the channel solve on the non-spin-orbital
        # path (_channel_eigenpairs), the leading listed eigenpair otherwise
        if run.channel_lead is None:
            run.channel_lead = run.eigenvalues_eig[0] if len(run.eigenvalues_eig) \
                else complex(np.nan)
            channel_lead_gap = run.eigenvectors_eig[0] if len(run.eigenvectors_eig) \
                else None
        run.eigen_leg_ok = bool(run.eigen_leg_ok and np.isfinite(run.channel_lead))
        run.eigen_leading = (float(np.real(run.channel_lead)) if run.eigen_leg_ok
                         else float("nan"))
        lead_gap = (channel_lead_gap if channel_lead_gap is not None
                    else run.eigenvectors_eig[0])
        # Use the leading eigenvector as gap if no iteration result; in
        # "both" the reported value is the eigenvalue analysis', so the gap
        # written with it is its eigenvector too (when it was obtained)
        if run.sigma_result is None:
            run.sigma_result = lead_gap
            run.eigenvalue_iter = run.eigen_leading
        elif run.eigen_leg_ok:
            run.sigma_result = lead_gap


def _attribute_lambda(run):
    """Stage 12: the bare-pp / fluctuation attribution of lambda and the opt-in
    bond diagnostics (bond_channels only).
    """
    # --- Step 12b: bare-pp vs fluctuation attribution of lambda (S4.5) ---
    # Real Rayleigh quotients of the two kernel parts on the symmetrized
    # kernel, evaluated at the converged gap. The preconditions that make them
    # real were already enforced when the operator was built.
    if run.bond_attribution is not None and run.sigma_result is not None:
        attr = bond_channels.attribute_lambda(
            run.sigma_result, run.bond_attribution["weight"],
            run.bond_attribution["pp"], run.bond_attribution["fl"],
            op_full=run.bond_attribution["full"])
        logger.info(
            "lambda attribution (spec S4.5): lambda = %.8f = lambda^pp %.8f "
            "+ lambda^fl %.8f (sum residual %.2e)",
            attr["lambda"], attr["lambda_pp"], attr["lambda_fl"],
            attr["sum_residual"])
        if not attr["imag_within_tol"]:
            logger.warning(
                "lambda attribution: the Rayleigh quotients carry a non-"
                "negligible imaginary part (Im lambda = %.3e, pp %.3e, fl "
                "%.3e). The reported real parts are still the projections "
                "onto the Hermitian path, but check the gap's convergence.",
                attr["imag"], attr["imag_pp"], attr["imag_fl"])
        run.bond_provenance["lambda_rayleigh"] = "{:.8e}".format(attr["lambda"])
        run.bond_provenance["lambda_pp"] = "{:.8e}".format(attr["lambda_pp"])
        run.bond_provenance["lambda_fl"] = "{:.8e}".format(attr["lambda_fl"])
        run.bond_provenance["lambda_attribution"] = (
            "lambda = lambda_pp + lambda_fl, real Rayleigh quotients of the "
            "instantaneous (bare particle-particle) and fluctuation parts on "
            "the symmetrized kernel K~ = -sqrt(w) Gamma sqrt(w) (spec S4.5); "
            "evaluated at the RETURNED gap, so lambda_rayleigh equals the "
            "solver's eigenvalue only when that gap is a converged "
            "eigenvector (and, unlike the iteration-mode norm, it carries "
            "the sign of the eigenvalue)")
        # Which solver produced the gap the Rayleigh quotient was evaluated at,
        # and -- on the iteration path -- whether that gap converged. Without
        # this the file carries two numbers (lambda_rayleigh and the iteration
        # value) that a reader cannot tell apart (review fix C1a).
        # In "both" the written gap is the eigenvalue analysis' eigenvector
        # when that leg succeeded, so the attribution refers to it; the
        # iteration's semantics apply only when the iteration gap is written.
        gap_from_eigen = (run.solver_mode == "both" and run.eigen_leg_ok)
        run.bond_provenance["lambda_rayleigh_solver_mode"] = run.solver_mode
        if run.solver_mode == "both":
            run.bond_provenance["lambda_rayleigh_gap_source"] = (
                "eigenvalue analysis" if gap_from_eigen else "iteration")
        run.bond_provenance["lambda_rayleigh_converged"] = (
            str(bool(run.eigen_leg_ok)) if gap_from_eigen
            else str(bool(run.converged)) if run.solver_mode in ("iteration", "both")
            else "n/a")

        # The reported value (the iteration's SIGNED Rayleigh eigenvalue, or
        # the eigenvalue analysis' leader in "both") must agree with the
        # symmetrized-kernel Rayleigh quotient at the same gap.
        reported = run.eigen_leading if gap_from_eigen else run.eigenvalue_iter
        if (run.solver_mode in ("iteration", "both")
                and reported is not None
                and np.isfinite(reported)):
            lam_signed = attr["lambda"]
            if abs(lam_signed - reported) > 1.0e-6 * max(
                    1.0, abs(lam_signed)):
                logger.warning(
                    "[eliashberg] solver_mode='%s' reports %.8e but the "
                    "symmetrized-kernel Rayleigh quotient at the same gap is "
                    "lambda_rayleigh = %.8e; check the convergence "
                    "(convergence_tol) or use solver_mode=\"eigenvalue\".",
                    run.solver_mode, reported, lam_signed)

    # --- Step 12c: opt-in bond diagnostics (S7.7 character analysis) ---
    # Additive comment lines only; off by default, so a run without the flag is
    # byte-identical to what it was before the diagnostics existed.
    if (run.bond_diagnostics and run.bond_provenance is not None
            and run.bond_attribution is not None):
        _bond_diagnostics_record(
            run.bond_provenance, run.sigma_result, run.eigenvalues_eig,
            run.bond_attribution["weight"], run.norb,
            run.kx_array, run.ky_array, run.kz_array,
            sector_eigenvalues=(run.sector_eigenvalues if run.channel_found_flag
                                else None),
            leader_available=(run.eigen_leg_ok if run.eigenvalues_eig is not None
                              else True))


def _write_results(run):
    """Stage 13: the eigenvalue note, the spin-orbital archive, gap.dat /
    eigenvalue.dat, and the returned leading eigenvalue.
    """
    # --- Step 13: Save results ---
    # Label the iteration number in the file itself, so it can never be
    # silently confused with the signed lambda_rayleigh sitting next to it
    # (review fix C1c).
    #
    # The note is written when it carries information:
    #   * a spectral_shift (the iteration default "auto") -- the value is the
    #     SIGNED eigenvalue of K, validated by the Rayleigh residual;
    #   * a non-converged iteration -- the value is NaN, and the note says
    #     why (cap, sign-alternating two-cycle, failed residual check); or
    #   * bond_channels -- eigenvalue.dat then also carries lambda_rayleigh,
    #     and the two numbers must be told apart.
    # The "# eigen_converged = <true|false>" line is written for every run
    # (_save_results).
    eigenvalue_note = None
    eigen_converged = None
    # solver_mode = "both": eigen_converged, the returned value and the exit
    # status follow the eigenvalue analysis; the iteration's own convergence
    # is recorded as iteration_converged
    iteration_converged = (bool(run.converged) if run.solver_mode == "both"
                           and run.eigenvalue_iter is not None else None)
    if run.solver_mode in ("iteration", "both") and run.eigenvalue_iter is not None:
        eigen_converged = bool(run.converged)
        if run.iteration_spectral_shift is not None or not eigen_converged:
            # what the number is: the SIGNED (validated) eigenvalue of K, or
            # NaN with the reason the iteration did not converge
            eigenvalue_note = _shifted_eigenvalue_note(
                run.solver_mode, run.iteration_spectral_shift, eigen_converged,
                run.n_iter, run.iteration_info,
                gap_from_eigen=run.solver_mode == "both" and run.eigen_leg_ok)
        elif run.use_bond_channels:
            eigenvalue_note = (
                "solver_mode='{}': the value below is the SIGNED Rayleigh "
                "eigenvalue of the converged power iterate ({} steps)."
                .format(run.solver_mode, run.n_iter))
        if run.use_bond_channels and run.bond_provenance \
                and "lambda_rayleigh" in run.bond_provenance:
            eigenvalue_note += (
                " lambda_rayleigh = {} above is the symmetrized-kernel "
                "Rayleigh quotient at the {}.".format(
                    run.bond_provenance["lambda_rayleigh"],
                    "gap of the eigenvalue analysis"
                    if run.solver_mode == "both" and run.eigen_leg_ok
                    else "same gap"))
    if run.solver_mode in ("eigenvalue", "both") and run.eigenvalues_eig is not None:
        # NaN when the largest-real-part solve failed on an operator too large
        # for the dense fallback (_solve_leading), or when no eigenpair of the
        # requested channel could be obtained (_channel_eigenpairs)
        eigen_converged = bool(run.eigen_leg_ok)

    so_weights = None
    so_gap_comments = None
    if run.spin_orbital_mode:
        so_out = _so_output_record(
            run.output_dir, run.gap_file, run.norb_phys, run.sigma_result, run.eigenvalues_eig,
            run.eigenvectors_eig,
            run.eigenvalue_match, run.kx_array, run.ky_array, run.kz_array,
            sz_residual=run.so_sz_residual, provenance_members=run.so_members,
            eigen_converged=eigen_converged, pole_report=run.pole)
        run.bond_provenance, so_weights, so_gap_comments = so_out
    elif run.pole is not None and run.pole.past:
        # issue #397: eigenvalue.dat only (gap.dat of this path has one
        # column header and no comment lines)
        run.bond_provenance = dict(run.bond_provenance or {})
        run.bond_provenance.update(run.pole.text_members())

    _save_results(
        run.output_dir, run.sigma_result, run.eigenvalue_iter, run.eigenvalues_eig,
        run.kx_array, run.ky_array, run.kz_array,
        gap_file=run.gap_file, eigenvalue_file=run.eigenvalue_file,
        eigenvalue_match=run.eigenvalue_match,
        provenance=run.bond_provenance,
        eigenvalue_note=eigenvalue_note,
        eigenvalue_weights=so_weights,
        gap_comments=so_gap_comments,
        eigen_converged=eigen_converged,
        iteration_converged=iteration_converged,
        analysis_note=run.analysis_note,
        leading_eigenvalue=(
            (complex(run.channel_lead) if run.eigen_leg_ok
             else complex(np.nan, np.nan))
            if run.eigenvalues_eig is not None and run.channel_lead is not None
            else None),
    )

    logger.info("=== Done ===")
    # the reported leading eigenvalue -- the eigenvalue analysis' for
    # solver_mode "eigenvalue" and "both", the iteration's for "iteration";
    # NaN when it could not be determined. main() turns NaN into exit 3.
    if run.eigen_leading is not None:
        return run.eigen_leading
    return float(np.real(run.eigenvalue_iter))


_SO_BOND_B1_INFO = (
    "bond_channels = true: no off-site row is declared, so B = 1 and the bond vertex is "
    "the on-site spin-orbital vertex")
_SO_BOND_PAIRLIFT_INFO = (
    "off-site PairLift is included in the spin-orbital bond vertex (the non-spin-orbital "
    "bond paths omit it: it has no spin/charge content)")
_SO_BOND_RPA_LADDER = (
    "[eliashberg] bond_channels=true in spin-orbital mode is a STATIC RPA-ladder bond "
    "dressing on the BARE Green function built from the Transfer (and Extern) input. It "
    "demonstrates the qualitative V-dependence of the pairing eigenvalue; it is NOT a "
    "conserving FLEX result (the bond chi-bar is built here at RPA-ladder level), so "
    "absolute lambda values are not comparable with FLEX/dynamic references.")
#: WARNING of a run on a Green function read from ``bond_green`` (``%s`` path)
_SO_BOND_RPA_LADDER_BORROWED = (
    "[eliashberg] bond_channels=true in spin-orbital mode is a STATIC RPA-ladder bond "
    "dressing on the Green function read from bond_green = '%s' (its approximation level, "
    "e.g. FLEX-dressed, is that of the file). The bond chi-bar is built here from that "
    "Green function at RPA-ladder level; it is NOT the bond susceptibility of the run that "
    "wrote the file, so absolute lambda values are not comparable with FLEX/dynamic "
    "references.")
#: the eigenvalue.dat note of a power iteration with no gap space (no
#: sector was iterated; the format field is solver_mode)
_SO_BOND_NO_ITERATION = (
    "solver_mode='{}': no pair-S_z sector has a fermion-antisymmetric gap space on this k "
    "grid, so no power iteration ran; NO eigenvalue is reported (the value below is NaN) "
    "and the gap written is zeros (gap_status = \"none\").")
_SO_BOND_EMPTY_GAP = (
    "spin-orbital bond pairing: no pair-S_z sector has a fermion-antisymmetric gap space "
    "on this k grid; no gap is reported (gap_status = \"none\")")


def _so_bond_has_offsite_pairlift(compiled):
    """Whether a nonzero record of ``compiled`` is an off-site PairLift (a
    nonzero cell)."""
    return any(str(r["type"]) == "PairLift" and bool(np.any(np.asarray(r["cells"]) != 0))
               for r in compiled.records)


def _solve_so_bond_static(input_dict, *, so_run, cfg, epsilon_k, eli_param, norb_phys, beta,
                          nmat, filling, shape, cell, kx_array, ky_array, kz_array,
                          output_dir, gap_file, eigenvalue_file, solver_mode,
                          num_eigenvalues, eigenvalue_method, max_iter, alpha, tol,
                          init_gap_mode):
    """The static spin-orbital Eliashberg solve with bond-resolved channels
    (``[eliashberg] bond_channels = true``), from the run's band
    ``epsilon_k`` on: the admission, the Green function, the operator, the
    solve and both outputs. Returns the reported leading eigenvalue (NaN when
    it is not certified).

    The admission (:func:`_admit_so_bond_static`) decides the layout and the
    memory before any bond array is allocated; the operator
    (:func:`_build_so_bond_operator`) is one kernel on the flat gap (dense)
    or one operator per pair-S_z sector (S_z-packed). The legs that run are
    those of ``solver_mode``: the eigenvalue analysis for ``"eigenvalue"``
    and ``"both"``, the power iteration (from the antisymmetric part of
    ``init_gap``) for ``"iteration"`` and ``"both"``; :func:`_so_bond_report`
    makes the one report of both layouts. ``gap.npz``
    (:func:`_so_output_record`, the stage ``sc_so_bond_static``) and
    ``eigenvalue.dat`` (:func:`_save_results`, with the bond provenance
    lines) are written from that report."""
    nd = 2 * norb_phys
    gap_shape = (nd, nd) + tuple(shape)
    from hwave.solver import so_pairing
    shape = tuple(int(x) for x in shape)
    topo = so_run.bond.topo
    n_channels = len(topo.delta_r)
    delta_r_text = str([[int(x) for x in dr] for dr in topo.delta_r])
    logger.info("Bond channels: B = %d, Delta r = %s", n_channels, delta_r_text)
    if n_channels == 1:
        logger.info(_SO_BOND_B1_INFO)
    elif _so_bond_has_offsite_pairlift(so_run.context.compiled):
        logger.info(_SO_BOND_PAIRLIFT_INFO)
    if cfg.green is None:
        logger.warning(_SO_BOND_RPA_LADDER)

    raw_shift = eli_param.get("spectral_shift")
    admission = _admit_so_bond_static(
        so_run, cfg=cfg, cell=cell, nmat=nmat, nd=nd, shape=shape, solver_mode=solver_mode,
        num_eigenvalues=num_eigenvalues, max_iter=max_iter, spectral_shift=raw_shift,
        eigenvalue_method=eigenvalue_method, log=logger)
    logger.info("Calculating Green's function G(k, iwn) (spin-orbital bond)...")
    so_green = _so_bond_green(epsilon_k, so_run, norb_phys=norb_phys, filling=filling,
                              beta=beta, nmat=nmat, coeff_tail=cfg.coeff_tail,
                              bond_green=cfg.green, coeff_tail_source=cfg.coeff_tail_source)
    if cfg.green is not None:
        # after the file is accepted: a refused file logs no ladder text
        logger.warning(_SO_BOND_RPA_LADDER_BORROWED, cfg.green)
    logger.info("mu = {:.6f}".format(so_green.mu))
    logger.info("Building the spin-orbital bond pairing operator...")
    static = _build_so_bond_operator(so_run, admission, so_green, beta=beta, nmat=nmat,
                                     g2_tail=cfg.g2_tail, norb_phys=norb_phys)

    # --- the legs of solver_mode ---
    run_eigen = solver_mode in ("eigenvalue", "both")
    run_iter = solver_mode in ("iteration", "both")
    eigen = None
    iteration = None
    iteration_shift = None
    info_i = {}
    if run_iter:
        iteration_shift = _resolve_spectral_shift(raw_shift, "iteration")
        sigma_init = so_pairing.so_initial_gap(init_gap_mode, norb_phys,
                                               kx_array, ky_array, kz_array)
        sigma_init = _project_gap_parity(sigma_init, "triplet")
        if np.linalg.norm(sigma_init) == 0.0:
            raise ValueError(
                "[eliashberg] init_gap = {!r} has no fermion-antisymmetric "
                "component on this k grid; choose another init_gap.".format(
                    init_gap_mode))
        sigma_init = sigma_init / np.linalg.norm(sigma_init)
    if run_eigen:
        eigen_shift = _resolve_spectral_shift(raw_shift, "eigenvalue")
        sigma_shift = eli_param.get("sigma_shift")
    if static.layout == "dense":
        if run_eigen:
            logger.info("=== Eigenvalue analysis ===")
            info_e = {}
            vals, gaps = _so_solve_eigenvalue(static.operator, static.basis, num_eigenvalues,
                                              "arnoldi", sigma_shift=sigma_shift,
                                              spectral_shift=eigen_shift, info_out=info_e)
            eigen = EigenLeg.from_dense(vals, gaps, selection=info_e["selection"])
        if run_iter:
            logger.info("=== Self-consistent iteration ===")
            gap, val, conv, n_iter = _so_solve_iteration(
                static.operator, static.basis, sigma_init, max_iter, alpha, tol,
                spectral_shift=iteration_shift, info_out=info_i)
            iteration = IterationLeg.from_dense(gap, val, conv, n_iter, info_i)
    else:
        ops = tuple(static.kernel.sector_op(p) for p in (1, 0, -1))
        if run_eigen:
            logger.info("=== Eigenvalue analysis (per pair-S_z sector) ===")
            if sigma_shift is not None:
                logger.warning(_SIGMA_SHIFT_IGNORED)
            eigen = EigenLeg.from_sectors(_so_solve_sectors(
                ops, num_eigenvalues, "arnoldi", gap_shape=gap_shape,
                spectral_shift=eigen_shift))
        if run_iter:
            logger.info("=== Self-consistent iteration (per pair-S_z sector) ===")
            iteration = IterationLeg.from_sectors(_so_iterate_sectors(
                ops, sigma_init, gap_shape=gap_shape, max_iter=max_iter, alpha=alpha,
                tol=tol, spectral_shift=iteration_shift))
            # the note describes the reported sector's iteration
            info_i = iteration.info or {}
    report = _so_bond_report(solver_mode, eigen, iteration, gap_shape=gap_shape)

    # round-off guards: the bases make every gap antisymmetric by construction
    if (iteration is not None and iteration.gap is not None
            and not _so_is_antisymmetric(iteration.gap)):
        raise ValueError(
            "[mode] enable_spin_orbital = true: the power iteration "
            "returned a gap that is not fermion-antisymmetric "
            "(Delta_AB(k) = -Delta_BA(-k)) to round-off; it is not "
            "written.")
    eigenvalue_match = None
    if len(report.vals):
        eigenvalue_match = np.array([_so_is_antisymmetric(g) for g in report.gaps])
        _so_check_antisymmetric_eigenpairs(report.vals, eigenvalue_match)
        logger.info("Leading eigenvalues:")
        for i, ev in enumerate(report.vals):
            logger.info("  {:3d}: {:.6f} (|ev| = {:.6f}, pair S_z sector {})".format(
                i, ev.real, abs(ev), int(report.pp_sectors[i])))
    # the empty-space WARNING needs an empty space: no gap is reported also
    # when a sector with a gap space failed
    if static.layout == "dense":
        gap_space_empty = static.basis.dim == 0
    else:
        gap_space_empty = all(op.basis.dim == 0 for op in ops)
    if report.gap_status == "none" and not len(report.vals) and gap_space_empty:
        logger.warning(_SO_BOND_EMPTY_GAP)
    logger.info("spin-orbital bond pairing: lambda = %s (gap_status = %s, selection = %s)",
                report.reported, report.gap_status, report.selection)

    # --- outputs ---
    # the state of the Green function the kernel used: the run's own for the
    # band's G, the producer's recorded state for a borrowed one
    if so_green.state is not None:
        state = so_green.state
    else:
        state = _so_own_state(so_green.eigenvalues, beta, so_green.mu, nmat,
                              so_run.state.target)
    members = _so_writer_members("sc_so_bond_static", _SO_BOND_STATIC_LABEL, so_run,
                                 so_green.fp_green, state, bond=so_run.bond.inputs,
                                 fp_green_source=so_green.fp_green_source)
    block_layout, layout_reason = static.layout, static.layout_reason
    sz_residual = max(static.r_V, static.r_G)
    pole = static.pole
    # the operator (its kernel, V and G2) and the Green function carrier are
    # not needed by the outputs: release them before the archive is written
    # (the packed kernel's cached sector operators refer back to it: drop
    # them, so the kernel is freed at once, not at the next collection)
    if block_layout == "sz_packed":
        static.kernel.drop_sector_ops()
    borrowed_lines = None
    if cfg.green is not None:
        borrowed_lines = {"bond_green": str(cfg.green),
                          "bond_coeff_tail_applied": repr(float(
                              so_green.carrier.coeff_tail_applied))}
        if so_green.leak is not None:
            borrowed_lines["bond_green_leak"] = "%.3e" % so_green.leak
        if so_green.scf_converged is not None:
            borrowed_lines["bond_green_scf_converged"] = (
                "true" if so_green.scf_converged else "false")
    del static, so_green
    ops = None
    prov, weights, gap_comments = _so_output_record(
        output_dir, gap_file, norb_phys, None, None, None, eigenvalue_match,
        kx_array, ky_array, kz_array, sz_residual=sz_residual,
        provenance_members=members, bond_report=report, block_layout=block_layout,
        pole_report=pole)
    bond_lines = {
        "bond_channels": "true",
        "bond_n_channels": str(n_channels),
        "bond_delta_r": delta_r_text,
        "bond_max_shells": ("unset" if cfg.max_shells is None
                            else str(int(cfg.max_shells))),
        "so_bond_layout": block_layout,
        "so_bond_layout_reason": layout_reason,
        "bond_memory_cap": admission.cap_summary,
        "g2_tail": "true" if cfg.g2_tail else "false",
        "bond_coeff_tail": repr(float(cfg.coeff_tail)),
        "bond_coeff_tail_source": str(cfg.coeff_tail_source),
        "approximation": ("static RPA-ladder bond dressing" if borrowed_lines is None
                          else "static RPA-ladder bond dressing on a borrowed Green "
                          "function"),
        "gap_status": str(report.gap_status),
        "pp_sector": str(int(report.pp_sector)),
        "selection": str(report.selection),
    }
    # iteration_converged ("both" only) is written by _save_results, after
    # "# Iteration eigenvalue"
    if borrowed_lines:
        bond_lines.update(borrowed_lines)
    clash = sorted(set(bond_lines) & set(prov))
    if clash:
        raise RuntimeError("_solve_so_bond_static: provenance keys written twice: "
                           "{}".format(clash))
    prov.update(bond_lines)

    # the number under "# Iteration eigenvalue": the reported value, or the
    # power iteration's in "both"
    iteration_ok = None
    eigenvalue_note = None
    if run_iter:
        iteration_ok = (report.eigen_converged if solver_mode == "iteration"
                        else bool(report.iteration_converged))
        if iteration.gap is None:
            eigenvalue_note = _SO_BOND_NO_ITERATION.format(solver_mode)
        elif iteration_shift is not None or not iteration_ok:
            eigenvalue_note = _shifted_eigenvalue_note(
                solver_mode, iteration_shift, iteration_ok, iteration.n_iter, info_i,
                sector=(_pp_label(iteration.pp_sector)
                        if block_layout == "sz_packed" else None),
                gap_from_eigen=solver_mode == "both" and report.eigen_converged)
    if solver_mode == "both":
        number = float(np.real(iteration.value)) if iteration_ok else float("nan")
    else:
        number = report.reported
    leading = None
    if run_eigen:
        leading = (complex(eigen.leading) if report.eigen_converged
                   else complex(np.nan, np.nan))
    _save_results(
        output_dir, report.gap, number, report.vals if run_eigen else None,
        kx_array, ky_array, kz_array, gap_file=gap_file, eigenvalue_file=eigenvalue_file,
        eigenvalue_match=eigenvalue_match, provenance=prov,
        eigenvalue_note=eigenvalue_note, eigenvalue_weights=weights,
        gap_comments=gap_comments, eigen_converged=report.eigen_converged,
        iteration_converged=report.iteration_converged, analysis_note=None,
        leading_eigenvalue=leading)
    logger.info("=== Done ===")
    return report.reported



def _canonicalize_interaction_table(input_dict):
    """``input_dict`` with its ``[file.input.interaction]`` keys in their
    canonical spelling (they are case-insensitive), so that every reader of
    the table below sees one spelling. The ``input_dict -> file -> input``
    spine is shallow-copied: the caller's dictionaries are not rewritten.
    Two keys that differ only in case raise ValueError."""
    from hwave.qlmsio.keys import canonicalize_interaction_keys
    fin = (input_dict.get("file") or {}).get("input")
    if not (isinstance(fin, dict) and "interaction" in fin):
        return input_dict
    fin = dict(fin)
    fin["interaction"] = canonicalize_interaction_keys(fin["interaction"])
    out = dict(input_dict)
    out["file"] = dict(input_dict["file"])
    out["file"]["input"] = fin
    return out


def calc_eliashberg(input_dict):
    """Main calculation orchestration for linearized Eliashberg equation.

    Supports ``[eliashberg] gpu = true`` for both ``frequency = "static"`` and
    ``"dynamic"``: the kernel matvec/matmat runs on the GPU (CuPy) while the
    host eigensolvers (ARPACK/power/subspace/shift-invert) consume host arrays.
    Falls back to CPU with a warning when CuPy/CUDA is unusable, unless
    ``gpu_required = true`` (then it fails fast).

    Parameters
    ----------
    input_dict : dict
        Parsed TOML configuration dictionary.

    Returns
    -------
    float
        The reported leading eigenvalue lambda: the eigenvalue analysis' for
        ``solver_mode = "eigenvalue"`` (the default) and ``"both"``, the power
        iteration's for ``"iteration"``; ``NaN`` when it could not be
        determined (``eigen_converged = false`` in the outputs; the
        ``hwave_sc`` command then exits with status 3). The dynamic and
        spin-orbital entries return the same quantity. (Earlier versions
        returned None from the static path.)
    """
    # --- Parse parameters ---
    # [mode] enable_spin_orbital (issue #83): the static entry solves the
    # spin-orbital gap equation; every combination it does not support is
    # refused here, before any file is read (check_so_config), and after the
    # interaction files are read (check_so_supported, _read_model).
    input_dict = canonicalize_shape_keys(
        _canonicalize_interaction_table(input_dict))
    check_interaction_keys(
        ((input_dict.get("file") or {}).get("input") or {}).get("interaction"))
    spin_orbital_mode = _resolve_spin_orbital_flag(input_dict)
    if not spin_orbital_mode:
        # the spin-orbital readers ignore case themselves, and name a refused
        # key as it is spelled
        input_dict = canonicalize_eliashberg_keys(input_dict)
    read_max_iter(input_dict.get("eliashberg"))
    read_num_eigenvalues(input_dict.get("eliashberg"))
    unused = unused_key_messages(input_dict)
    if unused:
        logger.warning("Configuration keys to correct for hwave_sc:\n  %s",
                       "\n  ".join(unused))
    if spin_orbital_mode:
        from hwave.solver import so_pairing
        so_pairing.check_so_config(input_dict)
        if so_pairing.so_frequency(input_dict) == "dynamic":
            # the spin-orbital dynamic solver (issue #284); [eliashberg] is
            # read case-insensitively there, as the checks above read it
            from hwave.solver.eliashberg import dynamic_so as eliashberg_dynamic_so
            return eliashberg_dynamic_so.solve_dynamic_so(input_dict)
    run = _read_mode_params(input_dict, spin_orbital_mode)

    # Dispatch to dynamic Eliashberg if requested (a spin-orbital run was
    # dispatched above: _eliashberg_frequency looks up the exact key)
    if not spin_orbital_mode and _eliashberg_frequency(input_dict) == "dynamic":
        _validate_dynamic_prereqs(input_dict)
        _warn_one_body_band_ignored(input_dict, 'frequency = "dynamic"')
        if _bond_bool_option(run.eli_param, "bond_channels", False):
            # bond-resolved dynamic pairing kernel, fed by the FLEX run's
            # bond archive (the on-site solver below reads chiq_s/chiq_c)
            from hwave.solver.eliashberg import bond_io as eliashberg_bond_io
            return eliashberg_bond_io.solve_dynamic_bond(input_dict)
        from hwave.solver.eliashberg import dynamic as eliashberg_dynamic
        return eliashberg_dynamic.solve_dynamic(input_dict)

    _read_static_options(run)
    _read_model(run)
    _check_bond_and_archives(run)
    _prepare_band(run)
    _build_hamiltonian(run)
    if run.spin_orbital_mode and run.so_bond_cfg.use_bond:
        # the static spin-orbital bond path: its own Green function (and
        # mu), operator, solve and outputs; none of the stages below runs
        return _solve_so_bond_static(
            run.input_dict, so_run=run.so_run, cfg=run.so_bond_cfg, epsilon_k=run.epsilon_k,
            eli_param=run.eli_param, norb_phys=run.norb_phys, beta=run.beta, nmat=run.nmat,
            filling=run.n_filling, shape=(run.Nx, run.Ny, run.Nz), cell=run.geom_info["rvec"],
            kx_array=run.kx_array, ky_array=run.ky_array, kz_array=run.kz_array,
            output_dir=run.output_dir, gap_file=run.gap_file,
            eigenvalue_file=run.eigenvalue_file, solver_mode=run.solver_mode,
            num_eigenvalues=run.num_eigenvalues, eigenvalue_method=run.eigenvalue_method,
            max_iter=run.max_iter, alpha=run.alpha, tol=run.tol, init_gap_mode=run.init_gap_mode)
    _build_one_body(run)
    _build_pairing_vertex(run)
    _build_g2_and_seed(run)
    _prepare_solvers(run)
    _iteration_leg(run)
    _eigenvalue_leg(run)
    _attribute_lambda(run)
    return _write_results(run)


def main():
    """Command-line interface for the Eliashberg equation solver."""
    import tomli
    import argparse
    from requests.structures import CaseInsensitiveDict

    parser = argparse.ArgumentParser(
        description="Linearized Eliashberg equation solver (post-tool for H-wave RPA)",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    parser.add_argument("input", type=str, help="input TOML file (same as RPA input + [eliashberg] section)")
    parser.add_argument("-q", "--quiet", action="store_true", help="suppress output")
    parser.add_argument(
        "-v", "--version", action="version",
        version="hwave_sc v{}".format(hwave.__version__),
    )
    args = parser.parse_args()

    # Setup logging
    log_level = logging.WARNING if args.quiet else logging.INFO
    logging.basicConfig(level=log_level, format="%(name)s: %(message)s")

    file_toml = args.input
    if not os.path.exists(file_toml):
        logger.error("Input file does not exist: {}".format(file_toml))
        sys.exit(1)

    with open(file_toml, "rb") as f:
        input_dict = tomli.load(f)

    lam = calc_eliashberg(input_dict)
    if lam is None:
        logger.error("The calculation returned no eigenvalue: nothing was solved.")
        sys.exit(1)
    if isinstance(lam, float) and np.isnan(lam):
        # the outputs are written (lambda = NaN, eigen_converged = false);
        # a script or job chain must still see that no eigenvalue exists
        eli_param = CaseInsensitiveDict(input_dict.get("eliashberg", {}))
        logger.error(
            "The Eliashberg eigen-solver did not converge: no leading "
            "eigenvalue was obtained (written as NaN with eigen_converged = "
            "false). %s. Exit status %d.",
            _unconverged_advice(eli_param.get("solver_mode", DEFAULT_SOLVER_MODE),
                                eli_param.get("eigenvalue_method", "arnoldi"),
                                eli_param.get("max_iter")),
            EXIT_EIGEN_NOT_CONVERGED)
        sys.exit(EXIT_EIGEN_NOT_CONVERGED)
