"""The configuration keys hwave_sc knows, and the checks of an input
against them (issue #335): an unknown ``[file.input.interaction]`` key is
refused, an ``[eliashberg]``, ``[mode]`` or ``[mode.param]`` key that hwave_sc
does not find under that name is reported.

The names are listed here instead of being recorded while the run reads them
(as ``hwave`` does for ``[mode.param]``): the hwave_sc stages copy their
tables, and one input file serves ``hwave`` and ``hwave_sc``, so a key that
only the other program reads is not a mistake. ``tests/test_sc_unknown_keys.py``
checks the lists against the keys the sources read.
"""
from hwave.qlmsio.keys import KSPACE_KEYS, canonical_key

#: Every key of ``[eliashberg]``. A new option must be added here.
ELIASHBERG_KEYS = (
    "accept_up_block_only", "alpha", "bond_channels", "bond_coeff_tail",
    "bond_diagnostics", "bond_green", "bond_max_shells", "bond_memory_cap_gb",
    "bond_precondition_atol", "bond_precondition_dense_limit",
    "bond_precondition_rtol", "chi0q_mode", "chi0q_tensor", "convergence_tol",
    "eigenvalue_method", "fft_workers", "flex_bond_archive", "flex_chi0q",
    "flex_chi_c", "flex_chi_s", "flex_chiq", "flex_green", "flex_sigma",
    "frequency", "g2_tail", "gpu", "gpu_required", "init_gap", "ir_fit_tol",
    "ir_keep_static_chi", "ir_tol", "ir_wmax", "matsubara_basis", "max_iter",
    "mem_limit_gb", "num_eigenvalues", "output_eigenvalue", "output_gap",
    "pairing_type", "parity_leakage_tol", "seed_eigenvector", "sigma_shift",
    "so_bond_layout", "solver_mode", "spectral_shift", "spin_free_tol",
    "zero_chi_c", "zero_chi_s")

#: ``[eliashberg]`` keys read in any case outside spin-orbital mode too (in
#: spin-orbital mode the whole table is).
_ANY_CASE_ELIASHBERG_KEYS = ("g2_tail", "spin_free_tol")

#: Every key of ``[mode.param]``, of all solvers and hwave_sc.
PARAM_KEYS = (
    "2Sz", "CellShape", "EPS", "IterationMax", "Mix", "Ncond",
    "Ncond_round_mode", "Nelec", "Nmat", "Nsite", "RndSeed", "SubShape", "T",
    "anderson_depth", "coeff_extern", "coeff_tail", "ene_cutoff",
    "fft_workers", "filling", "flex_guard_policy", "flex_hartree_fock",
    "flex_hf_density_tol", "flex_hf_double_counting", "flex_pair_space",
    "flex_second_order", "flex_sigma_hermitian_projection",
    "flex_stoner_cap", "gpu", "gpu_required", "hermite_tolerance", "ir_tol",
    "ir_wmax", "longitudinal_bond_channels", "longitudinal_bond_cond_tol",
    "longitudinal_bond_freq_batch", "longitudinal_bond_guard_exact",
    "longitudinal_bond_guard_freqs", "longitudinal_bond_half_grid",
    "longitudinal_bond_max_shells", "longitudinal_bond_memory_cap_gb",
    "longitudinal_bond_output_full", "longitudinal_bond_output_layout",
    "longitudinal_bond_pairing", "longitudinal_bond_store",
    "matsubara_basis", "matsubara_frequency", "mixing_scheme", "mu",
    "orbital_site", "sigma_init_on_error", "so_bond_layout",
    "spinful_vertex_exchange", "strict_hermite", "transverse_bond_channels",
    "transverse_bond_max_shells", "transverse_bond_memory_cap_gb",
    "trustme_interaction_range", "write_densified")

#: ``[mode.param]`` keys hwave_sc looks up with their exact case. The RPA
#: solver behind ``chi0q_mode = "calc"`` ignores case, so another spelling
#: reaches one part of the calculation only.
_EXACT_CASE_PARAM_KEYS = ("T", "Nmat", "filling", "mu", "coeff_tail")


def check_interaction_keys(table):
    """Raise ValueError for the ``[file.input.interaction]`` keys that no
    k-space reader knows (their case is ignored): the interaction they were
    meant to declare would be left out of the calculation."""
    unknown = [key for key in table or {} if canonical_key(key) not in KSPACE_KEYS]
    if unknown:
        raise ValueError(
            "[file.input.interaction] unknown key(s): {}. The keys are {} "
            "(case-insensitive).".format(
                ", ".join(repr(key) for key in unknown), ", ".join(KSPACE_KEYS)))


def _other_case(table, names):
    """``(key, name)`` of the ``table`` keys that differ from one of
    ``names`` only in case."""
    lower = {name.lower(): name for name in names}
    return [(key, lower[key.lower()]) for key in table
            if key.lower() in lower and key != lower[key.lower()]]


def unused_key_messages(input_dict, spin_orbital_mode):
    """Messages for the keys of ``[mode]``, ``[mode.param]`` and
    ``[eliashberg]`` to correct: a name no solver knows, a key in the wrong
    table, or a key in a case the hwave_sc lookup misses. A valid key without
    effect in the chosen mode is not listed. The case is checked in a plain
    dict, what a TOML file gives, and not in a case-insensitive mapping."""
    from collections.abc import Mapping
    from hwave.qlms import MODE_TABLE_KEYS, check_mode_tables
    mode = input_dict.get("mode") or {}
    # hwave_sc reads this [mode] key in any case
    messages = check_mode_tables({
        key: value for key, value in mode.items()
        if key.lower() != "enable_spin_orbital"})

    param = mode.get("param")
    if isinstance(param, Mapping):
        # the [mode] keys found here are reported by check_mode_tables
        known = {key.lower() for key in PARAM_KEYS + MODE_TABLE_KEYS}
        unknown = [key for key in param if key.lower() not in known]
        if unknown:
            messages.append("[mode.param] unknown key(s): {}.".format(
                ", ".join(repr(key) for key in sorted(unknown))))
        if isinstance(param, dict):
            messages += [
                "[mode.param] {!r}: hwave_sc looks up {!r} with this exact case and "
                "misses the key, but the chi0q calculation of chi0q_mode = \"calc\" "
                "ignores case and may use it. Write {!r} only.".format(key, name, name)
                for key, name in _other_case(param, _EXACT_CASE_PARAM_KEYS)]

    eli = input_dict.get("eliashberg")
    if isinstance(eli, Mapping):
        known = {key.lower() for key in ELIASHBERG_KEYS}
        unknown = [key for key in eli if key.lower() not in known]
        if unknown:
            messages.append("[eliashberg] unknown key(s): {}.".format(
                ", ".join(repr(key) for key in sorted(unknown))))
        if not spin_orbital_mode and isinstance(eli, dict):
            exact = [key for key in ELIASHBERG_KEYS
                     if key not in _ANY_CASE_ELIASHBERG_KEYS]
            messages += ["[eliashberg] {!r} is not read: outside spin-orbital mode the "
                         "keys are case-sensitive, write it as {!r}.".format(key, name)
                         for key, name in _other_case(eli, exact)]
    return messages
