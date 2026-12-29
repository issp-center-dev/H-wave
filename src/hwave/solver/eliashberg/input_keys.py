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

#: Every key of ``[eliashberg]``, read in any case. A new option must be
#: added here.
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


#: The values of ``[eliashberg] solver_mode``.
SOLVER_MODES = ("iteration", "eigenvalue", "both")


def _read_integer(table, key, default):
    """``key`` of the ``[eliashberg]`` ``table`` (any case) as an int.
    Anything but an integer (``50.0`` counts as one) raises ValueError."""
    from requests.structures import CaseInsensitiveDict
    value = CaseInsensitiveDict(table or {}).get(key, default)
    try:
        ok = not isinstance(value, (bool, str)) and int(value) == value
    except (TypeError, ValueError, OverflowError):
        ok = False
    if not ok:
        raise ValueError(
            "[eliashberg] {} must be an integer, got {!r}".format(key, value))
    return int(value)


def read_max_iter(table):
    """``max_iter`` (default 1000), see :func:`_read_integer`. The entries
    call it before anything is read or computed: a quoted number would fail
    only inside the iteration loop (issue #457)."""
    return _read_integer(table, "max_iter", 1000)


def read_num_eigenvalues(table):
    """``num_eigenvalues`` (default 10), see :func:`_read_integer`. Called
    where :func:`read_max_iter` is: a quoted number would fail only in the
    eigensolver, and ARPACK can crash the interpreter on a float."""
    return _read_integer(table, "num_eigenvalues", 10)


def read_solver_mode(table):
    """``solver_mode`` of the ``[eliashberg]`` ``table`` (any case of the key;
    an absent key gives ``DEFAULT_SOLVER_MODE``). The value must be one of
    ``SOLVER_MODES`` in this exact spelling, else ValueError: an unknown one
    selected no solver on the static path, which then ended without a result,
    and the eigenvalue solver on the dynamic one."""
    from requests.structures import CaseInsensitiveDict
    from hwave.solver.eliashberg.static import DEFAULT_SOLVER_MODE
    value = CaseInsensitiveDict(table or {}).get("solver_mode", DEFAULT_SOLVER_MODE)
    if value not in SOLVER_MODES:
        raise ValueError("[eliashberg] solver_mode must be one of {}, got {!r}".format(
            ", ".join('"{}"'.format(mode) for mode in SOLVER_MODES), value))
    return value


def canonicalize_eliashberg_table(table):
    """``table`` with the known ``[eliashberg]`` keys in their canonical
    spelling (they are case-insensitive). Returns ``table`` itself when it is
    already canonical, a plain dict otherwise. Two spellings of one known key
    raise ValueError (one would be ignored); unknown keys are kept as they
    are."""
    lower = {name.lower(): name for name in ELIASHBERG_KEYS}
    spellings = {}
    for key in table:
        spellings.setdefault(lower.get(str(key).lower(), key), []).append(key)
    for name, group in spellings.items():
        if len(group) > 1:
            raise ValueError(
                "[eliashberg] {} is given more than once with different "
                "spellings ({}); keys are case-insensitive.".format(
                    name, ", ".join(repr(key) for key in group)))
    if all(name == group[0] for name, group in spellings.items()):
        return table
    return {name: table[group[0]] for name, group in spellings.items()}


def canonicalize_eliashberg_keys(input_dict):
    """``input_dict`` with its ``[eliashberg]`` table in the canonical
    spelling (:func:`canonicalize_eliashberg_table`), so that every lookup
    below sees one spelling; the caller's dictionaries are not rewritten."""
    from collections.abc import Mapping
    table = input_dict.get("eliashberg")
    if not isinstance(table, Mapping):
        return input_dict
    fixed = canonicalize_eliashberg_table(table)
    if fixed is table:
        return input_dict
    out = dict(input_dict)
    out["eliashberg"] = fixed
    return out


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


def unused_key_messages(input_dict):
    """Messages for the keys of ``[mode]``, ``[mode.param]`` and
    ``[eliashberg]`` to correct: a name no solver knows, a key in the wrong
    table, or a ``[mode.param]`` key in a case the hwave_sc lookup misses. A
    valid key without effect in the chosen mode is not listed. The case is
    checked in a plain dict, what a TOML file gives, and not in a
    case-insensitive mapping."""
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
    return messages
