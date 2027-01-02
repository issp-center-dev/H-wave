"""The checks of ``[eliashberg]`` values that the static and the dynamic
solver share. The names of the keys are in :mod:`hwave.input_spec`."""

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
