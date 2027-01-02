"""``hwave`` and ``hwave_sc`` check the values of their input before a solver starts
(``hwave.input_values``, issue #376). The solvers keep their own checks for
programs that use them directly; ``solver_checks_only`` lets a test reach
those through ``qlms.run`` and the entries of the Eliashberg solvers."""
from unittest import mock

from hwave import input_spec, input_values


def solver_checks_only():
    """A context manager and decorator: only the names of sections and keys
    are checked before the solver starts."""
    def checked(tables, program, logger, source=None, dynamic=False):
        return input_spec.checked(tables, program, logger, source)

    def checked_pairing(table):
        return input_spec.checked({"eliashberg": table or {}}, "hwave_sc", None)["eliashberg"]
    return mock.patch.multiple(input_values, checked=checked, checked_pairing=checked_pairing)
