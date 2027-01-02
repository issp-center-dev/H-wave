"""``hwave`` checks the values of its input before a solver exists
(``hwave.input_values``, issue #376). The solvers keep their own checks for
programs that use them directly; ``solver_checks_only`` lets a test reach
those through ``qlms.run``."""
from unittest import mock

from hwave import input_spec, input_values


def solver_checks_only():
    """A context manager and decorator: only the names of sections and keys
    are checked before the solver starts."""
    return mock.patch.object(input_values, "checked", input_spec.checked)
