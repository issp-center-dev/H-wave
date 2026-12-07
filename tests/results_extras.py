"""The guard of the tests that need an optional extra of H-wave.

A test that needs an extra calls ``need(self, "export")`` first. Without the
extra (a distribution missing, too old or too new) the test is skipped with
the reason, or fails when the environment variable ``HWAVE_REQUIRE_EXTRAS``
is ``"1"``: CI installs the extras and sets it, so a test that would silently
skip there fails instead.
"""
import os

from hwave.results._optional import check_extra

#: the environment variable that turns a missing extra into a failure
REQUIRE_ENV = "HWAVE_REQUIRE_EXTRAS"


def need(case, extra):
    """Skip (or, under ``HWAVE_REQUIRE_EXTRAS=1``, fail) ``case`` unless every
    distribution of ``extra`` is installed within its range."""
    try:
        check_extra(extra, feature="test")
    except ImportError as exc:
        if os.environ.get(REQUIRE_ENV) == "1":
            case.fail("{} is set to 1, but {}".format(REQUIRE_ENV, exc))
        else:
            case.skipTest(str(exc))
