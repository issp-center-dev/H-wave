"""Comparison of two calculations that perform the same arithmetic.

Such results agree bit for bit, and the tests ask for exactly that, except
where numpy itself does not repeat a complex product. numpy 1.26 on arm64
takes another code path, with other rounding, when the output array starts
where an input array ends (or the reverse). The macOS allocator places arrays
that way at random. On such a build the helpers below accept differences at
the level of rounding; everywhere else they are exact.
"""
import re
import sys
import unittest

import numpy as np

#: accepted difference, relative to the largest magnitude of the array, where
#: a complex product is not repeatable. The solvers amplify the rounding of
#: one product, so this is far above the machine epsilon.
ROUNDING = 1e-12

#: absolute part of the accepted difference: a residual or a leakage is itself
#: the rounding left over from quantities of order one
FLOOR = 1e-14


def _product_depends_on_placement():
    """Whether ``a * b`` changes when the output directly follows ``a``."""
    n = 64
    rng = np.random.default_rng(0)
    a, b = rng.standard_normal((2, n)) + 1j * rng.standard_normal((2, n))
    results = []
    for gap in (0, 8):
        buf = np.empty(2 * n + gap, dtype=complex)
        buf[:n] = a
        out = buf[n + gap:]
        np.multiply(buf[:n], b, out=out)
        results.append(out.copy())
    return not np.array_equal(*results)


#: other allocators keep a header between two blocks, so there the arrays of
#: two separate calculations never touch and the results do repeat
REPEATABLE = not (sys.platform == "darwin" and _product_depends_on_placement())


def _tolerance(want):
    finite = np.abs(want[np.isfinite(want)])
    return FLOOR + (ROUNDING * float(finite.max()) if finite.size else 0.0)


def _exact(a, b):
    return REPEATABLE or a.dtype.kind not in "fc" or b.dtype.kind not in "fc"


def same_values(got, want):
    """``np.array_equal``, up to rounding where products are not repeatable."""
    got, want = np.asarray(got), np.asarray(want)
    if _exact(got, want):
        return np.array_equal(got, want)
    return got.shape == want.shape and bool(
        np.allclose(got, want, rtol=0, atol=_tolerance(want)))


def assert_same_values(got, want, err_msg=""):
    """``np.testing.assert_array_equal``, up to rounding where products are
    not repeatable."""
    got, want = np.asarray(got), np.asarray(want)
    if _exact(got, want):
        np.testing.assert_array_equal(got, want, err_msg=err_msg)
    else:
        if want.ndim:  # assert_allclose would broadcast a scalar
            np.testing.assert_equal(got.shape, want.shape, err_msg=err_msg)
        np.testing.assert_allclose(got, want, rtol=0, atol=_tolerance(want),
                                   err_msg=err_msg)


def gap_sign(got, want):
    """The factor (1 or -1) that brings the gap function ``got`` to the sign of
    ``want``. The solver fixes the sign at the largest component; where several
    are equally large by symmetry, rounding decides between them. Always 1
    where products are repeatable."""
    if REPEATABLE:
        return 1
    return -1 if np.vdot(want, got).real < 0 else 1


_NUMBER = re.compile(r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?")


def assert_same_text(got, want, msg=None):
    """Equal output text (``str`` or ``bytes``). Where products are not
    repeatable, the decimal numbers in it are compared up to rounding and
    the rest exactly."""
    case = unittest.TestCase()
    if REPEATABLE or got == want:
        case.assertEqual(got, want, msg)
        return
    if isinstance(want, bytes):
        got, want = got.decode(), want.decode()
    case.assertEqual(len(got.splitlines()), len(want.splitlines()), msg)
    for a, b in zip(got.splitlines(), want.splitlines()):
        # a minus sign can take the place of a space
        case.assertEqual(_NUMBER.sub("#", a).split(), _NUMBER.sub("#", b).split(), msg)
        for x, y in zip(_NUMBER.findall(a), _NUMBER.findall(b)):
            # 1e-7: the last printed digit of a "%.8e" value can flip
            case.assertAlmostEqual(float(x), float(y), msg="{}\n{}".format(a, b),
                                   delta=1e-7 * abs(float(y)) + ROUNDING)
