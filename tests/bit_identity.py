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
#: one product (4e-13 observed after three FLEX iterations), so this is far
#: above the machine epsilon.
ROUNDING = 1e-12

#: absolute part of the accepted difference: a residual or a leakage is itself
#: the rounding left over from quantities of order one
FLOOR = 1e-14


def _product_depends_on_placement():
    """Whether ``a * b`` changes when the output directly follows ``a``."""
    n, pad = 64, 8
    rng = np.random.default_rng(0)
    values = rng.standard_normal((2, n)) + 1j * rng.standard_normal((2, n))
    results = []
    for gap in (0, pad):
        # one buffer for all three, so that b never touches the output
        buf = np.empty(3 * n + 2 * pad, dtype=complex)
        a, out, b = buf[:n], buf[n + gap:2 * n + gap], buf[2 * n + 2 * pad:]
        a[:], b[:] = values
        np.multiply(a, b, out=out)
        results.append(out.copy())
    return not np.array_equal(*results)


#: numpy 2 repeats a product wherever the arrays lie; glibc keeps a header
#: between two blocks, so on Linux two separate arrays never touch
REPEATABLE = not (sys.platform == "darwin"
                  and int(np.__version__.split(".")[0]) < 2
                  and _product_depends_on_placement())


def _tolerance(want):
    # scaled before abs, which could overflow for a complex number
    finite = np.abs(want[np.isfinite(want)] * ROUNDING)
    return FLOOR + (float(finite.max()) if finite.size else 0.0)


def _exact(a, b):
    return REPEATABLE or a.dtype.kind not in "fc" or b.dtype.kind not in "fc"


def same_values(got, want):
    """``np.array_equal``, up to rounding where products are not repeatable.
    NaN differs from NaN."""
    got, want = np.asarray(got), np.asarray(want)
    if _exact(got, want):
        return np.array_equal(got, want)
    return got.shape == want.shape and bool(
        np.allclose(got, want, rtol=0, atol=_tolerance(want)))


def assert_same_values(got, want, err_msg=""):
    """``np.testing.assert_array_equal``, up to rounding where products are
    not repeatable. NaN equals NaN; use :func:`same_values` to refuse it."""
    got, want = np.asarray(got), np.asarray(want)
    if _exact(got, want):
        np.testing.assert_array_equal(got, want, err_msg=err_msg)
    else:
        # assert_allclose would broadcast a scalar
        np.testing.assert_equal(got.shape, want.shape, err_msg=err_msg)
        np.testing.assert_allclose(got, want, rtol=0, atol=_tolerance(want),
                                   err_msg=err_msg)


def gap_sign(got, want):
    """The factor (1 or -1) that brings the gap function ``got`` to the sign of
    ``want``. The solver fixes the sign at the largest component; where several
    are equally large by symmetry, rounding decides between them. A complex
    phase is not removed. Always 1 where products are repeatable."""
    if REPEATABLE or np.shape(got) != np.shape(want):
        return 1
    return -1 if np.vdot(want, got).real < 0 else 1


#: a floating-point number with the spaces before it, whose place a sign can
#: take; it never starts right after a digit, so that a missing separator
#: between two numbers shows
_NUMBER = re.compile(
    r"( *)(?<!\d)([-+]?\d+(?:\.\d+(?:[eE][-+]\d+)?|[eE][-+]\d+))")


def _same_number(x, y):
    """Whether two printed numbers agree: in value up to rounding, or, in a
    fixed format, up to one step of the last digit."""
    (mx, ex, px), (my, ey, py) = (t.lower().partition("e") for t in (x, y))
    dx, dy = (len(m.partition(".")[2]) for m in (mx, my))
    diff = abs(float(x) - float(y))
    if diff <= ROUNDING * (1 + abs(float(y))):
        # str() prints as many digits as a value needs, and an exponent only
        # for a small one; a format prints the same number of digits each time
        digits = max(len(re.sub(r"\D", "", m).lstrip("0")) for m in (mx, my))
        return dx == dy or ex != ey or digits > 10
    # 1.5: one step, whatever the rounding of the two parsed values. A number
    # with fewer digits, such as 0.9, is a short value and not a rounded one
    step = 10.0 ** min(int(px or 0) - dx, int(py or 0) - dy)
    return dx == dy >= 3 and ex == ey and diff <= 1.5 * step


def assert_same_text(got, want, msg=None):
    """Equal output text (``str`` or ``bytes``). Where products are not
    repeatable, the floating-point numbers in it are compared by
    ``_same_number``; the rest is compared exactly."""
    case = unittest.TestCase()
    case.assertIs(type(got), type(want), msg)
    if REPEATABLE or got == want:
        case.assertEqual(got, want, msg)
        return
    if isinstance(want, bytes):
        got, want = got.decode(), want.decode()
    # repeated: the text between the numbers, the spaces, the number
    a, b = _NUMBER.split(got), _NUMBER.split(want)
    case.assertEqual(a[::3], b[::3], msg)
    for sx, x, sy, y in zip(a[1::3], a[2::3], b[1::3], b[2::3]):
        # the same separator, or the same column width
        case.assertTrue((sx == sy or len(sx + x) == len(sy + y))
                        and _same_number(x, y), (msg, sx + x, sy + y))
