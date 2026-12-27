"""The comparison helpers of :mod:`tests.bit_identity`: exact where numpy
repeats a complex product, and still sensitive to a real difference where it
does not."""
import sys
import unittest
from unittest import mock

import numpy as np

from tests import bit_identity
from tests.bit_identity import (
    assert_same_text, assert_same_values, gap_sign, same_values)

A = np.array([1.0 + 2.0j, 0.0, -3.0])


def _repeatable(value):
    return mock.patch.object(bit_identity, "REPEATABLE", value)


class TestBitIdentity(unittest.TestCase):
    def _check(self, got, want, equal):
        self.assertEqual(same_values(got, want), equal)
        if equal:
            assert_same_values(got, want)
        else:
            with self.assertRaises(AssertionError):
                assert_same_values(got, want)

    def test_the_builds_that_repeat_products(self):
        # numpy 2, and every Linux build (the continuous integration), must
        # stay on the exact comparison
        if sys.platform != "darwin" or int(np.__version__.split(".")[0]) >= 2:
            self.assertIs(bit_identity.REPEATABLE, True)

    def test_exact_where_products_repeat(self):
        with _repeatable(True):
            self._check(A, A.copy(), True)
            self._check(A + 1e-15, A, False)

    def test_only_rounding_is_accepted_elsewhere(self):
        with _repeatable(False):
            self._check(A + 1e-15, A, True)
            self._check(A * (1 + 1e-9), A, False)
            self._check(np.array(3e-16), np.array(1e-16), True)
            self._check(A * (1 + 1e-11), A, False)
            self._check(np.array([0.0, 1e-3]), np.array([1e-12, 1e-3]), False)
            self._check(A[:2], A, False)
            self._check(np.array(1.0), np.ones(3), False)
            self._check(np.ones(3), np.array(1.0), False)
            self._check(np.empty(0), np.array(0.0), False)
            self._check(np.empty((0, 2)), np.empty((0, 3)), False)
            self._check(np.empty(0), np.empty(0), True)
            # the tolerance stays finite where abs would overflow
            huge = 1.5e308 * (1 + 1j)
            self._check(np.array([huge, 1e300]), np.array([huge, 0.0]), False)
            self._check(np.array([np.inf, 1.0 + 1e-15]), np.array([np.inf, 1.0]), True)
            self._check(np.array([np.inf, 2.0]), np.array([np.inf, 1.0]), False)
            self._check(np.array([np.nan, 1.0]), np.array([0.0, 1.0]), False)

    def test_nan(self):
        nan = np.array([np.nan, 1.0])
        for repeatable in (True, False):
            with _repeatable(repeatable):
                self.assertFalse(same_values(nan, nan))
                assert_same_values(nan, nan)

    def test_integers_and_strings_are_always_exact(self):
        with _repeatable(False):
            self._check(np.array([10**15 + 1]), np.array([10**15]), False)
            self._check(np.array(["a"]), np.array(["b"]), False)

    def test_gap_sign(self):
        with _repeatable(False):
            self.assertEqual(gap_sign(-A, A), -1)
            self.assertEqual(gap_sign(A, A), 1)
            self.assertEqual(gap_sign(-A[:2], A), 1)    # left to the comparison
        with _repeatable(True):
            self.assertEqual(gap_sign(-A, A), 1)

    def test_text(self):
        want = "# T=0.05 n=3\n 1.00000000e+00\n"
        flipped = want.replace("1.00000000e+00", "1.00000001e+00")
        for repeatable in (True, False):
            with _repeatable(repeatable):
                assert_same_text(want.encode(), want.encode())
                for bad in (want.replace("n=3", "n=4"), want + "x\n",
                            want[:-1], want.replace("\n", "\r\n"),
                            want.replace(" 1.00000000e+00", "#"),
                            want.replace("#", "1.0"), want.encode(),
                            want.replace("1.00000000", "1.00001000")):
                    with self.assertRaises(AssertionError):
                        assert_same_text(bad, want)
        with _repeatable(False):
            assert_same_text(flipped, want)
            assert_same_text("x -1.0e-17\n", "x  1.0e-17\n")
            assert_same_text("x -1.0e-17\n", "x 1.0e-17\n")
            assert_same_text("0.010001", "0.010000")
            assert_same_text("0.8825749497322918", "0.8825749497322919")
            with self.assertRaises(AssertionError):
                assert_same_text(want.replace("1.00000000", "1.00000003"), want)
            for x, y in (("9.99999999e-01", "1.00000000e+00"),    # one step
                         ("0.30000000000000004", "0.3"),    # printed by str()
                         ("0.90000000000001", "0.9"),
                         ("100.00000000000001", "100.0"),
                         ("1.0000000000000003e-05", "1e-05"),
                         ("1e-16", "0.0"), ("-1.1102230246251565e-16", "0.0")):
                assert_same_text("x = " + x, "x = " + y)
                assert_same_text("x = " + y, "x = " + x)
            for x, y in (("1.0e+00-2.0e+00", "1.0e+00 -2.0e+00"),    # separator
                         ("0.00  1.0", "0.00 1.0"),
                         ("0.0000000", "0.00000000"),    # one digit less
                         ("9.99999998e-01", "1.00000000e+00"),    # two steps
                         ("1.00000000e00", "1.00000000e+00"),    # no sign
                         ("0.44999999999999996", "0.3"), ("0.9", "0.8"),
                         ("1e-05", "2e-05"), ("1e-05", "0.0")):
                for u, v in ((x, y), (y, x)):
                    with self.subTest(got=u, want=v), \
                            self.assertRaises(AssertionError):
                        assert_same_text("x = " + u, "x = " + v)
        with _repeatable(True), self.assertRaises(AssertionError):
            assert_same_text(flipped, want)


if __name__ == "__main__":
    unittest.main()
