"""The comparison helpers of :mod:`tests.bit_identity`: exact where numpy
repeats a complex product, and still sensitive to a real difference where it
does not."""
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

    def test_exact_where_products_repeat(self):
        with _repeatable(True):
            self._check(A, A.copy(), True)
            self._check(A + 1e-15, A, False)

    def test_only_rounding_is_accepted_elsewhere(self):
        with _repeatable(False):
            self._check(A + 1e-15, A, True)
            self._check(A * (1 + 1e-9), A, False)
            self._check(np.array(3e-16), np.array(1e-16), True)
            self._check(A[:2], A, False)
            self._check(np.array([np.nan, 1.0]), np.array([0.0, 1.0]), False)

    def test_integers_and_strings_are_always_exact(self):
        with _repeatable(False):
            self._check(np.array([10**15 + 1]), np.array([10**15]), False)
            self._check(np.array(["a"]), np.array(["b"]), False)

    def test_gap_sign(self):
        with _repeatable(False):
            self.assertEqual(gap_sign(-A, A), -1)
            self.assertEqual(gap_sign(A, A), 1)
        with _repeatable(True):
            self.assertEqual(gap_sign(-A, A), 1)

    def test_text(self):
        want = "# T=0.05 n=3\n 1.00000000e+00\n"
        flipped = want.replace("1.00000000e+00", "1.00000001e+00")
        for repeatable in (True, False):
            with _repeatable(repeatable):
                assert_same_text(want.encode(), want.encode())
                for bad in (want.replace("n=3", "n=4"), want + "x\n",
                            want.replace("1.00000000", "1.00001000")):
                    with self.assertRaises(AssertionError):
                        assert_same_text(bad, want)
        with _repeatable(False):
            assert_same_text(flipped, want)
        with _repeatable(True), self.assertRaises(AssertionError):
            assert_same_text(flipped, want)


if __name__ == "__main__":
    unittest.main()
