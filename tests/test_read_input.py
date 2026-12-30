#!/usr/bin/env python3
"""Robustness tests for the real-space input reader (read_input.py)."""

import bz2
import contextlib
import gzip
import lzma
import os
import tempfile
import unittest

from hwave.qlmsio.read_input import QLMSInput


def _write(lines):
    fd, path = tempfile.mkstemp(suffix=".def")
    os.close(fd)
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return path


def _stub(file_names):
    inp = QLMSInput.__new__(QLMSInput)
    inp.file_names = file_names
    return inp


class TestReadGreen(unittest.TestCase):
    def test_single_row_onebodyg_is_2d(self):
        # A one-entry OneBodyG file must still yield a 2D (1, 4) array so that
        # downstream iteration over rows works.
        path = _write([
            "comment", "ngreen 1", "h2", "h3", "h4",
            "0 0 1 0",
        ])
        inp = _stub({"onebodyg": path})
        try:
            data = inp._read_green("onebodyg")
        finally:
            os.remove(path)
        self.assertEqual(data.ndim, 2)
        self.assertEqual(data.shape, (1, 4))

    def _read(self, declared, rows):
        path = _write(["comment", declared, "h2", "h3", "h4"] + rows)
        try:
            return path, _stub({"onebodyg": path})._read_green("onebodyg")
        finally:
            os.remove(path)

    def test_wrong_number_of_entries_is_reported(self):
        # the entries were read without a message (#494)
        rows = ["0 0 0 0", "0 1 0 1  # comment", "", "1 0 1 0"]
        for declared in ("ngreen 4", "ngreen 2", "ngreen", "ngreen three", ""):
            with self.subTest(declared=declared):
                with self.assertLogs("qlms.read_input", level="WARNING") as log:
                    path, data = self._read(declared, rows)
                self.assertEqual(data.shape, (3, 4))      # still read as listed
                self.assertEqual(len(log.output), 1)
                self.assertIn(path, log.output[0])
                self.assertIn("found=3", log.output[0])

    def test_compressed_file(self):
        for suffix, module in ((".gz", gzip), (".bz2", bz2), (".xz", lzma)):
            with self.subTest(suffix=suffix), tempfile.TemporaryDirectory() as tmp:
                path = os.path.join(tmp, "greenone.dat" + suffix)
                with module.open(path, "wt") as f:
                    f.write("c\nngreen 3\nc\nc\nc\n0 0 0 0\n0 1 0 1\n")
                with self.assertLogs("qlms.read_input", level="WARNING") as log:
                    data = _stub({"onebodyg": path})._read_green("onebodyg")
                self.assertEqual(data.shape, (2, 4))
                self.assertIn("expected=3, found=2", log.output[0])

    def test_right_number_of_entries_is_silent(self):
        with self.assertNoLogs("qlms.read_input", level="WARNING") \
                if hasattr(self, "assertNoLogs") else contextlib.nullcontext():
            _, data = self._read("ngreen 2", ["0 0 0 0", "0 1 0 1"])
        self.assertEqual(data.shape, (2, 4))


class TestLoadTextRobustness(unittest.TestCase):
    def test_trailing_blank_line_is_ignored(self):
        path = _write([
            "comment", "ncoulomb 2", "h2", "h3", "h4",
            "0 0 4.0",
            "1 1 4.0",
            "",          # trailing blank line must not crash
        ])
        inp = _stub({})
        try:
            data = inp._load_text(path, "real")
        finally:
            os.remove(path)
        self.assertEqual(len(data), 2)

    def test_inconsistent_column_count_is_rejected(self):
        path = _write([
            "comment", "ntrans 2", "h2", "h3", "h4",
            "0 0 0 0 1.0 0.0",
            "1 0 0 1.0 0.0",   # one index column short
        ])
        inp = _stub({})
        try:
            with self.assertRaises(SystemExit):
                inp._load_text(path, "complex")
        finally:
            os.remove(path)

    def test_missing_file_is_handled(self):
        inp = _stub({})
        with self.assertRaises(SystemExit):
            inp._load_text("/nonexistent/path/to/file.def", "real")


if __name__ == "__main__":
    unittest.main()
