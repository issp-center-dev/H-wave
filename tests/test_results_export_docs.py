"""The export page of the manual (EN and JA) against the code: the entry
table lists exactly ``EXPORT_ENTRIES`` in registry order, and the table of
the optional packages gives the ranges of ``_optional``."""
import re
import unittest
from pathlib import Path

from hwave.results import EXPORT_ENTRIES
from hwave.results import _optional

_ROOT = Path(__file__).resolve().parent.parent
PAGES = {lang: _ROOT / "docs" / lang / "source" / "howtouse" / "results_export.rst"
         for lang in ("en", "ja")}

#: the label in front of the entry table
_LABEL = ".. _results_export_entries:"


def _list_table_rows(text, start):
    """The first cells of the rows of the first list-table after ``start``
    (header row excluded)."""
    lines = text[start:].splitlines()
    begin = next(i for i, line in enumerate(lines)
                 if line.startswith(".. list-table::"))
    cells = []
    for line in lines[begin + 1:]:
        if line and not line.startswith(" "):
            break                               # the end of the directive
        match = re.match(r"^   \* - (.*)$", line)
        if match:
            cells.append(match.group(1).strip())
    return cells[1:]


def _row_text(text, first_cell):
    """The text of the list-table row whose first cell is ``first_cell``."""
    match = re.search(r"^   \* - {}\n((?:     .*\n)+)".format(re.escape(first_cell)),
                      text, re.MULTILINE)
    return None if match is None else match.group(1)


def _dotted(release):
    return ".".join(str(n) for n in release)


class TestExportDocs(unittest.TestCase):

    def test_entry_table(self):
        for lang, page in PAGES.items():
            with self.subTest(lang=lang):
                text = page.read_text(encoding="utf-8")
                self.assertEqual(text.count(_LABEL), 1)
                rows = _list_table_rows(text, text.index(_LABEL))
                self.assertEqual(tuple(re.fullmatch(r"``([a-z0-9_]+)``", cell).group(1)
                                       for cell in rows), EXPORT_ENTRIES)

    def test_optional_package_ranges(self):
        for lang, page in PAGES.items():
            text = page.read_text(encoding="utf-8")
            for name in _optional.EXTRAS["export"]:
                with self.subTest(lang=lang, package=name):
                    row = _row_text(text, name)
                    self.assertIsNotNone(row, "no row for " + name)
                    versions = row.splitlines()[0]
                    self.assertIn("≥ " + _dotted(_optional.FLOORS[name]), versions)
                    self.assertIn("< " + _dotted(_optional.CAPS[name]), versions)


if __name__ == "__main__":
    unittest.main()
