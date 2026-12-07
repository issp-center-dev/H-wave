"""The CI constraints file ``.github/pip-holdbacks.txt``.

A distribution that the pip installs of the CI job resolve after Poetry (the
extras and sparse-ir) and that was released less than two weeks ago is held
back there, with the date on which the hold-back ends. Every non-comment line
is ``<requirement with an upper bound>  # until YYYY-MM-DD: <reason>``.
"""
import datetime
import re
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
HOLDBACKS = REPO / ".github" / "pip-holdbacks.txt"
WORKFLOW = REPO / ".github" / "workflows" / "ci-python39.yml"

_LINE = re.compile(
    r"^(?P<spec>[A-Za-z0-9][A-Za-z0-9._-]*\s*(?:<=|<|==)\s*[0-9][0-9A-Za-z.+!*]*"
    r"(?:\s*,\s*(?:>=|>|!=|<=|<|==)\s*[0-9][0-9A-Za-z.+!*]*)*)"
    r"\s+#\s*until\s+(?P<date>\d{4}-\d{2}-\d{2}):\s*(?P<reason>\S.*)$")


def _entries():
    for number, line in enumerate(HOLDBACKS.read_text().splitlines(), 1):
        if line.strip() and not line.lstrip().startswith("#"):
            yield number, line


class TestHoldbacks(unittest.TestCase):

    def test_holdback_format(self):
        self.assertTrue(HOLDBACKS.is_file())
        for number, line in _entries():
            with self.subTest(line=number):
                match = _LINE.match(line)
                self.assertIsNotNone(
                    match, "line {}: expected '<spec with an upper bound>  # until "
                    "YYYY-MM-DD: <reason>', got {!r}".format(number, line))
                datetime.date.fromisoformat(match["date"])

    def test_no_expired_holdback(self):
        today = datetime.datetime.now(datetime.timezone.utc).date()
        for number, line in _entries():
            match = _LINE.match(line)
            if match is None:
                continue  # reported by test_holdback_format
            until = datetime.date.fromisoformat(match["date"])
            self.assertGreaterEqual(
                until, today, "the hold-back ended on {}: remove line {} of {} ({!r})"
                .format(until, number, HOLDBACKS.relative_to(REPO), line))

    def test_holdbacks_copied_by_ci(self):
        text = WORKFLOW.read_text()
        test_job = text[text.index("\n  test:"):text.index("\n  test-full-shard:")]
        self.assertIn("Write the pip constraints of this job", test_job)
        self.assertIn(".github/pip-holdbacks.txt", test_job)
        self.assertIn('"$RUNNER_TEMP/pip-constraints.txt"', test_job)
        self.assertIn('PIP_CONSTRAINT=$RUNNER_TEMP/pip-constraints.txt', test_job)
        self.assertLess(test_job.index("Write the pip constraints of this job"),
                        test_job.index("Pin numpy for this leg"))
        # the numpy step appends to that file, it does not write its own
        self.assertNotIn("numpy-pin.txt", test_job)


if __name__ == "__main__":
    unittest.main()
