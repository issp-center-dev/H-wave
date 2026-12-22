"""The CI constraints file ``.github/pip-holdbacks.txt``.

A distribution that the pip installs of the CI job resolve after Poetry (the
extras and sparse-ir) and that was released less than two weeks ago is held
back there, with the date on which the hold-back ends (the test fails from
that date on). Every non-comment line is
``<requirement with an upper bound>  # until YYYY-MM-DD: <reason>``.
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


def _expired(entries, today):
    """``[(line number, until, line)]`` of the hold-backs of ``entries``
    (``(number, line)``) that have ended by ``today``: a hold-back ends on
    its date, so it is expired on that day and after."""
    found = []
    for number, line in entries:
        match = _LINE.match(line)
        if match is None:
            continue  # reported by test_holdback_format
        until = datetime.date.fromisoformat(match["date"])
        if today >= until:
            found.append((number, until, line))
    return found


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
        for number, until, line in _expired(_entries(), today):
            self.fail("the hold-back ended on {}: remove line {} of {} ({!r})"
                      .format(until, number, HOLDBACKS.relative_to(REPO), line))

    def test_expiry_boundary(self):
        # a hold-back ends ON its date: it is expired on that day and after
        line = "fonttools<4.69  # until 2026-12-09: released 2026-11-25"
        until = datetime.date(2026, 12, 9)
        for today, expired in ((until - datetime.timedelta(days=1), False),
                               (until, True),
                               (until + datetime.timedelta(days=1), True)):
            with self.subTest(today=today):
                found = _expired([(1, line)], today)
                self.assertEqual(found, [(1, until, line)] if expired else [])

    def _jobs(self):
        text = WORKFLOW.read_text()
        test_job = text[text.index("\n  test:"):text.index("\n  test-full-shard:")]
        shard_job = text[text.index("\n  test-full-shard:"):text.index("\n  test-full:")]
        return {"test": test_job, "test-full-shard": shard_job}

    @staticmethod
    def _step(job, name):
        step = job[job.index(name):]
        return step[:step.index("\n    - name:")]

    def test_holdbacks_copied_by_ci(self):
        # both jobs that run pip after Poetry hold the young releases back
        for name, job in self._jobs().items():
            with self.subTest(job=name):
                self.assertIn("Write the pip constraints of this job", job)
                self.assertIn(".github/pip-holdbacks.txt", job)
                self.assertIn('"$RUNNER_TEMP/pip-constraints.txt"', job)
                self.assertIn('PIP_CONSTRAINT=$RUNNER_TEMP/pip-constraints.txt', job)
                self.assertLess(job.index("Write the pip constraints of this job"),
                                job.index("Pin numpy for this leg"))
                # the numpy step appends to that file, it does not write its own
                self.assertNotIn("numpy-pin.txt", job)
                pin = self._step(job, "Pin numpy for this leg")
                self.assertIn('>> "$RUNNER_TEMP/pip-constraints.txt"', pin)

    def test_numpy_pin_starts_on_a_new_line(self):
        # appending after a last line without a newline would join two
        # requirements into one; the step starts its text with a newline
        for name, job in self._jobs().items():
            with self.subTest(job=name):
                pin = self._step(job, "Pin numpy for this leg")
                self.assertIn("printf '\\n%s\\n' ", pin)

    def test_holdbacks_end_with_newline(self):
        text = HOLDBACKS.read_text()
        self.assertTrue(text.endswith("\n"), "the last line of {} needs a "
                        "newline".format(HOLDBACKS.relative_to(REPO)))

    def test_version_printout_tolerates_absent_packages(self):
        # contourpy and fonttools are transitive: a missing one is printed
        # as absent, not a failure of the step
        step = self._step(self._jobs()["test"],
                          "Install the optional extras of hwave.results")
        self.assertIn("PackageNotFoundError", step)
        self.assertIn("absent", step)

if __name__ == "__main__":
    unittest.main()
