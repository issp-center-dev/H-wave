"""The guards of the publication workflow, checked without any upload.

``.github/scripts/check_release_version.py`` compares the version in the
package, the module and both manuals, and the release tag;
``.github/workflows/deploy_pypi.yml`` publishes only after that check, the
test workflow and the package check have succeeded.
"""
import importlib.util
import re
import shutil
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SCRIPT = REPO / ".github" / "scripts" / "check_release_version.py"
DEPLOY = REPO / ".github" / "workflows" / "deploy_pypi.yml"
CI = REPO / ".github" / "workflows" / "ci-python39.yml"

_spec = importlib.util.spec_from_file_location("check_release_version", SCRIPT)
release = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(release)


class TestReleaseVersion(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        for name in release.SOURCES:
            (self.root / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(REPO / name, self.root / name)

    def _write(self, version, names=release.SOURCES):
        """Write ``version`` into the copies of ``names``."""
        for name in names:
            path = self.root / name
            quote = "'" if name.endswith("conf.py") else '"'
            key = {"pyproject.toml": "version",
                   "src/hwave/__init__.py": "__version__"}.get(name, "release")
            text, n = re.subn(rf"(?m)^{key}\s*=\s*{quote}.*$",
                              f"{key} = {quote}{version}{quote}",
                              path.read_text(encoding="utf-8"))
            self.assertEqual(n, 1, name)
            if key == "release":
                short = ".".join(version.split(".")[:2])
                text = re.sub(r"(?m)^version\s*=.*$", f"version = '{short}'",
                              text)
            path.write_text(text, encoding="utf-8")

    def test_this_tree_is_consistent(self):
        self.assertEqual(release.problems(), [])

    def test_matching_tags(self):
        for version in ("0.2", "1.0.1", "2.0.0", "2.0.0rc1", "2.10.0"):
            with self.subTest(version=version):
                self._write(version)
                self.assertEqual(
                    release.problems(self.root, f"v{version}"), [])

    def test_other_tags_are_refused(self):
        self._write("2.0.0")
        for tag in ("2.0.0", "v2.0", "v2.0.1", "v2.0.0rc1", "V2.0.0",
                    "v2.0.0 ", "v2.0.0-test", "test", "", "v", "vNone"):
            with self.subTest(tag=tag):
                errors = release.problems(self.root, tag)
                self.assertEqual(len(errors), 1)
                self.assertIn("does not match", errors[0])

    def test_final_tag_on_a_release_candidate(self):
        self._write("2.0.0rc1")
        self.assertTrue(release.problems(self.root, "v2.0.0"))

    def test_one_file_left_behind(self):
        for name in release.SOURCES:
            with self.subTest(name=name):
                self._write("2.0.1")
                self._write("2.0.0", [name])
                errors = release.problems(self.root, "v2.0.1")
                self.assertTrue(any("differ" in e for e in errors), errors)

    def test_short_version_of_the_manual(self):
        self._write("2.1.0")
        path = self.root / "docs/ja/source/conf.py"
        path.write_text(path.read_text(encoding="utf-8").replace(
            "version = '2.1'", "version = '2.0'"), encoding="utf-8")
        self.assertEqual(len(release.problems(self.root)), 1)

    def test_malformed_versions(self):
        for version in ("2.0.0-rc1", "2.0.0.dev1", "02.0.0", "2"):
            with self.subTest(version=version):
                self._write(version)
                self.assertTrue(release.problems(self.root, f"v{version}"))

    def test_missing_version(self):
        (self.root / "src/hwave/__init__.py").write_text("")
        self.assertTrue(release.problems(self.root))


class TestPublicationWorkflow(unittest.TestCase):
    def setUp(self):
        text = DEPLOY.read_text(encoding="utf-8")
        _, _, jobs = text.partition("\njobs:\n")
        parts = re.split(r"(?m)^  ([a-z]+):\n", jobs)
        self.jobs = dict(zip(parts[1::2], parts[2::2]))

    def test_publication_needs_every_check(self):
        self.assertEqual(set(self.jobs), {"version", "tests", "package",
                                          "deploy"})
        self.assertIn("needs: [version, tests, package]", self.jobs["deploy"])
        self.assertIn("if: github.event_name == 'push'", self.jobs["deploy"])
        self.assertNotIn("always()", self.jobs["deploy"])
        self.assertIn('check_release_version.py "${TAG}"',
                      self.jobs["version"])

    def test_only_the_last_job_can_publish(self):
        for name, body in self.jobs.items():
            with self.subTest(job=name):
                for word in ("secrets.", "twine upload"):
                    self.assertEqual(word in body, name == "deploy")

    def test_test_workflow_can_be_called(self):
        self.assertIn("uses: ./.github/workflows/ci-python39.yml",
                      self.jobs["tests"])
        self.assertRegex(CI.read_text(encoding="utf-8"),
                         r"(?m)^  workflow_call:$")


if __name__ == "__main__":
    unittest.main()
