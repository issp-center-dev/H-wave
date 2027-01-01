# Releasing H-wave

A tag `vX.Y.Z` publishes the package to PyPI and the manuals to GitHub Pages.
A version on PyPI cannot be replaced, so finish the checklist first.

## What happens on a tag

`.github/workflows/deploy_pypi.yml` runs these jobs. `deploy` starts only if
the other three succeed.

| Job | Content |
|---|---|
| `version` | The version agrees in `pyproject.toml`, `hwave.__version__` and both manuals, and the tag is `v` + this version |
| `tests` | The whole test workflow (`ci-python39.yml`) on the tagged commit. A comparison with an earlier revision that a pull request may skip is required here |
| `package` | Build of the wheel and the source archive, the version of both, `twine check`, and a run of the installed wheel |
| `deploy` | Upload of the files built in `package` |

- A tag of any other form, such as `test` or `2.0.0`, uploads nothing to PyPI:
  the first job fails. The manuals are published for every tag (see below).
- The version is `X.Y` or `X.Y.Z`, with an optional `aN`, `bN` or `rcN`.
- A release candidate needs its own version, such as `2.0.0rc1`, in all four
  files, and the tag `v2.0.0rc1`. The tag `v2.0.0rc1` on version `2.0.0` is
  refused. `pip` installs a release candidate only with `--pre`.
- Publication starts after the tests have finished, not within a minute as
  before. If a job fails for a reason outside the package, such as the
  network, rerun the failed jobs of the same run. Otherwise fix the cause and
  release a new commit; the tag then has to be moved or a new version chosen.
- `.github/workflows/deploy_docs.yml` is separate. It publishes the manuals
  for every tag and does not wait for these jobs.

A pull request that changes a version runs `version` and `package` without
publishing. To check a version by hand:

```bash
python .github/scripts/check_release_version.py          # the four files
python .github/scripts/check_release_version.py v2.0.0   # and a tag
```

## Checklist

Copy the list into the release issue. All entries refer to one commit; after
another commit, repeat them.

```markdown
Candidate commit: <full SHA>    Version: X.Y.Z

Contents
- [ ] Open issues reviewed; the ones left for later are listed below
- [ ] Release notes and the migration guide (EN and JA) describe every change
      of a result, a default or a file format
- [ ] Version updated in pyproject.toml, src/hwave/__init__.py and
      docs/{en,ja}/source/conf.py (`version` and `release`)

Checks on the candidate commit (link or command and result)
- [ ] CI: `test` on every Python version, `test-full`, the NumPy 1.26 legs, `lint`
- [ ] The logs have no warning that a reference revision could not be fetched
      (a pull request passes without it; a tag does not)
- [ ] Number of passed, skipped and failed tests, with the reasons of the skips
- [ ] `python -m build` and `python -m twine check --strict dist/*`
- [ ] Wheel installed in a new environment, and from a directory outside the
      repository:
      `<environment>/bin/python <repository>/.github/scripts/check_installed_package.py`
- [ ] Tutorials run with that wheel (which ones, and at which size)
- [ ] English and Japanese manuals build with warnings as errors:
      `python -m pip install "sphinx>=7,<10" furo`, then
      `python -m sphinx -W --keep-going -b html docs/en/source <dir>`, and `ja`
- [ ] GPU tests on a GPU host: `HWAVE_REQUIRE_GPU=1 pytest -m gpu`
      (host, CuPy version, result), or "not run"

Not verified (say so in the release notes)
- Environments:
- Tutorials run only at a reduced size:
- Known defects and limits left in this version:

Decision
- [ ] The release manager approves the commit above
```

## Release

1. Merge the release pull request into `main`.
2. Check that the merged commit has the same content as the candidate
   (`git diff <candidate> origin/main` is empty). If not, repeat the checks.
3. Tag that commit and push the tag:

   ```bash
   git tag -a vX.Y.Z <commit> -m "H-wave X.Y.Z"
   git push origin vX.Y.Z
   ```

4. Wait for the `deploy` job. Then install the published version in a new
   environment (`pip install hwave==X.Y.Z`) and run `hwave --help`.
5. Create the GitHub release from the tag, with the release notes.

## If the upload stops halfway

PyPI accepts each file once. If `deploy` fails after one of the two files was
uploaded, running it again is refused at that file. Do not delete the release
and do not rebuild: a new build is not the one that was checked.

1. Download the artifact `dist` of the same workflow run.
2. Compare the SHA-256 of the file on PyPI ("Download files" on the project
   page) with `shasum -a 256 dist/*`. If they differ, stop: yank the release
   and publish a new version.
3. Upload only the missing file: `python -m twine upload dist/<missing file>`.

The artifact is kept for the retention period of the repository (90 days by
default).
