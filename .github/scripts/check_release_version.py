"""Check that the version is the same everywhere, and that a tag matches it.

    python .github/scripts/check_release_version.py [TAG]

Without TAG only the files are compared. The tag of version X is "vX" and
nothing else, so a tag that is not a release never starts a publication.
"""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]

SOURCES = {
    "pyproject.toml": r'^version\s*=\s*"([^"]+)"',
    "src/hwave/__init__.py": r'^__version__\s*=\s*"([^"]+)"',
    "docs/en/source/conf.py": r"^release\s*=\s*'([^']+)'",
    "docs/ja/source/conf.py": r"^release\s*=\s*'([^']+)'",
}

# X.Y.Z, or X.Y.ZaN / bN / rcN, written the way PyPI normalises it
VERSION = re.compile(r"(0|[1-9]\d*)(\.(0|[1-9]\d*)){1,2}((a|b|rc)(0|[1-9]\d*))?")


def problems(root=ROOT, tag=None):
    """Return the list of disagreements (empty: the release is consistent)."""
    found = {}
    errors = []
    for name, pattern in SOURCES.items():
        text = (pathlib.Path(root) / name).read_text(encoding="utf-8")
        match = re.search(pattern, text, re.MULTILINE)
        if match is None:
            errors.append(f"{name}: no version found")
        else:
            found[name] = match.group(1)
    for name in ("docs/en/source/conf.py", "docs/ja/source/conf.py"):
        text = (pathlib.Path(root) / name).read_text(encoding="utf-8")
        match = re.search(r"^version\s*=\s*'([^']+)'", text, re.MULTILINE)
        short = ".".join(found.get(name, "").split(".")[:2])
        if match is None or match.group(1) != short:
            errors.append(f"{name}: the short version does not match the release")

    if len(set(found.values())) > 1:
        errors.append("the versions differ: "
                      + ", ".join(f"{k} = {v}" for k, v in found.items()))
    version = found.get("pyproject.toml")
    if version is not None and VERSION.fullmatch(version) is None:
        errors.append(f"{version!r} is not a version of the form X.Y.Z[rcN]")
    if tag is not None and tag != f"v{version}":
        errors.append(f"tag {tag!r} does not match the package version "
                      f"{version!r}: expected 'v{version}'")
    return errors


def main(argv):
    if len(argv) > 1:
        print(__doc__, file=sys.stderr)
        return 2
    errors = problems(tag=argv[0] if argv else None)
    for error in errors:
        print(f"error: {error}", file=sys.stderr)
    if not errors:
        print("the versions agree")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
