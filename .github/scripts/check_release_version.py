"""Check that the version is the same everywhere, and that a tag matches it.

    python .github/scripts/check_release_version.py [--dist DIR] [--] [TAG]

Without TAG only the files are compared. The tag of version X is "vX" and
nothing else, so a tag that is not a release never starts a publication.
With --dist, DIR must hold the wheel and the source archive of this version
and no other file.
"""
import argparse
import pathlib
import re
import sys

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.10
    import tomli as tomllib

ROOT = pathlib.Path(__file__).resolve().parents[2]

# None: the entry `version` of the table [tool.poetry]
SOURCES = {
    "pyproject.toml": None,
    "src/hwave/__init__.py": r'^__version__\s*=\s*"([^"]+)"',
    "docs/en/source/conf.py": r"^release\s*=\s*'([^']+)'",
    "docs/ja/source/conf.py": r"^release\s*=\s*'([^']+)'",
}

# X.Y or X.Y.Z, with an optional aN / bN / rcN, written the way PyPI
# normalises it
_N = "(0|[1-9][0-9]*)"
VERSION = re.compile(rf"{_N}(\.{_N}){{1,2}}((a|b|rc){_N})?")


def read_version(root, name):
    """Return the version written in the file `name`, or None."""
    text = (pathlib.Path(root) / name).read_text(encoding="utf-8")
    if SOURCES[name] is None:
        return tomllib.loads(text).get("tool", {}).get("poetry", {}).get("version")
    match = re.search(SOURCES[name], text, re.MULTILINE)
    return match and match.group(1)


def problems(root=ROOT, tag=None):
    """Return the list of disagreements (empty: the release is consistent)."""
    found = {}
    errors = []
    for name in SOURCES:
        version = read_version(root, name)
        if version is None:
            errors.append(f"{name}: no version found")
        else:
            found[name] = version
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
        errors.append(f"{version!r} is not a version of the form X.Y[.Z][aN|bN|rcN]")
    if tag is not None and tag != f"v{version}":
        errors.append(f"tag {tag!r} does not match the package version "
                      f"{version!r}: expected 'v{version}'")
    return errors


def dist_problems(directory, version):
    """Compare the built files with the two that `version` must have."""
    expected = {f"hwave-{version}.tar.gz", f"hwave-{version}-py3-none-any.whl"}
    found = {path.name for path in pathlib.Path(directory).iterdir()}
    if found == expected:
        return []
    return [f"{directory}: found {sorted(found)}, expected {sorted(expected)}"]


def main(argv):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dist", metavar="DIR")
    parser.add_argument("tag", nargs="?", metavar="TAG")
    args = parser.parse_args(argv)
    errors = problems(tag=args.tag)
    if args.dist is not None:
        errors += dist_problems(args.dist, read_version(ROOT, "pyproject.toml"))
    for error in errors:
        print(f"error: {error}", file=sys.stderr)
    if not errors:
        print("the versions agree")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
