"""Print the pip requirement of every distribution of the named extras of
H-wave, one per line, from pyproject.toml.

    python tests/_extras_requirements.py [--pyproject PATH] EXTRA [EXTRA ...]

CI installs the extras with ``pip install -U $(... export)``. A constraint
that pip would read differently from Poetry is refused (exit status 2, with
the reason on stderr): a ``^`` or ``~`` constraint, a bare version, a list of
constraints, or a table with any key besides ``version`` and ``optional``
(``markers``, ``python``, ``extras``, ``git``, ``path``, ``url``, ...). Only
the named extras are checked.
"""
import argparse
import re
import sys
from pathlib import Path

try:
    import tomllib
except ImportError:  # Python < 3.11
    import tomli as tomllib

PYPROJECT = Path(__file__).resolve().parent.parent / "pyproject.toml"

#: one clause of a constraint pip reads as Poetry does
_CLAUSE = re.compile(r"^(>=|<=|==|!=|>|<)[0-9][0-9A-Za-z.+!]*$")


class Refused(Exception):
    pass


def _constraint(name, value):
    if isinstance(value, dict):
        extra_keys = sorted(set(value) - {"version", "optional"})
        if extra_keys:
            raise Refused("{}: keys {} cannot be expressed as a pip requirement".format(
                name, ", ".join(extra_keys)))
        if "version" not in value:
            raise Refused("{}: no version constraint".format(name))
        value = value["version"]
    if not isinstance(value, str):
        raise Refused("{}: a {} of constraints cannot be expressed as one pip "
                      "requirement".format(name, type(value).__name__))
    clauses = [c.replace(" ", "") for c in value.split(",")]
    for clause in clauses:
        if not _CLAUSE.match(clause):
            raise Refused("{}: the constraint {!r} cannot be expressed as a pip "
                          "requirement (use explicit >=/< bounds)".format(name, value))
    return ",".join(clauses)


def requirements(pyproject, extras):
    with open(pyproject, "rb") as f:
        poetry = tomllib.load(f)["tool"]["poetry"]
    deps = poetry.get("dependencies", {})
    known = poetry.get("extras", {})
    out = []
    for extra in extras:
        if extra not in known:
            raise Refused("no extra {!r} in {}".format(extra, pyproject))
        for name in known[extra]:
            if name not in deps:
                raise Refused("{}: in extra {!r} but not a dependency".format(name, extra))
            out.append(name + _constraint(name, deps[name]))
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pyproject", default=str(PYPROJECT))
    parser.add_argument("extras", nargs="+")
    args = parser.parse_args(argv)
    try:
        lines = requirements(args.pyproject, args.extras)
    except Refused as exc:
        print("error: {}".format(exc), file=sys.stderr)
        return 2
    for line in lines:
        print(line)
    return 0


if __name__ == "__main__":
    sys.exit(main())
