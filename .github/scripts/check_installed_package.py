"""Run the installed commands of H-wave on two small inputs of the test suite.

    python .github/scripts/check_installed_package.py

Run it with the Python of an environment that contains the built wheel, from
a directory outside the repository. The results are written to a temporary
directory. Each run must converge, and its energies are compared with the
reference of the test suite. The installed version must be the one of the
repository.
"""
import importlib.metadata
import math
import pathlib
import shutil
import subprocess
import sys
import tempfile

import hwave
from check_release_version import read_version

ROOT = pathlib.Path(__file__).resolve().parents[2]
BIN = pathlib.Path(sys.executable).parent
COMMANDS = ("hwave", "hwave_dos", "hwave_sc", "hwave_sigma_split",
            "hwave_tsweep")
CASES = ("uhfr/coulombintra", "uhfk/coulombintra")


def energies(path):
    rows = {}
    for line in path.read_text().splitlines():
        if "=" in line:
            name, value = line.split("=", 1)
            rows[name.strip().lower()] = float(value)
    return rows


def case_problems(result, reference, status):
    """Return what is wrong with one run (empty: it agrees)."""
    errors = []
    if "converged = true" not in status.splitlines():
        errors.append("the calculation did not converge")
    if not reference:
        errors.append("empty reference")
    for name, value in reference.items():
        # written so that nan and inf fail on either side
        difference = abs(result.get(name, math.nan) - value)
        if not difference <= 1.0e-8:
            errors.append(f"{name} = {result.get(name)}, expected {value}")
    return errors


def main():
    if ROOT in pathlib.Path(hwave.__file__).resolve().parents:
        sys.exit(f"this is not an installed package: {hwave.__file__}")
    print("hwave", hwave.__version__, hwave.__file__)
    versions = (hwave.__version__, importlib.metadata.version("hwave"))
    expected = read_version(ROOT, "pyproject.toml")
    if versions != (expected, expected):
        sys.exit(f"installed version {versions}, expected {expected}")

    for command in COMMANDS:
        subprocess.run([BIN / command, "--help"], check=True,
                       stdout=subprocess.DEVNULL)
        print(command, "--help: ok")

    for case in CASES:
        with tempfile.TemporaryDirectory() as tmp:
            work = pathlib.Path(tmp) / "case"
            shutil.copytree(ROOT / "tests" / case, work,
                            ignore=shutil.ignore_patterns("output"))
            subprocess.run([BIN / "hwave", "input.toml"], cwd=work, check=True)
            result = energies(work / "output" / "energy.dat")
            reference = energies(work / "output_ref" / "energy.dat")
            status = (work / "output" / "scf_status.dat").read_text()
        errors = case_problems(result, reference, status)
        if errors:
            sys.exit(f"{case}: " + "; ".join(errors))
        print(case, "ok")


if __name__ == "__main__":
    main()
