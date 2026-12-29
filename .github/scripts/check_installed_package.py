"""Run the installed commands of H-wave on two small inputs of the test suite.

    python .github/scripts/check_installed_package.py

Run it with the Python of an environment that contains the built wheel, from
a directory outside the repository. The results are written to a temporary
directory, and the energies are compared with the reference of the test suite.
"""
import pathlib
import shutil
import subprocess
import sys
import tempfile

import hwave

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


def main():
    if ROOT in pathlib.Path(hwave.__file__).resolve().parents:
        sys.exit(f"this is not an installed package: {hwave.__file__}")
    print("hwave", hwave.__version__, hwave.__file__)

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
        if not reference:
            sys.exit(f"{case}: empty reference")
        for name, value in reference.items():
            if name not in result or abs(result[name] - value) > 1.0e-8:
                sys.exit(f"{case}: {name} = {result.get(name)}, "
                         f"expected {value}")
        print(case, "ok")


if __name__ == "__main__":
    main()
