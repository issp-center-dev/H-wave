"""Make (and run) the temperature scan of the worked example of the manual
page "Plotting results".

One run directory per temperature, ``T_0.25``, ``T_0.30`` and ``T_0.35``,
each with a copy of the three model files (``geom.dat``, ``transfer.dat``,
``coulombintra.dat``) and an ``input.toml`` that differs only in T: a
one-orbital square lattice with nearest-neighbour hopping and U = 2, reduced
RPA on an 8 x 8 mesh with 64 Matsubara frequencies, then hwave_sc (static,
singlet) on the stored chi0q.

    python make_runs.py               # write the inputs, run hwave and hwave_sc
    python make_runs.py --write-only  # write the inputs only
    python make_runs.py --dest DIR    # write under DIR (default: next to this file);
                                      # then python analyse.py --runs DIR

The commands ``hwave`` and ``hwave_sc`` must be on the PATH.
"""
import argparse
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent

#: the temperatures of the scan
TEMPERATURES = ("0.25", "0.30", "0.35")

#: the model files copied into every run directory
MODEL_FILES = ("geom.dat", "transfer.dat", "coulombintra.dat")

INPUT = """\
[mode]
  mode = "RPA"
  calc_scheme = "reduced"
[mode.param]
  T = {T}
  filling = 0.4
  CellShape = [8, 8, 1]
  SubShape = [1, 1, 1]
  Nmat = 64
[file]
[file.input]
  path_to_input = "./"
[file.input.interaction]
  path_to_input = "./"
  Geometry = "geom.dat"
  Transfer = "transfer.dat"
  CoulombIntra = "coulombintra.dat"
[file.output]
  path_to_output = "output"
  chi0q = "chi0q"
  chiq = "chiq"
[eliashberg]
  solver_mode = "eigenvalue"
  chi0q_mode = "load"
  pairing_type = "singlet"
  num_eigenvalues = 4
"""


def write_inputs(dest):
    """Write the run directories under ``dest``; returns their input files."""
    tomls = []
    for T in TEMPERATURES:
        run = Path(dest) / "T_{}".format(T)
        run.mkdir(parents=True, exist_ok=True)
        for name in MODEL_FILES:
            shutil.copyfile(HERE / name, run / name)
        toml = run / "input.toml"
        toml.write_text(INPUT.format(T=T))
        tomls.append(toml)
    return tomls


def run_all(tomls):
    """Run ``hwave`` and then ``hwave_sc`` in the directory of each input."""
    for toml in tomls:
        for command in ("hwave", "hwave_sc"):
            subprocess.run([command, toml.name], cwd=toml.parent, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write-only", action="store_true",
                        help="write the inputs without running H-wave")
    parser.add_argument("--dest", default=str(HERE),
                        help="the directory of the run directories")
    args = parser.parse_args()
    tomls = write_inputs(args.dest)
    if not args.write_only:
        run_all(tomls)
    for toml in tomls:
        print(toml)


if __name__ == "__main__":
    main()
