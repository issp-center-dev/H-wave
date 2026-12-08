"""Analyse the temperature scan of make_runs.py (the worked example of the
manual page "Plotting results").

    python analyse.py [OUT_DIR]               # default OUT_DIR: analysis
    python analyse.py --runs DIR [OUT_DIR]    # runs of make_runs.py --dest DIR

reads the runs ``T_*/input.toml`` (next to this file, or under the
directory given with ``--runs``) into one scan table, exports the table and
the run at the lowest T, and draws the gap of that run and lambda against
T. OUT_DIR must not hold the outputs of an earlier call (an export never
overwrites): to run the script again, pass another OUT_DIR or remove the
old one.

Needs the optional extra ``plot`` (``pip install "hwave[plot]"``).
"""
import argparse
import math
from pathlib import Path

import hwave.results as hr

HERE = Path(__file__).resolve().parent

OBSERVABLES = ["lambda", "chi_s_max", "chi_s_min_static", "gap_symmetry",
               "gap_symmetry_weight"]


def scan_runs(run_tomls):
    """One row per run: path, mode, T and the observables. T is read as a
    float column, so a run whose T cannot be read holds NaN there."""
    return hr.scan(run_tomls, params=[("T", "float")], observables=OBSERVABLES,
                   point_group="C4v")


def lowest_T_row(table):
    """The row of ``table`` with the lowest T. A run whose T could not be
    read (NaN, or None in a column of another type) is passed over."""
    temperatures = table.columns["T"]
    rows = [i for i in range(len(table))
            if temperatures[i] is not None and math.isfinite(temperatures[i])]
    if not rows:
        raise SystemExit("no run of the scan has a temperature T (see the problems "
                         "printed above)")
    return min(rows, key=lambda i: temperatures[i])


def find_runs(runs_dir):
    """The input files ``T_*/input.toml`` under ``runs_dir``."""
    tomls = sorted(Path(runs_dir).glob("T_*/input.toml"))
    if not tomls:
        raise SystemExit("no run under {}: call python make_runs.py --dest {} first "
                         "(or pass the directory of the runs with --runs)"
                         .format(runs_dir, runs_dir))
    return tomls


def parse_args(argv=None):
    """The command line: ``--runs`` (default: next to this file) and
    ``OUT_DIR`` (default: analysis)."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--runs", default=str(HERE),
                        help="the directory of the run directories T_* (the --dest "
                             "of make_runs.py)")
    parser.add_argument("out_dir", nargs="?", default="analysis",
                        help="the directory of the outputs")
    return parser.parse_args(argv)


def main(run_tomls, out_dir):
    """Scan, export and plot the runs of ``run_tomls`` into the directory
    ``out_dir`` (created when missing); returns the paths written."""
    try:
        import matplotlib
        matplotlib.use("Agg")              # draw into files, no window
        import matplotlib.pyplot as plt
    except ImportError:
        raise SystemExit('analyse.py needs matplotlib: pip install "hwave[plot]"')

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    table = scan_runs(run_tomls)
    for i in range(len(table)):
        print("  ".join("{}={}".format(name, table.columns[name][i])
                        for name in ["T"] + OBSERVABLES))
    for problem in table.problems:
        print("problem:", problem.row, problem.column, problem.severity,
              problem.message)
    scan_dir = hr.export_scan(table, out_dir / "scan")

    # the run at the lowest temperature
    lowest = lowest_T_row(table)
    run = hr.open_run(table.columns["path"][lowest])
    symmetry = hr.gap_symmetry(run, point_group="C4v")
    print("lowest T:", table.columns["T"][lowest], "dominant:", symmetry.dominant,
          symmetry.labels[symmetry.dominant],
          "weight {:.6f}".format(symmetry.weights[symmetry.dominant]))
    run_dir = hr.export(run, out_dir / "run_lowest_T", point_group="C4v")

    fig, ax = plt.subplots()
    hr.plot_gap(hr.read_pairing_gap(run), symmetry=symmetry, ax=ax)
    gap_png = out_dir / "gap.png"
    fig.savefig(gap_png, dpi=100)
    plt.close(fig)

    fig, ax = plt.subplots()
    hr.plot_scan(table, "T", "lambda", ax=ax)
    lambda_png = out_dir / "lambda_T.png"
    fig.savefig(lambda_png, dpi=100)
    plt.close(fig)
    return {"scan": scan_dir, "run": run_dir, "gap": gap_png, "lambda": lambda_png}


if __name__ == "__main__":
    args = parse_args()
    main(find_runs(args.runs), args.out_dir)
