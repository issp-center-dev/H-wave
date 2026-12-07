"""Analyse the temperature scan of make_runs.py (the worked example of the
manual page "Plotting results").

    python analyse.py [OUT_DIR]      # default OUT_DIR: analysis

reads the runs ``T_*/input.toml`` next to this file into one scan table,
exports the table and the run at the lowest T, and draws the gap of that run
and lambda against T. OUT_DIR must not hold the outputs of an earlier call
(an export never overwrites).

Needs the optional extra ``plot`` (``pip install "hwave[plot]"``).
"""
import sys
from pathlib import Path

import hwave.results as hr

HERE = Path(__file__).resolve().parent

OBSERVABLES = ["lambda", "chi_s_max", "chi_s_min_static", "gap_symmetry",
               "gap_symmetry_weight"]


def main(run_tomls, out_dir):
    """Scan, export and plot the runs of ``run_tomls`` into the directory
    ``out_dir`` (created when missing); returns the paths written."""
    import matplotlib
    matplotlib.use("Agg")                  # draw into files, no window
    import matplotlib.pyplot as plt

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # one row per run: path, mode, T and the observables
    table = hr.scan(run_tomls, params=["T"], observables=OBSERVABLES,
                    point_group="C4v")
    for i in range(len(table)):
        print("  ".join("{}={}".format(name, table.columns[name][i])
                        for name in ["T"] + OBSERVABLES))
    for problem in table.problems:
        print("problem:", problem.row, problem.column, problem.severity,
              problem.message)
    scan_dir = hr.export_scan(table, out_dir / "scan")

    # the run at the lowest temperature
    rows = [i for i in range(len(table)) if table.columns["T"][i] is not None]
    lowest = min(rows, key=lambda i: table.columns["T"][i])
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
    tomls = sorted(HERE.glob("T_*/input.toml"))
    if not tomls:
        sys.exit("no run: call python make_runs.py first")
    main(tomls, sys.argv[1] if len(sys.argv) > 1 else "analysis")
