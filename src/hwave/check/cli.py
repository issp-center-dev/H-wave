"""The command ``hwave_check``."""
import argparse
import dataclasses
import json
import sys

import hwave
from hwave.check._validate import PROGRAMS, validate


def _merged(findings):
    """The findings, those that differ only in the program as one, with the
    list of programs."""
    merged = {}
    for finding in findings:
        merged.setdefault(dataclasses.replace(finding, program=None), []).append(finding.program)
    return merged.items()


def _print(report):
    print("{}: checked for {}".format(report.path, ", ".join(report.programs)))
    several = len(report.programs) > 1
    for finding, programs in _merged(report.findings):
        place = "" if finding.line is None else "line {}: ".format(finding.line)
        text = "{}: {}{}".format(finding.level, place, finding.message)
        if several:
            text += " [{}]".format(", ".join(programs))
        print("  " + text.replace("\n", "\n    "))
    print("Checked:")
    for text in report.checked:
        print("  - " + text)
    if report.not_checked:
        print("Not checked:")
        for text in report.not_checked:
            print("  - " + text)
    counts = [sum(f.level == level for f, _ in _merged(report.findings))
              for level in ("error", "warning")]
    if any(counts):
        print("{} error(s), {} warning(s)".format(*counts))
    else:
        print("no problems found by these checks")


def _json(report):
    data = dataclasses.asdict(report)
    data["ok"] = report.ok
    print(json.dumps(data, indent=2, ensure_ascii=False))


def main(argv=None):
    """Exit status: 0 without errors, 1 with errors, 2 when the input cannot
    be read."""
    parser = argparse.ArgumentParser(
        prog="hwave_check",
        description="Check an input file of H-wave, and the files it names, without a calculation.")
    parser.add_argument("input", help="TOML file, or a directory with exactly one")
    parser.add_argument("--program", choices=PROGRAMS,
                        help="the program that will read the input (default: from its sections)")
    parser.add_argument("--no-files", action="store_true",
                        help="check only the input file, not the files it names")
    parser.add_argument("--json", action="store_true", help="print the result as JSON")
    parser.add_argument("--version", action="version", version="hwave " + hwave.__version__)
    args = parser.parse_args(argv)
    try:
        report = validate(args.input, args.program, files=not args.no_files)
    except OSError as error:
        print("hwave_check: {}".format(error), file=sys.stderr)
        sys.exit(2)
    (_json if args.json else _print)(report)
    sys.exit(0 if report.ok else 1)


if __name__ == "__main__":
    main()
