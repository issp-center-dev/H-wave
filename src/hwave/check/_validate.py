"""The check of an input file without a calculation."""
import copy
import glob
import os
import re
from dataclasses import replace

from hwave import input_spec, input_values
from hwave.check import _files
from hwave.check._collect import Collector, profile_kept
from hwave.check._report import CheckReport, Finding

#: what ``program`` may be
PROGRAMS = ("hwave", "hwave_sc", "hwave_tsweep")

_SWEEP = "continuation"
_HEADER = re.compile(r"\s*\[\[?\s*([^\[\]#=]+?)\s*\]\]?\s*(#.*)?$")
_KEY = re.compile(r"""\s*((?:[A-Za-z0-9_-]+|"[^"]*"|'[^']*')(?:\s*\.\s*(?:[A-Za-z0-9_-]+|"[^"]*"|'[^']*'))*)\s*=""")


def validate(path, program=None, *, files=True):
    """Check an input file as far as that is possible without a calculation,
    and return a :class:`CheckReport`.

    ``path`` is a TOML file, or a directory that holds exactly one. ``program``
    is ``"hwave"``, ``"hwave_sc"`` or ``"hwave_tsweep"``. By default it is
    ``hwave_tsweep`` for an input with ``[continuation]``, both ``hwave`` and
    ``hwave_sc`` for one with ``[eliashberg]``, and ``hwave`` otherwise. With
    ``files = False`` only the TOML file itself is read.

    The names in the input are taken relative to the current directory, as the
    programs do; ``hwave_tsweep`` takes ``path_to_input`` relative to the
    directory of the input file. Nothing is computed or written. Problems of the
    input never raise: they are in ``findings``. OSError is raised when there is
    no input to read, and ValueError for an unknown ``program``.

    Do not call this while another thread of the process runs a calculation:
    the timing records of the solvers are put back at the end, and a Python
    warning of the other thread may be taken for one of the input."""
    if program is not None and program not in PROGRAMS:
        raise ValueError("program must be one of {}, got {!r}".format(
            ", ".join(repr(name) for name in PROGRAMS), program))
    path = _input_file(os.fspath(path))
    with open(path, "rb") as stream:
        content = stream.read()
    tables, text, problem = _parse(content, path)
    if problem is not None:
        programs = (program or "hwave",)
        return CheckReport(path, programs, (replace(problem, program=programs[0]),),
                           ("the TOML syntax",),
                           ("everything else: the file is not valid TOML",))
    programs = (program,) if program else _programs(tables)
    base = os.path.dirname(os.path.abspath(path))
    lines = _lines(text)
    findings, checked, not_checked = [], ["the TOML syntax"], []
    with profile_kept():
        for name in programs:
            found = Collector(name)
            if name == "hwave_tsweep":
                _sweep(found, tables, base, files)
            else:
                # a missing result of hwave is normal when hwave is to run first
                _single(found, tables, base, files, "info" if len(programs) > 1 else "warning")
            if not files:
                found.not_checked.append("the files that the input names: not asked for")
            findings += [_located(finding, path, lines) for finding in found.findings]
            checked += found.checked
            not_checked += found.not_checked
    return CheckReport(path, tuple(programs), tuple(findings), tuple(dict.fromkeys(checked)),
                       tuple(dict.fromkeys(not_checked)))


def _input_file(path):
    if not os.path.isdir(path):
        return path
    names = sorted(glob.glob(os.path.join(glob.escape(path), "*.toml")))
    if len(names) != 1:
        raise FileNotFoundError("{}: the directory must hold exactly one .toml file, it has {}"
                                .format(path, ", ".join(map(os.path.basename, names)) or "none"))
    return names[0]


def _parse(content, path):
    """``(tables, text, None)``, or ``(None, None, Finding)``."""
    import tomli
    try:
        text = content.decode("utf-8")
        return tomli.loads(text), text, None
    except UnicodeDecodeError as error:
        line = content.count(b"\n", 0, error.start) + 1
        reason = "the file is not UTF-8 text (line {})".format(line)
    except tomli.TOMLDecodeError as error:
        reason = str(error)
        place = re.search(r"at line (\d+)", reason)
        line = (int(place.group(1)) if place
                else text.count("\n") + 1 if "end of document" in reason else None)
    return None, None, Finding("error", "syntax", "{}: {}.".format(path, reason), file=path,
                               line=line)


def _programs(tables):
    sections = {name.lower() for name in tables}
    if _SWEEP in sections:
        return ("hwave_tsweep",)
    return ("hwave", "hwave_sc") if "eliashberg" in sections else ("hwave",)


# strings and comments, as a valid TOML file has them
_TEXT = re.compile(r'''"""(?:\\.|(?!""").)*"{3,5}|\'{3}.*?\'{3,5}|"(?:\\.|[^"\\\n])*"|'[^'\n]*'|#[^\n]*''',
                   re.DOTALL)


# lines of the input ------------------------------------------------------------

def _names(dotted):
    parts = re.findall(r"""[A-Za-z0-9_-]+|"[^"]*"|'[^']*'""", dotted)
    return [part.strip("\"'") for part in parts]


def _canonical(table, name):
    """The key in lower case, as findings and lines are compared."""
    known = input_spec.canonical_name(table, name) if table in input_spec.TABLES else None
    return (known or name).lower()


def _lines(text):
    """``{(table, key): [line, ...]}`` of the keys and the table headers."""
    # the lines inside a longer string may look like one of them
    text = _TEXT.sub(lambda found: "\n" * found.group().count("\n")
                     if found.group().startswith(('"""', "'''")) else found.group(), text)
    places, table = {}, []
    # splitlines() also breaks at characters that TOML allows in a line
    for number, line in enumerate(text.split("\n"), 1):
        header, key = _HEADER.match(line), _KEY.match(line)
        if header:
            table = _names(header.group(1))
            full = table
        elif key:
            full = table + _names(key.group(1))
        else:
            continue
        if full:
            parent = ".".join(full[:-1]).lower()
            places.setdefault((parent, _canonical(parent, full[-1])), []).append(number)
    return places


def _located(finding, path, lines):
    """A finding without a file is about the input file itself."""
    if finding.file is not None:
        return finding
    line = None
    if finding.key is not None:
        place = finding.table.lower(), _canonical(finding.table, finding.key)
    else:
        parent, _, name = finding.table.rpartition(".")
        place = parent.lower(), name.lower()
    numbers = lines.get(place, ())
    if len(numbers) == 1:
        line = numbers[0]
    return replace(finding, file=path, line=line)


# programs ------------------------------------------------------------------------

def _take(found, findings):
    """Add the findings of :mod:`hwave.input_spec`; their messages name the
    table already."""
    for one in findings:
        new = Finding(one.level, one.code, one.message, one.table, one.key,
                      suggestion=one.suggestion, program=found.program)
        if new not in found.findings:
            found.findings.append(new)


def _single(found, tables, base, files, other_runs):
    found.checked.append("the names of the sections and keys, and the values")
    tables, findings = input_values.check_settings(tables, found.program)
    _take(found, findings)
    solver = found.program
    if solver == "hwave":
        solver = _files.contents(tables, "mode").get("mode")
    if not files:
        return
    if solver not in input_spec.SOLVER_MODES + ("hwave_sc",):
        found.not_checked.append("the files: the mode is not known")
        return
    _files.check(found, tables, solver, found.errors() == 0, base, other_runs)


def _refusals(found, function, *args, table=""):
    """``(True, result)`` of a check of hwave_tsweep."""
    def call():
        try:
            return None, function(*args)
        except input_spec.InputError as error:
            return error.findings, None
    good, result = found.call(call, code="conflict", table=table)
    if good and result[0] is not None:
        _take(found, result[0])
        return False, None
    return good, result[1] if good else None


def _sweep(found, tables, base, files):
    from hwave import tsweep
    found.checked.append("the names of the sections and keys, and the values")
    tables, findings = input_spec.normalise(tables, "hwave_tsweep")
    _take(found, findings)
    usable = not found.errors()
    for one in findings:
        # the values of the other keys are checked all the same
        if one.level == "error" and one.key is not None and one.code != "duplicate-key":
            inner = _files.contents(tables, one.table) if one.table else tables
            inner.pop(one.key, None)
    good = not any(one.code == "not-a-table" and one.key == _SWEEP for one in findings)
    if good:
        good, plan = _refusals(found, input_values.checked_sweep, tables.get(_SWEEP),
                               table=_SWEEP)
    if good:
        good, ladder = _refusals(found, tsweep.build_ladder, plan, table=_SWEEP)
    if not good:
        # the other tables are checked all the same
        given = _files.contents(tables, _SWEEP)
        plan = {key: given[key] for key in ("run_eliashberg", "warm_start")
                if isinstance(given.get(key), bool)}
        ladder = [1.0]
    pairing, warm_start = plan.get("run_eliashberg", True), plan.get("warm_start", True)
    folder = tsweep._abspath(base, plan.get("output_dir", "tsweep"))
    outputs = [os.path.join(tsweep.rung_dir(folder, number, T), "output")
               for number, T in enumerate(ladder)]
    if usable:
        tables[_SWEEP] = plan
        settled, _ = _refusals(found, tsweep.preflight, tables, plan, ladder, outputs)
        if settled:
            shared = [("[continuation] summary_file", os.path.join(
                          folder, plan.get("summary_file", "lambda_vs_T.dat"))),
                      ("the sweep manifest", os.path.join(folder, tsweep.MANIFEST_NAME))]
            _refusals(found, tsweep._check_sweep_output_names, tables, outputs, pairing,
                      warm_start, shared, table="file.output")
            if pairing:
                _refusals(found, tsweep._check_flex_handover, tables, outputs,
                          table="file.output")
    original = copy.deepcopy(tables)
    if not isinstance(_files.contents(tables, "mode").get("param"), dict):
        if files:
            found.not_checked.append("the files: [mode.param] is missing")
        return
    for name in ("file.input", "file.input.interaction"):
        table = _files.contents(tables, name)
        if isinstance(table.get("path_to_input"), str):
            table["path_to_input"] = tsweep._abspath(base, table["path_to_input"])
    good, steps = _refusals(found, tsweep.make_rung_dicts, tables, ladder[0], outputs[0],
                            pairing and "eliashberg" in tables)
    if not good:
        if files:
            found.not_checked.append("the files: the settings have errors")
        return
    checked = []
    for program, solver, step in zip(("hwave", "hwave_sc"), ("FLEX", "hwave_sc"), steps):
        if step is not None:
            step, findings = input_values.check_settings(step, program)
            checked.append((solver, step))
            # the sweep's own checks give the errors, unless they were left out
            _take(found, [one for one in findings if one.level == "warning"
                          and one.code != "unused-key" or one.level == "error" and not usable])
    settings_good = found.errors() == 0
    if files:
        for solver, step in checked:
            _files.check(found, step, solver, settings_good, base, other_runs=None)
    if plan.get("resume") is not True:
        return
    if not files or found.errors():
        found.not_checked.append("whether the sweep in {} can be resumed".format(folder))
        return

    def resume():
        tsweep._validate_resume(
            tsweep.load_manifest(folder), ladder,
            tsweep.config_fingerprint(original, pairing, base_dir=base),
            version=tsweep._manifest_version(original, pairing))
    found.checked.append("whether the sweep in {} can be resumed".format(folder))
    found.call(resume, code="conflict", table=_SWEEP, key="resume")
