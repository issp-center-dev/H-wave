"""hwave.check.validate and the command hwave_check."""
import copy
import json
import logging
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest
import tomli

from hwave.check import CheckReport, validate
from hwave.check import cli

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TUTORIAL = os.path.join(ROOT, "docs", "tutorial", "Hubbard")
INPUTS = [os.path.join(ROOT, *name.split("/")) for name in (
    ["docs/tutorial/Hubbard/{}/input.toml".format(name) for name in (
        "FLEX/1orb", "FLEX/2orb", "FLEX/iron_2orb", "FLEX/iron_2orb_general", "RPA", "SC",
        "UHFk", "UHFr")]
    + ["docs/tutorial/Hubbard/SC/input_triplet.toml", "sample/RPA/input.toml"]
    + ["docs/{}/source/flex/sample/{}/input.toml".format(language, name)
       for language in ("en", "ja") for name in ("1orb", "2orb", "iron_2orb",
                                                 "iron_2orb_general")]
    + ["docs/{}/source/rpa/sample_sc/{}.toml".format(language, name)
       for language in ("en", "ja") for name in ("input", "input_triplet")]
    + ["tests/uhfk/{}/input.toml".format(name) for name in (
        "2sz0", "2sz1", "CoulombInter", "CoulombIntra", "Exchange", "Ising", "PairHop",
        "PairLift")]
    + ["tests/uhfr/{}/input.toml".format(name) for name in (
        "2sz0", "2sz1", "coulombinter", "coulombintra", "exchange", "hund", "ising", "pairhop",
        "pairlift")])]


class Case:
    """A copy of a tutorial whose files can be changed."""

    def __init__(self, folder):
        self.folder = str(folder)

    def path(self, name="input.toml"):
        return os.path.join(self.folder, name)

    def edit(self, old, new, name="input.toml"):
        with open(self.path(name)) as stream:
            text = stream.read()
        assert old in text
        with open(self.path(name), "w") as stream:
            stream.write(text.replace(old, new, 1))

    def append(self, text, name="input.toml"):
        with open(self.path(name), "a") as stream:
            stream.write(text)

    def write(self, name, text):
        with open(self.path(name), "w") as stream:
            stream.write(text)

    def check(self, *args, **kwargs):
        return validate(self.path(), *args, **kwargs)


@pytest.fixture
def tutorial(tmp_path, monkeypatch):
    def prepare(name):
        target = tmp_path / "run"
        shutil.copytree(os.path.join(TUTORIAL, *name.split("/")), target,
                        ignore=shutil.ignore_patterns("output"))
        monkeypatch.chdir(target)
        return Case(target)
    return prepare


def _only(report, code, level="error"):
    """The single finding with ``code``, which decides the result."""
    found = [f for f in report.findings if f.code == code]
    assert len(found) == 1, report.findings
    assert found[0].level == level
    assert report.ok == (level != "error")
    return found[0]


def _tree(folder):
    return {os.path.join(base, name): os.stat(os.path.join(base, name)).st_mtime_ns
            for base, folders, names in os.walk(folder) for name in folders + names}


# good inputs ---------------------------------------------------------------------

@pytest.mark.parametrize("path", INPUTS, ids=lambda path: os.path.relpath(path, ROOT))
def test_inputs_of_the_repository_pass(path, monkeypatch):
    monkeypatch.chdir(os.path.dirname(path))
    before = _tree(os.path.dirname(path))
    report = validate(path)
    assert report.ok, report.findings
    assert isinstance(report, CheckReport)
    assert report.checked
    assert _tree(os.path.dirname(path)) == before


def test_every_input_of_the_repository_is_covered():
    try:
        listed = subprocess.run(["git", "ls-files", "*.toml"], cwd=ROOT, capture_output=True,
                                text=True, check=True).stdout.split()
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("not a git repository")
    left = {os.path.join(ROOT, name) for name in listed} - set(INPUTS)
    # the files of the Hund case are not in the repository
    assert left == {os.path.join(ROOT, "pyproject.toml"),
                    os.path.join(ROOT, "tests", "uhfk", "Hund", "input.toml")}


@pytest.mark.parametrize("name", ["UHFr", "UHFk", "RPA", "FLEX/1orb"])
def test_a_checked_input_runs(tutorial, name):
    import hwave.qlms
    case = tutorial(name)
    assert case.check().ok
    with open(case.path(), "rb") as stream:
        tables = tomli.load(stream)
    tables["mode"]["param"]["IterationMax"] = 1
    if name == "RPA":
        tables["mode"]["param"].update(CellShape=[4, 4, 1], Nmat=16)
    hwave.qlms.run(input_dict=tables)


def test_no_side_effects(tutorial, capfd):
    from hwave.solver import perf
    case = tutorial("UHFk")
    logger = logging.getLogger("qlms")
    state = (logger.level, list(logger.handlers), list(logger.filters),
             list(logging.getLogger().handlers))
    counts = copy.deepcopy(dict(perf._perf_db_data._db_count))
    random = np.random.get_state()[1].copy()
    before = _tree(case.folder)
    assert case.check().ok
    assert (logger.level, list(logger.handlers), list(logger.filters),
            list(logging.getLogger().handlers)) == state
    assert dict(perf._perf_db_data._db_count) == counts
    assert np.array_equal(np.random.get_state()[1], random)
    assert _tree(case.folder) == before
    assert capfd.readouterr() == ("", "")


# the input file ------------------------------------------------------------------

def test_syntax_error_has_the_line(tutorial):
    case = tutorial("RPA")
    case.edit("T = 0.5", "T = ")
    found = _only(case.check(), "syntax")
    assert (found.line, found.file) == (8, case.path())


def test_file_that_is_not_utf8(tutorial):
    case = tutorial("RPA")
    with open(case.path(), "wb") as stream:
        stream.write(b"[mode]\n# \xff\n")
    assert _only(case.check(), "syntax").line == 2


def test_names_and_values_are_reported_together_with_lines(tutorial):
    case = tutorial("RPA")
    case.edit("Nmat = 1024", "Nmats = 1024")
    case.edit("T = 0.5", 'T = "0.5"')
    report = case.check()
    lines = {f.code: (f.key, f.line) for f in report.findings if f.level == "error"}
    assert lines["unknown-key"] == ("Nmats", 12)
    assert lines["wrong-type"] == ("T", 8)
    assert any("the settings have errors" in text for text in report.not_checked)


def test_line_of_a_key_in_another_case(tutorial):
    case = tutorial("RPA")
    case.edit("[mode]", "[Mode]")
    case.edit("[mode.param]", "[Mode.Param]")
    case.edit("T = 0.5", "t = -1")
    assert _only(case.check(), "out-of-range").line == 8


def test_no_line_when_the_key_is_not_unique(tutorial):
    case = tutorial("RPA")
    case.edit("T = 0.5", "T = -1")
    case.append('x-note = """\n[mode.param]\nT = 3\n"""\n')
    report = case.check()
    assert next(f for f in report.findings if f.key == "T").line is None


@pytest.mark.parametrize("text, programs", [
    ("", ("hwave",)),
    ("[Eliashberg]\n", ("hwave", "hwave_sc")),
    ("[eliashberg]\n[continuation]\n", ("hwave_tsweep",)),
])
def test_programs_by_section(tmp_path, text, programs):
    path = tmp_path / "input.toml"
    path.write_text(text)
    report = validate(path)
    assert report.programs == programs
    assert not report.ok
    assert {f.program for f in report.findings} == set(programs)


def test_unknown_program(tmp_path):
    with pytest.raises(ValueError, match="program must be one of"):
        validate(tmp_path, "hwave_dos")


def test_directory(tutorial):
    case = tutorial("RPA")
    assert validate(case.folder).path == case.path()
    shutil.copy(case.path(), case.path("second.toml"))
    with pytest.raises(FileNotFoundError, match="input.toml, second.toml"):
        validate(case.folder)


# files ---------------------------------------------------------------------------

def test_every_missing_file_is_named(tutorial):
    case = tutorial("RPA")
    os.remove(case.path("geom.dat"))
    os.remove(case.path("transfer.dat"))
    report = case.check()
    missing = [f for f in report.findings if f.code == "missing-file"]
    assert [f.key for f in missing] == ["Geometry", "Transfer"]
    assert all("[file.input.interaction]" in f.message and f.file in f.message for f in missing)
    assert case.check(files=False).ok


def test_hint_when_started_elsewhere(tutorial, monkeypatch, tmp_path):
    case = tutorial("RPA")
    monkeypatch.chdir(tmp_path)
    report = case.check()
    assert all("run the program there" in f.message for f in report.findings)


def test_required_file_is_not_given(tutorial):
    case = tutorial("UHFk")
    case.edit('Geometry = "geom.dat"', "")
    assert _only(case.check(), "missing-key").key == "Geometry"


@pytest.mark.parametrize("name, files", [
    ("UHFk", ("transfer.dat", "coulombinter.dat")), ("UHFr", ("trans.def", "coulombintra.def"))])
def test_every_broken_file_is_named(tutorial, name, files):
    case = tutorial(name)
    for file in files:
        case.write(file, "one\ntwo\nthree\nfour\nfive\nsix x\n")
    found = [f for f in case.check().findings if f.code == "unreadable-file"]
    assert sorted(os.path.basename(f.file) for f in found) == sorted(files)
    assert all(f.file in f.message and f.key in f.message for f in found)


@pytest.mark.parametrize("name, file, old", [
    ("UHFk", "transfer.dat", None), ("UHFr", "coulombintra.def", "8.000000000000000")])
def test_value_that_is_not_finite(tutorial, name, file, old):
    case = tutorial(name)
    if old is None:
        with open(case.path(file)) as stream:
            old = stream.read().split("\n")[4].split()[5]
    case.edit(old, "nan", file)
    report = case.check()
    assert not report.ok
    assert [os.path.basename(f.file) for f in report.findings if f.level == "error"] == [file]


def test_geometry_that_is_not_finite(tutorial):
    case = tutorial("RPA")
    case.edit("1.0", "inf", "geom.dat")
    assert _only(case.check(), "unreadable-file").key == "Geometry"


# UHFr ----------------------------------------------------------------------------

@pytest.mark.parametrize("file, old, new, text", [
    ("trans.def", "    4     0     0     0 ", "    8     0     0     0 ", "outside 0..7"),
    ("trans.def", "    4     0     0     0 ", "    4     2     0     0 ", "spin"),
    ("coulombintra.def", "    0 ", "   -1 ", "outside 0..7"),
    ("greenone.def", "    0     0     0     0", "    9     0     0     0", "outside 0..7"),
])
def test_uhfr_index_out_of_range(tutorial, file, old, new, text):
    case = tutorial("UHFr")
    case.edit(old, new, file)
    found = _only(case.check(), "index-out-of-range")
    assert text in found.message
    assert os.path.basename(found.file) == file


@pytest.mark.parametrize("strict, level", [("false", "warning"), ("true", "error")])
def test_uhfr_hermiticity(tutorial, strict, level):
    case = tutorial("UHFr")
    case.edit("    4     0     0     0         1.0", "    4     0     0     0         2.0",
              "trans.def")
    case.edit("T = 0.0", "T = 0.0\nstrict_hermite = " + strict)
    assert "0 0 4 0" in _only(case.check(), "not-hermitian", level).message


def test_uhfr_unused_site(tutorial):
    case = tutorial("UHFr")
    case.edit("Nsite = 8", "Nsite = 9")
    found = _only(case.check(), "unused-site", "warning")
    assert found.line == 7 and "8" in found.message


def test_uhfr_too_many_electrons(tutorial):
    case = tutorial("UHFr")
    case.edit("Ncond = 8", "Ncond = 17")
    assert not case.check().ok


def test_uhfr_spin_flip_with_fixed_sz(tutorial):
    case = tutorial("UHFr")
    case.edit("    4     0     0     0 ", "    4     0     0     1 ", "trans.def")
    case.edit("    0     0     4     0 ", "    0     1     4     0 ", "trans.def")
    assert "2Sz" in _only(case.check(), "conflict").message


@pytest.mark.parametrize("name, old, ok", [("UHFk", "Ncond = 16", True),
                                           ("RPA", "mu = 0.0", False)])
def test_no_electrons_count_as_not_given_in_uhf_only(tutorial, name, old, ok):
    case = tutorial(name)
    case.edit(old, "Ncond = 0\nfilling = 0.5")
    assert case.check().ok == ok


# UHFk ----------------------------------------------------------------------------

def test_uhfk_refusal_of_the_solver(tutorial):
    case = tutorial("UHFk")
    case.edit("SubShape = [ 2, 2, 1 ]", "SubShape = [ 3, 2, 1 ]")
    report = case.check()
    assert not report.ok
    assert any("SubShape" in f.message for f in report.findings)


def test_uhfk_orbital_out_of_range(tutorial):
    case = tutorial("UHFk")
    with open(case.path("coulombinter.dat")) as stream:
        row = stream.read().split("\n")[4]
    words = row.split()
    case.edit(row, " ".join(words[:3] + ["1", "7"] + words[5:]), "coulombinter.dat")
    assert not case.check().ok


def test_uhfk_initial_state(tutorial):
    case = tutorial("UHFk")
    case.edit('# initial = "green_init.dat.npz"', 'initial = "initial.npz"')
    np.savez(case.path("initial.npz"), green=np.zeros((3, 3)))
    found = [f for f in case.check().findings if f.level == "error"]
    assert [f.key for f in found] == ["initial"]
    # the file is closed again
    os.remove(case.path("initial.npz"))


# RPA and FLEX ----------------------------------------------------------------------

def test_rpa_interaction_orbital(tutorial):
    case = tutorial("RPA")
    with open(case.path("coulombinter.dat")) as stream:
        row = stream.read().split("\n")[4]
    words = row.split()
    for new in ("0", "2"):
        case.edit(row, " ".join(words[:3] + [new] + words[4:]), "coulombinter.dat")
        report = case.check()
        assert not report.ok
        assert all(f.key == "CoulombInter" for f in report.findings if f.level == "error")
        case.edit(" ".join(words[:3] + [new] + words[4:]), row, "coulombinter.dat")
    assert case.check().ok


@pytest.mark.parametrize("name", ["RPA", "FLEX/1orb"])
def test_transfer_without_partner_is_a_warning(tutorial, name):
    case = tutorial(name)
    with open(case.path("transfer.dat")) as stream:
        row = next(line for line in stream if len(line.split()) == 7)
    words = row.split()
    case.edit(row, " ".join(words[:5] + ["0.123", "0.0"]) + "\n", "transfer.dat")
    found = _only(case.check(), "not-hermitian", "warning")
    assert found.key == "Transfer"


def test_subshape_has_to_divide_cellshape(tutorial):
    case = tutorial("RPA")
    case.edit("SubShape = [1,1,1]", "SubShape = [3,1,1]")
    assert not case.check().ok


def test_electrons_do_not_fit(tutorial):
    case = tutorial("RPA")
    case.edit("mu = 0.0", "Ncond = 2048")
    found = _only(case.check(), "out-of-range")
    assert found.key == "Ncond" and "2048 states" in found.message


def test_reduced_scheme_without_the_exchange(tutorial):
    case = tutorial("RPA")
    case.edit('mode = "RPA"', 'mode = "RPA"\n  calc_scheme = "reduced"')
    case.edit('CoulombInter = "coulombinter.dat"', 'PairHop = "pairhop.dat"')
    shutil.copy(case.path("coulombintra.dat"), case.path("pairhop.dat"))
    assert _only(case.check(), "conflict").key == "calc_scheme"


def test_scheme_is_needed_without_interaction(tutorial):
    case = tutorial("RPA")
    case.edit('CoulombInter = "coulombinter.dat"', "")
    case.edit('CoulombIntra = "coulombintra.dat"', "")
    assert _only(case.check(), "conflict").key == "calc_scheme"
    case.edit('mode = "RPA"', 'mode = "RPA"\n  calc_scheme = "general"')
    assert case.check().ok


def _chi0q_init(case, **members):
    case.edit('# chi0q_init = "chi0q.npz"', 'chi0q_init = "chi0q.npz"')
    np.savez(case.path("chi0q.npz"), **members)


def test_archive_of_other_settings_is_a_warning(tutorial):
    case = tutorial("RPA")
    _chi0q_init(case, chi0q=np.zeros(2), nmat=512, state_beta=4.0)
    report = case.check()
    assert report.ok
    texts = [f.message for f in report.findings if f.code == "archive-mismatch"]
    assert len(texts) == 2
    assert "Nmat = 512" in texts[0] and "T = 0.25" in texts[1]


def test_archive_of_the_same_settings(tutorial):
    case = tutorial("RPA")
    _chi0q_init(case, chi0q=np.zeros(2), nmat=1024, state_beta=2.0)
    assert case.check().findings == ()


def test_archive_that_records_no_settings_is_listed(tutorial):
    case = tutorial("RPA")
    _chi0q_init(case, chi0q=np.zeros(2))
    report = case.check()
    assert report.findings == ()
    assert any("chi0q.npz" in text for text in report.not_checked)


def test_archive_without_the_array(tutorial):
    case = tutorial("RPA")
    _chi0q_init(case, other=np.zeros(2))
    assert "'chi0q'" in _only(case.check(), "unreadable-file").message


def test_file_that_is_no_archive(tutorial):
    case = tutorial("RPA")
    _chi0q_init(case)
    case.write("chi0q.npz", "text")
    assert _only(case.check(), "unreadable-file").key == "chi0q_init"


# hwave_sc --------------------------------------------------------------------------

def test_missing_result_of_hwave(tutorial):
    case = tutorial("SC")
    assert _only(case.check(), "missing-archive", "info").program == "hwave_sc"
    _only(case.check("hwave_sc"), "missing-archive", "warning")


def test_result_of_hwave_with_other_settings(tutorial):
    case = tutorial("SC")
    os.mkdir(case.path("output"))
    np.savez(case.path(os.path.join("output", "chi0q.npz")), chi0q=np.zeros(2), nmat=256)
    found = _only(case.check("hwave_sc"), "archive-mismatch", "warning")
    assert "256" in found.message


def test_transfer_orbital_in_hwave_sc(tutorial):
    """RPA ignores a second spin block in Transfer; hwave_sc would index with it."""
    case = tutorial("SC")
    case.edit("   0    1    0    1    2 ", "   0    1    0    1    5 ", "transfer.dat")
    found = [f for f in case.check("hwave_sc").findings if f.code == "index-out-of-range"]
    assert [f.key for f in found] == ["Transfer"]


def test_hwave_sc_refusal_by_dynamic_solver(tutorial):
    case = tutorial("SC")
    case.edit('chi0q_mode = "load"', 'chi0q_mode = "flex"\n  frequency = "dynamic"\n'
              '  seed_eigenvector = "seed.npz"')
    found = _only(case.check("hwave_sc"), "missing-file")
    assert found.key == "seed_eigenvector"


def test_spin_orbital_input(tutorial):
    case = tutorial("SC")
    case.edit('mode = "RPA"', 'mode = "RPA"\n  enable_spin_orbital = true')
    case.edit("orbital_site = [0, 1]", "#")
    case.edit('pairing_type = "singlet"', "")
    report = case.check("hwave_sc")
    # two orbitals of the files are one orbital with spin
    assert any(f.code == "index-out-of-range" for f in report.findings)


# hwave_tsweep ----------------------------------------------------------------------

def _sweep(case, text="temperatures = [0.5, 0.4]\n"):
    case.append("\n[continuation]\nrun_eliashberg = false\n" + text)


def test_sweep(tutorial, monkeypatch, tmp_path):
    case = tutorial("FLEX/1orb")
    _sweep(case)
    monkeypatch.chdir(tmp_path)     # its names are relative to the input file
    report = case.check()
    assert report.programs == ("hwave_tsweep",)
    assert report.findings == ()
    assert not os.path.exists(case.path("tsweep"))


def test_sweep_with_pairing(tutorial):
    case = tutorial("FLEX/1orb")
    case.append('\n[eliashberg]\nchi0q_mode = "flex"\nfrequency = "dynamic"\n'
                "[continuation]\ntemperatures = [0.5, 0.4]\n")
    report = case.check()
    assert report.ok, report.findings
    assert not any(f.code == "missing-archive" for f in report.findings)


def test_sweep_with_errors(tutorial):
    case = tutorial("FLEX/1orb")
    _sweep(case, "temperatures = [0.5, -1]\n")
    case.edit("Nmat = 64", "Nmat = 0")
    os.remove(case.path("geom.dat"))
    found = {f.key: f for f in case.check().findings if f.level == "error"}
    assert set(found) == {"temperatures", "Nmat", "Geometry"}
    assert found["temperatures"].table == "continuation"
    assert all(f.program == "hwave_tsweep" for f in found.values())


def test_sweep_names_and_values_together(tutorial):
    case = tutorial("FLEX/1orb")
    _sweep(case)
    case.edit("Nmat = 64", "Nmat = 0")
    case.edit("Mix = 0.2", "Mixx = 0.2")
    for files in (True, False):
        keys = [f.key for f in case.check(files=files).findings if f.level == "error"]
        assert sorted(keys) == ["Mixx", "Nmat"]


def test_sweep_of_another_solver(tutorial):
    case = tutorial("RPA")
    case.edit("mu = 0.0", "filling = 0.5")
    _sweep(case)
    assert 'mode = "FLEX"' in _only(case.check(), "conflict").message


# the command -----------------------------------------------------------------------

def _command(capsys, *args):
    with pytest.raises(SystemExit) as end:
        cli.main(list(args))
    return end.value.code, capsys.readouterr()


def test_command(tutorial, capsys):
    case = tutorial("RPA")
    status, output = _command(capsys, "input.toml")
    assert status == 0
    assert "no problems found by these checks" in output.out
    assert "Not checked:" in output.out
    case.edit("T = 0.5", "T = -1")
    status, output = _command(capsys, "input.toml", "--no-files")
    assert status == 1
    assert "error: line 8: [mode.param] T" in output.out


def test_command_merges_the_programs(tutorial, capsys):
    case = tutorial("SC")
    case.edit("Nmat = 512", "Nmat = -2")
    status, output = _command(capsys, "input.toml", "--no-files")
    assert status == 1
    assert output.out.count("Nmat") == 1
    assert "[hwave, hwave_sc]" in output.out
    status, output = _command(capsys, "input.toml", "--no-files", "--program", "hwave")
    assert "[hwave" not in output.out


def test_command_json(tutorial, capsys):
    case = tutorial("RPA")
    case.edit("T = 0.5", "T = -1")
    status, output = _command(capsys, "input.toml", "--json")
    data = json.loads(output.out)
    assert status == 1 and data["ok"] is False
    assert data["findings"][0]["key"] == "T" and data["findings"][0]["line"] == 8


def test_command_without_input(tmp_path, capsys):
    status, output = _command(capsys, str(tmp_path / "absent.toml"))
    assert status == 2 and "absent.toml" in output.err
    assert _command(capsys, str(tmp_path))[0] == 2


def test_command_prints_nothing_else(tutorial):
    """Neither log lines nor the timing table that the solvers print at the end."""
    case = tutorial("UHFk")
    source = os.path.join(ROOT, "src")
    path = os.pathsep.join([source, os.environ.get("PYTHONPATH", "")])
    done = subprocess.run([sys.executable, "-m", "hwave.check.cli", "input.toml"],
                          cwd=case.folder, env=dict(os.environ, PYTHONPATH=path),
                          capture_output=True, text=True)
    assert done.returncode == 0
    assert done.stderr == ""
    assert done.stdout.rstrip().endswith("no problems found by these checks")
