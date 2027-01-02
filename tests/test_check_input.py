"""hwave.check.validate and the command hwave_check."""
import copy
import json
import logging
import os
import re
import shutil
import subprocess
import sys
import zipfile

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


def test_line_after_an_unusual_separator(tutorial):
    case = tutorial("RPA")
    with open(case.path(), encoding="utf-8") as stream:
        text = stream.read()
    case.write("input.toml", "# a\u2028b\n" + text.replace("Nmat = 1024", "Nmat = -1"))
    lines = text.split("\n")
    number = next(i for i, line in enumerate(lines, 1) if "Nmat = 1024" in line)
    assert {f.line for f in case.check().findings if f.key == "Nmat"} == {number + 1}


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


def test_uhfr_spin_flip_of_rounding_size(tutorial):
    from hwave import qlms
    case = tutorial("UHFr")
    with open(case.path("trans.def")) as stream:
        text = stream.read()
    count = text.splitlines()[1].split()
    rows = "    0     0     0     1    1.0e-12  0.0\n    0     1     0     0    1.0e-12  0.0\n"
    case.write("trans.def", text.replace(
        text.splitlines()[1], "{} {}".format(count[0], int(count[1]) + 2), 1).rstrip("\n")
        + "\n" + rows)
    assert "noise threshold" in _only(case.check(), "warned", "warning").message
    qlms.run(input_file=case.path())


@pytest.mark.parametrize("name, status", [("UHFr", "spin-up_eigen.npz"), ("UHFk", "eigen.npz")])
def test_status_file_with_the_name_of_another_result(tutorial, name, status):
    from hwave import qlms
    case = tutorial(name)
    case.edit("[file.output]", '[file.output]\nscf_status = "{}"'.format(status))
    report = case.check()
    assert not report.ok
    with pytest.raises(ValueError):
        qlms.run(input_file=case.path())
    assert any(status in f.message for f in report.findings), report.findings


def test_uhfk_pairs_without_geometry(tutorial):
    case = tutorial("UHFk")
    case.write("pairs.def", "=\nN 1\n=\n=\n=\n0 0 0 0\n")
    case.edit("[file.input]", '[file.input]\nonebodyg_uhf = "pairs.def"')
    assert case.check().findings == ()      # nothing uses it
    case.edit("[file.output]", '[file.output]\nonebodyg = "pairs.dat"')
    assert _only(case.check(), "missing-key", "warning").key == "onebodyg"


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


def test_archive_with_the_supercell_array_only(tutorial):
    case = tutorial("RPA")
    _chi0q_init(case, chi0q_sublattice=np.zeros(2))
    assert "'chi0q'" in _only(case.check(), "unreadable-file").message


def test_archive_whose_record_is_not_a_number(tutorial):
    case = tutorial("RPA")
    _chi0q_init(case, chi0q=np.zeros(2), nmat=1024, state_beta="bad")
    assert "state_beta" in _only(case.check(), "archive-mismatch", "warning").message


def test_archive_with_a_text_file(tutorial):
    case = tutorial("RPA")
    _chi0q_init(case, chi0q=np.zeros(2), nmat=1024, state_beta=2.0)
    with zipfile.ZipFile(case.path("chi0q.npz"), "a") as archive:
        archive.writestr("README.txt", "text")
    assert case.check().findings == ()


def test_archive_with_a_broken_header(tutorial):
    case = tutorial("RPA")
    _chi0q_init(case)
    with zipfile.ZipFile(case.path("chi0q.npz"), "w") as archive:
        archive.writestr("chi0q.npy", b"\x93NUMPY\x09\x00")
    assert _only(case.check(), "unreadable-file").key == "chi0q_init"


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


@pytest.mark.parametrize("value, used", [('"none"', False), ('"singlet"', True)])
def test_seed_of_the_pairing_in_flex(tutorial, value, used):
    case = tutorial("FLEX/1orb")
    case.edit("Nmat = 64", "Nmat = 64\nlongitudinal_bond_channels = true\n"
              "longitudinal_bond_pairing = " + value)
    case.append('\n[eliashberg]\nseed_eigenvector = "missing.npz"\n')
    missing = [f.key for f in case.check("hwave").findings if f.code == "missing-file"]
    assert missing == (["seed_eigenvector"] if used else [])


# settings that need fewer files, and steps before the iteration -----------------

def test_rpa_without_transfer(tutorial):
    case = tutorial("RPA")
    np.savez(case.path("bubble.npz"), chi0q=np.zeros(1))
    with open(case.path()) as stream:
        lines = [line for line in stream if not line.strip().startswith("Transfer")]
    case.write("input.toml", "".join(lines))
    _only(case.check(), "missing-key")
    case.edit("[file.input]", '[file.input]\nchi0q_init = "bubble.npz"')
    report = case.check()
    assert report.ok, report.findings


def test_uhfr_needs_trans(tutorial):
    case = tutorial("UHFr")
    with open(case.path()) as stream:
        lines = [line for line in stream if not line.strip().startswith("Trans")]
    case.write("input.toml", "".join(lines))
    assert _only(case.check(), "missing-key").key == "Trans"


@pytest.mark.parametrize("value", ['"abc"', "0", "99999"])
def test_hwave_sc_does_not_read_the_electron_number(tutorial, value):
    case = tutorial("SC")
    case.edit("[mode.param]", "[mode.param]\nNcond = " + value)
    report = case.check("hwave_sc")
    assert report.ok, report.findings


@pytest.mark.parametrize("mode, good", [("flex", True), ("calc", False)])
def test_one_body_files_that_hwave_sc_ignores(tutorial, mode, good):
    case = tutorial("SC")
    table = tomli.load(open(case.path(), "rb"))["eliashberg"]
    if "chi0q_mode" in table:
        case.edit('chi0q_mode = "{}"'.format(table["chi0q_mode"]),
                  'chi0q_mode = "{}"'.format(mode))
    else:
        case.edit("[eliashberg]", '[eliashberg]\nchi0q_mode = "{}"'.format(mode))
    case.edit("[file.input]", '[file.input]\ngreen_init = "absent.npz"')
    report = case.check("hwave_sc")
    assert report.ok == good, report.findings
    if good:
        assert any("green_init is ignored" in f.message for f in report.findings)
    else:
        _only(report, "missing-file")


def test_uhfk_with_two_kinds_of_coulomb(tutorial):
    case = tutorial("UHFk")
    case.edit("[file.input.interaction]",
              '[file.input.interaction]\nCoulomb = "coulombinter.dat"')
    assert "Coulomb" in _only(case.check(), "conflict").message


@pytest.mark.parametrize("flip", [True, False])
def test_uhfk_spin_flip_with_fixed_2sz(tutorial, flip):
    case = tutorial("UHFk")
    rows = "".join("{} {} 0 1 1 {} {} -1.0 0.0\n".format(x, y, s, s)
                   for x, y in ((-1, 0), (0, -1), (0, 1), (1, 0)) for s in (0, 1))
    if flip:
        rows += "0 0 0 1 1 0 1 0.1 0.0\n0 0 0 1 1 1 0 0.1 0.0\n"
    case.write("transfer.dat", "Transfer, w90spin/1\n1\n5\n1 1 1 1 1\n" + rows)
    assert case.check().ok
    case.edit("# 2Sz = 0", "2Sz = 0")
    report = case.check()
    assert report.ok != flip, report.findings
    if flip:
        assert "2Sz" in _only(report, "conflict").message


def test_green_function_of_the_bond_pairing(tutorial):
    case = tutorial("SC")
    case.edit('chi0q_mode = "load"', 'chi0q_mode = "flex"\n  frequency = "dynamic"\n'
              '  bond_channels = true')
    report = case.check("hwave_sc")
    assert {f.key for f in report.findings if f.code == "missing-archive"} == {
        "flex_bond_archive", "flex_green"}, report.findings


def test_initial_archive_is_closed(tutorial, monkeypatch):
    case = tutorial("UHFk")
    np.savez(case.path("initial.npz"), green=np.zeros(1))
    case.edit("[file.input]", '[file.input]\ninitial = "initial.npz"')
    with open(case.path()) as stream:
        text = stream.read()
    case.write("input.toml", re.sub(r"IterationMax\s*=.*", "IterationMax = -1", text))
    opened = []
    load = np.load

    def keep(*args, **kwargs):
        opened.append(load(*args, **kwargs))
        return opened[-1]
    monkeypatch.setattr(np, "load", keep)
    assert not case.check().ok
    assert opened and all(archive.zip is None for archive in opened)


def test_logger_of_a_module_imported_during_the_call():
    code = """
import importlib, logging
from hwave.check._collect import Collector
logging.basicConfig()
found = Collector("hwave")
def call():
    importlib.import_module("hwave.solver.flex")
    logging.getLogger("hwave.solver.flex").warning("a remark")
found.call(call)
assert [f.message for f in found.findings] == ["a remark"], found.findings
logging.getLogger("hwave.solver.flex").warning("after the call")
"""
    done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert "a remark" not in done.stderr and "after the call" in done.stderr


@pytest.mark.parametrize("quotes", ['"""', "'''"])
def test_line_numbers_skip_the_text_of_strings(tutorial, quotes):
    case = tutorial("RPA")
    with open(case.path()) as stream:
        text = stream.read()
    note = "# a \"\"\" comment\nx-note = {0}\n[mode.param]\nT = 999\n{0}\n".format(quotes)
    case.write("input.toml", note + text)
    case.edit("T = 0.5", "T = -0.5")
    line = _only(case.check(), "out-of-range").line
    with open(case.path()) as stream:
        assert stream.read().split("\n")[line - 1].strip() == "T = -0.5"
    case.edit("T = -0.5", "")
    assert _only(case.check(), "missing-key").line is None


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


@pytest.mark.parametrize("value", ["1", "[]", "false"])
def test_sweep_section_that_is_not_a_table(tutorial, value):
    case = tutorial("FLEX/1orb")
    with open(case.path()) as stream:
        text = stream.read()
    case.write("input.toml", "continuation = {}\n".format(value) + text)
    report = case.check("hwave_tsweep")
    assert [(f.code, f.key) for f in report.findings if f.level == "error"] == [
        ("not-a-table", "continuation")]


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


def test_sweep_that_is_resumed(tutorial):
    from hwave import tsweep
    case = tutorial("FLEX/1orb")
    _sweep(case, "temperatures = [0.5, 0.4]\nresume = true\n")
    with open(case.path(), "rb") as stream:
        tables = tomli.load(stream)
    assert "no tsweep_manifest.json" in _only(case.check(), "conflict").message
    with pytest.raises(ValueError, match="no tsweep_manifest.json"):
        tsweep.run(tables, base_dir=case.folder)

    tables["continuation"]["resume"] = False
    written = {}

    def stop(out_dir, ladder, fingerprint, *, version):
        written.update(ladder=ladder, fingerprint=fingerprint, version=version)
        raise KeyboardInterrupt
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(tsweep, "write_manifest", stop)
        with pytest.raises(KeyboardInterrupt):
            tsweep.run(tables, base_dir=case.folder)
    os.makedirs(case.path("tsweep"), exist_ok=True)
    tsweep.write_manifest(case.path("tsweep"), written["ladder"], written["fingerprint"],
                          version=written["version"])
    assert case.check().findings == ()
    case.edit("Nmat = 64", "Nmat = 128")
    assert "fingerprint" in _only(case.check(), "conflict").message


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
