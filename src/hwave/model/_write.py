"""Write a model as an H-wave input directory."""
import contextlib
import logging
import os
import shutil
import tempfile
import threading
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Tuple

import numpy as np
import tomli

from hwave import input_spec
from hwave.model import _toml
from hwave.model._model import Model, cells
from hwave.model._support import (
    _NOT_YET, check_mode, preset, reduced_scheme_loss, supported_modes)
from hwave.model._tables import INTERACTIONS, bond_lengths
from hwave.model.errors import (
    ModelError, OutputExistsError, ReadBackError, UnsupportedModeError)

_TOML = "input.toml"
_GEOMETRY = "geom.dat"
_FILES = {"Transfer": "transfer.dat", **{k: k.lower() + ".dat" for k in INTERACTIONS}}
_BUILDER_FILES = (_GEOMETRY, *_FILES.values(), _TOML)

#: the tables ``overrides`` may name, in the order they are written
_TABLES = ("log", "mode", "mode.param", "file.input", "file.output")

#: keys (lower case) that follow from the model, with what controls them
_CONTROLLED = {
    "mode": {
        "mode": "the argument mode",
        "param": "the table \"mode.param\"",
        "enable_spin_orbital": "Model.spin_orbital",
    },
    "mode.param": {
        "cellshape": "size", "subshape": "the argument magnetic_cell",
        "filling": "n", "ncond": "n", "nelec": "n", "mu": "n", "t": "T",
        "nsite": "size", "orbital_site": "site_of", "coeff_extern": "Model.h",
    },
}

#: the beginnings (lower case) of the keys of the bond-resolved routes,
#: which change which models a mode accepts
_BOND_PREFIXES = ("bond_", "longitudinal_bond_", "transverse_bond_")

#: other keys (lower case) with which a solver would leave out or replace a
#: part of the model, or would no longer stop at an impossible setting:
#: the only value accepted, which is the default, and the reason
_REFUSED_KEYS = {
    "flag_fock": (True, "without the Fock terms UHFk ignores a part of the interactions"),
    "spinful_vertex_exchange": (True, "without it RPA ignores a part of the interactions"),
    "trustme_interaction_range": (
        False, "it turns errors of UHFk into warnings, for example for a 2Sz that does not "
        "fit the number of electrons, which is then changed"),
    "chi0q_init": (None, "RPA then uses neither the hopping nor n and T of the model"),
    "trans_mod": (None, "RPA then does not use the hopping of the model"),
}

#: the keys (lower case) of [file.input] that do not describe the model
_FREE_INPUT = ("initial", "initial_mode", "initial_uhf", "geometry_uhf", "onebodyg_uhf",
               "green_init")


@dataclass(frozen=True)
class WrittenInput:
    """What :func:`write_input` wrote.

    ``toml`` is the input file and ``files`` every file written, the input
    file last. ``site_map`` is reserved for the real-space mode UHFr and is
    None. ``notes`` are remarks on the model that deserve a look before the
    run; they are not errors.
    """

    toml: Path
    files: Tuple[Path, ...]
    mode: str
    site_map: Optional[Mapping]
    notes: Tuple[str, ...]


# ---- the files as text -----------------------------------------------------

def _geometry_text(model):
    lines = [" ".join(map(repr, v)) for v in model.vectors]
    lines.append(str(model.norb))
    lines.extend(" ".join(map(repr, c)) for c in model.positions)
    return "\n".join(lines) + "\n"


def _table_text(name, table, norb):
    """The Wannier90-like format: a comment, the number of orbitals, the
    number of lattice vectors, their degeneracies (all 1, 15 per line) and
    the rows ``Rx Ry Rz a b Re Im`` with orbitals from 1."""
    count = max(1, len({rvec for rvec, _, _ in table}))
    ones = ["1"] * count
    lines = ["{} written by hwave.model".format(name), str(norb), str(count)]
    lines.extend(" ".join(ones[i:i + 15]) for i in range(0, count, 15))
    for ((x, y, z), a, b), value in table.items():
        value = complex(value)
        lines.append("{} {} {} {} {} {!r} {!r}".format(
            x, y, z, a + 1, b + 1, value.real, value.imag + 0.0))
    return "\n".join(lines) + "\n"


def _definitions(model):
    """``{input key: table}`` of the files to write besides the geometry."""
    return {"Transfer": model.hopping, **model.interactions}


# ---- the input file --------------------------------------------------------

def _apply(tables, overrides):
    """Apply ``overrides`` to the preset tables in place."""
    if not isinstance(overrides, Mapping):
        raise ModelError("overrides must be a mapping {table name: {key: value}}")
    seen = set()
    for name, changes in overrides.items():
        low = str(name).lower()
        if low == "eliashberg":
            raise ModelError("overrides: the table [eliashberg] is {}".format(_NOT_YET))
        if low == "file.input.interaction":
            raise ModelError(
                "overrides: [file.input.interaction] follows from the model",
                hint="change the hopping or interaction tables of the model")
        if low not in _TABLES or low in seen:
            raise ModelError(
                "overrides: {} table {!r}".format(
                    "repeated" if low in seen else "unknown", name),
                hint="the tables are " + ", ".join(_TABLES))
        seen.add(low)
        if not isinstance(changes, Mapping):
            raise ModelError("overrides: {!r} must be a mapping {{key: value}}".format(name))
        _apply_table(tables.setdefault(low, {}), low, changes)


def _apply_table(table, name, changes):
    preset_keys = {k.lower(): k for k in table}
    known = {k.lower(): k for k in input_spec.key_names(name)}
    spelling = {**known, **preset_keys}
    seen = set()
    for key, value in changes.items():
        if not isinstance(key, str):
            raise ModelError("overrides: the key {!r} of [{}] is not a string".format(key, name))
        low = key.lower()
        if low in seen:
            raise ModelError("overrides: {} is given twice in [{}] with different "
                             "spellings".format(key, name))
        seen.add(low)
        source = _CONTROLLED.get(name, {}).get(low)
        if source is not None:
            raise ModelError("overrides: {} in [{}] is controlled by {}".format(
                key, name, source))
        if low.startswith(_BOND_PREFIXES):
            raise ModelError(
                "overrides: {} is not supported here".format(key),
                hint="the bond-resolved calculation accepts other models than the ones "
                     "checked by hwave.model; see its section of the manual and edit the "
                     "input file by hand")
        if isinstance(value, np.bool_):
            value = bool(value)
        if low in _REFUSED_KEYS and value is not _REFUSED_KEYS[low][0]:
            raise ModelError("overrides: {} = {!r} is not supported here: {}".format(
                key, value, _REFUSED_KEYS[low][1]))
        if name == "file.input" and low not in _FREE_INPUT:
            raise ModelError(
                "overrides: {} in [file.input] cannot be set".format(key),
                hint="the keys that can be set are " + ", ".join(_FREE_INPUT))
        if value is None:
            if low not in preset_keys:
                raise ModelError("overrides: {} in [{}] is not in the preset and cannot "
                                 "be removed".format(key, name))
            del table[preset_keys[low]]
            continue
        try:
            value = _toml.plain(value)
        except ValueError as e:
            raise ModelError("overrides: {} in [{}]: {}, got {!r}".format(
                key, name, e, value)) from None
        table[spelling.get(low, key)] = value


def _check_scheme(model, tables):
    """Refuse the reduced scheme of RPA where it leaves out interactions."""
    scheme = {k.lower(): v for k, v in tables["mode"].items()}.get("calc_scheme")
    if str(scheme).lower() != "reduced":
        return
    lost = reduced_scheme_loss(
        model, mixed_band="green_init" in {k.lower() for k in tables["file.input"]})
    if lost:
        raise ModelError(
            "overrides: calc_scheme = {!r} ignores the exchange part of the interactions "
            "between orbitals of one site: {}".format(scheme, ", ".join(lost)),
            hint="use \"general\", or leave calc_scheme out")


def _tables(model, mode, cell, overrides):
    """``{dotted table name: {key: value}}`` of the input file."""
    start = preset(mode)
    tables = {"mode": {}, **start}
    if mode == "RPA" and not model.interactions:
        # H-wave's automatic choice of the scheme stops without an interaction
        tables["mode"]["calc_scheme"] = "general"
    _apply(tables, overrides)
    if mode == "RPA":
        _check_scheme(model, tables)

    param = {"CellShape": list(model.size), "SubShape": list(cell)}
    if mode == "UHFk":
        param["Ncond"] = round(model.n_electrons)
    else:
        param["filling"] = model.filling
        param["orbital_site"] = list(model.site_of)
    param["T"] = model.T
    out = {
        "log": tables.get("log"),
        "mode": {"mode": mode, **tables["mode"]},
        "mode.param": {**param, **tables["mode.param"]},
        "file.input": {"path_to_input": ".", **tables["file.input"]},
        "file.input.interaction": {
            "path_to_input": ".", "Geometry": _GEOMETRY,
            **{k: _FILES[k] for k in _definitions(model)}},
        "file.output": tables["file.output"],
    }
    if not out["log"]:
        del out["log"]
    _, findings = input_spec.normalise(_toml.nested(out), "hwave")
    errors = [f.message for f in findings if f.level == "error"]
    if errors:
        raise ModelError("overrides: " + " ".join(errors))
    return out


# ---- reading back ----------------------------------------------------------

class _Messages(logging.Handler):
    """Keeps the messages of the thread that made it."""

    def __init__(self):
        super().__init__(logging.ERROR)
        self.lines = []
        self._thread = threading.get_ident()

    def emit(self, record):
        if threading.get_ident() == self._thread:
            self.lines.append(record.getMessage())


@contextlib.contextmanager
def _captured_errors():
    """Collect the error messages of the reader, which stops the interpreter
    after logging the reason; the logging setup is left as it was."""
    logger = logging.getLogger("qlms")
    handler = _Messages()
    logger.addHandler(handler)
    try:
        yield handler.lines
    finally:
        logger.removeHandler(handler)


def _read_back(directory, model, tables):
    """Read the files in ``directory`` as the solvers do and compare them
    with the model, without any tolerance."""
    from hwave.qlmsio.read_input_k import QLMSkInput

    path = directory / _TOML
    try:
        with open(path, "rb") as f:
            doc = tomli.load(f)
    except (OSError, ValueError) as e:
        raise ReadBackError("{} cannot be read back: {}".format(_TOML, e)) from e
    if doc != _toml.nested(tables):
        raise ReadBackError("{} does not give the intended settings when it is read "
                            "back".format(_TOML))

    names = dict(doc["file"]["input"]["interaction"], path_to_input=str(directory))
    with _captured_errors() as messages:
        try:
            ham = QLMSkInput({"interaction": names}).get_param("ham")
        except (SystemExit, Exception) as e:
            reason = "; ".join(messages) if isinstance(e, SystemExit) and messages else str(e)
            raise ReadBackError("the definition files cannot be read back: {}".format(
                reason)) from e

    geometry = ham["Geometry"]
    same = (geometry["norb"] == model.norb
            and [tuple(v) for v in geometry["rvec"]] == list(model.vectors)
            and [tuple(c) for c in geometry["center"]] == list(model.positions))
    if not same:
        raise ReadBackError("{} does not reproduce the model".format(_GEOMETRY))
    expected = _definitions(model)
    if {k for k in ham if k != "Geometry"} != set(expected):
        raise ReadBackError("the files hold {} instead of {}".format(
            sorted(ham), sorted(expected)))
    for name, table in expected.items():
        want = {(rvec, (a, b)): value for (rvec, a, b), value in table.items()}
        if dict(ham[name]) != want:
            raise ReadBackError("{} does not reproduce the model".format(_FILES[name]))


# ---- notes -----------------------------------------------------------------

def _notes(model, mode, cell, tables, target):
    notes = []
    if mode == "UHFk":
        if cell == (1, 1, 1):
            if model.interactions and model.sites_per_cell == 1 and model.n == model.norb:
                notes.append(
                    "The cell of the calculation is one lattice cell with one electron per "
                    "orbital: an antiferromagnetic state needs magnetic_cell, for example "
                    "(2, 2) on the square lattice.")
        elif "2sz" not in {k.lower() for k in tables["mode.param"]}:
            notes.append(
                "2Sz is free, so the magnetic moments may point in any direction: compare "
                "their length, not their z component, or fix 2Sz in [mode.param].")
    for name, table in _definitions(model).items():
        lengths = bond_lengths(table, model.vectors, model.positions)
        if lengths:
            notes.append("{}: the bonds are between {:.6g} and {:.6g} long.".format(
                name, lengths[0], lengths[-1]))
    output = tables["file.output"].get("path_to_output")
    if isinstance(output, str) and output:
        output = target / output
        if output.is_dir() and any(output.iterdir()):
            notes.append("{} already holds results; they belong to an earlier input.".format(
                output))
    return tuple(notes)


# ---- the public function ---------------------------------------------------

def _check_target(target, overwrite):
    if not target.exists() and not target.is_symlink():
        return
    if not target.is_dir():
        raise OutputExistsError("{} is not a directory".format(target), path=target)
    names = sorted(p.name for p in target.iterdir())
    if names and not overwrite:
        raise OutputExistsError(
            "{} is not empty".format(target), path=target,
            hint="choose another directory, or replace its input files with overwrite=True")
    for name in _BUILDER_FILES:
        if name in names and (target / name).is_dir():
            raise OutputExistsError("{} is a directory".format(target / name),
                                    path=target / name)


def _install(work, target, names):
    """Move the files into ``target``, the input file last, so that an
    interrupted write never leaves an input file with other definitions."""
    target.mkdir(exist_ok=True)
    with contextlib.suppress(FileNotFoundError):
        (target / _TOML).unlink()
    for name in _BUILDER_FILES:
        if name not in names:
            with contextlib.suppress(FileNotFoundError):
                (target / name).unlink()
    for name in names:
        os.replace(work / name, target / name)


def write_input(model, directory, mode, *, magnetic_cell=None, eliashberg=None,
                overrides=None, overwrite=False):
    """Write ``model`` as an H-wave input directory.

    The directory then holds ``geom.dat``, ``transfer.dat``, one file per
    interaction type, and ``input.toml``. Paths in the input file are
    relative, so H-wave is run from inside the directory::

        written = write_input(model, "afm", "UHFk", magnetic_cell=(2, 2))
        # cd afm; hwave input.toml

    Parameters
    ----------
    model : Model
    directory : path
        A missing or empty directory.
    mode : str
        ``"UHFk"`` or ``"RPA"``; the other modes are not available yet.
    magnetic_cell : one to three integers, optional
        UHFk only: the cell of the calculation in lattice cells
        (``SubShape``), which must divide the lattice. The default is one
        lattice cell, which cannot hold an antiferromagnet of a lattice with
        one site per cell. The 120-degree order of the triangular lattice
        needs (3, 3).
    eliashberg : optional
        Not available yet; only None is accepted.
    overrides : mapping ``{table: {key: value}}``, optional
        Settings that replace or extend :func:`hwave.model.preset`, for
        example ``{"mode.param": {"Nmat": 1024}}``. The tables are ``log``,
        ``mode``, ``mode.param``, ``file.input`` and ``file.output``. None
        removes a key of the preset. Keys that follow from the model or from
        another argument, and keys with which a solver would ignore or
        replace a part of the model, are refused in any case of letters, as
        is ``calc_scheme = "reduced"`` where it is not exact. An unknown
        or misspelt key, or one in the wrong table, is refused as well, and so
        is a value that TOML cannot hold. H-wave checks the other values when
        it starts.
    overwrite : bool
        Replace the input files in a directory that is not empty. Input
        files of an earlier model that this one does not need are removed;
        everything else is left alone.

    Returns
    -------
    WrittenInput
        The paths, and notes on the model. The notes give the shortest and
        longest bond of each table: a bond entered in the wrong direction
        usually shows as an unexpected length.

    The files are first written to a temporary directory next to the target,
    read again with H-wave's own reader and compared with the model. If this
    fails, :class:`hwave.model.ReadBackError` is raised and the target is
    unchanged. Equal arguments give identical files. Several writers to one
    directory at the same time are not supported.

    A UHFk run may end without convergence and still exit with status 0:
    read ``converged`` in ``output/scf_status.dat``.
    """
    if not isinstance(model, Model):
        raise ModelError("model must be a hwave.model.Model, got {}".format(
            type(model).__name__))
    check_mode(mode)
    if eliashberg is not None:
        reason = "eliashberg: {}".format(_NOT_YET)
        raise UnsupportedModeError(reason, meta={"reasons": (reason,)})
    reasons = list(supported_modes(model)[mode])
    cell = (1, 1, 1)
    if magnetic_cell is not None:
        cell = cells(magnetic_cell, "magnetic_cell",
                     "one to three positive integers, the cell in units of lattice cells")
        if mode != "UHFk" and cell != (1, 1, 1):
            reasons.append("{} takes no magnetic cell".format(mode))
    if reasons:
        raise UnsupportedModeError(
            "the model cannot be written for {}: {}".format(mode, "; ".join(reasons)),
            meta={"reasons": tuple(reasons)})
    if any(s % c for s, c in zip(model.size, cell)):
        raise ModelError("magnetic_cell = {} does not divide the lattice of {} cells".format(
            cell, model.size))
    tables = _tables(model, mode, cell, {} if overrides is None else overrides)

    target = Path(directory)
    _check_target(target, overwrite)
    texts = {_GEOMETRY: _geometry_text(model)}
    for name, table in _definitions(model).items():
        texts[_FILES[name]] = _table_text(name, table, model.norb)
    texts[_TOML] = _toml.dumps(tables)

    parent = Path(os.path.realpath(target)).parent
    created = [p for p in (parent, *parent.parents) if not p.exists()]
    parent.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=".hwave_model_", dir=parent))
    try:
        for name, text in texts.items():
            with open(work / name, "w", encoding="utf-8", newline="\n") as f:
                f.write(text)
        _read_back(work, model, tables)
        notes = _notes(model, mode, cell, tables, target)
        _check_target(target, overwrite)   # it may have been filled meanwhile
        _install(work, target, tuple(texts))
    except BaseException:
        shutil.rmtree(work, ignore_errors=True)
        for p in created:
            with contextlib.suppress(OSError):
                p.rmdir()
        raise
    shutil.rmtree(work, ignore_errors=True)
    return WrittenInput(toml=target / _TOML, files=tuple(target / n for n in texts),
                        mode=mode, site_map=None, notes=notes)
