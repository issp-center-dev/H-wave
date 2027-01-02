"""The values of an input: :func:`check_settings`.

:mod:`hwave.input_spec` lists the keys and checks their names; this module
compares the values with the list (GitHub issue #376) and applies the rules
between keys that need neither the input files nor a solver. Every problem is
collected, so that one run shows them all, and a rule between keys is applied
only when the values it reads are good.

What needs the contents of the files (numbers of orbitals and states), the
machine (the lower limit of ``fft_workers``) or the route that the solver
chooses stays in the solver.
"""
import contextlib
import logging
import math
import numbers
import os
import threading
from collections.abc import Mapping

import numpy as np

from hwave import input_spec
from hwave.input_spec import REQUIRED, Finding, InputError

#: the words the solvers read as a boolean, in any case
_WORDS = {"true": True, "yes": True, "on": True, "1": True,
          "false": False, "no": False, "off": False, "0": False}

#: The switches (key, solver; None: every solver) that take these words and the
#: integers 0 and 1 besides true and false. They are written as they were given.
_WORD_SWITCHES = {
    ("gpu", None), ("gpu_required", None), ("write_densified", None),
    ("flex_sigma_hermitian_projection", None), ("chi_full", None),
    ("enable_spin_orbital", None), ("flag_fock", "UHFk")}

#: The switches that take 0 and 1 but no word: their truth value is used, and
#: the word "false" would mean true.
_NUMBER_SWITCHES = {("strict_hermite", None), ("trustme_interaction_range", None),
                    ("flag_fock", "UHFr")}

#: The switches that take 0.0 and 1.0 as well.
_FLOAT_SWITCHES = {("flag_fock", "UHFk"), ("enable_spin_orbital", "UHFk")}

#: The ranges that UHFr and UHFk only warn of with trustme_interaction_range.
_RELAXED = ("T", "IterationMax", "Mix", "EPS")

_KIND_NAMES = (("int", "an integer"), ("float", "a number"), ("int_list", "a list of integers"),
               ("float_list", "a list of numbers"), ("path", "a file name (a string)"))

_OUTPUT = "file.output"
_PARAM = "mode.param"
_INTERACTION = "file.input.interaction"


class _Bad(Exception):
    """``code`` and the text of a finding on one value."""


def _plain(value):
    """``value`` without NumPy types and tuples."""
    value = value.tolist() if isinstance(value, (np.generic, np.ndarray)) else value
    return [_plain(item) for item in value] if isinstance(value, (list, tuple)) else value


def _is_number(value):
    return isinstance(value, numbers.Real) and not isinstance(value, bool)


def _show(value):
    try:
        return repr(value)
    except ValueError:    # Python limits the digits of an integer in a string
        return "a value with a very large integer"


def _expected(spec, kinds):
    if "bool" in kinds:
        return "true or false"
    names = [text for kind, text in _KIND_NAMES
             if kind in kinds and not (kind == "int" and "float" in kinds)]
    if spec.choices:
        names.append(("one of " if len(spec.choices) > 1 else "")
                     + ", ".join(repr(choice) for choice in spec.choices))
    elif "str" in kinds:
        names.append("a string")
    return " or ".join(names)


def _range(spec):
    parts = ["{} {}".format(text, limit) for text, limit in (
        (">=", spec.minimum), (">", spec.open_minimum),
        ("<=", spec.maximum), ("<", spec.open_maximum)) if limit is not None]
    return " and ".join(parts)


def _number(spec, kinds, value, given):
    """The number ``value``, one of a list or alone; an integer as int."""
    if _is_number(value):
        try:
            finite = math.isfinite(value)
        except OverflowError:
            raise _Bad("out-of-range", "is too large.") from None
    wrong = _Bad("wrong-type", "must be {}, got {}.".format(
        _expected(spec, kinds), _show(given)))
    if not _is_number(value):
        if isinstance(value, str):
            try:
                float(value)
            except ValueError:
                pass
            else:
                wrong.args = (wrong.args[0], wrong.args[1] + " Remove the quotes.")
        raise wrong
    if not finite:
        raise _Bad("not-finite", "must be finite, got {}.".format(_show(given)))
    whole = not kinds & {"float", "float_list"}
    if whole and value != int(value):
        raise wrong
    if not ((spec.minimum is None or value >= spec.minimum)
            and (spec.open_minimum is None or value > spec.open_minimum)
            and (spec.maximum is None or value <= spec.maximum)
            and (spec.open_maximum is None or value < spec.open_maximum)):
        raise _Bad("out-of-range", "must be {}, got {}.".format(_range(spec), _show(given)))
    return int(value) if whole else value


def _switch(spec, solver, value):
    def listed(switches):
        return (spec.name, None) in switches or (spec.name, solver) in switches

    words = listed(_WORD_SWITCHES)
    if isinstance(value, bool):
        return
    if (words or listed(_NUMBER_SWITCHES)) and isinstance(value, int) and value in (0, 1):
        return
    if listed(_FLOAT_SWITCHES) and isinstance(value, float) and value in (0.0, 1.0):
        return
    # UHFk does not strip the word for flag_fock
    if words and isinstance(value, str) and (
            value if spec.name == "flag_fock" else value.strip()).lower() in _WORDS:
        return
    known = isinstance(value, str) and value.strip().lower() in _WORDS
    raise _Bad("wrong-type", "must be a boolean (true or false), got {}.{}".format(
        _show(value), " Remove the quotes." if known else ""))


def _word(spec, solver, value):
    if solver == "FLEX" and spec.name.startswith(
            ("flex_", "longitudinal_bond_", "so_bond_layout")):
        value = value.strip()    # as the solver does
    if not spec.choices or value in spec.choices:
        return
    lower = {choice.lower(): choice for choice in spec.choices}
    meant = lower.get(value.strip().lower())
    if spec.any_case and value.lower() in lower:
        return
    retired = _retired(spec, value.strip().lower())
    if retired:
        raise _Bad("retired-value", retired)
    others = sorted(program for program in input_spec.SOLVER_MODES
                    if program in input_spec.find(spec.table, spec.name).used_by
                    and value in input_spec.find(
                        spec.table, spec.name).for_program(program).choices)
    hint = (" Write it as {!r}.".format(meant) if meant else
            " {!r} exists in {} only.".format(value, ", ".join(others)) if others else "")
    raise _Bad("unknown-value", "must be {}{}, got {!r}.{}".format(
        _expected(spec, set(spec.kind.split("|"))),
        " (in any case)" if spec.any_case else "", value, hint))


def _retired(spec, word):
    """The text on a value that an earlier version had."""
    if (spec.table, spec.name, word) == ("mode", "calc_scheme", "squashed"):
        from hwave.solver.rpa import SQUASHED_REMOVED
        return SQUASHED_REMOVED
    if (spec.name, word) == ("flex_second_order", "takimoto"):
        from hwave.solver.flex import FLEX
        return FLEX._RETIRED_SECOND_ORDER_MESSAGE
    return None


def _value(spec, solver, given):
    """``given`` as the solver is to see it: an integer written as ``8.0``
    becomes 8, a tuple or array a list, and a path object its string. Raises
    :class:`_Bad`."""
    kinds = set(spec.kind.split("|"))
    value = _plain(given)
    if kinds == {"bool"}:
        _switch(spec, solver, value)
        return value
    if "path" in kinds:
        if isinstance(value, os.PathLike):
            try:
                value = os.fspath(value)
            except Exception:
                raise _Bad("wrong-type", "must be {}, got a path object that cannot be "
                           "used.".format(_expected(spec, kinds))) from None
        if isinstance(value, str) and "\0" in value:
            raise _Bad("unknown-value",
                       "must not contain a null character, got {!r}.".format(value))
    if isinstance(value, str) and kinds & {"path", "str"}:
        if "str" in kinds:
            _word(spec, solver, value)
        return value
    lists = kinds & {"int_list", "float_list"}
    if isinstance(value, list):
        if not lists or not value:
            raise _Bad("wrong-type", "must be {}, got {}.".format(
                "a list with at least one entry" if lists else _expected(spec, kinds),
                _show(value)))
        return [_number(spec, lists, item, value) for item in value]
    alone = kinds & {"int", "float"}
    if not alone:
        raise _Bad("wrong-type", "must be {}, got {}.".format(_expected(spec, kinds), _show(value)))
    return _number(spec, kinds, value, value)


@contextlib.contextmanager
def _silenced(*names):
    """Without what this thread logs on the loggers ``names``."""
    thread = threading.get_ident()

    def refuse(record):
        return record.thread != thread

    for name in names:
        logging.getLogger(name).addFilter(refuse)
    try:
        yield
    finally:
        for name in names:
            logging.getLogger(name).removeFilter(refuse)


class _Settings:
    """One call of :func:`check_settings`, for one solver of ``hwave``."""

    def __init__(self, tables, solver, findings):
        self.tables = tables
        self.solver = solver
        self.findings = findings
        #: (table, key) of every value that cannot be used
        self.bad = {(f.table, f.key) for f in findings if f.level == "error"}

    def contents(self, table):
        inner = self.tables
        for part in table.split("."):
            inner = inner.get(part) if isinstance(inner, Mapping) else None
        return inner if isinstance(inner, Mapping) else {}

    def get(self, key, default=None, table=_PARAM):
        value = self.contents(table).get(key)
        return default if value is None else value

    def given(self, key, table=_PARAM):
        return self.get(key, table=table) is not None

    def good(self, *keys, table=_PARAM):
        return not any((table, key) in self.bad for key in keys)

    def on(self, key, table=_PARAM):
        """The value of a switch, as the solver reads it."""
        value = self.get(key, False, table)
        return _WORDS.get(value.strip().lower(), False) if isinstance(value, str) else bool(value)

    def add(self, code, key, text, table=_PARAM, level="error"):
        self.findings.append(Finding(
            level, code, "{} {}".format(input_spec._label(table), text), table, key))
        if level == "error":
            self.bad.add((table, key))

    # -- one key -----------------------------------------------------------

    def values(self):
        # [eliashberg] is checked by the pairing step that reads it
        for table in ("mode", _PARAM, "file.input", _INTERACTION, _OUTPUT, "log"):
            contents = self.contents(table)
            for spec in input_spec.specs(table, self.solver):
                value = contents.get(spec.name)
                if value is None:
                    # None, from a caller in Python
                    if table in (_PARAM, "log"):    # not given
                        contents.pop(spec.name, None)
                    elif table == _OUTPUT and spec.name in contents:
                        self.add("wrong-type", spec.name, "{} must be {}, got None.".format(
                            spec.name, _expected(spec, set(spec.kind.split("|")))), table)
                    if spec.default is REQUIRED and spec.kind != "table":
                        self.add("missing-key", spec.name,
                                 "{} must be given for {}.".format(spec.name, self.solver), table)
                elif spec.kind != "table" and self.good(spec.name, table=table):
                    try:
                        contents[spec.name] = _value(spec, self.solver, value)
                    except _Bad as error:
                        code, text = error.args
                        if code == "out-of-range" and self.relaxed(table, spec.name):
                            continue
                        if code != "retired-value":
                            text = "{} {}".format(spec.name, text)
                        self.add(code, spec.name, text, table)
        if (self.good("path_to_output", table=_OUTPUT)
                and self.get("path_to_output", "output", _OUTPUT) == ""):
            self.add("unknown-value", "path_to_output", "path_to_output must not be empty; "
                     "write \".\" for the current directory.", _OUTPUT)

    def relaxed(self, table, key):
        return (self.solver in ("UHFr", "UHFk") and table == _PARAM and key in _RELAXED
                and self.trusted())

    def trusted(self):
        # also asked when the value has been refused
        value = _plain(self.get("trustme_interaction_range"))
        return isinstance(value, int) and value == 1

    # -- rules between keys ------------------------------------------------

    def rules(self):
        if self.solver in ("UHFr", "UHFk"):
            self.uhf()
        else:
            self.particle_hole()
        if self.solver != "UHFr":
            self.lattice()
        self.outputs()

    def electrons(self, count, filling):
        """Whether exactly one way to fix the electron number is given."""
        if count and filling:
            self.add("conflict", "filling", "both Ncond (or Nelec) and filling are specified; "
                     "give one of them.")
        return count != filling

    def uhf(self):
        if self.good("EPS"):
            # the threshold must be usable even when the ranges are relaxed
            exponent = self.get("EPS", 6)
            try:
                threshold = float(pow(10.0, -exponent))
            except OverflowError:
                threshold = math.inf
            if not 0 < threshold < math.inf:
                self.add("out-of-range", "EPS", "EPS = {} gives no usable convergence "
                         "threshold 10^(-EPS) (it must be finite and greater than 0).".format(
                             _show(exponent)))
        # the solvers divide by it: UHFk only to print, UHFr in every step
        if (self.good("print_step", "print_level", table="log") and self.good("IterationMax")
                and self.get("print_step", 1, "log") == 0
                and self.get("IterationMax", 20000) > 0
                and (self.solver == "UHFr" or self.get("print_level", 1, "log") > 0)):
            self.add("out-of-range", "print_step", "print_step must not be 0. Set "
                     "print_level = 0 for a run without these lines.", "log")
        if not self.good("Ncond", "Nelec", "filling", "2Sz", "T"):
            return
        # 0 means "not given"
        ncond = self.get("Ncond") or self.get("Nelec") or 0
        if not ncond and not self.given("filling"):
            self.add("missing-key", "Ncond", "none of Ncond, Nelec and filling is specified.")
        elif self.electrons(bool(ncond), self.given("filling")) and ncond:
            twosz = self.get("2Sz", "free")
            if ncond != int(ncond):
                if twosz != "free":
                    self.add("conflict", "Ncond", "Ncond must be an integer when 2Sz is fixed: "
                             "Ncond={}, 2Sz={}.".format(ncond, twosz))
                elif self.get("T", 0) == 0:
                    self.add("conflict", "Ncond", "Ncond must be an integer at T = 0: "
                             "Ncond={}.".format(ncond))
            elif (twosz != "free" and ncond % 2 != twosz % 2
                  and not self.trusted()):
                self.add("conflict", "2Sz", "2Sz must be even(odd) when Ncond is even(odd): "
                         "Ncond={}, 2Sz={}.".format(ncond, twosz))
        if (self.solver == "UHFk" and self.get("2Sz", "free") != "free"
                and self.good("enable_spin_orbital", table="mode")
                and self.on("enable_spin_orbital", "mode")):
            self.add("conflict", "2Sz", "2Sz-fixed mode is not supported with "
                     "enable_spin_orbital; omit 2Sz (Sz-free mode).")

    def particle_hole(self):
        """RPA and FLEX."""
        if (self.good("Transfer", table=_INTERACTION) and self.good("trans_mod", table="file.input")
                and not self.given("Transfer", _INTERACTION)
                and not self.given("trans_mod", "file.input")
                # RPA needs no one-body terms to dress a given bubble
                and not (self.solver == "RPA" and self.given("chi0q_init", "file.input"))):
            self.add("missing-key", "Transfer", "Transfer must be given for {} (or the one-body "
                     "terms as [file.input] trans_mod).".format(self.solver), _INTERACTION)
        if self.good("mu", "Ncond", "Nelec", "filling"):
            count = self.given("Ncond") or self.given("Nelec")
            filling = self.given("filling")
            if self.given("mu"):
                if count or filling:
                    self.add("conflict", "mu", "both mu and Ncond or filling are specified; "
                             "give one of them.")
            elif not count and not filling:
                self.add("missing-key", "filling",
                         "none of mu, Ncond, nor filling is specified.")
            else:
                self.electrons(count, filling)
        if self.good("Nmat") and self.get("Nmat", 1024) % 2:
            self.add("out-of-range", "Nmat", "Nmat must be even: Nmat={}.".format(
                self.get("Nmat")))
        if self.good("Nmat", "matsubara_frequency"):
            self.frequencies(self.get("matsubara_frequency"), self.get("Nmat", 1024))
        if (self.good("calc_type", "calc_scheme", table="mode")
                and self.get("calc_type", "ring", "mode") == "ring+ladder"
                and self.get("calc_scheme", "auto", "mode").lower() == "reduced"):
            self.add("conflict", "calc_type", "calc_type='ring+ladder' requires "
                     "calc_scheme='general' or 'auto'.", "mode")
        if self.solver == "RPA" and self.good(
                "longitudinal_bond_channels", "transverse_bond_channels"):
            if self.on("longitudinal_bond_channels") and self.on("transverse_bond_channels"):
                self.add("conflict", "transverse_bond_channels",
                         "longitudinal_bond_channels=true and transverse_bond_channels=true "
                         "cannot be combined: the first needs calc_type='ring', the second "
                         "calc_type='ring+ladder'.")
        if (self.good("gpu", "gpu_required") and self.on("gpu_required")
                and not self.on("gpu")):
            self.add("no-effect", "gpu_required", "gpu_required has no effect without "
                     "gpu = true: the run uses the CPU.", level="warning")
        if self.solver == "FLEX":
            self.flex()

    def frequencies(self, wanted, nmat):
        """The rule of ``RPA._find_index_range``."""
        if wanted is None or isinstance(wanted, str):
            return
        text = "matsubara_frequency = {} ".format(wanted)
        listed = wanted if isinstance(wanted, list) else [wanted]
        if len(listed) > 3:
            text += "is too long: a list is [index], [min, max] or [min, max, step]."
        elif len(listed) == 3 and listed[2] == 0:
            text += "is wrong: the step must not be zero."
        else:
            first, last = listed[0], listed[min(1, len(listed) - 1)]
            step = listed[2] if len(listed) == 3 else 1
            chosen = range(first, last + (1 if step > 0 else -1), step)
            if not chosen:
                text += "selects no frequency."
            elif min(chosen[0], chosen[-1]) < 0 or max(chosen[0], chosen[-1]) >= nmat:
                text += "is outside the range 0 .. {} (Nmat = {}).".format(nmat - 1, nmat)
            else:
                return
        self.add("out-of-range", "matsubara_frequency", text)

    def flex(self):
        """The rules of the solver itself, which stops at the first."""
        if (self.good("write_densified", "matsubara_basis") and self.given("write_densified")
                and not self.on("write_densified")
                and self.get("matsubara_basis", "uniform").lower() != "ir"):
            self.add("conflict", "write_densified", "write_densified = false requires "
                     "matsubara_basis = \"ir\".")
        if any(table in ("mode", _PARAM) for table, _ in self.bad):
            return
        from hwave.solver.flex import FLEX
        with _silenced("hwave.solver.flex", "hwave.solver.spin_orbital"):
            try:
                FLEX._parse_flex_keys(self.contents("mode"))
            except ValueError as error:
                self.findings.append(Finding("error", "conflict", str(error), _PARAM))

    def lattice(self):
        if not self.good("CellShape", "SubShape"):
            return
        cell, sub = self.get("CellShape"), self.get("SubShape")
        cell = cell if isinstance(cell, list) else [cell]
        sub = sub if isinstance(sub, list) or sub is None else [sub]
        for key, shape in (("CellShape", cell), ("SubShape", sub)):
            if shape is None:
                continue
            if self.solver == "UHFk" and len(shape) != 3:
                self.add("out-of-range", key, "{} must have three entries in UHFk, got {}."
                         .format(key, shape))
            elif len(shape) > 3:
                self.add("out-of-range", key, "{} must have one, two or three entries, got {}."
                         .format(key, shape))
        if sub is None or not self.good("CellShape", "SubShape"):
            return
        if len(sub) != len(cell):
            self.add("conflict", "SubShape", "SubShape = {} and CellShape = {} must have the "
                     "same number of entries.".format(sub, cell))
        elif any(c % s for c, s in zip(cell, sub)):
            self.add("conflict", "SubShape", "SubShape is not compatible with CellShape: {} "
                     "does not divide {}.".format(sub, cell))

    def outputs(self):
        """Two output names that give one file. Only names whose files the run
        is certain to write are compared; ``check_output_paths`` of the solver
        knows the rest (generated prefixes, files of single routes)."""
        from hwave.solver.base import _same_file_key, npz_path
        plain, archives = {"UHFr": (["energy", "green", "initial"], []),
                           "UHFk": (["energy", "onebodyg"], ["eigen", "green", "rpa"]),
                           "RPA": ([], ["chi0q", "chiq"]),
                           "FLEX": (["energy"], ["sigma", "green"])}[self.solver]
        if self.solver == "RPA" and not any(
                spec.name not in ("path_to_input", "Geometry", "Transfer", "Extern")
                and self.given(spec.name, _INTERACTION)
                for spec in input_spec.specs(_INTERACTION, "RPA")):
            return
        if (self.solver == "FLEX" and self.good("IterationMax")
                and self.get("IterationMax", 100) > 0):
            archives = archives + ["chi0q", "chiq"]
        defaults = {"scf_status": "scf_status.dat"}
        if self.solver == "UHFk":
            defaults["green"] = "green"
        if self.solver != "RPA":
            plain = plain + ["scf_status"]
        names = [(_OUTPUT, key, self.get(key, defaults.get(key), _OUTPUT), key in archives)
                 for key in archives + plain]
        if self.solver in ("UHFr", "UHFk"):
            names.append(("log", "print_check", self.get("print_check", table="log"), False))
        directory = self.get("path_to_output", "output", _OUTPUT)
        if not self.good("path_to_output", table=_OUTPUT):
            return
        seen = {}
        for table, key, name, archive in names:
            # an empty name switches the output off
            if not self.good(key, table=table) or name is None or name == "":
                continue
            path = os.path.join(os.fspath(directory), os.fspath(name))
            file = _same_file_key(npz_path(path) if archive else path)
            if file in seen:
                self.add("same-output", key, "{} ({}) is the same file as {} ({}), so one would "
                         "overwrite the other; choose different names.".format(
                             key, name, *seen[file]), table)
            else:
                seen[file] = ("{} {}".format(input_spec._label(table), key), name)


def check_settings(tables, program):
    """The input ``tables`` as the solver is to read them, and the
    :class:`~hwave.input_spec.Finding` list of names and values.

    This is :func:`hwave.input_spec.normalise` followed by the checks on the
    values. In the result an integer written as ``8.0`` is an int, a tuple or
    array of numbers is a list, other objects of NumPy and path objects are
    plain values, and a key of ``[mode.param]`` or ``[log]`` that is None is
    left out.
    Other values are as they were given. ``tables`` is not changed.

    Only ``program = "hwave"`` is supported, and only the keys of the solver in
    ``[mode] mode`` are checked. Of these every value is: also one that the run
    would not use. Without a valid mode the values are not checked.
    """
    if program != "hwave":
        raise ValueError("the values of {!r} are not checked here".format(program))
    tables, findings = input_spec.normalise(tables, program)
    mode = tables.get("mode")
    solver = mode.get("mode") if isinstance(mode, Mapping) else None
    if isinstance(solver, str) and solver in input_spec.SOLVER_MODES:
        settings = _Settings(tables, solver, findings)
        settings.values()
        settings.rules()
    return tables, findings


def checked(tables, program, logger, source=None):
    """The tables of :func:`check_settings`. Raises
    :class:`~hwave.input_spec.InputError` with every error, and logs the
    warnings on the logger named ``logger`` (not at all with ``None``)."""
    result, findings = check_settings(tables, program)
    if any(finding.level == "error" for finding in findings):
        raise InputError(findings, source)
    if logger is not None:
        for finding in findings:
            logging.getLogger(logger).warning(finding.message)
    return result
