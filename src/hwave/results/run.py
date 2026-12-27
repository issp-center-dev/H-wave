"""Open an H-wave run: its input TOML, the base directory, the output files.

:func:`open_run` reads an input TOML file and returns a :class:`Run`, which
knows where the solver wrote each of its outputs. H-wave resolves
``path_to_input`` and ``path_to_output`` against the directory it was started
from (qlms.py:108-114), which the TOML file does not record. The base
directory is therefore, in this order:

1. ``base_dir=`` when it is given (``base_dir_source == "argument"``);
2. the ``cwd`` of the run record ``hwave-run.<stem>.json`` next to the TOML
   file (``"run_record"``);
3. the directory of the TOML file (``"toml_directory"``).

Output names follow the solvers exactly: ``[file.output]`` and
``[log] print_check`` keys are matched with their exact case, as the solvers
read them (uhfk.py:1796-1897, uhfr.py:1271-1375, uhfk.py:816-823,
uhfr.py:575-577); a key that differs only in case is not written by the
solver, so it is not configured here, and it is listed in
``Run.meta["ignored_output_keys"]``. RPA (rpa.py ``RPA.save_results``) and
FLEX (flex.py ``FLEX.save_results``) read their ``[file.output]`` keys the
same way and have no ``print_check``.

One input file can serve a solver and hwave_sc: the outputs of an
``[eliashberg]`` table (``eliashberg:eigenvalue``, ``eliashberg:gap``,
``eliashberg:gap_npz``, ``eliashberg:gap_dynamic``) are resolved for any
mode, also for one no solver has (such as ``mode = "SC"``, which hwave_sc
accepts because it never reads ``[mode] mode``). hwave_sc reads the keys of
``[eliashberg]`` case-insensitively, and so does :meth:`Run.eliashberg`. A
table with two spellings of one key, which hwave_sc refuses, is refused when
one of its keys or outputs is asked for (the solver's own outputs are read);
in spin-orbital mode the last spelling is used, as in hwave_sc.

:attr:`Run.config` reads each layer of the TOML file the way the solver
does:

* exact-case: the top-level tables ``[mode]``, ``[file]``, ``[log]``
  (qlms.py:98-111), the keys of ``[mode]`` (qlms.py:20-53: a key in other
  case makes the solver stop), of ``[file]`` (qlms.py:104-111), of
  ``[file.input]`` (UHFk: read_input_k.py:152-190; UHFr: ``path_to_input``
  and ``interaction``, qlms.py:108, 146), of ``[file.output]`` and of
  ``[log]``;
* case-insensitive: ``[mode.param]`` (``ParamDict``, base.py:16,
  qlms.py:137) and ``[file.input.interaction]`` (qlms.py:146-149;
  read_input_k.py:93). UHFr also matches ``[file.input]`` ``initial`` and
  ``onebodyg`` in any case (qlms.py:155-159); in :attr:`Run.config` that
  table stays exact-case, so look these two up case-insensitively.

A key of an exact-case layer that matches a key the solver reads only when
case is ignored is not read by the solver. It is listed in
``Run.meta["ignored_keys"]`` (which also holds the ``ignored_output_keys``)
and logged once as a WARNING. A ``[Mode]`` table in other case is an
UnsupportedLayoutError, as the solver stops without a ``[mode]`` table.
"""
from __future__ import annotations

import json
import logging
import os
from collections.abc import Mapping
from types import MappingProxyType
import dataclasses
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import tomli
from requests.structures import CaseInsensitiveDict

import hwave
from hwave.results._frozen import _read_only
from hwave.results.errors import (
    AmbiguousRunError, MissingConfigError, MissingOutputError, RunRecordError,
    UnsupportedLayoutError)

logger = logging.getLogger(__name__)

__all__ = ["Run", "open_run", "as_run", "read_run_record", "write_run_record",
           "run_record_path", "OUTPUT_KEYS_ALL"]

RUN_RECORD_FORMAT = "hwave-run-record"
RUN_RECORD_VERSION = 1

#: The ``[mode.param]`` defaults of the UHF solvers, as set in
#: ``solver_base.__init__`` (src/hwave/solver/base.py:146-156, ``para_init``).
#: ``EPS`` is the exponent: the solver's threshold is ``10**-EPS``
#: (base.py:237-253). ``2Sz = "free"`` means ``None`` (base.py:194-195).
#: tests/test_results_run.py checks these against the solver.
SOLVER_PARAM_DEFAULTS = {
    "Nsite": 0,
    "Ncond": 0,
    "2Sz": None,
    "Mix": 0.5,
    "EPS": 6,
    "IterationMax": 20000,
    "RndSeed": 1234,
    "T": 0.0,
    "ene_cutoff": 1.0e+2,
}

#: The ``[mode.param]`` defaults of the RPA and FLEX solvers for the keys
#: that :mod:`hwave.results` reads; this is not a full parameter table.
#: RPA: ``T`` and ``Nmat`` (rpa.py ``RPA._init_param``); FLEX inherits them
#: and adds ``IterationMax``, ``Mix`` and ``EPS`` (flex.py
#: ``FLEX._init_flex_param``). The FLEX ``Mix`` (0.2) differs from the UHF
#: one (0.5). ``T = 0.0`` is the solvers' default, which they refuse
#: (T must be > 0), so a reader that needs T refuses a run without one.
#: The RPA and FLEX solvers do not take the UHF defaults
#: (:data:`SOLVER_PARAM_DEFAULTS`). tests/test_results_run.py checks these
#: against the solver code.
MODE_PARAM_DEFAULTS = {
    "RPA": {"T": 0.0, "Nmat": 1024},
    "FLEX": {"T": 0.0, "Nmat": 1024, "IterationMax": 100, "Mix": 0.2, "EPS": 6},
}

#: marks "no default given" in Run.param
_NO_DEFAULT = object()

#: modes whose outputs are resolved
SUPPORTED_MODES = ("UHFr", "UHFk", "RPA", "FLEX")

#: ``[file.output]`` keys each solver reads (exact case)
_OUTPUT_KEYS = {
    "UHFr": ("path_to_output", "energy", "eigen", "green", "initial", "fij",
             "scf_status"),
    "UHFk": ("path_to_output", "energy", "eigen", "green", "onebodyg", "initial",
             "rpa", "export_hamiltonian", "scf_status"),
    "RPA": ("path_to_output", "chi0q", "chiq"),
    "FLEX": ("path_to_output", "energy", "chi0q", "chiq", "chiq_s", "chiq_c",
             "sigma", "green", "longitudinal_bond", "scf_status"),
}

#: ``[log]`` keys each solver reads (exact case); RPA and FLEX write no
#: ``print_check`` trace
_LOG_KEYS = {"UHFr": ("print_check",), "UHFk": ("print_check",),
             "RPA": (), "FLEX": ()}

#: the defaults of hwave_sc for the output names (eliashberg/static.py
#: ``_read_static_options``; dynamic.py and dynamic_so.py read the same keys)
#: and the fixed name of the frequency-resolved gap (dynamic.py
#: ``write_dynamic_outputs``; dynamic_so.py ``_OUTPUT_NPZ``)
_ELIASHBERG_EIGENVALUE = "eigenvalue.dat"
_ELIASHBERG_GAP = "gap.dat"
_ELIASHBERG_GAP_DYNAMIC = "gap_dynamic.npz"

_PAIRING_HINT = ("read its hwave_sc outputs with read_pairing_eigenvalues or "
                 "read_pairing_gap")

_DIRECTORY_HINT = "pass the input TOML file, or use discover_run(directory)"

#: the keys a run opened without its input file may hold
#: (:func:`hwave.results.open_output`): every output key of the solvers but
#: ``path_to_output`` and ``export_hamiltonian`` (not an output file this
#: package reads), ``[log] print_check``, the UHFr eigenvector blocks and
#: the hwave_sc outputs
OUTPUT_KEYS_ALL = frozenset(
    {key for keys in _OUTPUT_KEYS.values() for key in keys}
    - {"path_to_output", "export_hamiltonian"}
    | {"print_check", "eigen:sz-free", "eigen:spin-up", "eigen:spin-down",
       "eliashberg:eigenvalue", "eliashberg:gap", "eliashberg:gap_npz",
       "eliashberg:gap_dynamic"})

#: the hint of every refusal of a run opened without its input file
_CONFIG_HINT = ("open the run from its input TOML file (open_run, or "
                "discover_run(directory, input_file=...)); the other readers need the "
                "lattice, orbitals and parameters it gives")

#: the outputs whose ambiguity :func:`hwave.results.open_output` can settle
_OPEN_ONE_FILE = ("energy", "scf_status")
_BASE_DIR_HINT = ("if H-wave was started from another directory, pass "
                  "base_dir=<that directory>")


def _npz(name):
    """The file name ``numpy.savez`` writes for ``name`` (base.py:90-93)."""
    return name if name.endswith(".npz") else name + ".npz"


def _case_insensitive(obj):
    """A deep copy of ``obj`` in which every mapping is a CaseInsensitiveDict."""
    if isinstance(obj, Mapping):
        return CaseInsensitiveDict({k: _case_insensitive(v) for k, v in obj.items()})
    if isinstance(obj, list):
        return [_case_insensitive(v) for v in obj]
    return obj


def _exact_copy(obj):
    """A deep copy of ``obj`` with plain dicts for the mappings."""
    if isinstance(obj, Mapping):
        return {k: _exact_copy(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_exact_copy(v) for v in obj]
    return obj


def _solver_view(raw):
    """``raw`` with the solver's case rules: CaseInsensitiveDicts at
    ``[mode.param]`` and ``[file.input.interaction]``, plain dicts
    elsewhere."""
    config = _exact_copy(raw)
    mode = config.get("mode")
    if isinstance(mode, dict) and isinstance(mode.get("param"), dict):
        mode["param"] = _case_insensitive(mode["param"])
    finput = config.get("file", {}).get("input") \
        if isinstance(config.get("file"), dict) else None
    if isinstance(finput, dict) and isinstance(finput.get("interaction"), dict):
        finput["interaction"] = _case_insensitive(finput["interaction"])
    return config


#: the top-level tables qlms.run reads (qlms.py:98-104), exact-case
_TOP_TABLES = ("mode", "file", "log")
#: the keys of [file] qlms.run reads (qlms.py:104-111)
_FILE_KEYS = ("input", "output")
#: the exact-case [file.input] keys of each solver: UHFk read_input_k.py:93,
#: 152-190; UHFr qlms.py:108, 146 (UHFr matches initial and onebodyg in any
#: case, qlms.py:155-159, so they are not listed)
_INPUT_KEYS = {
    "UHFk": ("path_to_input", "interaction", "initial", "initial_uhf",
             "initial_mode", "geometry_uhf", "onebodyg_uhf"),
    "UHFr": ("path_to_input", "interaction"),
}
# RPA and FLEX read [file.input] through the UHFk reader (qlms.py:195-221);
# trans_mod, green_init and chi0q_init, which they match in any case
# (rpa.py ``_case_insensitive_file_input``), are not listed
_INPUT_KEYS["RPA"] = _INPUT_KEYS["FLEX"] = _INPUT_KEYS["UHFk"]


def _case_variants(table, keys, where, is_table=False):
    """The entries of ``table`` that equal one of ``keys`` only when case
    is ignored."""
    lower = {k.lower() for k in keys}
    found = []
    for key in table:
        if key not in keys and key.lower() in lower:
            found.append("[{}]".format(key) if is_table else "{} {}".format(where, key))
    return found


def _ignored_input_keys(raw, mode):
    """The keys of the exact-case layers above [file.output] and [log]
    that the solver does not read because of their case."""
    from hwave.qlms import MODE_TABLE_KEYS
    ignored = _case_variants(raw, _TOP_TABLES, "", is_table=True)
    info_mode = raw.get("mode")
    if isinstance(info_mode, dict):
        ignored += _case_variants(info_mode, MODE_TABLE_KEYS, "[mode]")
    info_file = raw.get("file")
    if isinstance(info_file, dict):
        ignored += _case_variants(info_file, _FILE_KEYS, "[file]")
        info_input = info_file.get("input")
        if isinstance(info_input, dict) and mode in _INPUT_KEYS:
            ignored += _case_variants(info_input, _INPUT_KEYS[mode], "[file.input]")
    return ignored


@dataclass(frozen=True)
class Run:
    """An H-wave run: where its input is, and where its outputs are.

    Attributes
    ----------
    root : Path
        The absolute directory against which ``path_to_input`` and
        ``path_to_output`` are resolved (the directory H-wave ran in). For
        a run opened without its input file, the directory of its files.
    base_dir_source : str
        How ``root`` was chosen: ``"argument"``, ``"run_record"`` or
        ``"toml_directory"``; without an input file ``"output_file"``
        (:func:`hwave.results.open_output`) or ``"discovery"``.
    run_record : dict or None
        The run record that gave ``root``, if any.
    input_path : Path or None
        The canonical path of the input TOML file; None for a run opened
        without it (``config_source == "none"``).
    config : Mapping
        Read-only. The TOML content, with the case rules of the solver
        (module text): ``config["mode"]["param"]`` and ``config["file"]
        ["input"]["interaction"]`` are matched case-insensitively, every
        other table with its exact case. Every table is a read-only mapping
        (``types.MappingProxyType``) and every array a tuple, so the readers,
        which consult it after :func:`open_run`, see the file as it was read.
        Use ``dict(...)`` or a deep copy for a mutable one.
    mode : str or None
        ``[mode] mode`` (e.g. ``"UHFk"``); None without the input file.
    spin_orbital : bool or None
        ``[mode] enable_spin_orbital``, parsed as the solvers do (exact-case
        key); None without the input file. hwave_sc matches the key in any
        case; the readers of its outputs follow that rule, so for a key in
        other case this attribute and the hwave_sc readers can differ.
    output_dir : Path
        ``root / path_to_output``.
    outputs : Mapping[str, Path]
        Read-only. The configured outputs this reader resolves, and the
        file the solver writes for each: ``energy``, ``eigen``, ``green``,
        ``initial``, ``scf_status`` and ``[log] print_check``; UHFr ``fij``
        (with 2Sz free or 0); UHFk ``onebodyg`` and ``rpa``. UHFk
        ``export_hamiltonian`` is not resolved. UHFr eigenvectors are per
        block: ``eigen:sz-free``, or ``eigen:spin-up`` and
        ``eigen:spin-down``. RPA: ``chi0q`` and ``chiq``. FLEX: ``energy``,
        ``chi0q``, ``chiq``, ``sigma``, ``green``; ``chiq_s`` and
        ``chiq_c`` in every run that is not spin-orbital, configured or not
        (default ``chiq_s.npz``/``chiq_c.npz``), except when the Transfer
        file is spin-resolved (``w90spin`` marker; see
        ``meta["unresolved_outputs"]``); ``longitudinal_bond``
        (default ``longitudinal_bond.npz``) when ``[mode.param]
        longitudinal_bond_channels`` and ``longitudinal_bond_output_full``
        are true; ``scf_status`` (default ``scf_status.dat``, ``""``
        disables it), as UHFr and UHFk. RPA writes no ``scf_status``.
        An empty name (``""``) counts as not configured for every key,
        even where the solver still writes a file for it (UHFr
        ``eigen = ""`` gives ``<block>_.npz``, UHFk ``eigen = ""`` gives
        ``.npz``), except FLEX ``chiq_s``/``chiq_c``: their file is
        written whatever the name, and ``""`` gives
        ``<path_to_output>/.npz``. For any mode, an
        ``[eliashberg]`` table adds the hwave_sc outputs
        ``eliashberg:eigenvalue`` (default ``eigenvalue.dat``),
        ``eliashberg:gap`` (default ``gap.dat``), in spin-orbital static
        runs ``eliashberg:gap_npz`` (the gap name with ``.npz``) and in
        dynamic runs ``eliashberg:gap_dynamic`` (``gap_dynamic.npz``).
        Other modes have only these.
    meta : Mapping
        Read-only. Notes: ``run_record_path``, ``run_record_note`` (a record bypassed by
        ``base_dir=``), ``unsupported_mode``, ``ignored_output_keys`` (keys
        in other case, which the solver does not read), ``ignored_keys``
        (every such key of an exact-case layer, these included, and the
        earlier of two spellings of an ``[eliashberg]`` key in spin-orbital
        mode), ``duplicate_eliashberg_keys`` (hwave_sc's refusal of an
        ``[eliashberg]`` table with two spellings of one key; reading its
        outputs is then refused),
        ``invalid_output_keys`` (a value that is not a file name) and
        ``unresolved_outputs`` with ``unresolved_note`` (FLEX channel files
        not resolved for a spin-resolved Transfer). Without the input file,
        from both :func:`hwave.results.open_output` and
        :func:`hwave.results.discover_run`: ``searched_dirs`` (the
        directories whose files were read), ``kinds`` (``{str(path): kind}``
        of the files read, from :func:`hwave.results.detect_kind`),
        ``producers`` (the union over the mapped files, a tuple in the order
        of :data:`hwave.results.kinds.PRODUCERS`), ``note``, and when they
        apply ``producer_conflict`` (the solver's own outputs name no
        common program; diagnostic metadata), ``steps_unchecked`` (no
        status file) and ``problems``. :func:`hwave.results.open_output`
        also: ``sibling_search`` (``"incomplete"``: more than 1000 files
        next to the file, ``"unlisted"``: its directory cannot be listed; no
        status file is used), ``unattached_status`` (the status files that
        incomplete search found and did not use) and ``key_from_argument``.
        :func:`hwave.results.discover_run` also: ``unmapped`` and
        ``ignored_toml``.
    config_source : str
        ``"toml"`` for a run opened from its input file, ``"none"`` for one
        opened without it. Such a run has ``input_path``, ``mode``,
        ``spin_orbital`` and ``run_record`` None and an empty ``config``;
        only :func:`hwave.results.read_energy` and
        :func:`hwave.results.read_scf_status` read it, every other reader
        raises MissingConfigError.
    candidates : Mapping[str, tuple of Path]
        Read-only. Without the input file: every file found for a key (the
        opened file, the status files found next to it; with
        :func:`hwave.results.discover_run`, every file of the directory and
        its ``output`` subdirectory whose content has that key). A key with two or
        more candidates is not in ``outputs``, and :meth:`path` raises
        AmbiguousRunError for it. Empty for a run opened from its input.
    """
    root: Path
    base_dir_source: str
    run_record: Optional[dict]
    input_path: Optional[Path]
    config: Mapping
    mode: Optional[str]
    spin_orbital: Optional[bool]
    output_dir: Path
    outputs: Mapping
    meta: Mapping
    #: ``[mode] enable_spin_orbital`` as hwave_sc reads it (case-insensitive
    #: key, eliashberg/config.py ``_resolve_spin_orbital_flag``); only
    #: resolved when the input has an ``[eliashberg]`` table
    _sc_spin_orbital: bool = field(default=False, repr=False)
    config_source: str = "toml"
    candidates: Mapping = field(default_factory=lambda: MappingProxyType({}))

    @property
    def config_free(self):
        """Whether the run was opened without its input file."""
        return self.config_source != "toml"

    def _refuse_config(self, name):
        raise MissingConfigError(
            "{} comes from the input file; the run at {} was opened without one"
            .format(name, self.root), path=self.root, hint=_CONFIG_HINT)

    def path(self, key):
        """The file of output ``key``. Raises MissingOutputError when the
        output is not configured, or when its file does not exist, and
        AmbiguousRunError when the run, opened without its input file, has
        several candidate files for ``key``. An ``eliashberg:`` output of a
        table hwave_sc refuses for two spellings of one key raises
        UnsupportedLayoutError."""
        if key.startswith("eliashberg:"):
            self._refuse_duplicate_eliashberg()
        found = self.candidates.get(key, ())
        if len(found) >= 2:
            hint = "pass the input TOML file"
            if key in _OPEN_ONE_FILE:
                hint += ", or open one file with open_output(path)"
            raise AmbiguousRunError(
                "output {!r} of the run at {}: {} files hold it ({})".format(
                    key, self.root, len(found), ", ".join(str(p) for p in found)),
                path=self.root, hint=hint)
        if key not in self.outputs and self.config_free:
            raise MissingOutputError(
                "output {!r} is not among the files of the run at {}, which was "
                "opened without its input file (outputs: {})".format(
                    key, self.root, ", ".join(sorted(self.outputs)) or "none"),
                path=self.root,
                hint="open its file with open_output(path), or open the run from "
                     "its input TOML file")
        if key not in self.outputs:
            configured = ", ".join(sorted(self.outputs)) or "none"
            blocks = [k for k in self.outputs if k.startswith("eigen:")]
            if key.startswith("eliashberg:") and not isinstance(
                    self.config.get("eliashberg"), Mapping):
                hint = ("the input has no [eliashberg] table; hwave_sc writes its "
                        "outputs from that table of the same input file")
            elif key.startswith("eliashberg:"):
                hint = ("hwave_sc writes eliashberg:gap_npz in spin-orbital runs with "
                        "frequency = \"static\" and eliashberg:gap_dynamic with "
                        "frequency = \"dynamic\"; an empty or non-string output "
                        "name in [eliashberg] is not configured")
            elif "unsupported_mode" in self.meta:
                hint = ("outputs of mode {!r} are not resolved by this version of "
                        "hwave.results".format(self.mode))
            elif key in self.meta.get("unresolved_outputs", ()):
                hint = self.meta["unresolved_note"]
            elif key.startswith("eigen:") and blocks:
                hint = ("the eigenvector blocks follow [mode.param] 2Sz; this run "
                        "has {}".format(", ".join(blocks)))
            else:
                hint = "configure it in [file.output] of the input file"
            raise MissingOutputError(
                "output {!r} is not configured in {} (configured outputs: {})"
                .format(key, self.input_path, configured),
                path=self.input_path, hint=hint)
        path = self.outputs[key]
        if not path.is_file():
            raise MissingOutputError(
                "output {!r}: file {} does not exist; outputs were resolved against "
                "{} (base directory source: {})".format(
                    key, path, self.root, self.base_dir_source),
                path=path, hint=None if self.config_free else _BASE_DIR_HINT)
        return path

    def param(self, name, default=_NO_DEFAULT):
        """``[mode.param] name`` as the program that reads the run's mode
        reads it: case-insensitively for the solver modes
        (:data:`SUPPORTED_MODES`, ``ParamDict``), with its exact case for a
        mode no solver has (such as ``"SC"``), whose only reader is
        hwave_sc, which reads ``[mode.param]`` with its exact case
        (eliashberg/static.py ``_read_mode_params``, dynamic.py,
        dynamic_so.py) except ``CellShape`` and ``SubShape``, which it reads
        case-insensitively. When the key is absent, ``default`` is returned if
        the caller gives one, else the solver default of the run's mode
        (:data:`MODE_PARAM_DEFAULTS` for RPA and FLEX,
        :data:`SOLVER_PARAM_DEFAULTS` for UHFr and UHFk), else ``None``
        (also for every key of a mode no solver has). ``2Sz = "free"``
        gives ``None``, as in the solver. ``EPS`` is returned as written
        (the exponent). A run opened without its input file raises
        MissingConfigError."""
        if self.config_free:
            self._refuse_config("[mode.param] {}".format(name))
        params = self.config.get("mode", {}).get("param", {})
        if self.mode in SUPPORTED_MODES:
            found = name in params
        elif name.lower() in ("cellshape", "subshape"):
            # hwave_sc reads these two case-insensitively (#306)
            self._refuse_duplicate_shape(name)
            name = next((key for key in params
                         if key.lower() == name.lower()), name)
            found = name in params
        else:
            found = any(key == name for key in params)
        if found:
            value = params[name]
        elif default is not _NO_DEFAULT:
            value = default
        elif self.mode in MODE_PARAM_DEFAULTS:
            value = CaseInsensitiveDict(MODE_PARAM_DEFAULTS[self.mode]).get(name)
        elif self.mode in ("UHFr", "UHFk"):
            value = CaseInsensitiveDict(SOLVER_PARAM_DEFAULTS).get(name)
        else:
            value = None
        if name.lower() == "2sz" and value == "free":
            value = None
        return value

    def _refuse_duplicate_shape(self, name):
        """UnsupportedLayoutError when the input wrote ``CellShape`` /
        ``SubShape`` in two spellings (hwave_sc refuses such a file)."""
        for canon, text in self.meta.get("duplicate_shape_keys", {}).items():
            if canon.lower() == name.lower():
                raise UnsupportedLayoutError(
                    "{} (in {})".format(text, self.input_path),
                    path=self.input_path,
                    hint="keep one spelling of {}".format(canon))

    def _refuse_duplicate_eliashberg(self):
        """UnsupportedLayoutError when the ``[eliashberg]`` table wrote a key
        in two spellings and hwave_sc refuses it."""
        text = self.meta.get("duplicate_eliashberg_keys")
        if text is not None:
            raise UnsupportedLayoutError(
                "{} (in {})".format(text, self.input_path), path=self.input_path,
                hint="keep one spelling of each key")

    def eliashberg(self, name, default=None):
        """``[eliashberg] name``, in any case, as hwave_sc reads it.
        ``default`` when the key, or the table, is absent: hwave_sc's
        defaults are not applied here. A table with two spellings of one key
        raises UnsupportedLayoutError, as hwave_sc refuses it; in spin-orbital
        mode the last one is returned, as in hwave_sc, and the others are
        listed in ``meta["ignored_keys"]``. A run opened without its input
        file raises MissingConfigError."""
        if self.config_free:
            self._refuse_config("[eliashberg] {}".format(name))
        self._refuse_duplicate_eliashberg()
        table = self.config.get("eliashberg")
        if not isinstance(table, Mapping):
            return default
        return CaseInsensitiveDict(dict(table)).get(name, default)


def run_record_path(toml):
    """The run record of ``toml``: ``hwave-run.<stem>.json`` next to it."""
    toml = Path(toml)
    return toml.parent / "hwave-run.{}.json".format(toml.stem)


def write_run_record(toml, *, cwd, argv):
    """Write the run record of ``toml`` (see :func:`run_record_path`): the
    directory H-wave runs in (``cwd``, made absolute), the canonical TOML
    path, the command line and the H-wave version. Returns its path."""
    toml = Path(toml)
    if not toml.is_file():
        raise MissingConfigError("input TOML file not found: {}".format(toml), path=toml)
    record = {
        "format": RUN_RECORD_FORMAT,
        "format_version": RUN_RECORD_VERSION,
        "cwd": str(Path(cwd).resolve()),
        "input": str(toml.resolve()),
        "argv": [os.fspath(a) for a in argv],
        "hwave_version": hwave.__version__,
    }
    path = run_record_path(toml)
    with open(path, "w") as f:
        json.dump(record, f, indent=2)
        f.write("\n")
    return path


def read_run_record(toml):
    """The run record of ``toml``, or ``None`` when there is none.

    Raises RunRecordError when the record is not a readable
    ``hwave-run-record`` version 1, or when it was written for another
    input file (e.g. after the directory was moved)."""
    toml = Path(toml)
    path = run_record_path(toml)
    if not path.exists():
        return None
    try:
        with open(path, encoding="utf-8") as f:
            record = json.load(f)
    except (OSError, ValueError) as exc:
        raise RunRecordError("cannot read the run record {}: {}".format(path, exc),
                             path=path) from None

    def bad(what):
        return RunRecordError("run record {}: {}".format(path, what), path=path,
                              hint="pass base_dir= to open the run without it")

    if not isinstance(record, dict):
        raise bad("not a JSON object")
    if record.get("format") != RUN_RECORD_FORMAT:
        raise bad("unknown format {!r} (expected {!r})".format(
            record.get("format"), RUN_RECORD_FORMAT))
    version = record.get("format_version")
    if type(version) is not int or version != RUN_RECORD_VERSION:
        raise bad("unsupported format_version {!r} (this reader knows {})".format(
            version, RUN_RECORD_VERSION))
    for key in ("cwd", "input"):
        value = record.get(key)
        if not isinstance(value, str) or not os.path.isabs(value):
            raise bad("{!r} must be an absolute path, got {!r}".format(key, value))
    argv = record.get("argv")
    if not isinstance(argv, list) or not all(isinstance(a, str) for a in argv):
        raise bad("'argv' must be a list of strings")
    if not isinstance(record.get("hwave_version"), str):
        raise bad("'hwave_version' must be a string")
    if not _same_file(Path(record["input"]), toml):
        raise RunRecordError(
            "run record {} was written for {}, not for {}; the files were moved "
            "or copied after the run".format(path, Path(record["input"]).resolve(),
                                             toml.resolve()),
            path=path,
            hint="pass base_dir=<the directory the run's paths are relative to> "
                 "to open the run without the record")
    return dict(record)


def _same_file(a, b):
    """Whether ``a`` and ``b`` name the same file: ``os.path.samefile`` when
    both exist (so names that differ only in case match on a
    case-insensitive file system), else the resolved paths."""
    if a.exists() and b.exists():
        return os.path.samefile(a, b)
    return a.resolve() == b.resolve()


def _table(parent, key, where, toml):
    value = parent.get(key, {})
    if not isinstance(value, dict):
        raise UnsupportedLayoutError("{} is not a table in {}".format(where, toml),
                                     path=toml)
    return value


def _resolve_outputs(mode, info_output, info_log, info_param, spin_orbital,
                     output_dir, meta):
    """``{key: Path}`` of the files the ``mode`` solver writes."""
    known = _OUTPUT_KEYS[mode]
    ignored = []
    for where, table, keys in (("[file.output]", info_output, known),
                               ("[log]", info_log, _LOG_KEYS[mode])):
        lower = {k.lower(): k for k in keys}
        for key in table:
            if key not in keys and key.lower() in lower:
                ignored.append("{} {}".format(where, key))
    for entry in ignored:
        logger.warning("%s is not read by the solver: keys are matched with their "
                       "exact case", entry)
    invalid = []

    def name(table, where, key, default=None):
        value = table.get(key, default)
        if value is None:
            return None
        if not isinstance(value, str):
            invalid.append("{} {}".format(where, key))
            return None
        return value or None          # "" is not configured

    def out(key, default=None):
        return name(info_output, "[file.output]", key, default)

    outputs = {}
    if "energy" in known and out("energy"):          # RPA writes no energy file
        outputs["energy"] = output_dir / out("energy")
    if mode in ("RPA", "FLEX"):
        _resolve_k_outputs(mode, out, name, info_output, info_param, spin_orbital,
                           output_dir, outputs)
        if ignored:
            meta["ignored_output_keys"] = tuple(ignored)
        if invalid:
            meta["invalid_output_keys"] = tuple(invalid)
        return outputs
    two_sz = info_param.get("2Sz")
    if two_sz == "free":
        two_sz = None
    if mode == "UHFr":
        # uhfr.py:1296-1375; the eigen and fij names are per spin block
        # (uhfr.py:553-560)
        blocks = ["sz-free"] if two_sz is None else ["spin-up", "spin-down"]
        if out("eigen"):
            for block in blocks:
                outputs["eigen:" + block] = output_dir / _npz(block + "_" + out("eigen"))
        if out("green"):
            outputs["green"] = output_dir / out("green")
        if out("initial"):
            outputs["initial"] = output_dir / out("initial")
        if out("fij"):
            prefix = "sz-free_" if two_sz is None else ("Sz0_" if two_sz == 0 else None)
            if prefix is not None:
                outputs["fij"] = output_dir / (prefix + out("fij"))
    else:
        # uhfk.py:1839-1895; green defaults to "green" (uhfk.py:1879)
        if out("eigen"):
            outputs["eigen"] = output_dir / _npz(out("eigen"))
        if out("green", "green"):
            outputs["green"] = output_dir / _npz(out("green", "green"))
        if out("onebodyg"):
            outputs["onebodyg"] = output_dir / out("onebodyg")
        if out("rpa"):
            outputs["rpa"] = output_dir / _npz(out("rpa"))
    # base.py:77-87: on by default, "" disables it
    if out("scf_status", "scf_status.dat"):
        outputs["scf_status"] = output_dir / out("scf_status", "scf_status.dat")
    check = name(info_log, "[log]", "print_check")
    if check:
        outputs["print_check"] = output_dir / check
    if ignored:
        meta["ignored_output_keys"] = tuple(ignored)
    if invalid:
        meta["invalid_output_keys"] = tuple(invalid)
    return outputs


def _resolve_k_outputs(mode, out, name, info_output, info_param, spin_orbital,
                       output_dir, outputs):
    """The outputs of RPA (rpa.py ``RPA.save_results``) and FLEX (flex.py
    ``FLEX.save_results``) into ``outputs``. The npz names get ``.npz``
    unless they end with it, as ``numpy.savez`` does."""
    keys = ("chi0q", "chiq") if mode == "RPA" else ("chi0q", "chiq", "sigma", "green")
    for key in keys:
        if out(key):
            outputs[key] = output_dir / _npz(out(key))
    if mode != "FLEX":
        return
    if not spin_orbital:
        # every non-spin-orbital FLEX run writes the spin and charge
        # channels, configured or not, under info_outputfile.get(key, key):
        # "" is a name here (numpy.savez writes <path_to_output>/.npz)
        for key in ("chiq_s", "chiq_c"):
            value = info_output.get(key, key)
            if isinstance(value, str):
                outputs[key] = output_dir / _npz(value)
            else:
                name(info_output, "[file.output]", key)      # listed as invalid
    # the bond archive: only with both switches (flex.py
    # ``_parse_phase_b_keys``, which refuses a value that is not a boolean)
    if (info_param.get("longitudinal_bond_channels") is True
            and info_param.get("longitudinal_bond_output_full") is True):
        bond = out("longitudinal_bond", "longitudinal_bond.npz")
        if bond:
            outputs["longitudinal_bond"] = output_dir / _npz(bond)
    # the convergence status file (flex.py ``FLEX._save_scf_status``): on by
    # default, "" disables it, a name that is not a string is refused by
    # the solver before it solves (listed as invalid)
    status = out("scf_status", "scf_status.dat")
    if status:
        outputs["scf_status"] = output_dir / status


def _resolve_eliashberg(raw, info_mode, output_dir, toml, outputs, meta, ignored):
    """The hwave_sc outputs of an ``[eliashberg]`` table into ``outputs``;
    returns ``[mode] enable_spin_orbital`` as hwave_sc reads it."""
    ignored += _case_variants(raw, ("eliashberg",), "", is_table=True)
    eli = raw.get("eliashberg")
    if eli is None:
        return False
    if not isinstance(eli, dict):
        raise UnsupportedLayoutError("[eliashberg] is not a table in {}".format(toml),
                                     path=toml)
    from hwave.solver.spin_orbital import resolve_flag
    try:
        # hwave_sc matches the [mode] key case-insensitively
        # (eliashberg/config.py _resolve_spin_orbital_flag)
        spin_orbital = resolve_flag(info_mode)
    except (TypeError, ValueError) as exc:
        raise UnsupportedLayoutError(
            "[mode] enable_spin_orbital in {}, as hwave_sc reads it: {}".format(
                toml, exc), path=toml) from None
    from hwave.solver.eliashberg.input_keys import (
        ELIASHBERG_KEYS, canonicalize_eliashberg_table)
    if spin_orbital:
        # hwave_sc reads the last of two spellings of one key
        known = {name.lower() for name in ELIASHBERG_KEYS}
        last = {key.lower(): key for key in eli}
        ignored += ["[eliashberg] {}".format(key) for key in eli
                    if key.lower() in known and last[key.lower()] != key]
    else:
        try:
            canonicalize_eliashberg_table(eli)
        except ValueError as exc:
            # the solver's own outputs stay readable: Run.path and
            # Run.eliashberg refuse the hwave_sc ones
            meta["duplicate_eliashberg_keys"] = str(exc)
            logger.warning("%s hwave_sc refuses this table (%s), and so do the readers "
                           "of its outputs", exc, toml)
    table = CaseInsensitiveDict(eli)
    invalid = []

    def name(key, default):
        value = table.get(key, default)
        if not isinstance(value, str):
            invalid.append("[eliashberg] {}".format(key))
            return None
        return value or None          # "" is not configured

    eigenvalue = name("output_eigenvalue", _ELIASHBERG_EIGENVALUE)
    gap = name("output_gap", _ELIASHBERG_GAP)
    frequency = table.get("frequency", "static")
    if eigenvalue:
        outputs["eliashberg:eigenvalue"] = output_dir / eigenvalue
    if gap:
        outputs["eliashberg:gap"] = output_dir / gap
        if spin_orbital and frequency == "static":
            from hwave.solver.eliashberg.so_solve import _so_gap_npz_name
            outputs["eliashberg:gap_npz"] = output_dir / _so_gap_npz_name(gap)
    if frequency == "dynamic":
        outputs["eliashberg:gap_dynamic"] = output_dir / _ELIASHBERG_GAP_DYNAMIC
    if invalid:
        meta["invalid_output_keys"] = tuple(meta.get("invalid_output_keys", ())) \
            + tuple(invalid)
    return spin_orbital


def require_mode(run, modes):
    """Raise UnsupportedLayoutError unless ``run.mode`` is one of ``modes``
    (the solvers whose outputs a reader reads). An input that no solver
    of H-wave reads (such as ``mode = "SC"`` with an ``[eliashberg]``
    table) gets a hint naming the hwave_sc readers. A run opened without
    its input file (``mode`` None) raises MissingConfigError."""
    if run.mode is None:
        raise MissingConfigError(
            "the mode comes from the input file; the run at {} was opened without "
            "one (this reader reads {} runs)".format(run.root, " or ".join(modes)),
            path=run.root, hint=_CONFIG_HINT)
    if run.mode in modes:
        return run
    expected = " or ".join(modes)
    if run.mode not in SUPPORTED_MODES:
        has_eli = isinstance(run.config.get("eliashberg"), Mapping)
        message = "{}: mode {!r} is not a solver mode of H-wave".format(
            run.input_path, run.mode)
        if has_eli:
            message += "; this input is read by hwave_sc only"
        raise UnsupportedLayoutError(
            message + " (this reader reads {} runs)".format(expected),
            path=run.input_path, hint=_PAIRING_HINT if has_eli else None)
    raise UnsupportedLayoutError(
        "{} is a {!r} run, not a {} run".format(run.input_path, run.mode, expected),
        path=run.input_path,
        hint=_PAIRING_HINT if isinstance(run.config.get("eliashberg"), Mapping)
        else None)


def open_run(toml_path, *, base_dir=None):
    """Open the run of the input TOML file ``toml_path``.

    ``base_dir`` is the directory H-wave was started from; see the module
    text for the default. Raises MissingConfigError for a missing file or a
    directory, UnsupportedLayoutError for a file that is not an H-wave input
    (no ``[mode]`` table), and RunRecordError for an unusable run record
    (``base_dir=`` bypasses the record)."""
    toml = Path(os.fspath(toml_path))
    if toml.is_dir():
        raise MissingConfigError("{} is a directory".format(toml), path=toml,
                                 hint=_DIRECTORY_HINT)
    if not toml.is_file():
        raise MissingConfigError("input TOML file not found: {}".format(toml), path=toml)
    try:
        with open(toml, "rb") as f:
            raw = tomli.load(f)
    except (tomli.TOMLDecodeError, UnicodeDecodeError) as exc:
        raise UnsupportedLayoutError("{} is not a valid TOML file: {}".format(toml, exc),
                                     path=toml) from None

    # the tables and keys that place the files are read as qlms.run reads them
    info_mode = raw.get("mode")
    if not isinstance(info_mode, dict):
        variants = [k for k in raw if k.lower() == "mode" and isinstance(raw[k], dict)]
        if variants:
            raise UnsupportedLayoutError(
                "{} has no [mode] table: [{}] is not read, the solver matches the "
                "table names with their exact case (qlms.py:103, 122-124)"
                .format(toml, variants[0]), path=toml)
        raise UnsupportedLayoutError("{} has no [mode] table; it is not an H-wave input "
                                     "file".format(toml), path=toml)
    mode = info_mode.get("mode")
    if not isinstance(mode, str):
        raise UnsupportedLayoutError("[mode] mode must be a string in {}, got {!r}"
                                     .format(toml, mode), path=toml)
    info_param = _table(info_mode, "param", "[mode.param]", toml)
    info_file = _table(raw, "file", "[file]", toml)
    info_output = _table(info_file, "output", "[file.output]", toml)
    info_log = _table(raw, "log", "[log]", toml)
    path_to_output = info_output.get("path_to_output", "output")
    if not isinstance(path_to_output, str):
        raise UnsupportedLayoutError("[file.output] path_to_output must be a string in {}"
                                     .format(toml), path=toml)

    from hwave.solver.spin_orbital import resolve_flag
    try:
        # [mode] keys are exact-case for the solver (qlms.py:26-53), which
        # resolve_flag itself does not enforce
        spin_orbital = resolve_flag(
            {k: v for k, v in info_mode.items() if k == "enable_spin_orbital"},
            allow_float=(mode == "UHFk"))
    except (TypeError, ValueError) as exc:
        raise UnsupportedLayoutError("[mode] enable_spin_orbital in {}: {}".format(toml, exc),
                                     path=toml) from None

    meta = {}
    # two spellings of CellShape / SubShape: hwave_sc refuses the file, but
    # the solver view below holds one spelling, so note them here (raw table)
    from hwave.solver.eliashberg.config import _SHAPE_KEYS, find_shape_key
    duplicate_shape = {}
    for canon in _SHAPE_KEYS:
        try:
            find_shape_key(info_param, canon)
        except ValueError as exc:
            duplicate_shape[canon] = str(exc)
    if duplicate_shape:
        meta["duplicate_shape_keys"] = MappingProxyType(duplicate_shape)
    record = None
    if base_dir is not None:
        root = Path(os.fspath(base_dir)).resolve()
        source = "argument"
        record_file = run_record_path(toml)
        if record_file.exists():
            meta["run_record_note"] = (
                "the run record {} was not used because base_dir= was given"
                .format(record_file))
    else:
        record = read_run_record(toml)
        if record is not None:
            root = Path(record["cwd"])
            source = "run_record"
            meta["run_record_path"] = str(run_record_path(toml))
        else:
            root = toml.parent.resolve()
            source = "toml_directory"
    logger.debug("run %s: base directory %s (source: %s)", toml, root, source)

    output_dir = root / path_to_output
    ignored = _ignored_input_keys(raw, mode)
    for entry in ignored:
        logger.warning("%s is not read by the solver: keys are matched with their "
                       "exact case", entry)
    if mode in SUPPORTED_MODES:
        outputs = _resolve_outputs(mode, info_output, info_log,
                                   CaseInsensitiveDict(info_param), spin_orbital,
                                   output_dir, meta)
    else:
        outputs = {}
        meta["unsupported_mode"] = mode
    ignored += list(meta.get("ignored_output_keys", ()))
    eli_ignored = []
    sc_spin_orbital = _resolve_eliashberg(raw, info_mode, output_dir, toml, outputs,
                                          meta, eli_ignored)
    for entry in eli_ignored:
        logger.warning("%s is not used: [eliashberg] keys are matched in any case, "
                       "and in spin-orbital mode the last of two spellings of one key "
                       "is read, as in hwave_sc", entry)
    ignored += eli_ignored
    if ignored:
        meta["ignored_keys"] = tuple(ignored)

    run = Run(root=root, base_dir_source=source, run_record=record,
              input_path=toml.resolve(), config=_read_only(_solver_view(raw)),
              mode=mode,
              spin_orbital=spin_orbital, output_dir=output_dir,
              outputs=MappingProxyType(outputs), meta=MappingProxyType(meta),
              _sc_spin_orbital=sc_spin_orbital)
    if mode == "FLEX" and ("chiq_s" in outputs or "chiq_c" in outputs):
        run = _without_flex_channels_if_spinful(run)
    return run


def _without_flex_channels_if_spinful(run):
    """``run`` without ``chiq_s``/``chiq_c`` when its Transfer file is
    spin-resolved (the ``w90spin/<version>`` marker on line 1, read as the
    k-space input reader reads it: read_input_k.py:144-145 with
    ``wan90.read_w90_header_marker``). FLEX then takes the spinful route
    and publishes only ``chiq`` unless the data are spin-diagonal
    (flex.py ``_init_spin_orbital``, ``_phase_b_active_outputs``), which
    the file names cannot tell: the two outputs are left unresolved, so a
    channel file of an earlier run is never reported as this run's. A
    Transfer file that cannot be read is treated the same way."""
    from hwave.qlmsio.wan90 import read_w90_header_marker
    from hwave.results._io import input_file_path
    try:
        transfer = input_file_path(run, "Transfer", must_exist=False)
    except (MissingOutputError, UnsupportedLayoutError):
        return run                   # the solver needs a Transfer to run at all
    if not transfer.is_file():
        return run
    try:
        marker = read_w90_header_marker(str(transfer))
        why = None if marker is None else "declares the spin-resolved format {}/{}".format(
            *marker)
    except (OSError, UnicodeDecodeError) as exc:
        why = "cannot be read ({})".format(exc)
    if why is None:
        return run
    dropped = tuple(k for k in ("chiq_s", "chiq_c") if k in run.outputs)
    outputs = {k: v for k, v in run.outputs.items() if k not in dropped}
    meta = dict(run.meta)
    meta["unresolved_outputs"] = dropped
    meta["unresolved_note"] = (
        "the Transfer file {} {}: FLEX then writes the spinful chiq and, unless "
        "the one-body term is spin-diagonal, no chiq_s/chiq_c, so these are not "
        "resolved (a file of that name may be from an earlier run)".format(
            transfer, why))
    logger.info("%s", meta["unresolved_note"])
    return dataclasses.replace(run, outputs=MappingProxyType(outputs),
                               meta=MappingProxyType(meta))


def as_run(run_or_toml, *, base_dir=None, config_free=False):
    """``run_or_toml`` as a :class:`Run`: a Run is returned as is, anything
    else is opened with :func:`open_run`. ``base_dir`` cannot be combined
    with a Run (its base directory was fixed when it was opened): that
    raises MissingConfigError. A Run opened without its input file is
    accepted only with ``config_free=True`` (the readers that need nothing
    from the input: :func:`hwave.results.read_energy` and
    :func:`hwave.results.read_scf_status`); otherwise MissingConfigError."""
    if isinstance(run_or_toml, Run):
        if base_dir is not None:
            raise MissingConfigError(
                "base_dir= cannot be given with a Run; its base directory was fixed "
                "when it was opened",
                path=run_or_toml.input_path if run_or_toml.input_path is not None
                else run_or_toml.root,
                hint="call open_run(toml, base_dir=...) to open the run with another "
                     "base directory")
        if run_or_toml.config_free and not config_free:
            raise MissingConfigError(
                "this reader needs the input file of the run; the run at {} was "
                "opened without one".format(run_or_toml.root),
                path=run_or_toml.root, hint=_CONFIG_HINT)
        return run_or_toml
    return open_run(run_or_toml, base_dir=base_dir)
