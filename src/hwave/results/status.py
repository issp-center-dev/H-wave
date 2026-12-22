"""The convergence status of a UHFr, UHFk or FLEX run.

For UHFr and UHFk, :func:`read_scf_status` reads, in this order:

1. ``scf_status.dat`` (``[file.output] scf_status``, on by default, ``""``
   disables it), format version 1, written by
   ``solver_base._save_scf_status`` (src/hwave/solver/base.py:524-586):
   nine ``key = value`` lines, ``format_version``, ``solver``,
   ``converged``, ``residual``, ``eps``, ``iterations``, ``iteration_max``,
   ``residual_definition`` and ``note``. Every key is required, once; a bad
   value, a broken invariant or another version raises
   UnsupportedLayoutError naming the key.
2. When there is no status file: the ``[log] print_check`` trace, if one is
   configured and present (uhfk.py:816-869, uhfr.py:575-626): one line
   ``step, Rest, energy, NCond, Sz`` per SCF step, Rest to 8 significant
   digits.
3. Otherwise the presence of the output files.

FLEX writes the same status file (flex.py ``FLEX._save_scf_status``), with
the additional key ``sigma_max_im_eigenvalue`` (:data:`OPTIONAL_KEYS`) after
at least one step, and with
``residual_definition`` :data:`FLEX_PLAIN_RESIDUAL_DEFINITION` for a run
without ``flex_hartree_fock`` and ``longitudinal_bond_channels`` and
:data:`FLEX_RESIDUAL_DEFINITION` for a run with either. It is read first and
checked against the input (``eps``, ``iteration_max``,
``residual_definition``; the other readers, through
:func:`require_scf_steps`, only warn about ``eps`` and ``iteration_max``).
A run with ``flex_hartree_fock`` or
``longitudinal_bond_channels`` also records its convergence in its output
files (flex.py ``FLEX._provenance_block``: ``scf_converged``,
``scf_iterations`` and the residuals); the status file is cross-checked with
that record. Without the status file (``scf_status = ""``, or an output
written before FLEX wrote it), that record is read and reconciled, and every
other FLEX run records its convergence only in the run log
(``"unknown"``). A run that fails writes nothing, so the status file of an
earlier run in the same output directory stays; :func:`read_scf_status`
refuses it when its configuration or its record differs. RPA is not self-consistent and
has no status.
"""
from __future__ import annotations

import contextlib
import dataclasses
import math
import numbers
import os
import re
import sys
import warnings
from collections.abc import Mapping
from pathlib import Path
from typing import Optional

from hwave.results._io import read_key_value_text
from hwave.results.errors import (
    AmbiguousRunError, MissingConfigError, MissingOutputError, UnsupportedLayoutError)
from hwave.results.run import _PAIRING_HINT, SUPPORTED_MODES, as_run, require_mode

__all__ = ["ScfStatus", "read_scf_status", "require_scf_steps"]

FORMAT_VERSION = 1

#: the keys of format version 1, in the order they are written (base.py:564-574)
KEYS = ("format_version", "solver", "converged", "residual", "eps", "iterations",
        "iteration_max", "residual_definition", "note")
#: additional keys of a FLEX file after at least one step, written last;
#: absent from the files of older versions
OPTIONAL_KEYS = ("sigma_max_im_eigenvalue",)

#: ``residual_definition`` per solver (uhfk.py:1792-1793, uhfr.py:1267-1268):
#: ``2 * ||G_new - G_prev||_F / G.size`` over the whole Green function
RESIDUAL_DEFINITIONS = {"UHFk": "two_frobenius_over_size:uhfk_all_r",
                        "UHFr": "two_frobenius_over_size:uhfr_full"}

#: the relative width of the band around ``eps`` in which a ``print_check``
#: residual, rounded to 8 significant digits, cannot be compared with ``eps``
PRINT_CHECK_BAND = 1e-7

NO_STEP_NOTE = "no SCF step performed"

NOT_RUN_NOTE = (
    "no output file was found; the run may not have started, or it stopped "
    "before writing any output (qlms.run creates the output directory before "
    "solving)")

PREDATES_NOTE = (
    "this output predates the convergence status file and no print_check file "
    "was configured; the status is only in the run log")

_STATUS_DISABLED = 'the convergence status file is disabled (scf_status = "")'
_PREDATES = "this output predates the convergence status file"
_NO_PRINT_CHECK = "no print_check file was configured"
_PRINT_CHECK_ABSENT = "the configured print_check file is absent"

_NOT_FINITE = re.compile(r"residual not finite after step ([1-9][0-9]*)")
_NEGATIVE_MAX = re.compile(r"IterationMax (-[1-9][0-9]*) treated as 0")
_COUNT = re.compile(r"[0-9]+")

_CONVERGED = {"converged": True, "not_converged": False}

#: the FLEX outputs whose convergence record is read, in the order of
#: :attr:`ScfStatus.source`
FLEX_STATUS_OUTPUTS = ("green", "sigma", "chiq_s", "chiq_c", "chi0q", "chiq",
                       "longitudinal_bond")
#: the residual of a FLEX status: the largest of the self-energy, Green
#: function and component residuals of the last step (flex.py ``FLEX.solve``)
FLEX_RESIDUAL_DEFINITION = "flex_max_sigma_green_component"
#: the residual of the status file of a plain FLEX run (neither
#: flex_hartree_fock nor longitudinal_bond_channels):
#: ``||Sigma_new - Sigma_old||_F / ||Sigma_new||_F`` of the last step
FLEX_PLAIN_RESIDUAL_DEFINITION = "relative_frobenius:flex_sigma"
FLEX_RESIDUALS = ("scf_sigma_residual", "scf_green_residual", "scf_component_residual")
FLEX_UNKNOWN_NOTE = (
    "this FLEX run records its convergence in the output files only with "
    "flex_hartree_fock or longitudinal_bond_channels; it is in the run log")
#: the note of a run with flex_hartree_fock or longitudinal_bond_channels
#: whose present outputs carry no convergence record
FLEX_MISSING_RECORD_NOTE = (
    "this FLEX run has flex_hartree_fock or longitudinal_bond_channels on, so its "
    "green, sigma, chi and bond-archive files should carry a convergence record "
    "(scf_converged, scf_iterations), but none of the present files ({}) does; "
    "they may predate the record or come from another run")
FLEX_NO_STEP_NOTE = "no SCF step performed ([mode.param] IterationMax)"
FLEX_BOND_ONLY_NOTE = (
    "only the spin-orbital bond archive is present; it records scf_converged but "
    "neither the steps nor the residuals (they are in green and sigma)")
#: the archive kind of each FLEX output, for its provenance
_PROVENANCE_KIND = {"green": "green", "sigma": "sigma", "chi0q": "chi0q",
                    "chiq": "chiq", "longitudinal_bond": "bond"}


@dataclasses.dataclass(frozen=True)
class ScfStatus:
    """The convergence status of a run.

    Attributes
    ----------
    status : str
        ``"converged"``, ``"not_converged"``, ``"failed"`` (the SCF ran but
        ``energy`` is configured and its file is absent), ``"unknown"`` or
        ``"not_run"`` (no configured output file exists).
    converged : bool or None
        True for ``"converged"``, False for ``"not_converged"``, else None.
    residual : float or None
        The residual of the last step; NaN when no step was performed;
        ``None`` when it was not finite (``meta["residual_not_finite"]``)
        or is not known.
    eps : float or None
        The threshold ``10**-EPS``.
    iterations, iteration_max : int or None
        The steps performed and the step limit (a negative IterationMax is
        reported as 0, as the writer does).
    residual_definition : str or None
        The residual as the status file names it; ``None`` from other
        sources.
    source_kind : str
        ``"scf_status"``, ``"print_check"``, ``"flex_archive"`` (the
        convergence record stored in the FLEX output files) or ``"none"``.
    note : str
        The note of the status file, or what was concluded and why.
    source : Path or None
        The file read; ``None`` for ``source_kind == "none"``.
    meta : dict
        From a status file: ``format_version``, ``solver`` and
        ``note_kind`` (``""``, ``"no_step"``, ``"residual_not_finite"`` with
        ``nonfinite_step``, or ``"iteration_max_negative"`` with
        ``iteration_max_requested``); for a FLEX run with at least one step
        also ``sigma_max_im_eigenvalue``, the largest eigenvalue of
        ``(Sigma - Sigma^dag) / 2i`` over the positive Matsubara frequencies
        of the final self-energy, not positive (beyond rounding) for a
        causal, physical solution; NaN when the solver could not evaluate
        it, absent from files of older versions. From ``print_check``:
        ``residual_digits`` (8), ``incomplete_line`` (a cut last line),
        ``iteration_max_requested`` (a negative IterationMax, reported as 0)
        and, for ``"failed"``, ``scf_verdict``.
        ``residual_not_finite`` is True when the last residual was NaN or
        infinite. For FLEX: ``sources`` (every file inspected) and, without
        a status file, ``reason`` (``"recorded"``,
        ``"no_record_in_files"``, ``"no_step"`` or ``"no_output"``); with
        one, its keys above. When the outputs carry a record: the three
        residuals ``scf_sigma_residual``, ``scf_green_residual`` and
        ``scf_component_residual`` with ``residual_from`` (the file they
        come from: a ``final_state`` record, green or sigma, when present,
        else a ``last_map`` one), and per file ``payload_kind``,
        ``map_iteration`` and ``hf_density_error``.
    """
    status: str
    converged: Optional[bool]
    residual: Optional[float]
    eps: Optional[float]
    iterations: Optional[int]
    iteration_max: Optional[int]
    residual_definition: Optional[str]
    source_kind: str
    note: str
    source: Optional[Path]
    meta: dict


def read_scf_status(run_or_toml, *, base_dir=None) -> ScfStatus:
    """The convergence status of a run (a :class:`hwave.results.Run` or the
    path of its input TOML file); see the module text for the sources.

    ``converged`` is numerical self-consistency only: a converged FLEX run
    can end on a non-causal, unphysical solution
    (``meta["sigma_max_im_eigenvalue"]`` positive beyond rounding; NaN when
    it could not be evaluated) or past the static RPA pole.
    The latter is reported in ``meta`` of
    :func:`~hwave.results.read_spin_charge` / :func:`~hwave.results.read_chiq`
    (on-site FLEX) and of the pairing readers (``rpa_past_pole``), not
    here.

    From ``print_check``, the last residual decides: ``converged`` below
    ``eps * (1 - 1e-7)``, ``not_converged`` above ``eps * (1 + 1e-7)``,
    ``unknown`` in between (the residual is rounded to 8 digits). An empty
    file means that no step was performed (``IterationMax = 0``); it cannot
    be told from a run that stopped during its first step. ``failed`` when
    steps were performed but the configured ``energy`` file is absent. A
    last line without its newline was cut while being written (a hard
    kill): it is dropped, the run is ``not_converged`` and
    ``meta["incomplete_line"]`` gives its number. A negative
    ``IterationMax`` is reported as 0, as the writer does
    (``meta["iteration_max_requested"]``).

    Without records: ``not_run`` when no configured output file exists,
    ``failed`` when ``energy`` is configured and absent but another output
    exists, else ``unknown``. A run of zero steps with ``scf_status = ""``
    and no ``print_check`` writes nothing and is therefore reported as
    ``not_run``.

    FLEX: the status file, when present, is the source (``source_kind =
    "scf_status"``). It must name ``solver = FLEX`` and the
    ``residual_definition`` of the run, and its ``eps`` and
    ``iteration_max`` must be the ones the input gives; otherwise it is the
    file of another configuration and is refused ("not from this input";
    :func:`require_scf_steps`, which the other readers call, refuses only
    a ``solver`` or ``residual_definition`` mismatch and warns about
    ``eps`` and ``iteration_max``).
    For a run with ``flex_hartree_fock`` or ``longitudinal_bond_channels``
    whose outputs carry a convergence record (read and checked as below),
    ``converged``, ``iterations`` and ``residual`` (bitwise; NaN, infinity
    and a non-finite residual of the file count as one value) must agree
    with it, else the files are refused as "from different runs"; a
    spin-orbital bond archive alone is compared on ``converged`` only.
    ``converged = false`` with a residual below ``eps`` is a valid status
    of such a run: it needs three consecutive passes. A plain run's outputs
    carry no record, so nothing is cross-checked; after zero steps they are
    not inspected (``meta["sources"] = ()``).

    Without a status file, the convergence record of the present configured
    outputs (green, sigma, chiq_s, chiq_c, chi0q, chiq, longitudinal_bond)
    is read from their scalar members, after the files are checked to belong
    to one run (frequency and q axes, mesh, momentum marker, convergence
    record; a file with a record next to one without is refused, and so are
    records that disagree in ``scf_converged`` or ``scf_iterations``; the
    spin-orbital bond archive records ``scf_converged`` only), the bond
    archive is checked as :func:`hwave.results.read_bond_archive_summary`
    checks it, and spin-orbital files pass
    :func:`hwave.results.check_same_run`. ``status`` follows
    ``scf_converged``, ``iterations`` is ``scf_iterations``, ``residual``
    the largest of the three recorded residuals (NaN after zero steps),
    ``eps`` the FLEX threshold (``EPS`` below 1 as a float is the threshold
    itself, else ``10**-int(EPS)``). Without any record: ``"unknown"``, or
    ``"not_run"`` when no configured output exists. A run without
    ``flex_hartree_fock`` and ``longitudinal_bond_channels`` whose
    IterationMax gives no step is ``"not_converged"`` with ``iterations =
    0``, whatever files are present (they are not this run's).

    Raises UnsupportedLayoutError for an unreadable status or ``print_check``
    file, for an RPA run (RPA is not self-consistent), for a mode no solver
    has, and, for FLEX, for a status file not from this input and for
    files from different runs. FLEX files are read
    as current files only (this function takes no ``legacy``): a file that
    needs a legacy assumption is refused with a hint naming the reader of
    that file that takes ``legacy=True`` (e.g.
    :func:`hwave.results.read_bond_archive_summary` for a schema-2 bond
    archive).

    A run opened without its input file (:func:`hwave.results.open_output`)
    is read from its ``scf_status`` file only, checked against the format
    (``solver`` one of UHFr, UHFk and FLEX, the ``residual_definition`` that
    solver writes, the invariants) but not against an input or the other
    outputs (``meta["config_free"]`` and ``meta["config_unchecked"]`` are
    True). Without that file it
    raises MissingConfigError: the ``print_check`` trace needs ``EPS`` and
    the presence rule needs the configured outputs; with several candidate
    files, AmbiguousRunError. ``run.meta["producer_conflict"]`` is diagnostic
    metadata and is not checked here."""
    run = as_run(run_or_toml, base_dir=base_dir, config_free=True)
    if run.config_free:
        return _config_free_status(run)
    if run.mode not in SUPPORTED_MODES:
        require_mode(run, ("UHFr", "UHFk", "FLEX"))
    if run.mode == "RPA":
        raise UnsupportedLayoutError(
            "{}: RPA is not self-consistent; it has no convergence status".format(
                run.input_path), path=run.input_path,
            hint=_PAIRING_HINT if isinstance(run.config.get("eliashberg"), Mapping)
            else None)
    if run.mode == "FLEX":
        return _from_flex(run)
    if run.mode not in RESIDUAL_DEFINITIONS:
        raise UnsupportedLayoutError(
            "the convergence status of mode {!r} is not read by this version of "
            "hwave.results".format(run.mode), path=run.input_path)
    status_path = run.outputs.get("scf_status")
    if status_path is not None and status_path.is_file():
        return _from_status_file(run, status_path)
    check_path = run.outputs.get("print_check")
    if check_path is not None and check_path.is_file():
        return _from_print_check(run, check_path)
    return _from_outputs(run)


def require_scf_steps(run, output):
    """Refuse to read ``output`` (a key of ``run.outputs``) of a run whose
    status file records zero SCF steps, or, for FLEX without a status
    file, whose configuration gives zero steps (see
    :func:`_require_flex_steps`). RPA runs and modes
    no solver has (``"SC"``) have no rule, and neither have the hwave_sc
    outputs (``eliashberg:*``): hwave_sc writes them, not the solver.

    After zero steps the solver writes ``scf_status.dat`` and returns
    before any other writer (base.py ``_save_scf_status``; uhfk.py:1783-1794,
    uhfr.py:1263-1266). Any other output file found in the output directory
    is therefore left over from an earlier run, whatever its time stamp.
    Every reader except :func:`read_scf_status` calls this before it opens
    its file. FLEX after zero steps writes the status file and, with
    ``flex_hartree_fock`` or ``longitudinal_bond_channels``, the start state
    (see :func:`_require_flex_steps`).

    When the run's ``scf_status`` file exists, it decides: the rule applies
    when it records ``iterations = 0`` (a status file that cannot be read
    raises UnsupportedLayoutError as :func:`read_scf_status` does). Without
    a status file (``scf_status = ""``, or an older output) the
    configuration decides: ``[mode.param] IterationMax <= 0`` (``false``
    counts as 0, as ``int(IterationMax)`` in the solver) means the
    solver performed no step (its ``solve`` loops ``range(IterationMax)``,
    uhfk.py:835, uhfr.py:598), so it wrote no other output in this run.
    Raises MissingOutputError, with a hint naming the status file or
    IterationMax.

    A run opened without its input file: its ``scf_status`` file decides
    alone; ``iterations = 0`` refuses every other output (for FLEX also the
    start state, since whether the run wrote it needs the input). Several
    candidate status files raise AmbiguousRunError; without one nothing is
    checked (the caller records ``meta["steps_unchecked"]``)."""
    if output.startswith("eliashberg:"):
        return
    if run.config_free:
        _require_steps_config_free(run, output)
        return
    if run.mode not in ("UHFr", "UHFk", "FLEX"):
        return
    if run.mode == "FLEX":
        _require_flex_steps(run, output)
        return
    path = run.outputs.get(output)
    status_path = run.outputs.get("scf_status")
    if status_path is None or not status_path.is_file():
        steps = run.param("IterationMax")
        shown = repr(steps)
        if isinstance(steps, bool):
            # the solver takes int(IterationMax) (base.py:552) and loops
            # range(IterationMax): false is 0 steps, true is 1
            shown = "false" if not steps else "true"
            steps = int(steps)
        if not isinstance(steps, numbers.Real) or not steps <= 0:
            return
        raise MissingOutputError(
            "output {!r} is not from this run: [mode.param] IterationMax = {} "
            "in {}, so the run performed no SCF step and the solver wrote no "
            "output{}".format(output, shown, run.input_path, _leftover(path)),
            path=path if path is not None else run.input_path,
            hint="[mode.param] IterationMax = {} performs no SCF step; rerun "
                 "with IterationMax > 0".format(shown))
    status = _from_status_file(run, status_path)
    if status.iterations != 0:
        return
    raise MissingOutputError(
        "output {!r} is not from this run: the run performed no SCF step, and "
        "the solver then writes no output other than the status file{}".format(
            output, _leftover(path)),
        path=path if path is not None else status_path,
        hint="{} records iterations = 0 ({}); rerun with IterationMax > 0".format(
            status_path, status.note or "no SCF step performed"))


def _require_steps_config_free(run, output):
    """:func:`require_scf_steps` of a run opened without its input file."""
    status_path = config_free_status_path(run)
    if status_path is None:
        return
    status = _from_status_file(run, status_path, strict=False,
                               solver=CONFIG_FREE_SOLVERS,
                               definitions=CONFIG_FREE_DEFINITIONS)
    if status.iterations != 0:
        return
    path = run.outputs.get(output)
    note = status.note or NO_STEP_NOTE
    if status.meta["solver"] == "FLEX":
        raise MissingOutputError(
            "output {!r} cannot be read without the input file: the status file "
            "next to it records no SCF step, and whether this FLEX run then wrote "
            "its start state or the file is left over from an earlier run depends "
            "on the input{}".format(output, _leftover(path)),
            path=path if path is not None else status_path,
            hint="{} records iterations = 0 ({}); pass the input TOML file of the "
                 "run (open_run)".format(status_path, note))
    raise MissingOutputError(
        "output {!r} is not from this run: the status file next to it records no "
        "SCF step, and the solver then writes no output other than the status "
        "file{}".format(output, _leftover(path)),
        path=path if path is not None else status_path,
        hint="{} records iterations = 0 ({}); files next to it are from an earlier "
             "run".format(status_path, note))


def config_free_status_path(run):
    """The ``scf_status`` file of a run opened without its input file, or
    None when it has none (or the file is gone). Raises AmbiguousRunError
    when several files are candidates."""
    found = run.candidates.get("scf_status", ())
    if len(found) >= 2:
        raise AmbiguousRunError(
            "the run at {} has {} status files ({}); the zero-step rule and the "
            "convergence status need one".format(
                run.root, len(found), ", ".join(str(p) for p in found)),
            path=run.root,
            hint="pass the input TOML file of the run (open_run), or keep only the "
                 "status file of this run next to its outputs")
    path = run.outputs.get("scf_status")
    if path is None or not path.is_file():
        return None
    return path


def _config_free_status(run):
    """:func:`read_scf_status` of a run opened without its input file."""
    path = config_free_status_path(run)
    if path is None:
        search = run.meta.get("sibling_search")
        hint = ("pass the input TOML file of the run (open_run, or "
                "discover_run(directory, input_file=...))")
        if search == "incomplete":
            why = ("the search for the status file was incomplete (too many files "
                   "next to the opened file)")
            hint += ", or open the status file itself with open_output(path)"
        elif search == "unlisted":
            why = ("the directory of the opened file cannot be listed, so its status "
                   "file was not searched for")
            hint += ", or open the status file itself with open_output(path)"
        else:
            why = "no status file was found"
        raise MissingConfigError(
            "the convergence status of the run at {} needs its scf_status file or "
            "its input file; the run was opened without the input file, and {}"
            .format(run.root, why),
            path=run.root, hint=hint)
    status = _from_status_file(run, path, solver=CONFIG_FREE_SOLVERS,
                               definitions=CONFIG_FREE_DEFINITIONS)
    meta = dict(status.meta)
    meta["config_free"] = True
    meta["config_unchecked"] = True
    return dataclasses.replace(status, meta=meta)


#: the FLEX outputs a run with ``flex_hartree_fock`` or
#: ``longitudinal_bond_channels`` writes after zero steps: the start state
#: (flex.py ``_phase_b_active_outputs``); the susceptibilities and the bond
#: archive are omitted
FLEX_ZERO_STEP_OUTPUTS = ("energy", "green", "sigma")

_FLEX_SWITCHES = ("flex_hartree_fock", "longitudinal_bond_channels")


def _flex_switches(run):
    """Whether the FLEX run has ``flex_hartree_fock`` or
    ``longitudinal_bond_channels`` on; the solver refuses a value that is not
    a boolean (flex.py ``_parse_phase_b_keys``)."""
    active = False
    for key in _FLEX_SWITCHES:
        value = run.param(key, False)
        if not isinstance(value, bool):
            raise UnsupportedLayoutError(
                "[mode.param] {} = {!r} in {} is not a boolean; FLEX refuses it, "
                "so no output is from this configuration".format(
                    key, value, run.input_path), path=run.input_path)
        active = active or value
    return active


def _flex_steps(run):
    """``(steps, shown, active)`` of a FLEX run: the SCF steps
    ``[mode.param] IterationMax`` allows, coerced as the solver coerces it,
    the value as written in the input, and whether ``flex_hartree_fock`` or
    ``longitudinal_bond_channels`` is on.

    With either switch, the solver requires an integer >= 0 that is not a
    boolean (flex.py ``_parse_phase_b_keys``). Without them it takes
    ``int(IterationMax)`` (flex.py ``_init_flex_param``), so ``false`` and
    ``0.5`` give 0 steps, and a string is converted with ``int()`` as
    well (``"2"`` runs 2 steps; FLEX does not run the UHF range check). A
    negative number is refused here (the solver stops in its first step
    without an output), and so is a string ``int()`` does not convert (the
    solver stops before it writes any output). Raises
    UnsupportedLayoutError for a value refused."""
    active = _flex_switches(run)
    value = run.param("IterationMax")
    shown = _shown_iteration_max(value)

    def refuse(rule):
        return UnsupportedLayoutError(
            "[mode.param] IterationMax = {} in {}: {}".format(
                shown, run.input_path, rule), path=run.input_path)

    if active:
        if isinstance(value, bool) or not isinstance(value, numbers.Integral) \
                or value < 0:
            raise refuse("FLEX with flex_hartree_fock or longitudinal_bond_channels "
                         "requires an integer >= 0, so no output is from this "
                         "configuration")
        return int(value), shown, active
    if isinstance(value, bool) or (isinstance(value, numbers.Real)
                                   and math.isfinite(value) and value >= 0):
        return int(value), shown, active
    if isinstance(value, str):
        try:
            steps = int(value)
        except ValueError:
            raise refuse("the solver converts IterationMax with int(), which refuses "
                         "this text, so no output is from this configuration") from None
        if steps >= 0:
            return steps, shown, active
    raise refuse("not a number of SCF steps >= 0 (a negative value stops FLEX "
                 "before it writes any output), so no output is from this "
                 "configuration")


def _shown_iteration_max(value):
    """``[mode.param] IterationMax`` as TOML shows it."""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        return '"{}"'.format(value)
    return repr(value)


def _require_flex_steps(run, output):
    """The zero-step rule of FLEX. Without ``flex_hartree_fock`` and
    ``longitudinal_bond_channels``, a run of zero steps writes the status
    file only (flex.py ``FLEX.save_results``), so every other output on
    disk is refused. With either switch, zero steps write only the status
    file and the start state, ``energy``, ``green`` and ``sigma``
    (:data:`FLEX_ZERO_STEP_OUTPUTS`), and the other outputs are refused.

    When the run's status file exists, its ``iterations`` decides. A file
    of another solver or ``residual_definition`` raises
    UnsupportedLayoutError as in :func:`read_scf_status`; an ``eps`` or
    ``iteration_max`` other than the input's, or an ``EPS`` or
    ``IterationMax`` of the input that cannot be compared (``EPS = "6"``,
    ``EPS = 0.0``), only gives a ``UserWarning``, and the file is still read
    (the outputs on disk and the file come from the same run, which may
    predate an edit of the input; :func:`read_scf_status` refuses it).
    Without it (``scf_status = ""``, or an output written before
    FLEX wrote the file) the configured ``IterationMax`` decides."""
    status = _flex_status_file(run, strict=False)
    active = _flex_switches(run)
    if status is not None:
        # the file decides, whatever [mode.param] IterationMax holds (a
        # value that cannot be compared was warned about above)
        steps = status.iterations
        shown = _shown_iteration_max(run.param("IterationMax"))
    else:
        steps, shown, active = _flex_steps(run)
    if steps > 0 or (active and output in FLEX_ZERO_STEP_OUTPUTS):
        return
    path = run.outputs.get(output)
    if active:
        why = ("a FLEX run with flex_hartree_fock or longitudinal_bond_channels and "
               "no step writes only energy, green and sigma (the start state)")
    else:
        why = ("the solver writes no result other than the status file after zero "
               "FLEX steps")
    if status is not None:
        raise MissingOutputError(
            "output {!r} is not from this run: the run performed no FLEX step, "
            "and {}{}".format(output, why, _leftover(path)),
            path=path if path is not None else status.source,
            hint="{} records iterations = 0 ([mode.param] IterationMax = {}); files "
                 "on disk other than the status file{} are from an earlier run"
                 .format(status.source, shown,
                         " and the start state" if active else ""))
    raise MissingOutputError(
        "output {!r} is not from this run: [mode.param] IterationMax = {} in {} "
        "performs no FLEX step, and {}{}".format(
            output, shown, run.input_path, why, _leftover(path)),
        path=path if path is not None else run.input_path,
        hint="[mode.param] IterationMax = {} performs no FLEX step; files on disk "
             "are from an earlier run".format(shown))


def _leftover(path):
    if path is None or not path.exists():
        return ""
    return " ({} is left over from an earlier run)".format(path)


# ------------------------------------------------------------ status file


def _expected_definition(run):
    """The ``residual_definition`` the solver of ``run`` writes: per mode
    for UHFr and UHFk, and for FLEX :data:`FLEX_RESIDUAL_DEFINITION` with
    ``flex_hartree_fock`` or ``longitudinal_bond_channels``, else
    :data:`FLEX_PLAIN_RESIDUAL_DEFINITION`."""
    if run.mode == "FLEX":
        return (FLEX_RESIDUAL_DEFINITION if _flex_switches(run)
                else FLEX_PLAIN_RESIDUAL_DEFINITION)
    return RESIDUAL_DEFINITIONS[run.mode]


#: the solvers whose status file is read without the input file
CONFIG_FREE_SOLVERS = ("UHFr", "UHFk", "FLEX")
#: the ``residual_definition`` values each solver writes, as the input
#: cannot tell which of the two FLEX ones applies
CONFIG_FREE_DEFINITIONS = {
    "UHFr": frozenset({RESIDUAL_DEFINITIONS["UHFr"]}),
    "UHFk": frozenset({RESIDUAL_DEFINITIONS["UHFk"]}),
    "FLEX": frozenset({FLEX_RESIDUAL_DEFINITION, FLEX_PLAIN_RESIDUAL_DEFINITION}),
}


def _from_status_file(run, path, *, strict=True, solver=None, definitions=None):
    """The status file ``path`` of ``run``, checked against its format.
    Without ``strict`` (the readers other than :func:`read_scf_status`) an
    ``eps`` that is a number but not finite and > 0 is accepted: FLEX writes
    the threshold an ``[mode.param] EPS`` such as ``0.0`` gives it.

    ``solver`` replaces ``run.mode`` as the expected ``solver``: a string,
    or a tuple of the accepted ones (a run opened without its input file).
    ``definitions`` replaces the ``residual_definition`` the input gives: a
    set of the accepted values, or a mapping of the solver to such a set."""
    solver_arg = solver

    def bad(key, message):
        return UnsupportedLayoutError("{}: {!r}: {}".format(path, key, message),
                                      path=path)

    rows = read_key_value_text(path)
    table, lines = {}, {}
    for key, value, lineno in rows:
        if key in table:
            raise bad(key, "line {} repeats the key of line {}".format(
                lineno, lines[key]))
        table[key], lines[key] = value, lineno
    if "format_version" not in table:
        raise bad("format_version", "the key is missing; this is not a convergence "
                  "status file this reader knows")
    if table["format_version"] != str(FORMAT_VERSION):
        raise UnsupportedLayoutError(
            "{}: {!r}: version {!r}; this version of hwave.results reads version {}"
            .format(path, "format_version", table["format_version"], FORMAT_VERSION),
            path=path, hint="update hwave.results")
    for key in table:
        if key not in KEYS + OPTIONAL_KEYS:
            raise bad(key, "unknown key in format version {}".format(FORMAT_VERSION))
    for key in KEYS:
        if key not in table:
            raise bad(key, "the key is missing")

    solver = table["solver"]
    expected_solver = run.mode if solver_arg is None else solver_arg
    if isinstance(expected_solver, tuple):
        if solver not in expected_solver:
            raise bad("solver", "{!r} is not one of the solvers that write this file "
                      "({})".format(solver, ", ".join(expected_solver)))
    elif solver != expected_solver:
        raise bad("solver", "{!r}, but the input is a {} run".format(
            solver, expected_solver))
    converged_text = table["converged"]
    if converged_text not in ("true", "false"):
        raise bad("converged", "{!r} is not 'true' or 'false'".format(converged_text))
    converged = converged_text == "true"

    def number(key):
        try:
            return float(table[key])
        except ValueError:
            raise bad(key, "{!r} is not a number".format(table[key])) from None

    def count(key):
        if not _COUNT.fullmatch(table[key]):
            raise bad(key, "{!r} is not a non-negative integer".format(table[key]))
        return int(table[key])

    residual = number("residual")
    eps = number("eps")
    if strict and not (math.isfinite(eps) and eps > 0):
        raise bad("eps", "{!r} is not a finite number greater than 0".format(table["eps"]))
    iterations = count("iterations")
    iteration_max = count("iteration_max")
    if definitions is None:
        expected = _expected_definition(run)
        accepted = {expected}
    else:
        accepted = definitions.get(solver, ()) if isinstance(definitions, Mapping) \
            else definitions
        expected = None
    if table["residual_definition"] not in accepted:
        if expected is None:
            raise bad("residual_definition", "{!r}; {} writes {}".format(
                table["residual_definition"], solver,
                " or ".join(repr(d) for d in sorted(accepted))))
        if solver != "FLEX":
            writer = solver
        elif expected == FLEX_RESIDUAL_DEFINITION:
            writer = "FLEX with flex_hartree_fock or longitudinal_bond_channels"
        else:
            writer = "FLEX without flex_hartree_fock and longitudinal_bond_channels"
        raise bad("residual_definition", "{!r}; {} writes {!r}".format(
            table["residual_definition"], writer, expected))
    if iterations > iteration_max:
        raise bad("iterations", "{} steps, more than iteration_max = {}".format(
            iterations, iteration_max))

    note = table["note"]
    meta = {"format_version": FORMAT_VERSION, "solver": solver}
    not_finite = _NOT_FINITE.fullmatch(note)
    negative_max = _NEGATIVE_MAX.fullmatch(note)
    if note == "":
        meta["note_kind"] = ""
    elif note == NO_STEP_NOTE:
        meta["note_kind"] = "no_step"
    elif not_finite:
        meta["note_kind"] = "residual_not_finite"
        meta["nonfinite_step"] = int(not_finite.group(1))
    elif negative_max:
        meta["note_kind"] = "iteration_max_negative"
        meta["iteration_max_requested"] = int(negative_max.group(1))
    else:
        raise bad("note", "{!r} is not a note of format version {}".format(
            note, FORMAT_VERSION))
    kind = meta["note_kind"]
    for key in OPTIONAL_KEYS:
        if key not in table:
            continue
        if solver != "FLEX":
            raise bad(key, "{} does not write this key".format(solver))
        if iterations == 0:
            raise bad(key, "present, but no SCF step was performed")
        meta[key] = number(key)
        if math.isinf(meta[key]):
            raise bad(key, "{!r} is neither finite nor nan".format(table[key]))

    if iterations == 0:
        if converged:
            raise bad("converged", "true, but no SCF step was performed")
        if not math.isnan(residual):
            raise bad("residual", "{!r}, but no SCF step was performed (expected "
                      "nan)".format(table["residual"]))
        if kind not in ("no_step", "iteration_max_negative"):
            raise bad("note", "{!r}, but no SCF step was performed".format(note))
        if kind == "iteration_max_negative" and iteration_max != 0:
            raise bad("iteration_max", "{}, but the note says it was treated as 0"
                      .format(iteration_max))
    elif kind == "residual_not_finite":
        if meta["nonfinite_step"] != iterations or not math.isnan(residual):
            raise bad("note", "{!r} does not match iterations = {} and residual = "
                      "{}".format(note, iterations, table["residual"]))
        if converged:
            raise bad("converged", "true, but the residual was not finite")
        meta["residual_not_finite"] = True
        residual = None
    elif kind != "":
        raise bad("note", "{!r}, but {} SCF steps were performed".format(
            note, iterations))
    elif not (math.isfinite(residual) and residual >= 0):
        raise bad("residual", "{!r} is not a finite number >= 0 (a non-finite "
                  "residual is written as nan with the note 'residual not finite "
                  "after step N')".format(table["residual"]))
    if converged and not residual < eps:
        raise bad("converged", "true, but residual = {} is not below eps = {}"
                  .format(table["residual"], table["eps"]))

    status = "converged" if converged else "not_converged"
    return ScfStatus(status=status, converged=converged, residual=residual, eps=eps,
                     iterations=iterations, iteration_max=iteration_max,
                     residual_definition=table["residual_definition"],
                     source_kind="scf_status", note=note, source=Path(path),
                     meta=meta)


# ------------------------------------------------------------- print_check


def _config_eps(run):
    """``10**-EPS`` from the input, checked as the solver checks it
    (base.py:237-253)."""
    exponent = run.param("EPS")
    usable = False
    eps = None
    if isinstance(exponent, (int, float)) and not isinstance(exponent, bool):
        try:
            eps = float(pow(10, -exponent))
            usable = math.isfinite(float(exponent)) and math.isfinite(eps) and eps > 0
        except (OverflowError, ValueError):
            usable = False
    if not usable:
        raise UnsupportedLayoutError(
            "{}: {!r}: {!r} gives no usable convergence threshold 10^(-EPS)".format(
                run.input_path, "EPS", exponent), path=run.input_path)
    return eps


def _from_print_check(run, path):
    eps = _config_eps(run)
    meta = {"residual_digits": 8}
    iteration_max = run.param("IterationMax")
    if isinstance(iteration_max, bool):
        iteration_max = int(iteration_max)     # as the writer does (base.py:552)
    if not isinstance(iteration_max, int):
        iteration_max = None
    elif iteration_max < 0:
        # the writer's rule (base.py:552-556): a negative IterationMax runs
        # no step and is reported as 0
        meta["iteration_max_requested"] = iteration_max
        iteration_max = 0
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise UnsupportedLayoutError("{} cannot be read as text: {}".format(path, exc),
                                     path=path) from None
    common = dict(eps=eps, iteration_max=iteration_max, residual_definition=None,
                  source_kind="print_check", source=Path(path))
    if "iteration_max_requested" in meta:
        clamp = "; IterationMax {} treated as 0".format(meta["iteration_max_requested"])
    else:
        clamp = ""
    if text == "":
        return ScfStatus(status="not_converged", converged=False,
                         residual=float("nan"), iterations=0,
                         note=NO_STEP_NOTE + clamp, meta=meta, **common)
    lines = text.splitlines()
    incomplete = None
    if not text.endswith("\n"):
        # every line is written with its newline (uhfk.py:850, uhfr.py:609):
        # a last line without one was cut, e.g. by a hard kill
        incomplete = len(lines)
        meta["incomplete_line"] = incomplete
        lines = lines[:-1]
    residual = float("nan")
    rest_text = "nan"
    for lineno, line in enumerate(lines, start=1):
        fields = line.split(",")
        if len(fields) != 5:
            raise UnsupportedLayoutError(
                "{}: line {} has {} comma-separated fields, not 5 (step, Rest, "
                "energy, NCond, Sz): {!r}".format(path, lineno, len(fields), line),
                path=path)
        rest_text = fields[1].strip()
        try:
            residual = float(rest_text)
        except ValueError:
            raise UnsupportedLayoutError(
                "{}: line {}: the residual {!r} is not a number".format(
                    path, lineno, rest_text), path=path) from None
    iterations = len(lines)
    if incomplete is not None:
        note = ("the print_check trace ends with an incomplete line {} (the run was "
                "stopped while writing it); {} complete SCF steps".format(
                    incomplete, iterations))
        if not iterations:
            residual = float("nan")       # no step performed
        else:
            note += ", the last residual {}".format(rest_text)
            if not math.isfinite(residual):
                meta["residual_not_finite"] = True
                residual = None
        return ScfStatus(status="not_converged", converged=False,
                         residual=residual,
                         iterations=iterations, note=note + clamp, meta=meta,
                         **common)
    if not math.isfinite(residual):
        verdict = "not_converged"        # a non-finite residual never converges
        meta["residual_not_finite"] = True
        residual = None
    elif residual < eps * (1 - PRINT_CHECK_BAND):
        verdict = "converged"
    elif residual > eps * (1 + PRINT_CHECK_BAND):
        verdict = "not_converged"
    else:
        verdict = "unknown"
    note = "from the print_check trace: {} SCF steps, the last residual {} " \
        "against eps = {!r}".format(iterations, rest_text, eps)
    if verdict == "unknown":
        note += "; the residual is too close to eps to decide at 8 significant digits"
    note += clamp
    energy = run.outputs.get("energy")
    if energy is not None and not energy.is_file():
        meta["scf_verdict"] = verdict
        return ScfStatus(
            status="failed", converged=None, residual=residual, iterations=iterations,
            note="{}; but the energy file {} is absent, so the run stopped before it "
                 "saved its results".format(note, energy.name),
            meta=meta, **common)
    return ScfStatus(status=verdict, converged=_CONVERGED.get(verdict),
                     residual=residual, iterations=iterations, note=note, meta=meta,
                     **common)


# ------------------------------------------------------------ no records


def _from_outputs(run):
    common = dict(converged=None, residual=None, eps=None, iterations=None,
                  iteration_max=None, residual_definition=None, source_kind="none",
                  source=None)
    present = sorted(key for key, path in run.outputs.items() if path.is_file())
    meta = {"present_outputs": tuple(present)}
    if not present:
        return ScfStatus(status="not_run", note=NOT_RUN_NOTE, meta=meta, **common)
    energy = run.outputs.get("energy")
    if energy is not None and not energy.is_file():
        return ScfStatus(
            status="failed",
            note="the energy file {} is absent although other outputs exist ({}); "
                 "the run stopped before it saved its results".format(
                     energy.name, ", ".join(present)),
            meta=meta, **common)
    first = _PREDATES if "scf_status" in run.outputs else _STATUS_DISABLED
    second = _PRINT_CHECK_ABSENT if "print_check" in run.outputs else _NO_PRINT_CHECK
    note = "{} and {}; the status is only in the run log".format(first, second)
    return ScfStatus(status="unknown", note=note, meta=meta, **common)


# --------------------------------------------------------------------- FLEX


def _flex_eps(run):
    """The FLEX convergence threshold from ``[mode.param] EPS`` (flex.py
    ``FLEX._init_flex_param``): a float below 1 is the threshold itself,
    any other number ``n`` gives ``10**-int(n)``. A value that is not a
    number (a string, a boolean) or gives no finite threshold > 0 raises
    UnsupportedLayoutError."""
    value = run.param("EPS")
    eps = None
    if isinstance(value, numbers.Real) and not isinstance(value, bool) \
            and math.isfinite(value):
        if isinstance(value, float) and value < 1.0:
            eps = float(value)
        else:
            try:
                eps = 10.0 ** (-int(value))
            except OverflowError:
                eps = None
    if eps is None or not (math.isfinite(eps) and eps > 0):
        raise UnsupportedLayoutError(
            "{}: {!r}: {!r} gives no usable FLEX convergence threshold".format(
                run.input_path, "EPS", value), path=run.input_path)
    return eps


def _flex_record(path):
    """The convergence record of the FLEX file ``path`` (its scalar
    members), or None."""
    from hwave.results import _io
    scalars = _io.scalar_members(path)
    names = ("scf_converged", "scf_iterations", "map_iteration", "payload_kind",
             "hf_density_error") + FLEX_RESIDUALS
    if not any(n in scalars for n in names):
        return None
    return {n: scalars[n] for n in names if n in scalars}


def _flex_residual(record, path):
    values = []
    for name in FLEX_RESIDUALS:
        v = record.get(name)
        if isinstance(v, bool) or not isinstance(v, numbers.Real):
            raise UnsupportedLayoutError(
                "{}: the convergence record has no number {}".format(path, name),
                path=path, hint="regenerate the file with the current H-wave")
        values.append(float(v))
    if not all(math.isfinite(v) for v in values):
        return float("nan")
    return max(values)


#: the reader of each FLEX status output that takes ``legacy=True``
_FLEX_LEGACY_READERS = {
    "green": "read_flex_green", "sigma": "read_flex_sigma",
    "chiq_s": "read_spin_charge", "chiq_c": "read_spin_charge",
    "chi0q": "read_chi0q", "chiq": "read_chiq",
    "longitudinal_bond": "read_bond_archive_summary",
}


@contextlib.contextmanager
def _current_files_only(present):
    """Re-raise a refusal that a legacy reading could lift (its hint is the
    ``legacy=True`` hint) with a hint naming the reader of that file that
    takes ``legacy=True``: :func:`read_scf_status` reads current files
    only."""
    from hwave.results.flex import _LEGACY_HINT
    try:
        yield
    except UnsupportedLayoutError as exc:
        if exc.hint != _LEGACY_HINT:
            raise
        key = next((k for k, p in present if exc.path is not None
                    and Path(p) == exc.path), None)
        reader = _FLEX_LEGACY_READERS.get(key)
        hint = ("read_scf_status reads current files only; {}".format(
            "read this file with {}(..., legacy=True), whose meta lists the "
            "assumption".format(reader) if reader else "regenerate the file with "
            "the current H-wave"))
        raise UnsupportedLayoutError(exc.message, path=exc.path, hint=hint,
                                     meta=exc.meta) from exc


def _flex_status_file(run, strict=True):
    """The status file of the FLEX run ``run``, read and checked against the
    input, or None when the file is not configured (``scf_status = ""``)
    or absent (an output written before FLEX wrote the file). The file must
    name ``solver = FLEX`` and the ``residual_definition`` of this run
    (:func:`_expected_definition`), else UnsupportedLayoutError is raised.
    Its ``eps`` and ``iteration_max`` should be the ones the input gives
    (:func:`_flex_eps`, :func:`_flex_steps`); otherwise it is the file of
    a run of another configuration (a stale file is not deleted by a later
    run that fails, and the input may have been edited after the run).
    With ``strict`` (:func:`read_scf_status`) that raises
    UnsupportedLayoutError, and so does an input ``EPS`` or ``IterationMax``
    that gives no value to compare with (:func:`_flex_eps`,
    :func:`_flex_steps`). Without it (:func:`require_scf_steps`) one
    ``UserWarning``, attributed to the caller of the public reader, names
    each key, the file value and the input value, or why the input value
    cannot be compared, and the file is still read (its ``eps`` then only
    needs to be a number)."""
    path = run.outputs.get("scf_status")
    if path is None or not path.is_file():
        return None
    wrong = []

    def from_input(parse, key):
        # strict: the refusal of read_scf_status; else a warning, and the
        # file is still read
        try:
            return parse(run)
        except UnsupportedLayoutError as exc:
            if strict:
                raise
            wrong.append("[mode.param] {} cannot be compared ({})".format(
                key, exc.message))
            return None

    steps = from_input(_flex_steps, "IterationMax")
    eps = from_input(_flex_eps, "EPS")
    status = _from_status_file(run, path, strict=strict)
    if eps is not None and status.eps != eps:
        wrong.append("eps = {!r}, but [mode.param] EPS = {!r} gives {!r}".format(
            status.eps, run.param("EPS"), eps))
    if steps is not None and status.iteration_max != steps[0]:
        wrong.append("iteration_max = {}, but [mode.param] IterationMax = {}".format(
            status.iteration_max, steps[1]))
    if wrong and not strict:
        warnings.warn(
            "{}: the status file does not match the input {}: {}; it may be from a "
            "run of another configuration, its iterations decide which outputs are "
            "this run's".format(path, run.input_path, "; ".join(wrong)),
            UserWarning, stacklevel=_caller_stacklevel())
    elif wrong:
        raise UnsupportedLayoutError(
            "{}: the status file is not from this input ({}): {}; it was written "
            "by a run of another configuration".format(
                path, run.input_path, "; ".join(wrong)),
            path=path,
            hint="rerun with this input in its own output directory; a run that "
                 "fails does not remove the status file of an earlier run")
    return status


def _caller_stacklevel():
    """The ``stacklevel`` of a warning issued by the caller of this
    function that names the first frame outside ``hwave.results``: the
    call of the public reader in the user's code."""
    package = str(Path(__file__).resolve().parent) + os.sep
    frame = sys._getframe(1)
    level = 1
    while frame is not None:
        name = frame.f_code.co_filename
        try:
            inside = str(Path(name).resolve()).startswith(package)
        except (OSError, ValueError):
            inside = False
        if not inside:
            return level
        frame = frame.f_back
        level += 1
    return level - 1


def _same_residual(a, b):
    """Whether two residuals are the same value: bitwise for finite ones;
    ``None`` (a status file's non-finite residual), NaN and infinity are one
    value, "not finite"."""
    a_finite = a is not None and math.isfinite(a)
    b_finite = b is not None and math.isfinite(b)
    if a_finite and b_finite:
        return a == b
    return a_finite == b_finite


def _from_flex(run):
    """The status of a FLEX run: its status file when present, cross-checked
    with the convergence record of every archive present; else the archives
    (and the configuration) alone."""
    status = _flex_status_file(run)
    if status is None:
        return _from_flex_archives(run)
    meta = dict(status.meta)
    if status.iterations == 0 and not _flex_switches(run):
        # zero steps without flex_hartree_fock and longitudinal_bond_channels:
        # the run wrote the status file only, so no other file is its own
        meta["sources"] = ()
        return dataclasses.replace(status, meta=meta)
    archive = _from_flex_archives(run, config_shortcut=False)
    meta["sources"] = archive.meta["sources"]
    if archive.source_kind == "flex_archive":
        # every file with a convergence record is compared, not only the
        # one the archive status was taken from: a stale file among them
        # (left over from an earlier run) must not pass
        disagree = []
        for path in (Path(p) for p in archive.meta["sources"]):
            rec = _flex_record(path)
            if rec is None or "scf_converged" not in rec:
                continue
            if bool(status.converged) != bool(rec["scf_converged"]):
                disagree.append("converged = {} in {}, scf_converged = {} in {}".format(
                    "true" if status.converged else "false", status.source.name,
                    bool(rec["scf_converged"]), path.name))
            if "scf_iterations" not in rec:
                # the spin-orbital bond archive records scf_converged only
                continue
            if status.iterations != rec["scf_iterations"]:
                disagree.append("iterations = {} in {}, scf_iterations = {} in {}"
                                .format(status.iterations, status.source.name,
                                        rec["scf_iterations"], path.name))
            theirs = _flex_residual(rec, path)
            if not _same_residual(status.residual, theirs):
                disagree.append("residual = {} in {}, {} in {} (the largest of {})"
                                .format("nan" if status.residual is None
                                        else repr(status.residual),
                                        status.source.name, repr(theirs), path.name,
                                        ", ".join(FLEX_RESIDUALS)))
        if disagree:
            raise UnsupportedLayoutError(
                "files from different runs: the status file {} and the convergence "
                "record of the FLEX outputs disagree: {}".format(
                    status.source, "; ".join(disagree)),
                path=status.source,
                hint="the status file or the outputs are left over from an earlier "
                     "run; rerun in an empty output directory")
        for name in ("payload_kind", "map_iteration", "hf_density_error",
                     *FLEX_RESIDUALS, "residual_from"):
            if name in archive.meta:
                meta[name] = archive.meta[name]
    return dataclasses.replace(status, meta=meta)


def _from_flex_archives(run, config_shortcut=True):
    """The status of a FLEX run from the convergence record of its outputs
    (and, with ``config_shortcut``, from a configuration of zero steps
    without flex_hartree_fock and longitudinal_bond_channels)."""
    from hwave.results import _io
    from hwave.results import flex as F
    from hwave.results.provenance import check_same_run, read_provenance
    steps, _shown, active = _flex_steps(run)
    eps = _flex_eps(run)
    common = dict(eps=eps, iteration_max=steps)
    if config_shortcut and not active and steps == 0:
        return ScfStatus(status="not_converged", converged=False, residual=float("nan"),
                         iterations=0, residual_definition=None, source_kind="none",
                         note=FLEX_NO_STEP_NOTE, source=None,
                         meta={"reason": "no_step", "sources": ()}, **common)
    present = [(key, run.outputs[key]) for key in FLEX_STATUS_OUTPUTS
               if key in run.outputs and run.outputs[key].is_file()]
    sources = tuple(str(path) for _, path in present)
    with _current_files_only(present):
        if present:
            F._check_flex_identity(run, [path for _, path in present])
        for key, path in present:
            if key == "longitudinal_bond":
                F._summarize_bond(run, path, legacy=False)
    records = {}
    provs = []
    for key, path in present:
        records[key] = _flex_record(path)
        if key in _PROVENANCE_KIND and "spin_orbital" in _io.member_shapes(path):
            with _io.open_npz(path) as data:
                provs.append(read_provenance(
                    data, path, kind=_PROVENANCE_KIND[key],
                    sidecar_dir=path.parent if key == "longitudinal_bond" else None))
    if provs:
        check_same_run(provs, T=run.param("T"))
    full = [(key, rec) for key, rec in records.items()
            if rec is not None and "scf_iterations" in rec]
    partial = [(key, rec) for key, rec in records.items()
               if rec is not None and "scf_iterations" not in rec]
    nothing = dict(converged=None, residual=None, iterations=None,
                   residual_definition=None, source_kind="none", source=None)
    if not full and not partial:
        if any(path.is_file() for path in run.outputs.values()):
            note = FLEX_UNKNOWN_NOTE
            if active:
                note = FLEX_MISSING_RECORD_NOTE.format(
                    ", ".join(Path(p).name for p in sources) or "only energy")
            return ScfStatus(status="unknown", note=note,
                             meta={"reason": "no_record_in_files", "sources": sources},
                             **nothing, **common)
        return ScfStatus(status="not_run", note=NOT_RUN_NOTE,
                         meta={"reason": "no_output", "sources": sources},
                         **nothing, **common)
    meta = {"reason": "recorded", "sources": sources}
    for name in ("payload_kind", "map_iteration", "hf_density_error"):
        meta[name] = {str(run.outputs[key]): rec[name] for key, rec in records.items()
                      if rec is not None and name in rec}
    first = run.outputs[present[0][0]]
    if not full:
        converged = bool(partial[0][1]["scf_converged"])
        return ScfStatus(
            status="converged" if converged else "not_converged", converged=converged,
            residual=float("nan"), iterations=None,
            residual_definition=FLEX_RESIDUAL_DEFINITION, source_kind="flex_archive",
            note=FLEX_BOND_ONLY_NOTE, source=first, meta=meta, **common)
    final = [(key, rec) for key, rec in full if rec.get("payload_kind") == "final_state"]
    key, rec = (final or full)[0]
    residual = _flex_residual(rec, run.outputs[key])
    for name in FLEX_RESIDUALS:
        meta[name] = float(rec[name])
    meta["residual_from"] = str(run.outputs[key])
    converged = rec["scf_converged"]
    iterations = rec["scf_iterations"]
    return ScfStatus(
        status="converged" if converged else "not_converged", converged=converged,
        residual=residual, iterations=iterations,
        residual_definition=FLEX_RESIDUAL_DEFINITION, source_kind="flex_archive",
        note="from the convergence record of the FLEX outputs: {} steps".format(
            iterations), source=first, meta=meta, **common)
