"""hwave_tsweep -- temperature-continuation post-tool.

Runs FLEX(+Eliashberg) across a descending temperature ladder, chaining each
rung's converged self-energy (sigma_init) and dynamic gap (seed_eigenvector)
into the next.  See docs/.../2026-07-11-hwave-tsweep-continuation.md.
"""
import copy
import gc
import hashlib
import json
import logging
import math
import os
import sys
import zipfile
import zlib

import numpy as np

logger = logging.getLogger("qlms").getChild("tsweep")

MANIFEST_NAME = "tsweep_manifest.json"
# Version 2: the G2 Matsubara tail correction (issue #86) changed the
# resolved physics of a config with no explicit g2_tail key from tail-off
# to tail-on. A version-1 manifest's fingerprint cannot distinguish rungs
# computed either way, so resuming it would silently mix pre- and
# post-correction eigenvalues in one lambda_vs_T.dat ladder; the bump
# invalidates every pre-correction manifest instead.
# Version 3: the #133 Fourier-sign alignment changed the momentum labels
# of every k/q-resolved artifact for non-centrosymmetric models; a
# version-2 manifest's rungs may have been computed with the flipped
# convention, so resuming one would mix q and -q rungs in one ladder.
# Version 4: issue #392 made the seed_eigenvector of a dynamic rung only the
# arnoldi start vector (it used to select the reported eigenpair and skip the
# largest-real re-solve), so a version-3 seeded rung may hold a value the
# current code does not report; resuming one would mix the two in one ladder.
# Version 5: issue #404 changed which dynamic eigenpair is eligible when
# the even-frequency channel is not conserved. An older rung may report
# a combined-parity leader selected solely because of a short listing. This
# holds for every sweep that runs a dynamic solve, in-process pairing included.
_MANIFEST_VERSION = 5
_NON_DYNAMIC_MANIFEST_VERSION = 4
# Version 6 only for dynamic shift-invert eigenvalue runs (#439). Even a
# seeded sweep starts with an unseeded rung whose gap feeds the next one.
# The number is taken: the next change of _MANIFEST_VERSION must skip to 7
# (and raise this one above it), or it would accept these manifests.
_SHIFT_INVERT_MANIFEST_VERSION = 6

# Why each older manifest version cannot be resumed, for the refusal message.
_MANIFEST_VERSION_CHANGES = {
    1: "the G2 Matsubara tail correction (issue #86)",
    2: "the Fourier-sign alignment of momentum labels (issue #133)",
    3: "the seed_eigenvector fix of the dynamic Eliashberg solver (issue "
       "#392: a seeded arnoldi rung now reports the largest real part; the "
       "seed is only the start vector)",
    4: "the dynamic Eliashberg combined-parity selection fix (issue #404)",
    5: "the unseeded dynamic shift-invert channel leader fix (issue #439)",
}


def build_ladder(cont):
    """Resolve the temperature ladder from a [continuation] dict."""
    temps = cont.get("temperatures")
    if temps is not None:
        ladder = [float(t) for t in temps]
    else:
        if not all(k in cont for k in ("T_start", "T_stop", "num")):
            raise ValueError(
                "[continuation] needs either `temperatures` or "
                "`T_start`/`T_stop`/`num` (+ optional `spacing`).")
        t0, t1, n = float(cont["T_start"]), float(cont["T_stop"]), int(cont["num"])
        spacing = cont.get("spacing", "linear")
        if n < 1:
            raise ValueError("[continuation] num must be >= 1.")
        if n == 1:
            ladder = [t0]
        elif spacing == "log":
            lg0, lg1 = math.log(t0), math.log(t1)
            ladder = [math.exp(lg0 + (lg1 - lg0) * i / (n - 1)) for i in range(n)]
        elif spacing == "linear":
            ladder = [t0 + (t1 - t0) * i / (n - 1) for i in range(n)]
        else:
            raise ValueError("spacing must be 'linear' or 'log', got %r" % spacing)
    seed_on = cont.get("warm_start", True) or cont.get("seed_gap", True)
    if seed_on and any(ladder[i] <= ladder[i + 1] for i in range(len(ladder) - 1)):
        logger.warning("temperature ladder does not strictly descend; "
                       "warm-start continuation is most effective on a "
                       "descending ladder.")
    return ladder


def eliashberg_frequency(base):
    from hwave.solver.eliashberg.input_keys import canonicalize_eliashberg_keys
    base = canonicalize_eliashberg_keys(base)
    return str(base.get("eliashberg", {}).get("frequency", "static"))


def in_process_pairing(base):
    """Whether the FLEX step of a rung also solves the dynamic Eliashberg
    equation ([mode.param] longitudinal_bond_pairing), which it does whatever
    [continuation] run_eliashberg and [eliashberg] frequency say."""
    from requests.structures import CaseInsensitiveDict
    param = CaseInsensitiveDict(base.get("mode", {}).get("param", {}))
    value = param.get("longitudinal_bond_pairing", "none")
    return str(value).strip().lower() != "none"


def resolve_sigma_name(base):
    name = base.get("file", {}).get("output", {}).get("sigma", "sigma")
    return name if name.endswith(".npz") else name + ".npz"


def resolve_gap_name(base):
    return "gap_dynamic.npz" if eliashberg_frequency(base) == "dynamic" else "gap.npz"


def rung_dir(output_dir, idx, T):
    return os.path.join(output_dir, "%03d_T%g" % (idx, T))


def _reject_so_bond_sweep(base):
    """Refuse the bond-resolved spin-orbital settings with
    ``run_eliashberg = true``: the outputs of the spin-orbital bond FLEX of
    a rung (its ``green`` and its bond archive) are not handed to
    ``hwave_sc``, which would read one fixed path at every temperature."""
    from requests.structures import CaseInsensitiveDict
    from hwave.solver.backend import strict_bool
    param = CaseInsensitiveDict(base.get("mode", {}).get("param", {}))
    eli = CaseInsensitiveDict(base.get("eliashberg", {}))
    for section, table, key in (("mode.param", param, "longitudinal_bond_channels"),
                                ("eliashberg", eli, "bond_channels")):
        if strict_bool(table.get(key, False), "[%s] %s" % (section, key)):
            raise ValueError(
                "[mode] enable_spin_orbital = true: a temperature sweep with "
                "run_eliashberg = true does not support [%s] %s = true (the "
                "Green function of each rung is not passed to the bond path of "
                "hwave_sc). Set [continuation] run_eliashberg = false and run "
                "hwave_sc on each rung with [eliashberg] bond_green, or with "
                "frequency = \"dynamic\" and chi0q_mode = \"flex\"." % (section, key))


def _check_so_flex_handover(base):
    """Refuse the spin-orbital settings with which ``hwave_sc`` would not use
    the FLEX solution of its own rung, or would not find its archives: each
    rung needs four separate files in its own directory."""
    from requests.structures import CaseInsensitiveDict
    eli = CaseInsensitiveDict(base.get("eliashberg", {}))
    mode = str(eli.get("chi0q_mode", "load")).lower()
    head = ("[mode] enable_spin_orbital = true: a temperature sweep with "
            "run_eliashberg = true ")
    if mode == "load":
        raise ValueError(
            head + "does not support [eliashberg] chi0q_mode = \"load\" (the "
            "default): it combines the chi0q of a rung with the bare Green "
            "function, not the dressed one. Set chi0q_mode = \"flex\".")
    if mode != "flex":
        logger.warning("[eliashberg] chi0q_mode = %r: the Eliashberg step of every "
                       "rung recomputes the bare chi0q and Green function and does "
                       "not use the FLEX solution; set chi0q_mode = \"flex\" to "
                       "use it.", mode)
        return
    # the FLEX step looks these keys up exactly as they are written here
    out = base.get("file", {}).get("output", {})
    owner = {}
    for key in ("chiq", "chi0q", "green", "sigma"):
        name = out.get(key)
        if not name:
            raise ValueError(head + "and chi0q_mode = \"flex\" reads the %s archive of "
                             "each rung; set [file.output] %s (in lower case)." % (key, key))
        written = name if str(name).endswith(".npz") else "%s.npz" % name
        read = eli.get("flex_" + key, key + ".npz")
        if os.path.normpath(str(read)) != os.path.normpath(written):
            raise ValueError(
                head + "reads the %s archive of each rung as [eliashberg] flex_%s = %r, "
                "but the FLEX step writes %r ([file.output] %s); make the two names "
                "agree." % (key, key, read, written, key))
        # relative to the directory of the rung; an absolute name replaces it
        written = os.path.normpath(written)
        if os.path.isabs(written) or written.split(os.sep)[0] == os.pardir:
            raise ValueError(
                head + "keeps the archives of each rung in its own directory, but "
                "[file.output] %s = %r lies outside it, where the rungs would "
                "overwrite each other's file; give a name relative to the directory "
                "of the rung." % (key, name))
        # the name as FLEX opens it: "sub/../x" needs the directory "sub" too
        if set(os.path.dirname(str(name)).split(os.sep)) - {"", os.curdir}:
            raise ValueError(
                head + "cannot write [file.output] %s = %r: the FLEX step does not "
                "create the subdirectory. Give a file name without a directory."
                % (key, name))
        if written in owner:
            raise ValueError(
                head + "needs separate files, but [file.output] %s and %s both name %r."
                % (owner[written], key, written))
        owner[written] = key


def _check_flex_handover(base, rung_outs):
    """Check what the pairing step will read *before* changing a sweep.

    An archive under a default input name may be left over from an earlier
    sweep. Only an explicitly named input can select a staged file.
    """
    from hwave.solver.base import ParamDict, npz_path
    from hwave.solver.eliashberg.config import _bond_bool_option, _resolve_spin_orbital_flag
    from hwave.solver.eliashberg.io import _resolve_flex_paths

    eli = base["eliashberg"]       # run() has canonicalized the keys
    mode = eli.get("chi0q_mode", "load")
    dynamic = eliashberg_frequency(base) == "dynamic"
    bond = _bond_bool_option(eli, "bond_channels")
    if mode != "flex" and (mode != "load" or dynamic or bond):
        return

    param = ParamDict(base["mode"]["param"])
    if param.get("IterationMax", 100) == 0:
        raise ValueError(
            "A sweep with run_eliashberg = true and chi0q_mode = %r needs "
            "susceptibilities from the FLEX step of each rung. IterationMax = 0 "
            "writes none. Set [mode.param] IterationMax >= 1 or "
            "[continuation] run_eliashberg = false." % mode)
    if _resolve_spin_orbital_flag(base):
        return                     # separate archives, checked by _check_so_flex_handover

    out = base.get("file", {}).get("output", {})
    if mode == "load":
        if not out.get("chi0q"):
            raise ValueError(
                'A static sweep with chi0q_mode = "load" (the default) reads '
                'chi0q from the output of each rung. Set [file.output] chi0q '
                '= "chi0q" (in lower case) so FLEX writes it.')
        return

    # make_rung_dicts sets path_to_flex_output to the directory of this
    # rung. Ask the reader for names relative to that directory.
    chi_s, chi_c, green = _resolve_flex_paths({
        "eliashberg": eli, "file": {"input": {"path_to_flex_output": ""}}})

    def check(key, read, output_key, *names, optional=False):
        written = [npz_path(name) for name in names if isinstance(name, str)]
        for rout in rung_outs:
            path = os.path.join(rout, read)
            if any(os.path.realpath(path) == os.path.realpath(os.path.join(rout, name))
                   for name in written):
                continue
            if key in eli and os.path.isfile(path):
                continue           # explicitly staged, including absolute paths
            if optional and not os.path.exists(path):
                continue           # static solver falls back to the bare Green function
            raise ValueError(
                "The pairing step reads [eliashberg] %s = %r in '%s', but "
                "the FLEX step does not write it. Set [file.output] %s "
                "(in lower case) and match the two names, or explicitly "
                "select a staged file for each rung." % (key, read, rout, output_key))

    if bond:
        # Dynamic bond pairing uses the full bond archive instead of chi_s/c.
        from hwave.solver.flex import FLEX
        full = (param.get("longitudinal_bond_channels", False)
                and FLEX._parse_phase_b_keys(base["mode"])["longitudinal_bond_output_full"])
        check("flex_bond_archive", eli.get("flex_bond_archive", "longitudinal_bond.npz"),
              "longitudinal_bond", out.get("longitudinal_bond", "longitudinal_bond") if full else None)
    else:
        # Both channels are also in the optional combined archive.
        check("flex_chi_s", chi_s, "chiq_s", out.get("chiq_s", "chiq_s"), out.get("chiq"))
        check("flex_chi_c", chi_c, "chiq_c", out.get("chiq_c", "chiq_c"), out.get("chiq"))
    check("flex_green", green, "green", out.get("green"), optional=not dynamic)


def preflight(base, cont):
    from hwave.solver.eliashberg.config import canonicalize_shape_keys
    from hwave.solver.eliashberg.input_keys import (
        SOLVER_MODES, canonicalize_eliashberg_keys, read_max_iter, read_num_eigenvalues)
    # CellShape / SubShape and the [eliashberg] keys are case-insensitive, as
    # in hwave_sc
    base = canonicalize_eliashberg_keys(canonicalize_shape_keys(base))
    param = base.get("mode", {}).get("param", {})
    for field in ("CellShape", "Nmat"):
        if field not in param:
            raise ValueError("[mode.param] missing required field %r." % field)
    has_filling, has_ncond = "filling" in param, "Ncond" in param
    if has_filling == has_ncond:
        raise ValueError(
            "[mode.param] must set exactly one of `filling`/`Ncond`.")
    if cont.get("run_eliashberg", True) or in_process_pairing(base):
        read_max_iter(base.get("eliashberg"))
        read_num_eigenvalues(base.get("eliashberg"))
    if in_process_pairing(base):
        # read in any case by the pairing step of FLEX
        smode = base.get("eliashberg", {}).get("solver_mode", SOLVER_MODES[0])
        if str(smode).lower() not in SOLVER_MODES:
            raise ValueError("[eliashberg] solver_mode must be one of %s, got %r"
                             % (", ".join(map(repr, SOLVER_MODES)), smode))
    if cont.get("run_eliashberg", True):
        if "eliashberg" not in base:
            raise ValueError(
                "run_eliashberg=true but the base config has no [eliashberg] "
                "section; add [eliashberg] or set "
                "[continuation] run_eliashberg = false.")
        # The per-rung summary reports the parity-selected leading eigenpair
        # (Re/Im/parity), which sc.py writes to eigenvalue.dat only in the
        # "# Eigenvalue analysis" block -- present only for solver_mode
        # "eigenvalue"/"both".  The opt-in "iteration" writes a bare leading
        # value with no parity/Im and no index-0 row, which parse_leading_eig
        # cannot read.  Require an eigenvalue-analysis mode up front rather than
        # failing on rung 0.
        from hwave.sc import DEFAULT_SOLVER_MODE
        smode = str(base["eliashberg"].get("solver_mode", DEFAULT_SOLVER_MODE))
        if smode not in ("eigenvalue", "both"):
            raise ValueError(
                "[eliashberg] solver_mode = %r cannot drive a temperature "
                "sweep: hwave_tsweep reads the parity-selected leading "
                "eigenpair from the eigenvalue-analysis block, which is only "
                "written for solver_mode 'eigenvalue' or 'both'. Set "
                "[eliashberg] solver_mode = \"eigenvalue\"." % smode)
        # hwave_sc meets these settings only after the FLEX step of the rung.
        from hwave.solver.eliashberg.config import _eliashberg_frequency
        if _eliashberg_frequency(base) == "dynamic":
            from hwave.solver.threaded import validate_fft_workers
            validate_fft_workers(base["eliashberg"].get("fft_workers", 1),
                                 "[eliashberg] fft_workers")
        elif has_ncond:
            raise ValueError(
                "[mode.param] Ncond: the static solver of hwave_sc needs filling; "
                "a sweep with run_eliashberg = true and frequency = \"static\" does "
                "not support Ncond.")
    from hwave.solver.eliashberg.config import _resolve_spin_orbital_flag
    spin_orbital = _resolve_spin_orbital_flag(base)
    if spin_orbital and cont.get("run_eliashberg", True):
        # The spin-orbital solver's refusals that need no file (#284): fail
        # here rather than after every expensive FLEX rung has run (with
        # keep_going, ALL rungs would run before ALL rejections).
        from hwave.solver.so_pairing import check_so_config
        check_so_config(base)
        _reject_so_bond_sweep(base)
        if has_ncond:
            raise ValueError(
                "[mode] enable_spin_orbital = true: hwave_sc needs [mode.param] "
                "filling; a sweep with run_eliashberg = true does not support Ncond.")
        _check_so_flex_handover(base)
    # A spin-orbital sweep runs every FLEX rung from the bare state: the
    # spin-orbital FLEX accepts no sigma_init seed (#83), so the warm start
    # that chains each rung's self-energy into the next would refuse rung 1
    # after rung 0 has run. Fail here instead, naming the setting. The gap
    # seed of the dynamic solver is chained as in any other sweep.
    if spin_orbital and cont.get("warm_start", True):
        raise ValueError(
            "[mode] enable_spin_orbital = true: the spin-orbital FLEX accepts no "
            "sigma_init seed, so a temperature sweep cannot warm-start one rung from "
            "the previous one; set [continuation] warm_start = false.")


def _check_sweep_output_names(base, rung_outs, run_eliashberg, warm_start, shared):
    """Refuse output names that would make one file of the sweep overwrite
    another: two files of the FLEX step of a rung, a file of its FLEX step and
    one of hwave_sc (checked as in hwave_sc itself,
    :func:`~hwave.solver.eliashberg.output.check_sc_output_names`), files of
    different rungs (an absolute name), or any of them and the files of the
    whole sweep, ``shared`` (``[(label, path)]``). The output directory of a
    rung replaces ``path_to_output``."""
    from hwave.solver.base import (_same_file_key, check_distinct_outputs, npz_path,
                                   scf_status_file_name)
    from hwave.solver.eliashberg.config import _resolve_spin_orbital_flag
    from hwave.solver.eliashberg.output import check_sc_output_names
    from hwave.solver.eliashberg.so_solve import _so_gap_npz_name
    from hwave.solver.base import ParamDict
    from hwave.solver.flex import FLEX
    spin_orbital = _resolve_spin_orbital_flag(base)
    # Use the solver's parser and artifact names for the optional bond files.
    # They also belong to the sweep: a locally distinct file can overwrite
    # another temperature's output or the summary/manifest outside its rung.
    param = ParamDict(base.get("mode", {}).get("param", {}) or {})
    bond_labels = set()
    if param.get("longitudinal_bond_channels", False):
        parsed = FLEX._parse_phase_b_keys(base["mode"])
        if param.get("IterationMax", 100) > 0:
            if parsed["longitudinal_bond_output_full"]:
                bond_labels.add("[file.output] longitudinal_bond")
                if not spin_orbital and parsed["longitudinal_bond_output_layout"] == "sidecar":
                    bond_labels.update("[file.output] longitudinal_bond ({})".format(member)
                                       for member in ("chi_s_w", "chi_c_w"))
            pairing = parsed["longitudinal_bond_pairing"]
            if pairing != "none":
                bond_labels.update("[file.output] {}_bond_{}".format(kind, channel)
                                   for channel in pairing
                                   for kind in ("eliashberg", "eigenvalue", "gap"))
    flex_out = dict(base.get("file", {}).get("output", {}))
    flex_out["scf_status"] = scf_status_file_name(flex_out)
    if warm_start and not flex_out.get("sigma"):
        flex_out["sigma"] = "sigma"           # the name run() gives it
    for key in ("chiq_s", "chiq_c"):
        if spin_orbital:
            flex_out.pop(key, None)           # not written
        else:
            flex_out.setdefault(key, key)     # written also when the key is absent
    names, gap_npz = {}, None
    if run_eliashberg:
        eli = base["eliashberg"]
        names = {"output_gap": eli.get("output_gap", "gap.dat"),
                 "output_eigenvalue": eli.get("output_eigenvalue", "eigenvalue.dat")}
        if eliashberg_frequency(base) == "dynamic":
            gap_npz = "gap_dynamic.npz"
        elif spin_orbital:
            gap_npz = _so_gap_npz_name(names["output_gap"])
    files = list(shared)
    for rung_out in rung_outs:
        if run_eliashberg:
            check_sc_output_names(rung_out, *names.values(), gap_npz)
        written = {}
        files.extend((label, path) for label, path in FLEX._output_artifacts(
            dict(flex_out, path_to_output=rung_out)) if label in bond_labels)
        for key in ("chiq", "chiq_s", "chiq_c", "chi0q", "green", "sigma", "energy",
                    "scf_status"):
            name = flex_out.get(key)
            text = key in ("energy", "scf_status")
            if not isinstance(name, str) or (text and not name):
                continue           # not written, or refused by the FLEX step
            path = os.path.join(rung_out, name)
            path = path if text else npz_path(path)
            written[_same_file_key(path)] = (key, "file" if text else "archive")
            files.append(("[file.output] " + key, path))
        fixed = (None if gap_npz is None else
                 written.get(_same_file_key(os.path.join(rung_out, gap_npz))))
        if fixed is not None:
            raise ValueError(
                "[file.output] %s = %r: hwave_sc would overwrite this %s of the "
                "FLEX step in '%s' with its gap archive %s; choose a different name."
                % (fixed[0], flex_out[fixed[0]], fixed[1], rung_out, gap_npz))
        for key, name in names.items():
            path = os.path.join(rung_out, name)
            found = written.get(_same_file_key(path))
            if found is not None:
                raise ValueError(
                    "[eliashberg] %s = %r would overwrite the %s %s of the FLEX "
                    "step ([file.output] %s) in '%s'; choose a different name."
                    % (key, name, *found, found[0], rung_out))
            files.append(("[eliashberg] " + key, path))
        if gap_npz is not None:
            files.append(("the gap archive", os.path.join(rung_out, gap_npz)))
    check_distinct_outputs(
        files, "choose different names, without a directory for the files of the "
        "temperatures")


def make_rung_dicts(base, T, rung_out, run_eliashberg,
                    sigma_init=None, seed_gap=None):
    from hwave.solver.eliashberg.input_keys import canonicalize_eliashberg_keys
    canon = copy.deepcopy(canonicalize_eliashberg_keys(base))
    canon.pop("continuation", None)
    canon.setdefault("file", {}).setdefault("input", {})
    canon["file"].setdefault("output", {})
    # FLEX reads sigma_init case-insensitively. The sweep owns this seed
    # (it is deliberately absent from the resume fingerprint).
    fin = canon["file"]["input"]
    for key in list(fin):
        if key.lower() == "sigma_init":
            del fin[key]
    if "eliashberg" in canon:
        canon["eliashberg"].pop("seed_eigenvector", None)
    canon["mode"]["param"]["T"] = T
    canon["file"]["output"]["path_to_output"] = rung_out
    if run_eliashberg:
        canon["file"]["input"]["path_to_flex_output"] = rung_out

    flex = copy.deepcopy(canon)
    if sigma_init is not None:
        flex["file"]["input"]["sigma_init"] = sigma_init

    eli = None
    if run_eliashberg:
        eli = copy.deepcopy(canon)
        if seed_gap is not None:
            eli["eliashberg"]["seed_eigenvector"] = seed_gap
    return flex, eli


# Selection fields of a summary row (issue #399). UNKNOWN: the eigenvalue file
# was read but does not record the field (a static file, or a dynamic file
# written before the field existed); NO_EIGENVALUE: the row has no eigenvalue
# (FLEX-only sweep, a failed rung, a dry run).
SELECTION_UNKNOWN = "unknown"
SELECTION_NO_EIGENVALUE = "-"


class LeadingEig(tuple):
    """``(Re, Im, match)`` of a reported leading eigenpair, carrying the
    selection recorded in its eigenvalue file as attributes:

    ``sector_selection``
        ``channel``, ``combined_parity`` or ``none`` (the dynamic file's
        ``# sector_selection=`` line), else ``"unknown"``;
    ``eigenvalue_selection``
        the criterion of the ``# eigenvalue_selection:`` line (``LR``,
        ``LR_retry``, ``LR_projected``, ``LM``, ``shift-invert``, ...),
        else ``"unknown"``;
    ``seed_branch``
        1 when the file carries the seed-tracked-branch note of a seeded
        shift-invert run (``SEED_BRANCH_NOTE``), 0 when it records an
        ``eigenvalue_selection`` but no such note, -1 when it records
        neither (undetermined);
    ``rpa_past_pole``
        1 when the file's header records ``rpa_past_pole = true`` (the run
        is past the static RPA pole, issue #397), 0 when it records
        ``false``, else -1: the writers add the key only past the pole, so a
        file without it may be below the pole or predate the check.

    It unpacks and compares as the historical 3-tuple."""

    def __new__(cls, re, im, match, sector_selection=SELECTION_UNKNOWN,
                eigenvalue_selection=SELECTION_UNKNOWN, seed_branch=-1,
                rpa_past_pole=-1):
        self = super().__new__(cls, (re, im, match))
        self.sector_selection = sector_selection
        self.eigenvalue_selection = eigenvalue_selection
        self.seed_branch = seed_branch
        self.rpa_past_pole = rpa_past_pole
        return self

    def __reduce__(self):
        # all seven constructor arguments, so pickle (every protocol),
        # copy.copy and copy.deepcopy rebuild the attributes too
        return (type(self), tuple(self) + (self.sector_selection,
                                           self.eigenvalue_selection,
                                           self.seed_branch,
                                           self.rpa_past_pole))


#: the static RPA pole flag of the FLEX archives and the eigenvalue files
#: (issues #345, #397), written only past the pole
_POLE_KEY = "rpa_past_pole"


def _header_token(value):
    """One whitespace-free summary token for a header value."""
    token = "_".join(str(value).split())
    return token if token else SELECTION_UNKNOWN


def parse_leading_eig(path):
    """``(Re, Im, match)`` of the reported leading eigenpair of an eigenvalue
    file: the ``# leading_eigenvalue = <Re> <Im>`` line of the static solver
    when present (``match`` 1), else the index-0 row of the table (dynamic
    files and files written before that line existed).

    The returned :class:`LeadingEig` also carries the ``sector_selection``,
    ``eigenvalue_selection`` and ``seed_branch`` recorded in the file's
    header (issue #399; ``"unknown"`` / -1 when the file does not record
    them) and its static RPA pole flag ``rpa_past_pole`` (1 for a
    ``# rpa_past_pole`` line set to ``true``, 0 for ``false``, -1 when the
    header has no such line). A ``match`` of 1 with
    ``sector_selection = combined_parity`` identifies the wider sector.
    An even-frequency channel match requires ``sector_selection = channel``.

    Raises ``ValueError`` when the file records ``eigen_converged = false`` or
    the leading eigenpair is not finite: such a rung has no eigenvalue, and
    its gap (a placeholder) must not seed the next rung."""
    from hwave.solver.eliashberg.dynamic import SEED_BRANCH_NOTE
    if not os.path.exists(path):
        raise ValueError("eigenvalue file not found: %s" % path)
    leading = None
    sector = eig_sel = None
    seed_note = False
    past_pole = -1
    for line in open(path, encoding="utf-8"):
        s = line.strip()
        if s.startswith("#"):
            body = s.lstrip("#").strip()
            if body == SEED_BRANCH_NOTE:
                seed_note = True
            # the static RPA pole flag: '# rpa_past_pole = true' (static
            # writer) or '# rpa_past_pole=true' (dynamic writer)
            if body.startswith(_POLE_KEY):
                rest = body[len(_POLE_KEY):]
                if rest[:1] in ("=", ":", " "):
                    value = rest.strip(" =:").lower()
                    past_pole = (1 if value == "true"
                                 else 0 if value == "false" else past_pole)
            for key in ("sector_selection", "eigenvalue_selection"):
                if body.startswith(key):
                    rest = body[len(key):]
                    if rest[:1] in ("=", ":", " "):
                        value = rest.strip(" =:")
                        if key == "sector_selection":
                            sector = _header_token(value)
                        else:
                            eig_sel = _header_token(value)
        if s.startswith("#") and "leading_eigenvalue" in s:
            # the static solver's machine-readable reported leader (it is
            # also row 0 of the table); preferred over the table
            parts = s.split("leading_eigenvalue", 1)[1].strip(" =").split()
            if len(parts) >= 2:
                leading = (float(parts[0]), float(parts[1]))
        if s.startswith("#") and "eigen_converged" in s:
            flag = s.split("eigen_converged", 1)[1].strip(" =").split()
            if flag and flag[0].lower() == "false":
                raise ValueError("%s records eigen_converged = false: the "
                                 "eigen-solver did not converge or no "
                                 "computed state belongs to the channel (in "
                                 "that case increase num_eigenvalues)"
                                 % path)
        if not s or s.startswith("#"):
            continue
        cols = s.split()
        try:
            idx = int(cols[0])
        except (ValueError, IndexError):
            continue
        if idx != 0:
            continue
        if len(cols) < 3:
            raise ValueError("incomplete index-0 eigenvalue row in %s" % path)
        re, im = float(cols[1]), float(cols[2])
        match = int(cols[4]) if len(cols) >= 5 else -1
        if leading is not None:
            re, im, match = leading[0], leading[1], 1
        if not (math.isfinite(re) and math.isfinite(im)):
            raise ValueError("the leading eigenpair in %s is not finite "
                             "(%r, %r)" % (path, re, im))
        # the header precedes the table in every writer, so it is complete
        # once the index-0 row is reached
        seed_branch = 1 if seed_note else (0 if eig_sel is not None else -1)
        return LeadingEig(re, im, match,
                          sector if sector is not None else SELECTION_UNKNOWN,
                          eig_sel if eig_sel is not None else SELECTION_UNKNOWN,
                          seed_branch, past_pole)
    raise ValueError("no leading (index 0) eigenpair row in %s" % path)


# Columns 10-12 (issue #399) and column 13 (rpa_past_pole) are appended after
# the nine historical ones, so position-based readers of those are
# unaffected; a summary written before them has nine or twelve columns and is
# still read (read_summary_rows).
_SUMMARY_HEADER = (
    "# idx  T  status  error_stage  Re_lambda  Im_lambda  "
    "parity_match  flex_converged  flex_iter  "
    "sector_selection  eigenvalue_selection  seed_branch  rpa_past_pole\n"
    "# This header spans several '#' lines: skip every '#' line, not a "
    "fixed number of lines.\n"
    "# sector_selection: channel | combined_parity | none from the rung's "
    "eigenvalue file; parity_match = 1 with combined_parity is the "
    "combined sector of a historical eigenvalue listing.\n"
    "# eigenvalue_selection: the criterion recorded in the eigenvalue file "
    "(LR_projected, LM, LR, LR_retry, shift-invert, ...).\n"
    "# For these two string columns: unknown = the eigenvalue file does not "
    "record it (static runs, older files, older summaries); - = the row has "
    "no eigenvalue.\n"
    "# seed_branch: 1 = a seeded shift-invert run reported the seed-tracked "
    "branch (not necessarily the largest real part), 0 = not, "
    "-1 = undetermined or no eigenvalue.\n"
    "# rpa_past_pole: 1 = the rung's FLEX run or its eigenvalue file flags "
    "a state past the static RPA pole (do not use its lambda), 0 = the "
    "FLEX check ran and every channel is below the pole, and the eigenvalue "
    "file does not flag it, -1 = unknown (the check could not run, no FLEX "
    "result, or a resumed rung whose files carry no flag).\n")
_SUMMARY_NCOL_LEGACY = 9
_SUMMARY_NCOL_SELECTION = 12
_SUMMARY_NCOL = 13


def _atomic_write_text(path, text):
    """Write ``text`` to ``path`` atomically: a partially written summary or
    manifest must never be observable (a killed process leaves either the old
    file or the fully new one, never a truncated checkpoint). os.replace is
    atomic within a filesystem, and the temp file is co-located with the
    target so it always is. The temp name carries the pid so two processes
    writing the same directory cannot clobber each other's staging file, and
    the parent directory is fsynced after the rename so the rename itself is
    durable across a machine/filesystem crash (not just a process kill)."""
    directory = os.path.dirname(path) or "."
    tmp = "%s.tmp.%d" % (path, os.getpid())
    with open(tmp, "w", encoding="utf-8") as fw:
        fw.write(text)
        fw.flush()
        os.fsync(fw.fileno())
    os.replace(tmp, path)
    try:
        dfd = os.open(directory, os.O_DIRECTORY)
        try:
            os.fsync(dfd)
        finally:
            os.close(dfd)
    except (OSError, AttributeError):
        pass                                    # best-effort (e.g. non-POSIX)


def write_summary(path, rows):
    lines = [_SUMMARY_HEADER]
    for r in rows:
        lines.append("%d %.12g %s %s %.6f %.6f %d %d %d %s %s %d %d\n" % (
            r["idx"], r["T"], r["status"], r["error_stage"],
            r["re"], r["im"], r["match"],
            r["flex_converged"], r["flex_iter"],
            r.get("sector_selection", SELECTION_NO_EIGENVALUE),
            r.get("eigenvalue_selection", SELECTION_NO_EIGENVALUE),
            r.get("seed_branch", -1), r.get("rpa_past_pole", -1)))
    _atomic_write_text(path, "".join(lines))


def _summary_schema(lines):
    """The column count whose 13th column is the flag (``_SUMMARY_NCOL``)
    or ``_SUMMARY_NCOL_SELECTION``, decided once for the whole file before
    any row is read: the 13-column schema only when the file has a
    column-name line (``# idx ...``), every such line is the same, and it
    names ``rpa_past_pole`` as exactly its 13th column. A file without one,
    or with conflicting ones, may carry a downstream field in column 13,
    so its flag is not trusted (-1, which a resume back-fills)."""
    headers = set()
    for line in lines:
        s = line.strip()
        if s.startswith("#"):
            names = s.lstrip("#").split()
            if names[:1] == ["idx"]:
                headers.add(tuple(names))
    if len(headers) == 1:
        names = next(iter(headers))
        if len(names) > 12 and names[12] == _POLE_KEY:
            return _SUMMARY_NCOL
    return _SUMMARY_NCOL_SELECTION


def read_summary_rows(path):
    """Parse a summary file back into row dicts (inverse of write_summary).

    Returns only the clean, contiguous prefix starting at idx 0: the FIRST
    malformed/short line, or a row whose index is not the next expected one
    (a duplicate or out-of-order index), TRUNCATES the result. A damaged
    checkpoint must shorten the reusable prefix, never be silently patched over
    with last-row-wins semantics that could resurrect a stale/incompatible
    rung.

    A row of 9-11 columns (a summary written before the selection columns
    of issue #399, possibly with trailing downstream fields) is read as the
    historical nine, with ``sector_selection`` and ``eigenvalue_selection``
    ``"unknown"`` and ``seed_branch`` -1; a row of 12 columns is read with
    ``rpa_past_pole`` -1 (unknown); a row of 13 or more columns is read from
    its first 13 when the file's column-name header line (``# idx ...``)
    names ``rpa_past_pole`` as its 13th column. The schema is decided once
    for the whole file (:func:`_summary_schema`): a summary without such a
    line, with conflicting ones, or naming the flag elsewhere may carry a
    downstream field in column 13, which is then ignored
    (``rpa_past_pole`` -1). Trailing fields are ignored, as before."""
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path, encoding="utf-8") as f:
        lines = f.read().splitlines()
    ncol = _summary_schema(lines)
    expected = 0
    for line in lines:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        c = s.split()
        if len(c) < _SUMMARY_NCOL_LEGACY:
            break
        try:
            row = dict(
                idx=int(c[0]), T=float(c[1]), status=c[2], error_stage=c[3],
                re=float(c[4]), im=float(c[5]), match=int(c[6]),
                flex_converged=int(c[7]), flex_iter=int(c[8]))
            if len(c) >= _SUMMARY_NCOL_SELECTION:
                row.update(sector_selection=c[9], eigenvalue_selection=c[10],
                           seed_branch=int(c[11]))
            else:
                row.update(sector_selection=SELECTION_UNKNOWN,
                           eigenvalue_selection=SELECTION_UNKNOWN,
                           seed_branch=-1)
            row["rpa_past_pole"] = -1
            if len(c) >= _SUMMARY_NCOL and ncol >= _SUMMARY_NCOL:
                flag = int(c[12])
                if flag not in (-1, 0, 1):
                    raise ValueError("rpa_past_pole = %r" % c[12])
                row["rpa_past_pole"] = flag
        except ValueError:
            break
        if row["idx"] != expected:              # duplicate / out-of-order
            break
        rows.append(row)
        expected += 1
    return rows


# Every interaction input the k-space reader accepts (QLMSkInput.valid_namelist:
# the combined ``Coulomb`` and the external field ``Extern`` are easy to miss).
# Changing any of their filenames OR contents must invalidate a resume.
_INTERACTION_KEYS = ("Geometry", "Transfer", "Coulomb", "CoulombIntra",
                     "CoulombInter", "Hund", "Exchange", "Ising", "PairLift",
                     "PairHop", "Extern", "Interall", "Initial")

# Eliashberg keys that vary per rung or are purely operational (output paths,
# the continuation seed) and therefore must NOT enter the physics fingerprint.
_ELI_OPERATIONAL_KEYS = ("seed_eigenvector", "output_eigenvalue", "output_gap",
                         "path_to_flex_output")


def _file_digest(path):
    """SHA-256 of a file's bytes, or a stable sentinel if it cannot be read.
    Used so editing an interaction file in place invalidates a resume."""
    try:
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(65536), b""):
                h.update(chunk)
        return h.hexdigest()
    except OSError:
        return "unreadable:" + os.path.basename(str(path))


def _sweep_inputs(fin, base_dir):
    """Resolve the two independent input directories for both the manifest
    and the solvers. An omitted directory means the base TOML's directory,
    even when the process was started somewhere else."""
    from hwave.solver.rpa import _case_insensitive_file_input
    # qlms.run inserts a literal path_to_input if missing, so use that
    # spelling here even for mixed-case input. Keep interaction keys as
    # written: the k-space reader already canonicalizes that whole table.
    checked = _case_insensitive_file_input(
        fin, ("path_to_input", "trans_mod", "green_init", "sigma_init"))
    fin = {k: v for k, v in fin.items() if k.lower() != "path_to_input"}
    fin["path_to_input"] = _abspath(base_dir, checked.get("path_to_input", "."))
    if "interaction" in fin:
        inter = fin["interaction"] = dict(fin["interaction"])
        key = next((k for k in inter if k.lower() == "path_to_input"), "path_to_input")
        inter[key] = _abspath(base_dir, inter.get(key, "."))
    return fin


def config_fingerprint(base, run_eli, base_dir="."):
    """A stable hash of the shape/physics-relevant configuration (everything
    that must NOT change between the original sweep and a resume, except the
    per-rung temperature). File existence alone does not prove a rung is
    reusable -- a resume against a differently-shaped/parameterised config must
    fail fast rather than mix incompatible results.

    The fingerprint covers the FULL ``[mode.param]`` (minus the per-rung ``T``),
    the FULL ``[eliashberg]`` block (minus per-rung/operational keys), the
    continuation seeding flags, the requested FLEX scheme, and the names
    and contents of the interaction and mean-field files. An in-place edit
    of a Geometry/Transfer/Coulomb/... file also invalidates the resume.

    The known ``[eliashberg]`` keys enter in their lower-case spelling. A
    sweep recorded by a version that hashed them as written has another
    fingerprint if one of them was in another case, and is refused on resume
    (``hwave_sc`` ignored such a key outside spin-orbital mode, so its rungs
    need not match a run that reads it).

    ``[mode] enable_spin_orbital`` enters only when true. Even the default
    FLEX scheme enters explicitly, since older fingerprints were shared by
    distinct schemes."""
    from hwave.solver.eliashberg.config import (
        _resolve_spin_orbital_flag, canonicalize_shape_keys)
    from hwave.solver.eliashberg.input_keys import canonicalize_eliashberg_keys
    # case-independent, refuses duplicates
    base = canonicalize_eliashberg_keys(canonicalize_shape_keys(base))
    param = dict(base.get("mode", {}).get("param", {}))
    param.pop("T", None)                       # per-rung; excluded
    # flex_pair_space (#394): the default "auto" written out fingerprints
    # like the omitted key, so a sweep resumed with the default spelled out
    # (or spelled in another case) is not refused; "full" stays distinct.
    for k in [k for k in param if str(k).lower() == "flex_pair_space"]:
        v = param[k]
        if isinstance(v, str) and v.strip().lower() == "auto":
            param.pop(k)
    # flex_hf_double_counting: the default "none" written out fingerprints
    # like the omitted key; a non-string value is kept and reaches the
    # solver's own refusal.
    for k in [k for k in param if str(k).lower() == "flex_hf_double_counting"]:
        v = param[k]
        if isinstance(v, str) and v.strip().lower() == "none":
            param.pop(k)
    # The raw g2_tail key is EXCLUDED from the hashed mapping: equivalent
    # spellings (omitted / true / "on" / differently-cased) must fingerprint
    # identically, so only the canonical resolved boolean below enters.
    eli = {k: v for k, v in base.get("eliashberg", {}).items()
           if k not in _ELI_OPERATIONAL_KEYS and k.lower() != "g2_tail"}
    cont = base.get("continuation", {})
    fin = _sweep_inputs(base.get("file", {}).get("input", {}), base_dir)
    # CaseInsensitiveDict (third surfacing of this defect class): a
    # lowercase 'coulombinter' key EXECUTES correctly but a case-sensitive
    # lookup here omitted it from the fingerprint -- the resume would then
    # silently reuse results computed with a DIFFERENT interaction file.
    from requests.structures import CaseInsensitiveDict
    from hwave.qlmsio.keys import canonicalize_interaction_keys
    inter = CaseInsensitiveDict(canonicalize_interaction_keys(fin.get("interaction", {})))
    ipath = inter.get("path_to_input", base_dir)
    digests = {}
    for key in _INTERACTION_KEYS:
        fn = inter.get(key)
        if fn:
            digests[key] = _file_digest(os.path.join(ipath, fn))
    # The RESOLVED tail switch, not just the raw [eliashberg] dict: with the
    # key omitted the dict is identical across package versions while the
    # physics default is not, so any future default flip must change the
    # fingerprint through this entry (the current flip is covered by the
    # _MANIFEST_VERSION bump). Resolution shares sc.py's strict parser, so
    # an invalid value fails here exactly as the run itself would -- but
    # only when the STATIC Eliashberg solver actually runs: a FLEX-only or
    # dynamic-frequency sweep must not fail on a switch it never consumes
    # (None marks those states and still fingerprints distinctly from
    # True/False).
    if run_eli and eliashberg_frequency(base) != "dynamic":
        from hwave.solver.eliashberg.config import _coerce_g2_tail
        g2_tail_resolved = _coerce_g2_tail(
            CaseInsensitiveDict(base.get("eliashberg", {})).get(
                "g2_tail", True))
    else:
        g2_tail_resolved = None
    src = {
        "mode": base.get("mode", {}).get("mode"),
        "param": param,                        # full mode.param minus T
        "eliashberg": eli,                     # full eliashberg minus operational
        "g2_tail_resolved": g2_tail_resolved,
        "run_eliashberg": bool(run_eli),
        "warm_start": cont.get("warm_start", True),
        "seed_gap": cont.get("seed_gap", True),
        # names identify the files; digests catch in-place content edits.
        "interaction_files": {k: inter.get(k) for k in _INTERACTION_KEYS},
        "interaction_digests": digests,
    }
    if src["mode"] == "FLEX":
        from hwave.solver.rpa import canonical_scheme_name
        # Include even the default: a pre-fix manifest without this field
        # might hold a reduced or general solution, not necessarily auto.
        src["calc_scheme"] = canonical_scheme_name(base["mode"].get("calc_scheme", "auto"))
        # These are inputs to FLEX at every temperature. The per-rung
        # sigma_init, in contrast, is supplied by the sweep itself.
        inputs = CaseInsensitiveDict(fin)
        src["mean_field_files"] = {}
        for key in ("trans_mod", "green_init"):
            if key in inputs:
                path = os.path.join(fin["path_to_input"], inputs[key])
                src["mean_field_files"][key] = (inputs[key], _file_digest(path))
    if _resolve_spin_orbital_flag(base):
        src["enable_spin_orbital"] = True
    blob = json.dumps(src, sort_keys=True, default=str)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def _manifest_path(out_dir):
    return os.path.join(out_dir, MANIFEST_NAME)


def write_manifest(out_dir, ladder, fingerprint, *, version=_MANIFEST_VERSION):
    _atomic_write_text(_manifest_path(out_dir), json.dumps(
        {"version": version, "ladder": list(ladder),
         "fingerprint": fingerprint}, indent=2) + "\n")


def load_manifest(out_dir):
    path = _manifest_path(out_dir)
    if not os.path.exists(path):
        return None
    try:
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    except (ValueError, OSError):
        return None


def _validate_resume(manifest, ladder, fingerprint, *, version=_MANIFEST_VERSION):
    """Fail fast unless the existing sweep matches this run's ladder and
    physics configuration; a silent mix of incompatible rungs is worse than
    a clear refusal."""
    if manifest is None:
        raise ValueError(
            "resume requested but no %s was found in the output directory; "
            "cannot prove existing rungs belong to this sweep. Run without "
            "resume to start fresh." % MANIFEST_NAME)
    if not isinstance(manifest, dict) or manifest.get("version") != version:
        found = manifest.get("version") if isinstance(manifest, dict) else None
        why = ""
        if isinstance(found, int) and 0 < found < version:
            changes = [_MANIFEST_VERSION_CHANGES[v]
                       for v in range(found, version)
                       if v in _MANIFEST_VERSION_CHANGES]
            if changes:
                why = (" The manifest version changed with %s, so a sweep "
                       "written before it is not resumed." %
                       "; and with ".join(changes))
        raise ValueError(
            "resume manifest version mismatch: expected version %d, found %r."
            "%s Start a fresh output_dir, or drop --resume AND set "
            "[continuation] resume = false to rerun the ladder in place (a "
            "fresh run overwrites the existing sweep rung by rung)." %
            (version, found, why))
    m_ladder = [float(t) for t in manifest.get("ladder", [])]
    # Reject non-finite entries explicitly: NaN comparisons are always False,
    # so a NaN manifest temperature would otherwise slip through the tolerance
    # check and be treated as matching a real ladder value.
    bad = (len(m_ladder) != len(ladder)
           or any(not math.isfinite(a) or not math.isfinite(b)
                  for a, b in zip(m_ladder, ladder))
           or any(abs(a - b) > 1e-12 * max(1.0, abs(b))
                  for a, b in zip(m_ladder, ladder)))
    if bad:
        raise ValueError(
            "resume ladder mismatch: the existing sweep ran %r but this run "
            "resolves to %r. Ladders must be identical (and finite) to "
            "resume." % (m_ladder, list(ladder)))
    if manifest.get("fingerprint") != fingerprint:
        raise ValueError(
            "resume configuration mismatch: the shape/physics fingerprint of "
            "this run differs from the recorded sweep (CellShape/SubShape/"
            "Nmat/filling/Ncond/enable_spin_orbital/calc_scheme/interaction/"
            "trans_mod/green_init/eliashberg). Older FLEX manifests did not "
            "record the scheme or mean-field inputs and cannot be resumed. "
            "Resume only a sweep with an identical configuration, or start "
            "fresh in a new output_dir.")


def _eig_parseable(rout, eig_name, row=None):
    """If a checkpoint row is given, its leader must match the rung's file."""
    try:
        lead = parse_leading_eig(os.path.join(rout, eig_name))
    except (ValueError, OSError):
        return False
    if row is None:
        return True
    # Reproduce the rounding of write_summary. The solver usually writes
    # more significant figures in eigenvalue.dat than the summary keeps.
    return (row["re"] == float("%.6f" % lead[0])
            and row["im"] == float("%.6f" % lead[1])
            and row["match"] == lead[2])


# A partly written ZIP or damaged compressed member can raise an exception
# outside NumPy's usual OSError / ValueError cases.
_ARCHIVE_ERRORS = (OSError, ValueError, KeyError, EOFError, TypeError,
                   zipfile.BadZipFile, zlib.error)


def _npz_parseable(path, key, *, source_T=None):
    """A seed must be readable, finite and consistent with its producing rung."""
    try:
        with np.load(path, allow_pickle=False) as data:
            if key == "gap":
                if "eigen_converged" in data:
                    flag = data["eigen_converged"]
                    if flag.shape != () or flag.dtype.kind != "b" or not bool(flag):
                        return False
                if source_T is not None and "T" in data:
                    t = data["T"]
                    if (t.shape != () or t.dtype.kind not in "iuf"
                            or not math.isclose(float(t), source_T, rel_tol=1e-12)):
                        return False
            value = data[key]
            if not value.size or value.dtype.kind not in "iufc":
                return False
            # Bound the extra memory for the finiteness check even on a
            # large 3-D lattice. The member itself is read once (with CRC).
            chunks = np.nditer(value, flags=["external_loop", "buffered"],
                               buffersize=65536)
            return all(np.isfinite(chunk).all() for chunk in chunks)
    except _ARCHIVE_ERRORS:
        return False


def _archive_past_pole(rout):
    """Whether an ``.npz`` archive of a rung's output directory records the
    static RPA pole flag: a 0-d ``True`` member ``rpa_past_pole`` (the
    on-site chiq archives, issue #397; a dynamic gap archive) or
    ``<prefix>_rpa_past_pole`` (the bond archives, issue #345). The members
    are written only past the pole, so ``False`` means "not recorded", not
    "below the pole". Only the directory of each archive and that one small
    member are read; an unreadable archive is skipped."""
    try:
        names = sorted(os.listdir(rout))
    except OSError:
        return False
    for name in names:
        if not name.endswith(".npz"):
            continue
        try:
            with np.load(os.path.join(rout, name), allow_pickle=False) as z:
                for key in z.files:
                    if key != _POLE_KEY and not key.endswith("_" + _POLE_KEY):
                        continue
                    flag = np.asarray(z[key])
                    if (flag.shape == () and flag.dtype == np.bool_
                            and bool(flag)):
                        return True
        except _ARCHIVE_ERRORS:
            continue
    return False


def _warn_past_pole(row, resumed=False):
    """One WARNING for a rung past the static RPA pole, naming its T."""
    if row.get("rpa_past_pole") == 1:
        logger.warning(
            "%srung %d T=%g is past the static RPA pole (rpa_past_pole = 1 in "
            "the summary): its FLEX state, and any lambda computed from it, "
            "describes no stable state; do not use this rung in a T_c or "
            "phase-boundary analysis.", "resumed " if resumed else "",
            row["idx"], row["T"])


def _resume_scan(out_dir, ladder, old_by_idx, run_eli, warm_start,
                 seed_gap_on, sigma_name, gap_name, eig_name):
    """Longest contiguous prefix of completed rungs.

    A rung qualifies only when its recorded summary row is present and
    non-error, its temperature matches the ladder, its eigenvalue.dat is
    parseable and agrees with the summary's eigenpair (for an Eliashberg
    sweep), AND every output the rung was
    configured to produce (sigma when ``warm_start``, gap when ``seed_gap_on``)
    is present and usable as a seed. This on-disk validation applies to EVERY
    completed rung -- including the final ladder rung -- so a fully resumed
    sweep can never report success while retaining a missing/corrupt output.
    Returns ``(prefix_rows, prev, start_idx)`` where ``prev`` is the seed
    source (always a validated rung) for ``ladder[start_idx]``. A reused row
    without a recorded ``sector_selection`` (an older summary) gets the
    selection columns from its rung's eigenvalue file, or ``- - -1`` (no
    eigenvalue) in a FLEX-only sweep. A reused row whose ``rpa_past_pole``
    is unknown (-1: a summary written before that column) is 1 when the
    rung's eigenvalue file or FLEX archives record the pole flag, and stays
    -1 otherwise: those keys are written only past the pole, so their
    absence cannot tell a rung below the pole from one computed before the
    check existed. A recorded 0 or 1 is kept."""
    prefix_rows, prev, start_idx = [], None, 0
    for idx, T in enumerate(ladder):
        row = old_by_idx.get(idx)
        rout = os.path.join(rung_dir(out_dir, idx, T), "output")
        completed = (
            row is not None
            and row.get("status") in ("ok", "not_converged")
            # The full ladder was checked against the manifest. write_summary
            # rounds T to 12 significant digits, which can exceed 1e-12.
            and (row["T"] == float("%.12g" % T)
                 or abs(row["T"] - T) <= 1e-12 * max(1.0, abs(T)))
            and (not run_eli or _eig_parseable(rout, eig_name, row))
            # the rung's own promised seed outputs must exist+parse, or it did
            # not truly complete -> recompute from here (final rung included).
            and _seed_files_present(rout, warm_start, seed_gap_on,
                                    sigma_name, gap_name, quiet=True, source_T=T))
        if not completed:
            break
        if not run_eli:
            # a FLEX-only rung has no eigenvalue (an older summary reads
            # "unknown" for it)
            row = dict(row, sector_selection=SELECTION_NO_EIGENVALUE,
                       eigenvalue_selection=SELECTION_NO_EIGENVALUE,
                       seed_branch=-1)
        elif row.get("sector_selection",
                     SELECTION_UNKNOWN) == SELECTION_UNKNOWN:
            # a row of a summary written before the selection columns
            # (issue #399): take them from the rung's eigenvalue file, which
            # the row's Re/Im/parity_match were read from
            lead = parse_leading_eig(os.path.join(rout, eig_name))
            row = dict(row, sector_selection=lead.sector_selection,
                       eigenvalue_selection=lead.eigenvalue_selection,
                       seed_branch=lead.seed_branch)
        if row.get("rpa_past_pole", -1) == -1:
            flagged = _archive_past_pole(rout) or (
                run_eli
                and parse_leading_eig(os.path.join(rout, eig_name))
                .rpa_past_pole == 1)
            row = dict(row, rpa_past_pole=1 if flagged else -1)
        _warn_past_pole(row, resumed=True)
        prefix_rows.append(row)
        start_idx = idx + 1
        prev = rout
    return prefix_rows, prev, start_idx


def _abspath(base_dir, p):
    return p if os.path.isabs(p) else os.path.normpath(os.path.join(base_dir, p))


def run(input_dict, base_dir=".", keep_going=False, dry_run=False,
        resume=False):
    from . import qlms, sc                       # lazy: avoids heavy import at module load
    # Work on our own copy: run() resolves input paths to absolute below, and
    # the importable API must not mutate the caller's dict (mirrors the
    # non-mutation guarantee of make_rung_dicts).
    input_dict = copy.deepcopy(input_dict)
    # CellShape / SubShape and the [eliashberg] keys are case-insensitive: one
    # spelling before the fingerprint, so inputs differing only in key case
    # resume each other; a duplicate spelling is refused here, before any
    # sweep output exists
    from hwave.solver.eliashberg.config import canonicalize_shape_keys
    from hwave.solver.eliashberg.input_keys import canonicalize_eliashberg_keys
    input_dict = canonicalize_eliashberg_keys(canonicalize_shape_keys(input_dict))
    base_dir = os.path.abspath(base_dir)
    cont = input_dict.get("continuation", {})
    preflight(input_dict, cont)
    ladder = build_ladder(cont)
    run_eli = cont.get("run_eliashberg", True)
    warm_start = cont.get("warm_start", True)
    # Gap seeding requires the Eliashberg solver to actually run: a FLEX-only
    # sweep (run_eliashberg=false) never writes gap_dynamic.npz, even if a
    # leftover [eliashberg] block still says frequency="dynamic". Without the
    # run_eli guard, resume would demand a gap file no rung can produce (so no
    # rung is ever reusable) and normal continuation would cold-start every rung.
    dynamic = run_eli and eliashberg_frequency(input_dict) == "dynamic"
    seed_gap_on = dynamic and cont.get("seed_gap", True)
    eli = input_dict.get("eliashberg", {})
    method = str(eli.get("eigenvalue_method", "arnoldi")).lower()
    version = _NON_DYNAMIC_MANIFEST_VERSION
    if dynamic or in_process_pairing(input_dict):
        version = _MANIFEST_VERSION
        if (method.startswith("shift-invert-")
                and str(eli.get("solver_mode", "eigenvalue")).lower() != "iteration"):
            version = _SHIFT_INVERT_MANIFEST_VERSION
    if seed_gap_on and method.startswith("shift-invert"):
        # issue #392 review: with a shift-invert method the seed selects the
        # reported eigenpair, so lambda_vs_T.dat follows one branch
        logger.info(
            "seed_gap with eigenvalue_method = %r: every rung seeded by "
            "the preceding one reports the seed-tracked branch (the "
            "returned eigenpair that overlaps the previous rung's gap most), not necessarily the "
            "largest real part; use eigenvalue_method = \"arnoldi\" for the "
            "largest real part.", method)
    out_dir = _abspath(base_dir, cont.get("output_dir", "tsweep"))
    summary_file = cont.get("summary_file", "lambda_vs_T.dat")
    _check_sweep_output_names(
        input_dict,
        [os.path.join(rung_dir(out_dir, idx, T), "output") for idx, T in enumerate(ladder)],
        run_eli, warm_start,
        [("[continuation] summary_file", os.path.join(out_dir, summary_file)),
         ("the sweep manifest", os.path.join(out_dir, MANIFEST_NAME))])
    resume = resume or bool(cont.get("resume", False))
    # eigenvalue.dat name (per-rung override honored via output_eigenvalue); the
    # resume scan needs it before make_rung_dicts is called.
    eig_name = input_dict.get("eliashberg", {}).get(
        "output_eigenvalue", "eigenvalue.dat")
    if run_eli:
        _check_flex_handover(input_dict, [
            os.path.join(rung_dir(out_dir, idx, T), "output")
            for idx, T in enumerate(ladder)])
    # Fingerprint the shape/physics config BEFORE resolving input paths to
    # absolute, so it is stable across machines/CWD (see config_fingerprint);
    # base_dir lets it still locate + content-hash the interaction files.
    fingerprint = config_fingerprint(input_dict, run_eli, base_dir=base_dir)

    # FLEX writes the self-energy only when [file.output] sigma is set (flex.py).
    # warm_start chains that file into the next rung, so ensure it is written;
    # inject the default name when the user omitted it rather than silently
    # cold-starting every rung.  tsweep already owns the per-rung output layout.
    fout = input_dict.setdefault("file", {}).setdefault("output", {})
    if warm_start and not fout.get("sigma"):
        fout["sigma"] = "sigma"
        logger.info("warm_start: [file.output] sigma not set; using 'sigma' so "
                    "the self-energy is written and chained between rungs.")
    sigma_name = resolve_sigma_name(input_dict)
    gap_name = resolve_gap_name(input_dict)

    files = input_dict.setdefault("file", {})
    files["input"] = _sweep_inputs(files.get("input", {}), base_dir)

    os.makedirs(out_dir, exist_ok=True)
    summary_path = os.path.join(out_dir, summary_file)

    # Resume vs fresh. Resume validates the recorded ladder+fingerprint (fail
    # fast on mismatch), then skips the longest contiguous prefix of completed,
    # seedable rungs and restarts at the first incomplete one -- seeded from the
    # last valid rung. A fresh run records the manifest and warns (but does not
    # refuse) if it is about to overwrite an existing sweep.
    rows, prev, start_idx = [], None, 0            # prev = seedable prev rung dir or None
    if resume:
        _validate_resume(load_manifest(out_dir), ladder, fingerprint, version=version)
        old_by_idx = {r["idx"]: r for r in read_summary_rows(summary_path)}
        rows, prev, start_idx = _resume_scan(
            out_dir, ladder, old_by_idx, run_eli, warm_start, seed_gap_on,
            sigma_name, gap_name, eig_name)
        if start_idx >= len(ladder):
            logger.info("resume: all %d rungs already complete; nothing to do.",
                        len(ladder))
        else:
            logger.info("resume: %d completed rung(s) reused; restarting at "
                        "rung %d (T=%g)%s", start_idx, start_idx,
                        ladder[start_idx],
                        "" if prev is None else " seeded from " + prev)
        write_summary(summary_path, rows)          # normalize/refresh checkpoint
    else:
        if load_manifest(out_dir) is not None or os.path.exists(summary_path):
            logger.warning("output_dir %s already contains a sweep; a fresh "
                           "run overwrites it rung-by-rung. Pass resume=true "
                           "(--resume) to continue the existing sweep instead.",
                           out_dir)
        # Invalidate the old checkpoint before installing the new manifest.
        # Otherwise a kill before the first completed rung could leave a
        # new-config manifest beside old-config rows and outputs, which a later
        # resume would incorrectly reuse.
        write_summary(summary_path, rows)
        write_manifest(out_dir, ladder, fingerprint, version=version)

    for idx, T in enumerate(ladder):
        if idx < start_idx:
            continue
        rdir = rung_dir(out_dir, idx, T)
        rout = os.path.join(rdir, "output")
        sigma_init = os.path.join(prev, sigma_name) if (prev and warm_start) else None
        seed = os.path.join(prev, gap_name) if (prev and seed_gap_on) else None
        if dry_run:
            logger.info("[dry-run] rung %d T=%g dir=%s sigma_init=%s seed=%s",
                        idx, T, rdir, sigma_init, seed)
            rows.append(dict(idx=idx, T=T, status="dry", error_stage="none",
                             re=float("nan"), im=float("nan"), match=-1,
                             flex_converged=-1, flex_iter=-1,
                             sector_selection=SELECTION_NO_EIGENVALUE,
                             eigenvalue_selection=SELECTION_NO_EIGENVALUE,
                             seed_branch=-1, rpa_past_pole=-1))
            write_summary(summary_path, rows)
            prev = rout
            continue
        flex_dict, eli_dict = make_rung_dicts(
            input_dict, T, rout, run_eli, sigma_init=sigma_init, seed_gap=seed)
        eig_name = eli_dict["eliashberg"].get("output_eigenvalue", "eigenvalue.dat") \
            if eli_dict is not None else "eigenvalue.dat"
        # Remove this rung's expected checkpoint/seed outputs before running it
        # so a later "file present" check reflects THIS execution -- a solver
        # that returns success without rewriting a file must not let a stale
        # output from a previous sweep be validated and chained as a seed.
        for fn in (sigma_name if warm_start else None,
                   gap_name if seed_gap_on else None,
                   eig_name if run_eli else None):
            if fn:
                try:
                    os.remove(os.path.join(rout, fn))
                except OSError:
                    pass
        row = dict(idx=idx, T=T, status="ok", error_stage="none",
                   re=float("nan"), im=float("nan"), match=-1,
                   flex_converged=-1, flex_iter=-1,
                   sector_selection=SELECTION_NO_EIGENVALUE,
                   eigenvalue_selection=SELECTION_NO_EIGENVALUE,
                   seed_branch=-1, rpa_past_pole=-1)
        try:
            res = qlms.run(input_dict=flex_dict) or {}
            row["flex_converged"] = 1 if res.get("scf_converged") else 0
            row["flex_iter"] = int(res.get("scf_iterations", -1))
            # the static RPA pole check of the FLEX run (issue #397): True
            # past the pole, False checked and below it, absent when the
            # check could not run (unknown)
            pole = res.get("rpa_past_pole")
            row["rpa_past_pole"] = (1 if pole is True
                                    else 0 if pole is False else -1)
            if not res.get("scf_converged", False):
                row["status"] = "not_converged"
            if run_eli:
                # qlms.run returned only a small dict: the FLEX solver and its
                # arrays are unreferenced now (the next rung's warm start
                # reads sigma from disk). Collect any reference cycle so
                # nothing of FLEX is held while Eliashberg allocates
                # (issue #393); its per-case memory line reports what is left.
                gc.collect()
                sc.calc_eliashberg(eli_dict)
                lead = parse_leading_eig(os.path.join(rout, eig_name))
                row["re"], row["im"], row["match"] = lead
                row["sector_selection"] = lead.sector_selection
                row["eigenvalue_selection"] = lead.eigenvalue_selection
                row["seed_branch"] = lead.seed_branch
                if lead.rpa_past_pole == 1:
                    # hwave_sc's own check (recomputed, or the archive's)
                    row["rpa_past_pole"] = 1
        # SystemExit: the input checks FLEX shares with RPA log an error and exit
        except (Exception, SystemExit) as exc:     # noqa: BLE001 - record & stop/continue
            row["status"] = "error"
            row["error_stage"] = "eliashberg" if row["flex_iter"] >= 0 else "flex"
            logger.error("rung %d T=%g failed at %s: %s",
                         idx, T, row["error_stage"],
                         "the solver ended with exit status {} (see the error above)".format(exc.code)
                         if isinstance(exc, SystemExit) else exc)
        _warn_past_pole(row)
        rows.append(row)
        # Atomically checkpoint after every rung so an interruption leaves a
        # valid (never truncated) summary that a later --resume can read.
        write_summary(summary_path, rows)
        # seedable iff not error and required files exist
        ok_seed = row["status"] != "error" and _seed_files_present(
            rout, warm_start, seed_gap_on, sigma_name, gap_name, source_T=T)
        if row["status"] == "error" and not keep_going:
            break
        prev = rout if ok_seed else None
        if row["status"] == "error":               # keep_going: cold-start next
            logger.warning("continuing after error at T=%g; next rung cold-started", T)

    write_summary(summary_path, rows)
    return rows


def _seed_files_present(rout, warm_start, seed_gap_on, sigma_name, gap_name,
                        quiet=False, *, source_T=None):
    if warm_start and not _npz_parseable(os.path.join(rout, sigma_name),
                                         "sigma"):
        if not quiet:
            logger.warning("expected sigma %s missing or corrupt in %s; next "
                           "rung cold-starts", sigma_name, rout)
        return False
    if seed_gap_on and not _npz_parseable(os.path.join(rout, gap_name), "gap",
                                           source_T=source_T):
        if not quiet:
            logger.warning("expected gap %s missing or corrupt in %s; next "
                           "rung cold-starts", gap_name, rout)
        return False
    return True


def main():
    import argparse
    import tomli
    parser = argparse.ArgumentParser(
        prog="hwave_tsweep",
        description="Temperature-continuation driver for FLEX(+Eliashberg).")
    parser.add_argument("input", help="base TOML with a [continuation] section")
    parser.add_argument("--dry-run", action="store_true",
                        help="print the resolved ladder and seed wiring; run nothing")
    parser.add_argument("--keep-going", action="store_true",
                        help="on a rung error, cold-start the next rung instead of stopping")
    parser.add_argument("--resume", action="store_true",
                        help="skip completed rungs of an existing sweep and "
                             "restart at the first incomplete one (validates "
                             "the recorded ladder/configuration)")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    with open(args.input, "rb") as f:
        input_dict = tomli.load(f)
    rows = run(input_dict, base_dir=os.path.dirname(os.path.abspath(args.input)),
               keep_going=args.keep_going, dry_run=args.dry_run, resume=args.resume)
    failed = [row["T"] for row in rows if row["status"] == "error"]
    if failed:
        logger.error("%d temperature(s) of the sweep failed: %s", len(failed),
                     ", ".join("T=%g" % T for T in failed))
        sys.exit(1)


if __name__ == "__main__":
    main()
