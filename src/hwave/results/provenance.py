"""Provenance of the spin-orbital archives of RPA, FLEX and hwave_sc.

Every spin-orbital archive (a file with a ``spin_orbital`` member) carries
the fingerprints of the band, the Green function and the interaction it
was computed from, and the state (``state_beta``, ``state_nmat``, ...) of
its producer. :func:`read_provenance` checks the structure of these members
with H-wave's own validator (``hwave.solver.fingerprint.validate_structure``;
for a Green-function archive also the digest of the stored Green function)
and returns a :class:`Provenance`. :func:`check_same_run` checks that the
archives of one directory belong to one run at the configured temperature:

* the same ``fingerprint_version`` and ``fp_band`` in every archive;
* the same ``fp_interaction`` among the archives of one producer (RPA,
  FLEX or hwave_sc: the ``producer_stage`` prefix ``rpa_so``, ``flex_so_``
  or ``sc_so_``);
* ``state_beta * T = 1`` within 1e-12 for each archive.

Whether an archive fits a given input deck (``fingerprint.check_so_archive``)
needs the compiled inputs of that run and is not checked here.
"""
from __future__ import annotations

import dataclasses
import math
import os
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

from hwave.results import _io
from hwave.results._frozen import _read_only
from hwave.results.errors import UnsupportedLayoutError

__all__ = ["Provenance", "read_provenance", "check_same_run"]

_RERUN_HINT = "rerun the producing step with this H-wave version"
_SIDECAR_HINT = "the sidecar file must sit next to the archive"
_REGENERATE = "regenerate the file with the current H-wave"


@dataclasses.dataclass(frozen=True)
class Provenance:
    """The provenance members of a spin-orbital archive.

    Attributes
    ----------
    kind : str
        The archive kind checked: ``"chi0q"``, ``"chiq"``, ``"green"``,
        ``"sigma"``, ``"gap"`` or ``"bond"``.
    stage : str
        ``producer_stage`` (e.g. ``"rpa_so"``, ``"flex_so_onsite"``,
        ``"sc_so_static"``).
    version : int
        ``fingerprint_version``.
    producer_label, producer_version : str
        Who wrote the archive.
    fp_band, fp_green, fp_interaction : str
        The digests of the band, the Green function and the interaction.
    state : Mapping
        Read-only. The ``state_*`` members without the prefix (``beta``, ``nmat``,
        ``mu``, ``density``, ``calc_mu``, ``target``, ``mu_tol``).
    source : Path
        The archive read.
    """
    kind: str
    stage: str
    version: int
    producer_label: str
    producer_version: str
    fp_band: str
    fp_green: str
    fp_interaction: str
    state: Mapping
    source: Path

    @property
    def family(self):
        """The producer: ``"RPA"``, ``"FLEX"`` or ``"hwave_sc"``."""
        return _family(self.stage)


def _family(stage):
    if stage.startswith("rpa_so"):
        return "RPA"
    if stage.startswith("flex_so_"):
        return "FLEX"
    if stage.startswith("sc_so_"):
        return "hwave_sc"
    return stage


def _version_refused(data, names):
    """Whether ``validate_structure`` refuses ``data`` for its
    ``fingerprint_version`` (absent, or another version): read from the
    member, never from the message."""
    from hwave.solver import fingerprint
    if "fingerprint_version" not in names:
        return True
    ver = np.asarray(data["fingerprint_version"])
    return (ver.ndim == 0 and ver.dtype.kind in "iu"
            and int(ver[()]) != fingerprint.FINGERPRINT_VERSION)


def _missing_sidecar(data, names, sidecar_dir):
    """Whether a well-formed sidecar block of ``data`` (``<block>_file``, a
    plain file name) has no file in ``sidecar_dir``, or no ``sidecar_dir``
    was given."""
    for name in names:
        if not name.endswith("_file"):
            continue
        f = np.asarray(data[name])
        if f.ndim != 0 or f.dtype.kind != "U":
            continue
        fname = str(f[()])
        if not fname or os.path.basename(fname) != fname:
            continue
        if sidecar_dir is None or not os.path.isfile(os.path.join(sidecar_dir, fname)):
            return True
    return False


def _structure_hint(data, names, sidecar_dir):
    """The ``(check, hint)`` of a refusal by ``validate_structure``, decided
    from the archive's members."""
    def hint(exc):
        if _version_refused(data, names):
            return "fingerprint_version", _RERUN_HINT
        if _missing_sidecar(data, names, sidecar_dir):
            return "sidecar", _SIDECAR_HINT
        return getattr(exc, "check", None) or "structure", _REGENERATE
    return hint


def _member(data, name):
    value = np.asarray(data[name])[()]
    if isinstance(value, np.generic):
        value = value.item()
    return value


def read_provenance(data, path, *, kind, sidecar_dir=None, sources_out=None):
    """The :class:`Provenance` of the open archive ``data`` (an ``.npz``
    archive from :func:`hwave.results._io.open_npz`, or a mapping of its
    members) named ``path``, read as an archive of ``kind`` (one of
    ``"chi0q"``, ``"chiq"``, ``"green"``, ``"sigma"``, ``"gap"``,
    ``"bond"``). ``None`` when the file has no ``spin_orbital`` member (it
    is not a spin-orbital archive).

    The structure is checked by ``fingerprint.validate_structure``; a
    ``"green"`` archive also gets ``fingerprint.check_green_digest`` on its
    stored Green function. ``sidecar_dir`` is the directory of the sidecar
    files of a bond archive; ``sources_out`` (a dict), when given, receives
    the validator's ``block -> ("inline", shape)`` or ``block -> (<sidecar
    path>, shape)`` of the slot blocks. A refusal raises UnsupportedLayoutError with
    the validator's message and ``meta["check"]``; the hint names the
    remedy: rerunning the producing step for a ``fingerprint_version``
    refusal, or keeping the sidecar file next to the archive."""
    from hwave.solver import fingerprint
    path = Path(path)
    names = set(data.files) if hasattr(data, "files") else set(data)
    if "spin_orbital" not in names:
        return None
    kind_, stage, version = _io.solver_check(
        fingerprint.validate_structure, data, str(path), kind=kind,
        sidecar_dir=None if sidecar_dir is None else str(sidecar_dir),
        sources_out=sources_out, path=path, hint=_structure_hint(data, names, sidecar_dir))
    label = str(_member(data, "producer_label"))
    fp_green = str(_member(data, "fp_green"))
    if kind == "green":
        green = _io.npz_member(data, path, "green", "c")
        digest = _io.solver_check(fingerprint.green_digest, green,
                                  fingerprint.GREEN_LAYOUT, path=path, check="green")
        _io.solver_check(fingerprint.check_green_digest, fp_green, str(path),
                         label=label, green_fp=digest, green_only=True, path=path,
                         check="green")
    state = {name[len("state_"):]: _member(data, name)
             for name in fingerprint.SO_PROVENANCE_MEMBERS if name.startswith("state_")}
    return Provenance(
        kind=kind_, stage=stage, version=int(version), producer_label=label,
        producer_version=str(_member(data, "producer_version")),
        fp_band=str(_member(data, "fp_band")), fp_green=fp_green,
        fp_interaction=str(_member(data, "fp_interaction")),
        state=_read_only(state), source=path)


def check_same_run(provs, *, T):
    """Check that the spin-orbital archives ``provs`` (a :class:`Provenance`
    or a sequence of them; ``None`` entries, files that are not spin-orbital,
    are skipped) belong to one run at the temperature ``T`` (the configured
    ``[mode.param] T``). A single archive gets the temperature check.

    Raises UnsupportedLayoutError: for a ``T`` that is not finite and > 0
    (checked first); for an archive whose ``state_beta * T`` differs from 1
    by more than 1e-12; for two archives with different
    ``fingerprint_version`` or ``fp_band``, or of one producer with
    different ``fp_interaction`` (the message names both files)."""
    if isinstance(provs, Provenance):
        provs = [provs]
    elif not isinstance(provs, Sequence):
        provs = list(provs)
    if (not isinstance(T, (int, float, np.integer, np.floating))
            or isinstance(T, (bool, np.bool_)) or not math.isfinite(T) or T <= 0):
        raise UnsupportedLayoutError(
            "the configured temperature T = {!r} is not a finite number > 0".format(T),
            hint="H-wave requires [mode.param] T > 0")
    provs = [p for p in provs if p is not None]
    for p in provs:
        if not isinstance(p, Provenance):
            raise TypeError("check_same_run takes Provenance objects, got {!r}"
                            .format(type(p).__name__))
        beta = p.state.get("beta")
        if not isinstance(beta, (int, float)) or abs(beta * float(T) - 1.0) > 1e-12:
            raise UnsupportedLayoutError(
                "{} was written at beta = {!r} (T = {}), but the input configures T = {}"
                .format(p.source, beta, 1.0 / beta if beta else beta, T),
                path=p.source,
                hint="the archive belongs to another temperature; rerun the producing "
                     "step at this T", meta={"check": "state"})
    if not provs:
        return
    first = provs[0]
    for p in provs[1:]:
        for name in ("version", "fp_band"):
            if getattr(p, name) != getattr(first, name):
                raise UnsupportedLayoutError(
                    "files from different runs: {} and {} record different {} ({!r} "
                    "and {!r})".format(first.source, p.source,
                                       "fingerprint_version" if name == "version" else name,
                                       getattr(first, name), getattr(p, name)),
                    path=p.source, hint="read files written by one run",
                    meta={"check": "band" if name == "fp_band" else "version"})
    by_family = {}
    for p in provs:
        other = by_family.setdefault(p.family, p)
        if p.fp_interaction != other.fp_interaction:
            raise UnsupportedLayoutError(
                "files from different runs: {} and {} ({} archives) record different "
                "fp_interaction".format(other.source, p.source, p.family),
                path=p.source, hint="read files written by one run",
                meta={"check": "interaction"})
