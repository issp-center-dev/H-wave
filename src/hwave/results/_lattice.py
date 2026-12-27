"""The lattice of a hwave_sc run: its Geometry file and its k mesh, read as
hwave_sc reads them. Shared by the gap reader (:mod:`hwave.results.pairing`)
and the point-group decomposition (:mod:`hwave.results.symmetry`), so that
one Geometry read serves both."""
from __future__ import annotations

import dataclasses

import numpy as np

from hwave.results import _io
from hwave.results.errors import UnsupportedLayoutError

__all__ = ["ScLattice", "sc_geometry", "sc_mesh", "sc_lattice"]

_ABSENT = object()


def _sc_param(run, name, default=_ABSENT, path=None):
    """``[mode.param] name`` as hwave_sc reads it: with its exact case
    (a plain dict from ``tomli``: eliashberg/static.py ``_read_mode_params``,
    dynamic.py, dynamic_so.py), except ``CellShape`` and ``SubShape``, which
    hwave_sc reads case-insensitively (``canonicalize_shape_keys``). A
    required key (no ``default``) that is absent is refused naming ``path``; a spelling in another case is named
    in the message."""
    from hwave.solver.eliashberg.config import _SHAPE_KEYS, find_shape_key
    params = run.config.get("mode", {}).get("param", {})
    if name in _SHAPE_KEYS:
        # a file with two spellings is refused, as hwave_sc refuses it (the
        # solver view of the modes that have a solver holds one spelling)
        run._refuse_duplicate_shape(name)
        try:
            key = find_shape_key(params, name)
        except ValueError as exc:
            raise UnsupportedLayoutError(
                "{} (in {})".format(exc, run.input_path),
                path=path or run.input_path,
                hint="keep one spelling of {}".format(name)) from None
        if key is not None:
            return params[key]
    else:
        for key, value in params.items():
            if key == name:
                return value
    if default is not _ABSENT:
        return default
    others = [key for key in params if key.lower() == name.lower()]
    raise UnsupportedLayoutError(
        "[mode.param] {} is not set in {}{}{}".format(
            name, run.input_path,
            " (found {})".format(", ".join(repr(k) for k in others))
            if others else "",
            "" if name in _SHAPE_KEYS else
            "; hwave_sc reads this key with its exact case"),
        path=path or run.input_path, hint="write the key as {}".format(name))


def refuse_duplicate_shape_keys(run):
    """Refuse a run whose input wrote ``CellShape`` or ``SubShape`` in two
    spellings, or an ``[eliashberg]`` key outside spin-orbital mode, as
    hwave_sc does (UnsupportedLayoutError naming the input).
    Every hwave_sc reader calls it before it reads any output."""
    run._refuse_duplicate_shape("CellShape")
    run._refuse_duplicate_shape("SubShape")
    run._refuse_duplicate_eliashberg()


@dataclasses.dataclass(frozen=True)
class ScLattice:
    """The Geometry and the k mesh of a hwave_sc run.

    Attributes
    ----------
    geometry : hwave.results._io.Geometry
        The Geometry file (``lattice_vectors`` rows a1, a2, a3; ``norb``).
    mesh : tuple of int
        ``(Nx, Ny, Nz)``, CellShape padded to three axes (SubShape is
        [1, 1, 1]).
    """
    geometry: _io.Geometry
    mesh: tuple[int, int, int]


def sc_geometry(run):
    """The Geometry file of ``run`` as hwave_sc reads it: the
    ``[file.input.interaction]`` key in any case, joined to that table's
    ``path_to_input`` (eliashberg/io.py, ``QLMSkInput``; the RPA rules of
    :func:`hwave.results._io.input_file_path`). The mesh is not checked."""
    return _io.read_geometry(_io.input_file_path(run, "Geometry", reader="hwave_sc"))


def sc_mesh(run):
    """The k mesh of hwave_sc: CellShape, padded to three axes, with the
    keys hwave_sc reads (case-insensitively) (eliashberg/static.py
    ``_read_mode_params``; dynamic.py and dynamic_so.py the same). SubShape
    defaults to CellShape there and must resolve to [1, 1, 1]; hwave_sc
    refuses any other value."""
    def axes(value, what):
        values = list(value) if isinstance(value, (list, tuple)) else [value]
        if not 1 <= len(values) <= 3 or not all(
                isinstance(v, (int, np.integer)) and not isinstance(v, bool) and v > 0
                for v in values):
            raise UnsupportedLayoutError(
                "[mode.param] {} = {!r} is not a list of one to three positive "
                "integers".format(what, value), path=run.input_path)
        return tuple(int(v) for v in values) + (1,) * (3 - len(values))

    cell = axes(_sc_param(run, "CellShape"), "CellShape")
    sub = axes(_sc_param(run, "SubShape", list(cell)), "SubShape")
    if sub != (1, 1, 1):
        raise UnsupportedLayoutError(
            "[mode.param] SubShape resolves to {} in {}; hwave_sc reads only "
            "SubShape = [1, 1, 1] (an omitted SubShape defaults to CellShape)".format(
                list(sub), run.input_path), path=run.input_path)
    return cell


def sc_lattice(run):
    """The :class:`ScLattice` of ``run``: :func:`sc_geometry`, then
    :func:`sc_mesh` (each read once)."""
    return ScLattice(geometry=sc_geometry(run), mesh=sc_mesh(run))
