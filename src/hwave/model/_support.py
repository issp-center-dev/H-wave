"""Which H-wave modes can run a model, and the preset of each mode."""
import copy

from hwave.model.errors import ModelError, UnsupportedModeError

_NOT_YET = "not available yet"

#: the keys of :func:`supported_modes`, in order
MODES = ("UHFr", "UHFk", "RPA", "FLEX", "RPA+eliashberg", "FLEX+eliashberg")

_PRESETS = {
    "UHFk": {
        "mode.param": {"IterationMax": 1000, "EPS": 12, "Mix": 0.5,
                       "RndSeed": 123456789, "strict_hermite": True},
        "file.input": {"initial_mode": "random"},
        "file.output": {"path_to_output": "output", "energy": "energy.dat",
                        "eigen": "eigen", "green": "green"},
    },
    "RPA": {
        "mode.param": {"Nmat": 512},
        "file.input": {},
        "file.output": {"path_to_output": "output", "chi0q": "chi0q", "chiq": "chiq"},
    },
}


def check_mode(mode):
    """Refuse a mode that H-wave does not have or that is not written yet."""
    if mode in _PRESETS:
        return
    if mode in MODES:
        reason = "{}: {}".format(mode, _NOT_YET)
        raise UnsupportedModeError(
            reason, hint="the available modes are " + ", ".join(_PRESETS),
            meta={"reasons": (reason,)})
    raise ModelError("unknown mode {!r}".format(mode),
                     hint="the available modes are " + ", ".join(_PRESETS))


def preset(mode):
    """The settings that :func:`hwave.model.write_input` starts from, as a
    new dict ``{table name: {key: value}}`` in the form of its
    ``overrides``. ``mode`` is ``"UHFk"`` or ``"RPA"``.

    The UHFk preset starts from random numbers and iterates to ``EPS = 12``:
    from H-wave's default start, zero, a half-filled Hubbard model may not
    converge, and a larger ``EPS`` value is needed for an accurate energy.
    The RPA preset has a fixed number of Matsubara frequencies, ``Nmat``,
    which is too small at low temperature: check it for every calculation.
    """
    check_mode(mode)
    return copy.deepcopy(_PRESETS[mode])


def _electron_reasons(model):
    count = model.n_electrons
    if abs(count - round(count)) <= 1e-8:
        return []
    return ["UHFk needs an integer number of electrons, but n = {!r} on {} sites gives {:.12g}; "
            "the nearest possible value is n = {!r}".format(
                model.n, model.n_sites, count, round(count) / model.n_sites)]


def _rpa_reasons(model):
    out = []
    if model.T == 0:
        out.append("RPA needs a temperature T > 0")
    if not 0 < model.filling < 1:
        out.append("RPA needs a partly filled band, but n = {!r} is {}".format(
            model.n, "empty" if model.n == 0 else "completely filled"))
    return out


def supported_modes(model):
    """Which modes can run ``model``: a dict from the mode to the tuple of
    all reasons against it. An empty tuple means that
    :func:`hwave.model.write_input` can write the model for that mode.

    The keys are ``"UHFr"``, ``"UHFk"``, ``"RPA"``, ``"FLEX"``, and
    ``"RPA+eliashberg"`` and ``"FLEX+eliashberg"`` for a run followed by
    ``hwave_sc``. Only UHFk and RPA can be written so far; the others are
    reported as "not available yet".
    """
    out = {mode: (_NOT_YET,) for mode in MODES}
    out["UHFk"] = tuple(_electron_reasons(model))
    out["RPA"] = tuple(_rpa_reasons(model))
    return out
