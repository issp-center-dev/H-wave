"""The optional dependencies of :mod:`hwave.results` (the extras of H-wave).

The core of ``hwave.results`` needs none of them. A feature that does calls
:func:`check_extra` before it starts any work: the installed versions are
read from the package metadata (nothing is imported) and every distribution
that is missing, too old, too new or has an unreadable version is reported
in one ``ImportError`` with the command that installs the whole extra.
:func:`require` then imports a module of the extra.

The ranges are those of ``pyproject.toml`` (a test keeps the two equal).
"""
import importlib
import re
from importlib import metadata

#: the distributions of each extra
EXTRAS = {"export": ("h5netcdf", "h5py", "xarray", "pandas"), "plot": ("matplotlib",)}

#: the lowest supported release of each distribution (inclusive)
FLOORS = {"xarray": (2024, 6), "h5netcdf": (1, 8, 0), "h5py": (3, 11),
          "pandas": (2, 2, 2), "matplotlib": (3, 8, 4)}

#: the first unsupported release of each distribution (exclusive, its pre-
#: and development releases excluded too, as pip does). The caps of xarray
#: and pandas only keep out releases younger than two weeks when this
#: version was prepared; they are raised once those releases are verified
CAPS = {"xarray": (2026, 12), "h5netcdf": (2,), "h5py": (4,), "pandas": (3, 1, 2),
        "matplotlib": (4,)}

#: a note added to the message of an extra
_NOTES = {"export": ' fmt="npz" needs no optional package.'}

#: the version grammar of the comparison without ``packaging`` (anything else
#: is unreadable and satisfies no requirement)
_VERSION = re.compile(
    r"^(?P<release>\d+(?:\.\d+)*)"
    r"(?:(?P<pre>a|b|rc)(?P<pre_n>\d+))?"
    r"(?:\.post(?P<post>\d+))?"
    r"(?:\.dev(?P<dev>\d+))?"
    r"(?:\+(?P<local>[A-Za-z0-9]+(?:\.[A-Za-z0-9]+)*))?$")

_PRE_RANK = {"a": 0, "b": 1, "rc": 2}
_INF = float("inf")


def _dotted(release):
    return ".".join(str(n) for n in release)


def _range(name):
    return ">={},<{}".format(_dotted(FLOORS[name]), _dotted(CAPS[name]))


def _spec(name):
    return name + _range(name)


def _strip(release):
    release = tuple(release)
    while len(release) > 1 and release[-1] == 0:
        release = release[:-1]
    return release


def _fallback_key(text):
    """The sort key of ``text`` under the grammar above, or None when it does
    not match: the release (trailing zeros dropped), then ``.devN`` without
    a pre-release < ``aN`` < ``bN`` < ``rcN`` < the release < ``.postN``, a
    ``.devN`` of a pre- or post-release just below it; ``+local`` ignored."""
    match = _VERSION.match(text)
    if match is None:
        return None
    release = _strip(int(n) for n in match["release"].split("."))
    pre, post, dev = match["pre"], match["post"], match["dev"]
    if pre is not None:
        pre_key = (_PRE_RANK[pre], int(match["pre_n"]))
    elif dev is not None and post is None:
        pre_key = (-1, 0)
    else:
        pre_key = (3, 0)
    post_key = -1 if post is None else int(post)
    dev_key = _INF if dev is None else int(dev)
    return (release, pre_key, post_key, dev_key)


def _release_key(release):
    return (_strip(release), (3, 0), -1, _INF)


def _compare(text, floor, cap):
    """``(at or above floor, below cap)`` for the version ``text``, or None
    when it cannot be read. ``packaging.version`` is used when it can be
    imported, the grammar of this module otherwise. "Below cap" follows
    pip's exclusive ``<cap`` (PEP 440): a pre-release or development
    release of the cap itself (``2.0.0rc1``, ``2.0.0.dev3`` for the cap
    ``2``) is not below it, although it sorts before it. The fallback grammar is
    stricter than ``packaging`` for some forms that ``packaging`` normalises
    (e.g. ``"2.0rc"``, ``"1.0RC1"``, surrounding spaces): it refuses them as
    unreadable, by design. A value that is not a ``str`` (``None`` from a
    distribution without a version field) is unreadable on both paths."""
    if not isinstance(text, str):
        return None
    try:
        import packaging.version as pv
    except ImportError:
        pv = None
    if pv is not None:
        try:
            version = pv.Version(text)
        except pv.InvalidVersion:
            return None
        below = version < pv.Version(_dotted(cap)) and not (
            version.is_prerelease and _strip(version.release) == _strip(cap))
        return (version >= pv.Version(_dotted(floor)), below)
    key = _fallback_key(text)
    if key is None:
        return None
    # the release alone decides: a version of the cap's release that sorts
    # before the cap is one of its pre- or development releases
    return (key >= _release_key(floor), key[0] < _strip(cap))


def _hint(extra, names):
    return 'Install them with: pip install -U {} (or pip install "hwave[{}]").{}'.format(
        " ".join('"{}"'.format(_spec(name)) for name in names), extra,
        _NOTES.get(extra, ""))


def _distributions(extra):
    try:
        return EXTRAS[extra]
    except KeyError:
        raise ValueError("unknown extra {!r} (known: {})".format(
            extra, ", ".join(sorted(EXTRAS)))) from None


def check_extra(extra: str, *, feature: str) -> None:
    """Raise one ImportError naming every distribution of ``extra`` that is
    missing, older than its floor, at or above its cap, or whose version
    cannot be read; ``feature`` names what needs them. Nothing is imported.
    ValueError for an unknown extra."""
    problems, names = [], []
    for name in _distributions(extra):
        try:
            text = metadata.version(name)
        except metadata.PackageNotFoundError:
            problems.append("{} is missing".format(name))
            names.append(name)
            continue
        verdict = _compare(text, FLOORS[name], CAPS[name])
        if verdict is None:
            problems.append("{} version {!r} cannot be read".format(name, text))
        elif not verdict[0]:
            problems.append("{} {} is older than {} (supported: {})".format(
                name, text, _dotted(FLOORS[name]), _range(name)))
        elif not verdict[1]:
            problems.append("{} {} is newer than this version of H-wave supports "
                            "(supported: {})".format(name, text, _range(name)))
        else:
            continue
        names.append(name)
    if problems:
        raise ImportError("{} needs the optional packages of hwave[{}]: {}. {}".format(
            feature, extra, "; ".join(problems), _hint(extra, names)))


def require(module: str, *, extra: str, feature: str):
    """Import and return ``module`` (a module of ``extra``); an ImportError
    is re-raised naming the module that could not be imported, with the
    install command of the extra."""
    names = _distributions(extra)
    try:
        return importlib.import_module(module)
    except ImportError as exc:
        missing = exc.name or module
        raise ImportError("{} needs the optional packages of hwave[{}]: {} cannot be "
                          "imported ({}). {}".format(feature, extra, missing, exc,
                                                     _hint(extra, names)),
                          name=missing) from exc
