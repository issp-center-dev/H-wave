"""Calling the code of the solvers without its side effects."""
import contextlib
import functools
import importlib
import logging
import pkgutil
import threading
import warnings

from hwave.check._report import Finding

#: The loggers of H-wave begin with these names.
_LOGGERS = ("qlms", "hwave", "run")


@functools.lru_cache(maxsize=None)
def _make_loggers():
    """Import the modules that a check can reach. A filter does not see the
    records of a child logger, so every logger has to exist before the filters
    are added."""
    import hwave.qlmsio
    import hwave.solver
    for package in (hwave.qlmsio, hwave.solver):
        for module in pkgutil.walk_packages(package.__path__, package.__name__ + "."):
            importlib.import_module(module.name)
    for name in ("qlms", "qlms.uhfr", "qlms.uhfk", "hwave_sc"):     # made by the code itself
        logging.getLogger(name)


@contextlib.contextmanager
def _captured():
    """The log records and the Python warnings of this thread, as a list of
    ``(levelno, text)``; they do not reach any handler. The configuration of
    the loggers stays as it is, and so do the records of other threads."""
    _make_loggers()
    entries = []
    thread = threading.get_ident()

    def keep(record):
        if record.thread != thread:
            return True
        entries.append((record.levelno, record.getMessage()))
        return False

    loggers = [logging.getLogger(name) for name in list(logging.root.manager.loggerDict)
               if name.split(".")[0].split("_")[0] in _LOGGERS]
    for logger in loggers:
        logger.addFilter(keep)
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            yield entries
        entries.extend((logging.WARNING, str(w.message)) for w in caught
                       if issubclass(w.category, (UserWarning, RuntimeWarning)))
    finally:
        for logger in loggers:
            logger.removeFilter(keep)


@contextlib.contextmanager
def profile_kept():
    """Leave the timing records of the solvers, printed when Python ends, as
    they were."""
    from hwave.solver import perf
    records = perf._perf_db_data
    saved = dict(records._db_count), dict(records._db_value)
    try:
        yield
    finally:
        for table, before in zip((records._db_count, records._db_value), saved):
            table.clear()
            table.update(before)


class Collector:
    """The remarks on an input for one ``program``."""

    def __init__(self, program):
        self.program = program
        self.findings = []
        self.checked = []
        self.not_checked = []

    def add(self, level, code, text, table="", key=None, file=None, suggestion=None):
        """``text`` gets the key and the file in front of it unless it names
        the file itself."""
        message = text
        if file is not None and str(file) not in text:
            message = "{}: {}".format(file, message)
        if key is not None:
            message = "[{}] {}: {}".format(table, key, message)
        if not any((f.level, f.message) == (level, message) for f in self.findings):
            self.findings.append(Finding(level, code, message, table, key,
                                         None if file is None else str(file), None,
                                         suggestion, self.program))

    def errors(self):
        return sum(f.level == "error" for f in self.findings)

    def call(self, function, *args, code="refused", table="", key=None, file=None, **kwargs):
        """``(True, result)`` of a call into a solver or a reader. When it
        raises or exits, the reason becomes an error and the result is
        ``(False, None)``. Warnings become findings in both cases."""
        place = dict(table=table, key=key, file=file)
        reason, result = None, None
        with _captured() as entries:
            try:
                result = function(*args, **kwargs)
            except MemoryError:
                reason = MemoryError
            except SystemExit:
                reason = ""
            except (ValueError, OSError, NotImplementedError) as error:
                reason = str(error) or type(error).__name__
            except Exception as error:      # a broken file met by unguarded code
                reason = "{} ({}: {})".format(
                    "the file does not have the expected format" if file is not None
                    else "the solver cannot use this input", type(error).__name__, error)
        for levelno, text in entries:
            if levelno == logging.WARNING:
                self.add("warning", "warned", text, **place)
        if reason is None:
            return True, result
        if reason is MemoryError:
            self.not_checked.append("{}: not enough memory".format(
                file or getattr(function, "__name__", "the solver")))
            return False, None
        logged = [text for levelno, text in entries if levelno > logging.WARNING]
        text = "\n".join(dict.fromkeys(logged + ([reason] if reason else [])))
        self.add("error", code, text or "the program stops here without a message", **place)
        return False, None
