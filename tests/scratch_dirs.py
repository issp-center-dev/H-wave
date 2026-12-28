"""Scratch directories of the test fixtures, private to the test process.

Two test runs on one machine (another checkout, another branch) must not
write their fixtures into the same directory: one run could then read the
files of the other. :func:`scratch_dir` gives a path under a temporary
directory made for this process and removed when it exits.
"""
import atexit
import os
import shutil
import tempfile

_ROOTS = {}


def _remove(root, pid):
    if os.getpid() == pid:          # not in a forked child
        shutil.rmtree(root, ignore_errors=True)


def scratch_dir(name):
    """``<temporary directory of this process>/<name>``: the same path for
    the same ``name`` throughout one process, another one in every other
    process. The directory ``name`` itself is not created."""
    pid = os.getpid()
    if pid not in _ROOTS:
        _ROOTS[pid] = tempfile.mkdtemp(prefix="hwave_tests_")
        atexit.register(_remove, _ROOTS[pid], pid)
    return os.path.join(_ROOTS[pid], name)
