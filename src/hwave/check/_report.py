"""The result of a check."""
from dataclasses import dataclass
from typing import Optional


@dataclass(frozen=True)
class Finding:
    """One remark on an input."""
    #: ``"error"`` (the program refuses the input, or would compute with wrong
    #: data), ``"warning"`` or ``"info"``
    level: str
    #: the kind of problem, e.g. ``"missing-file"``; does not change
    code: str
    #: the explanation in English; may change
    message: str
    #: the table, e.g. ``"mode.param"``; ``""`` is the top level or no table
    table: str = ""
    #: the key in that table
    key: Optional[str] = None
    #: the file that has to be changed
    file: Optional[str] = None
    #: the line in ``file``, counted from 1, when it is known
    line: Optional[int] = None
    #: the name that was probably meant
    suggestion: Optional[str] = None
    #: the command that would meet the problem, e.g. ``"hwave_sc"``
    program: Optional[str] = None


@dataclass(frozen=True)
class CheckReport:
    """What :func:`hwave.check.validate` found."""
    #: the input file
    path: str
    #: the commands the input was checked for
    programs: tuple
    #: every :class:`Finding`
    findings: tuple
    #: what was checked, in words
    checked: tuple
    #: what was not checked, and why
    not_checked: tuple

    @property
    def ok(self):
        """True when no finding is an error. It does not mean that the input
        is right: see ``checked`` and ``not_checked``."""
        return not any(finding.level == "error" for finding in self.findings)
