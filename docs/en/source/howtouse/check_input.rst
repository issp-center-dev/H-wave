.. _check_input:

***********************************
Checking an input before the run
***********************************

``hwave_check`` reads an input file, and the files it names, and reports what
the programs would refuse or warn about. It runs no calculation and writes no
file.

.. code-block:: bash

   $ hwave_check input.toml

Start it in the directory in which you will start the calculation: the programs
take the file names of an input relative to the current directory. Only
``hwave_tsweep`` takes ``path_to_input`` relative to the directory of the input
file. Instead of the file you can give a directory that holds exactly one
``.toml`` file.

For example, with a misspelled key, a number in quotes and a missing file in the
input of the RPA tutorial (``docs/tutorial/Hubbard/RPA``), the output is::

   input.toml: checked for hwave
     error: line 12: [mode.param] unknown key 'Nmatt'. Did you mean 'Nmat'?
     error: line 8: [mode.param] T must be a number, got '0.5'. Remove the quotes.
     error: [file.input.interaction] CoulombInter: ./coulombinter.dat: no such file.
   Checked:
     - the TOML syntax
     - the names of the sections and keys, and the values
     - the input files exist and can be read
   Not checked:
     - the settings against the contents of the files: the files have errors
   3 error(s), 0 warning(s)

An input without problems ends with ``no problems found by these checks``. This
is a statement about the listed checks only. What is under ``Not checked`` may
still stop the run, and no check tells whether a calculation converges or its
result is meaningful.

.. _check_input_programs:

Programs
========

An input file can serve several programs. ``hwave_check`` chooses them from the
sections:

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Section in the input
     - Checked for
   * - ``[continuation]``
     - ``hwave_tsweep``
   * - ``[eliashberg]``, without ``[continuation]``
     - ``hwave`` and ``hwave_sc``
   * - Neither
     - ``hwave``

The option ``--program`` names one program instead. With
``--program hwave_sc`` a missing result of the preceding RPA or FLEX run is a
warning; without the option it is only noted, because ``hwave`` will write it.

What is checked
===============

- The TOML syntax.
- The names of the sections and keys, and every value, as the programs do at
  their start (:ref:`troubleshooting_toml`).
- The input files: each exists, can be read, and has finite numbers.
- The settings and the contents of the files together:

  - sites, spins and orbitals of the files are within the range of the model;
  - Hermiticity of the one-body terms. UHFr and UHFk treat a violation as
    ``strict_hermite`` says. RPA, FLEX and ``hwave_sc`` do not check a
    ``Transfer`` with seven columns themselves, and it is a warning here. In a
    ``Transfer`` with nine columns or in ``Extern`` it is an error;
  - the number of electrons fits into the states;
  - ``calc_scheme`` and the pairing options support the given interactions;
  - an archive of an earlier run has the array that is read from it. When it
    records another ``Nmat`` or temperature, there is a warning;
  - with ``[continuation] resume = true``, the output directory has a sweep that
    these settings can resume.

UHFr and UHFk are checked up to the point where their iteration starts. RPA,
FLEX and ``hwave_sc`` allocate large arrays early, so some of their own checks
are left to the run, and the output says so under ``Not checked``.

With ``--no-files`` only the TOML file itself is read.

Levels and exit status
======================

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Level
     - Meaning
   * - ``error``
     - The program refuses the input, or fails later.
   * - ``warning``
     - The program runs, but may do something you do not expect.
   * - ``info``
     - A note, for example about a file that an earlier step has to write.

The exit status is 0 without errors, 1 with at least one error, and 2 when there
is no input to read. Warnings do not change it, so a job script can use

.. code-block:: bash

   hwave_check input.toml && hwave input.toml

``--json`` prints the same report as JSON for other programs. It also has
``ok``, and it lists a finding once for each program.

From Python
===========

.. code-block:: python

   from hwave.check import validate

   report = validate("input.toml")
   if not report.ok:
       for finding in report.findings:
           print(finding.level, finding.line, finding.message)

``validate(path, program=None, *, files=True)`` has the same choices as the command.
The report has these attributes:

- ``findings``: each with ``level``, ``code``, ``message``, ``table``, ``key``,
  ``file``, ``line``, ``suggestion`` and ``program``. ``code`` is a short name of
  the kind of problem, such as ``"unknown-key"`` or ``"missing-file"``; use it
  rather than the text of the message.
- ``ok``: true when no finding is an error.
- ``path``: the TOML file that was checked.
- ``programs``, ``checked`` and ``not_checked``: what the output of the command
  lists.

Problems of the input do not raise an exception. ``OSError`` is raised when the
input cannot be read, and ``ValueError`` for an unknown ``program``. Do not call
``validate`` while another thread of the same process runs a calculation.
