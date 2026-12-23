.. highlight:: none

.. _subsec:scf_status_flex.dat:

scf_status (FLEX)
~~~~~~~~~~~~~~~~~

The convergence status of the self-consistent (SCF) loop of a FLEX run:
whether it converged, the last residual, the convergence threshold and the
number of steps. It is the same file, in the same format (version 1), as
the one written by the UHF solvers (see :ref:`subsec:scf_status_uhfk.dat`),
with one additional line, ``sigma_max_im_eigenvalue``, that tells whether
the final self-energy is causal.
The file is written by default as ``scf_status.dat`` in the output
directory, after every other result file of the run, and also when the
loop did not converge. A save that fails part-way (for example a full disk)
therefore leaves no new status file. Its name is set by the keyword ``scf_status`` in the
``file.output`` section; ``scf_status = ""`` disables it. The RPA solver is
not self-consistent and does not write this file.

An example of the file is shown as follows (the FLEX tutorial
``docs/tutorial/Hubbard/FLEX/1orb``; the last digits of ``residual`` and
``sigma_max_im_eigenvalue`` can differ between platforms and NumPy
versions).

::

    format_version = 1
    solver = FLEX
    converged = true
    residual = 9.241239264910247e-07
    eps = 1e-06
    iterations = 64
    iteration_max = 100
    residual_definition = relative_frobenius:flex_sigma
    note =
    sigma_max_im_eigenvalue = -0.05508510078822832

File format
^^^^^^^^^^^

Each line is exactly ``key = value`` followed by a newline, with one space
on each side of ``=`` and no other padding. The keys always appear in the
order below. An empty value leaves the line as ``key =`` followed by one
space and the newline (for example ``note =`` in an ordinary run).

-  ``format_version = 1``

-  ``solver = FLEX``

-  ``converged = [converged]``

-  ``residual = [residual]``

-  ``eps = [eps]``

-  ``iterations = [iterations]``

-  ``iteration_max = [iteration_max]``

-  ``residual_definition = [residual_definition]``

-  ``note = [note]``

-  ``sigma_max_im_eigenvalue = [sigma_max_im_eigenvalue]`` (absent when no
   SCF step was performed, and in the files of versions that did not write
   it)

Parameters
^^^^^^^^^^

-  ``[converged]``

   **Type :**
   ``true`` or ``false``

   **Description :**
   ``true`` when the loop stopped because it converged. The criterion
   depends on the run (see ``[residual_definition]``).

-  ``[residual]``

   **Type :**
   Float (Python ``repr`` of the value, full precision), or ``nan``

   **Description :**
   The residual of the last completed step, computed before mixing. Its
   definition depends on the run (see below). ``nan`` when no step was
   performed, or when the residual of the last step was not finite (see
   ``[note]``).

-  ``[eps]``

   **Type :**
   Float

   **Description :**
   The convergence threshold (``EPS`` in ``mode.param``). A float ``EPS``
   below 1 is the threshold itself; otherwise the threshold is
   :math:`10^{-\mathrm{EPS}}`.

-  ``[iterations]``

   **Type :**
   Integer

   **Description :**
   The number of completed SCF steps, the converged step included.

-  ``[iteration_max]``

   **Type :**
   Integer

   **Description :**
   ``IterationMax`` of ``mode.param``.

-  ``[residual_definition]``

   **Type :**
   String

   **Description :**
   Which residual ``[residual]`` is, and with it the convergence rule. It
   is one of the two names below, according to the run.

-  ``[note]``

   **Type :**
   String (may be empty)

   **Description :**
   Empty for an ordinary run. Otherwise one of:

   - ``no SCF step performed``: ``IterationMax = 0`` (see below);
   - ``residual not finite after step <n>``: the residual of the last
     completed step ``<n>`` was NaN or infinite; ``residual`` is then
     ``nan`` and ``converged`` is ``false``.

-  ``[sigma_max_im_eigenvalue]``

   **Type :**
   Float (Python ``repr`` of the value, full precision), or ``nan``

   **Description :**
   The largest eigenvalue of
   :math:`[\Sigma(\mathbf{k}, i\omega_n) - \Sigma(\mathbf{k}, i\omega_n)^\dagger]/2i`
   over the spin blocks, :math:`\mathbf{k}` and the positive Matsubara
   frequencies of the final self-energy, in the energy unit of the input.
   ``nan`` when it could not be evaluated. See :ref:`flex_causality`.

The residual and the convergence rule
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Plain runs** (neither ``flex_hartree_fock`` nor
``longitudinal_bond_channels``): ``residual_definition =
relative_frobenius:flex_sigma``. The residual is

.. math::

   R = \frac{\lVert \Sigma_{\rm new} - \Sigma_{\rm old} \rVert_F}
            {\lVert \Sigma_{\rm new} \rVert_F},

over the whole self-energy array (the bare difference
:math:`\lVert \Sigma_{\rm new} - \Sigma_{\rm old} \rVert_F` when
:math:`\lVert \Sigma_{\rm new} \rVert_F < 10^{-30}`). The run is converged
when :math:`R < \mathrm{eps}` after a step; one such step is enough.

**Runs with** ``flex_hartree_fock`` **or** ``longitudinal_bond_channels``:
``residual_definition = flex_max_sigma_green_component``. Each step
computes three residuals, all before mixing: the relative change of the
self-energy :math:`\Sigma` (the same quantity as above), the relative change
of the Green function :math:`G`, and the relative change of the two
components of the split self-energy (static and fluctuating part). The
file's ``residual`` is the largest of the three, or ``nan`` when any of
them is not finite. The run is converged only after **three consecutive
steps** in which all three residuals are below ``eps``. The status file
records the outcome (``converged``), not this count, so a run that stops at
``IterationMax`` with ``residual < eps`` can still be ``converged = false``:
this is valid, and the file is not inconsistent.

**With** ``flex_stoner_cap``, a step on a scaled interaction does not count as
converged in either kind of run. A run whose self-energy settles on one stops
there, with ``residual < eps``, ``converged = false``, usually fewer than
``iteration_max`` iterations and an empty ``note``; the log has a WARNING with
the reason. None of its results should be used (``sigma`` and
``green`` belong to the scaled interaction, and the susceptibilities are past
the RPA pole), so test ``converged``, not ``residual``; see ``flex_stoner_cap`` in
:ref:`Ch:Config_rpa` for what to try next.

On the IR basis (``matsubara_basis = "ir"``) the three residuals are taken
over the sparse IR nodes, which count evenly, instead of the ``Nmat``
uniform frequencies, so the same ``eps`` is not the same criterion as on
the uniform grid.

.. _flex_causality:

Causality of the final self-energy
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The self-energy of a physical solution is causal: no eigenvalue of
:math:`[\Sigma(\mathbf{k}, i\omega_n) - \Sigma(\mathbf{k}, i\omega_n)^\dagger]/2i`
is positive at :math:`\omega_n > 0`. The FLEX equations also have
self-consistent solutions that violate this condition, and the loop can
converge to one of them; ``converged`` and ``residual`` do not show it.
Every run with at least one SCF step, converged or not, therefore writes the
largest of these eigenvalues as ``sigma_max_im_eigenvalue``:

-  **Negative or zero**: causal. The value is close to zero in many correct
   runs, because the maximum is usually reached near the largest frequency of
   the grid, where the self-energy is small; it does not measure how good the
   solution is.

-  **Positive (beyond rounding)**: the solution is not causal and therefore not physical. The
   run logs one WARNING when the value exceeds :math:`10^{-8}` of the
   largest :math:`|\Sigma|` at the positive frequencies (with
   ``flex_hartree_fock``, of its frequency-dependent part); a smaller positive
   value is rounding. No result is changed and all files are written, but
   they should not be used. A run that stopped before convergence can also
   be in a transient that later iterations leave.

-  ``nan``: the value could not be evaluated, or the self-energy is not
   finite. The run logs a WARNING.

To reach the causal solution, start from the causal solution at a higher
temperature (``sigma_init``) and lower the temperature in steps, checking the
value at every step. If the run used ``mixing_scheme = "anderson"``,
``"linear"`` may also avoid the non-causal solution, but it is no guarantee:
from :math:`\Sigma = 0` at strong coupling and low temperature linear mixing
can end on one as well. Which solution such a start reaches depends on
``Mix`` irregularly; a smaller ``Mix`` is not safer. With few Matsubara
frequencies, a ``coeff_tail`` other than ``0.0`` (the default) or ``1.0`` can
make the solution itself non-causal; the remedy is then one of these two
values.

If the first iterations pass the RPA pole (a Stoner factor of 1 or larger in
the log), ``flex_stoner_cap = 0.98`` keeps them below it and usually leads directly
to the causal solution; it is no guarantee either.

On the IR basis the value is taken on the sampling nodes, where the
self-energy is computed, and not on the uniform grid of ``sigma.npz``. The
static (Hartree-Fock) part of the self-energy is Hermitian and does not
contribute.

Invariants
^^^^^^^^^^

-  ``eps`` is finite and positive.

-  :math:`0 \le` ``iterations`` :math:`\le` ``iteration_max``.

-  If ``iterations`` > 0, ``residual`` is finite and non-negative, or it is
   ``nan`` together with the note ``residual not finite after step <n>``.

-  If ``converged = true``, then ``iterations`` > 0 and ``residual`` <
   ``eps``. The converse does not hold for the runs with
   ``flex_hartree_fock`` or ``longitudinal_bond_channels`` (three
   consecutive steps are needed), nor for the runs with ``flex_stoner_cap``.

-  If ``iterations = 0``, then ``converged = false`` and ``residual = nan``,
   and the line ``sigma_max_im_eigenvalue`` is absent. Otherwise its value,
   if the line is present, is finite or ``nan``, never infinite.

Runs without any SCF step
^^^^^^^^^^^^^^^^^^^^^^^^^

With ``IterationMax = 0``, the status file is written with
``iterations = 0``, ``converged = false``, ``residual = nan`` and the note
``no SCF step performed``. What else is written depends on the run.

-  A plain run writes **only** ``scf_status.dat``. ``energy``, ``green``,
   ``sigma``, the susceptibilities and the other outputs are not written.
   With ``scf_status = ""`` nothing at all is written. Earlier versions
   stopped with ``KeyError: 'chi0q'`` in this case (part of issue #381).

-  A run with ``flex_hartree_fock`` or ``longitudinal_bond_channels``
   also writes ``energy``, ``green`` and ``sigma`` of the start state, as
   before. The last-map outputs (``chi0q``, ``chiq_s``, ``chiq_c``,
   ``chiq`` and the bond archive) are omitted, because no step produced
   them.

In every FLEX run ``IterationMax`` must be an integer >= 0. A negative
number, a float (``0.5``, and also ``100.0`` or ``1e3``), a string (``"0"``)
or a boolean stops the run with an error before any calculation, and
nothing is written. Earlier versions checked this only with
``flex_hartree_fock`` or ``longitudinal_bond_channels``; a plain run
converted the value to an integer (issue #381). ``hwave.results.read_scf_status``
refuses an input with such a value. The other FLEX readers of the package
refuse it when there is no status file; with a status file they emit a
warning and read the files. To read the outputs of such an earlier run,
change ``IterationMax`` in the input file to the integer. A partly
finished ``hwave_tsweep`` whose input has such a value cannot be resumed;
start it again in a new ``output_dir``.

Stale files after a failed run
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A solve that raises an error (for example a failed chemical-potential
search, or a non-finite value in a run with ``flex_hartree_fock``) writes
no result file, and removes none. The status file of an earlier run in the
same output directory therefore **stays**. Use one output directory
(``path_to_output``) per parameter point, so that a file left over from
another run is never read as the result of this one.

``hwave.results.read_scf_status`` catches the common mismatches, but not all
of them:

-  It refuses a status file whose ``solver`` or ``residual_definition`` is
   not that of the input, and, for ``read_scf_status`` itself, one whose
   ``eps`` or ``iteration_max`` differs from the input. The other FLEX
   readers of the package only emit a warning for a differing ``EPS`` or
   ``IterationMax``, and read the file.

-  For a run with ``flex_hartree_fock`` or ``longitudinal_bond_channels``
   it also compares the file with the convergence record stored in every
   archive present (``green``, ``sigma``, the susceptibilities and the bond
   archive) and refuses the files as coming from different runs when any
   of them disagrees.

-  It does **not** detect a changed ``T``, ``U`` or filling. A plain run has
   no archive record to compare with.

Some ``EPS`` values are accepted by the solver but give the reader no
threshold to compare with (a float ``EPS <= 0``, a string such as ``"6"``,
or a boolean). The status file of such a run is written, but
``read_scf_status`` refuses it; the other FLEX readers emit a warning and
read the run's files.

How the file is read
^^^^^^^^^^^^^^^^^^^^

``hwave.results.read_scf_status`` returns the causality value as
``meta["sigma_max_im_eigenvalue"]``; the key is missing for a file without
that line, which is read as before.

``hwave.results.read_scf_status`` uses the status file as the source of a
FLEX run (``source_kind = "scf_status"``). Outputs written before FLEX wrote
the file, and runs with ``scf_status = ""``, are read as before: a run with
``flex_hartree_fock`` or ``longitudinal_bond_channels`` from the
convergence record in its archives, any other run is ``unknown``
(its convergence is only in the run log).

.. note::

   The key name ``scf_status`` is matched exactly, like the other keys of
   ``file.output``: ``SCF_Status`` is not the same key. Its value must be a
   string, and the status file must not be the same file as another result
   file of the run. Files are compared as they are written: after resolving
   the path and symbolic links, ignoring case on every platform
   (``Energy.dat`` is ``energy.dat``), with the ``.npz`` that NumPy appends
   and with the default names (``chiq_s``, ``chiq_c``, ``longitudinal_bond``
   and the pairing outputs). The check covers every name the solver can
   write, also the outputs that a given configuration does not produce. An
   input in which another output is named like the status file (for example
   ``energy = "scf_status.dat"``) is refused before any calculation starts:
   set ``scf_status`` to another name, or to ``""``. The status file of a
   UHF run and that of a FLEX run in one ``path_to_output`` overwrite each
   other, and the reader refuses the mismatch (``solver 'FLEX', but the
   input is a UHFk run``); keep one output directory per run.
