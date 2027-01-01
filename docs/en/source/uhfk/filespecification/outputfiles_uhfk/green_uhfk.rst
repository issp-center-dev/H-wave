.. highlight:: none

.. _Subsec:green_uhfk:

green
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The one-body Green's function
:math:`\langle c_{i\sigma_1}^{\dagger}c_{j\sigma_2}^{\phantom{\dagger}}\rangle`
calculated by the wave-number space UHF method is exported in NumPy zip (npz) format. 
Using the string (referred to as *green_str*) specified by the keyword ``green``
in ``file.output`` section in the parameter file,
the filename is chosen as *green_str*\ ``.npz``.

The data is bound to the key ``green``. The data format is a numpy ndarray
with the layout ``ndarray(r, s, a, t, b)``, where

- ``r`` denotes a linearized index of translation vector :math:`[r_x\ r_y\ r_z]`,
  where the indices are packed into ``r`` by ``r`` :math:`= r_z + N_z \cdot (r_y + N_y r_x)`.
- ``a``, ``b`` denote the indices of the orbitals :math:`\alpha, \beta`,
- ``s``, ``t`` denote the indices of the spins :math:`\sigma_1, \sigma_2`.

The element is
:math:`G(r,s,a,t,b) = \langle c_{\vec{r}\,\alpha\sigma_1}^{\dagger} c_{\vec{0}\,\beta\sigma_2}^{\phantom{\dagger}}\rangle`,
that is, :math:`\vec{r} = \vec{R}_i - \vec{R}_j` is the cell of the creation operator seen
from the cell of the annihilation operator, modulo ``CellShape``.

With ``enable_spin_orbital = true`` the array keeps five axes, but ``s`` and ``t`` have length 1
and ``a``, ``b`` are the spin-orbital indices :math:`2\alpha + \sigma` (the order of the Transfer file, starting from 0).

The key ``momentum_convention`` holds the string ``"e_plus_ikR"``: the Hamiltonian in the
wave-number space is :math:`H(\vec{k}) = \sum_{\vec{R}} H(\vec{R})\,e^{+i\vec{k}\cdot\vec{R}}`.

The keys ``uhfk_cellshape``, ``uhfk_subshape`` and ``uhfk_spin_orbital`` record the
``CellShape``, ``SubShape`` and ``enable_spin_orbital`` of the run. UHFk (``initial``) and RPA
(``green_init``) refuse a file whose ``CellShape`` or ``enable_spin_orbital`` differs. Files written by
older versions without a sublattice do not have these keys; they are read without this check.
UHFk can read a file written without a sublattice with any ``SubShape``; RPA reads it only in a
run without a ``SubShape``.

The output can be used as an initial configuration of the Green's function
specified by the keyword ``initial`` in ``file.input`` section.

When the sublattice is considered,
the Green's function in unit of the sublattice is also stored with the key ``green_sublattice``.
The indices of the data are regarded as those of the sublattice.
In this case the file also carries the key ``green_convention`` with the value
``green_slot_first``, which records the fold-sign convention of the ``green`` key
so that it can be folded back unambiguously (e.g. when reused as RPA ``green_init``).
UHFk refuses such a file when its ``SubShape`` differs. RPA reads
``green_sublattice`` directly when its settings are the same. When its ``SubShape`` differs,
RPA reads ``green``, and only if the state keeps the translation symmetry of the original
lattice within :math:`10^{-3}`.

The following code is an example for reading the data from the output file.

.. code-block:: python

    import numpy as np
    data = np.load("green.dat.npz")
    green = data["green"]
