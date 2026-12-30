.. highlight:: none

.. _Subsec:initial:

Initial file
~~~~~~~~~~~~~~~~~~~~

This file contains the values of Green's function
:math:`G_{ij\sigma_1\sigma_2}\equiv \langle c_{i\sigma_1}^\dagger c_{j\sigma_2}\rangle`
to be read for an initial configuration.
The unspecified elements are assumed to be zero.
The file format is the same as that of the file written by the keyword ``initial`` in
the ``file.output`` section. It has five header lines, unlike the ``green`` output file,
which cannot be used here without adding them.

An example of the file format is presented below.

::

    ===============================
    NCisAjs 1024
    ===============================
    ===============================
    ===============================
    0 0 0 0  0.9517526553947047  0.0
    0 0 1 0 -0.03971951040016314 0.0
    0 0 2 0  0.09202884754223833 0.0
    0 0 3 0 -0.039719448981075135 0.0
    0 0 4 0  0.09202884754219534 0.0
    0 0 5 0 -0.03971947216145664 0.0
    0 0 6 0  0.09202884753253462 0.0
    0 0 7 0  0.09202884754259735 0.0
    0 1 0 1  0.04824734460529617 0.0
    0 1 1 1  0.03971951040016307 0.0
    …

File format
^^^^^^^^^^^

-  Line 1: Header

-  Line 2: ``[ncisajs] [count]``

-  Lines 3-5: Header

-  Lines 6-: ``[i] [s1] [j] [s2]  [v.real] [v.imag]``

Parameters
^^^^^^^^^^

-  ``[ncisajs]``

   **Type :**
   String (blank is not allowed)

   **Description :**
   An arbitrary keyword for the total number of the elements.

-  ``[count]``

   **Type :**
   Integer (blank is not allowed)

   **Description :**
   An integer giving the total number of the elements in the file.

-  ``[i]``, ``[j]``

   **Type :**
   Integer

   **Description :**
   An integer giving a site index (:math:`0 \le i, j < {\rm Nsite}`).

-  ``[s1]``, ``[s2]``

   **Type :**
   Integer

   **Description :**
   An integer giving a spin index: either 0 (up-spin) or 1 (down-spin).

-  ``[v.real]``, ``[v.imag]``

   **Type :**
   Float

   **Description :**
   Values for the real and imaginary parts of
   :math:`\langle c_{i\sigma_1}^{\dagger} c_{j\sigma_2}^{\phantom{\dagger}} \rangle`,
   respectively.

Usage rules
^^^^^^^^^^^

-  Headers cannot be omitted.

-  The program is terminated with error if there are duplicated entries.

-  The program is terminated with error when the number of entries is different from ``[count]``.

-  The program is terminated with error if a site index or a spin index is outside the range
   of the defined values.

-  The program is terminated with error if the Green's function is not Hermitian,
   :math:`\langle c_{i\sigma_1}^\dagger c_{j\sigma_2}\rangle = \langle c_{j\sigma_2}^\dagger c_{i\sigma_1}\rangle^*`.
   Give both elements.


.. raw:: latex

   \newpage
