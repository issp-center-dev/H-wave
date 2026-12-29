.. highlight:: none

.. _algorithm_eliashberg:

Linearized Eliashberg equation
================================

Overview
*****************************

The linearized Eliashberg equation solver (``hwave_sc``) analyzes
superconducting instabilities by solving the eigenvalue problem
of the linearized gap equation within the RPA framework.
The superconducting transition temperature :math:`T_c` is determined
by the condition that the leading eigenvalue reaches :math:`\lambda = 1`.

The algorithm proceeds in the following steps:

1. Compute or load the bare susceptibility :math:`\hat{X}^{(0)}(\mathbf{q})`.
2. Construct the non-interacting Green's function :math:`G(\mathbf{k}, i\omega_n)`.
3. Build the RPA pairing vertex :math:`V(\mathbf{q})`.
4. Solve the linearized Eliashberg equation for the leading eigenvalue.

.. seealso::

   :doc:`rpa_flex_equivalence` records, for a set of small reference
   inputs, which configurations the FLEX solver and the RPA solver each
   accept, and how closely the susceptibilities of the two agree where
   both run.


Green's function
*****************************

The non-interacting one-body Hamiltonian in k-space is obtained
by Fourier transformation of the hopping integrals:

.. math::

   \varepsilon_{\alpha\beta}(\mathbf{k})
   = \sum_{\mathbf{R}} t^{\alpha\beta}_{\mathbf{R}}\,
     e^{i\mathbf{k}\cdot\mathbf{R}}

Diagonalizing the Hamiltonian at each k-point:

.. math::

   \sum_\beta \varepsilon_{\alpha\beta}(\mathbf{k})\, u_{\beta m}(\mathbf{k})
   = \xi_m(\mathbf{k})\, u_{\alpha m}(\mathbf{k})

the non-interacting Green's function is given by

.. math::

   G_{\alpha\beta}(\mathbf{k}, i\omega_n)
   = \sum_{m} \frac{u_{\alpha m}(\mathbf{k})\, u^*_{\beta m}(\mathbf{k})}
                    {i\omega_n - (\xi_m(\mathbf{k}) - \mu)}

where :math:`\omega_n = \pi(2n+1)/\beta` are the fermionic Matsubara frequencies,
:math:`\mu` is the chemical potential determined by the filling condition,
and :math:`\beta = 1/T` is the inverse temperature.


Pairing vertex
*****************************

Simple mode
-----------------------------

When only ``CoulombIntra`` (:math:`U`) and ``CoulombInter`` (:math:`V`)
are present, the pairing vertex is computed using the spin (:math:`W_s`)
and charge (:math:`W_c`) channels. :math:`U` and :math:`V` enter as the
symmetrised reading of the declaration file -- the mean with the
reversed-bond partner :math:`(R, a, b) \leftrightarrow (-R, b, a)` --
matching every other route in the package: real declarations that contain both directions are
read unchanged, bit for bit; a Hermitian-closed complex pair has its
inert imaginary part folded to the real coefficient. (Since version 2.0 a one-sided declaration
-- an entry with no Hermitian partner -- is rejected at read time, so
only closed files reach this point; earlier versions of the simple mode
read a one-sided file with the raw one-sided phase.):

.. math::

   W_s = -U, \qquad W_c = U + 2V

The RPA susceptibilities are

.. math::

   \hat{X}^s(\mathbf{q}) = \left[\hat{I} + \hat{X}^{(0)}(\mathbf{q})\, \hat{W}_s\right]^{-1} \hat{X}^{(0)}(\mathbf{q})

.. math::

   \hat{X}^c(\mathbf{q}) = \left[\hat{I} + \hat{X}^{(0)}(\mathbf{q})\, \hat{W}_c\right]^{-1} \hat{X}^{(0)}(\mathbf{q})

The singlet pairing vertex is

.. math::

   V^S_{\alpha\beta}(\mathbf{q})
   = \frac{1}{2}(W_c - W_s)_{\alpha\beta}
     + \frac{3}{2} (W_s\, X^s\, W_s)_{\alpha\beta}
     - \frac{1}{2} (W_c\, X^c\, W_c)_{\alpha\beta}

and the triplet pairing vertex is

.. math::

   V^T_{\alpha\beta}(\mathbf{q})
   = \frac{1}{2}(W_c + W_s)_{\alpha\beta}
     - \frac{1}{2} (W_s\, X^s\, W_s)_{\alpha\beta}
     - \frac{1}{2} (W_c\, X^c\, W_c)_{\alpha\beta}

The bare (first-order) terms are :math:`\tfrac12(W_c - W_s) = U + V` in the
singlet channel and :math:`\tfrac12(W_c + W_s) = V` in the triplet channel:
the on-site :math:`U` acts only on the singlet, not on the equal-time triplet.


General mode (S/C matrix formulation)
-----------------------------------------

When ``Hund`` (:math:`J`), ``Exchange`` (:math:`J'`),
``Ising`` (:math:`I`), or ``PairHop`` (:math:`P`) interactions
are present, the solver uses the generalized :math:`S`/:math:`C` matrix
formulation [1]_.

The :math:`S` and :math:`C` matrices are defined in the composite index
space :math:`(l_1, l_2)` where :math:`l_1, l_2` are orbital indices.
For a system with :math:`n_{\rm orb}` orbitals, the matrices have
dimension :math:`n_{\rm orb}^2 \times n_{\rm orb}^2`.
The matrix elements are:

.. list-table::
   :header-rows: 1
   :widths: 30 20 25 25

   * - Index condition
     - Type
     - :math:`S` value
     - :math:`C` value
   * - :math:`l_1 = l_2 = l_3 = l_4`
     - Intra-orbital
     - :math:`U`
     - :math:`U`
   * - :math:`l_1 = l_3 \neq l_2 = l_4`
     - Cross
     - :math:`U' + I - J + J'`
     - :math:`-U' - I + J + J'`
   * - :math:`l_1 = l_2 \neq l_3 = l_4`
     - Density
     - :math:`J - 2I`
     - :math:`2U' - J`
   * - :math:`l_1 = l_4 \neq l_2 = l_3`
     - Pair hop
     - :math:`P`
     - :math:`P`

An inter-cell ``CoulombInter`` between the same orbitals adds
:math:`2V_{l_1 l_1}(\mathbf{q})` to the :math:`C` value of the Intra-orbital row, where
:math:`V_{l_1 l_1}(\mathbf{q})` is its Fourier transform. Without the bond channels an
inter-cell ``CoulombInter`` between different orbitals enters the Density row only.

.. note::

   The Cross-row entries for :math:`J`, :math:`J'` and :math:`I`, and the
   placement of :math:`J'` in the Cross row rather than the last row, follow
   the exact-diagonalization adjudication of the interaction vertices: the
   Hund term contributes :math:`S \mathrel{-}= J`, :math:`C \mathrel{+}= J`,
   the Exchange term :math:`S \mathrel{+}= J'`, :math:`C \mathrel{+}= J'`,
   and the Ising term enters :math:`S` with :math:`+I`. For the
   SU(2)-symmetric Kanamori combination (:math:`J' = J`) these reproduce the
   standard literature matrices (no :math:`J` in the Cross :math:`S` entry and
   :math:`-U' + 2J` in the Cross :math:`C` entry). Susceptibility files
   produced before this correction carry no ``sc_vertex_version`` field and
   are rejected when the interaction set contains Hund, Exchange or Ising.
   For general-scheme (``myo``) files, an unversioned file is also rejected
   when CoulombInter, Hund, Ising or Exchange declares an asymmetric
   on-site inter-orbital coupling (:math:`X_{ab} \neq X_{ba}`): the
   orbital orientation in which the interaction enters the vertex and
   the symmetrised reading of such declarations both differ between
   historical builds and the current one, and an unversioned file does
   not record which semantics it was produced with. PairHop is checked
   against its HERMITIAN partner instead of the plain transpose (its two
   declarations are Hermitian partners, so its orientation never changed
   -- but an on-site declaration that is not Hermitian-closed is also
   rejected, because the conjugated-mean reading of PairHop declarations
   arrived together with the version stamp). PairLift is exempt (its
   particle-hole vertex contribution is exactly zero, so neither the
   orientation nor the symmetrised reading can matter).
   The unaffected cases, stated per rule: for the four
   transpose-checked interactions, transpose-symmetric declarations
   (:math:`X_{ab} = X_{ba}`) -- every physically ordinary input; for
   PairHop, Hermitian-closed declarations
   (:math:`P_{ba} = P_{ab}^{*}`) -- the physically valid form, which
   need not be transpose-symmetric. Reduced-scheme files never depended
   on this orientation. Susceptibility files stamped
   ``sc_vertex_version = 3`` (issue #232) place every off-site row on the
   bond of the transfer row with the same ``(R, a, b)``; a file stamped
   ``sc_vertex_version = 2``, or an unversioned one, is refused, in either
   scheme, when CoulombInter, Hund, Ising, Exchange or PairHop declares an
   off-site row (PairLift is exempt, as above) that is not symmetric under
   :math:`R \to -R` (:math:`X_{ab}(R) \neq X_{ab}(-R)`), because such a
   file was computed with that row on the opposite bond.

The RPA susceptibilities are

.. math::

   \hat{X}^s(\mathbf{q}) = \left[\hat{I} - \hat{X}^{(0)}(\mathbf{q})\, \hat{S}\right]^{-1} \hat{X}^{(0)}(\mathbf{q})

.. math::

   \hat{X}^c(\mathbf{q}) = \left[\hat{I} + \hat{X}^{(0)}(\mathbf{q})\, \hat{C}\right]^{-1} \hat{X}^{(0)}(\mathbf{q})

The singlet pairing vertex is

.. math::

   \hat{V}^S(\mathbf{q})
   = \frac{3}{2}\, \hat{S}\, \hat{X}^s(\mathbf{q})\, \hat{S}
     - \frac{1}{2}\, \hat{C}\, \hat{X}^c(\mathbf{q})\, \hat{C}
     + \frac{1}{2}(\hat{S} + \hat{C})

and the triplet pairing vertex is

.. math::

   \hat{V}^T(\mathbf{q})
   = -\frac{1}{2}\, \hat{S}\, \hat{X}^s(\mathbf{q})\, \hat{S}
     - \frac{1}{2}\, \hat{C}\, \hat{X}^c(\mathbf{q})\, \hat{C}
     + \frac{1}{2}(\hat{C} - \hat{S})'

where the prime means that the elements with :math:`l_1 = l_3 \neq l_2 = l_4`
(the Cross row of the table) are set to zero. In the first-order pairing term
such an element is the exchange image of the Density element of the same
interaction, so on a gap of triplet parity keeping both would count that
interaction twice (issue #262).


Linearized Eliashberg equation
***********************************

The linearized Eliashberg equation is formulated as an eigenvalue problem:

.. math::

   \lambda\, \Sigma_{\alpha\beta}(\mathbf{k})
   = -\frac{T}{N_L} \sum_{\mathbf{k}', n'} \sum_{\gamma\delta\alpha'\beta'}
     V_{\alpha\gamma,\delta\beta}(\mathbf{k} - \mathbf{k}')
     \, G_{\gamma\alpha'}(\mathbf{k}', i\omega_{n'})
     \, G_{\delta\beta'}(-\mathbf{k}', -i\omega_{n'})
     \, \Sigma_{\alpha'\beta'}(\mathbf{k}')

where :math:`\Sigma_{\alpha\beta}(\mathbf{k})` is the anomalous self-energy
(gap function), and the right-hand side defines the Eliashberg kernel
:math:`K[\Sigma]`. The index pairs of the vertex are those of the general mode,
:math:`(l_1, l_2) = (\alpha, \gamma)` and :math:`(l_3, l_4) = (\delta, \beta)`.
In the simple mode the vertex has two indices,
:math:`V_{\alpha\gamma,\delta\beta} = \delta_{\alpha\gamma}\,\delta_{\delta\beta}\, V_{\alpha\beta}`.

The superconducting instability occurs when :math:`\lambda = 1`.
Only positive eigenvalues are physically relevant for the SC transition.


Two-particle Green's function
-----------------------------

The two-particle Green's function is defined by the sum over all Matsubara
frequencies:

.. math::

   G^{(2)}_{\alpha\beta;\gamma\delta}(\mathbf{k})
   = T \sum_{n}
     G_{\alpha\gamma}(\mathbf{k}, i\omega_n)\,
     G_{\beta\delta}(-\mathbf{k}, -i\omega_n)

In the calculation the sum is taken over the finite grid of ``Nmat`` frequencies,
and the contribution of the omitted frequencies is added as described in the note below.

This reduces the Eliashberg kernel to a convolution in k-space,
which is efficiently computed using the Fast Fourier Transform (FFT).

.. note::

   **Matsubara tail correction (as of version 2.0).** The bare truncated sum
   misses the leading positive identity tail of the exact two-particle
   Green's function, an :math:`O(1/N_{\rm mat})` error: the summand's exact high-frequency tail is
   :math:`\delta_{\alpha\gamma}\delta_{\beta\delta}/\omega_n^2` (the
   :math:`1/i\omega_n` coefficient of :math:`G` is the identity by
   completeness of the eigenbasis, for dressed FLEX Green's functions as
   well). By default the solver subtracts this model inside the frequency
   window and adds its exact full sum
   :math:`T \sum_{n \in \mathbb{Z}} 1/\omega_n^2 = \beta/4`, which amounts
   to adding a positive multiple of the identity on the gap space. In
   practice this restores the positive semi-definiteness of
   :math:`G^{(2)}` that makes the kernel spectrum real (the higher-order
   truncation remainder can still leave a tiny negative eigenvalue, which
   the solver reports): without the correction, small-``Nmat`` multi-orbital runs
   can report spuriously complex eigenvalues that are then easily mistaken
   for a broken symmetry. Set ``g2_tail = false`` in the ``[eliashberg]`` section to
   reproduce results computed before this correction was introduced.
   With the leading :math:`1/\omega_n^2` term removed and the odd inverse
   powers cancelling on the symmetric grid, the omitted-sum error scales as
   :math:`O(N_{\rm mat}^{-3})` (assuming the conventional integer-power
   high-frequency expansion). The correction is asymptotic: when the
   largest retained frequency does not exceed the relevant energy and
   self-energy scales it can overshoot, and the solver warns when the
   Green function still deviates from :math:`I/(i\omega_n)` at the window
   edge by more than 0.5 in maximum elementwise deviation. The solver additionally warns whenever the computed
   :math:`G^{(2)}` has a significantly negative eigenvalue, pointing at
   ``Nmat`` -- a structural diagnostic of the kernel's real-spectrum
   property, not an error estimate. The dynamic (frequency-resolved)
   solver never takes this frequency sum and is unaffected.


FFT-based kernel evaluation
-----------------------------

The kernel operation :math:`\Sigma_{\rm new} = K[\Sigma_{\rm old}]` involves
a convolution of the pairing vertex :math:`V(\mathbf{q})` with the product
of :math:`G^{(2)}` and the gap function.
This convolution is computed efficiently as:

1. Inverse FFT of :math:`V(\mathbf{q})` and :math:`G^{(2)}(\mathbf{k}) \cdot \Sigma(\mathbf{k})` to real space.
2. Pointwise multiplication in real space.
3. FFT back to k-space.

This reduces the computational cost from :math:`O(N_k^2)` to :math:`O(N_k \log N_k)`.


Numerical methods
*****************************

Self-consistent power iteration
---------------------------------

The self-consistent power iteration applies the kernel, with a spectral shift
:math:`\sigma \geq 0`, repeatedly to the initial gap function:

.. math::

   \Sigma^{(i+1)} = (K + \sigma I)[\Sigma^{(i)}], \qquad
   \Sigma^{(i+1)} \leftarrow \Sigma^{(i+1)} / \|\Sigma^{(i+1)}\|

With ``spectral_shift = "auto"``, the default of the power iteration, the shift is an
estimate of the spectral radius of the kernel multiplied by a safety margin. It is chosen
to make the eigenvalue of the largest real part the dominant one, so the iteration converges
to the mode of the largest real part among those contained in the initial gap function.
Because the shift is an estimate, this is not guaranteed for every kernel. Without a shift
(``spectral_shift = "none"``) the eigenvalue of the largest magnitude dominates; if
it is negative, the iteration does not converge.

Without a shift, linear mixing is applied to stabilize convergence:

.. math::

   \Sigma^{(i+1)} \leftarrow (1-\alpha)\, \Sigma^{(i+1)}_{\rm norm}
   + \alpha\, \Sigma^{(i)}

where :math:`\alpha` is the mixing parameter.
The iteration stops when
:math:`\|\Sigma^{(i+1)} - \Sigma^{(i)}\| / (1 - r) < \epsilon`, where :math:`r < 1` is the
contraction rate of the difference between successive steps (the largest of the recent ones), so that the left-hand side
estimates the remaining distance to the solution. The reported eigenvalue is
the Rayleigh quotient of the final gap function with the kernel without the shift,

.. math::

   \lambda = \frac{\langle \Sigma | K | \Sigma \rangle}{\langle \Sigma | \Sigma \rangle}

It is reported only when the residual of the eigenvalue equation is
small as well, and is ``NaN`` otherwise; see :ref:`sc_eigen_convergence`.

The initial gap function can be set to various symmetries
(s-wave, :math:`d_{x^2-y^2}`, extended s-wave :math:`\cos k_x \cos k_y`, random, etc.)
to target specific pairing channels.


Arnoldi eigenvalue analysis
---------------------------------

The Arnoldi method (implicitly restarted, via ARPACK) finds
the leading eigenvalues of the Eliashberg kernel as a linear operator.
This method efficiently computes multiple eigenvalues simultaneously
without requiring explicit construction of the kernel matrix.


Subspace iteration
---------------------------------

The subspace iteration method propagates multiple vectors simultaneously:

1. Apply the kernel to all vectors: :math:`W = K \cdot V`
2. Compute the Rayleigh quotient: :math:`H = V^\dagger K V`
3. Eigendecompose the small matrix :math:`H`
4. Update the subspace with Ritz vectors
5. Re-orthogonalize via QR decomposition

This method is more robust for degenerate eigenvalues.


Shift-invert method
---------------------------------

The shift-invert transformation :math:`(K - \sigma I)^{-1}`
is used to find eigenvalues near a target value :math:`\sigma`.
The linear system is solved iteratively using BiCGSTAB, GMRES,
or LGMRES.


.. [1] K. Kuroki, S. Onari, R. Arita, H. Usui, Y. Tanaka, H. Kontani,
   and H. Aoki, Phys. Rev. Lett. **101**, 087004 (2008);
   K. Kuroki, H. Usui, S. Onari, R. Arita, and H. Aoki,
   Phys. Rev. B **79**, 224511 (2009).
