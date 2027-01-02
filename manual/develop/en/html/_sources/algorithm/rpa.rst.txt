.. highlight:: none

.. _algorithm_rpa_sec:

Random Phase Approximation
==========================

The random phase approximation (RPA) is a method to detect the response to the fluctuations of
one-body operators by the effect of electron correlations, starting from the non-interacting
state.
While in the UHF approximation an initial guess of the configuration is required, 
the RPA method enables to infer the ordered phase that emerges from the second-order transition.
H-wave implements RPA method using Matsubara frequency, and allows to compare with the dynamical
observables measured in the experiments by analytical continuation.

.. seealso::

   :doc:`rpa_flex_equivalence` records, for a set of small reference
   inputs, which configurations the RPA solver and the one-shot FLEX
   solver each accept, and how closely the two agree where both run.

In the following, the algorithm is described.
In the RPA mode of H-wave, the Hamiltonian given below will be considered:

.. math::
    \begin{aligned}
     {\cal H}&={\cal H}_0+{\cal H}_{\rm int},\\
     {\cal H}_0&=\sum_{i\alpha;j\beta}
      t_{ij}^{\alpha \beta}c_{i\alpha}^{\dagger}
      c_{j\beta}^{\mathstrut},\\
     {\cal H}_{\rm int}&=\frac{1}{2}\sum_{ij}\sum_{\alpha, \alpha', \beta, \beta'}W_{ij}^{\beta\beta',\alpha\alpha'}
      c_{i\alpha}^{\dagger}c_{i\alpha'}c_{j\beta'}^{\dagger}c_{j\beta}
    \end{aligned}

The input table lists each interaction in both of its orderings: an on-site
Coulomb term, for instance, fills the up-down slot and the down-up slot alike.
Since the sum above runs over all four indices without restriction, it counts
every such term twice, and the :math:`1/2` cancels that.  The transfer table is
given in the same way, satisfying
:math:`t_{\alpha\beta}(R)=t_{\beta\alpha}(-R)^{*}`; both directions being
present already, no separate Hermitian conjugate is added to
:math:`{\cal H}_0`.

Applying the Fourier transformation

.. math::
    \begin{aligned}
    c_{i\alpha}
    =\frac{1}{\sqrt{N_L}}\sum_{\bf{k}}
    e^{i \bf{k}\cdot \bf{r}_{i}}c_{\bf{k},\alpha}^{\mathstrut},
    \end{aligned}

the Hamiltonian is rewritten in the following form

.. note::

   Every real-space-coefficient build (:math:`R \to k/q`) of the RPA
   module follows this :math:`e^{+i\bf{k}\cdot\bf{r}}` convention (the
   Wannier90-style sign, shared with UHFk):
   :math:`\varepsilon({\bf k}) = \sum_{\bf R} t({\bf R})
   e^{+i {\bf k}\cdot{\bf R}}` and :math:`W({\bf q}) = \sum_{\bf R}
   W({\bf R}) e^{+i {\bf q}\cdot{\bf R}}` (the convolution transforms
   inside the susceptibility machinery are self-inverse pairs and are not
   affected). In 1.0.x the non-spin-orbital path used the opposite
   sign throughout -- a self-consistent global :math:`{\bf k} \to
   -{\bf k}` relabeling, so its stored ``chi0q``/``chiq`` carried negated
   momentum labels whenever the tensor is not elementwise even under
   :math:`{\bf q} \to -{\bf q}` on the FFT grid -- while the
   spin-orbital path mixed the two signs between the transfer and the
   interaction, so its ``chiq`` was solved from :math:`\chi_0({\bf q})`
   with :math:`W(-{\bf q})`: for interactions with
   :math:`W({\bf q}) \neq W(-{\bf q})` (directional bonds) the old
   spin-orbital ``chiq`` is wrong, not merely relabeled. Momentum-space
   files written since this fix carry ``momentum_convention =
   "e_plus_ikR"``; loaders reject unmarked legacy files unless their
   content is :math:`{\bf q}`-even (for which the two conventions
   coincide).

.. math::
    \begin{aligned}
     {\cal H}&=\sum_{{\bf k}\alpha\beta}
     \varepsilon_{\alpha\beta}({\bf k})c_{{\bf k}\alpha}^{\dagger}
     c_{{\bf k}\beta}^{\mathstrut} \nonumber\\
    &+\frac{1}{2N_L}\sum_{{\bf k} {\bf k}'{\bf q}}\sum_{\alpha\beta\alpha'\beta'}
     W^{\beta\beta',\alpha\alpha'}_{{\bf q}}
     c_{{\bf k}+{\bf q},\alpha}^{\dagger}
      c_{{\bf k},\alpha'}^{\mathstrut}
      c_{{\bf k}'-{\bf q},\beta'}^{\dagger}
      c_{{\bf k}',\beta}^{\mathstrut}
    \end{aligned}

In the random phase approximation, the density fluctuation by the effect of electron correlation
is detected with respect to :math:`{\cal H}_0`.
The one-body part is diagonalized to build the Green's functions, and the
interaction term is expressed in that basis by the exact change of basis

.. math::
    \begin{aligned}
    &W^{\beta\beta',\alpha\alpha'}_{\bf{q}}c_{\bf{k}+\bf{q},\alpha}^{\dagger}c_{\bf{k},\alpha'}^{\mathstrut}
    c_{\bf{k}'-\bf{q},\beta'}^{\dagger} c_{\bf{k}',\beta}^{\mathstrut}\nonumber\\
    &= W^{\beta\beta',\alpha\alpha'}_{\bf{q}}
    \sum_{\gamma_1 \gamma_2 \gamma_1' \gamma_2'}
    u_{\alpha \gamma_1, \bf{k}+\bf{q}}^* d_{\bf{k}+\bf{q},\gamma_1}^{\dagger}
    u_{\alpha' \gamma_2, \bf{k}} d_{\bf{k},\gamma_2}^{\mathstrut}
    u_{\beta' \gamma_1', \bf{k}'-\bf{q}}^* d_{\bf{k}'-\bf{q},\gamma_1'}^{\dagger}
    u_{\beta  \gamma_2', \bf{k}'}d_{\bf{k}',\gamma_2'}^{\mathstrut}.
    \end{aligned}

Each bilinear carries two independent band indices.

Here, 

.. math::
    \begin{aligned}
    c_{\bf{k},\alpha} = \sum_{\gamma} u_{\alpha \gamma, \bf{k}} d_{\bf{k}, \gamma}
    \end{aligned}

and :math:`d_{\bf{k}, \gamma}` denotes the annihilation operator that diagonalizes :math:`{\cal H}_0`. (:math:`\gamma` refers to the index of the eigenvalue.)
Then, the irreducible one-body Green's function is written as

.. math::
    \begin{aligned}
     G^{(0)\alpha\beta}_{\gamma}({\bf k}, i\epsilon_{n})=
      \frac{u^{\alpha\gamma}({\bf k})u^{*\beta\gamma}({\bf k})}{i\epsilon_{n}-\xi^{\gamma}({\bf k})+\mu}.
    \end{aligned}

The full one-body Green's function is the sum of these band contributions,

.. math::
    \begin{aligned}
     G^{(0)\alpha\beta}({\bf k}, i\epsilon_{n})
      = \sum_{\gamma=1}^{n_{\rm orb}} G^{(0)\alpha\beta}_{\gamma}({\bf k}, i\epsilon_{n}),
    \end{aligned}

and the irreducible susceptibility is the particle-hole bubble built from it,

.. math::
    \begin{aligned}
     X^{(0)\alpha\alpha', \beta\beta'}({\bf q},i\omega_m)=
      -\frac{T}{N_L}
      \sum_{{\bf k},n}
      G^{(0)\alpha\beta}({\bf k}+{\bf q}, i\omega_m+ i\epsilon_{n})
      G^{(0)\beta'\alpha'}({\bf k}, i\epsilon_{n}).
    \end{aligned}

where the sum over :math:`n` runs over all Matsubara frequencies; for the finite grid used in
the calculation see ``coeff_tail`` in the parameter list.

The two band sums it contains are independent: the particle and the hole of
the bubble can be on different bands.

H-wave retains both sums.  The band index is contracted away as soon as it
appears, so the interaction is kept in the orbital basis throughout and the
diagonalization is used only to construct the Green's functions.

By using the irreducible susceptibility, the susceptibility matrix from the RPA
is obtained as follows:

.. math::
    \begin{aligned}
    X^{\alpha\alpha', \beta\beta'}(q)&=
    X^{(0)\alpha\alpha', \beta\beta'}(q)
    - \sum_{\alpha_1\alpha_1'\beta_1\beta_1'}
    X^{(0)\alpha\alpha', \beta_1\beta_1'}(q)
    W^{\alpha_1\alpha_1', \beta_1\beta_1'}_{\bf q}
    X^{\alpha_1 \alpha_1' , \beta \beta'}(q),
    \end{aligned}

Combining indices such as :math:`\alpha\alpha^\prime` into one index, they are expressed
in the matrix form. Then finally it leads to the expression:

.. math::
    \begin{aligned}
     \hat{X}(q)&=\hat{X}^{(0)}(q)-\hat{X}^{(0)}(q)\hat{W}(q)\hat{X}(q)\nonumber\\
     &=\left[\hat{I}+\hat{X}^{(0)}(q)\hat{W}(q)\right]^{-1}\hat{X}^{(0)}(q).
    \end{aligned}

.. note::

   **How the interaction enters the RPA equation.** The vertex follows
   from matching momenta, not from the positions of the index pairs.

   The two pair slots of the bare susceptibility carry the bilinears

   .. math::
      X^{(0)\alpha\alpha',\beta\beta'}(q) \;\sim\;
      \Big\langle \big(c^{\dagger}_{\alpha'}c^{\mathstrut}_{\alpha}\big)(-q)\;;\;
      \big(c^{\dagger}_{\beta}c^{\mathstrut}_{\beta'}\big)(q)\Big\rangle ,

   which is what the Green-function product :math:`G^{\alpha\beta}(k+q)
   G^{\beta'\alpha'}(k)` above encodes: the left pair is the response at
   :math:`-{\bf q}`, the right pair the field at :math:`+{\bf q}`. In the
   Hamiltonian, :math:`W^{\beta\beta',\alpha\alpha'}_{\bf q}` multiplies
   :math:`(c^{\dagger}_{\alpha}c^{\mathstrut}_{\alpha'})(+{\bf q})\,
   (c^{\dagger}_{\beta'}c^{\mathstrut}_{\beta})(-{\bf q})`: its SECOND pair
   carries :math:`+{\bf q}` and its FIRST pair :math:`-{\bf q}`. In the
   chain :math:`X^{(0)\,\cdot,\beta_1\beta_1'}\,W\,X^{\alpha_1\alpha_1',\cdot}`
   the field bilinear :math:`c^{\dagger}_{\beta_1}c^{\mathstrut}_{\beta_1'}`
   of :math:`X^{(0)}` is therefore matched by the second pair of
   :math:`W` (:math:`\alpha\alpha' = \beta_1\beta_1'`) and the response
   bilinear :math:`c^{\dagger}_{\alpha_1'}c^{\mathstrut}_{\alpha_1}` of
   :math:`X` by the first pair (:math:`\beta\beta' = \alpha_1\alpha_1'`),
   which gives the vertex :math:`W^{\alpha_1\alpha_1',\beta_1\beta_1'}_{\bf q}`
   above. As a matrix,

   .. math::
      \hat{W}(q)_{(\beta\beta'),(\alpha\alpha')}
      = W^{\alpha\alpha',\,\beta\beta'}_{\bf q},

   the interaction tensor with its two pairs exchanged and nothing
   reordered inside a pair. Exchanging the two bilinears of the
   Hamiltonian (and relabeling :math:`{\bf q} \to -{\bf q}`) gives the
   identity :math:`W^{\beta\beta',\alpha\alpha'}_{\bf q} =
   W^{\alpha'\alpha,\beta'\beta}_{-{\bf q}}`, so the same vertex can be
   written :math:`W^{\beta_1'\beta_1,\alpha_1'\alpha_1}_{-{\bf q}}` -- the
   pairs in place, each pair reordered, at :math:`-{\bf q}` -- which is the
   form the solver assembles. The equation above uses the first form
   because there the momentum matching is explicit; the solver uses the
   second because it is read off the Fourier-transformed interaction table
   pair by pair.

   **Correction (issue #232).** Earlier editions of this page, and Eq. (20)
   of the method paper (arXiv:2308.00324), assigned the pairs by position
   instead: this page wrote the vertex as
   :math:`W^{\beta_1'\beta_1,\alpha_1'\alpha_1}_{\bf q}` (the reordered
   form above, but at :math:`+{\bf q}`), and the paper, whose Eq. (16)
   puts the :math:`+{\bf q}` pair first, as
   :math:`W^{\alpha_1\alpha_1',\beta_1'\beta_1}_{\bf q}` where its
   Eqs. (16) and (19) give :math:`W^{\beta_1\beta_1',\alpha_1'\alpha_1}_{\bf q}`
   (the printed entry is the Hermitian conjugate of the correct one; the
   matrix notation below its Eq. (21), :math:`[\boldsymbol{W}(q)]^{ab} =
   W^{ba}_{\bf q}`, is consistent with its Eq. (20)). For real couplings
   both amount to the interaction at :math:`-{\bf q}` in place of
   :math:`+{\bf q}`, which puts an off-site row :math:`(R, a, b)` of an
   interaction file on the bond opposite the one a transfer row
   :math:`(R, a, b)` acts on. Releases before the correction implemented
   that form, so every off-site interaction that is not symmetric under
   :math:`R \to -R` was placed on the wrong bond (see :ref:`the note on
   the interaction definition file page <rpa_interaction_orientation>`).
   For a table with :math:`X_{ab}(R) = X_{ab}(-R)` -- on-site
   interactions, real single-orbital bonds, mirror-symmetric
   multi-orbital bonds -- the two forms coincide.

   In the reordered form, reordering inside a pair is the identity on
   density (pair-diagonal) components and, more generally, on any real
   Hermitian-closed declaration, since the transposed slot then carries
   the same value. It is observable only for a *complex* pair-crossing
   interaction -- a complex Hermitian-closed ``PairHop`` -- where omitting
   it returns the susceptibility of the complex-conjugate Hamiltonian.
   The transverse (ladder) assembly is *not* routed through this
   conversion: that assembly re-pairs the interaction tensor itself and
   therefore consumes the Hamiltonian convention directly. The stored
   ``chiq``/``chi0q`` and the interaction files keep the conventions
   documented in their own sections.

In the above formula, orbitals and spins were treated as unified generalised orbitals.
Of the arrays needed to perform the calculations,
the susceptibility ( :math:`X^{(0)\alpha\alpha^\prime, \beta\beta^\prime}({\bf q},i\omega_m)`, :math:`X^{\alpha\alpha^\prime, \beta\beta^\prime}({\bf q},i\omega_m)`) is the largest multidimensional array,
given by :math:`N_{\rm orb}^4 N_{\rm spin}^4 N_k N_{\omega}`, where the memory cost and computational complexity increase as the size increases.
As explained below, the size of the multidimensional array of susceptibilities can be reduced by separating orbits and spins:
for the two-body interactions handled in H-wave's RPA mode, separating orbits and spins results in

.. math::
    \begin{aligned}
    & W^{\beta\sigma_1\sigma_1',\alpha\sigma\sigma'}_{\bf{q}}c_{\bf{k}+\bf{q},\alpha \sigma}^{\dagger}c_{\bf{k},\alpha \sigma'}^{\mathstrut}
    c_{\bf{k}'-\bf{q},\beta\sigma_1'}^{\dagger} c_{\bf{k}',\beta\sigma_1}^{\mathstrut}.
    \end{aligned}

Since the scattering keeps the orbital index, the irreducible
susceptibility becomes

.. math::
    \begin{aligned}
     X^{(0)\alpha, \beta}_{\sigma\sigma'\sigma_1\sigma_1'}({\bf q},i\omega_m)=
      -\frac{T}{N_L}
      \sum_{{\bf k},n}
      G^{(0)\alpha\beta}_{\sigma\sigma_1'}({\bf k}+{\bf q}, i\omega_m+ i\epsilon_{n})
      G^{(0)\beta\alpha}_{\sigma_1\sigma'}({\bf k}, i\epsilon_{n}).
    \end{aligned}

The array size can be reduced to :math:`N_{\rm orb}^2 N_{\rm spin}^4 N_k N_{\omega}`.
Then susceptibility matrix by RPA is obtained as follows:

.. math::
    \begin{aligned}
    X^{\alpha, \beta}_{\sigma\sigma'\sigma_1\sigma_1'}(q)&=
    X^{(0)\alpha, \beta}_{\sigma\sigma'\sigma_1\sigma_1'}(q)
    - \sum_{\alpha_2,\alpha_3}
      \sum_{\sigma_2\sigma_2'\sigma_3\sigma_3'}
    X^{(0)\alpha, \alpha_2}_{\sigma\sigma'\sigma_2\sigma_2'}(q)
    W^{\alpha_3\sigma_3\sigma_3', \alpha_2\sigma_2'\sigma_2}_{\bf q}
    X^{\alpha_3, \beta}_{\sigma_3\sigma_3',\sigma_1\sigma_1'}(q).
    \end{aligned}

As in the generalised-orbital case, the vertex matches the field
bilinear :math:`c^{\dagger}_{\alpha_2\sigma_2'}c^{\mathstrut}_{\alpha_2\sigma_2}`
of :math:`X^{(0)}` (at :math:`+{\bf q}`) with the second pair of the
interaction and the response bilinear
:math:`c^{\dagger}_{\alpha_3\sigma_3'}c^{\mathstrut}_{\alpha_3\sigma_3}` of
:math:`X` (at :math:`-{\bf q}`) with its first pair (issue #232; earlier
editions wrote :math:`W^{\alpha_2,\alpha_3}_{\sigma_2'\sigma_2,\sigma_3'\sigma_3}({\bf q})`,
the two pairs in the opposite roles).
If :math:`\alpha\sigma\sigma'` is regarded as a single index,
it can be put into matrix form and, as in the case of generalised orbitals, can be used as a

.. math::
    \begin{aligned}
     \hat{X}(q)&=\hat{X}^{(0)}(q)-\hat{X}^{(0)}(q)\hat{W}(q)\hat{X}(q)\nonumber\\
     &=\left[\hat{I}+\hat{X}^{(0)}(q)\hat{W}(q)\right]^{-1}\hat{X}^{(0)}(q).
    \end{aligned}

The above formula is the general formula for the RPA method.

It is noted that the vertex correction may be taken into account as a means to consider
higher order correlations. See, for example, reference [1]_ for the details.


Sector structure and block decomposition
*****************************************

When the susceptibility decomposes into several blocks, the RPA equation can be
solved independently for each of them, which reduces the computational cost
substantially.

If :math:`{\cal H}_0` has a conserved quantity :math:`Q`, the Green's function is
block diagonal in it and the susceptibility separates into blocks carrying the
same label.  The label of each side of the correlator is the change
:math:`\Delta Q` its bilinear produces, the left-hand side being read as
:math:`A^{\dagger}` and labelled by :math:`A`; with that convention the selection
rule reads :math:`\Delta Q_{\rm L} = \Delta Q_{\rm R}`.  Spin is the usual
example: when :math:`[{\cal H}_0, S_z]=0` the density
(:math:`\Delta S_z=0`) and spin-flip (:math:`\Delta S_z=\pm 1`) channels are
strictly decoupled, which is what allows the longitudinal (ring) and transverse
(ladder) channels to be solved separately.  Solving block by block is not an
approximation: it returns the same result as solving the whole.

The decomposition holds only if the **interaction respects the same quantity**.
If :math:`X^{(0)}` is block diagonal but :math:`\hat{W}` is not, neither
:math:`\hat{X}^{(0)}\hat{W}` nor its inverse is, and the sectors mix from
second order in the interaction onwards.  Spin-orbit coupling makes
:math:`S_z` non-conserving and so puts mixing into :math:`X^{(0)}` itself,
while ``PairLift`` breaks the conservation on the interaction side even when
:math:`{\cal H}_0` preserves it.

H-wave therefore does not assume a block structure but detects it numerically,
from the connectivity of **both** the interaction matrix and the bare
susceptibility.

1. For each pair of indices, check whether the interaction is nonzero at
   any momentum or the bare susceptibility is nonzero at any momentum and
   frequency.
2. Join the indices if either direction has a nonzero entry. Even a small
   interaction can matter when the susceptibility is large, and vice versa.
3. Find connected components via label propagation (union-find algorithm).

If the matrix decomposes into :math:`m` blocks of sizes :math:`n_1, n_2, \ldots, n_m`,
the computational cost of solving the RPA equation is reduced from
:math:`O(N^3)` to :math:`O(n_1^3 + n_2^3 + \cdots + n_m^3)`,
where :math:`N = n_1 + n_2 + \cdots + n_m`.

The one-body Hamiltonian is split into orbital blocks by the same
exact-zero rule before diagonalization. The spin structure of a band given
with spin indices (``trans_mod``, ``green_init`` or a spin-resolved
``Transfer``) is judged on the scale of the temperature: the two spins are
separated if no spin-mixing element exceeds :math:`10^{-8}\,T`, and one spin
block is used for both if the diagonal blocks also agree within
:math:`10^{-8}\,T`. The result therefore does not depend on a common energy
offset of the band and the chemical potential, or on the energy unit. A larger
spin dependence is kept, and ``chi0q`` is then saved with its spin blocks. If
it is still below :math:`10^{-4}\,T`, a warning is printed, because it is
probably the convergence residual of a UHFk run; converge that run further
(larger ``EPS``), or start it from a spin-symmetric state. FLEX without
spin-orbital mode uses the same rule for a band from ``trans_mod`` or
``green_init``; ``calc_scheme = "general"`` accepts only a spin-independent
one and ``"reduced"`` refuses a spin-mixing one. FLEX treats a spin-resolved
``Transfer`` as described with that input file. With
``flex_hartree_fock = true``, ``trans_mod`` and ``green_init`` are only the
starting point and are checked separately and more strictly. A
``Transfer`` without spin indices combined with an ``Extern`` field always
keeps the two spins separate.


Transverse susceptibility (ladder diagram)
*******************************************

In addition to the standard (ring diagram) RPA susceptibility,
H-wave can compute the transverse susceptibility
:math:`\chi_{+-}(\mathbf{q})`, which describes spin-flip correlations.
Writing it with the bilinears themselves avoids the ambiguity of the
:math:`S^{\pm}` labels: the stored array holds

.. math::

   \chi_{+-,\alpha\gamma;\beta\delta}(\mathbf{q}) =
   \Big\langle \big(c^{\dagger}_{\gamma\downarrow}
   c^{\mathstrut}_{\alpha\uparrow}\big)(-\mathbf{q}) \;;\;
   \big(c^{\dagger}_{\beta\uparrow}
   c^{\mathstrut}_{\delta\downarrow}\big)(\mathbf{q}) \Big\rangle ,

with the same index-pair convention as the longitudinal susceptibility.

.. _rpa_which_array:

Which array holds which channel
--------------------------------

:math:`\chi_{+-}` is delivered in its own array, ``chiq_pm``, and only when
``calc_type = "ring+ladder"`` (which requires ``calc_scheme = "general"``).
The array ``chiq`` always holds the longitudinal (ring) result.

Whether ``chiq`` has such slots at all depends on the scheme.  Under
``calc_scheme = "general"`` it is indexed by pairs that each carry a spin, so
it always has slots in which a pair is spin-off-diagonal.  ``"reduced"``
stores density-pair components only and has no such slots at all.

**What those slots hold depends on how the one-body term is declared.**
When its input carries no spin index they are **not computed: they are
identically zero**.  The bubble is then obtained by inflating a spin-free or
spin-diagonal one, and only the same-spin slots are built, also when an
``Extern`` field, ``trans_mod`` or ``green_init`` splits the two spins.  A zero
in a susceptibility array reads naturally as a computed result; here it is an
absence.  On a two-orbital on-site model the longitudinal slots reach
:math:`\max|\chi| = 1.53` while every slot with a spin-off-diagonal pair is
exactly :math:`0`.

When the one-body term is declared with a spin index -- ``enable_spin_orbital``
or a ``Transfer`` file in the spin-resolved (9-column) format -- the slots are
computed, whether or not the Hamiltonian actually mixes the spins, so that
``chiq`` is continuous as the spin-orbit coupling goes to zero.  (Version 1.x and
development versions of 2.0 left them at zero when the Hamiltonian turned out
to be spin-free or spin-diagonal.)  They are
resummed with the vertex described under ``spinful_vertex_exchange``.  Two
points need care:

- When ``chi0q_init`` supplies the bubble of a spin-diagonal band, the product
  of the up and down Green's functions that these slots need is not in the
  file.  They stay zero, and the run logs a warning.  (``ring+ladder`` refuses
  such a file.)
- A Hamiltonian that mixes the spins is always computed in full, also when it
  comes from ``trans_mod`` or ``green_init`` of a run without a spin index.

Even then the array to use for the transverse susceptibility is ``chiq_pm``.
For a band that conserves the spin the slots
:math:`(\uparrow\downarrow,\uparrow\downarrow)` of ``chiq`` agree with it with
the default ``spinful_vertex_exchange = true``, as long as the interaction has
no ``PairLift``.  ``PairLift`` couples
:math:`\uparrow\downarrow` pairs to :math:`\downarrow\uparrow` pairs; ``chiq``
includes this coupling, the separate ladder that produces ``chiq_pm`` does
not.

Adding the ladder does not change the longitudinal answer.  On identical
input the ``chiq`` of ``"ring"`` and of ``"ring+ladder"`` agree bit for bit;
what ``"ring+ladder"`` adds is the separate ``chiq_pm``.  So the choice of
``calc_type`` is a choice of whether the transverse channel is computed at
all, not a choice of approximation for the longitudinal one.

.. note::

   In an SU(2)-symmetric paramagnet the transverse response follows from the
   longitudinal one by symmetry, :math:`\chi_{+-} = 2\chi_{zz}`, with
   :math:`\chi_{zz}` formed from the longitudinal result --

   .. math::

      \chi_{zz} = \frac{1}{4}\sum_{\sigma\sigma'}\sigma\sigma'\,
      \chi^{\sigma\sigma'} ,\qquad \sigma,\sigma' = \pm 1 ,

   where :math:`\chi^{\sigma\sigma'}` are the spin-diagonal-pair slots -- and
   not read off the spin-off-diagonal slots, which are empty when the
   one-body term carries no spin index.  Where the
   symmetry holds this reproduces ``chiq_pm`` to floating-point round-off
   (measured on the fixture below: largest **absolute** elementwise difference
   :math:`2.2\times 10^{-16}`, against a peak :math:`\chi_{+-}` of
   :math:`1.4`), so the ladder is not needed for it.

   The relation fails as soon as SU(2) is broken, and it fails without a
   small parameter: the discrepancy is not a correction that can be estimated
   and tolerated.  On a single-orbital square lattice (:math:`U = 4`,
   :math:`4\times 4`, :math:`N_{\rm mat} = 64`) with ``coeff_extern = 0.35``
   -- a splitting of :math:`0.7` between the two spin species -- the static
   inferred response deviates from ``chiq_pm`` at the peak wavevector by
   :math:`+2\%` at :math:`T = 0.5`, :math:`-4\%` at :math:`T = 1.0`,
   :math:`-25\%` at :math:`T = 0.3` and :math:`-37\%` at :math:`T = 0.2`.  It
   errs in both directions, it grows as the temperature falls, and at
   :math:`{\bf q} = 0`, :math:`T = 0.2` it is wrong by more than a factor of
   two.  At :math:`T = 0.3` the inferred maximum sits at a different
   wavevector from the true one, so even the position of the peak is not
   safe.  Under a field, a magnetic order parameter, or spin-orbit coupling,
   the transverse channel has to be computed.

.. admonition:: Reproducing the figures quoted above
   :class: note

   Both runs use ``calc_scheme = "general"``, ``mu = 0.0``,
   ``CellShape = [4, 4, 1]``, ``SubShape = [1, 1, 1]`` and ``Nmat = 64``,
   comparing ``calc_type = "ring"`` with ``calc_type = "ring+ladder"`` on
   otherwise identical input.

   The two-orbital figures use ``tests/rpa/input_2orb`` (``geom.dat``,
   ``transfer.dat``, ``coulombintra.dat``) at :math:`T = 0.5`.  Take
   ``CoulombIntra`` only: an off-site ``CoulombInter`` is rejected by
   ``calc_type = "ring+ladder"``.  The field figures use ``tests/rpa/input``
   (``geom.dat``, ``transfer.dat``, ``coulombintra.dat``, ``extern.dat``)
   with ``coeff_extern = 0.35``.

   By default the output holds the static response only. With
   ``matsubara_frequency = "all"``, read it at Matsubara index
   :math:`N_{\rm mat}/2 = 32`, not at index :math:`0`: the frequency axis is
   :math:`\omega_n = (2n - N_{\rm mat})\pi/\beta`, so index :math:`0` is the
   most negative frequency.  The percentages are
   :math:`(\chi^{\rm inferred} - \chi_{+-})/\chi_{+-}` evaluated at the
   wavevector where :math:`\chi_{+-}` itself peaks.

The transverse bare susceptibility is

.. math::

   X^{(0)}_{+-,\alpha\gamma;\beta\delta}(\mathbf{q}, i\omega_m)
   = -\frac{T}{N_L} \sum_{\mathbf{k},n}
     G^{(0)}_{\alpha\beta,\uparrow}(\mathbf{k}+\mathbf{q}, i\omega_m + i\epsilon_{n})\,
     G^{(0)}_{\delta\gamma,\downarrow}(\mathbf{k}, i\epsilon_{n})

The transverse vertex :math:`W_{+-}` is obtained by crossing the
Hartree (Fock exchange) vertex from the longitudinal channel:

.. math::

   W_{+-} = W^{\rm spin-flip} - \left[W^{\rm cross-spin}\right]^{\rm crossed}

The interaction tensor enters this assembly in the HAMILTONIAN convention:
the index-pair conversion the ring solve applies (see the note in the
previous section) must NOT be applied here, because the crossing above
re-pairs the tensor itself.  The exact permutation is the one implemented in
``_assemble_transverse_vertex``.

The transverse vertex is built from the cross-spin and spin-flip blocks of
the interaction tensor only. The same-spin block does not enter: a same-spin
interaction cannot connect the up and down propagators of the transverse loop,
so it contributes self-energy but no vertex.

Each orbital pair is symmetrised with the mean of the two declarations, since
an interaction file may write the same operator either way
(:math:`n_a n_b = n_b n_a`, and :math:`X_{ab} = X_{ba}` for Exchange).
This matches the convention UHFk uses. The partner in the mean depends on the
interaction type (equivalently, on the slot family the type occupies):
density-density types and Exchange average with the plain transpose,
while PairHop averages with the conjugated transpose, because its two
declarations are Hermitian partners (:math:`P_{ba} = P_{ab}^{*}`) rather than
the same coefficient. For a complex Hermitian-closed Exchange the physical
coupling :math:`(J_{01} + J_{10})/2` is therefore real, while a complex
Hermitian-closed PairHop keeps its full complex value.

:math:`W_{+-}` is a matrix in the orbital pairs, and each interaction
contributes only to the slots it occupies.  The vertex draws on just two spin
blocks of the interaction tensor: the **cross-spin** block
(:math:`\uparrow\uparrow\downarrow\downarrow` and
:math:`\downarrow\downarrow\uparrow\uparrow`) and the **spin-flip** block
(:math:`\uparrow\downarrow\uparrow\downarrow` and
:math:`\downarrow\uparrow\downarrow\uparrow`).  The same-spin blocks do not
contribute: a same-spin interaction cannot connect the up and down propagators
of the transverse loop, so it produces self-energy but no vertex.

For on-site interactions the components are

.. list-table::
   :header-rows: 1
   :widths: 24 34 24

   * - interaction
     - block occupied
     - component of :math:`W_{+-}`
   * - ``CoulombIntra`` :math:`U`
     - cross-spin
     - :math:`-U`
   * - ``CoulombInter`` :math:`V`
     - cross-spin and same-spin (the latter unused)
     - :math:`-V`
   * - ``Ising`` :math:`I`
     - as above
     - :math:`+I`
   * - ``PairHop`` :math:`J`
     - cross-spin
     - :math:`-J`
   * - ``Exchange`` :math:`J`
     - spin-flip
     - :math:`-(J + J^{\rm T})/2`
   * - ``Hund`` :math:`J`
     - same-spin only
     - :math:`0`
   * - ``PairLift`` :math:`J`
     - double spin flip (not used by :math:`W_{+-}`)
     - :math:`0`

``Hund`` and ``PairLift`` vanish not because the coupling is weak but because
their components lie outside the two blocks the vertex uses.

On the ``Ising`` normalization: all Wannier90-like k-space solvers read the
Ising file this way; the UHFk factor-1/4 discrepancy was resolved in version
2.0, while the separate real-space UHFr reader keeps its :math:`S^z`
convention.

.. note::

   These values differ from those published before H-wave's transverse channel
   was checked against exact diagonalization; four of the earlier entries were
   incorrect and one type was missing. Transverse susceptibilities produced by
   earlier versions with ``CoulombInter``, ``Hund``, ``Ising`` or ``Exchange``
   should be recomputed. Only ``chiq_pm`` is affected -- it does not feed
   ``chiq``, the self-energy, or the Eliashberg vertex.

``calc_type = "ring+ladder"`` validates, before the longitudinal solve, that
the **assembled transverse vertex is independent of** :math:`q` on the
(sublattice-folded) lattice, to a relative tolerance of :math:`10^{-10}`;
input failing this is rejected. The transverse pair
:math:`c^\dagger_{i a \uparrow} c_{j b \downarrow}` is non-local for an
off-site term, so such a term's vertex is not a function of :math:`q` alone
and cannot be represented. In practice this rejects off-site
``CoulombInter``, ``Ising`` and ``Exchange``, while off-site ``Hund`` and
``PairLift`` are accepted because their transverse vertex vanishes. Note that
a set of declarations whose members cancel or disagree is rejected earlier, at
read time (as of version 2.0: declaration files must be Hermitian-closed); and,
for the interaction types governed by this :math:`q`-independence check, an
inter-site pair that folds into the supercell under ``SubShape`` becomes an
intra-cell orbital pair and is representable. ``PairHop`` is the exception: its
locality is judged on the ORIGINAL (pre-fold) declarations, so an off-site
``PairHop`` is discarded -- or, under the bond-resolved transverse channel,
rejected -- even when ``SubShape`` folds it onto an intra-cell orbital pair
(see the warning below). The longitudinal (``ring``) channel is unaffected.

.. warning::

   Off-site ``PairHop`` entries are **not represented**, and this is a
   **permanent** restriction rather than a missing feature: an off-site
   ``PairHop``'s transverse contribution is a pair-hopping bilinear lying
   outside the particle-hole channel space
   :math:`c^\dagger_{i a \uparrow} c_{j b \downarrow}` that the transverse
   channel dresses, so representing it would require an enlarged bilinear
   basis. In the standard calculation such entries are discarded when the
   interaction is read, before this check runs, so they are neither rejected
   nor included; a warning naming every discarded declaration is written to
   the log. Do not rely on off-site ``PairHop`` in the standard RPA
   calculation; its longitudinal (spin/charge) content is represented by the
   bond-resolved longitudinal channel (``longitudinal_bond_channels = true``).
   Under
   the experimental bond-resolved transverse channel
   (``transverse_bond_channels = true``) an off-site ``PairHop`` declaration
   is **rejected with an error** instead, so that no silently incomplete
   transverse result is produced. On-site ``PairHop`` is fully supported in
   both cases. A DIAGONAL PairHop entry (equal orbitals) denotes the density
   term :math:`2P\, n_\uparrow n_\downarrow`; the interaction reader stores it
   with coefficient :math:`P` rather than :math:`2P`, consistently in both the
   longitudinal and transverse channels. Validation of such degenerate entries
   is tracked separately.

In every mode except a genuinely spin-mixing spin-orbital Hamiltonian
(spin-free, spin-diag, and the Sz-conserving spin-orbital case), the
transverse RPA susceptibility is obtained from the self-contained vertex
:math:`W_{+-}` above as

.. math::

   \hat{X}_{+-}(\mathbf{q})
   = \left[\hat{I} + \hat{X}^{(0)}_{+-}(\mathbf{q})\, \hat{W}_{+-}\right]^{-1}
     \hat{X}^{(0)}_{+-}(\mathbf{q})

The genuinely spin-mixing spin-orbital case is handled differently; see
the note below.

To enable the transverse channel calculation, set ``calc_type = "ring+ladder"``
in the input TOML file. This requires the ``general`` calculation scheme
(automatically selected).

.. note::

   In the spin-orbital mode, when the Hamiltonian genuinely mixes spins
   (e.g. spin-orbit coupling), the equation above does not apply.
   Instead the transverse channel is obtained by dressing the full
   spin-orbital space with the same antisymmetrized vertex (the direct
   interaction plus its on-site exchange crossing) the longitudinal
   spinful solve uses -- see ``spinful_vertex_exchange`` in the
   configuration reference -- and then extracting
   :math:`\chi_{+-}(\mathbf{q})` as the spin-flip block of that dressed
   tensor. Spin-mixing cross terms are therefore included only at the
   level of that antisymmetrized vertex, not exactly: the exchange
   crossing of an *off-site* interaction depends on two independent
   fermionic momenta and cannot be written as a single vertex
   :math:`W(\mathbf{q})`, so it is not implemented. Among the interaction
   types, only off-site ``Hund`` and ``PairLift`` declarations reach this
   dressing at all (every other type is either rejected or discarded when
   declared off-site, as described above), so their transverse content is
   only *partially* included, and a warning is logged when such a
   declaration is present. Because the extraction reuses the
   antisymmetrized longitudinal solve, the combination
   ``spinful_vertex_exchange = false`` (a ring-only compatibility switch,
   see the configuration reference) with ``calc_type = "ring+ladder"`` and
   a genuinely spin-mixing Hamiltonian is rejected.


Spin-orbital mode
*****************************

H-wave supports a spin-orbital mode, in which the input files index spin
and orbital in interleaved rather than block-separated form.  The solver
remaps that input to its internal spin-block order, which is also the
order the stored susceptibilities carry (they are marked
``index_convention = "spin_block"``).

In the normal mode, the combined index is :math:`i = s \cdot n_{\rm orb} + a`
(spin-block first), where :math:`s = 0, 1` is the spin index and
:math:`a = 0, \ldots, n_{\rm orb}-1` is the orbital index.
In the spin-orbital mode, the index is :math:`i = 2a + s`
(interleaved), which naturally accommodates spin-orbit coupling.

The spin-orbital mode is activated by setting ``enable_spin_orbital = true``
in the input TOML file. In this mode:

- The Hamiltonian is constructed in the full :math:`2n_{\rm orb} \times 2n_{\rm orb}` space
  without assuming spin conservation.
- All interaction types (``CoulombIntra``, ``CoulombInter``, ``Hund``, ``Exchange``,
  ``Ising``, ``PairLift``, ``PairHop``) are supported. An imaginary part on a
  ``CoulombInter``, ``Hund``, ``Ising``, ``Exchange`` or ``PairLift``
  coefficient is refused (a complex ``PairHop`` is accepted).
- The block decomposition is applied automatically when possible.
- Both the ``reduced`` and ``general`` calculation schemes are supported for spin-orbital systems
  in RPA. FLEX supports the spin-orbital mode on the ``general`` scheme with
  ``flex_hartree_fock = true`` only; see :ref:`flex_spin_orbital`.
- The ``Norbit`` value in the geometry file (``geom.dat``) is the **spin-orbital
  count** (= 2 × the number of physical orbitals = Wannier90 ``num_wann``), the same
  convention as UHFk.

.. note::

   **Migration (RPA):** RPA spin-orbital input written for version 1.0.x needs two
   changes. Double ``Norbit`` in ``geom.dat``, which is now the spin-orbital
   count, **and** renumber the orbital indices of the Transfer file from the
   spin-block to the interleaved order. The second change is not checked by the
   program; see :ref:`the migration of RPA spin-orbital input
   <rpa_so_index_migration>`.

.. _so_migration_note:

.. important::

   **Release and migration note: spin-orbital mode.** In spin-orbital mode:

   (1) ``[mode.param] orbital_site`` is ignored. The exchange of every
       R = 0 row, including rows between orbitals labelled as different
       sites, is included exactly. SO RPA, SO FLEX and SO hwave_sc results
       change for inputs that combine ``orbital_site`` with such rows.
   (2) An imaginary part on any coefficient other than PairHop is refused
       (it was silently folded before; see issue #302 for complex
       Exchange).
   (3) Under ``calc_scheme = "general"`` the spin-flip pair slots of the RPA
       ``chiq`` are computed also when the Hamiltonian does not mix the
       spins; they were zero before (see :ref:`rpa_which_array`). The same
       holds for a 9-column ``Transfer`` without spin-orbital mode.
   (4) Spin-orbital archives written before this version (fingerprint
       version 1 or none) must be regenerated (which command writes which
       file: see :ref:`sc_so_archive_checks`).

   To reproduce an earlier result, remove the affected rows or imaginary
   parts, or run the non-spin-orbital solver.

   In spin-orbital mode the value of ``orbital_site`` is not used, but it
   must be a non-empty list of non-negative integers. One WARNING is logged per run when the key
   is present: ``orbital_site is ignored in spin-orbital mode; all R=0 rows
   are treated exactly (see migration note)``.

.. _rpa_so_offsite:

**Off-site rows in spin-orbital RPA.** The spinful vertex of the RPA ring sum is the antisymmetrized vertex: the
direct term plus its exchange crossing. For the on-site rows and the in-cell
(:math:`\mathbf{R} = 0`) rows between different orbitals the crossing is
included exactly. For an off-site row (:math:`\mathbf{R} \neq 0`) the
crossing depends on both fermionic momenta and cannot be written as a function
of the transfer momentum :math:`\mathbf{q}` alone, so the off-site rows
enter the ring sum through their direct (Hartree-like) part
:math:`V(\mathbf{q})` only, as in the non-spin-orbital RPA. The spin-orbital
RPA logs this once per run, at INFO level, when the input has off-site rows::

   enable_spin_orbital: the off-site rows of <types> enter the spinful RPA vertex through their direct (Hartree-like) part V(q) only; the exchange (crossing) part of these off-site rows is not included in the ring sum. The on-site and in-cell exchange is included. For an exact treatment of the off-site exchange use hwave_sc with [eliashberg] bond_channels = true or FLEX with [mode.param] longitudinal_bond_channels = true.

``<types>`` is the sorted, comma-separated list of the interaction types that
have a nonzero off-site row. ``PairHop`` is not named in this list. The line
is not logged by FLEX (which, in spin-orbital mode, refuses off-site rows
without ``longitudinal_bond_channels`` and resolves their exchange exactly
with it; see :ref:`flex_spin_orbital`) or by the RPA that ``hwave_sc`` runs
internally. The bond paths of ``hwave_sc`` build their bond bubble
from the bare band, or from the ``green.npz`` of the spin-orbital FLEX with
bond channels named by ``[eliashberg] bond_green`` (see
:ref:`sc_so_bond_green`); the dynamic one reads the bond archive of that FLEX
run instead with ``chi0q_mode = "flex"`` (see :ref:`sc_so_bond_dynamic`).


.. _flex_second_order_kernel:

Second order of the general FLEX path
--------------------------------------

In ``mode = "FLEX"`` with ``calc_scheme = "general"`` the fluctuation
self-energy is built from the effective interaction

.. math::

   V_{\rm eff}(\mathbf{q}, i\nu)
   = \tfrac{3}{2}\hat{U}^s \left[\chi_s - \bar\chi\right] \hat{U}^s
   + \tfrac{1}{2}\hat{U}^c \left[\chi_c - \bar\chi\right] \hat{U}^c
   + W^{(2)},

where :math:`\bar\chi` is the bare bubble and :math:`\hat{U}^s`,
:math:`\hat{U}^c` are the spin and charge vertices of the ring. Written
this way the first two terms are the ring series from THIRD order on, and
the whole second order of the theory sits in :math:`W^{(2)}`, the exact
local second order described below (``[mode.param] flex_second_order =
"local"``, the default and the only accepted value; see the configuration
reference). The ring is contracted in the pair orientation of the next
paragraph.

The self-energy is :math:`\Sigma_{mn}(\mathbf{k}, i\omega) = (T/N)
\sum V_{(\mu m),(\nu n)}(\mathbf{q}, i\nu)\, G_{\mu\nu}(\mathbf{k} -
\mathbf{q}, i\omega - i\nu)`. The ring terms are matrix products in the
pair layout of the bubble, and they enter this sum with the two orbitals
of **both** pairs swapped, :math:`(\mu m) \leftrightarrow (m \mu)`. In this
orientation every order of the ring is the functional derivative of
:math:`\mathrm{Tr}\,(\bar\chi \hat{U})^n`, so the self-energy is
conserving (derivable from a Luttinger-Ward functional), and it is the
orientation of the exact second order :math:`W^{(2)}`. Earlier development versions
contracted the ring from third order on without the swap (issue #251); the
results of multi-orbital models with any inter-orbital interaction
(CoulombInter, Hund, Exchange, Ising, PairHop) change, while an intra-orbital
interaction alone (CoulombIntra) is unaffected. The bond-resolved channels
(``longitudinal_bond_channels``) follow the same rule inside every channel
block. (The Takimoto-Hotta-Ueda kernel, now retired -- see the end of
this section -- had kept the earlier orientation, so for inter-orbital interactions
it was not conserving.)

``flex_second_order = "local"``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Write the interaction with a generalised index :math:`p = (\text{site},
\text{orbital}, \text{spin})` as :math:`{\cal H}_{\rm int} =
\tfrac{1}{2}\sum V_{pq,rs} c^{\dagger}_p c^{\dagger}_q c_s c_r` and
antisymmetrise it,
:math:`\Gamma_{pq,rs} = V_{pq,rs} - V_{pq,sr}`. The exact second-order
(skeleton) self-energy is

.. math::

   \Sigma^{(2)}_{pp'}(\tau) = -\tfrac{1}{2} \sum_{qrs\,q'r's'}
   \Gamma_{pq,rs}\,\Gamma_{r's',p'q'}\;
   G_{rr'}(\tau)\,G_{ss'}(\tau)\,G_{q'q}(-\tau).

Every diagram of that sum whose two particle-hole lines close on ONE site
is representable by a vertex that depends on the transferred momentum
:math:`\mathbf{q}` alone, and is therefore carried exactly by
:math:`W^{(2)}`.

*On-site vertices.* Fixing the external spin and summing all three
internal spins :math:`\sigma = (\sigma_s, \sigma_r, \sigma_q)` gives

.. math::

   W^{(2),\,\rm on}(\mathbf{q}, i\nu)
   = \tfrac{1}{2} \sum_{\sigma}
     A^{\sigma}_{\rm on}\; \bar\chi(\mathbf{q}, i\nu)\; B^{\sigma}_{\rm on},

with :math:`A^{\sigma}_{\rm on}` and :math:`B^{\sigma}_{\rm on}` the
slices of the on-site :math:`\Gamma` that carry the two vertices, and
:math:`\tfrac{1}{2}` the skeleton symmetry factor. For a single-band
Hubbard interaction this collapses to the familiar
:math:`U^2 \bar\chi`.

*Off-site vertices.* The off-site terms the general path accepts are
density terms (``CoulombInter``, ``Hund``, ``Ising`` at :math:`R \neq 0`;
an off-site ``PairLift`` has no density content and contributes nothing).
With :math:`v^{\sigma\sigma'}_{\alpha\beta}(\mathbf{q})` their Fourier
transform, the corresponding factors live on the density slots of the
pair basis and are

.. math::

   A_v^{\sigma} = B_v^{\sigma} = -\,v(\mathbf{q}),

Here :math:`v^{\sigma\sigma'}_{\alpha\beta}(\mathbf{q}) = \sum_R
V^{\sigma\sigma'}_{\alpha\beta}(R)\, e^{i\mathbf{q}\cdot R}` is the Fourier
transform of the interaction file in its own orientation (:math:`\alpha` in
the original cell). On the density slots it enters with transposed orbital
indices (:math:`\alpha \leftrightarrow \beta`) and at :math:`-\mathbf{q}`,
as the ring vertex does (see the note "How the interaction enters the
RPA equation" above):
:math:`[A_v^{\sigma}]_{(\alpha\alpha),(\beta\beta)} =
[B_v^{\sigma}]_{(\alpha\alpha),(\beta\beta)} =
-\,v^{\sigma\sigma'}_{\beta\alpha}(-\mathbf{q})`. It is the same matrix the
ring vertex uses, understood as a matrix on the density slots of the pair
basis (zero on every other slot), so that each product with
:math:`\bar\chi` below is a
matrix product in that pair space, exactly as for
:math:`A^{\sigma}_{\rm on}` and :math:`B^{\sigma}_{\rm on}`. The complete
second-order kernel is then

.. math::

   W^{(2)} = W^{(2),\,\rm on} + \sum_{\sigma} \Big[
     A^{\sigma}_{\rm on}\,\bar\chi\,B^{\sigma}_{v}
   + A^{\sigma}_{v}\,\bar\chi\,B^{\sigma}_{\rm on}
   + A^{\sigma}_{v}\,\bar\chi\,B^{\sigma}_{v} \Big],

**without** the factor :math:`\tfrac{1}{2}` on the three off-site terms.
The reason is a counting one. Each physical second-order diagram appears
twice in the antisymmetrised sum above (the two copies differ by the
relabelling :math:`r \leftrightarrow s`, :math:`r' \leftrightarrow s'`),
which is what the symmetry factor :math:`\tfrac{1}{2}` compensates. A
vertex is representable by a :math:`\mathbf{q}`-only object when its
internal line sits on the site of its external line; for an on-site
vertex that holds for both copies, but an off-site vertex satisfies it in
its *crossed* placement only. A diagram containing an off-site vertex
therefore keeps at most one of its two copies, and the surviving one must
carry the weight :math:`2 \times \tfrac{1}{2} = 1`.

The resulting classification is:

.. list-table::
   :header-rows: 1
   :widths: 25 35 12 28

   * - Vertices
     - Placement of the off-site vertex
     - Local?
     - Weight in :math:`W^{(2)}`
   * - on-site / on-site (any type, any placement)
     - --
     - yes
     - :math:`\tfrac{1}{2}`
   * - on-site (any type) / off-site
     - every mixed diagram: one copy always has the off-site vertex
       crossed
     - yes
     - :math:`1`
   * - off-site / off-site
     - direct (bubble) topology
     - yes
     - :math:`1`
   * - off-site / off-site
     - exchange (crossed) topology
     - no
     - :math:`0`; see ``longitudinal_bond_channels``

The single class with weight zero -- the exchange skeleton of TWO
off-site vertices -- depends on both fermionic momenta and has no
:math:`\mathbf{q}`-only representation. It is resummed on the
bond-enlarged pair basis of the next section, so a run that needs full
second-order accuracy for an off-site interaction should set
``longitudinal_bond_channels = true``.

Two consequences worth naming. For an off-site :math:`V` alone on one
orbital the direct skeleton with its spin sum is
:math:`2 V(\mathbf{q})^2 \bar\chi`; and an on-site :math:`U` together
with an off-site :math:`V` produces the cross term
:math:`2 U V(\mathbf{q}) \bar\chi`, which no :math:`q`-only vertex built
from the Hartree part alone contains.

Retired: ``flex_second_order = "takimoto"``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Development versions before 2.0.0 built the general path from the Takimoto-Hotta-Ueda
form of the effective interaction,

.. math::

   V_{\rm eff} = \tfrac{3}{2}\hat{U}^s \chi_s \hat{U}^s
   + \tfrac{1}{2}\hat{U}^c \chi_c \hat{U}^c
   - \tfrac{1}{4}\left(\hat{U}^s + \hat{U}^c\right) \bar\chi
     \left(\hat{U}^s + \hat{U}^c\right),

i.e. :math:`W^{(2)} = \tfrac{3}{2}\hat{U}^s \bar\chi \hat{U}^s +
\tfrac{1}{2}\hat{U}^c \bar\chi \hat{U}^c - \tfrac{1}{4}(\hat{U}^s +
\hat{U}^c)\bar\chi(\hat{U}^s + \hat{U}^c)`, with its ring contracted
in the earlier pair orientation. It is exact at second order for a
single-band Hubbard interaction and approximate for every other term. It
was available as ``flex_second_order = "takimoto"`` until it was retired
(issue #253); the value is now refused at start-up with a message that
names ``"local"``. The results of development versions before 2.0.0 can therefore no
longer be reproduced by a setting; use an earlier revision for that.

Single-band inputs containing only ``CoulombIntra`` agree with those
versions to round-off, while every multi-orbital on-site interaction
(:math:`U'`, ``Hund``, ``Ising``, ``Exchange``, ``PairHop``,
``PairLift``) and every off-site interaction changes the general-path
result.

.. note::

   With ``longitudinal_bond_channels = true`` the channel-0 block of the
   bond-resolved effective interaction is built by the same kernel, and
   for a single-band :math:`U + V` input it agrees with the retired
   expression as well (the bond-resolved channels already carried the
   exact direct :math:`V` second order). The bond-resolved blocks are exact at second
   order on every bond, inter-orbital ones included: the mixed on-site
   :math:`\times` bond blocks read the bond side at the transposed orbital
   pair (issue #192).

.. _rpa_longitudinal_bond:

Bond-resolved longitudinal channel (experimental)
-------------------------------------------------

The ring resums the longitudinal (spin/charge) channel with a vertex that
depends on the transferred momentum :math:`q` only. For an off-site
interaction :math:`V_{ab}(R)` that vertex carries the Hartree part
:math:`V_{ab}(q)` but not the exchange (Fock) crossing, whose
particle-hole pair sits on the bond :math:`(i, i+R)` rather than on one
site: the crossing depends on the two fermionic momenta and has no
:math:`q`-only representation. With ``longitudinal_bond_channels = true``
(``calc_type = "ring"``, ``calc_scheme = "general"``, spin-free system) the static
longitudinal channel is instead resummed on the bond-enlarged pair basis
of the Eliashberg bond-channel extension: the pair index runs over
``(m, l_1, l_2)`` with :math:`m` a bond channel (the on-site
:math:`R = 0` and every declared off-site displacement, closed under
:math:`R \to -R`), the bare bubble is
:math:`\bar\chi_{m l_1 l_2;\, m' l_3 l_4}(q) = -\frac{T}{N}\sum_k
e^{ik\cdot(R_m - R_{m'})} G_{l_1 l_3}(k+q)\, G_{l_4 l_2}(k)` at
:math:`\Omega = 0`, and the vertex is the standard ring's pair-space
matrix in the :math:`m = m' = 0` block plus, on the bond diagonal
:math:`(m, l_1, l_2) = (m', l_3, l_4)` with :math:`m \neq 0`, the
exchange crossing of the off-site term, :math:`w_t\, \mathrm{Re}\,
V^{(t)}_{l_1 l_2}(R_m)`, where :math:`w_t` is the same per-type
coefficient the on-site exchange slot uses (``CoulombInter``
:math:`(+1, -1)`, ``Hund`` :math:`(-1, +1)`, ``Ising`` :math:`(+1, -1)`,
``Exchange`` :math:`(+1, +1)` for the spin and charge channels). A declared row :math:`V_{ab}(R)` of
the interaction file occupies the slot :math:`(m, a, b)` of the channel
with :math:`R_m = -R`, and its reverse row :math:`V_{ba}(-R)` the slot
:math:`(-m, b, a)`: that is the channel whose exchange crossing acts on
the bond of a transfer row :math:`(R, a, b)` (issue #232; earlier
development versions filed the row on the channel :math:`R_m = R`, i.e. on the
opposite bond). The dressed objects
:math:`\chi_s = [1 - \bar\chi S]^{-1}\bar\chi` and
:math:`\chi_c = [1 + \bar\chi C]^{-1}\bar\chi` and their
:math:`(m = 0, m' = 0)` blocks are written under the
``longitudinal_bond_*`` keys of the ``chiq`` file; the ``chiq`` array in
that file is not overwritten and stays the standard ring result. When every off-site coefficient is zero the
collapsed blocks equal the standard ring's static spin/charge channels;
with a nonzero off-site coefficient they differ by the exchange crossing.
The bond blocks were verified against exact diagonalization at first
order in the coupling for off-site ``CoulombInter``, ``Hund``, ``Ising``,
``Exchange`` and ``PairHop`` (same-orbital and inter-orbital bonds), and the
Hartree-only vertex was verified to miss the same data. An off-site
``Exchange`` has no Hartree (channel-0) content; its longitudinal content
is the bond-diagonal Fock crossing alone, and its spin-flip content
belongs to the transverse channel. An off-site ``PairHop``
(:math:`J P^\dagger_i P_j`) has no Hartree content either: it couples a bond
pair to the pair of the same orientation with the other spin, i.e. the
channel of :math:`-R_m` with the orbitals swapped, as
:math:`J e^{-i q\cdot R_m}` at :math:`(m, a, b) \to (-m, b, a)` in both the
spin and the charge channel (read off the exact-diagonalization response
entry by entry).

Limitations of this version: real off-site coefficients only; no
sublattice folding, no
``chi0q_init``, no ``enable_spin_orbital``; ``Nmat`` must be even; the
gate cannot be combined with ``transverse_bond_channels``; in ``mode =
"FLEX"`` the same key selects the self-consistent Hartree-Fock FLEX
treatment of :ref:`flex_bond_hf`. Each RPA
denominator is checked for conditioning at every :math:`q` and the run
is refused inside the instability region (the smallest scores are
reported as ``longitudinal_bond_cond_min_s`` / ``_c``); the estimated
peak host memory is checked against ``longitudinal_bond_memory_cap_gb``
before any expensive step. On the CPU the estimate covers building the Green
function, the static bond bubble and the dressing of the bond channels,
together with the arrays held during the last two: the Green function and its
tail at all ``Nmat`` frequencies, and ``chi0q`` (twice: also with the spin
indices) and the ring ``chiq`` at the frequencies kept by
``matsubara_frequency``. With ``gpu = true`` the Green function and the bubble
workspace are in device memory, which is not covered; the estimate then
covers ``chi0q`` and ``chiq``, the dressing, which runs on the host, and the
copy of the Green function and its tail back to the host at the end. It never
covers the workspaces of the ring calculation itself, which can need more
memory.

.. _flex_bond_hf:

Bond-resolved FLEX with Hartree-Fock renormalisation (experimental)
--------------------------------------------------------------------

With ``flex_hartree_fock = true`` (``mode = "FLEX"``, ``calc_scheme =
"general"``, spin-free system; for spin-orbital input see
:ref:`flex_spin_orbital`) the FLEX self-energy is the sum of two
components that are iterated together,

.. math::

   \Sigma(k, i\omega_n) = \Sigma_{\rm HF}[G](k) + \Sigma_{\rm fluct}[G](k, i\omega_n),

where :math:`\Sigma_{\rm HF}[G]` is the frequency-independent Hartree-Fock
self-energy of EVERY accepted interaction term (on-site and off-site;
``PairLift`` contributes zero on a paramagnetic density) built by the same
kernel the UHFk solver uses, from the equal-time density matrix
:math:`\rho_{ab}(r) = T \sum_n G_{ab}(r, i\omega_n) e^{i\omega_n 0^+}`
of the dressed Green function (evaluated exactly for the static part of
:math:`\Sigma` and with an :math:`O(N_{\rm mat}^{-3})` tail for the rest),
and :math:`\Sigma_{\rm fluct}` is the second-and-higher-order fluctuation
self-energy. Without the option the first-order terms a single chemical
potential cannot absorb (orbital-dependent on-site Hartree shifts, the
:math:`k`-dependent Fock term of an off-site interaction) are silently
dropped; with it the theory is exact at first order in every coupling,
:math:`\Sigma_{\rm HF}` is linear in each coefficient, and a fluctuation-free
run reproduces the paramagnetic UHFk fixed point. A user mean field
(``trans_mod`` / ``green_init``) is not folded into the band: the band stays
the bare transfer and the mean field becomes the initial static self-energy
:math:`\Delta H = H_{\rm mod} - H_0`, so it is never counted twice. (An
interaction already contained in the bare band is a different matter: the
optional correction ``flex_hf_double_counting`` subtracts a Hartree-Fock
reference from :math:`\Sigma_{\rm HF}`, see
:ref:`flex_hf_double_counting_tutorial`.) The
self-consistency is accepted when three residuals -- of the total
self-energy, of the Green function and of the split components -- all fall
below ``EPS`` for three consecutive iterations (the iteration log prints
them with a ``[pass k/3]`` counter); the chemical potential is re-solved from
the dressed Green function every iteration.

With ``longitudinal_bond_channels = true`` in addition, the fluctuation
self-energy is built on the bond-enlarged pair basis of the previous
section at every bosonic frequency: the bubble :math:`\bar\chi_{mm'}(q,
i\nu)` is assembled block by block from the dressed Green function, the
spin and charge channels are dressed batch-wise in frequency with the same
vertices :math:`S`, :math:`C` (channel-0 block: the general path's vertices
including the Hartree part :math:`V(q)`; bond-diagonal blocks: the exchange
crossing :math:`w_t V^{(t)}_{l_1 l_2}(R_m)`), and the effective interaction
is

.. math::

   W = \tfrac{3}{2} S (\chi_s - \bar\chi) S + \tfrac{1}{2} C (\chi_c - \bar\chi) C + W^{(2)},

the ring series from third order on plus the exact second order
:math:`W^{(2)}`: on the channel-0 block the second-order kernel of the
standard general path, built by the same accumulator (see
:ref:`flex_second_order_kernel`), so that with every off-site coefficient
zero the run is identical to the standard Hartree-Fock FLEX;
on the mixed channel-0/bond blocks :math:`\tfrac{1}{4}(S \bar\chi S + C
\bar\chi C)` (the exchange skeleton of the off-site interaction, once) and
zero on the bond-bond blocks (their ring second order is the direct skeleton
again). The self-energy is

.. math::

   \Sigma_{ab}(k, i\omega_n) = \frac{T}{N} \sum_{q, \nu} \sum_{m m'} \sum_{cd}
   e^{+i(k-q)\cdot(R_{m'} - R_m)}\, W_{(m, c, a), (m', d, b)}(q, i\nu)\,
   G_{cd}(k - q, i\omega_n - i\nu),

with the bond form factor on the internal leg at both ends of :math:`W`
(the block :math:`(m, m')` of :math:`W` pairs with the phase of the bubble
block :math:`(m', m)`), realised as real-space rolls of :math:`G`. At second
order in the couplings this reproduces the direct and exchange skeletons of
the off-site interaction exactly (pinned by an independent real-space
enumeration), including the :math:`UV` cross term. The standard general path
already carries the direct skeleton and the :math:`UV` cross term exactly and
misses only the exchange skeleton of two off-site vertices (the retired
Takimoto-Hotta-Ueda expression kept half of the direct :math:`V^2` term and
no :math:`UV` cross term at second order). (With ``longitudinal_bond_channels = true`` the bond-resolved blocks
are exact at second order on every bond, inter-orbital ones included: the
mixed on-site :math:`\times` bond blocks read the bond side at the
transposed orbital pair, issue #192.)

An off-site ``Exchange`` (:math:`-J S^+_i S^-_j`) or ``PairHop``
(:math:`J P^\dagger_i P_j`) is accepted by the bond channels (not by
``flex_hartree_fock`` alone, where its first order would enter without any
higher order), and both are built the same way below. An Exchange's longitudinal content is the bond
(Fock) crossing (a PairHop's is the reversed-bond, orbital-swapped coupling of the
longitudinal bond channels); its second order mixes spin-flip and density vertices
across bonds, which the rule above does not carry. With an off-site
``Exchange`` or ``PairHop`` declared, the second order of EVERY block is therefore built
directly in the bond-enlarged basis, :math:`W^{(2)} = \tfrac{1}{2}\sum
A(q)\,\bar\chi(q, i\nu)\,B(q)` over the spin labels, from every pair of
antisymmetrised interaction entries in every placement; the second-order
self-energy then equals the independent real-space enumeration on every
tested combination (Exchange alone, with on-site Kanamori terms, with
density terms on the same and on other bonds, the Heisenberg bond). Beyond
second order FLEX counts the transverse spin fluctuations as two copies of
the longitudinal one, which is exact only for a spin-rotation (SU(2))
symmetric interaction: on a bond that requires
:math:`J_{\rm Exchange} = J_{\rm Hund} - 2 J_{\rm Ising}` (each row with its
partner), and the run logs a warning for every declared bond that breaks it.
The exact second order needs its own factors -- two ``(nvol, ND, ND)``
arrays per contributing spin triple, counted against
``longitudinal_bond_memory_cap_gb`` -- and two extra ``ND x ND`` products
per triple at every :math:`(q, i\nu)`, so declaring an off-site
``Exchange`` raises the cost of a map noticeably; nonzero off-site
``PairLift`` rows enter this second order too, and their displacements must
be kept by ``longitudinal_bond_max_shells``.
The ordinary
``chi0q``, ``chiq_s``, ``chiq_c`` outputs of such a run are the
:math:`(m = 0, m' = 0)` blocks of the bond-resolved objects of the last map;
the sixteen ``longitudinal_bond_*`` static keys of the previous section are
written as well, and the full dynamic channels on request
(``longitudinal_bond_output_full``). Restarts: ``sigma.npz`` stores the two
components (``sigma_convention = "split"``) and only such an archive can seed
a run with ``flex_hartree_fock = true``; a legacy archive is converted with
``hwave_sigma_split`` (``--zero-static``, ``--static static.npz`` or, for a
UHFk mean field, ``--uhfk-trans-mod trans_mod.npz --bare-transfer
transfer.dat``). Domain of this version: spin-free general scheme, uniform
Matsubara grid (CPU or GPU), no sublattice, no external field, real off-site
coefficients, off-site ``Exchange`` and ``PairHop`` only with
``longitudinal_bond_channels = true``; the estimated peak
memory of the whole solve is checked against
``longitudinal_bond_memory_cap_gb`` and the frequency batch is chosen to fit
it. Without the bond channels, ``flex_hartree_fock = true`` also runs on
the sparse-ir basis (``matsubara_basis = "ir"``; on that basis on the CPU
only, while on the uniform grid both paths also run on the GPU); see
:ref:`Hartree-Fock on the IR basis <flex_hf_ir_tutorial>`.

.. _flex_spin_orbital:

Spin-orbital FLEX (experimental)
--------------------------------

With ``enable_spin_orbital = true``, ``mode = "FLEX"``, ``calc_scheme =
"general"`` and ``flex_hartree_fock = true``, FLEX runs in the full
spin-orbital space. The Green function, the self-energy and the
susceptibilities carry the generalized index :math:`p = s\, n_{\rm orb} + a`
of dimension :math:`n_d = 2 n_{\rm orb}` (spin-block order, marked
``index_convention = "spin_block"``), and the one-body Hamiltonian is kept
in this :math:`n_d \times n_d` form even when it happens to be
spin-diagonal. The self-energy is again :math:`\Sigma = \Sigma_{\rm HF}[G]
+ \Sigma_{\rm fluct}[G]` (see :ref:`flex_bond_hf`). Here
:math:`\Sigma_{\rm HF}` is the Hartree-Fock term of every interaction, Fock
term included, evaluated on the full spin-orbital equal-time density with
its spin-off-diagonal blocks; it is built by the same kernel as UHFk's
spin-orbital mode.

The fluctuation part is a single particle-hole channel. Let
:math:`\Gamma` be the antisymmetrized spinful vertex: the direct
interaction plus its on-site exchange crossing, which is the vertex the
spinful RPA resums (``spinful_vertex_exchange``). Let :math:`\bar\chi` be the
bare bubble on the spin-orbital pair basis. Then

.. math::

   \chi = \left[\hat{I} + \bar\chi\,\Gamma\right]^{-1} \bar\chi, \qquad
   V = P\left[\Gamma\left(\chi - \tfrac{1}{2}\bar\chi\right)\Gamma\right]
     = P\left[\Gamma\left(\chi - \bar\chi\right)\Gamma
       + \tfrac{1}{2}\,\Gamma\bar\chi\Gamma\right].

The first term is the ring series from third order on. The second is the
exact second order: the antisymmetrized vertex produces the direct and the
exchange second-order diagrams alike, hence the factor :math:`\tfrac{1}{2}`.
No separate second-order kernel is needed. :math:`P` swaps the two orbitals
of both pairs, :math:`(\mu m) \leftrightarrow (m \mu)`. This is the
orientation of :ref:`flex_second_order_kernel`, in which the order-:math:`n`
term is the functional derivative of :math:`\mathrm{Tr}\,(\bar\chi
\Gamma)^n`, so the approximation is conserving. The single channel carries
every spin structure at once: charge, longitudinal and transverse spin, and
their mixing under spin-orbit coupling. There is no spin/charge split, so
:math:`\chi` is written to ``chiq.npz`` as ``chiq`` with
``chi_convention = "spin_orbital"``.

The implementation is validated in two ways:

- *Second order against exact diagonalization.* On a single site with
  three orbitals and a random spin-mixing one-body term, the :math:`O(x^2)`
  coefficient of the fluctuation self-energy equals that of the exact
  remainder :math:`\Sigma_{\rm ED} - \Sigma_{\rm HF}[\rho_{\rm ED}]` for
  every interaction type (``CoulombIntra``, ``CoulombInter``, ``Hund``,
  ``Ising``, ``Exchange``, ``PairHop``, ``PairLift``), within a relative
  :math:`2 \times 10^{-3}`, spin-off-diagonal blocks included.
- *The spin-conserving limit.* Take a spin-diagonal model written in the
  spin-orbital encoding, with a spin-rotation invariant on-site interaction
  (``CoulombIntra``, ``CoulombInter``, ``Hund``, ``Exchange``, ``Ising``,
  ``PairHop``, with :math:`J_{\rm Exchange} = J_{\rm Hund} - 2 J_{\rm
  Ising}`). Its self-consistent solution equals that of the spin-free
  Hartree-Fock FLEX to round-off: both self-energy components,
  :math:`\mu` and :math:`N`.

Without spin-rotation invariance the two FLEX forms agree at second order
but differ beyond it. The spin-free form :math:`\tfrac{3}{2}\hat{U}^s
\chi_s \hat{U}^s` counts the two transverse spin fluctuations as copies of
the longitudinal one. That is exact only for an SU(2)-symmetric
interaction. :math:`\Gamma`, by contrast, resums the transverse channel with
its actual vertex. So ``Hund``, ``Ising`` or ``Exchange`` declared on its
own, or any set with :math:`J_{\rm Exchange} \neq J_{\rm Hund} - 2 J_{\rm
Ising}`, gives a different result from third order on. ``PairLift``
(:math:`\Delta S_z = 2`) is not spin conserving at all. The spin-free
general path keeps its exact second order but has no channel for its
transverse content beyond that; the spin-orbital FLEX carries it.

Domain of this version:

- the general scheme with ``flex_hartree_fock = true`` and the other
  conditions of that switch;
- without ``longitudinal_bond_channels``: on-site and in-cell
  (:math:`\mathbf{R} = 0`) interactions only (the exchange crossing of an
  off-site interaction is not a :math:`\mathbf{q}`-only vertex); an
  off-site row is refused. With ``longitudinal_bond_channels = true``
  off-site rows are accepted (see *Bond channels* below);
- an imaginary part on a ``CoulombInter``, ``Hund``, ``Ising``, ``Exchange``
  or ``PairLift`` coefficient is refused;
- ``spinful_vertex_exchange = true``;
- no ``sigma_init`` / ``trans_mod`` / ``green_init``: the run starts from
  the bare Hartree-Fock state;
- an Extern field is accepted: the file uses physical orbital indices and
  adds ``coeff_extern`` :math:`\cdot H_1 \otimes \sigma^z` to the band
  (up spin :math:`+`, down spin :math:`-`), a Zeeman field when
  :math:`H_1` is on-site (see :ref:`sc_spin_polarized`).

The reduced scheme refuses spin-orbital input. The Eliashberg solver
(``hwave_sc``) reads the spin-orbital FLEX outputs of a run without bond
channels, with ``frequency = "static"`` (see :ref:`sc_spin_orbital`) and
with ``frequency = "dynamic"`` (see :ref:`sc_spin_orbital_dynamic`); for a run
with bond channels see below.
``hwave_tsweep`` runs it with ``warm_start = false`` (the spin-orbital FLEX
takes no seed).

**Bond channels.** With ``longitudinal_bond_channels = true`` the single
spinful channel is resummed on the (spin-orbital pair) :math:`\times`
(bond) basis of the spin-orbital Eliashberg bond path
(:ref:`sc_so_bond_static`): :math:`B` bond channels :math:`m` (the on-site
point and every declared off-site displacement, closed under reversal),
``ND = B n_d^2`` slots. The bond vertex :math:`\Gamma_B` is the
antisymmetrized spinful vertex with every row on its own bond: the direct
part of an off-site row in the on-site channel, as a function of
:math:`\mathbf{q}`, and its exchange crossing in the channel of its
displacement. With the bond-resolved bubble :math:`\bar\chi_B(q, i\nu)` of
the dressed Green function at every bosonic frequency,

.. math::

   \chi_B = \left[\hat{I} + \bar\chi_B\,\Gamma_B\right]^{-1} \bar\chi_B, \qquad
   W = P_B\left[\Gamma_B\left(\chi_B - \tfrac{1}{2}\bar\chi_B\right)\Gamma_B\right],

and the self-energy is the bond transport of :ref:`flex_bond_hf` (the bond
form factor on the internal leg at both ends of :math:`W`) on the
spin-orbital index. :math:`P_B` is the orbital swap :math:`P` of the
on-site path within each bond channel,
:math:`P_B[M]_{(m;\,x y),(m';\,z w)} = M_{(m;\,y x),(m';\,w z)}` (no
channel reversal, no phase). What
is exact: :math:`\Sigma_{\rm HF}[G]` of every row (off-site rows and complex
``PairHop`` included); the second order, direct and exchange, of every row
(the term :math:`\tfrac{1}{2}\Gamma_B\bar\chi_B\Gamma_B`); beyond it the
ring series of the bond-resolved spinful channel. At :math:`B = 1` the
run is the on-site spin-orbital FLEX; in the SU(2) limit it reproduces the
non-spin-orbital bond FLEX of :ref:`flex_bond_hf` (self-energy times the
unit matrix in spin; the susceptibility projects onto its charge,
longitudinal and transverse spin channels). The run, its keys, its memory
and its outputs are described in :ref:`flex_so_bond_tutorial`; in this
version it runs on the CPU or, with ``gpu = true``, on the GPU
(:ref:`flex_so_bond_gpu`), and writes ``chi0q``/``chiq`` as the channel-0
blocks of the last SCF iteration; with ``longitudinal_bond_output_full =
true`` it also writes the spin-orbital bond archive of the final Green
function (:ref:`flex_so_bond_archive`). ``hwave_sc`` reads its
``green.npz`` through ``[eliashberg] bond_green`` on the bond paths
(:ref:`sc_so_bond_green`), and its bond archive on the dynamic bond path with
``chi0q_mode = "flex"`` (:ref:`sc_so_bond_dynamic`). A FLEX-only ``hwave_tsweep`` runs it with ``warm_start =
false``, as above.

.. [1] `K. Yoshimi, T. Kato, H. Maebashi, J. Phys. Soc. Jpn. 78, 104002 (2009). <https://journals.jps.jp/doi/10.1143/JPSJ.78.104002>`_
