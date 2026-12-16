# Minimality tests and comparison with prior work

## Logical scope

In a cyclic vacuum representation with an exterior matrix pair, the following three tests together exclude ray collapse.

* The two-branch comparisons of Section 2 of [the proof](proof.md).
* Equality of the spacelike marginal for the full comparison, for each tested input.
* Exact vacuum return on the comparison.

The list is irredundant for the stated **operator theorem**. The examples below test logical implications. They are not offered as relativistic collapse models. A different list of postulates can be sufficient, as illustrated by the joint filter argument in Section 6. We make no assertion that all formulations of no-signalling imply the first two tests.

Use $\mathcal H=\mathbb C^2\otimes\mathbb C^2$, exterior $M=M_2\otimes I$, vacuum $\Omega=(|00\rangle+|11\rangle)/\sqrt2$, and all pure inputs.

1. Drop binary consistency. Leave $\Omega$ unchanged and perform a projective second-bit measurement on all other rays. Each input separately keeps its exterior marginal, and there is genuine selective reduction. Yet the equal mixture of $\Omega$ and the orthogonal $\Phi_-=(|00\rangle-|11\rangle)/\sqrt2$ retains coherence $1/4$ between $00$ and $11$ after the rule. The equivalent mixture of $00$ and $11$ has zero coherence. Thus the omitted test detects the difference. Even a continuous example is obtained by applying that measurement with probability $1-|\langle\Omega,\psi\rangle|^2$ and doing nothing otherwise. The two mixtures still give the same discrepancy.
2. Drop exterior equality. Measure the projectors onto $\Omega$ and its complement. This preserves the vacuum and is an ordinary linear instrument. For input $00$ the first marginal changes from a pure state to the equal mixture.
3. Drop vacuum return. Always measure the second bit. This is consistent for all mixtures and leaves the exterior marginal intact, but reduces the vacuum with leakage $1/2$.

The kinematics have content as well. With a product vacuum instead of $\Omega$, the second-bit measurement can preserve it. Cyclicity then fails. For an abelian exterior of diagonal two-by-two matrices on a single qubit take a real cyclic vacuum $(1,1)/\sqrt2$. Randomize equally between a ray and its entrywise conjugate. The averaged density transforms by $(\rho+\rho^{\mathsf T})/2$. This is positive, consistent for mixtures, preserves the diagonal and the vacuum, and changes a complex ray. A general abelian algebra cannot replace the noncommutative exterior in the proof. A unital matrix pair is a sufficient algebraic witness. Necessity of that specific matrix size among all noncommutative algebras is not claimed.

## Which part of the literature is being extended?

* [Myrvold](https://arxiv.org/abs/1709.03219) gives the relativistic Markovian obstruction, using evolution operators and vacuum stability. [Witten, §2](https://arxiv.org/abs/1803.04993) reviews vacuum cyclicity. Our argument uses the same vacuum structure. Its input consists of whole-experiment probability tests. It also reconstructs individual compatible record maps, gives a sharp disturbance bound and controls an approximate exterior error.
* [Simon, Bužek and Gisin](https://arxiv.org/abs/quant-ph/0102125) relate ensemble equivalence, no-signalling and linearity. We explicitly assume only the binary comparisons used in polarization. [Kitajima, Lemma 8 and Theorem 9](https://arxiv.org/abs/1704.01229) treats a local map with a positive extension fixing a commuting spacelike algebra, under further algebraic hypotheses for complete positivity. Our quantitative module estimate applies to arbitrary global observables in $B(\mathcal H)$. The cyclic vector then determines the global dilation from the vacuum output, and the construction also applies to dominated event maps. Neither the general mixture observation nor the Reeh–Schlieder mechanism by itself is presented as new.
* [Muciño, Okon, Sudarsky and Wiedemann, §6.3](https://arxiv.org/abs/2608.26474) discuss state-dependent smearing as a possible way around a fixed-operator argument. State dependence of individual trajectories remains allowed here. The crucial question is whether operationally equivalent input pairs give equivalent averaged output in the same context. A dependence on past data can evade this test. Spacelike filtering also gives a restricted conclusion without requiring that comparison on standalone inputs.
* [Gundhi, Diósi and Carlesso](https://arxiv.org/abs/2507.06954) analyze a colored-noise master equation. Long-time production rates and a finite bounded-surface vacuum comparison are different tests. We do not assume that this model supplies the latter with the required exterior property. [Piccione](https://arxiv.org/abs/2610.10980) discusses a history-dependent prescription with a modified physical state space and lack of positivity on the full standard state space. The dense ordinary preparation domain and positive outputs used here must be checked separately there. No inconsistency of either particular proposal is inferred.
* [Bedingham](https://arxiv.org/abs/1003.2774) uses further degrees of freedom. [Tumulka](https://arxiv.org/abs/2002.00482) discusses a finite-particle framework. The relevant cyclic exterior and standard-sector assumptions cannot simply be imported into these constructions.

Thus the negative result identifies a boundary for model construction. If a theory allows bounded, observable changes of rays with exact vacuum return in the indicated sector, some two-branch or exterior comparison must fail. In a formulation with a merely controlled vacuum, see [the quantitative tradeoff](tradeoff.md). Finite energy production alone does not settle that case.
