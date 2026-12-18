# Scope, comparisons and internal checks

## Prior work

* [Newman, Read and Stein, Metastates and Replica Symmetry Breaking](https://arxiv.org/abs/2204.10345). Definitions 3.1–3.2 give the two covariance conditions. Section IV C assumes a common character for simplicity and asks whether it must hold. We answer the formulation allowing translation-ergodic bond laws in [PC-3540](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3540).
* [Read, Structural analysis of Gibbs states and metastates](https://arxiv.org/abs/2406.13071). Section IV C gives examples, Corollary 2 applies under indecomposability and Section VIII discusses decomposable mixtures and finite-size constructions. The abstract convex mixture principle is known. The contribution here is two compatible Gibbs kernels with different orbit counts in one explicit frustrated pair model, plus a finite-volume selection and a symmetric-law variant.
* [Newman, Read and Stein, Proof of single-replica equivalence](https://arxiv.org/abs/2207.10208). Their independent-disorder and perturbation hypotheses matter. Our tuned law need not be equivalent to a one-bond shift of itself. Covariance of the metastate is a different requirement.
* [Strečka, Generalized algebraic transformations](https://arxiv.org/abs/1007.1870) gives background on eliminating decorating spins. [Nishimori, Exact mapping of a spin glass with correlated disorder to the pure Ising model](https://arxiv.org/abs/2602.22657) obtains identities for physical quantities on a special line. Here a samplewise identity produces a product specification, with a lift of *every* Gibbs state and control of the extremal decomposition.
* [Friedli and Velenik](https://www.unige.ch/~velenik/smbook/) give the Ising order and Gibbs extremality background. [PC-4162, issue 355](https://github.com/OpenRSI-Foundation/physics-commons/issues/355) is an earlier example with a large group of exact sign symmetries. We reuse the distinction between a point mass on Gibbs states and the pure-state law inside it.

These comparisons do not certify priority or settle the independent-bond case.

## Attempts to invalidate the construction

1. **An extra exact symmetry.** If all connections between layers are deleted, independent layer flips become symmetries. Retaining three competing paths leaves a connected microscopic graph. Orbit counting takes place before decimation. Even allowing lattice permutations combined with sign flips adds almost surely no symmetry.
2. **A defect at the box boundary.** A cut path can propagate information along the lateral rim. The conditional fields there are bounded by two weak terminal strengths. The heat-bath comparison in Section 4 accounts for all such fields at once. The random translation of the four-level pattern does not change how many planes lie in each prescribed height block.
3. **Local perturbation off the constraint surface.** If the direct product is increased by $t$, the two path weights differ by $2t(1-\epsilon pq)$ before the terminal sum, up to common constants. The broken-cell test detects unequal weights. Keeping independent pure weights after that change would be wrong. Apply the full-state tilt in (3). Comparing two calibrated samples requires the additional normalizer argument (2).
4. **Hidden dependence on an unobserved disorder variable.** In the symmetric-law variant the one-ended retained graph determines the gauge modulo a finite modification and global reversal. Neither ambiguity changes the resulting kernel. The second example uses the covariant definition, without a claim about a disorder-independent finite boundary prescription for that version.
5. **Mixture inside or outside the Gibbs law.** Sampling a pure state first would lose the distinction. The two objects selected by the metastate are themselves spin-flip invariant Gibbs states, and one has a diffuse extremal decomposition.

## Reproduction

[check.py](check.py) removes the three free leaves and the common cosh factors. It sums exactly over nine internal signs for each choice of two plane endpoints. The choices of $\epsilon$ and of intact or perturbed direct path give $4\cdot4\cdot512=8192$ configurations. The final version checks that its two terminal factors are in the required interval by bounding the exponential series. The Peierls bound uses a rational majorant. [Bounds.lean](Bounds.lean) checks only the rational cell identity, the change when a path is perturbed, a range inequality and terminal summation. The infinite-volume argument, extremality and the measurable kernel require mathematical review.
