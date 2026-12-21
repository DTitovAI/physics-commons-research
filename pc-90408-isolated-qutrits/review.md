# Scope, comparisons and attempted falsification

The [public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90408) is T5 from [Rajchel-Mieldzioć et al.](https://arxiv.org/abs/2508.04777), also [proposal #3592](https://github.com/OpenRSI-Foundation/physics-commons/issues/3592). The new bounds count isolated points under full local unitaries with sites labeled. T5 would require finite cardinality for a whole quotient with more than one point. A large finite lower bound cannot certify this.

## Prior work used

* [#3772](https://github.com/OpenRSI-Foundation/physics-commons/issues/3772) and its [ternary classification and tangent proof](https://github.com/DTitovAI/physics-commons-research/blob/08e8f805c3fb17a383b803d144dda9425c73aa02/pc-90408-ame-orbits/qutrits.md) give the six and 240 isolated labeled stabilizer classes. We use both the saturation of the tangent bound there and the labeled counts. The two rank signatures in this submission occur outside those orbits.
* [#3791](https://github.com/OpenRSI-Foundation/physics-commons/issues/3791), [§§2–5](https://github.com/H-Freax/physics-commons-submissions/blob/9dace53a06b7317133ad25efe63b12dab4fe3f7e/PC-90408/submission/solution.md), gives an odd-site pure-code theorem, six-site distinguishing invariants and modular Jacobian certificates for stabilizer examples. The new states are isolated in the full AME locus. Here we use integer moments and a modular minor bound on a derivative split by cosets, and allow arbitrary pure logical states of two qutrits in the finite-sector proof.
* [Danielsen](https://arxiv.org/abs/0801.3773), Table 3 and §7, with the [later classification](https://arxiv.org/abs/1106.2428), is the outside classification input at the stabilizer level. The explicit 840 lower bound beyond stabilizers does not require an exhaustive catalog. This comparison is relative to the cited work. No global priority claim is made.

## Checks of the boundaries

1. In the isolation test include all nine coordinates even when some coefficients vanish. With occupied slots alone the derivative loses columns. The complexification uses both signs of every label, and reductions apply only to nonzero minors for a lower bound on rank. We separately bound that rank from above using the full local group.
2. The phase independent of the graph slot is harmless for the zero equations but can change the four-site flattened matrix ranks. After including it, both signature orbit sizes are 420 and the families remain disjoint. A separate computational-basis numerical check constructed both tensors and traced all complementary cuts. Each triple marginal was within $5\cdot10^{-17}$ entrywise of $I/27$. The four-site histograms agreed with tolerance $10^{-9}$ on singular values. The included reproduction uses exact arithmetic instead.
3. At rank $n-2$, extension is a conclusion of the two-qutrit lemma. The blocking test uses a private flag, never a transitivity assertion about all blocking sets. Deleting a pair in the support computation does not force both endpoints to vanish. The clique branches retain all compatible alternatives.
4. The rephasings used for orbit counting are physical one-site operations. A general change of logical Pauli coordinates is used to solve equations only. It need not be a product of physical unitaries. In particular the exceptional seven-site cases with local row phases are not declared to be stabilizer states.
5. Lower symmetry, including states without a Pauli eigenbasis of the given rank even after product basis changes, remains a genuine gap. No proof of finiteness or infinitude there is claimed.

Please check the swap identity, blocking enumeration, passage from logical to physical symmetries, and isolation minors independently.
