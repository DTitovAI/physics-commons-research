# Scope and internal checks

## Comparison

The [proposal by Qingyun Qian, issue 3566](https://github.com/OpenRSI-Foundation/physics-commons/issues/3566) requires a fixed NPT state, one rank and every number of copies for an upper bound. This submission leaves the global bounds unchanged.

* [Chen and Đoković, Theorem 5 and Lemmas 7–8](https://arxiv.org/abs/1602.04416v1) exclude rank at most four and already give rank-five examples depending on a prescribed finite copy count. Their argument includes contraction against separable factors. We do not claim the qualitative existence of such examples. Here two separable endpoints give a relative inequality for every subset of insertions, with an explicit inverse-linear window for a different family.
* [Lei, Song, Chen and Liu, Propositions 5, 7, 8 and Example 6](https://arxiv.org/abs/2608.03710v1) give the family, one-copy interval and obstruction on a subspace for two copies. We independently derive the required endpoint, then control the entire grouped Schmidt-rank-two test on a subinterval. In particular the result through six copies for their Example 6 uses no restriction to a spectral subspace.
* [Faisal, Section IV](https://arxiv.org/abs/2611.34921v2) supplies the reversed-block test. That work assumes invertibility in its presentation. We ask whether the test itself could apply to a singular, symmetric-support example. Section 5 answers this negatively for all entangled states with such support. We use the criterion as motivation and prove the obstruction directly. We do not re-certify the Werner upper bound.

## Fragile points

The rotation in Section 2 is allowed on the lower bound, which is invariant under upper-block unitary conjugation. Applying it directly to the original quadratic form would require a symmetry that was not assumed. Equality on the displayed diagonal matrices checks the sharp endpoint and the sign. At $a$ the minimizing unrestricted matrix has rank three.

The planar reflection in Section 3 is necessary for the stated orbit calculation. Without it the two complex characters can have unequal weights. The code checks all entries both with and without that step.

At fixed Schmidt rank, positivity on one factor need not persist after tensoring an arbitrary positive operator. The other factors of each comparison (5) are separable, including $B$. The proof never assumes that $\rho(x)^\Gamma$ for $x<a$ is separable. The downset example in Section 4 rules out using the scalar inequalities alone for seven copies at $1/7$. It does not construct a distillation witness.

In Section 5 the upper right block has the reversed order. With ordinary order its range condition would give only the already known symmetry. Rectangular Kraus spaces and degenerate singular values are handled in (7). A zero matrix span gives the trivial zero operator. Testing on a pure entangled symmetric control detects the reversed order. The argument concerns product maps in (1), not arbitrary tests or protocols.

The checks are internal. The numerical orbit comparison supports the algebraic calculation, which supplies the proof. Independent verification of the arguments and novelty is requested.
