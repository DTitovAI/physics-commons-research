# Scope and internal review

[Public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90331) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3053)

The exponent and examples of equality come from the [original proof of Zhang and Cui](https://github.com/DelicateNorman/dyadic-perfect-tensors/blob/f39ce2b9912f7ddd835384e3baa3f63ffddd88cb/proof.md). For stabilizer multi-entropy see also [Czech et al.](https://arxiv.org/abs/2610.26814). Our comparison is to the stated results, without a claim of exhaustive priority.

* [#3283](https://github.com/OpenRSI-Foundation/physics-commons/issues/3283) covers additive arrays with phases and a general contraction-order estimate. The new proof uses its additive theorem and adapts the degree reduction to just two axes.
* [#3354](https://github.com/OpenRSI-Foundation/physics-commons/issues/3354) covers odd-prime stabilizers, and binary ones for $r\le k/2$ or $r=k$. The uniform binary range was $k\le2$. Its simultaneous truncation estimates and generic pencil calculation are used as inputs. The present improvement covers all $k\le112$, all locally isotropic triple projections, and eventually all dyadic indices for each fixed binary stabilizer.

## Stress tests

* For the common core, simple pairwise intersections of three planes would not ensure coincidence. The two-site cancellation identity must be applied to the same two labels before exchanging indices. In the reduced code the kernel of projection away from a triple has to be retested. Triple interpolation in the extracted subcode supplies precisely that test.
* Projection along a generic plane is used only to bound the common kernel. Requiring a complement over the two-element field would be an unjustified restriction. The top monomial in the lost direction costs $k$, included in (4).
* A one-slot restriction need not have the rank of its two-slot compression. The Schur estimate uses the two-slot rank $s$, and the leading block is eliminated over a ring where its constant term is invertible. Both specializations are lower bounds on generic rank.
* The reproduction checks the projected nullity directly at 2, 4, 8 and 16 and obtains equality for the quaternary test. The five-qubit cycle and field tests recover excesses 74 and 508 at index eight. A ten-qubit graph has a nonzero local form, and two product tests enter the intermediate incidence range. Products are controls only, as their bounds also follow by multiplication. The negative excess in the ten-qubit test is permitted since it is a nullity minus $kN$.
* For arbitrary complex tensors the Pauli reduction need not exist. Even for binary stabilizers the finite range of potentially uncovered indices can grow with $k$. No unrestricted tensor theorem or new extremizer is claimed.

Please review the common subcode, two-axis estimate, and rank gain in the second pencil independently.
