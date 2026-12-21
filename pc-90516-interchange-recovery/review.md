# Scope, prior work and counterchecks

[PC-90516](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90516), from [3798](https://github.com/OpenRSI-Foundation/physics-commons/issues/3798), is the full-spectrum part of [Shapiro's Question 4](https://arxiv.org/abs/2610.14373v1). [Submission 4436](https://github.com/OpenRSI-Foundation/physics-commons/issues/4436) and its [pinned proof](https://github.com/sultan11th/physics-commons-research/blob/3b7be916b426410f78f2cb8add015c7c2b18295a/pc-90516/proof.md) show why a number of moments bounded independently of graph order cannot suffice. The constructions here use spectral multiplicities at individual energies. They give a partial answer to the first question.

## Attribution

* The fourth moment and the standard block are classical inputs given in Shapiro's paper. [Alon and Kozma](https://arxiv.org/abs/1009.3723) compute the probability of a single long cycle from the Laplacian by an alternating hook expression. Their full-cycle product corresponds to the **twisted** trace in Section 3. The new direction pursued here goes from the ordinary unlabelled regular spectrum back to the Laplacian via characteristic $p$, followed by explicit inversion.
* The common lowest energy used for the prime-power interval follows from the [spectral gap theorem](https://arxiv.org/abs/0906.1238). The second mechanism uses the [complete graph scalar of Cesi](https://arxiv.org/abs/0902.0727) and tensor comparison. Its multiplicity test itself needs only the standard block. The [two-row spectrum paper](https://arxiv.org/abs/2605.17501) concerns information in a specified representation. The input here supplies no such label.
* For example generation only, [Zhao, Theorem 27](https://www.math.uchicago.edu/~margalit/repthy/Basic%20summary%20of%20young%20tableaux.pdf) is the usual multiplicity-one branching rule. The tests compare the resulting spectrum to direct computation at order five. No claim of priority is made for branching, the cycle identity or the fourth moment.

## Internal challenges

**Can unwanted representations imitate the gated spectrum?** For any connected competitor, each ordinary energy occurs at least $n-1$ times per copy. In (2) all deficits are nonnegative, and equality forces every one of them to vanish. This argument works even if one has no information on the competitor's partition blocks. The boundary at $n$ has zero weight. The example $K_6$ minus two disjoint edges has extra copies exactly there. By contrast $K_{3,3}$ fails the certificate.

**Could the prime-power reduction have hidden cancellation?** Distinct subset sums need not be assumed. At a given real exponent interpolation tests the entire eigenspace. The integer alternating coefficient reduces to the dimension because the left cycle has prime-power order, independently of diagonalizing the right operator. The first positive term of a reduced product cannot come from a subset of two positive entries. For four vertices the formal ambiguity in the proof shows why losing track of carries could invalidate an unconditional inference.

**Does connectedness matter?** Yes. A disconnected graph contributes a zero ordinary eigenvalue even after removal of one constant, and the product vanishes. The prime component plus isolates uses a separate index argument. It is checked explicitly on a triangle and two isolates.

**Do the tests go beyond order nine?** Yes. Integer arithmetic on a complete graph with the edges of one clique removed gives the following stress tests. For $K_n$ minus $K_t$ the ordinary nonconstant eigenvalues are $n-t$ repeated $t-1$ times and $n$ repeated $n-t$ times by subtracting the clique Laplacian. A triangle uses zero or one vertices inside the deleted clique. The script constructs the interchange multiplicities independently, then inverts the product or applies (2).

| $n$ | $t$ | mechanism | triangles |
|---:|---:|---|---:|
| 11 | 7 | prime | 46 |
| 12 | 5 | arbitrary order, threshold | 140 |
| 25 | 20 | prime power, endpoint | 210 |
| 27 | 18 | prime power, endpoint | 732 |

General connected graphs of composite order outside the tests and arbitrary disconnected graphs remain open here. All checks are internal. The card has no official verification program.
