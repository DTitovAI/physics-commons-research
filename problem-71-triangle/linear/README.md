# Why two copies suffice here while linear disjoint-head identities alone cannot work on this cube

This is a comparison of proof systems. It applies to the complete inflation with two copies of each source, including any subgraph. Larger inflations are outside this claim.

## Exact extension for the ideal law

[ideal.json](ideal.json) lists 63 words with strictly positive rational **mixture weights**. For each word sample a uniform image under the 1,152 group elements described in [the proof](../proof.md), including multiplicities. The word order is

```text
A00 A01 A10 A11 B00 B01 B10 B11 C00 C01 C10 C11
```

The common denominator of the mixture weights is 54,778,949,443,584. [check.py](check.py) verifies their sum and the following two facts by integer counting. It checks all 4,096 possible words for each marginal.

1. $(A_{00},B_{00},C_{00})$ and $(A_{11},B_{11},C_{11})$ have the product of two ideal EJM laws.
2. $A_{00}$ is uniform and independent of $(A_{11},B_{10},B_{11},C_{01},C_{11})$.

Invariance gives the same statements after swapping copies, relabeling parties and permuting symbols. For any readout rate apply independent output channels to the twelve entries of this random word. The two facts continue to hold with the processed law. In particular they hold for 2% and 2.36% uniform readout replacement.

## Exhaustion of the linear identities

A head is an observed marginal of a single consistent triangle. Its source copies must be disjoint from those used by all other heads and the tail.

* A head with at least two nodes uses all three source types. Complete it to its triangle. Every disjoint remaining node lies in the opposite triangle. Fact 1, followed by marginalization, gives the head law and independence from the rest.
* A singleton head can be carried to $A_{00}$. Exactly the five nodes in fact 2 are disjoint from its two source copies. That fact gives independence from every allowed remainder.
* For several heads remove one at a time. The preceding arguments apply at each step. Thus the joint marginal of all heads and the tail factors into the product of the prescribed head laws times the tail marginal.

Any term obtained by centering a table on such heads against their prescribed product law therefore has expectation zero, including after every allowed symmetry. Any pointwise cancelling transfers preserve this. A sum of these terms cannot be strictly positive on every word because the explicit probability distribution would then give it positive mean.

This also applies when only part of the cube is used, by taking the corresponding marginal. It imposes no restriction on the number of terms or table precision. It does **not** exclude a linear proof with more source copies. The probability distribution just constructed satisfies a relaxation. The conditional-square inequality shows it cannot come from independent classical sources.

For context, Gitton and Renner [Appendix C, Table 3](https://arxiv.org/abs/2510.15143) already report limitations of small linear inflations. The point of providing this rational distribution is to make the comparison with our particular two-copy proof directly checkable.

## Reproduce

From the main directory run `python3 -I linear/check.py`. The optional rediscovery command is in [the search notes](../search/README.md).
