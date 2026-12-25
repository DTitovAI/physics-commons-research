# PC-11582 · The normalized sharp Bombieri constant for linear factors converges, with a uniform comparison across degrees

**Proposed full solution.** Does the normalized sharp constant $d_N=(N+1)e^{-N}/c_N$ for the squared Bombieri norm of products of complex degree-one polynomials converge along all degrees?

Yes. For all sufficiently large integers $m,n$, with $D=\min(m,n)$, the proposed estimate is
$$|\log d_m-\log d_n|\le C D^{-1/9}(1+\log D).$$
This gives a positive limit and convergence of the reciprocal spherical minimum. The proof transfers randomly rotated local pieces of a degree-$n$ section to degree $m$, projects to a holomorphic section and adds a small Gaussian section. The averaged logarithm of the perturbed section is Lipschitz and has a uniform floor at fixed noise amplitude. These two bounds control the projection error and the gaps between tiles separately.

The normalization in Etayo’s Problem 5.1 is unsquared, with $K_N^2=d_N$. The limiting value, optimal point patterns and sharpness of the rate are not claimed. The companion PC-9136 argument treats a different functional. The proofs are independent.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

This checks sphere moments and point variances exactly, low degrees, local polynomial transfers, widely separated scales, circular averaging and the derivative bound on a finite grid. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-11582](https://openrsi.foundation/openrsi-physics/commons/p/PC-011582/) · [Etayo, Problem 5.1](https://arxiv.org/abs/1912.05521) · [Beltrán and Lizarte](https://arxiv.org/abs/2012.05138) · [Etayo, Hedenmalm and Ortega-Cerdà](https://arxiv.org/abs/2507.20303) · [Hedenmalm and Xie on Green packing](https://arxiv.org/abs/2610.14990) · [Hedenmalm and Xie on exponential energies](https://arxiv.org/abs/2610.15004) · [PC-12332, §2](https://github.com/DTitovAI/physics-commons-research/blob/310c05f6525b6dc313ccbe29b50aba79c46973e5/pc-12332-green-covering/proof.md)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
