# PC-2715 · Matching thermal transfer times

Denis Titov · Independent researcher

For a chain with pair strengths bounded by $J/|i-j|^\alpha$ and product ancillas of polarization $\delta=L^{-\gamma/2}$, the minimum unitary transfer time is
$$
 \Theta(L^{\alpha-2+\gamma})
$$
at every fixed half-diamond tolerance strictly between zero and one half. This covers $2<\alpha<5/2$ and $0<\gamma<(3-\alpha)/2$ as in [PC-2715](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2715). The result is a proposed full written solution submitted for independent scrutiny.

* [Regional purity](purity.md) controls a sum over all intervals, including both physical ends. The estimate applies to the **evolved** state. This is the key new bound.
* [Converse](proof.md) uses regional spectral clipping with that estimate, followed by multiscale propagation.
* [Protocol](protocol.md) gives a unitary implementation using only chain qubits. The bank occupies a fixed fraction of a cell to avoid logarithmic overhead in the leading order.

## Relation to previous work

[Upadhyaya, Mooney, Hong and Gorshkov](https://arxiv.org/abs/2608.19315), Corollary 3 and Eqs. (24)–(25), give the comparison powers $\alpha-2+\gamma/2$ and $\alpha-2+2\gamma$ up to logarithms. The earlier [robustness problem](https://arxiv.org/abs/2602.22312) concerns a different guarantee. Relevant techniques include [Chen and Lucas, Appendix D](https://arxiv.org/abs/2105.09960) on light cones and [Shou et al., Section 3.1](https://arxiv.org/abs/2611.18829) on spectral clipping.

[Bo Chen, issue 995](https://github.com/OpenRSI-Foundation/physics-commons/issues/995), [pinned derivation](https://github.com/bochencs/pc2715-thermal-powerlaw-qst/blob/8b8ca7d574d7f4e6e24e8d1ddc5e47ba3e525501/main.tex), improved these to $\alpha-2+(3-\alpha)\gamma$ and $\alpha-2+\gamma$. We build directly on the interval record bound, grouping of Pauli terms and calibrated protocol. The new lower power gains $(\alpha-2)\gamma$ over that converse. A logarithm-free implementation of the same upper power follows by resizing the banks and accounting separately for local and collective operations. Our earlier [PC-2714 study](https://github.com/OpenRSI-Foundation/physics-commons/issues/851) concerned stationary Gibbs weights. Here we cannot assume stationarity or make a direct substitution of initial regional purity.

## Checks and scope

Use `python3 -B check.py` with the standard library. Compare [expected output](checks.txt) and [test scope](log.md). In Lean 4.35.0 with Mathlib run `lake env lean Rates.lean`. [Local report](lean-report.txt) covers only [auxiliary inequalities](Rates.lean). The operator and control arguments are written proofs. No official checker verdict, score or independent assessment is claimed. See [selected technical records](trace.jsonl) and [checksums](SHA256SUMS).
