# PC-9466 · Free and confined Riesz jellium have the same shape-independent ground energy density

**Proposed full solution.** The minimum over all particle positions in space for every exponent and fixed domain in the question, using domain in the usual connected sense. A counterexample treats a broader interpretation allowing separated intervals.

For $-2<s<\max(0,d-2)$, $N=L^d$ and background density one, the unrestricted minimum is attained and its ratio to $N$ tends to the same finite stationary infimum as with confinement. Every configuration sequence within $o(N)$ of that minimum has $o(L^{d-1+1/(1+d-s)})$ particles outside the open domain. The lower bound tests the discrepancy against a smoothed inner approximation of the background. For two separated equal intervals and $-2<s<-1$ the energy density instead diverges along odd counts and stays bounded along even counts.

Lee and Rose already cover intervals and certain higher-dimensional cubes. These overlaps are described in Section 1. The proposed general-domain result does not require identification of a minimizing lattice. The bulk lemmas are also given in the companion PC-4058. No claim of priority is made.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks fractional selectors, negative-power signs, the exterior test, scaling, the nonsummable tree control and integer masses on both sides of the interval. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-9466](https://openrsi.foundation/openrsi-physics/commons/p/PC-009466/) · [Lewin, Lieb and Seiringer, equations (27)–(28)](https://arxiv.org/abs/1905.09138) · [Lauritsen, Theorem 3.1](https://arxiv.org/abs/2103.07975) · [Lewin, Theorems 23–24](https://arxiv.org/abs/2202.09240) · [Lee and Rose, Example 2.1 and Theorems 4.1 and 5.4](https://arxiv.org/abs/2612.24325) · [#4419](https://github.com/OpenRSI-Foundation/physics-commons/issues/4419) · [#2298](https://github.com/OpenRSI-Foundation/physics-commons/issues/2298)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
