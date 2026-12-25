# PC-9153 · The order-N entropy correction for planar logarithmic transport at a prescribed nonuniform density

**Proposed full solution.** The full order-N expansion for every probability density in the question, including unbounded densities and unbounded supports. Every coordinate has exactly the prescribed law and the particle count is fixed.

With ordered pairs, $[F_N(\rho)-N^2 I_{\log}(\rho)+(N/2)\log N]/N$ converges to $C_{\log,2}-\tfrac12\int\rho\log\rho$, with the same constant as for the unit square. The proof requires just $\int\rho\log_+\rho<\infty$ and the stated logarithmic moment. It combines a local Gaussian variance lower bound with exact marginal replacement and multiscale integer rounding for the upper bound.

This addresses Cotar and Petrache, Remark 1.7, equation (1.10) in dimension two. The proof uses the cited planar Gaussian comparison and Lauritsen’s uniform equality. The passage from unordered to ordered sums is made explicit. The planar Gaussian lemma also appears in my companion PC-2821 submission.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks the heat integral against an Epstein derivative, density scaling, Gaussian convolution, exact marginal probabilities and integer mass accounting. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-9153](https://openrsi.foundation/openrsi-physics/commons/p/PC-009153/) · [Cotar and Petrache, Remark 1.7](https://arxiv.org/pdf/1707.07664#page=5) · [Lauritsen, Theorem 2.1](https://arxiv.org/pdf/2103.07975#page=3) · [OpenAI, Universal optimality of the triangular lattice, Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Universal-optimality-of-the-triangular-lattice-September-23-2026/paper.pdf) · [#4419](https://github.com/OpenRSI-Foundation/physics-commons/issues/4419) · [#4422](https://github.com/OpenRSI-Foundation/physics-commons/issues/4422)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
