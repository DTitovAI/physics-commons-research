# PC-91626 · Research log

1 January 2027, UTC. Denis Titov (DTitovAI).

## Question and prior work

Quantitative determination of the limit. How efficiently do upper ball tests give globally feasible lower certificates, and what follows for convergence in the physical dimension?

My [#16075](https://github.com/OpenRSI-Foundation/physics-commons/issues/16075) proves convergence and computes the limit. [#16112](https://github.com/OpenRSI-Foundation/physics-commons/issues/16112) gives the lower programs, the current numerical bracket and upper error $O((\log n)^{4/3}/n^{2/3})$. [#16538](https://github.com/OpenRSI-Foundation/physics-commons/issues/16538) gives a physical upper rate $O((\log\log d)^{4/3}/(\log d)^{2/3})$ and a faster lower rate. This follow-up improves both upper rates.

## Development

A distance-only overlap would avoid dependence on the choice of tree end. Cutting the depth weights directly obstructs this invariance. Cutting the Hankel matrix along antidiagonals preserves it. A dyadic partition bounds the negative trace, and shifted Cauchy inequalities iterated to the edge of the support force a matching leading loss. The larger radius for physical dimensions follows by using a tighter simultaneous word-trace tolerance.

## Verification and scope

The exact finite tests cover 99 tapers and triangle partitions, a 22-vertex local example and 101 rational signed Hankel examples. The asymptotic and probabilistic arguments are analytic.

The optimality statement concerns (4), not the actual errors of the optima. No narrower decimal bracket or equality with $\sqrt{3/8}$ is claimed. The physical-dimension corollary uses the trace and concentration estimates of #16538. The deterministic proof is independent of them.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.
