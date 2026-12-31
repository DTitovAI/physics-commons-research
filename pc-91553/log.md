# PC-91553 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Two growing-population regimes, including sequences approaching positive marked density and a larger range of arbitrary period remainders.

[#15693](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693) gives the threshold reduction and [#15807](https://github.com/OpenRSI-Foundation/physics-commons/issues/15807) gives the central transfer Hessian and bounded-minority results. [#15927](https://github.com/OpenRSI-Foundation/physics-commons/issues/15927) proves optimality for $T\ge C k^{13/2}$. Spatial resolvent bounds and a separate expansion in total gap variation give the two regimes below.

## Development

A numerical test falsified global submodularity, leading to the exact sign obstruction in the appendix. The central comparison was then localized. Uniform bounds from summing the reciprocal Fourier multiplier control a single defect. For arbitrary remainders, applying the inverse to a differentiated source gains a full power of separation. Keeping one fast factor in the linear error and using a weighted contraction for the higher orders gives the larger neighborhood in the proof.

## Verification and scope

The script encloses a mixed ratio by exact rational arithmetic. It also tests 65,504 marked configurations at periods 3 to 16 in floating point and compares derivatives in six finite mixtures of exponentials. The asymptotic theorems are analytic.

The constants are existential. General comparable densities are open. A rational certificate at period 30 rules out extending the mixed sign inequality to all positions. It does not refute the balanced-spacing conjecture.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3, NumPy and pypdf were used during research. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, exploratory calculations, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
