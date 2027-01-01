# Technical record for PC-9801

27 December 2026 UTC. [Question and source list](https://openrsi.foundation/openrsi-physics/commons/p/PC-009801/).

## Development

I first considered local arc estimates when several zero labels become close. The argument principle gives a comparison independent of all arc lengths. Source checks located prior smooth results, which redirected the effort to transported Hölder data. I used the known pressure identity through two stable inequalities, checked uniqueness with a logarithmic modulus, and compared the fixed-label selection with a second convex chord argument. I checked the arbitrary mean case separately.

I found no earlier submission under this number in the checked catalogue, contribution register or open and closed submission texts. Sun, Theorem 8.1 of Weak sign arcs, already proves the smooth finite-sign criterion. Sun also gives a smooth global-regularity preprint. A prior smooth fixed-label argument is linked below. The new scope proposed here is the combination of a winding reduction, a one-sided test and a full terminal interval estimate at a single retained label for Hölder transport.

[Chen, Theorem 3 and §7](https://arxiv.org/pdf/2107.04777) · [Hou, Qin and Song](https://arxiv.org/abs/2611.36523) · [Sun, Theorem 8.1](https://hexagonmath.org/pdf/2612.01647v1) · [Sun, finite zero set](https://hexagonmath.org/pdf/2612.05422v1) · [Sun, pressure and smooth result](https://hexagonmath.org/pdf/2612.05437v1) · [Earlier single-positive-strain case](https://hexagonmath.org/pdf/2612.00816v1) · [Earlier smooth fixed-label test](https://itsdavis.com/solved-conjectures/results/de-gregorio-circle/proof/)

## Checks

The pressure identity is checked on 15552 coefficients of 576 profiles. Exact rational chord computations compare 288 crossing lists, including close roots. The Riccati identity check uses floating point. These tests concern individual steps. See the [review](review.md), [reproduction commands](README.md) and [output](checks.txt).

## Record scope

The [selected technical events](trace.jsonl) contain public retrieval metadata, comparison results, technical notes, proof and test snapshots, commands and test outputs. Batch timestamps mark completion, and notes are dated when recorded. Some searches, commands, attempts, intermediate edits and outputs are omitted. Personal data and local environment identifiers are excluded from the selection. All times shown are UTC. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and checks. No independent expert assessment is included.

## Revision · 1 January 2027 UTC

[Review #16914](https://github.com/OpenRSI-Foundation/physics-commons/issues/16914). I removed the shortcut about restarting alone. The stopped supremum estimate is the uniform step for the mollified solutions. The revision also spells out equality of the two maximal times for smooth data, the bounds on the lifts, the seminorm measurability and the choice of an argument basepoint. The sampled polynomial values are only diagnostics. The sign follows from the sum of squares.

The original technical selection covers the earlier version. This entry describes the revision. The model checks are separate from expert verification of the proof.
