# PC-3961 · A corner rules out the smooth-filament Oseen expansion and has a nonlinear two-ray profile

Denis Titov · Proposed full solution · For expert assessment

At every fixed opening strictly between 0 and π on a closed embedded piecewise smooth filament and for sufficiently small nonzero |Γ|/ν, the vorticity has a strict deficit relative to the straight Oseen peak throughout a separating slab of thickness comparable to h = √(νt). Every continuous local continuation joining the arms crosses the slab. Where a regular tube of radius proportional to h exists across that crossing, even allowing arbitrary odd corrections on normal disks, the L² error is at least c|Γ| h^(−1/2). This excludes the much smaller remainder in the smooth expansion. The actual rescaled inner profile converges to the nonlinear self-similar solution of the two tangent rays, with local O(h^(1/4)) error for sides C² up to the corner.

The full claim concerns the extension of the smooth-core asymptotics near the corner. It leaves open weaker tracking of geometry alone, descriptions omitting a corner layer and large-circulation behavior. The spatial error test uses an embedded normal tube on a short crossing arc. The peak obstruction needs no tube.

[Proof](proof.md) · [Internal review](review.md) · [Research log](log.md) · [Selected technical record](trace.jsonl)

## Reproduction

Use Python 3.9 or later with assertions enabled, in this directory. No external packages are needed.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

The first check compares the heat formula for two half-rays to numerical quadrature and tests the straight-line control. The second uses a closed square and checks the powers in the cutoff balance and cancellation of odd terms. The continuum estimates are analytic.

[Expected output](checks.txt) · [File digests](SHA256SUMS)

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-003961/) · [Danesi, Merino and Vega, introduction](https://arxiv.org/abs/2610.13457) · [Fontelos and Vega, Theorem 1](https://arxiv.org/abs/2311.12246) · [Fontelos, Ispizua and Vega, (1.7)](https://arxiv.org/abs/2607.21439) · [Bedrossian, Germain and Harrop-Griffiths, introduction](https://arxiv.org/abs/1809.04109)

OpenAI Codex assisted in derivation, drafting and internal checks. The time-stamped technical events are a selection covering the mathematical work and tests. Some searches, commands, attempts, intermediate output and edits are omitted. Local environment identifiers are omitted. This record does not represent a complete session export.
