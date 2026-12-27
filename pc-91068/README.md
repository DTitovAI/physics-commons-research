# PC-91068 · At least 19 tangent Michelsons are needed for the exact spherical timing identity

Denis Titov · Partial result · Expert verification

The unrestricted lower bound increases from 17 to 19, leaving 19 ≤ N ≤ 24. At 17 or 18 the rank-17 projection forces the modulus of its unnormalized off-diagonal kernel to be 0 or 1. I derive fixed pair averages and nonnegative rotation kernels and give an integer separating row on each locus. Exact rational Bernstein subdivision proves the required strict inequalities for every relative orientation, including coincident sites.

[Proof](proof.md) · [Internal review](review.md) · [Research log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run in this directory with Python 3.9 or later. Use the standard library and leave assertions on.

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

Both integer rows are embedded in the verifier. Read §§3–6 of the proof for the order of the coordinates and the sign argument. The first program verifies the finite certificate. The second tests some of the same calculations using different formulas. [Expected output](checks.txt) · [File digests](SHA256SUMS).

## Scope and sources

No symmetry is assumed. The proof excludes two sizes and does not decide any size between 19 and 23. The original upper construction is credited to the proposers. The spherical-design collection is background for the proposed construction. Only the cited note is used for the upper bound.

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-091068/) · [Zhang and Cui, Matching a spherical gravitational-wave array](https://github.com/DelicateNorman/spherical-timing-array/blob/0f3b661fd36cae0b88e3a1648913459449b411e1/proof.pdf) · [Hardin and Sloane, Spherical Designs](https://neilsloane.com/sphdesigns/)

OpenAI Codex assisted with the mathematical derivation, writing and tests. The technical file contains selected events with sensitive material excluded. It is an incomplete record. The programs are local checks authored for this submission. The problem has no official checking program.
