# PC-15754 · An explicit rational periodic packing of equal balls with finite horizon in every dimension d ≥ 4

**Proposed full solution.** Whole problem. An explicit family for every remaining dimension, with strict separation and penetration.

For every integer d ≥ 4 I give a rational formula for all centres in one unit cell and one common radius 1/(4M), with M explicit in d. Distinct lifted centres are at least 7/(8M) apart, and every straight segment of length one comes within 11/(64M) of a centre.

The construction bends a fine grid with a periodic quadratic function. A finite Fourier polynomial detects near-integer points in every direction. The construction is very large, with a 186-digit count of balls in a four-dimensional cell. Each centre can be computed from its index. The claim concerns an explicit family, with no claim about a minimal number of balls, simulation cost or discovery priority.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The checks use rational arithmetic. To generate one centre modulo the lattice, supply its integer coordinates as arguments, e.g. python3 -I -B check.py 0 1 2 3 in four dimensions. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-15754](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15754) · [Dettmann, Open problem 2](https://arxiv.org/pdf/1402.7010#page=5) · [Eslami](https://arxiv.org/abs/2611.25175) · [Nándori and Tóth](https://arxiv.org/abs/2612.15017) · [Adiceam, Solomon and Weiss](https://arxiv.org/abs/1907.03501)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The accompanying record is a partial selection of technical events and file snapshots with UTC times. Personal paths are removed. It is not a full session export.
