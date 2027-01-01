# PC-91688 · Sharp N (log N)^(3/4) directed passage for the branching random walk in fixed d ≥ 2 and for the planar Dirichlet free field

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Sections 1–5 address PC-91688. At a fixed height threshold the number of columns below it is an exact endpoint for every coarse row. Refining this cumulative function preserves all coarser rows before rounding. Concavity pays for unbalanced splits. A variable-length code controls the number of choices. Section 6 allows each transverse coordinate to cut the other intervals into smaller pieces. Section 7 uses Dirichlet energy and Gaussian comparison on the first intervals where two path constructions differ.

## Reproduction

Run `python3 -B check.py` using Python 3.9 or later, with assertions enabled, and compare stdout to [check.txt](check.txt). The standard-library script tests every nondecreasing list at $N=2,4,8$, plus deterministic and seeded tests through $N=128$. It checks exact coefficients, dyadic nesting, prefix reconstruction and rounding costs. The final checks include 300,125 row comparisons in three dimensions, vertical interpolation and separation margins in the free-field proof.

## Scope and provenance

The claim refers to the explicit upper-bound question, which uses exponent $3/4$. The lower bound in the cited paper rules out the older exponent $1/2$ in the title. The two extensions address §5 questions 2 and 4 of that paper. No leading constant or thick-point count is claimed. The proofs are analytic, with finite consistency tests and no independent review yet.

[Xiaotian Li, problem proposal #15750](https://github.com/OpenRSI-Foundation/physics-commons/issues/15750) · [Shmalo, Theorems 1 and 2 and §§3–5](https://doi.org/10.5281/zenodo.25550392) · [Ganguly, Ginsburg and Nam, discussion after Theorem 4](https://arxiv.org/abs/2411.08018v3)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
