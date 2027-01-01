# PC-91722 · The square maximizes the first attractive Robin eigenvalue among all unit-area quadrilaterals

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Read [the proof](proof.md) in order. Section 1 treats the triangular hull. Sections 2–4 reduce convex competitors to two scalar inequalities. Section 5 handles the unbounded range, and Section 6 describes the finite certificate. The length correction in (11) matters even where both preliminary tests are inconclusive.

## Reproduction

Run `python3 -B check.py` in this directory using Python 3.10 or later, standard library, with assertions on. Compare with [check.txt](check.txt). The certificate uses integers, with scale $2^{56}$. Its subdivision starts from the whole closed box and requires every leaf to pass. The rectangle polynomial check uses rational numbers.

## Scope and provenance

This is a computer-assisted proof. The two inequalities (12) and the bounds leading to them are essential. The 128 floating-point integration comparisons are diagnostics only. The conclusion concerns the attractive four-sided ground-state problem, with no assertion for general polygons or the opposite Robin sign.

[Xiaotian Li, problem proposal #17985](https://github.com/OpenRSI-Foundation/physics-commons/issues/17985) · [Clutterbuck and Larsen-Scott, Question 2 and Theorems 1-3](https://arxiv.org/abs/2309.06446) · [Laugesen, rectangular comparisons](https://arxiv.org/abs/1905.07658) · [Gui, Hu, Li and Yang, related polygonal torsion problem](https://arxiv.org/abs/2610.21417)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
