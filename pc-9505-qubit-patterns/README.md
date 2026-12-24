# PC-9505 · Every finite joint-measurability pattern has a noise-robust realization on one qubit

**Proposed full solution.** The entire finite downward-closed family, with all singletons, is prescribed. The task allows general qubit POVMs and a different parent for each jointly measurable subset. This addresses Conjecture 4 of Andrejic and Kunjwal under those assumptions.

Yes. If the family has $m\ge2$ maximal allowed subsets, each measurement can have $2(m-1)$ outcomes with rational real positive definite effects of equal trace. Associate a pair of rays to each maximal subset and include that pair in every label missing from it. Allowed subsets can share all requested pairs in a joint POVM. A forbidden subset forces all pairs to appear, violating a linear bound valid for every parent. The violation survives a white noise fraction $1/(16m^3)$. The proof also gives a radius for general perturbations. For a single maximal subset two outcomes suffice.

The dimension is two for every family. The number of outcomes may grow with the pattern. Universal binary realizability and optimal outcome counts remain outside the claim.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The program checks 7,020 labeled families and 222,514 subsets through five labels, constructs perturbed parent matrices in nontrivial cases through three labels and tests the geometric and score inequalities through 32 facets. The proof works for every finite size. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-9505](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9505) · [Andrejic and Kunjwal, Conjecture 4](https://arxiv.org/pdf/2003.00785#page=31) · [Kunjwal, Heunen and Fritz](https://arxiv.org/abs/1311.5948) · [Kunjwal, Quantumness via Discrete Structures](https://arxiv.org/abs/2512.10063) · [Yoshino et al., Joint measurability of coplanar POVMs](https://arxiv.org/abs/2609.38836)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The accompanying record is a partial selection of technical events and file snapshots with UTC times. Personal paths are excluded. Explicit redactions are marked. It is not a full session export.
