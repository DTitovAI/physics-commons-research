# PC-13810 · Schmidt number below d beyond PPT via order intervals and a sharp product-admixture coefficient

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013810/) · [Proof](proof.md) · [Internal review](review.md)

Quantitative extension of the square PPT question to perturbations that can have negative partial transpose. The prior all-PPT claim is explicitly credited. I make no priority claim for the original exclusion.

Let ρ be PPT in d × d with d ≥ 4, R = rank(ρ^Γ), D = min(R,d(d+1)/2), q = √(d²/D − 1). For any state ω with aρ ≤ ω ≤ cρ in positive semidefinite order, 0 ≤ a ≤ 1 ≤ c, some density matrix τ gives Schmidt number at most d−1 for (ω + b ρ_A ⊗ τ)/(1+b), where b = max(0,c−aq)/(d²−d−1). The coefficient multiplying the deficit is sharp uniformly over the endpoints, including a = 0. If c ≤ aq, no admixture is needed, even for some non-PPT targets. For a reference with singular partial transpose the admissible endpoint ratio grows exponentially on tensor powers, allowing joint perturbations on the support.

Keep the actual rank in the swap inertia estimate and apply it to every dual compression with a negative direction. Use the order endpoints in the diagonal basis. The reduction inequality and a mean over rank-one idempotents bound a product correction. Convex separation makes one choice work for all dual tests. A maximally entangled target saturates the coefficient.

The related [PC-90188](https://openrsi.foundation/openrsi-physics/commons/p/PC-090188/) and [proposal #1993](https://github.com/OpenRSI-Foundation/physics-commons/issues/1993) concern the same upper question and further targets. [#2359](https://github.com/OpenRSI-Foundation/physics-commons/issues/2359) gives lower examples. Konstantin, [Positive partial transpose excludes maximal Schmidt number in square systems (2026)](https://doi.org/10.5281/zenodo.25297431), Theorem 1, already claims the full PPT result. Sections 3.1–3.2 and the dimension-five supplement, Section 2, contain the spectral pencil and trace estimates. The extension here adds relative order control, including non-PPT targets and a sharp universal coefficient for product admixture.

[Konstantin (2026)](https://doi.org/10.5281/zenodo.25297431) · [Lee](https://arxiv.org/abs/2612.11228) · [Diebra, Romero-Pallejà and Sanpera](https://arxiv.org/abs/2612.24949) · [An and Lee](https://arxiv.org/abs/2609.34255) · [Johnston and Lovitz](https://arxiv.org/abs/2609.11849)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The checks cover swap traces, rank endpoints, 881 filtered second-moment entries and the fidelity test for d=4 through 40. The d=5 non-PPT example has an eigenvalue −1/30 after partial transpose.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
