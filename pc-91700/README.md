# PC-91700 · An all-weight planar first-return bound with two logarithmic powers for linearly edge-reinforced walk

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The independent random couplings are handled before deriving the exponential estimate. Sections 3 and 5 isolate the two comparisons. Section 6 uses a torus larger than the observed path and returns to the original lattice.

## Reproduction

Run `python3 -B check.py` with Python 3.9 or later and compare with [check.txt](check.txt). Standard library only. It tests secant inequalities, inverse blocks, diagonal shifts and stationary masses with rational arithmetic. It also tests that the wrong middle inverse would change the result.

## Scope and provenance

The constants may depend on $a$. The theorem gives the requested tail bound and does not claim an exact asymptotic. The proof uses the deterministic annulus estimate in Wang and Zeng (75), the finite-graph mixing law and the exact half moment of stationary ratios. The accompanying finite checks test the local identities.

[Xiaotian Li, problem proposal #17958](https://github.com/OpenRSI-Foundation/physics-commons/issues/17958) · [Basu, Dhar, Kozma and Velusamy, Theorem 2, Lemma 18 and Remark 2](https://arxiv.org/abs/2612.47168v1) · [Wang and Zeng, §§3–6, especially (46), (54), (58) and (75)](https://arxiv.org/abs/2610.10982v2) · [Sabot and Tarrès, Theorems 1 and 2](https://arxiv.org/abs/1111.3991) · [Sabot and Zeng, finite potential laws](https://arxiv.org/abs/1507.07944)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
