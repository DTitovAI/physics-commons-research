# PC-91725 · Separable measurements are strictly suboptimal for every positive-overlap injection ensemble

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The optimum compressed to the signal span is unique. A spare label would determine each active product ray, which contradicts orthogonality. For full permutations an off-support test fixes a ratio of contrasts and yields a contradiction. Section 5 shows why product factorization on the signal list alone can miss the obstruction.

## Reproduction

Run `python3 -B check.py` in this folder with assertions enabled and Python 3.10 or newer. It uses the standard library. It tests finite permutation and spare-letter identities with exact fractions. It also verifies both signs and the convolution formula in §5. The general result is analytic.

## Scope and provenance

The statement is pointwise in (N,k,s) with a uniform prior over ordered injections. It concerns minimum error. The unambiguous problem has a different success criterion.

[Xiaotian Li, problem proposal #17990](https://github.com/OpenRSI-Foundation/physics-commons/issues/17990) · [Murshid et al., Conjecture 14, Eq. (48)](https://arxiv.org/pdf/2506.20560#page=15) · [Published version](https://quantum-journal.org/papers/q-2026-07-23-2174/pdf/) · [Murshid, Gupta and Bandyopadhyay, unambiguous discrimination](https://arxiv.org/abs/2612.40653) · [Kleinmann, Kampermann and Bruß, asymptotic LOCC, background](https://arxiv.org/abs/1105.5132) · [Constrained record filtering, background](https://arxiv.org/abs/2611.14695)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
