# PC-91703 · No finite uniform copy budget for arbitrary k-copy measurements on k+1 bosonic modes

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The hard family is physically Gaussian before conditioning. A lower bound is proved for a stronger experiment revealing fresh labels. Sections 3–5 normalize the measurement outcomes and handle arbitrary adaptive choices.

## Reproduction

Run `python3 -B check.py` under Python 3.9 or later and compare with [check.txt](check.txt). Standard library only. The script checks 840 nested cap transforms, the phase and scaling identities, a conservative margin for the distinguishing test and positivity of the recursion exponent at 100 successive steps for each parameter combination. The arbitrary-depth argument is analytic.

## Scope and provenance

The restriction is classical memory between rounds. Arbitrary within-block POVMs are allowed. The argument does not identify the optimal sufficient size or cover a promise of pure inputs. I cite the one-copy precedent through Rubin, pp. 27–28. The underlying Zenodo paper was inaccessible and no proof step relies on it. The proof uses the cited Bourgain–Demeter theorem. The exact checks cover finite algebra only.

[Xiaotian Li, problem proposal #17961](https://github.com/OpenRSI-Foundation/physics-commons/issues/17961) · [Rubin, Question 5.3 and Theorem 2.11](https://arxiv.org/abs/2611.13428v4) · [Chen, Gong, Ye and Zhang](https://arxiv.org/abs/2607.12983) · [Rubin, pp. 27–28, reporting the one-copy case of He](https://arxiv.org/pdf/2611.13428v4#page=28) · [Bourgain and Demeter, Theorem 1.1](https://arxiv.org/abs/1604.06032v5) · [Guth, Iosevich, Ou and Wang, Theorem 4.2](https://arxiv.org/abs/1808.09346) · [Our PC-91517 analysis](https://github.com/DTitovAI/physics-commons-research/blob/c4ff30369084de72e9487bf467addc301d94ca63/pc-91517/proof.md)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
