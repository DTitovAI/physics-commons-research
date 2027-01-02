# PC-11630 · One fixed setting per relay at constant noise, and a sharp calibrated chain test

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Start at §7 for a single measurement per relay. With fixed roles, each link either meets an entangling center or carries a noisy label. Adjacent groups read opposite ends of their shared label link. Sections 2–5 give a different selectable protocol with a sharp threshold for the stated score. Section 6 gives a single joint setting plus binary tests.

The proof supplies dimension-independent separability bounds for independent sources. Rational brackets, saturated examples, a counter-test using correlated sources and full joint probabilities for two through seven links are in the checks.

## Reproduction

Use Python 3 with NumPy. Run `python3 -B check.py` in this folder and compare the output with `check.txt`. Tested with Python 3.12 and NumPy 2.3.5. Keep assertions enabled. The exact bounds use rational arithmetic. The matrix and probability diagnostics use floating point.

## Scope and provenance

Source independence is essential. The fixed-device result tests one center per triple, using opposite-end labels from control links. The selectable version uses different triples in different trials. We claim no universal optimal visibility, device self-test or end-to-end swapping in a single trial.

[Kuang #6445](https://github.com/OpenRSI-Foundation/physics-commons/issues/6445) · [Version 1](https://github.com/fykuang02/PC-11630/blob/v1/README.md) · [Fritz, Theorem 2.9](https://arxiv.org/pdf/1206.5115) · [Tavakoli et al.](https://arxiv.org/abs/2104.10700) · [Mukherjee et al.](https://arxiv.org/abs/1411.4188) · [Branciard et al.](https://arxiv.org/abs/1112.4502) · [Kam](https://arxiv.org/abs/2609.05322) · [Polino et al.](https://arxiv.org/abs/2604.11910) · [Bancal et al.](https://arxiv.org/abs/1807.04941)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
