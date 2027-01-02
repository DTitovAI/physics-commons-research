# PC-90257 · Sharp two-group accumulation criterion for attracting quaternionic locks, uniform in separation

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Theorem and conventions are in §1. The proof needs no assumption of collinearity, bounded frequency or a bounded gap between group means. The sign convention for stability is positive real parts for the negative Jacobian on the quotient.

## Reproduction

Run python3 -B check.py in this directory with assertions enabled. Tested with Python 3.12, SymPy 1.13.3, NumPy 2.5.5 and SciPy 1.18.1. Symbolic identities check the coefficients. The 21 sample equilibria use an independent construction of the original real Jacobian, with numerical tolerances. The uniform estimates are analytic.

## Scope and provenance

The unrestricted minimum is still between four and seven. The result excludes all four-, five- and six-site sequences collapsing into two groups. It does not exclude configurations bounded away from those splits.

[Zhang and Cui, problem proposal #2514](https://github.com/OpenRSI-Foundation/physics-commons/issues/2514) · [#2611](https://github.com/OpenRSI-Foundation/physics-commons/issues/2611) · [#12393](https://github.com/OpenRSI-Foundation/physics-commons/issues/12393) · [Hsiao, Lo and Wang](https://arxiv.org/abs/2309.01893) · [Thümler et al.](https://arxiv.org/abs/2404.19637)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
