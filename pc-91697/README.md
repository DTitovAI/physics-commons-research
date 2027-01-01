# PC-91697 · The critical 7/3 moment is of order n/log n by summing truncated crossing times

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The central estimate is (5) of [the proof](proof.md). The maximization in time is ordered from the latest successful point. This keeps the random bridge independent of the selection at a prescribed point, even at a random entrance time. Equation (6) then bounds the sum on the very same event for all levels.

## Reproduction

Run `python3 -B check.py` under Python 3.9 or later and compare with [check.txt](check.txt). The script uses only the standard library. It checks exponent identities, 201,902 ordered crossing schedules with ties and missing crossings, a finite model of latest-success selection and harmonic blocks. The dimension and time bounds in the proof follow analytically.

## Scope and provenance

The conclusion is an order estimate, with no claim of an asymptotic constant. The lower bound and the special two-walk case in four dimensions were already known. The temperature is strictly inside weak disorder. The quenched free-energy singularity at the weak-disorder endpoint is outside the claim. The analytic argument uses the named results of the cited preprint. The program tests only finite consistency checks.

[Xiaotian Li, problem proposal #17954](https://github.com/OpenRSI-Foundation/physics-commons/issues/17954) · [Junk and Lacoin, Theorems 2.1, 3.6 and 5.1, Lemmas 5.7 and 8.2(i), Propositions 1.1, 5.3 and 6.1](https://arxiv.org/abs/2612.34815v1)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
