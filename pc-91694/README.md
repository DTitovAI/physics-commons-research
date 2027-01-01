# PC-91694 · Exact diamond error of randomized two-qubit number-conserving circuits for every n >= 5

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Read §3 for matching optimality against unrestricted mixtures, §4 for the two elementary cases, and §§5–7 for the algebraic answer, an approximation bound and certified examples.

## Reproduction

Run `python3 -B check.py` with Python 3.9 or newer and assertions enabled. Only the standard library is required. The integer data in §7 are inputs to rational inequalities. The program checks these directly and does not require an optimizer. It does not expand the general determinants in §5.

## Scope and provenance

The claim uses the stated unhalved diamond norm, all pairs, no ancilla inside the circuit and input-independent mixing. The finite root formula can be very large. The certified examples use smaller rational bounds. General target gates and other localities remain outside this result.

[Xiaotian Li, problem proposal #16476](https://github.com/OpenRSI-Foundation/physics-commons/issues/16476) · [Kurganskiy, Proposition 3.1, Theorem 4.2 and question (i)](https://arxiv.org/abs/2612.39981) · [Marvian, Theorem 2 and §IV D](https://arxiv.org/abs/2302.12466)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
