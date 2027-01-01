# PC-91721 · An explicit eight-party two-valued Bell score with no violation after any one-party freezing

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

To use the score take the three seeds in [the proof](proof.md) and their right shifts in the first seven sites. Put Pauli X and Y at every site and apply the displayed state formula to the computational word 00000001. Both quantum endpoints are certified. The projection argument after freezing applies to arbitrary allowed settings.

## Reproduction

Run `python3 -B check.py` under Python 3.9 or later and compare with [check.txt](check.txt). Only the standard library is needed. The program tests all 65,536 deterministic assignments, expands 861,184 ordered products with separate XY and YX words, checks all 32 substitutions and verifies the explicit witness by integer Pauli action.

## Scope and provenance

All free settings may be arbitrary finite-dimensional Hermitian involutions. The proof gives an example and its extremal scores. Classification of all eight-party scores and existence at higher powers of two are separate questions. The exact local check expands the score into the original noncommuting generators.

[Xiaotian Li, problem proposal #17984](https://github.com/OpenRSI-Foundation/physics-commons/issues/17984) · [Yang and Qian, Example 11.3, Theorem 11.2 and §12](https://arxiv.org/abs/2612.25647v1)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
