# PC-91720 · The all-larger-densities threshold for triangle closure on the n-cube is of order 1/n

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The critical density is of order $1/n$. Section 2 gives the lower bound via a decoder for shared witnesses. Section 3 bounds shortest-path failures. Section 4 constructs common neighbors for all pairs, uniformly at larger densities.

## Reproduction

Run `python3 -B check.py` with Python 3.9 or newer and assertions enabled. It uses only the standard library. It enumerates all masks in dimension three, checks a reversed reference, tests the path identity through dimension nine and verifies the disjoint slice construction in dimension six.

## Scope and provenance

The answer determines the asymptotic order asked for in the card. The constants are conservative. Neither a limiting leading constant nor a sharp window is claimed.

[Xiaotian Li, problem proposal #17983](https://github.com/OpenRSI-Foundation/physics-commons/issues/17983) · [Gravner and Kolesnik, Open Problem 6.5](https://arxiv.org/abs/1910.01800v2) · [Cohen Antonir et al., activation by a tree](https://arxiv.org/abs/2507.05697)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
