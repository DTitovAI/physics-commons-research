# PC-91345 · Real-rootedness for every sufficiently large real length in continuum parking

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The main claim concerns **all sufficiently large real lengths**, without an explicit threshold. Section 2 certifies the compact continuation. Section 3 reaches both infinite ends. Section 4 uses the earlier tail sign theorem. Section 5 gives separate effective counts. The number 64 in the continuation mesh is unrelated to the earlier length certificate.

## Reproduction

Use Python 3.12, numpy and python-flint. Tested with Python 3.12.14, numpy 2.5.5 and python-flint 0.9.0. From this directory run `python3 -B check.py` with assertions enabled. There is no network input. Numpy is used for guesses. All inclusion tests use Arb/Acb balls or exact arithmetic. The proof gives the analytic truncation bounds. The program verifies the enclosures used in the proof, including the two unbounded parameter ranges. It does not reprove the prior sign theorem.

## Scope and provenance

The threshold for the all-roots assertion is unspecified. The result does not cover all intermediate lengths above 64. The wider mesh rerun uses the same algorithm. The cited tail sign theorem is a mathematical input.

[Xiaotian Li, problem proposal #13100](https://github.com/OpenRSI-Foundation/physics-commons/issues/13100) · [Kuang, #15939](https://github.com/fykuang02/open-problem/blob/25ed2a897ff38d2f3c41867e75f9e52942c97c7b/problems/PC-91345/README.md) · [gitchw, #14401](https://github.com/gitchw/physics-commons-contributions/blob/79d7abe47e0c59422bd208a60a149ebc5536d1c6/pc91345/tails.md)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
