# PC-1093 · Ordinary ports for the two-channel optical neck

Denis Titov · Independent researcher

The [proof](submission/proof.md) constructs a lossless two-mode relay at a single frequency. Its two uniform-guide transmission blocks each have two singular values above a prescribed threshold below one. The uniform maximum-index neck of the same internal width has one propagating mode per direction. The fine tuning is part of the construction.

- [Catalogue question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1093) · [Mathematical argument](submission/proof.md)
- [Sources and internal checks](review.md) · [Work log](log.md) · [Selected technical record](trace.jsonl)
- [Verification script](check.py) · [Output](checks.txt) · [Hashes](SHA256SUMS)

## Reproduction

Run python3 -B check.py in this directory with standard Python 3.9 or later. The tests check supporting calculations. Full verification requires expert mathematical review. There is no official checking program for this problem.

OpenAI Codex assisted with mathematical work, source comparison, programming, writing and internal checks. Text and data under CC BY 4.0 and code under Apache-2.0.
