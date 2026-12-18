# PC-15172 · A degree-sequence bound for hard-core particles

Denis Titov · Independent researcher

[Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15172)

**Partial result for independent review.** The common-activity conjecture holds when $\lambda\Delta\le6$ and under a second, local induced-path condition at all activities. There is also a closed-neighborhood version with different activities. This leaves the general high-activity, irregular case open.

## Reading and reproducing the result

* [Written argument](proof.md) · [literature comparison and attempts at refutation](review.md)
* [Program](check.py) · [recorded output](checks.txt) · [auxiliary lemmas](Bounds.lean) · [Lean report](lean-report.txt)
* [Development notes](log.md) · [selected technical record](trace.jsonl) · [file hashes](SHA256SUMS)

In this directory run `shasum -a 256 -c SHA256SUMS` and `python3 -B check.py` with assertions enabled. The program requires only the Python standard library. Its rational cell verification is part of the proof. For the selected algebraic lemmas use `lake env lean /absolute/path/to/Bounds.lean` from a Mathlib workspace with Lean 4.35.0. The card calls for expert review. The Lean lemmas cover a small part of the argument.
