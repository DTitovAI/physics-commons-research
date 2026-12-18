# PC-4802 · A sharp leading constant for the XOR separation

Denis Titov · Independent researcher

[Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4802)

**Proposed improvement of a published bound.** [Bagci and Oikonomou](https://arxiv.org/abs/2612.21109) already answer the underlying yes/no question negatively. We obtain the sharp leading equivalent $1/\sqrt{2n\log 2}$ for the allowed bias in the $n$-bit inner-product game. We also show that the largest ratio to the quantum value over all XOR games with $m$ sender settings and arbitrary finite receiver size is asymptotic to $\sqrt{m/(2\log m)}$. The conclusions apply to optimized weak and full single-copy tests.

The finite bounds use two explicitly defined scalar functions. The computations certify intervals for four sizes and check the dual identity on one stopped tree. The universal comparison and its leading constant are proved on paper.

## Reading and reproducing the result

* [Written proof](proof.md) · [literature comparison and internal checks](review.md)
* [Python](check.py) · [recorded output](checks.txt) · [auxiliary lemmas](Bounds.lean) · [Lean report](lean-report.txt)
* [Development notes](log.md) · [selected technical record](trace.jsonl) · [file hashes](SHA256SUMS)

From this directory use `shasum -a 256 -c SHA256SUMS` and `python3 -B check.py` with assertions enabled. The Python checks use the standard library. For the elementary algebraic implications run `lake env lean /absolute/path/to/Bounds.lean` from a Mathlib workspace with Lean 4.35.0. The Lean file covers only auxiliary steps. This card calls for expert review.
