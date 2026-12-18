# PC-2374 · Existence and uniqueness of chain-rule information

Denis Titov · Independent researcher

[Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2374)

**Proposed full answer in criterion form, for independent review.** A theory admits the assignment exactly when the unit cannot be cancelled with a negative balance in a specified dual cone. Comparison of lower and upper bounds then determines pointwise uniqueness. A finite cancellation test suffices with an interior product, including ordinary locally tomographic systems with classical control. The family of tests can be infinite.

A concave potential forced by the axioms rules out any nonsimplex polytope with all binary effects. The answer is unique in unconstrained finite-dimensional quantum theory. On a fixed state of a restricted qubit theory a whole interval is possible.

## Reading and reproducing the result

* [Written argument](proof.md) · [literature comparison and attempts at refutation](review.md)
* [Program](check.py) · [recorded output](checks.txt) · [auxiliary lemmas](Bounds.lean) · [Lean report](lean-report.txt)
* [Development notes](log.md) · [selected technical record](trace.jsonl) · [file hashes](SHA256SUMS)

In this directory run `shasum -a 256 -c SHA256SUMS` and `python3 -B check.py` with assertions enabled. The finite quantum checks require NumPy. They illustrate specific cases. For the selected algebraic lemmas use `lake env lean /absolute/path/to/Bounds.lean` from a Mathlib workspace with Lean 4.35.0. The card calls for expert review. The Lean lemmas cover a small part of the argument.
