# PC-8025 · Uniform moment gap for arbitrary connected Haar blocks

Denis Titov · Independent researcher

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8025) · [Proof](proof.md) · [Literature and internal review](review.md)

Proposed full affirmative answer for each fixed moment order. The bound applies to all connected words, including incomplete and nonperiodic layers. A constant uniform in the order and the exact finite-size extremizer remain open here.

* The proof of existence uses positivity on finitely many finite-dimensional subspaces. The sharper numerical estimate for qubits uses Dong and Fan, Corollary 6.8. An alternative uses Baer and Haah, Theorem 4.18.
* Run `python3 -I check.py` with NumPy. The [checks](check.py) use exact integers and rational arithmetic for the constants and word test, combinatorial index tests, and floating-point singular value calculations. [Saved output](checks.txt) uses Python 3.12.14 and NumPy 2.3.5.
* In a Lean 4.35.0 project with Mathlib, run `lake env lean /absolute/path/to/Bounds.lean` for the [auxiliary scalar lemmas](Bounds.lean). See the [Lean report](lean-report.txt). These checks do not formalize the operator arguments.
* [Work notes](log.md) · [Selected technical record](trace.jsonl) · [File checksums](SHA256SUMS).

Independent mathematical review and comparison with concurrent work are requested.
