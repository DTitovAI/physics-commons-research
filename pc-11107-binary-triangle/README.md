# A closed polynomial family for the binary triangle

Denis Titov · Independent researcher · [PC-11107](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11107)

[The written proof](proof.md) gives a candidate complete answer on the entire probability simplex. A support-reduction argument gives deterministic tables with six letters per edge and 15 continuous parameters. Equations (1)–(9) give an indexed family of weak polynomial inequalities, including a quantitative conversion for points on sign boundaries. The size rules out direct expansion in practice. Section 5 is an exact seven-to-five support example.

[Earlier results and internal challenges](review.md) · [Development log](log.md) · [Selected technical record](trace.jsonl)

## Reproduction

Run the following in this folder with Python 3.9 or later and SymPy 1.13.3, with mpmath 1.3.0. Use Lean 4.35.0 with matching Mathlib for the optional auxiliary lemmas.

~~~sh
python3 -B check.py
lake env lean Bounds.lean
shasum -a 256 -c SHA256SUMS
~~~

Run the Lean command inside a configured Mathlib project using the file's path if the project is elsewhere. See [example output](checks.txt) and [Lean report](lean-report.txt). Python checks the chart move exactly, critical-point matrices for univariate instances and a two-variable separation determinant. The theorem does not depend on expanding a full instance. There is no official checking program listed for this card.
