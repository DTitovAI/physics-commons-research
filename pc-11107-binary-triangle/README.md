# Deterministic six-letter supports and an effective elimination procedure for the binary triangle

Denis Titov · Independent researcher · [PC-11107](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11107)

**Partial result.** The explicit closed-form boundary characterization requested in PC-11107 remains open. Section 2 shows that six values per independent source suffice even when all response tables are deterministic. This leaves at most 15 continuous parameters per fixed table triple. Sections 3 and 4 give an effective but impractical quantifier-elimination construction. The determinant coefficients and sign-word filter in (1)–(9) specify how to generate a test. We have not extracted the boundary polynomials of the full seven-dimensional set.

[Written proof](proof.md) includes a worked support reduction from seven to five letters in Section 5.

[Earlier results and internal challenges](review.md) · [Development log](log.md) · [Selected technical record](trace.jsonl)

## Reproduction

Run the following in this folder with Python 3.9 or later and SymPy 1.13.3, with mpmath 1.3.0. Use Lean 4.35.0 with matching Mathlib for the optional auxiliary lemmas.

~~~sh
python3 -B check.py
lake env lean Bounds.lean
shasum -a 256 -c SHA256SUMS
~~~

Run the Lean command inside a configured Mathlib project using the file's path if the project is elsewhere. See [example output](checks.txt) and [Lean report](lean-report.txt). Python checks the chart move exactly, critical-point matrices for univariate instances and a two-variable separation determinant. The full elimination has not been run. There is no official checking program listed for this card.
