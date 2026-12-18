# Common histories and redundant records

Denis Titov · Independent researcher · [PC-14213](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14213)

[The written proof](proof.md) distinguishes a common description of final records from a common refinement of the actual historical alternatives. Even arbitrarily many disjoint perfect copies can coexist with failure of temporal refinement. A protected record at each step suffices in the exact case. For imperfect records the proof gives quantitative bounds, including effects of changing which copy is protected.

For two times with a protected earlier readout, the largest additivity error for binary earlier outcomes is $\sqrt{e(1-e)}$. For $m$ earlier outcomes the exact worst case has an attainable Gram formulation and a three-variable dual with matrix blocks of order at most three. The main assumptions are finite grids, finite outcome sets, fixed projective families and the specified decoder error.

[Prior work and attempted disproofs](review.md) · [Development log](log.md) · [Selected technical record](trace.jsonl)

## Reproduction

Use Python 3.12 and NumPy 2.3.5. Run the Lean check in a configured Lean 4.35.0 project with matching Mathlib, giving the file path if needed.

~~~sh
python3 -B check.py
lake env lean Bounds.lean
shasum -a 256 -c SHA256SUMS
~~~

See [test output](checks.txt) and [Lean report](lean-report.txt). The exact calculations cover specific finite examples, and numerical tests exercise the bounds and block decompositions. Only auxiliary inequalities have been formalized. No official checker is listed.
