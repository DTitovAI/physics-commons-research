# A six-cubic test on twelve faces of the binary triangle

Denis Titov · Independent researcher · [PC-11107](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11107)

**Partial result.** If a specified pair of outputs never occurs together, six polynomials of degree three decide locality exactly. They apply to twelve five-dimensional faces by relabeling. No finite Boolean combination of quadratics in the observed probabilities can do this. The general explicit seven-dimensional characterization remains open.

[Proof and formulas](proof.md) · [Earlier work and attempted falsification](review.md) · [Log](log.md) · [Selected technical record](trace.jsonl)

For an input on the face where the pair $A=B=1$ is absent, supply the six masses in order $100,101,010,011,000,001$. Nonnegative integer counts summing to a positive total are also supported. Use the function local in [check.py](check.py) to evaluate the cubics. For an accepted input, model and replay give a three-bit source model and reconstruct the normalized distribution. Use integers or exact fractions. For instance, the counts $(1,1,1,1,1,11)$ pass at equality. Changing 11 to 12 fails with the same support.

Outside the faces Section 6 can exclude locality and Section 8 can certify it. These tests leave undecided cases. Section 7 simplifies the earlier global elimination procedure. The short test on the faces requires none of that machinery.

## Reproduction

Run the saved checks with Python 3.9 or later using the standard library. Optional auxiliary proofs use Lean 4.35.0 in a configured Mathlib project. If using another working directory, pass the full path of Bounds.lean to Lean.

~~~sh
python3 -B check.py
lake env lean Bounds.lean
shasum -a 256 -c SHA256SUMS
~~~

[Exact output](checks.txt) · [Lean report](lean-report.txt)

The [source comparison](review.md) gives the scope of the tests. The principal arguments are written proofs awaiting independent review.
