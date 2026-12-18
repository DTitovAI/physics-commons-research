# PC-9796 · A sharp local stretching bound

Denis Titov · Independent researcher

[Written proof](proof.md) · [Sources and adversarial checks](review.md) · [Development notes](log.md)

Theorem (1) treats arbitrary exceptional sets at every cutoff. Equations (4) and (5) compare with angular information. The example after (8) gives a viscosity-uniform short-time sign even during amplification.

Run `python3 -I check.py` with NumPy, and `lake env lean Bounds.lean` in a Mathlib environment. See [output](checks.txt) and [Lean report](lean-report.txt). Lean checks scalar algebra, Python checks polynomial identities and finite examples. Neither verifies the PDE argument. Use `shasum -a 256 -c SHA256SUMS` for file integrity. The [technical record](trace.jsonl) is selective, with local paths omitted.
