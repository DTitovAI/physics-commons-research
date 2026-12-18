# PC-90333 · Rare loss in a real Gaussian cascade

Denis Titov · Independent researcher

[Written proof](proof.md) · [Sources and internal review](review.md) · [Development log](log.md) · [Technical selection](trace.jsonl)

Proposed full solution to the [specified logarithmic limit](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90333). In the stated real square model the quadratic log coefficient is $-\pi^2/3$ throughout the requested range. The relative approximation for the probability itself changes at scale $n^{5/3}$. Equations (1) and (1a) specify the error and the transition constant.

Run `python3 -B check.py` in this directory with Python 3.9 or later. Compare with [checks.txt](checks.txt). In an environment with Mathlib and Lean 4.35.0, run `lake env lean Bounds.lean` for the auxiliary algebra, using the path to [Bounds.lean](Bounds.lean) if working from a separate Mathlib project. [Lean report](lean-report.txt) · [Checksums](SHA256SUMS). Independent review of the written proof is requested.
