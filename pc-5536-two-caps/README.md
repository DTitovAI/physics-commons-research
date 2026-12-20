# Exact two-cap rates and sharp finite-support endpoints

Denis Titov · Independent researcher · [PC-5536](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5536)

The optimum under simultaneous spectral and operator caps, with arbitrary finite support sizes, has an explicit formula for every Rényi index at least one half. At prescribed smaller active dimension cap d the exact result here covers one half and infinity. The finite-d interior also receives an upper bound.

[Proof](proof.md) · [Prior work and internal checks](review.md) · [Work log](log.md) · [Selected technical record](trace.jsonl)

Run \`python3 -B check.py\` with NumPy. [Output](checks.txt) covers tests only. [Auxiliary.lean](Auxiliary.lean) checks only scalar steps with Lean 4.35.0 and Mathlib. [Report](lean-report.txt). The [registered checker](check_output.txt) reports a missing Solution.lean. The strengthening is a written result without formal milestone credit. All mathematical claims are submitted for independent review.
