# Exact three-particle pairing above a constant threshold

Denis Titov · Independent researcher · [PC-90472](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90472)

For p=n−1, q=m−n+1 and R=pq/(p+q−1), the conjectured finite maximum holds if R is at least 3+√2 or q=2. The general answer for the remaining low values of R is open. Read §2 for the joint Gaussian estimate and §3 for the saturation argument.

[Proof](proof.md) · [Prior work and internal checks](review.md) · [Work log](log.md) · [Selected technical record](trace.jsonl)

Run \`python3 -B check.py\` with NumPy. [Output](checks.txt) covers tests only. [Auxiliary.lean](Auxiliary.lean) checks only scalar steps with Lean 4.35.0 and Mathlib. [Report](lean-report.txt). The problem calls for expert review and has no checking program. All mathematical claims are submitted for independent review.
