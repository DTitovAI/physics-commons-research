# The exact loss threshold for qubits and two further domains

Partial written answer to [PC-90342](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90342). The [proof](proof.md) shows that one Haar parent attains $d(1-p)^{d-1}$ for every finite-outcome POVM when $d=2$ or $(d-1)p/(1-p)\ge 262144$, always with $1/2<p<1$ and a separate loss label. It also covers measurements that decompose into blocks of size at most two throughout this interval.

For qubits start at §7. For the high-dimensional bound see §§2–5. Section 6 exhibits an obstruction to the sufficient test. Section 8 handles changing block decompositions. Arbitrary measurements outside the specified domains remain open here. The number 262144 is a sufficient constant in one proof. No optimal dimension cutoff or exact finite parent is claimed.

## Reproduction

Run `python3 -B check.py` with assertions enabled and NumPy installed. The recorded run used Python 3.12.14 and NumPy 2.3.5. Random seeds are fixed. Last digits can depend on the numerical libraries. See [output](checks.txt).

For the auxiliary inequalities, run `lake env lean Bounds.lean` with Lean 4.35.0 and Mathlib 4.35.0 in a configured project, using the absolute file path if needed. See [source](Bounds.lean) and [run record](lean-report.txt). This checks scalar statements over the rationals. The theorem requires mathematical review.

[Source comparison and internal checks](review.md) · [Research log](log.md) · [Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS)

Denis Titov · Independent researcher. OpenAI Codex assisted with the mathematical work, comparisons, writing and verification. Original text and data under CC BY 4.0. Original code under Apache-2.0. External works retain their own terms.
