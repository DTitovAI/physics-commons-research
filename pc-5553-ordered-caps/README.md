# PC-5553 · Exact projective simulation with ordered caps

Denis Titov · Independent researcher

[Open problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5553) · [Written proof](proof.md) · [Comparison and internal review](review.md)

**Partial result.** The all-setting upper bound is logarithmic in inverse weak entanglement with parallel PR boxes and doubly logarithmic when local adaptation is allowed. The adaptive order is necessary within a specified local and residual decomposition. One PR box is optimal on a continuous, state-dependent restricted set including the poles. The original two-box question for all settings and all states remains unresolved.

For example, at $\tan\theta=1/1024$ we have $K=11$ and $b=4$ in Section 1. The bounds are 1,176 parallel or 962 adaptive calls. The simple upper estimate $128\cot^4\theta$ from [Tang, Wang and Bai](https://arxiv.org/abs/2610.32319) is 140,737,488,355,328 there. These are sufficient budgets. No such large minimum is asserted.

## Reproduction

Run `python3 -I check.py` from this directory with standard Python 3.9 or later, assertions enabled. The [script](check.py) checks rational identities, a finite family of states and settings, and the classical bit operations. The last integration checks are numerical diagnostics. Compare [saved output](checks.txt).

For [auxiliary lemmas](Bounds.lean), use `lake env lean /absolute/path/to/Bounds.lean` in a Lean 4.35.0 Mathlib environment. The [Lean report](lean-report.txt) records the source digest. These are internal checks. Mathematical review of the proofs is requested.

[Development notes](log.md) · [Selected technical actions in UTC](trace.jsonl) · [SHA-256 manifest](SHA256SUMS)
