# How much calibration suffices for a spin pair?

Proposed full written answer to [PC-90344](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90344).

The [proof](proof.md) gives a uniform mean absolute error bound of order $n^{-1/3}+n^{-1/4}(1+m)^{-1/8}$ in the stated rank-at-most-two model. Together with the [proposers' lower construction](https://github.com/DelicateNorman/spin-pair-calibration/blob/1635d6d18bb1bda708b7c5f84b0112492f095ced/proof.md), this gives a calibration budget of order $n^{2/3}$ on each side to reach the known-powers rate. The constants are unspecified.

The main step is the estimate for a pair of physical models near the pure-product corner. Sections 3–6 handle unequal residual scales, arbitrary complex phases and rank drops. Section 7 constructs a measurable fit. A finite-witness program cannot certify this uniform bound.

## Reproduction

Run `python3 -B check.py` with assertions enabled and NumPy installed. The recorded run used Python 3.12.14 and NumPy 2.3.5. Random seeds are fixed. Last digits can depend on the numerical libraries. See [output](checks.txt).

For the auxiliary inequalities, run `lake env lean Bounds.lean` with Lean 4.35.0 and Mathlib 4.35.0 in a configured project, using the absolute file path if needed. See [source](Bounds.lean) and [run record](lean-report.txt). This checks scalar statements over the rationals. The theorem requires mathematical review.

[Source comparison and internal checks](review.md) · [Research log](log.md) · [Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS)

Denis Titov · Independent researcher. OpenAI Codex assisted with the mathematical work, comparisons, writing and verification. Original text and data under CC BY 4.0. Original code under Apache-2.0. External works retain their own terms.
