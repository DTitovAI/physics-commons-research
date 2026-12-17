# A mean-stress test for polymer power in a pipe

Denis Titov · Independent researcher · [PC-4594](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4594) · Partial result

For either of two specified finite-extension laws, mean polymer shear and Reynolds shear bound the power supplied to fluctuations from both sides. A transverse conformation trace removes mean shear from a moment equation. The remaining stress must be supported by fluctuations. Free energy limits the power available to them.

The [proof](proof.md) derives both bounds, an explicit conditional comparison between half and ten times production, a test on an idealized wall profile from the literature and a high-Reynolds-number obstruction. The comparison is conditional on measured mean data. It does not predict which pipe flows attain those data or establish the existence of a maximum-drag-reduction branch.

[Source comparison and development](log.md) · [Internal review](review.md) · [Technical record](trace.jsonl) · [Checksums](SHA256SUMS)

Run `python3 -IB check.py` using Python 3.9 or later with the standard library. [Expected output](checks.txt) reports rigorous rational enclosures and a laminar check. The [Lean source](Stress.lean) contains five auxiliary scalar implications. Run `lake env lean Stress.lean` inside a Lean 4.35.0 project with matching Mathlib to reproduce the [report](lean-report.txt). The continuum balances and conclusions require independent mathematical review. There is no official checking program for this card.
