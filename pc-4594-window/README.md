# A mean-stress test for polymer power in a pipe

Denis Titov · Independent researcher · [PC-4594](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4594) · Partial result

For either of two specified finite-extension laws, mean polymer shear and Reynolds shear bound the power supplied to fluctuations from both sides. A transverse conformation trace removes mean shear from a moment equation. The remaining stress must be supported by fluctuations. Free energy limits the power available to them.

The general bounds (5) in [the proof](proof.md) stand. In §4 the finite window passes the reduced test but is impossible under the full assumptions. This correction credits [DelicateNorman's review #2462](https://github.com/OpenRSI-Foundation/physics-commons/issues/2462). Run `python3 -IB exclude.py` after the original check for the 19 interval tests. The idealized linear profile is a separate conditional calculation.

[Original submission, source notes, trajectory and checks](https://github.com/DTitovAI/physics-commons-research/tree/5df91cf01c1fd376c96c08a7f95cceda9b1bfa64/pc-4594-transverse-stress). The added check and §4 revision used OpenAI Codex. The auxiliary Lean report is retained from the original.

Run `python3 -IB check.py` using Python 3.9 or later with the standard library. [Expected output](checks.txt) reports rigorous rational enclosures and a laminar check. The [Lean source](Stress.lean) contains five auxiliary scalar implications. Run `lake env lean Stress.lean` inside a Lean 4.35.0 project with matching Mathlib to reproduce the [report](lean-report.txt). The continuum balances and conclusions require independent mathematical review. There is no official checking program for this card.
