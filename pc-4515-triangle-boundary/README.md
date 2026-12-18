# PC-4515 · A false positive of the W test and the exact classical boundary

Denis Titov · Independent researcher

[Proof](proof.md) · [Comparison and adversarial checks](review.md) · [Development notes](log.md)

For the counterexample see Sections 2–4. For the exact replacement boundary see Sections 5–8. Tables give **minus** probabilities. All three source laws are independent.

Run `python3 -I check.py` with the standard library. The [saved checks](checks.txt) cover both rational examples, the cubic certificate, sign corrections and a toy trace test. Run `lake env lean Bounds.lean` with Mathlib for the algebraic obstruction. See [report](lean-report.txt). These checks do not formalize the full proof. The [technical selection](trace.jsonl) includes exploratory scripts using data from the linked authors' appendix. Only the final files are required for the checks. Integrity check with `shasum -a 256 -c SHA256SUMS`.
