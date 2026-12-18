# Loss of non-Gaussian memory under continuous observation

Denis Titov · Independent researcher · [Physics Commons PC-2572](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2572)

**Proposed full answer under the stated instrument assumptions.** Purify a thermal Gaussian input with an inert reference and propagate the joint covariance. The normalized system–reference block tends to zero exactly when every input Gaussianizes. In that case one Gaussian filter on the same records suffices almost surely and in mean trace norm, including for all mixed states without an energy bound. A stabilizing Riccati solution suffices for this test. Positive diffusion alone can fail.

* [Written proof](proof.md) gives the criterion, witness, rate and examples. The comparison to a fixed filter in Theorem 3 has a matching lower bound at every positive energy budget. A matching lower bound for distance to the set of Gaussian states is outside that theorem.
* [Literature and internal review](review.md) separates the claim from prior special cases and identifies the sensitive steps.
* [Research log](log.md) and [selected technical record](trace.jsonl) document development.

## Reproduction

* Run `python3 check.py` from this directory with Python 3.12 and NumPy. See [code](check.py) and [output](checks.txt). Floating-point checks use tolerances. No quantum hardware or network is needed.
* With Lean 4.35.0 and matching Mathlib run `lake env lean Bounds.lean`. [Lemmas](Bounds.lean) and [local report](lean-report.txt) address auxiliary steps. The main result is a written proof.
* Use `shasum -a 256 -c SHA256SUMS` to verify file integrity. The checksums omit the manifest itself.

OpenAI Codex assisted with the development, literature comparison, writing and tests. The linked research record is a selected technical export. No independent review or project grade is claimed.
