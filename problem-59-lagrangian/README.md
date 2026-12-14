# Problem 59 | The Onsager endpoint

**Partial result.** A local energy defect forces nonvanishing critical Lagrangian increments at every sufficiently short lag, under the hypotheses in the paper. This constrains short-history forecasts. Neither existence nor impossibility of an energy-changing solution at the endpoint is proved.

## Reading order and checks

* [Core argument, Theorems A–C](proof.md) covers Euler and a viscosity-dependent range for smooth Navier–Stokes solutions.
* [Nonlinear prediction, Theorem D](nonlinear.md) gives a mean-square obstruction for fixed histories with common derivative bounds. [Bounded filters and examples](filters.md) treats a continuum of measurements and a failure without spatial control.
* [Sources and comparison](sources.md) identifies upper regularity results and two earlier related submissions.
* Run `python3 -IB checks.py` with assertions enabled and compare [checks.txt](checks.txt). These diagnostics exercise identities and examples.
* [Increments.lean](Increments.lean) and [local report](lean-report.json) concern seven auxiliary statements. The analytic proof is written and needs independent review. No official Lean score is claimed.
* [Selected technical record](actions.jsonl) and [replay script](replay.py). Run `python3 -IB replay.py` to verify text reconstruction and hashes.

The record is a UTC selection of public-source checks, proof development, file edits and test results. It includes normalized technical inputs, summaries and file digests. The draft correction to the viscous local balance and the revised scalar lemma are both included. The record covers the text and program files, with its own export and the typeset reading copy outside the reconstruction.
