# Work log · 20 December 2026 · UTC

The [selected technical record](trace.jsonl) contains retrieval metadata, technical notes, file revisions and test outputs. It omits some searches, exploratory alternatives, intermediate editing and output. Times on notes are recording times. The current proof supersedes previous versions in the record.

* Checked the observation law, original note and directed-cut argument in #3410. The separate recovery of target and nuisance quantities was a useful organizational principle, also familiar from [PC-5271](https://github.com/OpenRSI-Foundation/physics-commons/issues/333). No result on linear observables is assumed for this nonlinear problem.
* Explored a constant term beyond the first sublinear power. A two-delay minimum is integrable above q equal to one half. Below that threshold this simple bound fails.
* Considered the global cut-monotonicity criterion. The two maxima have different effects, and no global monotonicity proof was obtained. Instead separated the scale weight and tested whether a rank defect can occur at some weight. The leading coefficient argument survives complex projective weighting. An elimination step then gives one locus for every weight.
* Used concentration of the parent-side cut maximum to control its scaled derivative in two limits. This deals with high slopes and permits the compact restricted analytic counting argument. Separating the two components of the shape rules out shared collapsed arcs.
* Returned to the constant term by using an ordered finite difference expansion. Reserving one large coordinate gives enough integrability even at reciprocal integers. Checked a conditional borderline example, derivatives on a three-point auxiliary law and a finite Sylvester determinant. See [scope and checks](review.md).

OpenAI Codex assisted with research, proof development, drafting and internal tests. The reproduction script uses the Python standard library. No independent validation or official program is claimed.
