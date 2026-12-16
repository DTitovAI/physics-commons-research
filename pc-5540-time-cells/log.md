# Development and internal checks

[Trace](trace.jsonl) is a selection of UTC technical actions, including search metadata, derivation records, successive local file contents, tests and summaries. Design notes carry the time recorded and tests their completion time. The selection is not an uninterrupted transcript.

## Proof development

* Compared the fixed-index bound, spectral estimates, Mackay et al.'s shell and encoder arguments, Qian's revised manuscript and the review by Zhang and Cui. Initially considered sharpening a transported basis by improving the short-window support cost. That approach alone gave no matching finite-range law.
* Instead track the information needed at a spatial cut. The boundary record must make neighbouring choices independent. Temporal dyadic cells separate events on touching bonds only. Minimality needs witnesses. Discarding only histories with every interior bond expensive permits exact separation of the retained series.
* For static sharpness, independent particle arrivals into blocks risk losing independent timing labels through antisymmetry. A joint reset condition keeps the successive durations ordered and distinct. The integrated matrix has a positive lower bound on a box. Interpolation transfers that bound from directed steps to static Hermitian generators without interpreting the directed steps as physical evolution.
* For short times, the small-amplitude spatial tail and temporal-record tail cannot simply be multiplied. The proof uses the exact low coefficients and the analytic buffer approximation for a finite range of high coefficients. In the lower construction, a moving marker allows already settled cells to use even the vacuum symbol. This matters for the coefficient of $\log(1/t)$ at the transition.

## Finite controls

[check.py](check.py) and [output](checks.txt) include the following tests.

* One-sided route lengths and uniqueness for $2\le K\le31$. For four small tapes including one two-bit counter example, multiplication of the directed transition matrix on both sides reproduces the exact duration integrals entrywise at $\beta t=1$. Positive elimination pivots are checked over the rationals. The small route tests include alphabet parameters outside the asymptotic prescription.
* Exact inverse identities for Hilbert matrices of sizes 1–16. An independent three-state noncommuting test interpolates the directed propagator at Taylor orders 2–16 from physical nodes with rational complex arithmetic.
* The time-grid test checks 9,573 distinct records and 12,738 sampled recombinations. If the witness flags are dropped, one can combine sides for which neither side supplies a necessary parent witness. Even recomputing flags cannot repair that combination.
* Two floating-point prefix tests evolve a marker at a fixed nonzero angle to check the launch derivative. The test angle is chosen to resolve small entries. It does not simulate the full weak-pulse parameter range.

[Lean](Estimates.lean) covers a first-index selection, degree and rank bookkeeping, a tail estimate and scalar interpolation and exponent inequalities. It assumes the inputs to those estimates. None of these controls replaces the written operator argument or constitutes an official checker verdict.
