# PC-2837 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T15:28:46Z · design. Error-energy cancellation and two missing quadratures.
- 2026-12-23T15:29:37Z · saturation. A bounded internal material response with a proper storage integral.
- 2026-12-23T15:31:53Z · response. Vary the common complex loss to evade the fixed frozen matrix obstruction.
- 2026-12-23T15:32:22Z · repair. Cold-start transient for a material with fixed-field relaxation and a reciprocal ambiguity.
- 2026-12-23T15:32:22Z · pilot. Exploratory integrations of the two families and a leaking control.
- 2026-12-23T15:33:28Z · proof. Global storage proof, a second relaxing law, and phase-sensitive impulse identifiability.
- 2026-12-23T15:36:51Z · diagnostics. Integer determinant and optical tests, cold and finite perturbations and retention-loss controls.
- 2026-12-23T15:39:32Z · review. Optical degeneracies and stability checked separately. Distinguish ordinary integral feedback and selected-point examples.
- 2026-12-23T15:43:19Z · probe control. Distinguished dedicated optical probes from varying the common reference in (5). Direct material feedthrough adds a computable two-component term to the second derivative.
- 2026-12-23T15:43:31Z · probe diagnostics. Checked the pump correction and the auxiliary derivative directly on the vector field along 48 pairs of perturbation directions. Optical entries are quadratic so a centered difference is exact here.
- 2026-12-23T15:44:14Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, nonlinear exceptional points, self-induced locking, optical feedback and the founding reference. The search found #3006 and related work on precision, including #3056 and #5186. The present question concerns a self-consistent steady state and optical multiplicity. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

We tested loss of locking with a material leak and mismatched drives, loss of identifiability with instantaneous optical dependence and contamination when the probe also changes the material reference. Cold capture for the relaxing law uses entry into a uniform attraction neighborhood. Initial synchronization is not assumed.

Final reproduction in this folder used Python 3.9.6, standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks 960 polynomial and stability cases, 729 Gaussian-integer cases and 48 common-pump versus auxiliary-probe cases. Six trajectories were integrated at two step sizes, including two leaking controls. These are finite diagnostics.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
