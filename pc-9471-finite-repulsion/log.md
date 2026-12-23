# PC-9471 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T15:53:29Z · target. Keep finite interaction strength in the weak-speed coefficient. Test the projection on time-reversed passive trajectories and the first omitted three-body term.
- 2026-12-23T15:54:42Z · projection. Backward equilibrium cancels the common drift. A weighted solenoidal energy and a two-time Jacobian term remain.
- 2026-12-23T15:55:43Z · extension. Separate primal and dual pair fields to control the solenoidal error for anisotropic repulsion.
- 2026-12-23T15:55:43Z · time. Transient likelihoods and adjacent finite histories to control the large-time expansion.
- 2026-12-23T15:58:39Z · diagnostics. Independent radial boundary-value and Fourier computations at weak force, fixed bump on three grids and exact transpose and pair tests.
- 2026-12-23T15:59:42Z · derivation. Fixed-force quartic coefficient by a backward conditional variance and the positive two-body prediction.
- 2026-12-23T16:00:14Z · uniformity. Control long observation windows using separate per-particle filters with passive initial data, an energy inequality and interpolation at five real speeds.
- 2026-12-23T16:03:25Z · proof. Combine the time estimate with canonical insertion, the massive pair comparison and both sides of the gradient projection. Check normalization against weak interaction.
- 2026-12-23T16:07:22Z · review. Compare two earlier contributions and the potential expansion. Test contrast of skew and symmetric modes, omission of the external derivative and the dual norm bound.
- 2026-12-23T16:09:01Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, position-path irreversibility, hidden propulsion, active suspensions and the cited potential and active-matter papers. The matching submissions were #4211 and #5205. A separate problem PC-9479 on active continuum coefficients has a different observable. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

A bare sum of pair fields fails the full divergence constraint. Differentiating the external compensation and comparing the two variational bounds test that step. We also checked the skew part, the contact counts, the zero-force case and the normalization in the earlier limit.

Final reproduction in this folder used Python 3.9.6, standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks 198 exact mode normalizations and 625 external-weight derivative cases. A radial solver is compared with Fourier quadrature at weak force and tested at three persistence rates for a finite repulsion on three grids.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
