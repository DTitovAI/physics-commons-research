# PC-1858 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T15:53:29Z · target. Derive an activation law from compensating permanent shear events without resetting the local coordinate. Test a slope correction and accumulated imbalance.
- 2026-12-23T15:56:32Z · kinetics. Derive exact mean from the two outgoing boundaries and identify a relative-error threshold distinct from a log fit.
- 2026-12-23T15:57:40Z · mismatch. Use natural excursions, a frozen occupation estimate and two successive unbiased crossings to test very small persistent stress.
- 2026-12-23T15:59:06Z · diagnostics. Compared half-excursion means to flat exact means, full Laplace transforms from a separate equation, tilted splitting and the exact sinusoidal action.
- 2026-12-23T16:04:09Z · excursion. Define a compensated strain clock and derive the exact killed half-interval formulas for a variable tilt, continuous motion and exit at the adjacent minima.
- 2026-12-23T16:04:46Z · uniform. Control the half-interval inverse and its two bias derivatives on the entire interval. Use a killed test and scalar comparison to cover the diffusive residual without assuming a frozen rate.
- 2026-12-23T16:05:04Z · proof. Normalize on a family with fixed curvatures. Separate logarithmic from relative-rate accuracy by two three-barrier tests. Add the direct transform check.
- 2026-12-23T16:07:48Z · review. Independently integrate the full two-sided mean equations and check the sign of biased splitting. Compare the pulse model, prior action and cumulative forcing.
- 2026-12-23T16:09:02Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, mechanical noise, activated escape, accumulated stress, telegraph forcing and the glass and first-passage references. The matching submission was #3146. Issue #4862 mentions this number to distinguish it from a different problem. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

The unbiased half-sum equation checks the factor of two at a saddle. A sign reversal on the reflected excursion is necessary for the correct splitting probability. Two independent three-level tests distinguish logarithmic agreement from a common relative-rate fit.

Final reproduction in this folder used Python 3.9.6, standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks a flat control, 9 mean-time cases at two grid sizes, 27 independent transform values, 3 bias tests and 3 finite corrections to the action.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
