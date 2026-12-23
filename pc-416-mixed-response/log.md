# PC-416 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T18:26:53Z · target. Fixed-resource envelope and two definitions of oddness
- 2026-12-23T18:28:15Z · refinement. Causal signed counter and separate reversal constraint
- 2026-12-23T18:30:20Z · extension. Homodyne envelope, attainable structure and score projections
- 2026-12-23T18:31:05Z · test. Threshold .999 failed at a finite bridge strength, inspect the finite-size effect
- 2026-12-23T18:31:15Z · diagnostics. Keep failed fixed-switch control and check the vanishing bridge required by the theorem
- 2026-12-23T18:32:56Z · frontier. Exact entropy allocation for mixed slopes, traffic-weighted budget and sharp two-ring realization
- 2026-12-23T18:33:16Z · diagnostics. Check mixed-slope convex splitting and stationary ring values
- 2026-12-23T18:34:41Z · proof. Mixed-slope allocation, five-state counter, odd record, homodyne, bounds and control hypotheses
- 2026-12-23T18:36:50Z · revision. Clarify local calibration and compare a saved public description of the two-bin construction
- 2026-12-23T18:37:43Z · review. Check gain signs, mixed-slope budget, physical bridge, reversal convention and prior scope
- 2026-12-23T18:37:50Z · correction. Identify rounding in the disconnected numerical control
- 2026-12-23T18:38:39Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, kinetic and entropic perturbations, response precision, activity and causal count controls. The earlier PC-419 submission 93 cites a PC-416 repository. PC-419 concerns a separate strong-coupling problem. The comparison with the unavailable archive for 1110 uses the saved submission text and catalogue description. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Check gain predictability and physical pair signs. Retain the fixed bridge test which missed the initial target. Check the order of limits and distinguish the two definitions of oddness.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks two-ring allocations, the five-state counter via joint generators, the effect of a finite connecting rate, the orientation of successive detections, the odd-score formula and a homodyne control.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
