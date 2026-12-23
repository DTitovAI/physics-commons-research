# PC-4705 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T19:10:41Z · target. Seek paired five-ring transfer functions and a finite error comparison under the same process.
- 2026-12-23T19:12:25Z · idea. Classify port-rooted trees with identical transfer functions and bound the yield by interval probabilities.
- 2026-12-23T19:14:07Z · bounds. Bound the exact passive port denominator uniformly in frequency offsets at the carrier.
- 2026-12-23T19:16:41Z · diagnostics. Exact inequalities including the uniform four-notch bound, plus numerical comparisons at all corners and sampled devices.
- 2026-12-23T19:17:42Z · proof. Classified realizations and proved simultaneous stop and carrier yield inequalities.
- 2026-12-23T19:22:34Z · review. Tested common-mode shifts, a pinned conventional fork, worst-case notch margin and scope relative to the earlier design.
- 2026-12-23T19:23:53Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, add-drop ring, topological ring resonator, SSH filter, isoresponse and the cited recent paper identifiers. The direct earlier submission found was 3052. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Test a pinned fork, a port on a leaf, a single ring, common-mode shifts and the four fabricated stop conditions. Distinguish the finite shift estimate from chiral pinning.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact rational checks of the scalar bounds and separate direct matrix tests of the common response, common shifts, all 512 corners and 60,000 random realizations per layout passed.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
