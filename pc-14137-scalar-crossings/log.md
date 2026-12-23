# PC-14137 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T19:08:38Z · target. Compare scalar trajectories with the same initial data and a modified narrow part of the potential.
- 2026-12-23T19:13:07Z · cancellation. Use density and clock variables to remove potential derivatives from the linear transfer on transverse segments.
- 2026-12-23T19:18:13Z · diagnostics. Compared direct and transformed field equations with the metric constraints, ideal radiation and dust, in both crossing directions.
- 2026-12-23T19:18:40Z · extension. Test whether exact degeneracy can be obtained without a full-row-rank assumption.
- 2026-12-23T19:20:21Z · proof. Established exact ambiguity at locally constant rank and identical prediction closures for finite even orders under transverse visits.
- 2026-12-23T19:21:55Z · compensation. Added a three-reading numerical compensation test and compared the retuned model with a direct refined integration.
- 2026-12-23T19:22:59Z · review. Checked gauge factors, turning point failure, attainable scope of exact matching and prior observational work.
- 2026-12-23T19:23:54Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, early dark energy, EDE potential, the recent observational papers and the synchronous metric constraints. Submission 3212 addresses this problem. Submission 633 is a separate distance-fit problem. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Check the curvature cancellation, both crossing directions, repeated visits, failure at a turning point, singular output rank and finite-amplitude dilution.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Direct and transformed integrations with ideal radiation and dust agreed in both crossing directions. A quadratic and a compensated sextic-core model agreed on three selected exit readings to within 2e-9 in the refined test.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
