# PC-8586 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T18:47:07Z · target. Selected detector law, composite population tests and a quantitative lower bound
- 2026-12-23T18:47:27Z · idea. Compare fixed bounded selection and a single threshold with tilted moment pairs
- 2026-12-23T18:51:14Z · diagnostics. Check growth feasibility, catalogue inversion, composite test, matched populations and inversion bias.
- 2026-12-23T18:51:56Z · identification. Derive the support formula, universal criterion and catalogue tests.
- 2026-12-23T18:52:52Z · proof. Append Section 4 and references from the preserved mathematical text after a template quoting error. Match tilted polynomial inversion to positive moment-cancelling populations.
- 2026-12-23T18:56:48Z · comparison. Narrow the novelty statement against earlier local mixture recovery and censored finite mixtures.
- 2026-12-23T18:57:18Z · review. Test shared delay, rate normalization, identifiability, lower-bound positivity and prior scope.
- 2026-12-23T19:00:01Z · catalogue. Project two mock merger catalogues over admissible joint histories. A change of elapsed time can preserve the reporting law while changing the sharp range.
- 2026-12-23T19:01:02Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, seed fractions, lensing and selection, separated Gaussian mixture recovery, truncation and minimax constants. The number search found 3930. Other title and keyword hits involved distinct observables or different mixture problems. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Keep both normalization constants, test coincident reachable histories, let the support gap vanish and compare threshold selection with a bounded window.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Diagnostics cover shared growth, response inversion, testing, tilted-moment cancellation, conditional divergences and two four-cell mock catalogues. The rate proof is analytic.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
