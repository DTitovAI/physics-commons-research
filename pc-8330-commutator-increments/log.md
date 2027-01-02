# PC-8330 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T17:09:08Z · target. Recover spectral correlations from frequency support, using exposed doubled gaps in place of flat matrix elements.
- 2026-12-23T17:12:42Z · rank. Use maximal possible temporal rank and robust midpoint exclusions as a certificate internal to the measurement. No genericity promise is needed.
- 2026-12-23T17:13:12Z · chain. Split every cross gap with a local Ising coupling and an edge field, and check the previously ambiguous ordinary-gap amplitudes.
- 2026-12-23T17:19:30Z · diagnostics. Exact recurrence and rational error inequalities for a growing signal with an offset. Exhaustive signed frequencies in dimension four and a spectator obstruction.
- 2026-12-23T17:20:47Z · proof. Increment count, geometric decoding, open-chain induction, error control and scope of the statistic.
- 2026-12-23T17:22:32Z · review. Challenge spectral identification with invisible modes, resonances, saddle growth and finite precision. Compare against the earlier calibrated criterion.
- 2026-12-23T17:23:33Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, squared commutators, spectral form factors, local time traces, spectral identification and Prony recovery. The same-card result was #3022. The separate saddle construction in #2855 addresses PC-14694. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Test failures of rank, hidden spectators, ordinary-gap cancellations and the effect of a short window. Check that undoubled lines can never be falsely selected with valid interval enclosures.

Final reproduction in this folder used Python 3.12.14.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script uses exact arithmetic for nine increasing samples with an offset, an error certificate, a four-dimensional example with 54 visible nonconstant lines and 12 marks, and spectator and collision obstructions. The all-length construction is analytic.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.

## Revision · 2027-01-02 06:28 UTC

Clarified in the README and review that the conditional resolved-trace criterion is a partial result (#18167). Replayed the exact examples. No theorem or data requirements were changed. The technical selection covers the original work. This entry summarizes the revision prepared with OpenAI Codex.
