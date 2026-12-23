# PC-415 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T18:23:41Z · target. Test a finite wire against stochastic transport and timed permutations, including a cyclic reset and a control-energy allowance.
- 2026-12-23T18:28:15Z · bound. Joint bandwidth, gate and current tests
- 2026-12-23T18:29:02Z · design. Charge finite resets and allow faster competing cycle times
- 2026-12-23T18:29:55Z · diagnostics. Test both temperature choices, many-spin mirror, band extremizers and drive work
- 2026-12-23T18:32:27Z · proof. Mirror, variable deadlines, simultaneous coherence range and drive ledger
- 2026-12-23T18:36:50Z · revision. Check added dead time at the conservative debit and state transfer exclusions
- 2026-12-23T18:37:22Z · review. Test faster cycles, multiple particles, reset and nonlocal bypass
- 2026-12-23T18:37:50Z · correction. Last displayed digit of the cycle ceiling verified directly
- 2026-12-23T18:38:39Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, coherence cost, power advantage, thermal engines, perfect transfer, mirror inversion and stochastic replacements. The matching entry is 3067. The PC-394 results study collective scaling and a power-efficiency task. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Allow parallel swaps, free resets and variable competing deadlines. Check a failed temperature regime, many occupied sites, a direct shortcut, and finite control losses.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script tests direct many-spin dynamics, the single-particle mirror, the power ledger at two temperatures, integrated lab-frame work and the band inequality.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
