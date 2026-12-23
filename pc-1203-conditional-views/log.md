# PC-1203 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T12:09:15Z · specification. PC-1203. Compare the operational extension requested in arXiv:2209.09281 and the outlook of arXiv:2502.03874 with issue 2969 and PC-1202 issue 5478. Need a typed calculus for arbitrary nesting and a precise test of which reports admit a common interpretation. Check absent labels and postselection, as well as a nonsignalling example. See the linked problem for the full specification.
- 2026-12-23T12:11:58Z · derivation. Separated semantic inference, announcement, global assignments and path readouts. Test the return probability and whether a hidden-row prediction changes under a forbidden transfer.
- 2026-12-23T12:16:37Z · proof. Derived definedness and guarded inference by induction. Compared ordinary marginal laws, word probabilities and all nested reports via two different finite tests. Calculated the noisy four-chart return.
- 2026-12-23T12:17:30Z · diagnostics. Ran python3 -I -B pc-1203/check.py. Checked the conditional rules against direct evaluation, word spans, partitions, the deterministic control, and five noisy boxes. Prior code from issue 2969 reproduced its published output.
- 2026-12-23T12:20:28Z · review. Checked the exact issue and neighboring results. Verified the absence convention, almost-sure qualification, assignment semantics, bounded word argument and total sign test. Added the explicit rule for a total affirmative predicate.
- 2026-12-23T12:21:02Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.
- 2026-12-23T12:21:13Z · typesetting. Separated modal brackets from parentheses to prevent Markdown from rendering formulas as hyperlinks. No change to definitions.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, Wigner friend, augmented circuits, 2209.09281 and 2502.03874. Issue 2969 is the direct antecedent. Issues 2948, 4438, 2974 and 5478 are related quantum constructions. Other matches concern interference visibility. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Try conditioning on an impossible message, leaking a hidden setting, resampling an unobserved bit, and replacing the forecast of a fair bit by its predetermined value. Check that the deterministic control passes.

Final reproduction in this folder used Python 3.9.6 standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact finite checks compare 59,049 guarded cases, the full path spans and verdict partitions of four two-chart examples, and the predicted return mismatch at five visibilities. The proof covers arbitrary finite depth.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
