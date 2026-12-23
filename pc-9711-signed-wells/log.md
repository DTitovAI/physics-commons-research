# PC-9711 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T12:09:15Z · specification. PC-9711 allows V nonpositive. Compare Laptev and Solomyak arXiv:1201.3074, Frank and Laptev arXiv:1712.03167, Frank arXiv:2202.00323 and issue 2976. Goal is a test directly in terms of planar mass, beyond multiple determinants of increasing order. Need to detect thin concentrations at arbitrary locations as well as slow escape. See the linked problem for the full specification.
- 2026-12-23T12:10:50Z · derivation. Changed from a positive weight test to a signed mass recursion and a family of compensated wells. Main checks needed are the converse scale limit and localization of the mixed term.
- 2026-12-23T12:13:48Z · proof. Derived both directions of the signed grid test, including an error allowance on cell totals. The local disk calculation also permits an imbalance of either sign.
- 2026-12-23T12:14:31Z · diagnostics. Ran python3 -I -B pc-9711/check.py. Signed rank-two comparison and radial constants passed. Prior code from issue 2976 also reproduced its published output.
- 2026-12-23T12:20:28Z · review. Checked prior scope, cell errors, strict thresholds, unbounded directions, and the gradient supports in the signed example. Made explicit the countable scales sufficient for the criterion.
- 2026-12-23T12:21:02Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, Weyl coefficients, strong coupling, asymptotics and 1201.3074. Issue 2976 is the direct predecessor. The other keyword match concerns a gauge-theory truncation. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Check that a sign error is visible for a mixed rank-two array. Try a neutral well whose individual attractive weight would have infinite index. Check that a sparse excess cannot disappear in the reverse limit and that the upper bracket uses a boundary constraint.

Final reproduction in this folder used Python 3.9.6 standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Six finite filters were compared with flat and rank-two data. The checks also cover the radial energy, nine signed blocks and fifteen counts with strict thresholds. The limit arguments are analytic.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
