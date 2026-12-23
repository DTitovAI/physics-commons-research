# PC-90548 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T10:46:00Z · plan. Try to compress the squared-eigenvector Gram factor analytically. Test the Perron column against the remaining columns, then seek uniform hypotheses and counterexamples to overextension. The joint planning file was omitted.
- 2026-12-23T10:47:48Z · specification. The target is nonnegative rank n with simple spectrum and n at least three. Read the formulation, the earlier order-nine and order-ten arguments and the Gram and ordinary-rank literature. Catalogue text omitted. See the linked problem.
- 2026-12-23T10:55:35Z · derivation. Use the nonnegative span of the residual modes and a weighted row sum to replace a cell indicator. Search a cubic seed and an equal-cell example.
- 2026-12-23T10:56:56Z · diagnostics. Checked simple spectrum, absence of collisions and the degree-weighted inequality with integral and modular calculations.
- 2026-12-23T10:57:52Z · proof. Proved the cone test and module savings. Used a periodic Jacobi recurrence to preserve simplicity on an unbounded family.
- 2026-12-23T11:01:13Z · review. Recomputed the characteristic polynomials at 15 and 17 points modulo a different prime and checked module exclusion by direct enumeration. Reviewed the period and Perron arguments.
- 2026-12-23T11:01:43Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, average mixing matrices, 2404.02236, Coutinho and Guo and quantum walks with nonnegative rank. The cross-reference from #4761 concerns another graph problem. The comparison here includes the tests in #5408 even where the catalog lags. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Tested the loss of a direction for constant weights, distinct vertex data versus distinct squared spectral columns, stability of simple spectrum along the family and failure of the weighted cone test there.

Final reproduction in this folder used Python 3.9.6 with its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Run check.py to verify the two example graphs by integer and finite-field tests. The infinite family uses a periodic polynomial recurrence, and the general rank bounds follow from explicit nonnegative factorizations.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
