# PC-90610 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T22:17:23Z · selection. PC-90610. Proposal 4683. Test the exceptional couplings left by the local exclusion theorem via independently complexified momenta and reciprocal translations.
- 2026-12-22T22:18:23Z · outline. Consider continuation in two variables and a separated-momentum obstruction.
- 2026-12-22T22:35:40Z · reduction. Exploratory Fourier recursions. Isolate order four with an exactly cancelling complex shift and scalar gauge. Use the first magic parameter interval from Becker, Humbert and Zworski.
- 2026-12-22T22:36:37Z · signs. Using a scalar gauge to remove order one. The zero-coordinate deletion gives one scalar obstruction in each sector. Polynomial degree 52 missed the residual tolerance. Degree 62 passes signs throughout the closed first-angle interval.
- 2026-12-22T22:38:01Z · proof. Separated the shifts, used two retained coordinates and proved a uniform complementary inverse. Error bounds use residuals, not finite matrix eigenvalues.
- 2026-12-22T22:40:44Z · review. Compared a direct two-center finite Schur calculation with the series sign. Repeated the infinite-tail bounds at degree 72 and scale 10^36.
- 2026-12-22T22:41:50Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, magic angle, flat bands, Bistritzer–MacDonald, twisted bilayer, arXiv:2608.31147 and arXiv:2208.01620. Besides proposal 4683, matches included [an unrelated tight-binding result](https://github.com/OpenRSI-Foundation/physics-commons/issues/155) and [a many-body problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/5241) which mentions PC-90610 for contrast. No matching solution submission was located. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Separated both low centers, compared a direct finite Schur complement against the expected sign and tested omission of the quadratic correction. Rechecked the exact polynomial bound at higher degree.

Final reproduction in this folder used Python 3.9.6 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The integer certificate checks the deleted inverse, residuals and coefficient signs. A higher-degree rerun retained the signs. Direct finite sections were used only as diagnostics.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
