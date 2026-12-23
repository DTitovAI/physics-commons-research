# PC-90270 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T14:49:03Z · target. Seek two-sided computable determination of the affinity infimum over all finite networks. Test adding delay leaves at all interior sites, eliminating the old sites and grouping the new ones by harmonic and potential coordinates. Need size-free rate and slow-mode bounds, plus strict sign separation at increasing affinity.
- 2026-12-23T14:49:14Z · derivation. Uniform bias slope by clearing the three powers of the direction denominator.
- 2026-12-23T14:49:27Z · derivation. Ground both terminals in harmonic proportions to truncate slow modes, then eliminate edge interiors to cap fast rates.
- 2026-12-23T14:50:14Z · derivation. Aggregate exit and two potential coordinates. A uniform supersolution and a weighted L1 residual bound permit rational rounding at vanishing site mass.
- 2026-12-23T14:51:31Z · diagnostics. Initial smooth profiles gave a positive sign at 17.05. Direct search over a path mass envelope followed by integer specification gives r=39463/10^12 and floor(10^12 F/(ha)^3)=-2767978. Both potential equations checked at every site.
- 2026-12-23T14:52:35Z · proof. Sign formula, bias modulus, clipping by harmonic terminal conductances and exact delay leaves.
- 2026-12-23T14:53:18Z · proof. Uniform finite array formula with rational inputs and a geometric two-sided tail.
- 2026-12-23T14:54:20Z · diagnostics. Rational two-cell backward systems and implicit random-sum transform agree on all 21 cases. Includes a disconnected interior with only direct forward traversals.
- 2026-12-23T15:03:30Z · review. Checked direction, scaling, degeneracies, arbitrarily fast and slow motion, mass rounding and effective remainder versus density alone.
- 2026-12-23T15:04:59Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, first-passage skewness, negative skewness, periodic molecular motor and the two background paper identifiers. The matches were 2638 and 2678. The latter is the listed solution for the problem. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

The main risks are loss of a negative quadratic term when truncating a rare trap and division by a tiny mass in rounding. Sections 3.1 and 3.3 supply one-sided control and a weighted inverse estimate. The review also treats direct-only successes.

Final reproduction in this folder used Python 3.9.6, standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact fractions check both interior equations at every example site, a negative sign and a strict logarithm bound. Passage and exit equations agree in 21 additional tests.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators are records of discovery, not additional references. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
