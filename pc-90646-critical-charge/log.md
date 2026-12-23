# PC-90646 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T08:34:53Z · specification. Test a global positive supersolution against the cluster threshold. Catalogue text omitted. See the linked problem.
- 2026-12-23T08:35:38Z · derivation. Removed the inner hydrogen orbital and reduced the global bound to a chamber operator and outward flux.
- 2026-12-23T08:38:05Z · search. Direct sign restrictions on the whole unbounded octant failed in the first parameter tests. Compare them with separate checks on bounded and outer sectors.
- 2026-12-23T08:38:40Z · candidate. Replaced octant signs by radial intervals and two angular Bernstein variables. A signed numerator passes numerical linear feasibility at Z=0.85. Needs an independent exact test. In the public copy of work/poly.py spacing around a matrix product was normalized and the checksum refers to this copy.
- 2026-12-23T08:39:14Z · correction. A control with Z above the numerical critical charge exposed a missing drift. Differentiating the separation t along the smaller radius adds s(r^2+t^2-s^2)F_t/2 after clearing rst. Supersedes the preliminary chamber formula and exploratory files. A new Z=0.85 numerical candidate survives. Verify using independent differentiated quotients.
- 2026-12-23T08:40:11Z · exact. Checked the corrected candidate at both 0.85 and 0.90 by integer differentiation and projective substitution. Consider a tighter threshold and a variational upper witness.
- 2026-12-23T08:42:26Z · extension. Degree nine attains 0.9101, including the third milestone. Check the other end of an interval using a separate exponential Rayleigh trial. In the public copy of work/poly2.py spacing around a matrix product was normalized and the checksum refers to this copy.
- 2026-12-23T08:45:06Z · variational. An 80-term symmetric exponential trial found numerically is checked independently by exact perimetric polynomial integration with integer exponent numerators, rounded symmetric coefficients and a common multiple of the denominators.
- 2026-12-23T08:48:00Z · diagnostics. Rechecked the exact lower and upper signs. As a separate diagnostic, compared to Cartesian Taylor expansion, including the factor of two from doubled wall derivatives.
- 2026-12-23T08:48:40Z · proof. Full lower form inequality via flux and integer expansions on nine intervals, plus the symmetric variational upper test. Width 1/1000.
- 2026-12-23T08:51:51Z · review. Checked scope, comparison, controls, and limits of the argument.
- 2026-12-23T08:52:16Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, proposal 5050, critical charge, helium anion, two-electron binding and related references. The atomic convexity problems and PC-90641 have different targets. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

A control above the expected threshold exposed a missing drift in a preliminary calculation. The final operator agrees with direct Cartesian differentiation at selected points. The lower certificate fails at Z = 1 and the upper trial has opposite shifted signs at the two certified endpoints.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The lower test has 9,000 positive numerator coefficients across all patches, 1,089 positive wall coefficients and 36,318 positive bulk coefficients with 546 zeros. The 80-term upper trial gives a scaled shifted quotient below −0.000006565563.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
