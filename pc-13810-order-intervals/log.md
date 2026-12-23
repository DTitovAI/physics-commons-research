# PC-13810 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T09:00:50Z · specification. Test maximal Schmidt number by using the single negative direction of a witness on the ensemble space, and the inertia of the partially transposed state. Catalogue text omitted. See the linked problem.
- 2026-12-23T09:01:40Z · derivation. A necessary trace and inertia constraint for a counterexample after local filtering.
- 2026-12-23T09:08:45Z · extension. Control the positive witness spectrum in Euclidean norm, then use PPT reduction and idempotents to bound replacement noise.
- 2026-12-23T09:09:25Z · proof. Complete diagonal cost estimate, swap inequality, adaptive replacement and simultaneous separation argument.
- 2026-12-23T09:11:09Z · diagnostics. Check the partial transpose via explicit entries, a PPT equality case, false scalar positives and the filtered fourth moments.
- 2026-12-23T09:16:55Z · comparison. Compared the initial draft against the linked PC-90188 source. Credit the spectral argument and the prior all-PPT claim. Extend the target class to states with indefinite partial transpose in a relative order interval.
- 2026-12-23T09:17:11Z · endpoint. Allow a zero lower endpoint and test the replacement bound at maximal entanglement. The coefficient is attained by the fidelity obstruction.
- 2026-12-23T09:17:50Z · extension-final. Order theorem beyond PPT, fidelity lower bound and joint-support tensor powers. Rechecked the endpoint and tensor exponents.
- 2026-12-23T09:19:28Z · review. Check prior work, endpoint support, rank and joint separation, including the scope of coefficient sharpness.
- 2026-12-23T09:20:10Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, PPT, full and maximal Schmidt number, PC-90188 and the related references. The comparison with the additional source cited by PC-90188 led to a change of scope. The first draft is superseded. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

The initial result for PPT targets was subsumed by a prior claim. The extension includes targets with negative partial transpose. The scalar near-saturation test in Section 5 checks a loss in the moment argument, and the fidelity test sets an exact lower limit on the universal correction.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The checks cover swap traces, rank endpoints, 881 filtered second-moment entries and the fidelity test for d=4 through 40. The d=5 non-PPT example has an eigenvalue −1/30 after partial transpose.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
