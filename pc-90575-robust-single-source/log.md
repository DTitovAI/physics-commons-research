# PC-90575 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T07:05:39Z · specification. Finite single-source n-site Bell test, projective extraction up to a joint complex conjugation on any purification. Test whether conditional bipartite tests can be made compatible on local supports of different dimensions. Catalogue text omitted. See the linked problem.
- 2026-12-23T07:07:56Z · weighted-transfer. Read Han and Bu, especially (B2)-(D7), (F6)-(F8); wrote a test for power-law stability without assuming a spectral gap in the physical marginal.
- 2026-12-23T07:08:23Z · star. Star construction, third tilted test and error exponents for the two-party base.
- 2026-12-23T07:09:01Z · weighted-probes. Derived the conditional matrix estimates and approximate kernel relation using remote tomography. No inverse of a device density operator occurs.
- 2026-12-23T07:09:40Z · gluing. Equations (3)-(6) give the transfer by bounded right multiplication, opposite-flag test and common extraction. A complete layer costs four levels of exponents if its inputs have the stated estimates.
- 2026-12-23T07:10:52Z · derivation. Completed base by three tilted pairs, then proved the bounded right-multiple hypothesis using the parent switch and remote contraction on the joint event. Candidate exponent 2^(-8n).
- 2026-12-23T07:17:54Z · diagnostics. Ran python3 -I -B pc-90575/check.py. The commuting spectator passes the averaged cross test but fails the full bisector condition. Tests also exercise both geometries and opposite signs.
- 2026-12-23T07:22:10Z · proof. Checked the sector conjugations, the use of only active block outcomes in mixed expectations, and the coverage of each local factor. Recorded the full proof and scope.
- 2026-12-23T07:22:53Z · review. Reviewed small Schmidt weights, flag signs, two-site base and recursive error budget. Separated the exact antecedent from the proposed robustness.
- 2026-12-23T07:23:44Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, the proposal number, self-testing of multipartite states, qudits, Han and Bu and their arXiv number. The proposal itself was identified. The robust extension is the proposed contribution relative to the exact preprint. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Tried to defeat the transfer with rank loss, a tiny branch weight, inconsistent local signs and an uncontrolled spectator. The counterexamples to stronger intermediate assumptions explain the weighted estimates and the third direction.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Local floating-point checks cover 40 tilted identities, 36 ideal saturations, 12 real Gram matrices, both phase geometries, a commuting-flip counterexample to dropping a test and five weighted column cases.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
