# PC-90631 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T05:43:59Z · approach. Catalog and issue texts, proposal 5029. Read Windt et al., Conjecture 2 and Table VI. Focus on extra modes within the bosonic Gaussian class.
- 2026-12-23T05:44:17Z · first derivation. Optimize jointly over splits within each finite budget. Passive compression gives a strict improvement or an exactly removable pure mode.
- 2026-12-23T05:46:51Z · bosonic proof. Use two completions of the same plane and minimize among all splits before taking the least total. Added explicit compactness bound.
- 2026-12-23T05:47:09Z · fermionic extension. Orient normal occupations into the increasing range of binary entropy. Compare both total parities, then select an auxiliary reflection at the padded split if needed.
- 2026-12-23T05:50:55Z · proof. Reviewed the zero-mode, orientation and equality steps of the full argument.
- 2026-12-23T05:50:55Z · finite stress tests. Ran python3 -I -B pc-90631/check.py. Compared two bases of the complement including passive degeneracies. Included the wrong-mode counterexample.
- 2026-12-23T05:55:28Z · review. Verified both completions, finite budget attainment, and the two parity conventions. Checked nearby questions and compared the journal formulation.
- 2026-12-23T05:56:41Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, minimum purification, entanglement of purification, auxiliary modes, Windt and Gaussian purification. Issue 5029 poses the question. Issues 5028 and 5032 ask different optimization questions. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Try a squeezed mode that is unsafe to move. Check the two completions with active mixing and a separately hidden auxiliary basis. Track entropy equality and parity after padding.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact tests cover 81 bosonic and 81 fermionic cases, including degeneracy and a counterexample to arbitrary mode transfer.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
