# PC-90046 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T10:46:00Z · plan. Compare the uniform word trace with exponential and cyclic lower bounds. Start from the four B positions and test rearrangements using opposite positions. Check prior general-dimension coverage. The joint planning file was omitted.
- 2026-12-23T10:47:48Z · specification. Target is the lower half only. Read the proposal, the three-letter proof, its cited predecessors and the finite-input verifier. No fixed-input counterexample is required for an analytic lower bound. Catalogue text omitted. See the linked problem.
- 2026-12-23T10:51:17Z · derivation. Adapt the four-cycle decomposition and identify paired columns by inspecting the numerical defects. The trials are exploratory only.
- 2026-12-23T10:55:35Z · diagnostics. Integer elimination succeeded on sixteen cases. The external trureturing dossiers cover the baseline comparisons through ten. Use larger counts and quantitative remainders as the delta.
- 2026-12-23T10:59:29Z · proof. Gave the general edge coefficient induction, exact trace argument, singular equality criterion, and separate all-count consequence of classical BMV. Preserved certificates in two data files.
- 2026-12-23T11:01:13Z · review. Checked orbit normalization separately at three scalar tuples, mutation rejection, the rank-one subtraction and overlaps with previous counts. No claim for arbitrary counts and spectra.
- 2026-12-23T11:01:43Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, refined BMV, Hägele, 2611.00129 and lower Bessis–Moussa–Villani comparisons. Also compared the four-occurrence dossiers from five through ten and the prior three-occurrence proof. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Cross-checked the balanced term, eightfold rather than orbit-dependent normalization, the integer Schur complement bound and the repeated and zero eigenvalue cases. Tested corruption of three fields per certificate.

Final reproduction in this folder used Python 3.9.6 with its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Run check.py with four-a.json and four-b.json. It verifies all 16 coefficient identities and 64 Gram blocks in integer arithmetic, then tests 96 matrix examples.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
