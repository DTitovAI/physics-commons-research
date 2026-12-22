# PC-90615 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T23:09:04Z · selection. PC-90615. Seek one of the stated inequalities by testing local drift conditions and improving control of dependencies at the boundary.
- 2026-12-22T23:10:18Z · outline. Compare the two directions of the stopping argument and the renewal condition.
- 2026-12-22T23:20:16Z · first-pass. Finite cylinder stationarity relaxation still feasible at 1.60 through length ten. Turned to filled-tail moving frames. A floating point Poisson corrector has strictly negative approximate maximum drift at 1.57 for n=22,23, but not n=20. No formal inference from these runs.
- 2026-12-22T23:22:44Z · refinement. At rate 1.578 the 24-bit comparison still moves right. At rate 1.58, 25 tracked sites behind the tip give a negative numerical drift in all states. Round the corrector and test a second rate to bound what the same comparison could achieve.
- 2026-12-22T23:24:57Z · integer-probe. Tested the rounded 25-bit corrector, separately enumerating each site and both neighbours. The birth coefficient is positive, and the two signs suggest a sharper obstruction using 1.581 as the second rate.
- 2026-12-22T23:27:14Z · proof. The integer vector passes both rational drift tests simultaneously, at 1.58 and 1.581. The first gives extinction by coupling. Positive expected advance for the second comparison rules out any bounded nonpositive drift correction for all shorter filled windows at 1.60.
- 2026-12-22T23:29:37Z · review. Reconstructed updates as actual sets for 8190 short windows. The two-arrow test distinguishes an omitted neighbour. Checked the integer range and the direction of both comparison implications.
- 2026-12-22T23:30:55Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, contact process, Sudbury, 1.5517, 1.5627 and the proposal number. Issue 4912 poses the question. Issue 4195 concerns oriented bond percolation and 4329 concerns random quantum circuits. No indexed solution to this task was found. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Checked boundary arrows, the empty word and the second rate. Independently reconstructed small windows as literal sets of integers. The positive drift obstruction only applies to the specified upper processes.

Final reproduction in this folder used Python 3.9.6 and Clang with C++17, optimization level 3 and floating-point contractions disabled.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The C++17 program constructs the vector in memory and checks all 33,554,432 states with 64-bit integer arithmetic. The floating-point residual is never an acceptance test.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
