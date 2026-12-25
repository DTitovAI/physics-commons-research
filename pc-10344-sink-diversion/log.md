# PC-10344 work log

25 December 2026, UTC. The times are minute-level labels. The accompanying file trace.jsonl contains selected technical events.

* 10:02–10:05. Surveyed the question, then read the directed-edge formulation in Forien Section 2.5 and the one-dimensional proof. Directly stabilizing to a jump can leave sleeping particles on a proposed exit route.
* 10:06. Formulated the last-priority rule for a single trial site. Replacing travel all the way to the sink by a single forced jump gives a system of simultaneous inequalities. Compared the stack statements with Rolla Section 2.
* 10:07. Ran python3 -I -B pc-10344/check.py using exact finite-state equations. It found 744 strict cases among 1032 diversions on 304 small graphs.
* 10:08. Added a test for the equality criterion. The strict cases coincided with cyclic edges, including strictness of the top tail. Added the strict event at the first mark and the forward-set proof off cycles.
* 10:09. Wrote the general proof, including arbitrary directed paths and a counterexample to extending the argument to sleeping backgrounds.
* 10:14. Tested the quantitative estimate in additional weighted cases on one through four nonsink vertices. See the diagnostic script excerpt and recorded output in trace.jsonl.
* Final verification uses python3 -I -B check.py in the submission directory. The sources and the proof are in proof.md. Computation is supplementary.

The technical record is a selection of notes, source lookups, searches, tool excerpts, test results and file snapshots. It is not a complete session export.
