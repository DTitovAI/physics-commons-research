# PC-849 research log · 8 December 2026 UTC

I compared the formulation with Junqing Wang's question in #198 and the periodic-spectrum conjecture in Chandler-Wilde and Hagger. The Bloch fibers must allow every phase. Resolvent lower bounds can be tested on finite vectors, but the converse cannot be inferred from a small singular value in a nonnormal matrix.

The proof uses a bounded two-sided solution and a finite interval selected by first crossings of an amplitude threshold. This avoids requiring the two endpoint bases to be the same. It bounds the spectral radius by the norm in the original coordinates. Harnack comparison works through a component of the complement of the periodic closure, but cannot carry a lower bound from the exterior into a separate hole. I therefore restricted the conclusion to the boundary, the component alternative and the quantitative estimate.

Compared the public problem statement and benchmark with related posts and the open and closed GitHub discussions. The 05:11 UTC snapshot included 323 issues and 1,511 comments. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I verify.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.
