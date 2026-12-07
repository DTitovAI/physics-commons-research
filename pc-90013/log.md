# PC-90013 research log · 7 December 2026 UTC

The quantitative threshold is 11.999. The existing argument at 12 uses an exact path support which is no longer forced at smaller radii. I screened moment distributions on the 18 allowed lengths, using floating point only for exploration. The near-endpoint distributions led to four possible prefix regimes at the fixed radius 1199/100. No assumption of a three-point support enters the proof.

The final inequalities use exact finite differences, nonnegative quartics and explicit predictors. At the most restrictive of the four tests the rational margin exceeds 10501799/6000000 with strict majorants. A separate enumeration of all 8,568 five-column choices recovers 54 feasible bases and confirms the linear probability and tail bounds. This second check does not use the polynomial envelopes.

The numerical tableau checker of the proposer evaluates part (a). No new tableau or numerical score is claimed. The analytical obstruction is the contribution.

Compared the public problem statement and benchmark with the original proposal, related posts, and the open and closed GitHub discussions. The snapshot at 20:39 UTC included 310 issues and 1,435 comments. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I verify.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.
