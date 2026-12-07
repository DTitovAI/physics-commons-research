# PC-90007 research log · 7 December 2026 UTC

I compared the model and thresholds with the original question in #296 including the existing charge estimate and the Gaussian special case. The earlier work on monitored circuits concerns different time steps and observables. Here the starting state is the full mixed state and there is no outcome postselection.

A two-copy swap projection turns the Born denominator into an unnormalized norm. In the time-ordered expansion, exact resummation of the complementary generator avoids paying for disconnected insertions. The charge-sector check is needed at the periodic bond. Counting uses disjoint consecutive segments on each site before dropping restrictions. The joint empty-segment probability is used prior to summing over families. The resulting sufficient rate is not optimized. The small integer calculation tests cancellation separately from estimating the number of diagrams.

Compared the public problem statement and benchmark with related posts and the open and closed GitHub discussions. The 22:26 UTC snapshot included 318 issues and 1,457 comments. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I verify.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.
