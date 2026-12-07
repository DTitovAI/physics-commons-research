# PC-850 research log · 7 December 2026 UTC

Read the published version 4 of the source (SHA-256 845cc4d4125653de9330e716f0009daca04cedd5ad13d68d7753c6f2e9ca09da), in particular the convention for the complex derivative and the single-bubble compactness conclusions. The earlier range-one claim is separate. A controlled chart cutoff around the south pole accounts for additional cap preimages without assuming that the limiting polynomial has only one zero.

The first Cauchy-matrix estimate proves a nonzero correction at every fixed range, but can be very small. I explored symmetric exterior boxes and evaluation constraints numerically, then replaced that search by one fixed rational test vector and six exact functionals. Symmetry is applied only to a convex lower bound. The final check uses 144 exterior frequencies at range two. The affine slack is above 3/1000000 at a = 2 and above 9/10 at a = 0.

The comparison is with the lower endpoint of the proposal. No improved upper construction, unconditional verification of the cited preprint, or uniform gap for growing d is claimed.

Compared the public problem statement and benchmark with the original proposal, related posts, and the open and closed GitHub discussions. The snapshot at 20:39 UTC included 310 issues and 1,435 comments. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I verify.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.
