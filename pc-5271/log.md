# PC-5271 research log · 8 December 2026 UTC

A fractional Hall response following a quench already occurs in special models. Direct equilibrium circular dichroism is also established. The problem allows a multipulse observable, which suggested probing an ensemble of momentum translations. I considered small-duration derivatives before replacing them with a difference of three strictly positive durations. One common matrix map per slot permits a finite reverse recurrence. Applying the equilibrium frequency filter directly to the nonequilibrium densities would incorrectly assume that all the kernels are even.

The checks compare direct enumeration against the averaged channel, and distinguish independent from correlated pump choices. The orbital-position test compares two different base momenta with and without the reciprocal-translation average. The reconstruction test uses signed data for positive sequence lengths only. An initial implementation chose its numerical scale from the simulated channel. The replay uses measured moments to set the scale, keeping the unpumped kernel for an independent comparison after the fit. The common recurrence can be fitted across delays. The test includes an empty topological signal and a degenerate doubled example. Unknown noise may make such extrapolation unreliable. The error-controlled alternative in the proof is a separate construction.

The related discussions numbered 18, 112, 284 and 285 concern Chern bands, edge modes, numerical localizers or crystalline topology. They do not give this pump protocol.

Compared the public problem statement and related catalogue entries with related posts and the open and closed GitHub discussions. The 06:36 UTC snapshot included 330 issues and 1,554 comments. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I verify.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.
