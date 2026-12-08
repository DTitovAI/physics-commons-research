# PC-5158 research log · 8 December 2026 UTC

I compared the problem with prior weak-contact and finite-frequency Floquet results. The finite-contact model uses one continuum per site. An initial possible choice of a tight-binding reservoir gives a slowly decaying endpoint kernel. The four-uniform convolution instead gives the absolute kernel moments used by the renewal estimate. The bath was eliminated before estimating relaxation. Compactness identifies the limit at each volume and the weighted estimate gives a separate rate with no volume dependence.

An initial quadrature with 18 nodes per band interval failed the test of the exact Fourier kernel. This was increased to 26 for the logarithm tests. The transient check separately compares 68 with 82 nodes per interval. Halving the drive period in the example reduced the deviation from the coupled static reference by a factor close to four. This motivated the polar rotation of the reservoir channels. Section 5 derives a uniform second-order upper bound and the code checks the scalar constants and the separate static divided difference. The numerical runs do not substitute for decay with a continuous spectrum.

Discussion 268 treats Markovian transients and 332 treats a static local interaction. Discussion 263 considers exact logarithms for general isolated drives. The related comment in 125 concerns feedback. The present result concerns a different microscopic periodic reservoir problem. Neither earlier submission is being resubmitted.

Compared the public problem statement and related catalogue entries with related posts and the open and closed GitHub discussions. The 08:37 UTC snapshot included 334 threads and 1,573 comments. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I verify.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.
