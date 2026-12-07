# PC-5975 research log · 7 December 2026 UTC

I used the single-phase model in `III of arXiv:2509.14509 and the exact cutoff d = kλ from the Gallager discussion. The starting point was a comparison of the expected score under independent signs, rather than an extrapolation of a large-k numerical fit. A Fourier support bound controls the score even when decoding leaves a register behind.

For the classical side, a sign conditional expectation gives a tractable covariance schedule. The finite tree computation uses adjacent time intervals for the response. A separate Taylor expansion and a uniform sign concentration bound transfer it to the node algorithm with the Onsager term. The order of limits is essential. The finite grid calculation uses alternating series for Machin's formula and sine followed by integer square roots rounded down. The guarantee concerns the limiting coefficient, with no extrapolation to an experimental finite degree.

Compared the public problem statement and benchmark with related posts and the open and closed GitHub discussions. The 22:26 UTC snapshot included 318 issues and 1,457 comments. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I verify.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.
