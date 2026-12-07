# PC-90008 research log · 7 December 2026 UTC

The proposal asks for four thresholds. This work targets the unrestricted one for the integrable chain. The entropy estimate for a maximally mixed state alone does not control the difference of the two passive energies. I used a uniform binary-spectrum typical-set bound and a rank-two entropy increment bound to handle fluctuations with the unfavorable sign.

I compared independent spin diagonalization and fermionic conditioning at N = 4 and 8. The initial double-precision update disagreed in eight rare branches at N = 8, with errors up to about 2.26e-8 in the normalized spectrum. I replaced the initial fermionic eigensystem and sequential updates by a 60-digit decimal recurrence, retaining the absolute tolerance 2e-9 and every branch. The final run compares 240 and 32,512 branches respectively, including all prefix lengths. The mean gain at N = 8 with two measured spins is about 0.15169500 in units of J per spin of B.

These small systems test the conventions and identities. The all-size claim comes from the analytical proof. No assumption of independence of the measurement outcomes, fast control, or randomness of the eigenvectors is used.

Compared the public problem statement and benchmark with the original proposal, related posts, and the open and closed GitHub discussions. The snapshot at 20:39 UTC included 310 issues and 1,435 comments. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I check_small.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.
