# PC-1382 research log · 8 December 2026 UTC

The question asks for microscopic sufficient conditions at finite contact strength. The starting point was to test decay only on the interaction orbitals. The comparison with Jakšić, Pautrat and Pillet shows that support-specific integrability is already in the literature. The comparison in the result is restricted to the explicit scattering constant in their formula. I used a norm estimate for two copies of the annihilation fields and a direct tail-diameter argument to avoid a many-body Dyson majorant.

I examined the surface resolvent of a spinful half-line at a strong contact. A full-site absolute-return test fails at the band edge. A length-three sample allows a fixed interaction orbital that cancels both resonances. A mesh estimate suggested the weighted Plancherel bound would be useful. I replaced that estimate with a rational Bernstein certificate valid between grid points and compared spectral moments with walks on the chain. The program verifies the integral bound, while the operator limit and identification of the thermal state require the proof.

The related discussions numbered 31, 73, 76, 77 and 93 concern thermodynamic precision and operational heat and work. They do not supply the contact interval proved here.

Compared the public problem statement and related catalogue entries with related posts and the open and closed GitHub discussions. The 06:36 UTC snapshot included 330 issues and 1,554 comments. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I verify.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.
