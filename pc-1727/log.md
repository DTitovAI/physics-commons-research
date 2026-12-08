# PC-1727 · Research log, 8 December 2026 UTC

At 13:41–13:46 UTC I compared the full statement with the capacity and implementation papers and checked the distinction between initial investment and net resource loss. The one-input free-energy bound alone allowed zero for an X measurement that preserves the Gibbs state. A direct trace-distance comparison of clock energies would require a size restriction. Instead I used a common statistic of the bath and resources with a dimension-independent upper tail after normalization by the signal size.

I used the same-Hamiltonian version as a control for shifting the energy origin. I derived a dual energy choice for the complement and combined a finite-ladder isometry with a polar position decoder. I separated the QFI needed for simulation from net consumption. A later literature pass located Zhang's one-shot analysis with the same type of measurement, which is credited in the proof. The result I propose for review is the asymptotic separation and rate, not the choice of measurement.

The initial finite test used the full signal size instead of the rank of an output filter. A separate test permuted both sides of an identity matrix and so failed to exchange the slots. Both errors in the test code were fixed before the recorded replay. Final checks include coherent states in 48 energy-conserving finite examples, the polar bound for two noncommuting position tests, and 36 spectral QFI comparisons on shifted and averaged finite clocks. These exercise identities in the argument. The uniform and asymptotic steps are analytic.

The 13:41 UTC catalogue and GitHub snapshot included 1,944 PC tasks, 85 numbered tasks, 342 open and closed threads and 1,602 comments. Comparison covered the problem numbers, titles, related terms, and paper identifiers. Some literature checks were at abstract level. This comparison does not establish priority. See [sources](README.md).

Local command from this folder with assertions enabled — `python3 -I verify.py`. [Output](verification.txt) and [replay](trace/replay.jsonl).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and verification. Python and NumPy for finite checks.
