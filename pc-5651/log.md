# PC-5651 · Research log, 8 December 2026 UTC

At about 13:50–13:55 UTC I compared native compression and optical gate proposals. Checking an active pair on one input could not distinguish a phase imposed on one path from the required phase on an entire sector. I first considered two indistinguishable photons, then allowed extra product photons and arbitrary terminal patterns. The projection eliminating auxiliary terms and a restriction killing one of the two signal terms in each row give a quantitative error even when the acceptance amplitude tends to zero.

I checked whether the linear-in-d lower bound could be complemented by an all-passive upper construction. A flag photon and a product of elementary heralded signs suffice if all helper outputs are counted. I kept its small success probability separate. The noise comparison was then checked on full Choi matrices. Substituting the mean channel and taking its tensor power fails for shared calibration. The two phase laws give the same one-block map and opposite fidelity comparisons.

The verification computes number amplitudes by permutation sums for 40 passive networks including repeated detections. It checks the nontrivial projected-row restrictions, verifies the nonlinear sign amplitudes over the rationals extended by sqrt(2), evaluates flag circuits at three dimensions, and compares 60 direct Choi calculations to the formulas. The reversal is checked both by rational arithmetic and by averaging two-block Choi matrices. Finite cases do not replace the universal linear-optics argument.

The 13:41 UTC catalogue and GitHub snapshot included 1,944 PC tasks, 85 numbered tasks, 342 open and closed threads and 1,602 comments. Comparison covered the problem numbers, titles, related terms, and paper identifiers. Some literature checks were at abstract level. This comparison does not establish priority. See [sources](README.md).

Local command from this folder with assertions enabled — `python3 -I verify.py`. [Output](verification.txt) and [replay](trace/replay.jsonl).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and verification. Python, rational arithmetic and NumPy for finite checks.
