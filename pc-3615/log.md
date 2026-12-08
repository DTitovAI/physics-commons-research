# PC-3615 research log · 8 December 2026 UTC

I compared the forward extinction rule and the open conventional-matrix question in the tutorial with the delay-based scattering bounds of Han et al. The scalar plane-wave rule is prior work. Here the unshifted full exterior matrix is not required to be bounded in the upper half plane. Instead the matched incident direction defines a causal scalar measurement. A weighted imaginary-frequency resolvent estimate is included because the incident exponential is not uniformly bounded on the scatterer before removing its spatial factor.

I checked the coefficient by integrating exterior Mie channels for two damped spheres on increasing finite frequency intervals. Scattering alone did not exhaust the extinction budget, as expected in lossy media. The numerical checks deliberately omit both tails. I also tested finite angular Gram matrices with imaginary polarization correlations. Applying the real-polarization identity as a full complex diagonal identity could underestimate the response to circular light.

Compared the public problem statement and benchmark with related posts and the open and closed GitHub discussions. The 05:36 UTC snapshot included 325 issues and 1,531 comments. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I verify.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.

## Revision for [issue 330](https://github.com/OpenRSI-Foundation/physics-commons/issues/330#issuecomment-7510545425) · 8 December 2026

Checked both multipole identities in the NASA-hosted book and the scalar f-sum in the authors' copy of Yang et al. The two factors in the conversion are minus four from the Hermitian part and minus two pi over k squared from the orientation average. The revised Section 4 separates this scalar consequence from the tensor and weighted results, and gives the simultaneous column and trace hypotheses needed for transfer. The result and scope text now credit the prior scalar argument. Added finite passivity and normalization checks and reran the sphere and angular tests. Numerical checks support conventions only.
