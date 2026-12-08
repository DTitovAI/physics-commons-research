# PC-3407 · Research log, 8 December 2026 UTC

I checked p. 40 of the review and compared the task with the uncontrolled trajectory, classical filtering and thermal qubit literature. I used state feedback and a matched observer separately. The same-record estimate alone leaves a gap for mixing of physical laws. The proof includes two ways to control that gap. The first, based on relative entropy, loses uniformity for strong measurement. The second uses the affine instrument and a preceding block of mean evolution.

The qubit checks include positive and zero cooling gain, unequal rates, and populations approaching both poles. For $a=b=1,K=4$ numerical integration after the log-odds change gave 0.300822465 at strength 1 and 0.199134151 at 100. Separate quadrature agreed at the reported precision. Projection tests include 600 contact and congruence checks in dimensions 2, 3, 4 and 7. A discrete record tree checks trace identities through eight steps for three measurement strengths. The final tests compare two grids for all five parameter sets at nine strengths, three quadrature grids for mean exit times and three jump-chain grids for Laplace transforms. The latter approximate the diffusion and do not certify the analytic inequalities.

I revised the observer coherence estimate to account for the integrated innovation drift, then added the uniform convolution estimate (15). Threshold crossings are retained even when followed by a return. Related GitHub threads [276](https://github.com/OpenRSI-Foundation/physics-commons/issues/276) and [326](https://github.com/OpenRSI-Foundation/physics-commons/issues/326) concern conditional factorization and time discretization. The question here concerns continuous-time stationary laws and mixing under persistent disturbance.

The 12:02 UTC catalogue and GitHub snapshot included 1,944 PC tasks, 85 numbered tasks, 338 open and closed threads and 1,596 comments. Comparison covered the problem numbers, titles, related terms, and paper identifiers. Some literature checks were at abstract level. This comparison does not establish priority. See [sources](README.md).

Local command from this folder with assertions enabled — `python3 -I verify.py`. [Output](verification.txt) and [replay](trace/replay.jsonl).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, writing and tests. Python, NumPy and a separate JavaScript quadrature check.
