# Quartic resonance in the second iterate of finite-depth water waves

Denis Titov · Independent researcher · [PC-2434](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2434) · Partial result

Two equal inputs satisfy both the second-harmonic resonance condition and vanishing longitudinal curvature at a unique dimensionless tension near 0.196786374625. At this crossing a pair of unequal-input branches splits off. For real Schwartz data in a patch the quadratic Fourier profile grows like $t^{1/4}$ on the output circle but converges in $L^2$. Its exact weighted threshold is $H^{1/4}_\xi$ with norm of order $\sqrt{\log t}$. An explicit singular term subtracted from the limit leaves $H^s_\xi$ regularity for every $s<3/4$.

[Proof and transition formula](proof.md) · [Subtraction estimate](subtraction.md) · [Work log](log.md) · [Technical record](trace.jsonl)

The open problem asks for global well-posedness of the full quasilinear free-boundary system. The result identifies a specific obstruction to a uniform weighted second-order expansion and gives a correction at quadratic order only. Higher interactions and nonlinear energy estimates remain outside the proof.

## Context and comparison

* [Düll](https://arxiv.org/abs/1612.06242) surveys the water-wave problems. [Gui, Lai, Liu, Wei and Yang, introduction](https://arxiv.org/abs/2511.06629) discuss the global Cauchy problem and treat conditional stability in the strong-tension regime.
* [Hsiao and Maspero, Figure 1, equations (1.5)–(1.8) and (2.11)](https://arxiv.org/abs/2510.23456) already plot the two relevant loci for periodic Stokes waves. Their depth and tension parameters correspond to $x$ and $\kappa=\beta x^2$ here. In fact the numerator of their $e_{22}$ is $(D'(1))^2-2D(1)D''(1)$ for $D(n)=(1+\kappa n^2)n\tanh(nx)$, and $D(n)=F(nx)/x$. See [the identity check](identity.py). Their stability regions exclude the resonant set. No priority is claimed for the two loci or a visible crossing.
* [Bernicot and Germain](https://arxiv.org/abs/1310.3659) analyze bilinear interactions with space-time resonances, including infinite-depth waves. [Deng, Ionescu, Pausader and Pusateri, remarks after the main theorem](https://arxiv.org/abs/1601.05685) discuss logarithmic growth on a circle in the infinite-depth problem. [Feola, Montalto and Murgante](https://arxiv.org/abs/2604.20968) study the periodic lifespan problem.
* The requested comparison concerns the finite-depth localized-data collision, its local splitting and **sharp weighted profile estimates including the subtraction**. No exhaustive priority claim is made.

## Reproduction

Use Python 3 with assertions enabled. Run Lean 4.35.0 in a Mathlib environment with the absolute path to the local Lean file if working from a different directory.

~~~sh
python3 check.py
python3 identity.py
lake env lean Algebra.lean
shasum -a 256 -c SHA256SUMS
~~~

[Interval certificate](check.py) uses rational bounds. [Lean](Algebra.lean) verifies only auxiliary algebra and the series sign induction. [Report](lean-report.txt). The [Physics Commons task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) was consulted locally for scope and its registered verifier. The [registered output](check_output.txt) is invalid because the full target would require a Solution.lean. The [submission directory](submission/README.md) documents the gap. Mathematical review of the partial result is requested.
