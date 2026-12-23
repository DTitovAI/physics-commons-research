# PC-7374 · A logarithmically shrinking radius error and an interior activity bound for point-source activated random walk

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007374/) · [Proof](proof.md) · [Internal review](review.md)

Whole problem, with a quantitative strengthening. Shmalo already states the qualitative shape with fixed relative errors under a stationary cube hypothesis stated in his separate cube paper. No priority is claimed for the limiting shape or its density.

For every fixed $d\ge2$ and $0<\lambda<\infty$, put $R=n^{1/d}$, $\rho=\zeta_c$, $b=(\omega_d\rho)^{-1/d}$, and $\eta=(\log R)^{-1/(3d+6)}$. Except with probability at most $\exp(-cR\eta)$, the visited set contains the lattice ball of radius $(b-C\eta)R$ and lies in the ball of radius $(b+C\eta)R$. Every inner site sends at least $c\eta^2R^2$ jumps. This gives the proposed constant $\zeta_a=\rho$ with a specified relative error tending to zero.

We vary the comparison density on both sides of the threshold and cancel the point source before averaging. The maximum principle then absorbs local mass errors without taking a square root of the density tolerance. Shmalo's empty-cube estimate separately excludes long thin excursions.

No earlier submission on this card was found. Both point-source results build on the stationary estimate in [PC-12562, issue 5253](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253), included as stationary-input.md. The smoothing argument is related to [PC-7381, issue 5254](https://github.com/OpenRSI-Foundation/physics-commons/issues/5254). This submission supplies the shape input to the separate PC-7375 result and does not use its conclusion.

[Levine and Silvestri, Conjectures 1 and 2](https://arxiv.org/abs/2306.01698) · [Shmalo, Theorem 2 and Lemmas 9, 11–13](https://doi.org/10.5281/zenodo.25160414) · [Shmalo, cube limit](https://doi.org/10.5281/zenodo.25160335) · [Stationary concentration, pinned version of 5253](https://github.com/DTitovAI/physics-commons-research/blob/e1b124ffec3a896e39c252a8ded274fafcdafd11/pc-12562-shrinking-band/proof.md) · [One-dimensional theorem](https://arxiv.org/abs/2406.01731) · [Forien](https://arxiv.org/abs/2502.02579) · [Village model](https://arxiv.org/abs/2605.06887)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact checks cover a 49-site Green system, 196 local extrema, 1,900 rational radial comparisons and three empty-square barriers. The asymptotic conclusion uses the proof.

The exact small cases probe the comparisons in the argument. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
