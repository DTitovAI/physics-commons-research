# PC-7381 · A shrinking total variation window for activated random walk on balls and a test for prescribed schedules

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007381/) · [Proof](proof.md) · [Internal review](review.md)

Whole problem, with a quantitative window bound. Shmalo already states the fixed-tolerance ball cutoff assuming a cube limit stated in his separate cube preprint. No priority is claimed for the center or the qualitative limit.

For every $d\ge2$ and finite $\lambda>0$, the stationary fraction on lattice balls converges to $\zeta_c$ and for each fixed $0<\varepsilon<1$ the worst-case total variation mixing time is $\zeta_c N+O(N(\log R)^{-1/(3d+6)})$, with $N$ the ball volume. For independent, possibly nonidentical or deterministic additions the corresponding early and late tests use the minimum ratio of the mean input Green potential to the Green potential of one particle per site.

The proposed advance over the earlier fixed-tolerance results is a shrinking band with explicit tail bounds and a schedule criterion. We control the effect of extending a killed walk freely after exit and test the resulting Green weights down to the outermost layer.

No earlier submission on this card was found in the intake comparison. Related work on other cards includes [issue 4070](https://github.com/OpenRSI-Foundation/physics-commons/issues/4070) on stationary bounds in two dimensions and [issue 3081](https://github.com/OpenRSI-Foundation/physics-commons/issues/3081) on a single-site question. This proof uses the quantitative stationary estimate from the companion PC-12562 work. The identical companion proof is included as stationary-input.md.

[Shmalo, conditional ball cutoff, v3](https://doi.org/10.5281/zenodo.25163932) · [Shmalo, arbitrary common driving law](https://doi.org/10.5281/zenodo.25498339) · [Hoffman, Johnson, Junge and Meisel](https://arxiv.org/abs/2501.17938) · [Shmalo, density on cubes, v2](https://doi.org/10.5281/zenodo.25160335) · [Shmalo, fixed-error estimates, v2](https://doi.org/10.5281/zenodo.25160414) · [Rolla, §§2 and 7](https://arxiv.org/abs/1906.05037) · [Rolla and Tournier, Proposition 10](https://arxiv.org/abs/1507.04732) · [Levine and Liang](https://arxiv.org/abs/2110.14008) · [Forien](https://arxiv.org/abs/2502.02579) · [Asselah, Forien and Gaudillière](https://arxiv.org/abs/2210.04779)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The exact five-site tests cover the killed Green inverse, stationarity, 320 commutation tests and 625 clipped product comparisons. The asymptotic claim rests on the proof.

The exact small cases probe the comparisons in the argument. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
