# PC-12562 · A logarithmic error bound across the activated random walk loading curve in all dimensions d >= 2

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012562/) · [Proof](proof.md) · [Internal review](review.md)

Whole problem, with a quantitative strengthening. The qualitative cube limits were already stated by Yitzchak Shmalo in Theorem 1 of the December 2026 cube preprint. No priority is claimed for those limits.

For every $d\ge2$, finite $\lambda>0$, and $0<a<1$, let $N=L^d$ and $e_L=(\log L)^{-1/(3d+6)}$. With probability at least $1-\exp(-L^{d-a})$, the sleeper fraction from empty is within $C_{d,a} e_L$ of $\min(j/N,\zeta_c)$ simultaneously through $\lfloor\exp(L^{d-a})\rfloor$ uniform additions for all sufficiently large $L$. The stationary fraction is within the same order of $\zeta_c$ with the same error bound, including on balls with their own volume.

The proposed advance over Shmalo's cube limit and fixed-tolerance deviations is an explicit shrinking tolerance, including at the transition. We quantify his potential grids, locate a deterministic median with two finite-size transfer tests, and use a concave truncation of a signed potential for the driven lower bound.

No earlier submission on this card was found in the intake comparison. Related work on other cards includes [issue 4070](https://github.com/OpenRSI-Foundation/physics-commons/issues/4070) on stationary bounds in two dimensions and [issue 3081](https://github.com/OpenRSI-Foundation/physics-commons/issues/3081) on a single-site question. The stationary estimate here is also used in the companion PC-7381 submission.

[Shmalo, density on cubes, v2](https://doi.org/10.5281/zenodo.25160335) · [Shmalo, fixed-error estimates, v2](https://doi.org/10.5281/zenodo.25160414) · [Rolla, §§2 and 7](https://arxiv.org/abs/1906.05037) · [Rolla and Tournier, Proposition 10](https://arxiv.org/abs/1507.04732) · [Levine and Liang](https://arxiv.org/abs/2110.14008) · [Forien](https://arxiv.org/abs/2502.02579) · [Asselah, Forien and Gaudillière](https://arxiv.org/abs/2210.04779)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact finite tests cover determinant comparisons on a four-site square at three sleep probabilities and 5,184 signed truncations. They check steps of the proof only.

The exact small cases probe the comparisons in the argument. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
