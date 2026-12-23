# PC-7375 · Uniform sleeper density in every interior cube above logarithmic volume for point-source activated random walk

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007375/) · [Proof](proof.md) · [Internal review](review.md)

Whole problem, with an estimate on shrinking windows. Shmalo already states the almost sure weak limit for atomic measures under a cube hypothesis stated in his separate paper. We claim no priority for that limit. Conversion to the requested floor field is included.

For fixed $d\ge2$, $0<\lambda<\infty$, write $R=n^{1/d}$, $\rho=\zeta_c$, $b=(\omega_d\rho)^{-1/d}$ and $\kappa=1/(3d+6)$. For any fixed $A>0$, with probability at least $1-R^{-A}$, every lattice cube of side $m$ inside radius $(b-C(\log R)^{-\kappa})R$ has sleeper fraction within $C_A[\log(2+m^d/\log R)]^{-\kappa}$ of $\rho$. Thus the error tends uniformly to zero when the minimum volume divided by $\log R$ diverges. The floor field converges almost surely against all bounded continuous tests on one event to density $\zeta_a=\rho$ on the ball of volume $1/\rho$.

Instead of listing all arrivals from the beginning, test a final segment at every deterministic jump index. A discounted killed-walk comparison bounds all import counts in one qualifying segment by a polynomial in the cube side. This keeps the counting cost below the available concentration exponent even at logarithmic volumes for fixed tolerance.

No earlier submission on this card was found. Both point-source results build on the stationary estimate in [PC-12562, issue 5253](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253), included as stationary-input.md. We use the companion PC-7374 radius and activity proof, included as shape-input.md. [Issue 3081](https://github.com/OpenRSI-Foundation/physics-commons/issues/3081) concerns a different question about wired marginals under an existence assumption.

[Levine and Silvestri, Conjectures 1 and 2](https://arxiv.org/abs/2306.01698) · [Shmalo, Theorem 2 and Lemmas 9, 11–13](https://doi.org/10.5281/zenodo.25160414) · [Shmalo, cube limit](https://doi.org/10.5281/zenodo.25160335) · [Stationary concentration, pinned version of 5253](https://github.com/DTitovAI/physics-commons-research/blob/e1b124ffec3a896e39c252a8ded274fafcdafd11/pc-12562-shrinking-band/proof.md) · [Local density on the line](https://arxiv.org/abs/2601.07816) · [Logarithmic stationary windows on intervals](https://arxiv.org/abs/2609.31843)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Three-site tests of 19,683 instruction stacks found agreement on all 17,012 cuts satisfying the later-jump condition and counterexamples without it. These tests probe the replay step only. The proof gives the higher-dimensional estimates.

The exact small cases probe the comparisons in the argument. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
