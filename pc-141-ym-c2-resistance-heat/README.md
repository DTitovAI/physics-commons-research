# YM-C2 · Static force and joint heat law in three dimensions

**Partial result for [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/), [YM-C2](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C2/).** The original area-law question remains open.

In the three-dimensional isotropic $SU(2)$ Wilson model write $\beta=2b$ for the coefficient on the half trace and $K=\lfloor\beta^{1/40}\rfloor$. In the window $1\le R\le\sqrt K$, all integer times $T\ge1$, the mean fundamental rectangle has upper bound in modulus $\exp[-(a_R-C/K)T/\beta]$ in every Gibbs law. Here $a_R$ is three halves the resistance at separation $R$ on the unit planar square network.

Translation-invariant Gibbs laws also have a matching lower bound with prefactor $1-C/K$ and rate $(a_R+C/K)/\beta$. Such laws occur among translated free-box limits. The straight-line static potential has a one-step force asymptotic $3/(2\pi\beta R)$ as $R$ grows with $R+1\le\sqrt K$. The proof gives the additive constant in the logarithmic energy.

For the same stationary class, a finite family of long loops sharing a temporal side has a joint heat law with planar resistance covariance. The convergence given the aligned past is in expected total variation at times at least a positive constant times $\beta/\log\beta$. At fixed transverse sites there is a process limit on the time scale $\beta$.

The widths grow slowly with $\beta$. This does not improve the largest widths in earlier logarithmic perimeter bounds. Nothing here gives linear growth of the energy in the separation at fixed coupling, a fixed-coupling area law or the mass gap.

* [Proof and comparisons](proof.md) · §1 gives precise quantifiers. Section 3 uses a conditional cube estimate from #4731. Sections 4–7 use the stationary cuts of #10540.
* [Internal checks](review.md) · [Python 3.9+](check.py) · [output](checks.txt). Run `python3 -I -B check.py` in this directory without additional packages.
* [Work log](log.md) · [selected technical events](trace.jsonl) · [checksums](SHA256SUMS).

No external checker result is claimed.
