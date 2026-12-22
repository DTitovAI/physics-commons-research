# Scope and internal checks

## Target

[PC-90610](https://openrsi.foundation/openrsi-physics/commons/p/PC-090610/) asks about a zero eigenvalue at every physical momentum for each fixed nonzero real same-sublattice coupling and every simple real magic parameter. A nontrivial single kernel would count. The exclusion here covers every such coupling at the first magic parameter. The all-angle assertion remains open.

## Attempts to falsify the argument

* Checking one physical momentum at small coupling would leave a discrete candidate set. The proof uses complex independent momenta. The implication is one-way from singularity on the physical plane to singularity of its holomorphic extension. Invertibility at just one complex pair refutes the antecedent.
* Large real reciprocal shifts in one component leave a second low mode at a translated center. Expanding its inverse as a single uniform series would be invalid. The calculation deletes both centers, estimates the compressed inverse using compactness, and uses polynomial residuals only on smooth columns. The strength is fixed before the separation tends to infinity.
* The fourth-order coefficient includes a quadratic correction from solving on the complement. With $\alpha$ near .58566355839 and $c=1$, a finite-matrix diagnostic places this correction near $-.60723$. Omitting it changes the coefficient appreciably. A second calculation bypassed the series and the scalar gauge. It formed both blocks in the original Fourier basis and used a direct Schur complement on disks of radius 12 around the two centers. At $G=15,24,36,54$ both scaled diagonal entries approach the predicted scale near $-1.97$ (see the selected record). These diagnostic floats provide a sign check only.
* A degree-52 trial missed the chosen residual threshold. The final degree-62 calculation includes the residual coefficient one order past the trial and all neighbor sites. A repeat with degree 72 and denominator $10^{36}$ gave the same upper bounds to the printed precision. The deleted inverse estimate includes paths leaving any trial support.
* At $\lambda=0$ the fourth-order obstruction vanishes as it should. For larger magic parameters the two real parts need not have the signs established here. Even if there is only one candidate positive squared strength, excluding it needs further work.

## Source notes

[Becker, Humbert and Zworski, Theorem 3](https://arxiv.org/abs/2208.01620) gives the chiral first-angle interval. [Huang and Stubbs](https://arxiv.org/abs/2608.31147v1) supply the prior exclusion for sufficiently small couplings for the specified profiles and counterexamples for other profiles. The first-angle computation in this submission concerns the exact zero band. A numerical minimum bandwidth or a flat band for another profile would be a different conclusion. The new [many-body proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5241) mentions PC-90610 to distinguish the interacting question. It does not give a nonchiral exclusion.

No all-coupling exclusion at this parameter was found in the papers and public submission texts examined. This is a limited source comparison. The proof and integer checks have been reviewed internally and await expert evaluation.
