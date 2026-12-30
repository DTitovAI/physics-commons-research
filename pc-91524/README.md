# PC-91524 · Intrinsic moment inequalities for both shear endpoints and the exact cubic Voigt endpoint

Denis Titov (DTitovAI) · proposed full solution, for expert review.

[PC-91524 · What are the sharp shear bounds at fixed bulk modulus for isotropic polycrystals in three dimensions?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91524) · [Proposal #15288](https://github.com/OpenRSI-Foundation/physics-commons/issues/15288) · [Milton](https://arxiv.org/abs/2008.03394v1) · [Bogdan, v3](https://arxiv.org/abs/2611.29402v3) · [Kern](https://arxiv.org/abs/2612.35862v1)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

For every positive definite crystal and every prescribed $a=3\kappa$ in the closed Hill interval, (1)–(2) give the lower and upper cuts of the attainable shear section. The test for a closed shear interval $J$ is $\forall k\ge1\ \exists N\ge2:\ W_N(J)<1/k$. The numbers are finite algebraic expressions in the data, computed by quaternion, Fourier and ball moments in (5)–(7). Conditional moments recover periodic textures with a bound on the error of the whole tensor.

For cubic eigenvalues $a,x,y$ with multiplicities $1,2,3$, the upper shear is exactly $(2x+3y)/10$. Small rotation mixtures attain it in closure. Inequality (10) strictly improves the lower trace estimate when $x\ne y$. For a scalar deviatoric block with hydrostatic coupling, (11) gives a finite enclosure and a sharp common weak-coupling correction at both endpoints.

## Relation to prior work

Bogdan's Proposition 13 gives interval geometry via support values. I use the Hill interval and lamination closure from that application. My test instead evaluates a joint strain and stress defect with fixed monomial tables. It has no effective-tensor or texture optimization as input. I found no earlier matching solution submission for this card.

The claim uses the intrinsic-inequalities option in the statement. The general answer involves infinitely many tests. There is no certified Fourier cutoff for a requested numerical precision. The finite cubic construction is also used for the composite seed in the companion PC-91062 argument. These are different material classes. Neither argument requires isotropic intermediate cells.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3.10+ and NumPy. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

The check covers the public trace benchmark, the coupled example, a rational Gram calculation on the nine-dimensional harmonic space, reduced moment tests and 1,360 full matrix lamination steps. It does not run the large hierarchy or verify its limiting arguments. The catalogue lists expert review and provides no automatic checker.
