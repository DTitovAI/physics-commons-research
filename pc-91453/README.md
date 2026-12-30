# PC-91453 · Two charged balls cannot regain repulsion through relative permittivity 4 or at gaps of at least 0.588 smaller radii

Denis Titov (DTitovAI) · proposed partial result, for expert review.

[PC-91453 · Can stronger polarization restore repulsion between two like-charged dielectric spheres?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91453) · [Proposal #14231](https://github.com/OpenRSI-Foundation/physics-commons/issues/14231) · [Zhang and Cui, original proof](https://github.com/DelicateNorman/dielectric-force-sign/blob/381bde8cd679f5794ff4c2c6ded83a6b6cfa9d29/proof.pdf)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

Let $a\ge b$ and $1<\epsilon_1<\epsilon_2$. At fixed positive central charges and fixed geometry, $F(\epsilon_1)\le0$ implies $F(\epsilon_2)<0$ whenever $\epsilon_2\le4$, regardless of radius ratio or positive gap. At arbitrary finite permittivities the same conclusion holds if $d-a-b\ge(2^{2/3}-1)b$. The proof also gives a joint criterion in (1).

## Relation to prior work

Zhang and Cui prove decrease of the force for equal radii, for $d\ge2(a+b)$ or for $1/k\ge\sqrt{2a/b}$ with $a\ge b$ and $k=(\epsilon-1)/(\epsilon+1)$. They show a force increase in a repulsive example. I use their multipole equations and compare the logarithmic slopes of the diagonal and cross coefficients. For $a=100,b=1$ the previous material range at small gaps gives $k\le1/\sqrt{200}$, and the new one gives $k\le3/5$.

The general sign question remains open for close, unequal balls at high contrasts outside the stated ranges. Please check the first-return derivative in §4 and the uniform control of arbitrary reflection lengths in §5. No monotonicity of the unscaled positive force is asserted.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3.9+ with its standard library. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

The program checks 969 closed subintervals with outward integer arithmetic and rational comparisons. It bounds three normalized sums by 0.812032, 0.998910 and 0.884226, respectively. The analytic tail bound treats every reflection length above 16 pairs. The catalogue lists expert review and provides no automatic checker.
