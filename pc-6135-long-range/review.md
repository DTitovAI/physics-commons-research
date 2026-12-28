# Internal attempts to falsify the estimates

This is a mathematical self-check. It is not an external assessment.

## Could the long-range sign be wrong?

The attraction is negative. Adding $cR$ to the short comparison $M_a-c(W+R)$ restores exactly $M_a-cW$. Its diagonal correction is $-cN R(0)/2$. On the lattice this is exactly the bulk change, by periodization. For a one-point configuration the positive integral in (3) cancels that diagonal identically. A multiplier equal to a positive constant at zero would **not** work. It would give a density-dependent term in the relaxed lattice equation. The multiplier here has zero value at zero even when $s=3$.

## Could a fracture or a hole invalidate the chart?

A finite set can have a very long triangulation edge across a void. A count of endpoints alone would fail if this edge could cross an otherwise clean patch. A short fan blocks it. From a clean center each step across a face uses a previously reached unmarked endpoint. Every edge at this endpoint in the triangulation is short, so the next face stays within one edge length of the segment. The hull requires marks. A defect enclosed by a much longer circuit causes no obstruction inside the clean physical disk. The radial inverse argument is local and does not infer global injectivity from a positive Jacobian.

## Counting check and curved paths

For any symmetric matrix $T$, summing $z^T Tz$ over one sixfold orbit gives $3|z|^2\operatorname{tr}T$. The sum on the three undirected unit directions is $3\operatorname{tr}T/2$. Thus after the ordered-pair half factor the response per unit direction of one orbit is $|z|^2$. The derivative of half the orbit energy in squared spacing gives $3|z|^2$ before dividing among edges, in agreement with §6. In a non-affine sample the missing term in the linear identity is exactly the variance, which need not vanish. [check.py](check.py) traverses line intersections with the three families of integer grid lines in oblique coordinates. It recomputes that variance from **pairs** of affine velocities in rational arithmetic. It detects the error made by dropping the variance for every tested directed segment. The general argument still needs the estimates in `5–6.

## Disk coefficient by a second calculation

For a disk of radius $R$ the area lost at displacement $t$ has derivative $\sqrt{4R^2-t^2}$ up to $2R$, zero beyond. Integrating by parts in polar coordinates gives the exact expression
$$
 \mathcal P_W(B_R)=\frac{2\pi}{s-2}\int_0^{2R}
 \sqrt{4R^2-t^2}\,(1+t^2)^{1-s/2}\,dt .
$$
At $s=3$ replacing the square root by $2R$ costs $O(R)$ by rationalizing the difference. The result is $4\pi R\,\operatorname{arsinh}(2R)+O(R)$. For $2<s<3$, scaling by $R$ gives the same coefficient as in (11), namely
$2\pi\,2^{3-s}\operatorname{B}((3-s)/2,3/2)/(s-2)$.
The discrete pair energy contains another factor $1/2$ because the missing bonds are computed against a per-particle reference with half weight. In terms of $N$ the endpoint coefficient of $\sqrt N\log N$ is $c\sqrt\pi\,\rho^{3/2}$.

## Scope checks

A local weak limit after translation cannot be inferred just from the value of the bulk energy. The quantitative estimate (9) forces almost all particles to lie in arbitrarily large regular patches with vanishing local strain. Coverage in the opposite direction excludes additional atoms in the limiting measure. Conversely a perfect lattice restricted to a growing disk tests the asserted upper bound. Sharpness uses (12), including its exterior estimate and the order of limits in §9. At $s=2$ integrability fails, and for $s>3$ the boundary-order error in (10) could be leading. Neither extension is claimed.

The explicit range of tail strengths is extremely small. The theorem does not give a fit to a material, a finite-size visibility threshold, crystallization of a fixed whole cluster without defects or a result for general pair potentials. In particular, the exact denominator in (1) is a property of the test functions and the strength may be chosen in advance by the appendix.
