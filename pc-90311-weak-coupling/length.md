# Counting isolated physical roots of a binary pair with multiplicity

This supporting lemma uses H. C. Jung's [collinear lens paper](https://doi.org/10.5281/zenodo.25340120), especially Lemmas 3, 6 and 7 and the ordering analysis of §3. We spell out the extra local multiplicity argument. The distinction matters at a singular limiting image.

Let $f=U/D$ be a sum of two fractions with positive residues at distinct real poles $a_1,a_2$, with $D(t)=(t-a_1)(t-a_2)$. Let $g$ be the analogous sum at $b_1,b_2$ with residues $p,q$. For $d>1$ use
$$
 z-y=f(w),\quad w-v=f(z),\quad dy-z=g(v),\quad dv-w=g(y).
$$
A physical root has $w=\bar z,\ v=\bar y$. Its length is the local holomorphic intersection multiplicity in the four independent complex coordinates. The equations defining $y,v$ can be eliminated without changing it. At a physical root, length one is equivalent to a nonsingular real lens Jacobian, since the two remaining rows are the complexification of the real and imaginary parts up to an invertible linear change.

**Lemma.** The sum of the lengths of isolated physical roots is at most 31. With four mutually distinct poles all pole-free roots of the doubled system are isolated.

First take four mutually distinct poles. A cleared pair after elimination is $G(z,w),G(w,z)$ with
$$
 J_i=(w-b_i)D(z)-U(z),\qquad
 G=(zD(w)-dU(w)/(d-1))J_1J_2
       -D(w)D(z)(pJ_2+qJ_1)/(d-1).
$$
At pole-free points clearing only multiplies equations by units. This is the construction in Jung §3 with distance ratio $1-1/d$, primary reduced deflection $df/(d-1)$ and secondary reduced deflection $g/(d-1)$. Jung's nonzero resultant rules out common components projecting dominantly to $z$. By symmetry it rules out those projecting dominantly to $w$ as well. Neither line at infinity is common by the leading terms below.

Here are the details of the length count, also related to the algebra in [Zhang and Cui](https://github.com/DelicateNorman/collinear-lens-path/blob/f51820809d0120d351cf8115c835d8c78a1fa6d9/algebra.md). On the product of two projective lines the bidegrees $(5,4),(4,5)$ give total intersection number $5^2+4^2=41$. At $z=\infty$ the leading coefficients are $D(w)(w-b_1)(w-b_2)$ and $wD(w)^2$. Both vanish at each $w=a_j$. In the second equation the coefficient of $z^3$ is divisible by $D(w)$ by direct expansion. Thus the second row has no constant or linear term in $(1/z,w-a_j)$, giving length at least two at each such point. Exchanging $z,w$ accounts for at least four more units at different points, leaving at most 33 in the affine chart.

For generic real pole data Jung's ghost argument in §3 supplies at least two pole-free real off-diagonal solutions related by exchange. We use the solutions on the indicated branches there, where either the two first coordinates $z,w$ occupy different first-plane intervals or the second coordinates $y,v$ occupy different second-plane intervals. This is the separation criterion just before Lemma 6. These points are not physical. Subtracting at least two units gives 31.

For other data choose any finite list of isolated physical roots and pairwise disjoint small complex neighborhoods avoiding poles, with boundaries free of zeros. They miss real off-diagonal points of the above separated type, even after sufficiently small pole perturbations. Indeed a nonreal physical point misses the real locus, and at a real physical point the two copies agree strictly inside their respective intervals. Perturb to generic real data. Conservation of local holomorphic degree retains the full sum of the original lengths in these neighborhoods, including roots that cease to be physical. The same two ghost units are outside them. This proves the lemma without assuming that singular roots persist as real images.

**Extension for a nonreal target.** If $dy-z=g(v)+\rho,\ dv-w=g(y)+\bar\rho$ for $\rho\notin\mathbb R$, the bound needed here is 33. Indeed the defining calculation replaces the leading $zD(w)$ in the first factor by $(z-\rho/(d-1))D(w)$ and uses the conjugate parameter in the exchanged equation. Both length losses at each pair of points at infinity still apply. There is no pole-free common curve. On its smooth projective model each of the four coordinate functions would have the same positive degree, since
$$
 2\deg w\le\deg z+\deg y,\quad 2\deg v\le\deg z+\deg y,\quad
 2\deg z\le\deg w+\deg v,\quad 2\deg y\le\deg w+\deg v.
$$
Their sum is equality. Consequently $y,z$ have no common poles, since a common pole would force a strict inequality for the degree of a difference. At a pole of $y$, both $w,v$ tend to real poles by $f(w)=z-y,\ g(v)=dy-z-\rho$. But $dv-w\to\bar\rho$, which is nonreal. Clearing cannot supply an extra common curve. On a primary pole one of the equations restricts to a nonzero multiple of a product of two nonzero polynomials $J_i$ in the other coordinate. Away from primary poles, vanishing of just one $J_i$ makes $G$ nonzero, and the two cannot vanish together. This proves the extension, including coincident poles between planes. For real $\rho$ the translation of all coordinates and both pole lists by $-\rho/(d-1)$ reduces to the original lemma.
