# 2. Free boxes without an aspect ratio restriction

Assume the finite test (2) of [part 1](1-test.md). A free-box limit is any weak subsequential limit along axis-parallel rectangular boxes exhausting the lattice with every face receding from the observation region. We prove equality on local observables for **all** these limits. Boundary fields or general irregular domains are outside the assertion.

## An insertion in a slab

Let $O$ be a local observable with $|O|\le1$, supported in a fixed rectangular region of thickness $h$ in a chosen transfer direction. We can average at its incident vertices first, since the measures are gauge invariant. This leaves both its support and the expectation unchanged. Use the same half weights as before and insert the gauge-invariant function in the $h$-step kernel, dividing by $\lambda^h$. Denote the result by $A$. For $h=0$ it is multiplication by the single-slice function. Temporal gauge can be chosen across the whole insertion, placing any periodic seam outside it. The operator preserves the physical space, and on the raw space
$$
 |Af|\le K^h |f|,\qquad \|A\|\le1.
$$
The first statement follows by integrating over the interior layers with positive weights, the second by the top eigenvalue normalization.

Write $l,r$ for distances in edges to the left and right free faces. The transverse directions may be either F or P. The expectation in this geometry is
$$
 E_{l,r}(O)=\frac{\langle K^l u,A K^r u\rangle}{1+B_{l+h+r}} . \tag{8}
$$
The expectation for a periodic transfer direction of length $M>h$ is
$$
 E_M^P(O)=\frac{\operatorname{Tr}_{\rm phys}(A K^{M-h})}{1+R_M}.
$$
Its distance to $\langle\Omega,A\Omega\rangle$ is at most $2R_{M-h}$. For free ends the corresponding error is at most
$$
 \sqrt{B_{2l}}+\sqrt{B_{2r}}+\sqrt{B_{2l}B_{2r}}+B_{l+h+r}.
$$
This follows by expansion around $\Omega$ on both sides. It suffices for boxes with comparable large distances. For badly unbalanced boxes it would use (7) at the shorter distance, which can fail its geometric hypothesis.

## Erasing a single distant end

For $0\le j\le r$, take the modulus **before** passing part of the right evolution to the left. Kernel positivity and the insertion bound give
$$
 \begin{aligned}
 |\langle K^l u,A(K^r u-\Omega)\rangle|
 &\le\langle K^{l+h+r-j}u, |K^j u-\Omega|\rangle\\
 &\le\sqrt{1+B_{2(l+h+r-j)}}\,\sqrt{B_{2j}} .
 \end{aligned} \tag{9}
$$
Also the modulus of the numerator in (8) is at most its denominator. Thus replacing (8) by $\langle K^l u,A\Omega\rangle$ costs at most the right hand side of (9) plus $B_{l+h+r}$. Take $j=\lfloor r/2\rfloor$. If the transverse dimensions are at least $2s$ and at most a fixed multiple of $r$, (7) bounds this total by $C e^{-mr/2}$ for large $r$, uniformly even for $l=0$. The comparison value is the same upon shortening $r$ by one. This gives the same order of error for a one-step trim, with an adjusted constant. The left end works by taking adjoints. No upper bound on the norm of the bare end vector over all sections was used.

## Six face distances

Fix one bounding box of the support, with side lengths $h_i$. In an exhausting free box let $d$ be the least of the six distances from its faces to the matching support faces. Take $d$ sufficiently large. Shorten a longest distance $r$ by one, repeating until all six equal $d$. Each transverse length is between $2d$ and $2r+\max h_i$. The preceding estimate applies at both $r$ and $r-1$ with a fixed multiple. There are at most six steps at each level. The expectation therefore differs from the one with all distances $d$ by $O(e^{-md/2})$. The same comparison between centered distances $d+1$ and $d$ gives summable increments. This proves local convergence and the same error relative to the limit, uniformly over the original aspect ratios and support placements.

Replace the three axes of the centered boxes successively by periodic directions of the same edge lengths $2d+h_i$. For each replacement the two estimates after (8) compare both boundary choices to the very same transverse vacuum, using (7). Hence these periodic limits agree with the free limit. The argument also applies to periodic cubes by starting with free cubes whose six distances are all within a bounded amount of their common half side. This comparison concerns the specified exhaustions and makes no assertion of uniqueness among all Gibbs states.

## Connected correlations

Take first a fixed temporal separation $t\ge1$ and a fixed spatial plaquette $P=\operatorname{ReTr}U_p/N$. Center a growing free box on the support of the pair. In the transfer direction the pair insertion is $P K^t P$. Both one-point functions and the two-point function approach the corresponding finite-section vacuum quantities up to errors tending to zero by (7) and (8). In a section of width at least $2s$ in both directions, put $v=(P-\langle\Omega,P\Omega\rangle)\Omega$. The vacuum covariance is
$$
 \langle v,K^t v\rangle,\qquad
 0\le \langle v,K^t v\rangle\le e^{-mt}\|v\|^2\le e^{-mt}.
$$
The physical character of $v$ is needed here. Passing to the common limit proves this inequality for each integer $t$ with the very same $m$. There is no exchange of a large-$t$ limit with the volume limit.
