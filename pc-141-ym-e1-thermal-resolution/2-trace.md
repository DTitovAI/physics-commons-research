# 2. A Wilson trace estimate uniform in the coupling

Take defining SU(2), one link per positive edge, probability Haar measure, and plaquette weight
$$
 k_b(U)=e^{-b A(U)},\qquad A(U)=1-\tfrac12\operatorname{Tr}U=\tfrac12|1-U|^2
$$
using unit quaternions in $\mathbb R^4$, $b>0$. A constant per plaquette cancels under vacuum normalization. Let $V$ count the spatial sites on a three-torus, with all spatial sides at least two. Time one below is the trace of one step. It uses the periodic time-one lattice with loops and repeated boundary edges, one plaquette per site per direction pair. It need not be measured.

**Claim.** With $T$ the vacuum-normalized physical transfer,
$$
 e^{-150 V}(1+b)^{3/2}\log(e+b)
 \le\operatorname{Tr}T
 \le e^{64 V}(1+b)^{3/2}\log(e+b). \tag{4}
$$
In particular the power and the logarithm match at fixed $V$. The constants multiplying $V$ are deliberately coarse. We first prove a two-sided result for any periodic four-dimensional rectangle. The residual factor is important because simply integrating all but a tree of links leaves unconstrained winding variables.

## Transfer and one-link bounds

Write $\alpha(b)=\int k_b(U)\,dU$. The angle from 1 has density $(2/\pi)\sin^2\theta$ on $[0,\pi]$. A ball of geodesic radius $s\le1$ has measure at least $s^3/16$. Taking $s=(1+b)^{-1/2}$ and using $A\le\theta^2/2$ gives the lower bound below. The density of $A$ is $(2/\pi)\sqrt{A(2-A)}$ on $[0,2]$. Comparing with the integral of $\sqrt A e^{-bA}$ and using $\alpha\le1$ gives
$$
 \tfrac1{32}(1+b)^{-3/2}\le\alpha(b)\le3(1+b)^{-3/2}.
$$

On the unrestricted slice let $W$ be multiplication by the spatial weight, $C$ the product of the $3V$ convolutions by $k_b$, and $\Pi$ gauge averaging at all vertices. The unrestricted operator is $S_f=W^{1/2} C W^{1/2}$. Simultaneous gauge changes preserve each kernel, and $W$ is gauge invariant. Integrating the time links of a step inserts $\Pi$, giving $S=\Pi S_f\Pi$ with the nonzero spectrum on the physical space and $Z(t)=\operatorname{Tr} S^t$. This also holds for time one by integrating the gauge-averaged diagonal. See [Yu, section 2](https://raw.githubusercontent.com/hmyuuu/OP/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/PC-141-YM-E1/proof.md) and the [finite kernel construction](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/ba5938d7b70adecfe60c049269c734fa6e3a7fb9/pc-141-ym-e9-ordered-pairings/sections.md). Positive trace class and the diagonal formula also follow by writing the Gaussian convolution as a Gram kernel of unit vectors in the Fourier representation, with a square-integrable feature map. Projection averages these vectors. The strictly positive continuous kernel gives a simple positive largest eigenfunction by the absolute-value Rayleigh argument. Uniqueness makes this vector gauge invariant, so $S$ and $S_f$ have the same norm $\lambda_0$.

The constant row sum of $C$ and $W\le1$ give $\lambda_0\le\alpha(b)^{3V}$. The chord metric is bi-invariant. A spatial plaquette costs at most four times the sum of its four link costs by the triangle and square inequalities. Each spatial link occurs four times. A temporal kernel has $A(xy^{-1})\le2A(x)+2A(y)$. Hence the unrestricted kernel dominates $f(x)f(y)$ **pointwise** for $f=\prod_e k_{10b}(x_e)$. Testing on $f$ gives
$$
             \alpha(20b)^{3V}\le\lambda_0\le\alpha(b)^{3V}. \tag{5}
$$

## Tree reduction at arbitrary side lengths

Let $v$ denote the number of sites of a periodic four-rectangle, and set $l=3(v-1)$. Gauge fix a rooted spanning tree. This leaves $4v-(v-1)=l+4$ Haar variables. The product measure is unchanged by passing successively to the gauge products along the tree and the transformed independent remaining links. Keep the four holonomies $H_i$ based at the origin along the four straight periods. They are single closing links in the following gauge. A further $l$ plaquette variables together with them are independent under product Haar.

Here is the triangular construction, to make the periodic count explicit. In dimension one, fix all but the last link. In dimension $d$, take every non-wrapping link in direction $d$ in the tree, together with the lower-dimensional tree in the base layer. Retain the lower-dimensional coordinates at height zero. For each successive height, replace every horizontal positive link by the mixed plaquette just below it. The two vertical non-wrapping links are fixed and the preceding horizontal link has already been determined. At the wrap keep the vertical closing link at the base origin. Moving outward along the lower-dimensional tree, replace the other closing links by the wrapping plaquettes over the corresponding tree edges. Each replacement is translation and possibly inversion of one Haar variable given the previous ones. The height-one case skips the non-wrapping layer moves. The coordinate axes from the origin have all their non-closing links fixed. This proves the assertion, including lengths one.

Put
$$
 A_0(H)=\sum_{i<j}A([H_i,H_j]),\qquad J(u)=\int_{\mathrm{SU}(2)^4}e^{-u A_0(H)}\,dH .
$$
The rectangle partition function satisfies
$$
 e^{-96v}\big[(1+b)^{-3/2}/16\big]^l J(2vb)
 \ \le Z\le\
 \alpha(b/2)^l J(b/(2v)). \tag{6}
$$
For the upper bound, the commutator of two origin holonomies is the boundary word of the full coordinate sheet opened into a rectangle. It is an ordered product of the plaquettes of that sheet, conjugated to the origin, by successively canceling shared edges. Identifying edges periodically afterwards preserves the identity. The squared chord bound costs at most the sheet area times the sum of the corresponding costs. Each area is at most $v$, and distinct pairs of axes use disjoint plaquette labels. Thus $A_0\le v\sum A_p$. Use half the action on this estimate and half on the $l$ retained plaquettes only.

For the lower bound work in the original tree-fixed links. Use reference links equal to the identity except that every link closing direction $i$ is $H_i$. Only double wraps cost anything and the reference action is at most $v A_0$. Keep the four origin closing links exact and restrict each of the other $l$ links to the geodesic ball of radius $(1+b)^{-1/2}$ around its reference. For each plaquette the new cost is at most twice the reference cost plus $16/(1+b)$, by summing the four chord changes. There are $6v$ plaquettes. This proves (6).

## The four holonomies

For all $u\ge0$,
$$
 2^{-34}\frac{\log(e+u)}{(1+u)^3}
 \ \le J(u)\le\
 2^{15}\frac{\log(e+u)}{(1+u)^3}. \tag{7}
$$
Write $X_i$ for the vector part of the unit quaternion $H_i$. It has uniform angular direction and radial density $4r^2/(\pi\sqrt{1-r^2})$ on $[0,1]$. Direct multiplication gives $A([H_i,H_j])=2|X_i\times X_j|^2$. Order by the largest radius $r=|X_1|$, multiplying the integral by four. With $D=\sum_{i=2}^4 |X_1\times X_i|^2$, one has $2D\le A_0\le10D$. Indeed any other cross product has norm at most $r$ times the sum of the two transverse lengths, by splitting one vector into its axial and transverse parts. Sum the squares over the three remaining pairs.

For each other vector of length $s\le r$, the angular average has the form
$\int_0^1 e^{-c u r^2 s^2(1-t^2)}dt$ with $c=2$ or $10$ in the bounding integrals. With $a=c u r^2s^2$ it lies between $e^{-1}/(1+2a)$ and $\min(1,1/a)$, using $1-t\le1-t^2\le2(1-t)$ and a final interval of length $1/(1+2a)$. Integrating up to radius $r$ gives bounds
$$
 \frac{r^3}{256(1+u r^4)},\qquad \frac{4r^3}{1+u r^4}.
$$
For the upper estimate use $\int_0^r (1-s^2)^{-1/2}ds\le\pi r/2$, once with $s^2\le r^2$ and once after cancellation of $s^2$. For the lower use $s\le r$ in the exponential-average denominator.

It remains to bound
$$
 I(u)=\int_0^1\frac{r^{11}\,dr}{(1+u r^4)^3\sqrt{1-r^2}}
     =\tfrac14\int_0^1 \frac{x^2\,dx}{(1+ux)^3\sqrt{1-\sqrt{x}}}.
$$
We have $2^{-10}\log(e+u)\le(1+u)^3 I(u)\le64\log(e+u)$. For the lower bound keep the trivial $1/12$ and, separately, integrate from $1/(1+u)$ to 1 using $1+ux\le2(1+u)x$. This gives at least $\log(1+u)/32$. For the upper bound on $x\le1/2$, replace the square-root factor in the denominator by $1/2$. Up to $1/(1+u)$ bound the scaled integrand without that factor by $(1+u)^3 x^2$, and above it use $1/x$. On $x\ge1/2$ use $1/x\le2$ and $(1-\sqrt x)^{-1/2}\le\sqrt2(1-x)^{-1/2}$. Together with the three angular integrals and the density of the largest radius this proves (7). The logarithm comes from a range of radii and survives both inequalities.

## Combining the powers

Set $v=V$ in (6) for the time-one rectangle and divide by (5). The power of $1+b$ is $-3l/2-3+9V/2=3/2$. The upper multiplier is at most
$2^{15} 9^{3(V-1)}(2V)^3(32\cdot20^{3/2})^{3V}$,
using $\alpha(b/2)\le9(1+b)^{-3/2}$. The lower multiplier is at least
$e^{-96V}16^{-3(V-1)} 2^{-34}(2V)^{-3}3^{-3V}$.
Taking logarithms and using $\log(2V)\le V$ proves (4). In particular a bound on the one-step normalized trace independent of $b$ at fixed $V$ is impossible.

[Next, a local bound on the first excited level](3-local.md)
