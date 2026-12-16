# A continuous certificate for one static aperture

Denis Titov · Independent researcher · PC-90116

**Claim.** In the [problem's scalar propagation model](https://github.com/yuema137/physics-commons-tasks/blob/efb478415d162954a8fbad08c9180fbb94e68978/tasks/broadband-acoustic-lens/MATHEMATICAL-MODEL.md), the fixed [mask](submission/aperture.json) has

$$
5.560060 < J(A) < 5.560103 .
$$

The minimum is over all frequencies from 360 through 440 kHz and all positions in the closed 9 mm by 1 mm scan strip. This exceeds the required 5.484789 even if the denominator in the lower bound is coarsened as described below. The upper bound concerns the same single mask. Global optimization and performance of a fabricated plate lie outside the claim.

## 1. Domain and field

The [main verifier](certificate.py) checks all 46,656 integer rectangles. Each is a product of intervals from two finite lists. On the positive quadrant there are 202 distinct intervals along the first axis and 211 along the second. Different intervals on one list have disjoint interiors, and the verifier checks uniqueness of each pair and reflection in both axes. No rectangle straddles an axis. This proves disjointness of interiors everywhere. The area sum is $B=26873120$. All squared corner radii are at most $B$ by exact comparison, so by convexity the normalized support is inside the unit disk. Write $N=\sqrt B$. The dimensionless map is division by $N$, so area is one and the physical area is $30^2$ square millimeters. Boundary conventions on the edges leave the integral unchanged.

Write $s$ for the source displacement in units of 30 mm, $u$ for the aperture variable in the same units, and $v$ for a uniform point of the unit disk in receiver coordinates. Put $\epsilon=1/12$ and $z=2\pi f\,9/(345\cdot1330)$ with $f$ in Hz. Dividing the Fresnel field by the magnitude scale $1/(2d)$, removing constant phases, and choosing an extra phase $-3z/5$ gives

$$
T=\frac{z}{\pi}\int_{A/N}\mathbb E_v e^{iz\Phi}\,du,\qquad
\Phi=|u|^2-s\cdot u+\tfrac12\epsilon^2|v|^2-\epsilon u\cdot v-\tfrac35.
$$

Here $A/N$ denotes the scaled raw union. The on-axis free response gives $G=|T|^2/D^2$ with $D=\sin(z/1152)/(z/1152)>0$. This normalization is common to every source position. The disk average precedes the squared modulus.

Both reflections of the rectangle list are checked. After averaging over $v$, reflection gives the product of two cosines for the source factor, with four times the positive quadrant weight. Thus it suffices to cover $s_x\in[0,3/20]$, $s_y\in[0,1/60]$ and the entire frequency interval. Here $44<z<55$, and $|\Phi|\le3/4$. Indeed its upper bound is $2/5+|s|+\epsilon+\epsilon^2/2$, and completing the square gives the lower bound $-3/5-(|s|+\epsilon)^2/4$.

## 2. Aperture quadrature

Use tensor Gauss–Legendre order $k$ on each rectangle with raw widths $w,h$ scaled by $1/N$. Call the finite positive quadrature with the **exact** receiver average $T_Q$. In a single aperture coordinate, the phase $z\Phi$ has absolute Taylor coefficients at degrees one and two bounded by 140 and 60. Consequently the modulus of the order $2k$ derivative of the exponential divided by $(2k)!$ is bounded by

$$
 b_{2k}=\sum_{j=0}^k\frac{140^{2k-2j}60^j}{(2k-2j)!\,j!}.
$$

The normalized one-dimensional Gauss remainder follows by Hermite interpolation at the Gauss nodes, integrating the squared monic Legendre polynomial. For a complex error one projects onto its direction before applying the real bound. Telescope the two coordinates, using positivity and unit total mass for normalized integration and quadrature. Since $z/\pi<20$, weighting by the individual normalized areas gives

$$
 |T-T_Q|\le 20 b_{2k}\frac{(k!)^4}{(2k+1)((2k)!)^2}
 \frac{\sum_{\rm rectangles} wh(w^{2k}+h^{2k})}{B^{k+1}} .
$$

At $k=3$ this is less than $4\cdot10^{-6}$. The sum runs over the complete union, implemented as four times the positive quadrant. This error is incurred once, outside the interpolation argument.

## 3. One polynomial on the parameter box

Interpolate $T_Q$ at Chebyshev roots in each variable using respectively $n,m,l=18,18,10$ nodes. Denote this tensor polynomial by $P$. The pure order $n$ derivative in $z$ is bounded by $(20+n)(3/4)^n$ by the product rule. The order $j$ derivative in either source coordinate is bounded by $20\cdot60^j$. These are bounds on the exact finite positive sum for **all** parameters.

On an interval of half-length $h$ the monic node product has norm $2(h/2)^j$. Multiply by the derivative bound divided by $j!$ and use the same projection argument for complex interpolation. The interpolation operator has sup norm at most $2j-1$, since in the discrete cosine formula a unit data vector in sup norm has constant coefficient at most one in modulus and the other coefficients at most two. Telescope the three interpolation operators in order $z,x,y$. Their half-lengths are at most $5,3/40,1/120$. Thus

$$
\|T_Q-P\|_\infty\le
\frac{2(20+n)(15/8)^n}{n!}
+(2n-1)\frac{40(9/4)^m}{m!}
+(2n-1)(2m-1)\frac{40(1/4)^l}{l!}
<10^{-6}.
$$

We use $\delta=5\cdot10^{-6}$ for $|T-P|$. Numerical enclosures of the coefficients are accounted for separately.

## 4. Coefficients with rounding included

At radius $r=|u|$ the disk expectation after removing the aperture and source factors equals

$$
 H=\int_0^1 e^{izt/288}J_0(zr\sqrt t/12)\,dt
 =\sum_{j,m\ge0}\frac{(-z^2r^2/576)^j(iz/288)^m}{(j!)^2m!(1+j+m)}.
$$

Polar integration gives this identity by setting $t=|v|^2$. The two series converge absolutely. Bound the bases by 7 and $1/4$. With $j\le34$ and $m\le28$ the omitted tail is at most

$$
4\frac{7^{35}}{(35!)^2}+\frac{2200}{4^{29}29!}<10^{-35}
$$

by ratios below $1/2$ in the tails, the exponential sum below 2 and the retained first sum below 1100. Add this radius to each component of the computed value.

All nodes, weights, transcendental functions and matrix operations up to conversion are enclosed with Arb/Acb at 175 bits. In each normalized coordinate $t$ with $j$ nodes the collocation matrix has entries $\binom{j-1}{a}t_i^a(1-t_i)^{j-1-a}$. Its inverse converts nodal values to Bernstein controls. The three inversions enclose the unique tensor interpolant by distinctness of the nodes. At scale $S=2^{30}$ the code selects integers and tests against the balls that every component of every scaled control differs by less than two units. The floating midpoint used for selection has no role in this test.

## 5. Continuous lower bound

On each closed subbox the Bernstein basis is nonnegative and sums to one. For each control let $c$ be its scaled integer pair, with certified component error $e$, initially 2. A de Casteljau bisection replaces pairs by their floor averages. One averaging step increases $e$ by at most one. On an axis with $j$ controls charge $j-1$ extra units per subdivision. Ancestral endpoints are also covered by this bound.

Pick an integer direction $(p,q)$ from a central control and set

$$
 v_*=\min_c(p c_1+q c_2)-e(|p|+|q|).
$$

The initial integers have modulus below $2^{43}$ and floor averages preserve this. With $|p|,|q|\le2^{17}$, all signed 64-bit additions and products in the array operations fit, including the two-term dot product. The remaining comparisons use Python integers and rational numbers. If $v_*>0$, the convex hull bound gives $|P|\ge v_*/(S\sqrt{p^2+q^2})$ on the entire box. This is why the complex signs are retained until after interpolation.

Use either $d_*=1$ or the upper bound $1-h^2/6+h^4/120$ for $D$, where $h$ is the left frequency endpoint expressed in $z/1152$ with $\pi$ replaced by 3.14159. This follows by monotonicity of sinc in this range and its alternating series. For a target $b$ in the tests, $d_*\sqrt b<3$. Accept a box only when

$$
 v_*>0,\qquad v_*^2>S^2(p^2+q^2)(b d_*^2+6\delta+\delta^2).
$$

Then $|T|>d_*\sqrt b$ and $G>b$. Otherwise bisect and check both children. Exhausting the stack proves coverage, including all faces. With $d_*=1$ there are 663 terminal boxes for $b=5.555$. With the local bound there are 1,105 for $b=5.56006$. A strict inequality holds for the minimum by compactness.

## 6. Point upper bound and alternate full-domain computation

The [point calculation](point.py) uses both signs of each coordinate directly. It evaluates $f=360000$ Hz and $s=(3/20,1/60)$ with order five quadrature. Set $a=iz/288$. Integrating by parts gives $M_0=(e^a-1)/a$ and $M_j=(e^a-jM_{j-1})/a$ for $M_j=\int_0^1 t^j e^{at}\,dt$. Form the receiver series using $M_j$ instead of the inner sum. Expand $(u_x^2+u_y^2)^j$ by the binomial theorem and sum coordinate moments on the full mask. The tail after degree 25 in squared radius is bounded by $4\cdot7^{26}/(26!)^2<10^{-28}$ since $|M_j|\le1$. Add its amplitude contribution and the order five error from Section 2 before taking power. The result lies strictly between 5.56006 and 5.560103. One position suffices for the upper bound.

The [second full-domain calculation](second.py) uses order four, reversed grids with $16,16,8$ nodes, the same moment recurrence at 640 bits, and a mask matrix between coordinate moment matrices. Its tail after degree 32 is below $2\cdot7^{33}/(33!)^2<10^{-37}$. The two bounds in Sections 2 and 3 now total less than $10^{-4}$. It reuses the integer subdivision routine on the new polynomial, testing $|P|>\sqrt{5.55999}\,d_*$, with 956 terminal boxes. Discard the routine's extra margin. Since $d_*\ge D\ge1-(55/1152)^2/6>0.99$, one gets $|T|/D>2.35796-1/9900$ and $G>5.5594$. This cross-check shares the hull argument. The [recorded checks](checks.txt) give all three runs.

The [proposer's original worker](check_output.txt) validates the geometry and encloses the same minimum more coarsely. Its lower endpoint alone cannot establish the improvement. The proof above therefore requires separate mathematical review.


## 7. Direct comparison with two concurrent designs

Xinglang Zhang and Zhiqing Cui submitted [issue 1700](https://github.com/OpenRSI-Foundation/physics-commons/issues/1700) while this work was under way. Their design already improves the original reference, and their submission also uses interpolation and Bernstein subdivision. For their [pinned file](https://github.com/DelicateNorman/pc-90116/blob/bce8d5dbe545e163cdb0c03c4c6b317f7d8f0359/submission/aperture.json) we reproduced their upper witness at 440 kHz and (4.5, 0.5) mm with our [point calculation](comparison.py), which gives power below 5.556881. This check uses their aperture data, without their proof code. The same argument for the point bound applies with the other rectangle widths and raw area 46656. Thus the new design improves that minimum by **more than 0.003179**. This comparison uses only a single point of their design and our entire box, so it does not require their claimed lower bound or any priority claim for the certificate method.

Qingyun Qian subsequently posted [issue 1712](https://github.com/OpenRSI-Foundation/physics-commons/issues/1712), reporting a minimum in [5.558843, 5.559267]. We also evaluated [Qian's pinned mask](https://github.com/QingyunQian/OpenProblemHunter/blob/bf0e5269b615dd77c7a44bbcb71292b509e9bcb9/problems/PC-090116-scan-aperture/submission/aperture.json) at 360 kHz and (4.5, 0.5) mm. The raw area is 48400. The point computation encloses power at 5.55909321844 with radius below 0.000000000005. Therefore the gain in minimum power exceeds 0.000966 even using the conservative point bound 5.559094. The [comparison program](comparison.py) checks both file digests. It uses the same Section 6 upper-bound argument, with the appropriate areas and integer widths. All comparisons concern these specific files.
