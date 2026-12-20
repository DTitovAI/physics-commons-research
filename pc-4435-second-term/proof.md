# A second term for hypersingular Riesz minima in every sphere dimension

Denis Titov · Independent researcher · [PC-4435](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4435)

## 1. Result and conventions

Let $d\ge2$, $s=d+\alpha$, $0<\alpha<4/5$. Put $A_j=|S^j|$ for unit spheres, $N=A_d L^d$, and let $E_s(N)$ be the minimum **ordered** pair sum of inverse $s$-powers of chordal distances on the unit sphere. Define
$$
 e=\min\{(4/5-\alpha)/2,\ \alpha(1-\alpha)/80\}>0.
$$
I obtain
$$
 \boxed{E_s(N)=N L^s C_{s,d}+N^2 V_s+O_{d,s}(N^2 L^{-e})}. \tag{1}
$$
Here $V_s$ is the meromorphic continuation of the mean continuous unit-sphere energy, and $C_{s,d}$ is the leading constant in the question. In particular the remainder divided by $N^2$ after subtracting the leading term tends to $V_s$.

The proof uses no crystallization hypothesis. The identification of the leading constant in dimensions 2, 8 and 24 uses additional results in §10. Dimension 4 is included in (1) with its thermodynamic constant, whose identification with the normalized $D_4$ value remains outside this proof. Other exponents, including the endpoint $\alpha=4/5$, are outside (1).

The argument compares energies per unit volume at density one. Two boundary terms, the pairs lost on cutting a cube and the pairs gained on repeating it, are each large. Their *continuum* parts cancel in flat space. A box-count variance bound controls the residuals. A local energy comparison improves that very variance bound, with a finite number of steps for each fixed exponent. A separate exchange of spherical caps fixes the total number of points.

## 2. Microscopic setup and the continuum term

Work on $M=S_L^d$, radius $L$, area measure $\lambda$, total mass $N$. Write $H_L=E_s(N)/(NL^s)$. On flat space let $C$ be the infimum of the ordered energy per point among density-one periodic configurations with cubic period, including interactions with all nontrivial images. A cube of volume $m$, $m$ any positive integer, contains $m$ points. Thus $0<C<\infty$: use the cubic lattice above, and below, repeat into a large box and partition into cubes of a fixed side with volume greater than 2. Counting ordered pairs in each cube by Cauchy–Schwarz gives a positive lower bound independent of the period after letting the box grow. Dropping boundary interactions can only lower the count. The periodic energy per point equals the limit of the box averages by summability for each fixed pattern.

For every $\delta>0$ take a pattern within $\delta$ of $C$, minimizing for its given period. Compactness modulo periods and divergence at collisions give such a minimum. Its separation, including images, is at least a constant $c>0$ independent of the period. Indeed, when relocating one point and all its copies, exclude fixed small balls about the other periodic sites. These cover less than half the volume per period. The mean interaction on the remaining region is bounded by twice the integral of $|z|^{-s}$ outside that small ball times the density bound one. The interaction with its own images is fixed and the period is at least one. Minimality gives the bound for every point. The same relocation on $M$ gives uniform separation for spherical minimizers, since chord balls have area at most a constant times radius to power $d$. Decrease $c$ as necessary. Thus counts in any ball of radius $r\ge1$ are $O(r^d)$ by packing. All implicit constants may depend on $d,s$.

Randomize the periodic pattern by a uniform phase in a period followed by a uniform rotation. Randomize the spherical minimum by a Haar rotation. Write $\mu$ for the resulting counting measure in either space, of mean $\lambda$ (Lebesgue measure in the flat case). Expected ordered energy with first point in any region equals its volume times the energy per point, by invariance. All boundaries below can be assigned measurably. Null boundaries have zero expected count.

Choose a nonnegative smooth radial function $f$ zero near zero and equal to $r^{-s}$ from a fixed radius $c_0<\min(c/10,1/10)$ onward. It agrees with the true kernel on separated configurations and vanishes on the diagonal. Write
$$
 I_0=\int_{\mathbb R^d} f(|u|)\,du,\quad
 I_L=\int_M f(|x-y|)\,d\lambda(y),\quad D_L=I_L-I_0 .
$$
These are independent of the base point. Chord polar coordinates give
$$
 D_L=A_{d-1}\int_0^\infty f(r)r^{d-1}
 \left[{\bf1}_{r<2L}(1-r^2/(4L^2))^{(d-2)/2}-1\right]\,dr, \tag{2}
$$
where the first term vanishes past $2L$. Replacing $f$ by $r^{-s}$ in this difference costs $O(L^{-2})$ because $\alpha<2$. Scaling $r=Lu$ and subtracting the constant density at zero yields
$$
 D_L=A_d V_s L^{-\alpha}+O(L^{-2}),\qquad
 A_d V_s=A_{d-1} 2^{d-1-s}
 \frac{\Gamma((d-s)/2)\Gamma(d/2)}{\Gamma(d-s/2)} .
$$
Indeed below $d$ the integral on $[0,2]$ without subtraction is the beta integral. Subtracting 1 inside the brackets on $[0,2]$ and adding $2^{d-s}/(d-s)$ continues it to $s<d+2$, $s\ne d$. Above $d$ the added term is exactly the negative integral from 2 to infinity. The sign is negative. It suffices to prove $H_L=C+D_L+O(L^{-\alpha-e})$, which also identifies the leading constant by the limit itself.

## 3. Geometry and choices of scales

Set
$$
 B=L^{4/5},\quad q=5(\alpha+e)/4,\quad \tau=\alpha/40 .
$$
Thus $B^{-q}=L^{-\alpha-e}$, $q<\min(1,2\alpha)$ and $q<\alpha+1/2$. In what follows $1\le b\le B$.

Use volume coordinates about any pole, with an orthonormal tangent frame:
$$
 \Phi(u)=(L\sin\theta\,u/|u|,\ L\cos\theta),\qquad
 d\int_0^\theta \sin^{d-1}v\,dv=(|u|/L)^d .
$$
They preserve volume exactly by polar coordinates. On balls of radius any fixed multiple of $b$ for large $L$ they are bi-Lipschitz for chords with distortion $1+O(\varepsilon)$, $\varepsilon=(b/L)^2\le b^{-1/2}$. In the first $d$ coordinates the derivative differs from the identity by $O(\varepsilon)$ and the second derivative is $O(b/L^2)$. In the last coordinate the bounds are $O(b/L)$ and $O(1/L)$. These estimates follow by writing $\theta=z(1+O(z^2))$, $z=|u|/L$, with the factor analytic in $z^2$ by the inverse function theorem. For the induced metric $g(u)$ this gives
$$
 \det g=1,\quad g=I+O(\varepsilon),\quad
 {\rm tr}(g-I)=O(\varepsilon^2).
$$
For $v=u+w$, $|w|\lesssim b$, Taylor's formula in these components gives
$$
 |\Phi(v)-\Phi(u)|^2=w^Tg(u)w+O(\varepsilon |w|^3/b). \tag{3}
$$

Tile $M$ by geodesic Voronoi regions of a maximal geodesically $B$-separated set. Each tile contains a ball of radius $B/2$, lies in a ball of radius $B$, and has only boundedly many neighboring sites by packing. Each face is on a great sphere. Its $r$-neighborhood within a ball of radius $O(B)$ has volume $O(B^{d-1}r)$ for $r\le B$ by normal coordinates to the great sphere. The preimage $\Omega$ of a tile in its own chart therefore has both inner and outer boundary strips of that order. The same bounds apply at size $b$ to a centered coordinate cube of side $b$. We refer to either type of flat region as a patch of size $b$ when using just these volume, diameter and strip estimates. A strip of width comparable to $b$ costs the full volume. Throughout, powers of $L$ in upper bounds are uniform for large $L$ with $d$ and $s$ fixed. The aperture and size of chart extensions are fixed multiples of $b$, which can depend on $d$.

## 4. A discrepancy estimate on one side of a pair

Say that $V(\gamma)$ holds, $0\le\gamma\le q$, if every cube $Q$ of side $1\le u\le B$ has
$$
 \mathbb E|\mu(Q)-u^d|^2\le C_\gamma u^{2d-\gamma}. \tag{4}
$$
On $M$ this means the image of a cube centered at the origin of any such volume chart with arbitrary frame. $V(0)$ follows from packing. The bound is uniform in $L$ and in the approximating pattern with the chosen accuracy below.

It also holds for subcubes of side $u$ in the chart of a larger patch of size $b\le B$, with another constant. Recenter at the image of the subcube center. The transition map on the subcube is within $O(u(b/L)^2)$ of a rigid motion: its derivative at the center is orthogonal up to $O((b/L)^2)$ by the metric estimates, and second derivatives of the transition are $O(b/L^2)$ by the component estimates in §3. For the latter bound, the old normal makes angle $O(b/L)$ with the new normal, so projecting the normal second derivative gains this factor. Inverting the horizontal coordinate map has the same derivative bounds. Thus the symmetric difference is inside an enlarged face strip of volume $O(u^d (b/L)^2)$, by the same near-identity estimate on a surrounding box and its inverse. Packing bounds its count by $O(u^d((b/L)^2+1/u))=O(u^{d-\gamma/2})$. This proves the assertion by the triangle inequality in $L^2$.

Pull measures back to flat coordinates and put $\eta=\mu-\lambda$. For a cube $Q$ of side $u$, the random variable
$$
 Z_Q=\sup_{|h|\le1,\ {\rm Lip}(h)\le 1/u}
 \left|\int_Q h\,d\eta\right|
 \quad\text{satisfies}\quad
 \|Z_Q\|_2\lesssim u^{d-\gamma/2}. \tag{5}
$$
Indeed use successive dyadic constant approximations down to side in $[1,2)$. Each difference on subcubes of side $v$ has size $O(v/u)$, so the bound before taking the supremum is a sum of absolute count discrepancies with these deterministic weights, starting with the whole cube. By (4) and Minkowski, the contribution at $v$ is $O(u^{d-1}v^{1-\gamma/2})$. This sums geometrically. The last within-cell variation costs $O(u^{d-1})$ by packing. Fixed multiples in the Lipschitz and size bounds just change constants.

We will need (5) summed on the intersection of a patch $\Omega$ with an inner boundary strip of thickness $O(r)$, $1\le r\le b$. Take a grid with side comparable to $r$ and retain all boxes meeting that strip and the patch. On each box use (5) with the integral restricted to $\Omega$. The sum of the resulting norms is at most
$$
 C b^{d-1}r^{1-\gamma/2}. \tag{6}
$$
There are $O((b/r)^{d-1})$ first boxes. For cut boxes, subdivide only those meeting the boundary. At side $v\le r$ there are $O((b/v)^{d-1})$ children of such boxes by the strip estimate. Apply (5) to wholly internal boxes and packing to the last cut boxes at unit scale. This gives (6) by the same geometric sum. The strip here only selects boxes, with no extra sharp cutoff inside a box. For $r=b$ this argument covers the whole patch, including the count test $h=1$.

### Tail comparison

Consider the following two ordered sums, with kernel $f$.
* Missing interactions have first point in the patch and second outside it, in the original flat space or on $M$.
* Image interactions, for a cube of side $b$, have first point in the flat cube and second in all its nontrivial translates by $(b+1)\mathbb Z^d$, copying the very same sample in coordinates.

In either sum one may replace both measures by volume in expectation at a cost per patch volume
$$
 O(b^{-p})\quad\text{for any }p<\min(1,\alpha+\gamma/2). \tag{7}
$$
Here is the detailed estimate. Split $f$ by a smooth dyadic partition into ranges $r\ge1$, with the first range including all smaller distances. Each term has size $O(r^{-s})$, Lipschitz bound $O(r^{-s-1})$ and support within radius $O(r)$. For $r\le b$, the first point lies in the strip used in (6), since the second lies outside. In each selected box integrate the first variable against $\eta$. For any fixed second location the absolute error is at most a constant times $r^{-s}$ times the restricted supremum from (5). In the sphere chart the Lipschitz bound follows from §3. All possible second points for that box lie in a ball of radius $O(r)$, with deterministic count $O(r^d)$ by packing, also for the copied sample because of the gap. Hence the expectation of the absolute error divided by volume is
$$
 O\left(b^{-1}r^{1-\alpha-\gamma/2}\right).
$$
For $r>b$ use the whole patch version of (6) and obtain $O(b^{-\gamma/2}r^{-\alpha})$. After the first measure has been replaced, the second can be averaged exactly by its first moment, including for the images. No independence between the two variables is needed. The dyadic sums prove (7), absorbing a possible logarithm by the strict inequality.

For the continuum image sum per cube volume, one may further fill the gaps of width one at cost $O(b^{-1})$. In the periodic tiling by cubes of side $b+1$, the unfilled set lies in strips of width one along grid planes. For $1\le r\le b$ its volume within distance $O(r)$ of the original cube is $O(b^{d-1})$. At larger $r$ it is $O(r^d/b)$. For each such missing second location, the first-variable volume is at most $C\min(r^d,b^d)$. Multiplication by $r^{-s}$ and dyadic summation give the asserted bound. Thus the continuum image sum may be replaced by the flat continuum missing sum. Here the comparison is to the entire complement of the original cube, including the collar between that cube and its period box.

## 5. Cost of changing the internal distances

Two directions of transfer are used: a spherical sample flattened on a chart cube, and a flat sample mapped to a spherical tile. In each, expected internal energy per volume changes by at most
$$
 C(\varepsilon^2+\varepsilon b^{-\alpha})\lesssim b^{-q}. \tag{8}
$$
This holds for either randomized separated sample in its original geometry, and also for the corresponding continuum pair integrals of $f$.

For a flat displacement of length $r$, (3) gives the first variation
$$
 \tfrac12 r f'(r)\,\omega^T(g(u)-I)\omega,\qquad \omega=w/r,
$$
with error $O(r^{-s}(\varepsilon^2+\varepsilon r/b))$ in dyadic ranges $r\ge1$. At bounded distances use $r=1$ for the bound, with the actual distance in the formula. In the reverse direction, fix the spherical base point $x=\Phi(u)$ and chord length $r$. Project $y-x$ orthogonally to the tangent plane at $x$. Its length is $r\sqrt{1-r^2/(4L^2)}$. The tangent projection of the second derivative in the chart is $O(b/L^2)$ by §3. Inverting the linear part therefore replaces $g$ in the first variation by $(D\Phi\,D\Phi^*)^{-1}$ on this tangent plane, with an error of the same order, since $r^2/L^2\lesssim\varepsilon r/b$. The eigenvalues are the reciprocals of those of $g$ and still have product one.

For the expected full shell about the first point, directions are uniform by the rotations. More precisely, for each original ordered pair, conditional on its first location, the residual rotation in the stabilizer gives uniform direction at the fixed distance. In flat space this follows by first averaging the periodic phase, then the rotation. The angular mean of each displayed quadratic form is its trace divided by $d$, hence $O(\varepsilon^2)$. Losing part of a shell costs $O(\varepsilon)$ only when the base point lies within $O(r)$ of the boundary, a fraction $O(\min(1,r/b))$ by volume and the first moment. The deterministic count per shell is $O(r^d)$, and at bounded distances so is the smoothed integral. Summing
$\sum_{1\le r\lesssim b}^{\rm dyadic}r^{-\alpha}(\varepsilon^2+\varepsilon r/b)$
gives (8) because $0<\alpha<1$. This is where the trace cancellation is needed.

## 6. A local inequality that improves the variance

Let $H$ be the original energy per point, and $D=0$ in flat space, $D=D_L$ on the sphere. In a sample cube of side $b$ let $n$ be its count. If $V(\gamma)$ holds and $0<p\le q$ with $p<\min(1,\alpha+\gamma/2)$, the expected energy per original cube volume of the pattern obtained by flattening if necessary and repeating with period $b+1$ is
$$
 H-D+O(b^{-p}). \tag{9}
$$
Indeed the original internal energy is the full energy rooted in the patch minus missing pairs. Add the periodic image sum after the internal distance change. By (7) and the gap estimate, these two boundary sums can be replaced by their continuum counterparts. The difference of the latter, images minus missing, is $-D$ up to the change of the internal continuum sum, controlled by (8). The copied points are separated, so all terms agree with $f$.

On the other hand the definition of $C$ and rescaling the pattern of $n$ points to unit density give the lower bound
$$
 C(1+1/b)^{-s}\mathbb E(n/b^d)^{1+s/d}
$$
for (9), also valid when $n=0$ by taking the summand zero. Put $z=n/b^d$. Then $\mathbb Ez=1$, $0\le z\le K_d'$ by packing. For $m=1+s/d>2$,
$z^m\ge1+m(z-1)+c_m(z-1)^2$ on that interval, by strict convexity and the positive second derivative at one. In particular
$$
 c'\,\mathbb E(z-1)^2 \le H-D-C+O(b^{-p}) . \tag{10}
$$
The term of order $1/b$ has been absorbed. If $H-D\le C+O(B^{-q})$ then (10) proves $V(p)$ simultaneously at all $1\le b\le B$.

Choose the periodic approximation with $\delta\le B^{-q}$. Starting with $V(0)$ we obtain $V(q)$ in finitely many steps. For example increase $\gamma$ at each step by half of $\min(1-q,\alpha-q/2)>0$, stopping at $q$. This applies first in flat space. In §9 we will use it on the sphere after an independent upper bound. The order matters.

## 7. Upper bound with fluctuating count

Independently in each tile of §3 take a fresh rotated, translated copy of the chosen periodic pattern restricted to the flat tile, mapped to the sphere. Call this sample $Y$. It has mean measure $\lambda$. For this preliminary sample use the bounded kernel $f$ since points across tile boundaries can be close. For each tile:
* Its internal expectation per volume equals the periodic energy per point minus the **flat** continuum missing integral per volume up to $O(B^{-q})$, by (7) with $\gamma=p=q$, and (8).
* Its interactions rooted there with other tiles have expectation exactly the **spherical** continuum missing integral per volume by independence.

The difference of these missing integrals is $D_L+O(B^{-q})$ by (8). Thus the expected total $f$-energy divided by $N$ is at most $C+D_L+O(B^{-q})$.

Delete points in a fixed width strip along all tile boundaries to obtain $X$. This gives a fixed positive separation, taking the width large enough for $f$ to be the true kernel there. This deletion decreases or preserves the energy and costs $O(N/B)$ points even deterministically, by packing tile by tile. For the tiles $T$ write
$$
 \Delta(X)=\sum_T\big|\#(X\cap T)-\lambda(T)\big|.
$$
By (6) at the whole tile scale and the loss estimate,
$$
 |\mathbb E\#X-N|\lesssim N/B,\qquad
 \mathbb E\Delta(X)\lesssim N B^{-q/2}. \tag{11}
$$
An estimate of the mean absolute count error by this last bound alone would be too weak for (1).

## 8. Exchange of caps to obtain exactly $N$ points

Take $k$ independent copies of $X$ on identical spheres with the same tiles. For each fixed $L$, $k$ can be arbitrarily large. By the law of large numbers there is a finite list whose mean true energy per $N$ is at most $C+D_L+O(B^{-q})$, whose total count differs from $kN$ by $O(kN/B)$, and with $\sum_i\Delta(X_i)\lesssim kN B^{-q/2}$. Here one can demand respective tolerances $B^{-q},1/B,B^{-q/2}$ on the normalized empirical averages. The point positions on different copies have no exact coincidences almost surely by independence and diffuse first moments.

Maintain a count register including any points retired during the following operations. While two registered counts straddle $N$ strictly, exchange the contents of the same spherical cap on these two copies. A generic height direction separates the heights of all registered positions. Sweeping the cap from empty to full changes the first count by unit steps from one side of $N$ to the other, so it can be set exactly to $N$. Do not use that copy in subsequent exchanges. There are at most $k$ operations, leaving total absolute deviation of the registered counts at most $O(kN/B)$, since the remaining deviations have one sign.

At each exchange retire live points within a fixed width of the new seam on both sides, keeping them only in the register. Live sets stay uniformly separated: points on opposite sides farther than the strip width from the seam are separated in geodesic distance and hence in chord. The area of a strip of geodesic width $t$, $1\le t\le O(L)$, about any latitude is $O(Nt/L)$, by integration in polar angle. This controls its live count by packing, uniformly even for tiny caps. Hence total retirements are $O(kN/L)$. Moreover exchanging whole tiles preserves their combined absolute count discrepancies. Tiles cut by the seam or affected by retirement are in a strip of width $O(B)$, so summing the changes over all operations gives
$$
 \sum_i\Delta(X_i^{\rm final})\lesssim kN(B^{-q/2}+B/L), \tag{12}
$$
where the superscript here refers to live points before final count repair. This uses only the total number of operations, with no bound on how many involve a particular copy.

Here are bounds for the change of energy. Split $f$ by a smooth cutoff into distances below $2R$ and above $R=L^{1-\tau}$, with transition on $[R,2R]$, both parts nonnegative. For the short part, only pairs across the seam can increase the combined energy of the two copies. In dyadic range $r\le 2R$ such a pair is rooted within $O(r)$ of the seam. The increase is bounded by
$$
 C N L^{-1}\sum_{1\le r\lesssim R}^{\rm dyadic} r^{1-\alpha}
 \lesssim N R^{1-\alpha}/L
$$
per operation by packing. This also handles ordered pairs in both directions. Retirement cannot increase the short energy.

For the long part compare the **entire list** before and after the operations to $k$ copies of volume. For any separated set $Z$ the absolute error per $N$ is at most
$$
 C R^{-\alpha}(\Delta(Z)/N+B/R). \tag{13}
$$
To see this, replace one variable at a time by volume. The long potential of either other measure is bounded by $C R^{-\alpha}$ and has Lipschitz constant at most $C R^{-1-\alpha}$ by dyadic summation and packing. Freeze it at a point of each tile for the count error and use the oscillation for the remainder. The long kernel vanishes at zero. Equation (13) applies regardless of how the caps were selected.

Combining (11)–(13), the possible increase per $kN$ is
$$
 O\left(R^{1-\alpha}/L+R^{-\alpha}
       (B^{-q/2}+B/L+B/R)\right)=O(L^{-\alpha-e}).
$$
Indeed $\tau(1-\alpha)\ge e$, $2q/5\ge\alpha\tau+e$ and $1/5\ge(1+\alpha)\tau+e$ by §3. Finally delete excess live points, and insert any deficits at a fixed smaller separation. Whenever a copy has fewer than $N$ points the union of sufficiently small balls cannot cover area $N$, and each insertion costs $O(1)$ by packing and $s>d$. The total absolute live count deviation is $O(kN/B+kN/L)$, small enough since $q<1$. The mean of these exact-count energies bounds the minimum from above:
$$
 H_L\le C+D_L+O(B^{-q}). \tag{14}
$$

## 9. Lower bound and conclusion

Use (14) as the input to (10) for a randomly rotated spherical minimum. Starting with $V(0)$ gives $V(q)$ by the same finite iteration. Apply (10) once more at $b=B$ with $\gamma=p=q$. Nonnegativity of the left hand side gives
$H_L\ge C+D_L-O(B^{-q})$. This and (2), (14) prove (1) for every integer $N$ tending to infinity, with $C=C_{s,d}$. In particular no subsequence of commensurate counts is required.

## 10. Identification and prior results

The leading-order thermodynamic law is classical. See [Hardin and Saff](https://arxiv.org/abs/math-ph/0311024) and [Hardin, Saff, Simanek and Su, Theorem 2](https://arxiv.org/abs/1511.01552). The target here is the smaller $N^2$ term of the expansion suggested by [Brauchart, Hardin and Saff, §4](https://arxiv.org/abs/1202.4037). For $s>d$ an $o(N^{1+s/d})$ error alone does not determine this term.

In dimensions 2, 8 and 24 we may additionally use the periodic energy inequalities of [OpenAI, Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Universal-optimality-of-the-triangular-lattice-September-23-2026/paper.pdf) for the triangle and [Cohn, Kumar, Miller, Radchenko and Viazovska, Theorem 1.4](https://arxiv.org/abs/1902.05438) for the other two. The potential as a function of squared distance is $u^{-s/2}$, completely monotone. Periodic exhaustions give the same per-point energy by summability. Thus $C\ge Z_\Lambda(s)$ for the corresponding unit-covolume lattice. For the reverse inequality cut the lattice in a cube of side $b$, repeat at period $b+1$, then rescale to density one. The count is $b^d+O(b^{d-1})$ by bounded cells, the internal energy per point is at most $Z_\Lambda(s)$, and images cost $O(b^{-\alpha})$ by the strip estimate of §4 with packing alone. Rescaling tends to the identity. Hence equality holds, with the usual factor $|\Lambda_0|^{s/d}$ if the original lattice $\Lambda_0$ is unnormalized.

[Kitamura, Theorem 1.1](https://github.com/KitaKen1/riesz-energy-spheres/blob/d539850b0e90165c6a51d5e01f88c71dce2f69ea/PDF/riesz-energy-spheres.pdf) treats $-2<s<d$, $s\ne0$ in those three dimensions. See also [Goel on homogeneous manifolds](https://hexagonmath.org/2612.02884v1) and [Goel's companion, Theorem 1.4 and Table 1](https://github.com/david44hello/paper_spherical-crystallization/blob/07ab3035e66a1b0bcef0ae32eb24ec566de0f004/paper/goel_161A_spherical_crystallization_v1.17.pdf) for context on the leading term above $d$. Those lattice identifications are background. The proposed advance is the quantitative second term in (1).

The related PC-13130 study in this batch uses the same volume geometry in the integrable regime. Neither proof uses the other's conclusion. A starting point for local comparison was the cut-and-repeat construction of [PC-9152, #4422](https://github.com/OpenRSI-Foundation/physics-commons/issues/4422). Here one must keep the continuum part of the tails, including their finite difference (2).

