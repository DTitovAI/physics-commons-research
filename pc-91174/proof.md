# Edgewise Stokes plates by finite cell matrices and a convergent outline

**Proposed answer to PC-91174, in the characterization sense.** The formulas below specify a sharp real number and a particular attaining convex body. For each $m\ge1$ the finite instructions in §§2–4 give a rational number $S_m$ and a polygon $K_m$. With $\delta_m=2^{-m-6}$, my answer is
$$
 \boxed{\quad (1-2\delta_m)(S_m-\delta_m)\ \le D_*\le\
 (S_m+\delta_m)/(1-8\delta_m),\qquad D_*=\lim_m S_m,\qquad
 K_*=\lim_m K_m\quad}                                                     \tag{1}
$$
where the last limit is Hausdorff convergence along the **whole** specified sequence. In particular $D(K_*)=D_*$. There is no free choice of a convergent subsequence and no continuous shape or Stokes problem in the instructions. The error for the value is explicit. I give no rate of convergence of the contour and make no claim of uniqueness up to rigid motions, an elementary formula for the boundary or practical complexity. Exhaustive enumeration in (1) is very large.

As a separate, directly evaluable consequence of moment constraints and a scalar comparison, I obtain
$$
                         9.814891 < D_* < 10.393151.                       \tag{2}
$$
This improves both sides of the interval $(9.81209,10.39573)$ in [Zhang and Cui, original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10565), [fixed proof](https://github.com/DelicateNorman/edgewise-stokes-plates/blob/3ad4479aa9d69cbdf2722df4ea08124925962465/proof.md). They proved existence, excluded all ellipses, derived the dual and projection formulas, used a scalar capacity comparison, and identified moment inconsistency. I use these ideas with credit. An ingredient in (1) is a local, mass-preserving, energy-contracting discretization for signed vector loads, with a uniform reverse bound from erosion. The trial shape used for (2) is not asserted optimal.

**Comparison with [Qingyun Qian, #11061](https://github.com/OpenRSI-Foundation/physics-commons/issues/11061).** The [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/8460cf2e0d792eeb851c063786add5e9868ec56c/problems/PC-091174-solution/proof.md) also obtains a full limit characterization by contraction of signed vector loads and finite matrix bounds. I make no priority claim for those ideas. Qian uses the threefold box convolution for both sampling and reconstruction. Equations (5)–(6) there use ordered limits to select a plate. Section 6 also gives a randomized single sequence with almost sure convergence. Here the reconstruction is constant on cells, with fourth-order averaging on the input. The prefix test below makes a single deterministic sequence converge along all levels, without external tie-breaking values or randomness. The two explicit numerical improvements in (2) follow separately from §5. They require no global grid enumeration. The different mesh constants in the two constructions are not being compared as an improvement.

## 1. Continuous normalization

Fix translation along $e=(1,0)$ at unit speed, viscosity one, area $\pi$ unless otherwise stated. No symmetry, zero torque or zero transverse force constraint enters the optimization. Recall the following facts from §§2–5 of the linked proof. For planar loads $f\in C_c^\infty(\operatorname{int}K;\mathbb R^2)$ define
$$
 B(x)=\frac{I+\hat x\hat x^\top}{|x|},\quad
 I(f)=\iint f(x)^\top B(x-y) f(y)\,dx\,dy,\quad F=\int f.
$$
Then
$$
 D(K)=8\pi\sup_{f\ne0}\frac{F_1^2}{I(f)},\qquad
 \widehat B(\xi)=2\pi\,W(\xi),\quad W(\xi)=\frac{2I-nn^\top}{|\xi|},\quad n=\hat\xi . \tag{3}
$$
Here $\hat x$ on a vector denotes its direction, and the Fourier transform on functions uses $e^{-ix\cdot \xi}$.

For completeness, in the divergence-free homogeneous energy Hilbert space with the $L^6$ representative the trace pairings against all smooth interior loads are continuous by local trace and Sobolev inequalities. The affine constraint is nonempty by taking the curl of a cutoff times $(e_1\times X)/2$ in three dimensions. The common kernel of the pairings is exactly the zero-trace space since the planar boundary has measure zero. Orthogonal projection therefore gives the squared minimal norm as the supremum of squared prescribed pairings divided by squared functional norms (finite linear combinations are still single loads). The solenoidal inverse Laplacian has multiplier $(I-kk^\top/|k|^2)/|k|^2$. Its inverse transform is $(I+\hat X\hat X^\top)/(8\pi |X|)$ by differentiating the biharmonic fundamental solution. On the plane the normal load decouples and can only increase the denominator. Integrating out the normal frequency gives (3). Bounded loads on cells inside the closed plate are valid by $L^2$ approximation on the interior, since the kernel restricted to bounded differences is integrable. Drag is translation invariant, monotone under inclusion and scales linearly with length.

## 2. A contraction and its finite matrix

Take the unit box function $\phi=\mathbf1_{[-1/2,1/2]^2}$ and $\psi=\phi*\phi*\phi*\phi$. For mesh $h$ use cells $C_j=h(j+[-1/2,1/2]^2)$, $j\in\mathbb Z^2$, and replace a load by
$$
 Q_h f(x)=h^{-2}\sum_j \phi(x/h-j)\int\psi(y/h-j)f(y)\,dy .
$$
Shared edges are immaterial. This preserves both components of $F$ by the partition of unity, and moves support by at most $(5/2)\sqrt2 h<4h$. I claim
$$
                         I(Q_h f)\le I(f).                               \tag{4}
$$

By scaling it suffices to work at $h=1$. In a Fourier cell $\xi\in[-\pi,\pi]^2$ put $\xi_k=\xi+2\pi k$, $r_k=|\xi_k|$, $s_k=\widehat\phi(\xi_k)=\prod_{i=1}^2\operatorname{sinc}((\xi_k)_i/2)$ where $\operatorname{sinc}(v)=\sin(v)/v$. Write $W_k=W(\xi_k)$. Ignore the null set of zero frequency and cell boundaries. Periodization of the Fourier transform of $\psi*f$ gives
$$
 \widehat{Q_1f}(\xi_k)=s_k b,\qquad b=\sum_l s_l^4\widehat f(\xi_l).
$$
Parseval on the unit physical square for the modulated constant gives $\sum_k s_k^2=1$. We have $r_k\ge r_0$, $|s_k|\le s_0$, $|s_k|\le 2/\pi$ for $k\ne0$, and $r_k|s_k|\le r_0$ by the componentwise sine bound. Set $z=s_0^2$. Since the angular matrix has eigenvalues one and two,
$$
 \sum_k s_k^2 W_k\preceq(2-z)W_0,\qquad
 \sum_l s_l^8 W_l^{-1}\preceq z W_0^{-1}.
$$
For the second inequality the coefficient on the right needed is at most
$s_0^8+2\sum_{l\ne0}|s_l|^7$. Here $s_0^8\le z^2$ and $2|s_l|^5\le 2(2/\pi)^3 z\le z$ off the central cell. Weighted Cauchy–Schwarz, tested against any vector dual to $b$, now gives
$b^*W_0 b\le z\sum_l\widehat f(\xi_l)^*W_l\widehat f(\xi_l)$. Thus the squared norm factor is at most $z(2-z)\le1$. Integrating over the cell proves (4), including for forces with cancellation. No bound on their total variation was required.

For any polygon $P$ let $J$ be **all** the cells contained in $P$. For a nonempty $J$ form the real positive definite block matrix
$$
 G_{jk}=\int_{[-1,1]^2}(1-|x_1|)(1-|x_2|)\, B(j-k+x)\,dx,\quad
 b_J=(e)_{j\in J},\qquad
 d_h(P)=8\pi h\, b_J^\top G^{-1}b_J .                                  \tag{5}
$$
Indeed the energy of a piecewise constant load with masses $a_j$ is $a^\top G a/h$. Positivity follows from (3) and disjoint cell interiors. Optimizing this finite quotient gives (5).

If $P$ contains a disk of radius $s>4h$, shrink $P$ about that center by $1-4h/s$. Every point of the shrunken body has a $4h$ disk in $P$ by convexity. Applying (4) to any interior test there, every contributing cell lies in $J$. Thus
$$
                   (1-4h/s)D(P)\le d_h(P)\le D(P).                       \tag{6}
$$
This controls arbitrarily close approaches to an edge or corner without any assumed regularity of the equilibrium load.

**Computing (5).** For example split the tent into four rectangles and translate the integration variable to put the singularity at zero. On each rectangle the weight is bilinear. Use
$x_i x_j/|x|^3=\delta_{ij}/|x|-\partial_i(x_j/|x|)$
and integration by parts. For a monomial $p$ of degree $l$ use
$\mathrm{div}(xp/|x|)=(l+1)p/|x|$.
Only edge integrals of polynomials divided by $\sqrt{c^2+t^2}$ remain, computed by the elementary square root and inverse hyperbolic sine primitives or integration by parts. At a zero denominator split the edge at zero and cancel vanishing numerators (the normal component in the divergence term is zero on edges through the origin). The removed circle terms tend to zero. Equivalently omit a radius $\epsilon$ neighborhood with norm error at most $4\pi\epsilon$ per block and integrate the remainder by interval subdivision. Invert with refining rational intervals until each required scalar has its specified precision. Positive definiteness guarantees termination.

## 3. The sharp value

First bound the search region. The unit disk gives $32/3$ by §7 of Zhang and Cui (the inverse square-root rim density has constant projections). For diameter $L$ the supporting rectangle argument in their §13 gives, for load $e/\pi$ on the area-$\pi$ body,
$$
 I(f)\le(2/\pi)a(2\pi\sqrt2+4\log(L/a)),\qquad a=4\pi/L,\quad L>a .
$$
Indeed the difference set lies in the rectangle of half sides $L,a$ in diameter coordinates by the triangle area bound. Integrate $2/|x|$ using a disk on the central square and the long coordinate elsewhere. The bound decreases for $L\ge256$ and is less than $2$ there (use $\log(256^2/(4\pi))<9$). Thus such bodies have drag greater than $4\pi$. A minimizing sequence therefore has bounded diameter. After translation there is a Hausdorff convergent subsequence by convex compactness, with area maintained by continuity. A limit with inradius $s$ and center placed at zero sandwiches bodies at Hausdorff distance $\eta<s$ between $(1\pm\eta/s)$ times the limit by support comparison. This proves continuity of drag and attainment.

For $L\le256$ a diameter triangle of height at least $\pi/(2L)$ exists by bounding the area by the length times the sum of the two maximal heights. Its inradius is at least one third of that height because its perimeter is at most $3L$. Fix $r=2^{-10}<\pi/(6\cdot256)$. We can translate any optimum so that it contains the closed disk $B_r$ about the origin.

At level $m$ put $\delta=\delta_m$, $h=r\delta$. Enumerate the hulls $P$ of nonempty subsets of grid cells in $[-256,256]^2$, keeping exactly those with
$$
 B_{(1-2\delta)r}\subset P,\quad \mathrm{diam}\,P\le256,\quad
                              \pi/2\le |P|\le\pi.
$$
This is a finite list of rational polygons. All tests use rational squared distances and areas, with strict separation of rational areas from $\pi,\pi/2$. Order distinct hulls lexicographically by their sorted extreme vertex lists. Define $N(P)=\sqrt{\pi/|P|}\,P$. Compute a rational $s_m(P)$ within $\delta$ of $\sqrt{\pi/|P|}\,d_h(P)$ and set
$$
                             S_m=\min_P s_m(P).
$$
Throughout use the fixed interval arithmetic rule at the end of §4.

By (6) every unrounded entry is at least $(1-8\delta)D(N(P))\ge(1-8\delta)D_*$. Conversely take a centered optimal $K$ as above. The hull of **all** its inner cells satisfies
$$
                   (1-2\delta)K\subset P\subset K
$$
since every point in the smaller body is in a cell whose diameter is $\sqrt2 h<2h$. This hull passes every filter and its unrounded entry is at most $D_* /(1-2\delta)$. These statements prove the two inequalities in (1) and convergence by squeezing. In particular the entire continuous optimization has a matching lower certificate from finite matrices at each resolution.

## 4. One specific attaining shape

A fixed tie rule for the smallest energy at each level by itself need not give convergence. The following finite tree prescription removes that issue.

Enumerate all primitive nonzero integer pairs by increasing max norm and then lexicographically, normalizing to unit directions $v_j$, starting at $j=1$. At level $m$ keep the polygons with
$$
                           s_m(P)\le S_m+140\delta_m.
$$
For each compute rational approximations $a_j(P)$ within $\delta_m$ of the support of $N(P)$ at $v_j$ for $1\le j\le m$, using the vertex list.

Start with a root. A level-$m$ node adds the interval $[-512,512]$ for direction $m$ to its parent's intervals and bisects every current interval, choosing one closed half of each, ordered by the bit vector of choices (left first). Keep the node if there is a retained polygon at that level with each $a_j(P)$ at distance at most $600\delta_m$ from its respective interval. Record the first such witness in the vertex ordering. Discard descendants of discarded nodes. Take the first surviving path of length $m$ in lexicographic path order and its terminal witness $P$. Set **$K_m=N(P)$**. Only levels through $m$ are used.

To see existence, keep following intervals containing the true supports of the same centered optimizer. Its inner hull in §3 has
$$
 s_m(P)-S_m\le [1/(1-2\delta)-(1-8\delta)]\,D_*+2\delta<140\delta.
$$
The inclusions there show that the normalized hull is between $(1-2\delta)K$ and $(1-2\delta)^{-1}K$. Its support error is at most $256\cdot 2\delta/(1-2\delta)$, within the allowance including rounding. This proves survival at all depths.

For every fixed depth $k$, the first length-$m$ path restricted to $k$ is nondecreasing lexicographically as $m$ increases past $k$, since the sets of extendible prefixes shrink. It must stabilize. On each fixed direction the stabilized intervals at increasing depths are nested and their lengths tend to zero. The witnesses have support values approaching the unique point of that intersection because $601\delta_m\to0$. The $K_m$ lie in the disk of radius $256\sqrt2$, so their support functions have a common Lipschitz constant on the circle. Convergence on the dense directions therefore implies uniform convergence and Hausdorff convergence to one convex body. It has area $\pi$ and contains $B_r$. By (6) it satisfies
$$
 D(K_m)\le(S_m+141\delta_m)/(1-8\delta_m)\longrightarrow D_*,
$$
where the right side tends to $D_*$ and $D(K_m)\ge D_*$. Continuity proves (1). In fact the infinite branches encode exactly the optimizers of diameter at most 256 containing $B_r$, by the same two arguments. The algorithm for $K_m$ never needs to decide the existence of infinite branches. Equivalently, the plate is the intersection of the half-planes $x\cdot v_j\le\lim_m h_{K_m}(v_j)$, with $h_C(v)=\max_{x\in C}x\cdot v$.

**Fixed arithmetic convention.** To remove any dependence on the choice of an elementary function library, the following is one precise rounding rule for $s_m$ and $a_j$, which we adopt. At refinement $l=1,2,\ldots$ enclose $\pi$ by the first $2^l$ and $2^l+1$ terms of the Gregory series times four. Enclose square roots by adjacent multiples of $2^{-l}$ using integer squares, outward. For each block of (5) partition $[-1,1]^2$ into dyadic squares of side $2^{-l}$. Omit squares whose translated closures contain the singularity, adding $[-8\pi 2^{-l},8\pi 2^{-l}]$ to each component for their combined contribution. On the other squares take interval ranges of the tent and of $\delta_{ij}/|x|+x_i x_j/|x|^3$, with exact squared-distance extrema on the square and **relative** square-root enclosure for the distance (use step $2^{-2l-2}$). Multiply by area and sum. This converges, since squares off the singularity have diameter at most $\sqrt2$ times their minimum distance and the norm bound on those in a fixed small neighborhood sums to $O(\text{radius})$ by annuli. Use the adjugate and determinant with exact rational interval arithmetic, skipping a refinement if a divisor contains zero. For supports take the maximum of the vertex dot products with the stated normalization. At the first refinement producing width below $\delta_m/4$ take the interval midpoint itself. All enumerations, tests and tie rules are then finite and fixed.

## 5. Short certificates for (2)

**Lower side.** In the scalar comparison of Zhang and Cui §§11–12, for real scalar loads $g$ let $J$ be the energy with kernel $1/|x|$. At area $\pi$, $\sup(\int g)^2/J(g)\ge 2/\pi$. Indeed the dual squared norm is the fractional capacity with multiplier $|\xi|/(2\pi)$ in the Fourier quadratic form. As in (3), test the constraint against interior loads. Clip the competitor to $[0,1]$ and apply symmetric decreasing rearrangement, which cannot increase the seminorm by the fractional Pólya–Szegő inequality (see [Cinti, Ognibene and Ruffini, §2.3](https://arxiv.org/abs/2107.08257)). Its unit plateau covers the unit disk. There the normalized density $(2\pi\sqrt{1-|x|^2})^{-1}$ has constant projections $1/2$ and achieves energy $\pi/2$ in the closure. Shrink slightly and mollify to obtain interior tests. The matching inequality follows by Cauchy–Schwarz on each projection as in the scalar version of (7) below.

Set $a=41/25$, $L=\mathrm{diag}(a^{-1/2},a^{1/2})$. Comparing $I(ge)$ to $J(g\circ L^{-1})$ via (3), the squared multiplier ratio for $t=\xi_2^2/|\xi|^2$ is
$$
 (1+t)^2(a(1-t)+t/a)\le c^2,\qquad
 c^2=(1+t_0)^2(a(1-t_0)+t_0/a),\quad t_0=(a^2+1)/(3(a^2-1)).
$$
Differentiation gives this maximum on $[0,1]$. The transformed set still has area $\pi$. Thus $D(K)\ge16/c>9.814891$. This is a refinement of the original choice $a=5/3$.

**Upper side.** Put $n=(\cos\theta,\sin\theta)$, $u=\cos 2\theta$, $v=\sin 2\theta$, $A=2I-nn^\top$. Denote angular mean by brackets. Use the unscaled support
$$
 H=1+10^{-6}\sum_{k=1}^6 b_k\cos(2k\theta),\quad
 b=(298370,-6524,-2947,1317,-370,74).
$$
Its radius of curvature $H+H''$ is positive by the rational test below, so the usual boundary $H n+H'n^\perp$ is strictly convex. It encloses area $\pi d$, $d=\langle H(H+H'')\rangle=173186001337/200000000000$. Rescale by $d^{-1/2}$ at the end.

If $g_n(t)$ denotes projection of $f$ onto $x\cdot n=t$ by line integration, the slice formula in §4 of Zhang and Cui, or Plancherel in (3), gives
$$
 I(f)/\pi=\left\langle\int_{-H}^H g_n^\top A g_n\,dt\right\rangle .         \tag{7}
$$
For $F_1=1$ split $g_n=F/(2H)+w_n$. The two terms are orthogonal in the integral, and reflection symmetry of $H$ gives a constant-part contribution at least $\langle(3-u)/(4H)\rangle$, even for free $F_2$. Test the residual by $P(\theta)(t^2-H^2/3)$, where
$$
 P=10^{-6}\sum_{k=2}^{8}(x_k\cos(2k\theta),y_k\sin(2k\theta)),\\
 x=(-114576,136101,-89968,43212,-16172,4610,-835),\\
 y=(11459,9662,-14391,9688,-4612,1679,-424).
$$
The second moment of $g_n$ is a vector of quadratic forms in $n$ and its angular inner product with $P$ vanishes. Also $\langle H^2P_2\rangle=0$. Completing the square using $A^{-1}=(I+nn^\top)/2$ and $\int_{-H}^H(t^2-H^2/3)^2dt=8H^5/45$ gives
$$
 I(f)/\pi\ge
 \left\langle\frac{3-u}{4H}\right\rangle+
 \underbrace{\left\langle-\tfrac23 H^2 P_1-\tfrac8{45}H^5 P^\top A^{-1}P\right\rangle}_{E}.
$$
This dual bound holds for every competing signed load. Replace $1/H$ by $\sum_{j=0}^{17}(1-H)^j\le1/H$ in the first mean to obtain $B_0$. Then $E>0.000780$ and $8/(\sqrt d(B_0+E))<10.393151$. Formula (3) and length scaling prove the upper side.

The accompanying [rational check](check.py) uses Chebyshev polynomials in $u$, $v^2=1-u^2$, and $\langle u^{2k}\rangle=4^{-k}\binom{2k}{k}$, with odd powers averaging to zero. On each of eight uniform intervals in $[-1,1]$ all degree-six Bernstein coefficients of $H+H''$ exceed $1/5$. For a polynomial $\sum a_j t^j$ in the unit interval coordinate the coefficient at $k$ is $\sum_{j\le k} a_j\binom{k}{j}/\binom{6}{j}$. The final comparisons use squares of positive rationals. A second finite computation uses Laurent coefficients directly. Neither computation enumerates the grids of (1).
