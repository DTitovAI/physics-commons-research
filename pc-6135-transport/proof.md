# A first-moment threshold for planar free crystals

## 1. Results

We use the planar option in [PC-6135](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6135). Write $\Lambda$ for the unit triangular lattice, $b=\sqrt3/2$ for its cell area and $\lambda=1/b$. Put
$$
 E_U(X)=\sum_{i<j} U(|x_i-x_j|),\qquad e_U(a)=\tfrac12\sum_{z\in\Lambda}' U(a|z|),
 \qquad p(U)=\sum_{z\in\Lambda}' |z|U'(|z|).
$$
A prime omits the origin. All changes of length units below are fixed for the potential. There is no rescaling according to particle count.

**Theorem 1.** Fix any $V=A r^{-m}-B r^{-n}$ with $A,B>0$ and $m>n>2$. Let $W$ be smooth on the positive axis and
$$
 \max_{0\le j\le2}\sup_{r>0}(1+r)^{s+j}|W^{(j)}(r)|\le\epsilon,\qquad
 W_+(r)\le \epsilon(1+r)^{-t},\qquad s>2,\quad t>3,                         \tag{1}
$$
where $W_+=\max(W,0)$. For sufficiently small $\epsilon$ depending only on $V,s,t$, and provided $V+W$ is strictly negative on intervals arbitrarily far out of arbitrarily large length, every finite minimum exists. There is a unique minimizing triangular spacing $a>0$. Every sequence of exact minimizers with counts tending to infinity converges locally about suitable particles along a subsequence to a rotation of $a\Lambda$. In fact for each fixed neighborhood of these rotated lattices the fraction of centers outside the neighborhood tends to zero. The interactions are stable.

Thus arbitrary two-sided changes are allowed for $s=t>3$ under the binding condition. For example, for an attractive addition $-c(1+r^2)^{-s/2}$ every $s>2$ works for sufficiently small $c>0$. The result permits non-monotone changes at every large shell, with no Gaussian representation of the change. It uses a local coercivity input from [#12174, §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/0a1ad404c16f77faa5c1e1d8cf71deed0289f7a4/pc-6135-endpoint/proof.md). [The supplement](family.md) provides a fully specified single-well perturbation of a 12–6 reference with a numerical amplitude interval, using the earlier Gaussian certificate. **Theorem 2 gives a separate, numerical sufficient condition independent of that input.**

**Theorem 2.** In fixed length units set $\eta=10^{-5}$, $d_0=1-\eta$. Write $U=V_0+W$, smooth for $r>0$. Suppose

* $V_0=0$ for $r\ge 1+\eta$, $V_0(1)=-1$, and $V_0(r)\ge -1+(r-1)^2$ on $[d_0,1+\eta]$.
* $V_0(r)\ge10^6(d_0/r)^{12}$ for $0<r\le d_0$.
* $p(W)=0$. Write $W=\sum_R\psi_R$ with $R=1,2,4,\ldots$, supports in $[R/2,2R]$ (the first may extend to zero), and
$$
 M_R=\sup\big(|\psi_R|+R|\psi_R'|+R^2|\psi_R''|\big),\qquad
 M_R^+=\sup(\psi_R)_+,\qquad
 \sum_R \left[R^2(1+\log R)M_R+R^3 M_R^+\right] \le 10^{-100}.             \tag{2}
$$
* $U$ is strictly negative on intervals arbitrarily far out of arbitrarily large length.

Then all the conclusions of Theorem 1 hold with $a=1$. The very small constant is a sufficient bound, without an optimality claim. Section 7 constructs examples. Conditions (1) and (2) reflect a distinction between an attractive tail and a tail with a repulsive part.

**Theorem 3 (sharpness for arbitrary signs).** Take $V=r^{-12}-2r^{-6}$ and let $\zeta$ be smooth, zero up to 2 and one from 3 onwards, between zero and one. For every sufficiently small $c>0$ the potential
$$
 V_c(r)=V(r)+c\,\zeta(r)r^{-3}(1+2\cos(\log r))                            \tag{3}
$$
is stable, has a repulsive core and an attractive well, and attains all the finite minima. Yet **no** translates of any subsequence of minimizers with counts tending to infinity can converge locally weakly to a nonzero full-rank periodic counting measure. The perturbation tends to zero in the first norm of (1) at $s=3$. This excludes a uniform two-sided theorem there. It does not say that every tail of order three destroys order. The counterexample has its own proof in §8.

## 2. A comparison on one distance scale

Here are the geometric hypotheses. All points are distinct and at least $0.9$ apart. Mark $B_0$ points bad. Each other (good) point has a complete six-triangle star in a planar triangulation, with affine singular values from unit equilateral triangles in $[.99,1.01]$. Let $\mathcal T$ consist of triangles with three good vertices. Use their union $D$ and put
$$
 d_T^2=\sum_{e\subset T}(|e|-1)^2,\quad
 \tau_T=\operatorname{tr}(F_T^t F_T-I),\quad
 A_0=B_0+\sum_{T\in\mathcal T}d_T^2,                                      \tag{4}
$$
where $F_T$ maps a unit equilateral triangle onto $T$ by its linear part. The trace is labeling independent. If all sites are bad take $D$ empty.

For a scale function $\psi=\psi_R$ set $M=M_R$, $M^+=M_R^+$, $S=\sum_z'\psi(|z|)$, $I=\int_{\mathbb R^2}\psi(|x|)\,dx$. We prove the one-sided inequality
$$
 \sum_{i\ne j}\psi(|x_i-x_j|)-NS-\frac{p(\psi)}8\sum_{T\in\mathcal T}\tau_T
 \ge -10^{70}\big[R^2(1+\log R)M+R^3 M^+\big]A_0 .                        \tag{5}
$$
The same triangles occur on all scales. A guide to the deliberately coarse constants is included in [the estimates](estimates.md).

Let $\rho|_T=\lambda/\det F_T$ with the reference orientation chosen to make the determinant positive. The measure $\rho\,dx$ on $D$ assigns mass $1/2$ to each triangle. Its vertex quadrature, distributing this mass equally among the three vertices, agrees with the point measure except at bad sites and at good sites next to a bad one. Indeed each full good star gives weight one. Each exceptional good site is within distance 2 of a bad site. By separation there are $O(B_0)$ exceptions. Also $\operatorname{Per}(D)\le C B_0$, since any exposed edge has a missing neighboring triangle with a bad vertex in an endpoint star. The singular value bounds give
$$
 2\rho>\lambda,\qquad
 \int_D(\rho-\lambda)^2\le C A_0,\qquad
 \int_D(\rho-\lambda)=-\tfrac14\sum_T\tau_T+O(A_0).
 \tag{6}
$$
For the last identity each triangle contributes $(1-\det F_T)/2$ and $\det F_T=1+\tau_T/2+O(d_T^2)$ by polarization of the three squared lengths.

Center the continuum energy at its own infinite uniform value **per unit material mass**, writing
$$
 C_\psi=\int_{D^2}\rho(x)\rho(y)\psi(|x-y|)\,dx\,dy-\lambda I\int_D\rho(x)\,dx.
$$
For $u=\rho-\lambda$ on $D$, direct expansion gives
$$
 C_\psi=\lambda I\int_D u+\int_{D^2} u(x)u(y)\psi(|x-y|)\,dx\,dy
 -\lambda\int_D(2\rho(x)-\lambda)\int_{D^c}\psi(|x-y|)\,dy\,dx .            \tag{7}
$$
The middle term costs $O(R^2 M A_0)$ by $2|uv|\le u^2+v^2$. Only the **positive** part can lower the last term. The area of points of $D$ leaving $D$ after translation by $z$ is bounded by $|z|\operatorname{Per}(D)$, by sweeping the sides along the segment. Its integral costs $O(R^3 M^+ B_0)$. With $p_c=\lambda\int |z|\psi'(|z|)\,dz=-2\lambda I$, the linear term in (7) equals $(p_c/8)\sum_T\tau_T+O(R^2 M A_0)$.

It remains to prove
$$
 \left|\sum_{i\ne j}\psi(|x_i-x_j|)-NS-C_\psi
       -\tfrac18(p(\psi)-p_c)\sum_T\tau_T\right|
 \le C R^2(1+\log R)M A_0 .                                               \tag{8}
$$
The subtraction of the continuum **before** estimating bad neighborhoods and partial first variations is important.
## 3. Subtraction near defects

We prove (8) for $R\ge2$ and handle $R=1$ directly below. Let $\chi$ be zero at distance at most $100R$ from bad points, one at distance at least $110R$, with derivatives of orders $j=1,2$ bounded by $C R^{-j}$. Convolve the indicator of distance above $105R$ with a smooth or $C^2$ probability bump of radius $4R$. If there are no bad points take $\chi=1$. Split the discrete and continuous expressions by multiplying **each centered starting point** by $\chi$ or $1-\chi$.

For the part with $1-\chi$, replace each point sum by triangle vertex quadrature. The exceptional sites cost $O(R^2 M B_0)$ by separation. On each product of two triangles the interpolation error for
$$
 (1-\chi(x))\psi(|x-y|)
$$
is at most $C M/R^2$ per unit product mass. Indeed linear interpolation is exact on affine functions, and separate Taylor expansions in the two variables suffice. There are $O(R^2B_0)$ near starting triangles and at most $O(R^2)$ relevant partners for each. Self terms vanish since the kernel vanishes near zero. For the centering terms, $|S-\lambda I|\le CM$ by the same second-order quadrature on the full unit triangular tiling about zero. Also $|S|\le CR^2M$. Applying quadrature to $1-\chi$ now bounds the total near contribution to the **difference** by $CR^2 M B_0$.

## 4. Bulk charts and the quadratic remainder

We give details of the local charts to avoid an assumption of one global orientation. Near a good point free of bad sites out to $50R$, all the triangles covering the physical disk of radius $30R$ are good. Continue segments through complete stars, which cannot exit before reaching that radius. A segment through a vertex is obtained by continuity. Develop those near-equilateral triangles by replacing them with unit triangles, starting with one fixed oriented face. The six sectors at each vertex match, so continuation around each vertex is trivial. This gives a single-valued local homeomorphism on the disk by contracting paths and passing across the finitely many vertices. Both local length distortions are below $1.02$. Lift straight segments from the developed center to obtain an inverse $g$ on the reference disk of radius $10R$. Lifts stay inside the first disk by the length bound. Local inverses along each compact lifted segment give continuous dependence and uniqueness. This inverse covers the physical disk of radius $5R$, by developing and lifting the physical segments. Charts about a common patch agree there up to a lattice isometry by continuation. These constructions apply also to continuum centers with $\chi>0$ in $D$ by choosing a nearby vertex.

For a starting point with $\chi>0$ the discrete comparison is a sum over lattice displacements $0<|z|\le 3R$. For the continuum comparison integrate over $|z|\le3R$ with factor $\lambda$ in reference coordinates. All endpoints needed are in the chart. The reference measure is exactly $\lambda\,dx$ there. In both cases the integrand after subtracting the reference value is
$$
 \psi(|g(x+z)-g(x)|)-\psi(r),\qquad r=|z|.
$$
Set $F=\nabla g$, piecewise constant. For any single rotation $O$ the linear term and error are
$$
 \frac{\psi'(r)}{2r}\int_0^1 z^t(F^tF-I)(x+tz)z\,dt,\qquad
 |\mathrm{error}|\le C M\int_0^1|F(x+tz)-O|^2dt .                       \tag{9}
$$
Along an edge use half of each adjacent metric, which agree on the tangent. To verify (9), let $v=F(x+tz)z$, $d=|\int_0^1 v|$. The integrated quadratic form equals $d^2-r^2+\int|v-\int v|^2$. Both the variance and $(d-r)^2$ are bounded by $r^2\int |F-O|^2$. Use Taylor's theorem and $r\le3R$. The point $r=0$ has zero continuum measure.

**One rotation per patch.** Group starting points in physical squares of side $R$, and for each nonempty group use a chart based at a vertex within 2 of a contributing center. All needed segments in reference coordinates fit inside radius $8R$. In a chart of radius $10R$ use the disk estimate
$$
 \int_{B_{8R}}|F-O|^2\le 10^{20}\int_{B_{10R}}\operatorname{dist}^2(F,SO(2))
 \tag{10}
$$
for a rotation depending on that square. A short planar proof is in [the estimates](estimates.md). The right side is bounded by a constant times the sum of $d_T^2$ over triangles of that chart. Each physical triangle is charged in boundedly many squares. For the integral remainder, translation of the starting point by $tz$ at fixed $z,t$ has unit Jacobian. For the discrete remainder, at a fixed lattice $z$ and almost every $t$, at most one lattice translate of a given triangle contains $tz$ with positive weight, using halves on boundaries. In particular the sum of weights is at most one. Therefore both remainders cost $O(R^2 M A_0)$ after integrating or summing over $z$. This is where a rotation chosen separately for each path would lose powers of the range.

## 5. The linear terms at a transition triangle

Regroup (9) by the triangle on which the metric is read. In a chart about a vertex of that triangle write $T_0$ for its reference triangle and $H=F_T^tF_T-I$. All triangles touched by starts with $\chi>0$ have a spare buffer of more than $50R$ to the bad set. All possible starts within the range can therefore be listed in this chart, multiplying by $\chi$ to include only the ones needed. The local developing maps coincide up to rigid lattice changes on the segments being counted. Put
$$
 A(z)=\psi'(|z|)zz^t/(2|z|),\qquad
 f_z(t)=\chi(g(q_0-tz))
$$
for a vertex $q_0$ of $T_0$. The discrete matrix multiplying $H$ in the Frobenius pairing is
$$
 \sum_{z\in\Lambda}' A(z)\int_0^1
 \sum_{x\in\Lambda} \mathbf1_{T_0}(x+tz)\chi(g(x))\,dt .                     \tag{11}
$$
Here and below terms are evaluated only on their supports, with half weights on edges. The continuum matrix is
$$
 \lambda^2\int A(z)\int_0^1\int_{T_0} \chi(g(q-tz))\,dq\,dt\,dz .           \tag{12}
$$
If all relevant cutoffs equal one, these equal $p(\psi)I_2/8$ and $p_c I_2/8$, where $I_2$ is the identity. In (11) the two displacement signs give complementary orientations of triangle membership and sum to one. Use sixfold symmetry. In (12) use $|T_0|=b/2$ and rotational symmetry. Untouched triangles have zero actual contribution. All triangles where a cutoff differs from one, including untouched ones, have some vertex within $130R$ of a bad point.

We need a better estimate than bounding (11) and (12) separately on this last set. In each expression replace the cutoff by $f_z(t)$. The total cost per matrix is $O(MR)$ since the starting points move by at most one reference unit and the cutoff is $C/R$-Lipschitz. In (11) a translate-membership factor remains. In triangular lattice coordinates write $z=(m,n)$. For one orientation this factor at $tz$ is
$$
 \tfrac12-\mathcal B(tm)-\mathcal B(tn)+\mathcal B(t(m+n)),\quad
 \mathcal B(u)=\begin{cases}\{u\}-1/2&u\notin\mathbb Z,\\0&u\in\mathbb Z.\end{cases} \tag{13}
$$
This follows by testing whether the sum of the two fractional parts is less than one. The convention at zero gives the correct half weight on a whole edge. Vertex times have measure zero. The other orientation has the opposite oscillatory part. Since $f_z$ is uniformly Lipschitz in $t$, each nonzero integer frequency $k$ contributes at most $C/|k|$ after integration against it, by subtracting the starting value on each of the $|k|$ subintervals. Frequency zero contributes exactly zero. For each of $m,n,m+n$, a fixed value occurs at most $CR$ times. This costs at most $CMR(1+\log R)$ per matrix.

The remaining expressions are one half of a lattice sum and $\lambda/2$ times the integral of $A(z)\int_0^1 f_z(t)dt$. Their difference costs $O(MR)$ by first-order cell quadrature, since the integrand has support of area $O(R^2)$ and Lipschitz constant $O(M/R)$. This last estimate uses only the Lipschitz bound of the inverse chart, across edges as well.

Consequently (11) minus (12) has norm at most $CMR(1+\log R)$ on every transition triangle. The same bound holds for the desired constant coefficient $(p(\psi)-p_c)I_2/8$ by first-order quadrature. It also handles untouched triangles with no chart. There are $O(R^2 B_0)$ triangles in the exceptional region. There $|H|\le C d_T$, so their summed metric norm is at most $CR A_0$ by Cauchy–Schwarz. This proves (8), hence (5) for $R\ge2$.

For $R=1$ work only with the discrete sum. Nondeep starts within 100 of a bad site cost $O(M B_0)$ directly. For other starts (9) applies with $r\ge1$, and the integrated remainder bound applies verbatim. The full coefficient is $p(\psi)I_2/8$. On the bounded number per bad site of triangles near the cutoff the absolute coefficient is bounded by $CM$ even with missing starts. This proves (5) also for the first piece.
## 6. Consequences for ground states

**Binding and separation.** For each of the potentials in §§1 and 8, finite attainment follows inductively. For every split, take the two attained smaller clusters and separate them so all cross distances lie strictly inside an interval of negativity. This is possible by the interval lengths. Thus the infimum is strictly below the sum for each split. The infimum for fixed count is finite because the potential is bounded below. From a minimizing sequence take a subsequence on which all distances have limits in the extended half-line. The bounded-distance classes cannot be separated to infinity by strict binding. After translation there is compactness and the singular core excludes coincidences.

Every minimizing particle has nonpositive interaction sum with the rest, by moving it to infinity. At minimum separation $d\le1$, a disk of radius $R\ge1$ contains at most $(1+2R/d)^2$ particles by disjoint disks. Thus an integrable power envelope of exponent above two for the negative part gives total negative contribution at most $C d^{-2}$ per particle by dyadic summation. For the Mie cores this gives a uniform positive separation independent of $N$ and of small perturbations. It also proves stability, since the minimum is bounded below linearly. In Theorem 2, the negative contribution from $V_0$ costs at most $25 d^{-2}$, and from $W$ at most $25d^{-2}\sum_R R^2 M_R$. A pair at $d\le d_0$ would cost at least $10^6(d_0/d)^{12}$ from $V_0$ alone, a contradiction. Thus separation exceeds $d_0$.

**Direct proof for Theorem 2.** Join pairs in $[d_0,1+\eta]$. At most six bonds leave any site. Indeed lengths near one and separation imply every angular gap is at least $\pi/3-10^{-4}$ by the cosine law, hence at degree six every gap lies within $5\cdot10^{-4}$ of $\pi/3$. The six consecutive triangles at such a site are Delaunay triangles. Their circumradii are below $.59$ by the sine rule. Any further point in or on a circumdisk would be within angular distance $\pi/3+.01$ of a vertex about the circumcenter (the three central angles are within $.01$ of $2\pi/3$) and hence at distance less than $.61$ even allowing the point to be inside the circle. This contradicts separation. Strictly empty circumdisks give faces in a Delaunay triangulation by lifting points to the paraboloid. By the bounds on angles and lengths the two edge columns in a rotated frame differ from those of a unit triangle by less than $.001$ each, so the singular values are within $.01$ of one.

Mark sites of degree below six bad. Every edge of a triangle of three good sites is a bond, since the complete six-face star at either vertex exhausts its triangulation edges. With $\Delta_0=E_{V_0}+3N$ one obtains
$$
 \Delta_0\ge 3N-\#\{\text{bonds}\}+\sum_{\text{bonds }e}(|e|-1)^2
 \ge B_0/2+\tfrac12\sum_{T\in\mathcal T} d_T^2.
$$
Here and in §2 collinear sets can be treated by marking all sites bad. Summing (5) using (2) and $p(W)=0$ gives
$$
 E_U(X)-Ne_U(1)\ \ge\ \Delta_0/2                                          \tag{14}
$$
at minimizers, and in fact for every configuration separated by $d_0$.

**Local limit.** Patches of a triangular lattice at any fixed spacing have limiting energy per particle $e_U(a)$, using almost-square arrays of primitive cells with a partially filled final row. Each fixed displacement has the full limiting frequency and the tail is absolutely summable. Thus $\Delta_0=o(N)$ at the minima. For any fixed observation radius and tolerance, the fraction of sites within that radius plus a fixed buffer of any bad site or triangle with any prescribed positive strain threshold tends to zero, by separation and (14). Elsewhere the complete stars and vanishing strains give triangular patches. More formally a contrary sequence, with the controlled radii increasing and strains tending to zero, has a separated local limit whose every point has six unit neighbors at angles $\pi/3$. Propagating a shared edge generates all of $\Lambda$ up to rotation. Its covering radius $1/\sqrt3$ and the separation exclude any extra points. Equivalently the development of §4 gives the same conclusion. This argument by compactness gives the stated typical-center assertion. A diagonal choice of centers and a convergent subsequence of rotations gives the required nonzero counting measure with full period group a rotated lattice. The bound (14) forces uniqueness among competing spacings at least $d_0$ by applying it to their patches. For smaller spacings the repulsive contribution of nearest neighbors dominates the entire negative sum by the same packing estimate as above. This proves Theorem 2.

**Application to Mie potentials.** We detail the earlier input to distinguish it from the new scale estimate. For the reference $V$ the lattice energy is a difference of two powers, with a unique minimizer $a_0$. Use the following consequence of [#12174, §§2–3, equations (3)–(5)](https://github.com/DTitovAI/physics-commons-research/blob/0a1ad404c16f77faa5c1e1d8cf71deed0289f7a4/pc-6135-endpoint/proof.md). There is a smooth rapidly decaying $H$ with $p(H)\ne0$ such that for $a$ in a fixed neighborhood of $a_0$,
$$
 F_a=V(a\,\cdot)+\gamma H,\quad \gamma=-p(V(a\,\cdot))/p(H),\qquad
 A_0\le C(E_{F_a}-N e_{F_a}(1)),                                         \tag{15}
$$
uniformly. Good points there are within a fixed small tolerance of a full triangular patch to radius $7/2$. The estimate includes nonnegativity of the right side. Recall how it is obtained. One takes a compactly supported nonnegative Gaussian mixing density above the single sign change of the scaled Mie density. The zero-pressure correction preserves its sign pattern and a uniform lower bound on the integrated pressure weights over $11\le t\le12$. The prior contact and field bounds then control short pairs, squared bond defects and failures of the finite patch test. This step uses the pressure comparison and contact estimates in [#12139, Part I](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/proof.md) and [its certificate](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/certificate.md). We use (15) as a cited input. For the present minimizers the separation in units of $a$ can be less than $.9$. Replacing $.9$ by any fixed positive lower bound in (5) only changes its constants, by the disk counts. To exclude extra sites in the limiting Mie lattice use the full good patch test, which excludes extra sites within its radius even with this smaller lower bound.

Minimize $e_{V+W}(a)$ on a small closed neighborhood of $a_0$. Uniform convergence by (1) gives an interior minimum with $a\to a_0$ as $\epsilon\to0$. The derivative series converges uniformly there. Thus $\Psi=W(a\,\cdot)-\gamma H$ has $p(\Psi)=0$. Split $\Psi$ by a nonnegative smooth dyadic partition with derivatives at scale $R$ of orders $O(R^{-1}),O(R^{-2})$. The sum in (2) tends to zero, by the two strict exponent inequalities and $\gamma\to0$. Apply (5) and (15) in units of $a$. For small perturbations the excess dominates half the reference gap. The lattice patches and local-limit argument above give the result. To see global uniqueness of the spacing, all competing lattice minima must be near $a_0$. Uniformly for small $\epsilon$, the leading repulsive power dominates as $a\downarrow0$ since $|e_W(a)|\le C\epsilon a^{-2}$ there, and the energy tends to zero uniformly as $a\to\infty$. Near $a_0$ the reference second derivative is strictly positive and the perturbation second derivative is $O(\epsilon)$. This completes Theorem 1.

## 7. Examples and priority

The numerical conditions of Theorem 2 are nonempty. Join $10^6(d_0/r)^{12}$ to $-1+(r-1)^2$ by a smooth convex interpolation on $[d_0,1-\eta/2]$, equal to the indicated formulas near the respective ends. On $[1+\eta/2,1+\eta]$ similarly interpolate the quadratic to zero. Preserve each formula between these intervals. For $s>2$ take $Z(r)=-(1+r^2)^{-s/2}$. Choose $\phi(r)=(r-1)\beta(r)$ with $\beta$ a smooth bump supported in the middle quadratic interval and one near 1. Then $p(\phi)=6$. For
$$
 W=c\big(Z-p(Z)\phi/6\big)
$$
the pressure is zero. Split the expression in parentheses with a nonnegative smooth dyadic partition and let $D_s$ be its finite sum in (2). Every $0<c\le10^{-100}/(1+D_s)$ works. Other attractive tails with scaled derivative bounds are allowed, including smooth oscillatory modulations staying negative. The summability test has no unknown geometry constant.

The single-well example in [the supplement](family.md) uses frequency **two** in the logarithm of squared distance plus one. A mere change to a slower attraction need not leave the older single-cut Gaussian class. Section 2 of the supplement shows why the frequency matters and proves strict separation from the specific classes compared there. Section 5 of that supplement allows a whole ball of smooth profiles in a weighted norm, with no pressure constraint on their choice. The local-limit argument uses an explicit bound at the normal 12–6 core, with no imposed geometry of the free minimizers.

The crystallization question is described in [Blanc and Lewin](https://arxiv.org/abs/1504.01153). The all-exponent **unperturbed** planar Mie result and pressure-normalized Gaussian argument are due to [Sun and Hu](https://doi.org/10.5281/zenodo.25620121). The catalogue also has [#6981](https://github.com/OpenRSI-Foundation/physics-commons/issues/6981) on selected Mie laws and a Gaussian perturbation cone. Our [#11841](https://github.com/OpenRSI-Foundation/physics-commons/issues/11841) treated a special long attractive tail with a very steep Morse core. Our [#12174](https://github.com/OpenRSI-Foundation/physics-commons/issues/12174) allowed arbitrary changes for decay exponent above four. Here the material-area subtraction and the triangle orientation estimate replace that restriction with (1) and (2). The sharpness example below is independent of Gaussian comparisons. No assertion concerns general three-dimensional potentials.
## 8. Excluding every periodic limit at the borderline

For (3), the negative annuli have unbounded widths. Indeed choose closed phase intervals in each period where $1+2\cos(\log r)<-1/2$. The binding and separation proof of §6 applies. In particular all minimizers are uniformly separated and stable. Every finite subset $F$ of such a minimizer $X$ has
$$
 \sum_{x\in F,\ y\in X\setminus F} V_c(|x-y|)\le0 .                         \tag{16}
$$
Translate $F$ to infinity to obtain this inequality. In any locally weak limit of translates it persists for every finite subset. Select the corresponding particles by disjoint small balls with boundaries missing the limit, use continuity and separation on bounded sets, and control the exterior sum uniformly by $O(|F|/R)$ beyond distance $R$ from the selected particles by the disk count.

Suppose the limit is periodic of positive density $\sigma$, with $m$ representatives $u_a$ in a period cell of area $v$ for a rank-two lattice $\Gamma$, so $\sigma=m/v$. Take $F$ to be the points inside a square of side $R$ with arbitrary lower corner. Average (16) over lower corners in a period cell. Unfolding the translates gives
$$
 0\ \ge\ \frac1v \sum_{a,b=1}^m\sum_{\gamma\in\Gamma}'
 V_c(|z|)\,H_R(z),\quad z=\gamma+u_b-u_a,\qquad
 H_R(z)=R^2-(R-|z_1|)_+(R-|z_2|)_+ .                                    \tag{17}
$$
The prime excludes only zero displacement. Boundary hits have measure zero. There is no half factor since the inner endpoint was specified. Absolute convergence for fixed $R$ follows from separation and decay.

The Mie part in (17) is $O(R)$ by its finite first moment away from zero and $H_R\le R(|z_1|+|z_2|)$. The perturbation beyond $|z|=R$ also contributes $O(R)$ by $H_R\le R^2$. For $|z|\le R$ the product term $-|z_1 z_2|$ costs $O(R)$ after summation. On $3\le |z|\le R$ one is left with the lattice sum of
$$
 f(z)=|z|^{-3}(1+2\cos(\log |z|))(|z_1|+|z_2|)
$$
times $cR$. On each shifted lattice this sum is $v^{-1}\int_{3\le |z|\le R} f(z)\,dz+O(1)$. Indeed on distant fundamental tiles the Lipschitz bound is $O(|z|^{-3})$ even across axes, giving summable tile errors. The outer boundary tiles cost $O(R^{-1})$ and the inner tiles cost $O(1)$. The angular integral of $|\cos\theta|+|\sin\theta|$ is 8. The radial integral of $(1+2\cos(\log r))/r$ is $\log R+O(1)$. The right side of (17) is therefore
$$
 8 c \sigma^2 R\log R + O(R)>0
$$
for all sufficiently large $R$. This contradicts (16), for every periodic basis and every possible centering. The obstruction is the divergent positive signed first moment, despite the negative binding annuli. It concerns the exact free minimizers and is independent of the scale estimate (5).
