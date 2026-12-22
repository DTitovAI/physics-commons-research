# A decreasing caloric interval and a temperature jump for softened gravity

Denis Titov (independent researcher). Computer-assisted proof for [PC-90616](https://openrsi.foundation/openrsi-physics/commons/p/PC-090616/), proposed by [Yue Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/4913).

## 1. Statements and scope

In the unit three-ball, for precisely the potential $-1/\sqrt{|q-q'|^2+10^{-4}}$ and the probability and energy conventions of PC-90616, I obtain the following.

* On $[-21.8,-19]$ the microcanonical maximizer is unique, the entropy is real analytic locally and $s''(e)>0$. In particular $T(e)=1/s'(e)$ decreases strictly and $de/dT<0$. At $e=-20$, and in fact throughout this interval, $3.56<T(e)<4.37$.
* There exists $e_t\in(-0.30,-0.095)$ with finite one-sided derivatives $s'_-(e_t)<s'_+(e_t)$. The two maximizing phases at this switch have different interaction energies. I make no claim about the total number of transitions.

These address the main question and both additional milestones. Sections 2–5 and the integer certificate in **bounds.cpp** suffice for the first statement. Sections 2 and 6–9 with **jump.cpp** suffice for the second. Run **python3 -I -B check.py** in this directory with a C++17 compiler supporting 128-bit integers. Both programs generate their data from scratch. The logical implications from their inequalities are given below.

The question and the comparison with [the earlier nonconcavity proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4231) come from the problem statement. The nonconcavity test allows a corner alone. The [Vlasov limit of Kiessling](https://arxiv.org/abs/0902.2413) motivates the variational problem and the Maxwellian reduction. The numerical and model comparisons in the question and [Follana and Laliena](https://arxiv.org/abs/cond-mat/9911107) motivate looking for competing phases. No numerical branch or stability classification from that work enters either certificate.

## 2. Attainment and radial reduction

Write $E=e/100$, use normalized volume on the ball, and let $\rho$ be the spatial law with density relative to this probability measure. Put $Q$ equal to its mean pair attraction divided by 100, taking the positive sign. Thus $0<Q\le1$. Write $H$ for relative entropy of the spatial law against normalized volume. At fixed spatial law, the kinetic entropy maximum is attained exactly by an independent centered three-dimensional Gaussian of variance $100\theta$ per coordinate, by comparison with that Gaussian in relative entropy. Here

$$3\theta=2E+Q,\qquad S(E)=\max_\rho\left\{-H(\rho)+\tfrac32\log\theta\right\}.$$

Then $s(e)=S(e/100)+\mathrm{const}$. Take value $-\infty$ if $\theta\le0$ or $H=\infty$. Concentration in a small ball shows feasibility for $E>-1/2$. The spatial laws are weakly compact, $Q$ is continuous and $H$ is lower semicontinuous (e.g. the supremum of continuous relative-entropy dual tests). Thus the maximum exists. Along any convergent energy sequence in the interior, a fixed feasible maximizing law at the limit gives the lower bound for the limiting values. Upper semicontinuity gives the reverse and makes every weak limit of maximizers a maximizer. In particular their $\theta$ are locally bounded away from zero.

Let $U$ be convolution of the dimensionless positive kernel with a maximizing law. Each maximizer satisfies

$$\rho=\frac{\exp(U/\theta)}{\int\exp(U/\theta)}.$$

Indeed the linearized interaction term is $\int U\,d(\delta\rho)/\theta$. Mix the maximizing law with the Gibbs law on the right. Concavity of $-H$ bounds the first-order gain from below by the relative entropy to that Gibbs law, which must vanish. This proves continuity and strict positivity of the representative on the entire ball.

Here is a direct justification that every maximizing law is radial. Extend its density by zero. Reflect in any plane cutting the ball with the center strictly on the near side. For each reflected pair place the larger density on the near side. This preserves the support constraint and entropy. For points $x,y$ on the near side the same-side attraction exceeds the cross attraction strictly away from the plane. In the four-term pair integral the part depending on the ordering is half this positive difference times $(\rho(x)-\rho(x^*))(\rho(y)-\rho(y^*))$, with stars denoting reflection. Ordering replaces the product by its absolute value. A positive-measure set of the differences is strictly positive because the reflected point lies outside the ball. Any negative differences of positive measure would strictly increase $Q$, impossible. Now move the plane to the center from either side and use continuity inside. This gives invariance under every central reflection, hence radiality.

Use radius $r=100|q|\in[0,100]$ with $d\nu=3r^2dr/100^3$. Continue to use $\rho$ for the density relative to $\nu$, and $\mathbb E_\rho$ for integration against it. The angular integral gives
$$
 K(r,s)=\frac{2}{\sqrt{1+(r+s)^2}+\sqrt{1+(r-s)^2}},\quad
 a(r)=K(r,0)=\frac1{\sqrt{1+r^2}},\quad
 U=K\rho,\quad Q=\mathbb E_\rho U.
$$
The kernel decreases strictly in each nonnegative radius (strict convexity of the square root function $x\mapsto\sqrt{1+x^2}$ in the denominator). In particular $K\le\min(a(r),a(s))$. It is positive semidefinite. The unaveraged kernel is a positive Laplace mixture of Gaussian kernels by the gamma integral, and averaging their feature vectors on spheres gives the shell kernel. Write $K(r,s)=\langle v(r),v(s)\rangle$ in a real Hilbert space, $V=\mathbb E_\rho v$, $u=U(0)=\mathbb E_\rho a$. Then $Q=\|V\|^2$, $u=\langle V,v(0)\rangle$, $\|v(0)\|=1$.

## 3. The estimates used on the cooling interval

Define $\gamma=u/\theta$, $g=U/u$. Then $a\le g\le\min(1,a/u)$ and $g$ decreases. Indeed $J(r,s)=K(r,s)/a(s)$ increases in $s$ from $a(r)$ to 1. With $R_1=r^2$ and $z=1/(1+s^2)$,
$$
 J^{-2}=\tfrac12(1+R_1 z+\sqrt{(1-R_1 z)^2+4R_1 z^2}).
$$
The derivative in $z$ is nonnegative by differentiation, using $\sqrt{\cdots}\ge|1-R_1 z|$. For a Gibbs solution we have
$$
 g(r)=\frac{\int J(r,s)a(s)e^{\gamma(g(s)-1)}d\nu(s)}{\int a(s)e^{\gamma(g(s)-1)}d\nu(s)},\qquad
 D=-2E=u(\mathbb E_\rho g-3/\gamma).
$$

**Certificate A** (Section 5). For $.378\le D\le .438$ every such solution satisfies
$$
 17.40\le\gamma\le17.95,\quad .64\le u\le .76,\quad
 \mathbb E_\rho (a-.7)^2>.06,\qquad \mathbb E_\rho a^2\le c u.
$$
Here $c=\lceil .95\cdot 2^{52}\rceil/2^{52}$. Also, for **any** convex combination $g_*$ of the possible normalized fields, independently of the law used for averaging,
$$
 \mathbb E_\rho [K(r,r)-a^2+(c-2a)(g_*-a)]<.034. \tag{1}
$$
In particular $.034<.64/17.95\le\theta\le .76/17.4<.044$ and $\operatorname{Var}_\rho a>.06-.06^2=.0564$.

## 4. Secant uniqueness, then the sign of the heat capacity

Suppose two solutions at the same energy satisfy Certificate A. Use bars for arithmetic means, $\delta$ for differences and $\mu=\bar\rho$. Put $I=\int(\delta\rho)^2/\mu\,d\nu$. Symmetrized relative entropy gives
$$
 I\le\int \delta\rho\log(\rho_1/\rho_2)d\nu
   =\frac{\bar\theta}{\theta_1\theta_2}\|\delta V\|^2
     -\frac{3(\delta\theta)^2}{2\theta_1\theta_2}.
$$
The inequality follows from $(x-y)\log(x/y)\ge2(x-y)^2/(x+y)$. The identity uses $\langle\bar V,\delta V\rangle=3\delta\theta/2$. The component along $\bar V$ costs at most the subtracted term, since $\|\bar V\|^2\ge\bar u^2>3\bar\theta/2$. For the orthogonal projection $P$ off $\bar V$,
$$
 \|P\delta V\|^2\le I\,\mathbb E_\mu\|Pv\|^2
 \le I\,\mathbb E_\mu\|v-a\bar V/\bar u\|^2.
$$
With $g_*=\bar U/\bar u$ (a convex combination with weights proportional to $u_i$), the last expectation is
$$
 \mathbb E_\mu[K(r,r)-a^2-2a(g_*-a)]
     +\frac{\mathbb E_\mu a^2}{\bar u}\mathbb E_\mu(g_*-a)<.034
$$
by (1) and $g_*\ge a$. Since $.034\,\bar\theta/(\theta_1\theta_2)<1$, we have $I=0$. This excludes even a second radial Gibbs state in the indicated energy strip.

For regularity work with continuous normalized radial densities, on the zero-integral tangent space. The fixed-point map above is analytic where $\theta>0$. Its density derivative is compact by continuity of $K$ and the finite-rank normalization and temperature terms. If a variation $\eta$ is fixed by that derivative at fixed $E$, then
$$
 \int\eta^2/\rho\,d\nu=\|\delta V\|^2/\theta-3(\delta\theta)^2/(2\theta^2),
 \quad \langle V,\delta V\rangle=3\delta\theta/2,\quad
 \delta V=\int v\eta\,d\nu .
$$
This follows by differentiating the log Gibbs equation. The identical projection bound at a single density forces $\eta=0$. The Fredholm alternative and analytic implicit function theorem give an analytic solution locally. Nearby maximizers converge also uniformly by their Gibbs formula and uniform convergence of potentials under weak convergence. Thus this solution is the maximizer on the interior, and $S'=1/\theta$ by stationarity.

Now vary the density along $\eta=(a-u)\rho$, with energy $E(t)=E-t\langle V,\delta V\rangle$. This is feasible for small signed $t$, with $\theta'(0)=0$ along the trial and $\theta''(0)=2\|\delta V\|^2/3$. The trial entropy has second derivative
$$
 -\operatorname{Var}_\rho a+\|\delta V\|^2/\theta
 \ \ge\ \operatorname{Var}_\rho a\,(\operatorname{Var}_\rho a/\theta-1)>0
$$
by projection on $v(0)$. Also $\langle V,\delta V\rangle=\operatorname{Cov}_\rho(U,a)>0$ since both functions strictly decrease. At zero the trial touches $S(E(t))$ from below. Hence $S''>0$. The closed interval claimed in Section 1 lies inside the certified strip. The stated bounds on $T=100\theta$ follow immediately.

## 5. Verification of Certificate A

Here and below bounds include both ends of every numerical bin. For positive $D$, $\gamma>3$ and $u\ge .37/(1-3/B_0)$ in a bracket $[A_0,B_0]$ for $\gamma$, using $D\ge .378$. Use $1/B_0=0$ for the final tail. Initialize the lower and upper bounds on $g$ from Section 3. At grid points write them as $L_j,H_j$. On a bin $[r_j,r_{j+1}]$ use $L_{j+1},H_j$. Tightening by monotonicity is allowed.

For fixed decreasing $g$, tilting a positive measure by $\exp(t(g-1))$ makes the expectation of any increasing observable nonincreasing in $t$, by the covariance identity. Thus for the lower update at any $r$ in the formula for $g(r)$ use $t=B_0$, for the upper use $t=A_0$. At these endpoints we keep the same unknown $g$. The possible bin weights lie between
$$
 \Delta_j a(r_{j+1})e^{t(L_{j+1}-1)},\quad
 \Delta_j a(r_j)e^{t(H_j-1)},\qquad
 \Delta_j=r_{j+1}^3-r_j^3 .
$$
Use the left and right values of $J(r,\cdot)$, respectively. Over independent weight intervals the minimum weighted mean of increasing data is found by starting at all lower weights and increasing weights to their upper ends from left to right until the next datum is at least the current mean. Indeed at the final mean all data below it have upper weights and all above it lower weights, which minimizes the centered sum. Reverse for maxima. Intersect with previous bounds and repeat 14 times. In the infinite tail omit the lower update. An empty intersection excludes the bracket.

For $\mathbb E_\rho a$ and $\mathbb E_\rho g$ use the same procedure without $a$ in the weights, reversing the tilt endpoints because the observables decrease. Use 1 as an upper bound for the tail. The resulting bounds on $D=u(\mathbb E_\rho g-3/\gamma)$ may be clipped at zero since we seek positive $D$. The certificate checks disjointness from $[.378,.438]$ on every bracket except $[17.40,17.95]$. Its printed bracket endpoints use hundredths with a terminal zero denoting infinity. The displayed $u,D$ enclosures use units of $10^{-5}$.

In the remaining bracket take the lower weight at $B_0$ and the upper at $A_0$, without $a$. For each of the three tests use a binwise upper bound on the integrand minus its target, changing the sign for the variance test. Sum positive terms with upper weights, negative ones with lower weights. For (1) take the upper diagonal kernel at the left endpoint, subtract a lower bound on $a^2$, and maximize the remaining product by using the upper coefficient and either the upper or lower bound for the nonnegative $g_*-a$, according to the sign. This works for every field in the common enclosure.

**Arithmetic.** Radii are integers in units of $1/4096$, with 128 bins up to $1/2$ and 128 per doubling truncated at 100. The other scale is $2^{52}$. Each square root starts with a guess, then its floor is proved by squaring integers. A root plus one unit is an upper bound. Products, divisions and weight limits round outwards. The exponential is computed on a negative argument of magnitude at most $22/256$ using the degree-12 alternating series with interval Horner evaluation and subtracting one final unit on the low side (the next term is smaller). Eight squarings complete it. Stored volume weights sum to at most $16(409600)^3<2^{60}$. Root radicands are below $2^{121}$, kernel numerators below $2^{113}$ and weighted sums below $2^{116}$. Denominators used for ratios are checked positive. The program uses 128-bit products and signed accumulators where needed.

## 6. A forbidden interaction level forces a transition

Set $q_*=.0215$. The following three tests form **Certificate B**.

1. For $Q=q_*$ every radial law has $H>.990$.
2. At $e=-.30$ no law with $Q\le q_*$ maximizes among radial laws.
3. At $e=-.095$ no law with $Q\ge q_*$ maximizes among radial laws.

For the first test to rule out a maximizer at **every** energy we use two radial laws. Their rigorous bounds from **jump.cpp** are
$$
 (Q_{\rm gas},H_{\rm gas})\in[.01626,1]\times[0,.4379],\qquad
 (Q_{\rm core},H_{\rm core})\in[.03715,1]\times[0,1.9535].
$$
Use the displayed lower $q_i$ and upper $h_i$ as conservative trial parameters. At $e=-.216$ both satisfy
$$
 \tfrac32\log\frac{q_i-.00432}{q_*-.00432}>h_i-.990.
$$
For higher energy the gas comparison only improves since $q_{\rm gas}<q_*$, and for lower energy the core comparison only improves since $q_{\rm core}>q_*$. This excludes the level even if a third phase exists. Each trial is a step density in the stated shells. Floating-point fitting only chooses nonnegative integer bin masses of checked sum $2^{40}$. The program bounds $Q$ from below by the outer-radius kernel in each product bin, and $H$ from above by the sum of mass times log of mass over a lower volume fraction. It checks the comparisons afresh.

By compactness (Section 2), the sets of energies in $[-.30,-.095]$ admitting a maximizer with $Q\ge q_*$ and with $Q\le q_*$ are closed. They cover the interval and are nonempty by the endpoint tests. At a common point $e_t$ in its interior there are thus maximizers strictly on both sides of the forbidden level. Each fixed spatial law contributes a smooth entropy curve near that point of slope $3/[100(2E+Q)]$ in $e$. The right derivative of their upper envelope is the maximum active slope, the left derivative the minimum. Indeed use a maximizer at the point for one bound on the difference quotient, a maximizer at the displaced point for the other, and take weak limits using the local positive temperature bound. The distinct slopes give the strict jump.

## 7. Bounding all radial laws

For each mass cell described below the certificate tries positive integer slopes $b$. The upper bound to be computed is on
$$
 b(Q-q_*)-H . \tag{2}
$$
For test 1 it must be less than $-.990$. For tests 2 and 3 put $d=2E$, use the core trial for test 2 and the gas trial for test 3, and require an upper bound strictly below
$$
 -h_i-\tfrac32\log\frac{q_*+d}{q_i+d}
 -\sup_{q}\left\{\tfrac32\log\frac{q+d}{q_*+d}-b(q-q_*)\right\}. \tag{3}
$$
Here $q+d>0$ and $q\le q_*$ for test 2, $q\ge q_*$ for test 3. This implies the strict comparison by substituting $q=Q$. The supremum is zero if the stationary point $q+d=1.5/b$ lies outside the half-range. Otherwise it equals $1.5\log(1.5/[b(q_*+d)])-1.5+b(q_*+d)$. Slopes can differ across tests and cells.

Use shells $[r_j,r_{j+1}]$, $0\le j<n$, with mass $p_j$, volume fraction $w_j$, and cumulative mass $t_j=\sum_{i\le j}p_i$. Denote outward upper approximations to $a(r_j)$ by $a_j$, and write $d_j=a_j-a_{j+1}\ge0$. By $K\le\min(a(r),a(s))$ and entropy contraction under binning,
$$
 Q\le a_n+\sum_{j=0}^{n-1}d_j t_j^2,\qquad
 -H\le \sum_j p_j\log(w_j/p_j).
$$
Indeed the minimum of two step weights is their common baseline plus the increments for which both observations are inside. Levels $r_k=7,r_l=16$ divide the shells into inner, middle and outer groups. Put $m=t_{k-1}, M=t_{l-1}, z=M-m$.

For inner shells let $F(x)$ maximize their terms $\sum(bd_jt_j^2+p_j\log(w_j/p_j))$ conditional on inner mass $x$. For the outer shells define $G(x)$ similarly at exterior mass $x$, expressing $t_j=1-\sum_{i>j}p_i$. In the middle use $t_j^2\le m^2+(m+M)(t_j-m)$. Interchange sums and apply finite Gibbs maximization at total mass $z$. Thus (2) is bounded above by
$$
 b(a_n-q_*)+F(m)+G(1-M)+b(a_k-a_l)m^2+z\,L(m+M)-z\log z, \tag{4}
$$
$$
 L(y)=\log\sum_{j=k}^{l-1}w_j \exp(b y(a_j-a_l)).
$$
Use $0\log0=0$. No monotonicity of the density is needed.

## 8. Continuous masses from finite recursions

For either side start at its end and grow toward the middle. For any prefix on that side its optimum $F_0(x)$ has $F_0(x)+x\log x$ convex in $x$. In fact write the bin masses as $x$ times a probability vector. Each squared cumulative mass is the square of an affine function of $x$, and after adding $x\log x$ the entropy terms are linear. Take a supremum. For interpolation between $a_0$ and $b_0$ the chord error of $x\log x$ is at most
$$
 \frac{(x-a_0)(b_0-x)}x\le(\sqrt{b_0}-\sqrt{a_0})^2.
$$
This follows from $\log t\le t-1$ applied to the endpoint ratios to the mean $x$, with continuity at zero. Thus $F_0$ is bounded above by its linear interpolant plus this allowance.

Use $N=900,\ X=N^2$, with nodes $i^2/X$. Store upper values at these nodes. When adding an inner shell at new mass $x$, maximize the old value at $y$ plus $(x-y)\log(w_j/(x-y))$ over $0\le y\le x$, then add $bd_jx^2$. For an outer shell add $bd_j(1-y)^2$ **before** the maximization, since $y$ was the mass strictly outside. This modified old value still obeys the convexity rule. Initialize directly at the first shell. Interpolate the old values linearly with error $1/X$ and the increment entropy linearly on the integer mesh $h/X$, also with error $1/X$. These two allowances are added at each update.

Here is why the fast search in **rec** is valid. Work in integer abscissas scaled by $X$. For any old segment the linear interpolant has constant slope. The increment array is checked concave after rounding, so its piecewise-linear interpolant minus this slope times the increment is maximized at a grid peak found by binary search, clamped to the feasible increment interval. At node $x$ all segment endpoints and this clamped peak are integral in these units. The maximum on the segment is therefore computed by an exact rational comparison, keeping the denominator $2j+1$ of the old segment. For $y_2>y_1$ the advantage of using $y_2$ over $y_1$ is nondecreasing in $x$ wherever both are feasible, by concavity of the increment function. New feasible $y$ enter on the right. Hence a leftmost maximizing segment is nondecreasing with the output node, including ties at shared boundaries. The divide-and-conquer search keeps this optimizer. Upward rounding of its value takes place after selection.

Interpolate each completed side onto the mesh $1/P$ with $P=1000$, adding $1/X$ once. Test all closed cells $[i,i+1]\times[j,j+1]$ in units $1/P$, $0\le i\le j<P$, intersected with $m\le M$. Use one slope per cell for each test, taking the maximum over its three or four vertices. To justify the allowance, the smooth middle expression $b(a_k-a_l)m^2+z L(m+M)$ is separately convex on the triangle. Indeed $0\le L'\le b(a_k-a_l)$ and $L''\ge0$, and the diagonal restriction is convex too. Interpolate in $m$ then $M$. In a diagonal cell first interpolate between the left edge and the diagonal at fixed $M$, then along those lines. This represents $(m,M)$ as the mean of vertices and majorizes the smooth expression. Each side costs at most $1/P$ by the chord bound. For $-z\log z$ the vertex values of $z$ range over an interval of length at most $2/P$, so its loss is at most $2/P$ by the same bound and concavity. Thus $4/P$ suffices. The counters in **checks.txt** reach zero separately for all three tests over all 500500 cells.

## 9. Arithmetic of Certificate B

* The grid grows from zero by $\lfloor\max(R,r_{\rm int})/400\rfloor$ units, $R=2^{18}$ units per radius, truncating at $7,16,100$. Trial laws use 800 instead of 400. Roots are checked as in Section 5 with scale $B=2^{42}$. Rounding shell weights $a_j$ upwards before differencing majorizes the step kernel itself.
* Logs of rational ratios use powers of two to reduce to $[1,2]$. For such $x$ sum $2\sum_{k=1,3,\ldots,33}t^k/k$ downwards, $t=(x-1)/(x+1)\le1/3$, on scale $2^{56}$. The omitted tail is at most $2(1/3)^{35}/(35(1-1/9))$. Each power loses fewer than five internal units (initial error at most one, squared factor error at most two, propagated with factor at most $1/9$ and one product rounding). The total before reducing to scale $B$ loses less than 300 internal units. Thus adding two units on scale $B$ to the lower log of 2 is safe for negative shifts. Upper logs use reciprocal ratios. For middle exponentials the tested slopes and cells ensure arguments at most 10. Divide by 256 upwards, sum the positive Taylor series to degree 12 upwards and add one unit at scale $B$ for the tail, then square eight times upwards.
* Values in the recursion use units $1/(2^{26}X)$. Shell entropies, linear terms and positive square terms are rounded upwards. Input volumes are rounded upwards for entropy upper bounds, downwards when bounding trial $H$ from above. Thresholds are rounded conservatively. The final comparison is strict. Only slopes with $b(i+j+2)\le120P$ are attempted on a cell.
* For size checks, cubes are below $2^{75}$, their shifts by 52 bits below $2^{127}$, trial kernel sums below $2^{123}$ and log normalization inputs are checked before a 56-bit shift. The side objectives in physical units have magnitude below 200 (the smallest shell volume exceeds $e^{-40}$, the summed square weights are at most 120 for the slopes reached, and all interpolation allowances together are below .01). Even the sum of the absolute contributions in (4) fits in signed 64 bits at the indicated scale. Segment numerators use checked differences with factor at most 1799. Products for divisions use 128 bits. The arithmetic certificates are finite sufficient inequalities. They do not assume convergence of a discretized variational problem.
