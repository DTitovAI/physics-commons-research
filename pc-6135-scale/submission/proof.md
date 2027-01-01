# A cumulative Laplace criterion for planar crystallization at arbitrary coupling

Denis Titov · Physics Commons [PC-6135](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6135)

For the additional direct stability result with an arbitrary smooth short-range change, see [the direct-space theorem](robust.md) and its [interval lemma](window.md). It uses the Gaussian excess identity below.

## 1. Question and conclusions

Which changes to a repulsive core and an attractive well preserve a crystal in the plane at zero temperature? We take arbitrary finite sets of distinct points in free space, without imposing a lattice, density or boundary shape. The result below gives a sufficient test, including interactions whose Laplace densities change sign repeatedly. The changes need not be small. [Examples and constants](families.md) include

* the exact uncorrected central profile of [#15269, supplement §5](https://github.com/DTitovAI/physics-commons-research/blob/510783b67836b3a8a10f4f0dd1456375f33314e5/pc-6135-transport/family.md), now at every coupling $c\ge0$, and an infinite-dimensional neighborhood in a **spectral** norm,
* the pressure-corrected model of §1 of that supplement for at least $0\le c\le10^{-3}$, with spacing one,
* a 12–6 interaction plus any finite sum of attractions $-c/(r^s+b^s)$ with $2<s\le4$, $b>0$, $c\ge0$, at unrestricted strength,
* a separate example with a sign-changing tail of order $r^{-3}$, including a lower bound on the excess of every finite configuration.

The central estimate compares **finite** energy excesses at the same spacing. It transfers known local order, and for the examples even the sharp order of the surface energy. We use the Gaussian comparison of Sun and Hu and a pure-power crystallization result as prior theorems. The new argument is the cumulative sufficient condition, the comparison it gives for signed mixtures and the applications. [Checks and scope](audit.md) describe the inputs.

Write $\Lambda=\mathbb Z(1,0)+\mathbb Z(1/2,\sqrt3/2)$, $Z_j=\sum_{z\in\Lambda}'|z|^{-j}$, and omit zero in primed sums. For a potential $V$, spacing $d>0$ and $N$-point set $X$ put
$$
 E_V(X)=\sum_{i<j}V(|x_i-x_j|),\qquad
 e_V(d)=\tfrac12\sum_{z\in\Lambda}' V(d|z|),\qquad
 \Delta_{V,d}(X)= E_V(X)-N e_V(d).
$$

**Theorem.** Let $p>q>1$, $A,B>0$, $k=p-1$. Consider
$$
 V(r)=A r^{-2p}-B r^{-2q}-f(r^2),\qquad
 f(y)=\int_0^\infty e^{-ty}h(t)\,dt .
$$
The real measurable density $h$ may be signed. Assume $|h(t)|\le C\sum_j t^{u_j-1}$ for a finite list $1<u_j<p$. Require the following inequality almost everywhere on the positive axis,
$$
 H(T)=\int_0^T h(t)\,\frac{dt}{t},\qquad
 L_kh(T):=kH(T)-h(T)\ \ge0.                                      \tag{1}
$$
For finite attainment assume $V$ is strictly negative on intervals arbitrarily far out of arbitrarily large length. This includes eventual negativity.

There is a unique stationary triangular spacing $d$. It minimizes $e_V$ and is determined by the interaction alone. Put
$$
 A_0=\frac{q B Z_{2q}}{p Z_{2p}} d^{2(p-q)},\qquad
 U(r)=A_0r^{-2p}-Br^{-2q}.
$$
Then $0<A_0\le A$, and for **all** finite $X$
$$
 \boxed{\ \Delta_{V,d}(X)\ \ge\ \Delta_{U,d}(X)\ \ge0.\ }           \tag{2}
$$
In particular $V$ is stable, has finite minimizers for every $N$, and the minimum is $Ne_V(d)+o(N)$. For every sequence with $N\to\infty$ and $\Delta_{V,d}=o(N)$ the fraction of centers outside any given local weak neighborhood of the rotated copies of $d\Lambda$ tends to zero. In particular from every sequence of exact minimizers one can choose particle centers and a subsequence for which the unscaled translated counting measures converge locally weakly to a rotated $d\Lambda$. Its full translation group is that lattice.

## 2. Two Gaussian facts

Write $n=|z|^2$ on the triangular lattice, counting multiplicities. Let $\Theta(u)=\sum' e^{-un}$, $P(u)=u\sum'n e^{-un}$.

**Prior Gaussian comparison.** For each finite configuration $Y$ of distinct points, the function
$$
 G_Y(u)=\frac{\sum_{i\ne j} e^{-u|y_i-y_j|^2}-N\Theta(u)}{P(u)}
$$
is nondecreasing on $u>0$. This is the pressure comparison in [Sun–Hu, implementation notes](https://github.com/feixukeji/lennard-jones-crystallization/blob/a150616d6f52def189735c6cf5b103e5a0f261b0/anc/lean/STATUS.md#L45-L64), with the factor two fixed by our ordered Gaussian sum. See [Rep.lean](https://github.com/feixukeji/lennard-jones-crystallization/blob/a150616d6f52def189735c6cf5b103e5a0f261b0/anc/lean/LJ/Gen/Rep.lean#L286-L318) for the derivative and the reduction to positivity. A second source for the inequality including the sign proof is [#12139, Part I §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/proof.md) and its [interval certificate](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/certificate.md). In those units $s=b|x|^2$ with $b=\sqrt3/2$. Taking $x=y/\sqrt b$ gives exactly this comparison.

**The decreasing factor.** For every $d>0$ the function $Q(t)=tP(d^2t)$ is positive and decreasing. At zero it tends to $L/d^2$ with $L=2\pi/\sqrt3$. Indeed $uP(u)=u^2\sum'n e^{-un}$ decreases termwise for $u\ge2$. For $u\le2$, lattice Poisson summation gives
$$
 1+\Theta(u)=\frac{L}{u}(1+\Theta(v)),\qquad v=L^2/u,
 \qquad uP(u)=L\big[1+\sum'(1-vn)e^{-vn}\big].
$$
The first identity follows from the dual triangular lattice with shortest vector $2/\sqrt3$ using Fourier phase $-2\pi i x\cdot\xi$. The last identity follows by differentiation. Each term $(1-vn)e^{-vn}$ increases with $v$ for $vn>2$, while $v$ decreases with $u$. All derivatives used here converge locally uniformly. Finally $Q(t)=d^{-2}uP(u)$ at $u=d^2 t$.

## 3. The signed comparison

Under (1), $H(T)/T^k$ is nonincreasing by differentiation and tends to zero at infinity by the power bounds. Thus $H\ge0$. In particular
$$
 \int_0^\infty P(d^2t)h(t)\,dt=-\int_0^\infty Q'(t)H(t)\,dt\ \ge0.      \tag{3}
$$
At zero $H(t)\to0$ and $Q$ is bounded, and at infinity $Q$ decays exponentially.

Consider first only a residual interaction $W(r)=a r^{-2p}-f(r^2)$ at a spacing $d$ such that $e'_W(d)=0$. Write
$$
 w(t)=\frac{a}{\Gamma(p)}t^k-h(t),\qquad
 D(T)=\int_0^T w(t)\frac{dt}{t}
     =\frac{aT^k}{k\Gamma(p)}-H(T).
$$
Then $\int_0^\infty P(d^2t)w(t)\,dt=-d e'_W(d)=0$. The crucial claim is
$$
 K(T)=-\int_0^T P(d^2t)w(t)\,dt\ \ge0\qquad(T>0).                    \tag{4}
$$
Here $D(t)/t^k$ is nondecreasing, and $w(t)-kD(t)=L_kh(t)\ge0$ almost everywhere.

* If $D(T)\le0$ then $D(t)\le0$ up to $T$. Consequently
  $$ \int_0^T Q D'=Q(T)D(T)-\int_0^T Q'D\ \le0. $$
* If $D(T)>0$ then $D(t)>0$ from $T$ onwards and $w(t)\ge kD(t)>0$ there almost everywhere. By stationarity, $K(T)=\int_T^\infty P(d^2t)w(t)\,dt>0$.

This proves (4) even when $w$ has infinitely many sign changes. For $Y=X/d$ the exact excess is
$$
 2\Delta_{W,d}(X)=\int_0^\infty G_Y(d^2t)P(d^2t)w(t)\,dt
 =\int_0^\infty d^2 G'_Y(d^2T) K(T)\,dT\ \ge0.                       \tag{5}
$$
For clarity, subtract $G_Y(d^2)$ using zero pressure, and integrate the derivative from $1$ to $t$, reversing the integral for $t<1$. The signed Fubini step is justified by the finiteness of
$\int |G_Y(d^2t)-G_Y(d^2)|P(d^2t)|w(t)|\,dt$, since the derivative is nonnegative. Near zero both $\Theta(d^2t)$ and $P(d^2t)$ are $O(1/t)$, the number of pairs is finite and all exponents in the density are positive. At infinity the minimum pair distance is positive when there are pairs. The lattice terms also have exponential decay. These arguments justify differentiation and summation used in the pressure identity as well.

## 4. Scale, attainment and local order

The assumptions give smoothness on $r>0$, a divergent repulsive core and decay at infinity. For each $j\ge0$, $|f^{(j)}(y)|\le C\sum_i\Gamma(u_i+j)y^{-u_i-j}$. Thus $e_V$ is smooth, diverges to positive infinity at zero and tends to zero at infinity. The contribution of $-f$ to $e_V$ has nonnegative derivative by (3), hence is nonpositive. It follows that $e_V$ takes negative values and has an interior minimum. At any stationary spacing $d$, $e'_U(d)=0$ by construction. Subtracting the two pressure equations gives
$$
 p(A-A_0)Z_{2p}d^{-2p}=\int_0^\infty P(d^2t)h(t)\,dt\ge0.
$$
Apply (5) with $a=A-A_0$ and use the pure-power theorem for $U$ to prove (2). We use [Sun and Hu, v2, Theorems 1.3–1.5](https://doi.org/10.5281/zenodo.25620121), which apply after fixed positive changes of length and energy unit. For instance the normalized Mie profile at exponents $m=2p,n=2q$ is $(nr^{-m}-mr^{-n})/(m-n)$. Its length unit becomes $(pA_0/(qB))^{1/(2p-2q)}$, and the remaining multiplier is positive. There is no assumption of a crystalline finite minimizer.

Taking large patches of any triangular lattice of spacing $l$ in (2) yields
$e_V(l)-e_V(d)\ge e_U(l)-e_U(d)$ by absolute lattice summability. The right side is strictly positive for $l\ne d$ by the two powers. Applying this to every stationary spacing proves uniqueness. For exact patch counts take a square of side $\lfloor\sqrt N\rfloor$ in lattice indices and complete to $N$ in at most two extra rows or columns. The frequency of each fixed offset tends to one. Patches at $d$ therefore give the matching upper bound $Ne_V(d)+o(N)$.

For fixed $N$ a minimizing sequence avoids collisions since the potential is bounded below and diverges at zero. Extract a subsequence on which every pair distance has a limit in $[0,\infty]$. Classes of finite limiting mutual distance converge, after translations and a further subsequence, to finite configurations. If several classes occurred, place any two of them so all cross-distances lie in a negative interval wider than twice the sum of their diameters. Repeat with the combined finite set until all are assembled. This strictly reduces the limiting energy, a contradiction. Thus one class attains the infimum. Inequality (2) also gives the required linear stability bound.

Finally, the pure-power local defect theorem bounds the number of defective sites in a fixed window with any fixed positive tolerance by a constant times $\Delta_{U,d}$, hence by that constant times $\Delta_{V,d}$. In the terminology of Sun and Hu, Definition 1.1, a regular site matches a rotated lattice patch to the tolerance, with no extra sites in the inner window. Choose growing radii outside the lattice shells and tolerances decreasing to zero, smaller than the distances from those radii to the nearest shells and than $d/4$. For each fixed test all but $o(N)$ sites pass. Diagonal selection with rotations in the compact group $SO(2)$ gives a subsequence and actual particle centers with the asserted local weak convergence. Any neighborhood of the orbit contains all such sufficiently accurate patches, by the same compactness argument. Since the limiting set is a lattice containing zero, its full translation group is precisely that lattice.

## 5. A quantitative transfer to the slow power

Write $g(t)=B t^{q-1}/\Gamma(q)+h(t)$ for the **whole** attractive density. A useful strengthening is available when for some $1<\alpha<p$ and $\eta>0$
$$
 L_k g(t)\ge \eta\,\frac{k-\alpha+1}{\alpha-1}\,
                   \frac{t^{\alpha-1}}{\Gamma(\alpha)}
 \quad\text{almost everywhere}.                                    \tag{6}
$$
Indeed $L_k$ of the unit power density $t^{\alpha-1}/\Gamma(\alpha)$ is precisely the factor multiplying $\eta$. Rewrite $V$ by reserving $\eta r^{-2\alpha}$ in place of $Br^{-2q}$, and apply (2) at the same $d$ with the remaining density. Thus if $|V(r)|=O(r^{-s})$ at infinity, $s=2\alpha$, then
$$
 \min_{\# X=N}\Delta_{V,d}(X)\asymp
 \begin{cases}
 N^{2-s/2}&2<s<3,\\
 \sqrt N\log N&s=3,\\
 \sqrt N&s>3.
 \end{cases}                                                       \tag{7}
$$
Constants can depend on the interaction. The lower bound for every $X$ follows from Sun and Hu, Theorem 1.5, at the reserved exponent. The upper estimate uses the patches above. For each nonzero offset $z$ at most $C\min(N,\sqrt N |z|)$ sites lack that offset, by counting strips at the boundary of the square and its $O(\sqrt N)$ extra sites. Sum the absolute interaction against this bound in unit annuli containing $O(j)$ offsets at radius $j$ by packing. The resulting sums have precisely the three upper orders in (7). The same bounds up to constants apply to the number of defects at each fixed window and tolerance **as upper bounds** by §4.
