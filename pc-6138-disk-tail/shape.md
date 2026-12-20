# From the comparison to the macroscopic droplet

[Theorem and notation](proof.md) · [Proof of (8)](comparison.md)

## 5. Defect coercivity and all-particle compactness

The pair energy is bounded below by $-C N$ by packing and (2), or by (8) together with $D\le C N$. The potential tends to zero. Finite minima are attained by induction. Two attained smaller minima can be placed at finite nonoverlapping distance to get strict binding because the tail is negative. For a minimizing sequence of fixed size, pass to a subsequence where all distances converge in $[0,\infty]$. More than one class of mutually bounded distances contradicts strict binding, by splitting into the classes. With one class, translate and use lower semicontinuity. The induction starts with a single point.

Write $B_m$ in this section for the centered disk **of area** $m$. The [Riesz rearrangement inequality, Theorem 4.1](https://www.math.toronto.edu/almut/rearrange.pdf#page=33) applied to the interaction inside a set $U$ yields
$$
 \mathcal D_W(U)=P_W(U)-P_W(B_{|U|})\ge0 .
$$
Also $|P_W(U)-P_W(V)|\le 2\|W\|_1|U\triangle V|$ by changing the two indicators separately. The concentric disks of areas $|\Omega|$ and $aN$ differ in area by at most $C D$. Therefore (8), including the factor one half for unordered pairs, gives for all admissible $X$
$$
 E(X)\ge eN + \frac{\epsilon}{2a^2}
 \big[P_W(LB)+\mathcal D_W(\Omega)\big]
 + (1/2-C_W'\epsilon)D . \tag{12}
$$
Choose $\epsilon_0$ to make the coefficient of $D$ at least $1/4$.

For the upper bound choose the $N$ nearest lattice sites to zero, breaking ties arbitrarily. The lattice point count in a radius-$r$ disk is trapped between areas of disks of radii $(r-1)_+$ and $r+1$, divided by $a$, by the fundamental cell tiling. Thus the cutoff radius differs from the radius of $LB$ by $O(1)$. Except within a fixed-width annulus all occupied stars are full and unstretched. The annulus has $O(L)$ sites by packing. The short energy is $-3N+O(L)$ and $D=O(L)$. The union of unit disks differs from $LB$ only within another fixed-width annulus, since the lattice covering radius is below one. Consequently (8) and the same Lipschitz bound give the upper bound in (3). The lower bound follows from (12) and $D\ge cL$. Every minimizer satisfies
$$
 D\le C L,\qquad \mathcal D_W(\Omega)\le C L. \tag{13}
$$

The neighbor graph of a minimizer is connected. Otherwise translate one connected component relative to the rest in a small open disk of translations. Cross distances stay strictly above $1+h$. The translation Laplacian of the cross energy is strictly negative by (2), impossible at a local minimum. This is the superharmonicity argument of [#3140](https://github.com/OpenRSI-Foundation/physics-commons/issues/3140). The unit disks therefore form a connected set. Its projection on a diameter axis is an interval covered by the projection of its boundary, by taking the top point on each transverse fiber. Thus its diameter is at most its boundary length, bounded by (7) and (13). This step uses exact minimality.

Translate and set $F_N=\Omega/L$. These sets are contained in one fixed ball, have area $a+O(1/L)$ and uniformly bounded perimeter. Their indicators are precompact in $L^1$ by the BV compactness theorem. Equivalently their $L^1$ translation increments are bounded by perimeter times translation length, so apply the translation compactness criterion. A subsequential limit is an indicator by passing to almost everywhere convergence. Lower semicontinuity of variation gives finite perimeter. For every bounded Lipschitz $\varphi$, with the same translations for sites and cells,
$$
 \left|\frac1N\sum_i\varphi(x_i/L)-a^{-1}\int_{F_N}\varphi\right|
 \le C\left(\frac{D}{N}\|\varphi\|_\infty+
             \frac1L\operatorname{Lip}(\varphi)\right). \tag{14}
$$
Indeed replace each clipped cell by its center, then its area by $a$ using (6). This proves the density and mass assertions.

## 6. Why infinite first moment selects a disk

Let $k_t(z)={\bf1}_{|z|<t}$, $J_t(U)=P_{k_t}(U)$ and $\alpha(F)=\inf_b |F\triangle (B_{|F|}+b)|$. At every radius, rearrangement gives $\mathcal D_{k_t}\ge0$. By layer decomposition,
$$
 \mathcal D_W(U)=\int_0^\infty (-W'(t))\mathcal D_{k_t}(U)\,dt . \tag{15}
$$
Both cut integrals are finite and the weight is nonnegative. In particular, discarding any scales gives a lower bound. Tonelli gives $\int_0^\infty t^3(-W'(t))dt=3\int_0^\infty r^2W(r)\,dr$, also for infinite values.

We give the quantitative local estimate needed at the borderline. Uniformly for sets $F$ of area $m\in[a/2,2a]$ and bounded perimeter as in Section 5, and $0<r\le1$,
$$
 \frac{\mathcal D_{k_r}(F)}{r^3}\ \ge\ c\,\alpha(F)^2-C\sqrt r . \tag{16}
$$
Here are details. If $v={\bf1}_F$, then
$$
 \frac{J_r(F)}{r^3}=\frac12\int_{|z|<1}
               \frac{\|v(\cdot+rz)-v\|_1}{r}\,dz.
$$
Smooth $v$ with a nonnegative unit-mass compactly supported smooth mollifier of width $\delta=\sqrt r$, obtaining $u$. Convolution reduces these increments, $\|u-v\|_1\le C\delta$ by the translation bound, and $\|D^2u\|_1\le C/\delta$ by differentiating the mollifier once and $v$ once. First-order Taylor expansion in $L^1$ from below therefore gives
$$
 \frac{J_r(F)}{r^3}\ge \frac23 \int |\nabla u|-C r/\delta .
$$
The constant is $\frac12\int_{|z|<1}|z_1|dz=2/3$. For any disk the reverse bound without the error holds with its perimeter, by the directional variation bound for translation increments. That bound follows by integrating the directional derivative for smooth approximations of the indicator.

Write $G_\tau=\{u>\tau\}$ and $b_\tau=|G_\tau\triangle F|$. Then $\int_0^1 b_\tau\,d\tau\le C\delta$. By the [quantitative isoperimetric inequality of Fusco, Maggi and Pratelli, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n3-p06.pdf#page=3),
$$
 \operatorname{Per}(G_\tau)\ \ge\
 \operatorname{Per}(B_m)+c\,\alpha(F)^2-C b_\tau .
$$
Indeed for $b_\tau\le a/4$ the level-set area stays in a fixed positive compact interval, the disk perimeter changes by $O(b_\tau)$, and $\alpha(G_\tau)\ge\alpha(F)-2b_\tau$ by nesting concentric disks. The asymmetries are bounded in this range. For $b_\tau>a/4$ enlarge $C$ so that the right side is nonpositive. Coarea for $u$ and the disk bound now give (16).

Use $\mathcal D_{k_t}(\Omega)=L^4\mathcal D_{k_{t/L}}(F_N)$ in (13)–(16). For $1<K\le L$ this yields
$$
 c\,\alpha(F_N)^2\int_1^K t^3(-W'(t))\,dt
 \ \le\ C+C\int_1^K t^3(-W'(t))\sqrt{t/L}\,dt. \tag{17}
$$
For any fixed $K$ the second term tends to zero. If the radial first moment diverges, let $K\to\infty$ after taking a limit superior in $N$. Hence $\alpha(F_N)\to0$. For $s=3$ take $K=L$ directly. The integral on the left is $3\log L$ while the error integral stays bounded. This proves the critical rate in (4), since changing the disk area to $a$ costs $O(L^{-1})$. The same area adjustment and (14) give full-sequence convergence after translation.

## 7. Rates below the borderline and energy coefficients

For $2<s<3$ use a different lower estimate. Let $M L$ exceed the diameters of $\Omega$ and the disk of equal area, with $M$ fixed and $ML\ge1$. For the extension in Section 1,
$$
 W(r)=\lambda\big((ML)^2-r^2\big)_+ + W_0(r),\qquad
 \lambda=\tfrac{s}{2}(ML)^{-s-2},
$$
where $W_0$ is nonnegative and nonincreasing. Indeed $-W'(r)\ge2\lambda r$ below $ML$ by the explicit derivative on either side of one, and $W_0$ tends to zero. Apply rearrangement to the remainder. In the quadratic term all pairs are in range. Using $\iint_{U\times U}|x-y|^2=2|U|\int_U|x-\bar x_U|^2dx$, where $\bar x_U$ is the centroid, gives
$$
 \mathcal D_W(\Omega)\ge 2\lambda |\Omega|\, L^4
 \left(\int_{F_N}|x-\bar x_{F_N}|^2dx-\int_{B_m}|x|^2dx\right),
 \quad m=|F_N|.
$$
For an equal-area disk centered at the centroid, if the symmetric difference has area $2b$, removing $b$ from the inside and adding it outside costs at least $b^2/\pi$ in inertia. By monotonicity of squared radius the minimum is attained by removing and adding the two adjacent concentric annuli, each contributing $b^2/(2\pi)$ relative to the boundary value of the squared radius. Thus the parenthesis is at least $\alpha(F_N)^2/(4\pi)$. By (13) the left side is $O(L)$ while the resulting lower bound is $c L^{4-s}\alpha(F_N)^2$. This proves (4) for $2<s<3$.

Finally, the missing area of a disk of radius $b_0 L$ under translation by distance $t$ is $A_L(t)=|LB\setminus(LB+t e_1)|$, where $b_0=\sqrt{a/\pi}$. For $t\le b_0 L$ it equals $2b_0 L t+O(t^3/L)$ by integrating the overlap derivative $\sqrt{4b_0^2L^2-t^2}$. For all $t$ it is $O(\min(Lt,L^2))$. Therefore
$$
 P_W(LB)=2\pi\int_0^\infty t W(t) A_L(t)\,dt .
$$
For $2<s<3$ replacing the kernel below one by the exact power costs $O(L)$ and dilation gives the first coefficient in (5). At $s=3$, the interval $1<t<b_0L$ gives $4\pi b_0 L\log L+O(L)=2\operatorname{Per}(B)L\log L+O(L)$. The other intervals contribute $O(L)$. For $s>3$ the first moment is finite, so $P_W(LB)=O(L)$. Applying (3) proves (5).

## 8. Robustness to almost minimal energies

For powers $2<s\le3$ put $S=L^{4-s}$ below three and $S=L\log L$ at three. Let $\eta=E(X)-E_N\ge0$ for any admissible configuration. Then, for $L\ge2$,
$$
 \inf_b |F_N\triangle(B+b)|^2 \ \le\ C\frac{L+\eta}{S} . \tag{18}
$$
Here the square is of the area of the symmetric difference, and $F_N=\Omega/L$ with no assumed diameter bound. Thus $\eta=o(S)$ still gives the disk limit for the empirical probabilities after translations by (14). This does not control the most distant particle. For example, moving a single particle arbitrarily far costs at most a constant by packing and (2).

Indeed (12) and the upper bound in (3) give $D+\mathcal D_W(\Omega)\le C(L+\eta)$. We may assume $\eta\le S$, since the area is bounded by $\pi$ and the remaining case is trivial. For all sufficiently large $L$, the area $m$ of $F_N$ lies in $[a/2,2a]$, with $|m-a|\le C(L+\eta)/L^2$, and $\operatorname{Per}(F_N)\le C(1+\eta/L)$. The area adjustment and the cost in (14) are bounded by $C(L+\eta)/L^2$. Bounded $L$ can be covered by increasing $C$.

At $s=3$ the negative error in (16) is bounded by $C(1+\operatorname{Per}(F_N))\sqrt r$ without a uniform perimeter assumption. Both smoothing errors used there are linear in perimeter and the constants in the level-set comparison depend only on the area range. Thus (17) with $K=L$ gives $\alpha(F_N)^2\log L\le C(1+\eta/L)$.

For $2<s<3$ choose a fixed large $M$. Replace the full inertia in Section 7 by
$$
 I_M(F)=\iint_{F\times F}\min(|x-y|^2,M^2)\,dx\,dy .
$$
For all measurable $F$ of area $m$ in the indicated interval,
$$
 I_M(F)-I_M(B_m)\ \ge\ c\,\alpha(F)^2 . \tag{19}
$$
To check this, take $M$ larger than all the disk diameters so $I_M(B_m)=m^3/\pi$. The case $I_M(F)> m^3/\pi+1$ follows from $\alpha(F)\le2m$. Otherwise by averaging there is $x\in F$ with integral in the second variable bounded by a fixed constant, independent of $M$. At least $m/2$ lies within $M/10$ of $x$ once $M$ is large. Keep the part $G$ of $F$ within $M/2$ of $x$ and write $l=m-|G|$. The truncation is inactive on $G\times G$. Between the inner $M/10$ ball and the removed part the truncated kernel is at least $(2M/5)^2$. Thus by the annulus bound of Section 7,
$$
 I_M(F)\ge (m-l)^3/\pi + c\,\alpha(G)^2 + m(2M/5)^2 l .
$$
The constants are uniform since $|G|\ge m/2$. The lost disk term costs at most $C l$, absorbed with room to spare by the last term. As $\alpha(F)\le\alpha(G)+2l$ and $l$ is bounded, this proves (19). Using the same kernel decomposition as in Section 7 now gives
$$
 \mathcal D_W(\Omega)\ge \lambda L^6[I_M(F_N)-I_M(B_m)]\ge c L^{4-s}\alpha(F_N)^2 .
$$
The constant part cancels by equal areas. Together with the area adjustment this proves (18).

[Internal audit and prior results](review.md) · [Reproduction](README.md)
