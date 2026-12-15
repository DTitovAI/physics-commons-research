# Angular averaging for the two-electron Lieb–Oxford problem

Proposed mathematical supplement to OpenPhysics-Bench Problem 35. All estimates comparing a density with its spherical average below are independent of the value of the sharp radial constant.

## 1. Statement and effect on arbitrary pair laws

Let $a\ge0$ be a density on $\mathbb R^3$ of mass two in $L^1\cap L^{4/3}$. About a center $c$ write $b$ for its spherical mean, $h=a-b$, and $v=|\cdot|^{-1}*h$. Use
$$
 D(h)=\tfrac12\int hv,\qquad I(a)=\int a^{4/3},\qquad \eta=\tfrac12\int|h|.
$$
A balanced center and radius satisfy
$$
 \int_{|x-c|<R}a(x)\,dx=1,\qquad
 F_a(c,R)=\int (x-c)\min\{1,R^3/|x-c|^3\}\,a(x)\,dx=0.
$$

**Theorem 1.** The inequality
$$
 D(a)-D(b)=D(h)\le 1.255\,[I(a)-I(b)] \tag{1}
$$
holds if either

* the center and radius are balanced and $\eta\le 1/125$, or
* the degree-one harmonic vanishes on almost every sphere about $c$ and $\eta\le 1/12$.

Balanced choices always exist. For every fixed radial mass-two density there is an open $L^1$ neighborhood, relative to the admissible densities, in which the first test can be met by a suitable choice. The neighborhood need not have uniform radius over all radial profiles. The threshold $1/125$ applies **after** centering.

For any symmetric probability law on two points whose summed marginals give $a$, rotate both points together by a Haar-uniform rotation about $c$. The summed density becomes $b$ and the expected inverse distance $E$ is unchanged. The equality for $D$ in (1) follows from angular orthogonality. Thus with $L_{\rm rad}$ the radial supremum of $(D-E)/I$,
$$
 D(a)-E \le L_{\rm rad} I(a) -(L_{\rm rad}-1.255)\,[I(a)-I(b)]. \tag{2}
$$
The comparison is strict relative to $L_{\rm rad} I(a)$ for nonradial $a$ whenever $L_{\rm rad}>1.255$, since the power is strictly convex. This last numerical lower bound needs only a radial trial. The exact value and the characterization of the equality case can separately be imported from the earlier radial theorem if validated. In particular that theorem together with (2) makes its extremal density an $L^1$-local maximizer in the unrestricted problem, with equality only for its translates and dilates. The statement compares against the radial supremum. It does not say that averaging increases every low value of the quotient.

## 2. Two Sobolev estimates

Use the classical sharp Sobolev inequality in three dimensions,
$$
 S\|v\|_6^2\le H(v)=\int |\nabla v|^2,\qquad S=3(\pi/2)^{4/3}.
$$
Our normalization gives $H(v)=4\pi\int hv$. These statements apply by density and duality since $h\in L^{6/5}$, and $v$ is in the homogeneous energy space. An infinite interaction $E$ gives no obstruction.

Write $d\omega$ for normalized angular area. If $v$ contains degrees at least $j$ about $c$ and $b$ is radial of mass $M$, then
$$
 S\int b^{2/3}v^2 \le \frac{M^{2/3}}{(2j+1)^{4/3}} H(v). \tag{3}
$$
Indeed, take the angular root mean square $q(r)=(\int v^2d\omega)^{1/2}$. Its radial derivative has squared magnitude bounded by the angular average of the squared radial derivative. Poincaré on the allowed harmonics gives
$$
 H(v)\ge4\pi\int_0^\infty (r^2 q'^2+j(j+1)q^2)\,dr
 =4\pi\int_{\mathbb R} (w'^2+(j+1/2)^2w^2)\,ds,
$$
where $s=\log r$, $w=r^{1/2}q$. Also $\int q^6 dx=4\pi\int w^6ds$. Changing variables to $(2j+1)s$ multiplies the energy quotient relative to degree zero by $(2j+1)^{4/3}$. Now apply radial Sobolev and Hölder. The identities follow first on compact annuli and then by energy approximation, using Hardy's inequality or its direct one-dimensional completion of the square. If the entire degree-one component vanishes at radius $R$, apply (3) separately to its two zero extensions with $b$ restricted to the respective sides. Orthogonality splits both quadratic integrals exactly. The remaining degrees start at two, so at balance the constant in (3) for the sum is
$$
 d_1=\max\{3^{-4/3},2^{2/3}5^{-4/3}\}=3^{-4/3}.
$$
The dipole condition on the potential is exactly $F_a=0$. Indeed $\int\omega v(c+R\omega)\,d\omega=F_a(c,R)/(3R^2)$ by the first harmonic of Newton's kernel. The radial part contributes zero. The angular integral of the absolute kernel is at most $1/R$, justifying interchange. The projected coefficients are continuous for $R>0$ by the same formula and agree with their one-dimensional energy traces.

## 3. A finite-amplitude estimate

Put $G=a^{4/3}-b^{4/3}-\tfrac43 b^{1/3}(a-b)$, so $\int G=I(a)-I(b)$. Use $W=(2/9)h^2/G$ with its continuous extension at coincidence. For $b>0$ and $z=(a/b)^{1/3}$,
$$
 W=b^{2/3}\frac{2(z^2+z+1)^2}{3(3z^2+2z+1)}
 \le b^{2/3}+\tfrac3{10}(a-b)_+^{2/3}. \tag{4}
$$
The numerator minus the denominator factors as $(z-1)(2z^3+6z^2+3z+1)$. For $z\ge1$ cube the difference from one, clear denominators, and substitute $z=1+x$. The polynomial for the right side minus the left has nonnegative coefficients, checked by exact arithmetic in check.py. The limiting cases follow by continuity.

By Cauchy–Schwarz,
$$
 (\int hv)^2\le\tfrac92 (I(a)-I(b))\int Wv^2.
$$
Consequently a bound $S\int Wv^2\le B H(v)$ implies (1) with coefficient $TB$, where $T=9\pi/S<5.162$. This also holds when $H(v)=0$. Applying (3) and ordinary Sobolev to (4) gives $B=d_1+0.3\eta^{2/3}$ at balance, or $B=2^{2/3}/5^{4/3}+0.3\eta^{2/3}$ without a dipole. Both products with $T$ are below 1.255 at the stated thresholds.

## 4. Centers and the local conclusion

For a strictly positive density the median radius $R(c)$ is unique and continuous by strict increase in radius and continuity of ball masses. On large spheres $|c|=A$, $F_a(c,R(c))$ points strictly inward. To see this, fix a compact ball about the origin containing mass greater than $1.9$. Uniformly on those spheres $R(c)/A\to1$. The compact part of the integrand divided by $A$ is $-c/A+o(1)$, while the rest has norm bounded by $R(c)/A$. A continuous inward field on a closed ball has a zero by Brouwer's theorem. For a general density approximate in $L^1$ at fixed mass by strictly positive densities. The same compact ball works for the tail estimate with a slightly relaxed margin, keeping centers bounded. Radii are bounded above and bounded away from zero by tightness and uniform absolute continuity of the integrals. A convergent subsequence gives balance because the kernel is bounded for bounded $R$, and spheres have zero mass.

For clarity, take any sequence $a_n\to a_0$ in $L^1$ with $a_0$ radial about zero. For all sufficiently large indices and $|c|\le1$ every median radius belongs to a common compact interval $[r_-,r_+]\subset(0,\infty)$. At zero, the derivative in $c$ of $F_{a_0}(c,R)$ equals $-m_0(R)\,\mathrm{Id}$ where $m_0(R)$ is the mass of the centered ball. The interior derivative is $-\mathrm{Id}$ and the exterior derivative has zero angular average. Differentiation is justified by the uniformly Lipschitz kernel and null sphere boundaries. The derivative is jointly continuous by dominated convergence, so the expansion is uniform on the interval. For small $|c|$ and large $n$, any median for $a_n$ at $c$ satisfies $m_0(R)>3/4$ by translation continuity. Also $|F_{a_n}-F_{a_0}|\le r_+\|a_n-a_0\|_1$. Thus on each sufficiently small fixed sphere about zero the field points strictly inward for all such medians, for all large $n$. The positive-density approximation argument on this smaller ball gives balanced centers as close to zero as desired. Taking them to tend to zero, $\eta_n\to0$ by continuity of translations and $L^1$ contractivity of averaging. This proves the neighborhood claim, including for densities with a median gap.

## 5. Arbitrary amplitudes with three missing angular degrees

**Theorem 2.** Suppose that about some center the harmonic degrees 1, 2 and 3 of $a$ vanish on almost every sphere. Then (1) and (2) hold without a smallness assumption, with no pointwise upper bound on $a/b$. This includes invariance under the rotations of a cube. Indeed the only quadratic invariant is a multiple of $r^2$, and the half-turns about the coordinate axes allow only $xyz$ at degree three, which changes sign under a quarter-turn. There is no invariant vector. No invariance group is needed for the moment formulation.

Here is the proof. Translate the center to zero. The Newton operator commutes with rotations, so $v$ contains only degrees at least four. Introduce
$$
 J(f)=\int f^2/r^2,\quad R(f)=S\int b^{2/3} f^2,\quad N(f)=S\int a^{2/3} f^2 .
$$
The same calculation as (3) shows for functions of angular degrees at least $j$ and $0\le e<(j+1/2)^2$,
$$
 R(f)\le [4((j+1/2)^2-e)^2]^{-1/3}\,[H(f)-eJ(f)]. \tag{5}
$$
Here $M=2$. The subtracted term simply lowers the squared frequency in logarithmic radius.

Use a second upper bound on the reciprocal weight,
$$
 W\le A b^{2/3}+B a^{2/3},\qquad A=0.89,\quad B=0.27. \tag{6}
$$
After clearing denominators the polynomial for this comparison is $43z^4-238z^3+282z^2+134z+67$. Substituting $z=3+x$ or $z=3/(1+x)$ and clearing the latter denominator gives positive coefficients for $x\ge0$.

### A localized Sobolev bound

For all energy functions $f$,
$$
 N(f)\le q\,[H(f)+\tfrac92 J(f)],\qquad q=0.57. \tag{7}
$$
For a uniform axis $e$ on the unit sphere put $t=(1+\omega\cdot e)/2$, $P(t)=t(t-0.47)^2$ and $g(t)=t^9$. By the moments of $a$, for every axis $\int P a\,dx=m=2\int_0^1P(t)\,dt=2827/30000$. Apply Hölder and sharp Sobolev:
$$
 S\int (P a)^{2/3} g^2 f^2 \le m^{2/3} H(gf).
$$
Average over the axis. For each $\omega$, $t$ is uniform on $[0,1]$. The cross term in the energy vanishes by differentiating the constant average of $g^2$. The angular gradient term averages to $\int_0^1 t(1-t)g'^2\,dt=9/(2\cdot19)$, while the average of $g^2$ is $1/19$. Hardy's inequality justifies the multipliers at zero. On the left the average multiplier is
$$
 h_0=\int_0^1 t^{18+2/3}|t-0.47|^{4/3}\,dt
 \ge [4u(59/62-0.47)-u^4]/59,\qquad u=39/50,
$$
by $3|s|^{4/3}\ge 4us-u^4$. This gives $m^{2/3}/(19h_0)<q$.

### The lowest remaining degree

For $f_4$ in degree four we also have
$$
 N(f_4)\le(21/4)^{2/3} R(f_4). \tag{8}
$$
On each sphere where $b>0$, let $d\nu=(a/b)d\omega$. For the restriction of the degree-four harmonic space from $L^2(d\omega)$ to $L^2(d\nu)$, the product with its adjoint has kernel $9P_4(\omega\cdot\theta)$ relative to $d\nu$, by the addition formula. The polynomial $P_4(s)=(35s^4-30s^2+3)/8$ satisfies $|P_4(s)|\le(3+5s^2)/8$ for $|s|\le1$. The two differences reduce to $35s^2(1-s^2)$ and $35s^4-25s^2+6$ after multiplication by 8. The second moment of every projection under $\nu$ is $1/3$. The absolute row and column integrals are thus at most $9(3+5/3)/8=21/4$. Schur's bound gives $\int a f_4^2d\omega\le(21/4)b\int f_4^2d\omega$. Hölder gives (8).

### Combining the estimates without losing the cross terms

Define a Hilbert norm on the degrees at least four by
$$
 \|f\|_*^2=\lambda H(f)-A R(f),\qquad \lambda=0.243.
$$
It is equivalent to the energy norm by (5). Write $f=f_4+f_5$, where $f_5$ contains **all** degrees at least five. The decomposition is orthogonal for this norm and for $H,J,R$, but need not be for $N$.

Put $d_4=1.07$, $d_5=0.925$. For each $j=4,5$ put $k_j=d_j\lambda-Bq$, $e_j=9Bq/(2k_j)$. The rational tests
$$
 k_j>0,\quad \gamma_j=(j+1/2)^2-e_j>0,\qquad
 4\gamma_j^2 k_j^3>(d_j A)^3
$$
give $Bq(H(f_j)+\tfrac92 J(f_j))\le d_j\|f_j\|_*^2$ by (5). Applying (7) to the **sum** yields
$$
 B N(f)\le d_4\|f_4\|_*^2+d_5\|f_5\|_*^2. \tag{9}
$$
For $f_4$ alone, (8) and (5) with $e=0$ give
$$
 B N(f_4)\le 0.42\|f_4\|_*^2, \tag{10}
$$
because $B(21/4)^{2/3}r_4 < 0.42(\lambda-Ar_4)$ with $r_4=(4/9^4)^{1/3}$.

Let $T_j f_j=\sqrt{BS}\,a^{1/3}f_j$ into ordinary $L^2$. For every unit vector $w$ there, put $x_j=\|T_j^*w\|_*^2$. Dualizing (9) after rescaling the two inputs by $1/\sqrt{d_j}$ gives $x_4/d_4+x_5/d_5\le1$. By (10), $x_4\le0.42$. Therefore
$$
 x_4+x_5\le d_5+(1-d_5/d_4)\,0.42<1.
$$
Dualizing again gives $BN(f)\le\|f\|_*^2$. By (6) we obtain $S\int Wv^2\le\lambda H(v)$. Since $T\lambda<1.255$, the proof of (1) follows as in Section 3.

## 6. A test without exact symmetry

For nonzero $h$ define the scale-free quantity $\tau=J(v)/H(v)$, using the same center throughout. A geometric median is a center with $\int \omega a\,dx=0$, $\omega=(x-c)/|x-c|$. Such a center exists even without a first moment. Minimize $\int(|x-c|-|x|)a(x)dx$, which is continuous and coercive by first taking a ball with more than half the mass. Differentiation uses dominated convergence and absence of point masses. This center may differ from a balanced center in Section 1.

**Theorem 3.** At a geometric median, (1) holds whenever $\tau\le1/8100$. There is no restriction on the individual harmonic coefficients, on $\eta$, or on the size of a pointwise peak.

Indeed, the log-radius argument in (5) with $e=-2/\tau$ works without any missing degrees. Dropping even the positive frequency $1/4$ gives
$$
 R(v)\le 3(\tau^2/16)^{1/3} H(v). \tag{11}
$$
In (7) now take $P=t$, $g=t^{50}$. Then $m=1$, and
$$
 N(v)\le (1+2/303)(1+25\tau) H(v).
$$
Use $W\le 3.3 b^{2/3}+0.23 a^{2/3}$, verified as in (6) by splitting at $z=19$. Inserting these bounds in Section 3 gives a coefficient below 1.255. All numerical comparisons are rational in check.py.

A limitation of the simpler scalar argument is worth recording. If only degrees one and two are removed, the uniform cap estimate based on the total moments through degree two can cost at least $2^{-2/3}$ in place of $q$ in (7), even if the cutoff gradient cost is ignored. Indeed, the angular measure of mass two on four regular tetrahedral vertices with equal weights satisfies those moments. Approximate it with rotationally symmetric bumps about the vertices. The worst-case mass of a nonnegative weight $P$ is at least $\max P/2$ and the averaged left multiplier is at most $(\max P)^{2/3}\int g^2$. The degree-three radial estimate costs $r_3=(4/7^4)^{1/3}$. With any nonnegative coefficients $A,B$ in a scalar majorant (6), the direct sum $A r_3+B2^{-2/3}$ is at least
$$
 r_3\frac{2(z^2+z+1)^2}{3(3z^2+2z+1)}\quad\text{at }z=9/4,
$$
since $r_3 z^2\le2^{-2/3}$. This exceeds $0.26$, too large for the scalar proof of (1). This obstruction concerns combining two worst-case constants, and is not a counterexample to (1) or a barrier to a sharper dual or transport argument.

## 7. Sharp concentration law

Let
$$
 C_1=\sup_{f\ge0,\ \int f=1}D(f)/I(f)
$$
over admissible one-body densities. The mass-$m$ bound is $D(f)\le C_1m^{2/3}I(f)$. By Sobolev duality and interpolation $C_1\le2\pi/S<1.148$. The exact numerical value is not needed.

**Theorem 4.** Along any sequence of nonradial mass-two densities, take centers as origins and let the angular projections of $a_n dx$ converge weakly as measures on the unit sphere to $\mu$. Put $m_* = \sup_\omega \mu(\{\omega\})$, including zero for a nonatomic limit. If $\tau_n\to0$, then
$$
 \limsup_n \frac{D(a_n)-D(b_n)}{I(a_n)-I(b_n)}
 \le C_1 m_*^{2/3}. \tag{12}
$$
At geometric medians $m_*\le1$. In this case the uniform constant $C_1$ is sharp. If the first two total angular moments are isotropic the sharp uniform constant is $C_1/2^{2/3}$, and for moments through three it is $C_1/3^{2/3}$. Here isotropic means matching mass-two uniform angular measure on polynomials up to the indicated degree.

For the original pair quotient there is a related sharp statement. Under the same weak convergence, if $I(b_n)/I(a_n)\to0$, then for arbitrary pair laws
$$
 \limsup_n \frac{D(a_n)-E_n}{I(a_n)}
 \le C_1 m_*^{2/3}. \tag{13}
$$
The same three uniform constants are sharp for (13). No small-$\tau$ hypothesis is required for (13).

### Proof of (12)

For a fixed $K> (4/3)^3$, split into $U=\{a\le K b\}$ and $V=\{a>K b\}$. Write $G_U=\int_U G$, $G_V=\int_V G$, $Y=D(h)>0$. By (6), (11) and weighted Cauchy–Schwarz,
$$
 |\int_U hv|\le 2\sqrt{Y G_U\, T (A+BK^{2/3})\, 3(\tau^2/16)^{1/3}}.
$$
On $V$, $f=1_V h\ge0$ satisfies $I(f)\le G_V/(1-\tfrac43 K^{-1/3})$. Use a nonzero smooth zonal cutoff $g_e(\omega)$ between zero and one, supported in a closed spherical cap of opening $\alpha$ centered at the uniform axis $e$. Let $c_p$ be the angular mean of $g_e^p$ and $d$ that of its squared spherical gradient. Let $M_n(\alpha)$ be the largest mass of such a cap under the angular projection of $a_n$. Duality and the one-body inequality give
$$
 |\int (g_e f)(g_e v)|\le
 \sqrt{D(g_e f)H(g_e v)/(2\pi)}
 \le \sqrt{ C_1 M_n(\alpha)^{2/3} I(g_e f) H(g_e v)/(2\pi)} .
$$
Average over axes, use Cauchy–Schwarz, $H(v)=8\pi Y$ and the same gradient identity as in (7). Dividing by $c_2$ yields
$$
 |\int_V hv|\le 2\sqrt{Y G_V\cdot
 \frac{C_1 M_n(\alpha)^{2/3}}{1-(4/3) K^{-1/3}}
 \frac{c_{4/3}}{c_2}\left(1+\frac d{c_2}\tau\right)}.
$$
The two estimates add to an upper bound for $2Y$. Cauchy–Schwarz in these two terms bounds $Y/(G_U+G_V)$ by the sum of the two coefficients multiplying $Y G_U$ and $Y G_V$ inside the roots.

Take the limsup in $n$ first. For fixed $\alpha>0$ the cap mass limsup is bounded by the maximal $\mu$-mass of a closed cap of opening $2\alpha$, by taking converging axes and using weak convergence on closed sets. Next approximate the cap indicator from within by smooth cutoffs, giving $c_{4/3}/c_2\to1$. Now send $\alpha$ to zero. The maximum cap masses decrease to $m_*$ by compactness of the sphere and continuity from above. Finally take $K\to\infty$. This proves (12) without an assumption on how fast the peaks shrink.

### Passage to (13)

The elementary estimate
$$
 J(v)\le C I(b)
$$
holds at mass two. Indeed, by scaling and rotation the $L^2(dx)$ norm of $1/(|x|\,|x-y|)$ is a finite constant times $|y|^{-1/2}$. The singularities are locally square integrable separately and the tail is square integrable. Minkowski gives $J(v)^{1/2}\le C\int (a+b)|y|^{-1/2}dy=2C\int b|y|^{-1/2}dy$. On $|y|<R$ this last integral is at most $I(b)^{3/4}(4\pi R)^{1/4}$, and outside at most $2R^{-1/2}$. Choose $R=1/I(b)$.

Since $D(b)\le C_1 2^{2/3} I(b)$, either $D(h)/I(a)$ tends to zero along a subsequence realizing the limsup of that ratio, or on this subsequence $\tau=J(v)/(8\pi D(h))\to0$. Apply (12) in the latter case and use $E\ge0$. This proves (13).

### Constants and witnesses

At an atom with axis $e$ test the limiting angular measure against $t=(1+\omega\cdot e)/2$, $(1+3\omega\cdot e)^2/16$, or $t(2t-1)^2$ respectively. Each is nonnegative with value one at the atom. Their mass-two uniform integrals are $1$, $1/2$ and $1/3$.

For sharpness place equal smooth radial bumps at the vertices of an antipodal pair, regular tetrahedron or regular octahedron on the unit sphere, respectively. With $k=2,4,6$ vertices, give each bump mass $m=2/k$, radius $\epsilon$ and a common normalized shape $f$ supported in the unit ball. These vertex sets have the required moments by sign and coordinate symmetries. For the tetrahedron one may take the four sign vectors with positive product divided by $\sqrt3$. Smearing radially preserves the stated angular moments, either by the same symmetry or by rotational equivariance. In particular the origin is a geometric median.

The supports are disjoint for small $\epsilon$. Then $I(a)=k m^{4/3} I(f)/\epsilon$, $D(a)=k m^2 D(f)/\epsilon+O(1)$ and $I(b)=O(\epsilon^{-1/3})$, since the averaged density is bounded by $C_f/\epsilon$ on a shell of thickness $2\epsilon$. The estimate on $J$ gives $\tau\to0$. Choose a uniform ordered pair of distinct vertices and sample independently within their respective normalized bumps. This symmetric law has the required density and $E=O(1)$. Both ratios in (12) and (13) tend to $m^{2/3}D(f)/I(f)$. Smooth compact radial shapes approach $C_1$ by symmetric decreasing rearrangement, truncation, mollification, mass normalization and scaling. Continuity of the direct term follows from $L^{6/5}$ convergence. Taking limits in this order proves sharpness of the three uniform constants. No claim of sharpness for every prescribed angular measure is needed.

## 8. A finite test for strong angular concentration

At any geometric median, (1) also holds whenever $I(b)\le I(a)/140$. This is a sufficient finite test independent of $\tau$.

For $u=19/20$ take $g_e=t\,1_{t\ge u^3}$ and $c_p=\int_{u^3}^1 t^pdt$. Each localized density $g_e a$ has mass at most one since $\int t a=1$. Thus the axis average of $D(g_e a)$ is at most $C_1 c_{4/3} I(a)$.

For two directions $\omega,\nu$ separated by angle $\theta$ let $d=|\omega-\nu|$. We have
$$
 c_2-\mathbb E_e[g_e(\omega)g_e(\nu)]
 =\tfrac12\mathbb E_e[(g_e(\omega)-g_e(\nu))^2]\le\theta/(2\pi)\le d/4.
$$
Indeed the square is bounded by the absolute difference. For each superlevel of the monotone cutoff, the probability of a difference of indicators is at most $\theta/\pi$. Condition on the length of the projection of $e$ onto the plane of the two directions. In the remaining uniform angle the two sets are arcs of equal length shifted by $\theta$, with symmetric difference at most $2\theta$. Integrate in the superlevel and use the chord bound $2\sin(\theta/2)\ge2\theta/\pi$. The collinear cases follow directly.

Since $d/|r\omega-s\nu|\le 2/(r+s)\le2/\max(r,s)$, Newton's formula gives
$$
 c_2 D(a)\le C_1 c_{4/3} I(a)+\tfrac12 D(b).
$$
Subtract $c_2D(b)$ and use $D(b)\le 2^{2/3} C_1 I(b)$. With $x=I(b)/I(a)\le1/140$ the resulting coefficient in (1) is at most
$$
 \frac{1.148}{1-x}\left(\frac{c_{4/3}}{c_2}+1.588\,(1/(2c_2)-1)x\right)<1.255.
$$
The last comparison is rational because $c_{4/3}=3(1-u^7)/7$ and $c_2=(1-u^9)/3$.

## 9. An independent strict radial lower bound

For a check that needs neither the earlier shooting proof nor a profile file, use
$$
 b(r)=\frac{C}{4\pi}(1-r)_+^{27},\quad C=28\cdot29\cdot30,\qquad
 M(r)=2[1-(1-r)^{28}(1+28r+406r^2)]\quad (0\le r\le1).
$$
Differentiation gives $M'=4\pi r^2 b$. Newton's formula yields $D=C\int_0^1r(1-r)^{27}M(r)dr$, and $I^3=C^4(\int_0^1 r^2(1-r)^{36}dr)^3/(4\pi)$. Both polynomial integrals use $\int_0^1 r^i(1-r)^jdr=1/[(i+j+1)\binom{i+j}i]$.

For a uniform $s\in(0,1)$ choose radii $M^{-1}(s)$ and $M^{-1}(2-s)$ in opposite uniform directions, followed by random interchange. The summed marginal is $b$. Divide the unit interval into $n=8192$ equal parts. On the part starting at $j/n$, bound the two radii from below by rounding down the quantiles of $j/n$ and $(2n-j-1)/n$ respectively on the grid $2^{-24}\mathbb Z$. The sum is positive in each part. Round its reciprocal up on the grid $2^{-36}\mathbb Z$ and take the mean for an upper bound on $E$. Integer bisection, the beta integrals and a lower rational bound for $\pi$ by Machin's formula give $(D-E)^3>1.255^3 I^3$. The interval test gives a lower quotient of approximately $1.2552594$. This polynomial density serves only to separate (1) from the radial supremum. It is not an official polygonal submission.

## 10. Scope

In particular the supremum over the full class of Theorem 2 equals the radial supremum, and every equality density in that class must be radial. The same conclusion holds for the union of the classes covered by (1), including the local case. These statements and the strict gap in (2) use only Section 9. Identifying the value with the much narrower interval in the earlier work requires that separate radial theorem. No argument here excludes the remaining finite-amplitude low-degree deviations. Failure of a sufficient test is not evidence of an improving pair law. Nothing here covers all particle numbers.
