# Sharp collinear counts at a vanishing first coupling

Denis Titov · Independent researcher · PC-90311 · Partial result

## 1. Quantifiers

In the [problem's recursion](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90311) write $P_i(t)=\sum_j m_{ij}/(t-a_{ij})$. The line is real, the final target is zero, $m_{ij}>0$, and poles are distinct on each plane. We count distinct pole-free initial rays with nonsingular real Jacobian. Set $\epsilon_1=0$ and write
$$
 (1+\epsilon_i)z_i-\epsilon_i z_{i-1}-z_{i+1}=P_i(\bar z_i).
$$
All coupling parameters after the first are positive in the actual lens.

**Theorem.** Take any compact set of the parameters other than the indicated vanishing coupling or couplings, inside the above domain. In particular poles and masses stay bounded, poles on the same plane stay separated, masses stay bounded below and every retained coupling stays strictly positive and finite. The following upper bounds hold for all sufficiently small positive indicated couplings, uniformly on that compact set, subject to the indicated exclusions.

| Profile | Couplings tending to zero | Upper bound | Limiting exclusions |
|---|---|---:|---|
| $(3,2)$ | $\epsilon_2$ | **34** | None |
| $(2,2,2)$ | $\epsilon_2$ | **155** | Ring in the last two planes |
| $(2,2,2)$ | $\epsilon_2,\epsilon_3$ | **125** | None |
| $(2,2,2)$ | $\epsilon_3$ | **159** | Ring in the first two planes at a real target of the last plane |

In the first three rows the bound is best possible over such families. Each is attained with fixed remaining data for every sufficiently small positive coupling in question. In the third row the rates are arbitrary. We give no optimality claim for 159. The precise ring condition is in §4. For disjoint pole lists of the relevant two planes it is automatically absent. The bounds include limits with isolated **singular** images. There is no assertion of one coupling threshold working for every geometry.

For context [Zhang and Cui, issue 2879](https://github.com/OpenRSI-Foundation/physics-commons/issues/2879) report $40\le N_{\rm col}(3,2)\le52$ and $155\le N_{\rm col}(2,2,2)\le189$. Our statements concern limiting regimes. The unrestricted maxima remain open. In particular a sequence with at least 40 images of profile $(3,2)$ and $\epsilon_2\to0$ must leave every compact subset of the remaining parameter domain. The value 155 itself is already known as a global lower bound.

## 2. Why multiplicities control the weak coupling limit

Replace all conjugates by independent variables and include the conjugate equations. This is holomorphic off the poles. A physical root has the two copies conjugate and its length, when isolated, is the local complex intersection multiplicity. A regular physical image has length one. Indeed the forward equations successively eliminate the later rays, with unit pivots, and the doubled final derivative is a complexification of the real derivative in two coordinates.

**Compactness for physical rays.** Along any parameter sequence as in §1, suppose the largest ray modulus tends to infinity. Divide the rays by that modulus and pass to a limit $u$ of maximum modulus one. At any index with $|u_i|=1$ the deflection tends to zero, so
$$
 (1+\epsilon_i^*)u_i=\epsilon_i^* u_{i-1}+u_{i+1}
$$
with limiting nonnegative coefficient and the preceding term omitted for the first ray. Equality in the triangle bound forces $|u_{i+1}|=1$. This propagates to the zero target, a contradiction. Once the rays are bounded no ray can approach a pole, since the corresponding positive residue stays bounded below and the other terms on that plane are bounded near this pole. This argument is only for physical rays.

**Length at a split.** Setting a coupling to zero makes the downstream equations independent of the earlier block. At each isolated downstream root one solves the earlier block with its terminal target now fixed by that root. If both germs are isolated the joint length is the product. To see this take small disjoint neighborhoods isolating the downstream zeros, then neighborhoods for the selected upstream zeros, with no boundary zeros. The latter boundary condition persists for all sufficiently close downstream variables. Perturb the downstream right-hand side to a nearby regular complex value. For each of the resulting finitely many roots perturb the upstream right-hand side to a common nearby value regular for each fiber. The counts are the respective local degrees by homotopy invariance, and the block triangular derivative makes the joint signs positive. This proves the product formula.

Thus one can sum products of **lengths at physical limiting rays**. Roots off the physical locus at the limit need not be included. Indeed if a bound failed for arbitrarily small couplings, extract a convergent subsequence of parameters from the compact set. All physical roots must eventually lie in the chosen small neighborhoods of the limiting physical roots by compactness. The local holomorphic degrees there bound the number of regular roots for nearby parameters, even when some of the continued complex roots are no longer physical. If all limiting physical roots are regular, each persists by the real implicit function theorem. These arguments also apply to a succession of triangular blocks.

## 3. A single collinear plane with a possibly nonreal target

Let $P(z)=\sum_{j=1}^g m_j/(z-a_j)$ with $g\ge2$, and consider $z-P(\bar z)=w$. Put $T(z)=w+\overline{P(z)}$ and $S=T^2$. Each physical image is a fixed point of $T$. The doubled equations permit direct elimination of the second coordinate. Hence at such a point the length $e$ is the vanishing order of $S(z)-z$. The holomorphic rational map $S$ has degree $g^2>1$, so all these points are isolated. For $g=2$ the total length is at most five by the homogeneous fixed-point equation.

We need the following estimates on total physical length.
$$
 \sum e\ \le\
 \begin{cases}
 g+3 & (w\in\mathbb R),\\
 3g-1 & (w\notin\mathbb R).
 \end{cases}                                                        \tag{1}
$$
The use of basins and index follows the strategy of [Khavinson and Neumann](https://arxiv.org/abs/math/0401188). The half-plane and neutral multiplicity counts are detailed here.

**Real target.** The real equation increases strictly from $-\infty$ to $\infty$ on each of the $g+1$ intervals. Every nonreal image has $A(z)=\sum m_j/|z-a_j|^2=1$ by imaginary parts. This also holds for a neutral axial image. Two different images with $A=1$ must be conjugate. Indeed subtracting their equations gives
$$
 1=\left|\sum_j\frac{m_j}{(z-a_j)(z'-a_j)}\right|
 \le\sqrt{A(z)A(z')}.
$$
Equality forces proportionality of the vectors $(\sqrt{m_j}/(z-a_j))_j$ and $(\sqrt{m_j}/(\bar z'-a_j))_j$ and two distinct poles force $z=\bar z'$. The same equality criterion applied to $P'(z)$ gives $|P'(z)|<1$ at a nonreal image. Hence there is at most one nonreal pair, contributing length two. A neutral axial image excludes the pair and all other neutral points. At that axial image $x$,
$$
 w+P(x+t)=x-t+b t^2-c t^3+O(t^4),\qquad
 b=\sum_j\frac{m_j}{(x-a_j)^3},\quad c=\sum_j\frac{m_j}{(x-a_j)^4}>b^2 .
$$
The strict inequality is variance with weights $m_j/(x-a_j)^2$ of sum one. The second iterate has cubic coefficient $2(c-b^2)>0$ and zero quadratic coefficient. This gives length three and proves the first bound.

**Nonreal target.** Reflect to $\Im w>0$. There are no axial images. The upper half-plane is mapped by $T$ into $\Im z\ge\Im w$. Its second iterate $S$ maps that half-plane into a compact subset of it, since $P$ is bounded on the indicated closed half-plane. After a disk change of coordinate, $S$ maps the disk into a smaller concentric closed disk. Brouwer's theorem gives a fixed point, and Schwarz's lemma after centering it gives uniqueness and strict attraction. Commutation with $T$ makes this the unique upper fixed point of $T$.

Write $i_z$ for the local real degree of $z-T(z)$, with the variable understood locally. On a large circle this difference winds once and on a small positive circle about each pole it also winds once, by the term $-m_j/\overline{(z-a_j)}$. Consequently
$$
                         \sum i_z=1-g.                               \tag{2}
$$
We claim a fixed point uses at least $(e+i_z)/2$ distinct critical points of $T$ in its attracting dynamics. For simple points this number is one at an attractor and zero at a repeller, since the Jacobian sign is that of $1-|P'|^2$. The immediate basin of an attracting fixed point of $S$ contains a critical point of $S$ by [Milnor, Theorem 6.6](https://arxiv.org/pdf/math/9201272#page=35). Either this point or its $T$ image is critical for $T$.

For a neutral fixed point translate and rotate to write the germ as $\tau(z)=\bar z+O(\bar z^2)$. Then
$$
 \tau^2(z)=z+A z^e+O(z^{e+1}),\qquad e\ge2,\qquad A\in\mathbb R\setminus\{0\}.
$$
The reality of $A$ follows by comparing the order $e$ terms of $\tau\circ\tau^2$ and $\tau^2\circ\tau$. The equation $\Im(z-\tau(z))=0$ has a real analytic parametrization $z(t)=t+\mathrm{i}\,O(t^2)$ since the transverse derivative is 2. The remaining real residual $f(t)=z(t)-\tau(z(t))$ satisfies
$$
 \tau^2(z(t))-z(t)=-2f(t)+O(|t f(t)|).
$$
Indeed evaluate $\tau$ at $z(t)-f(t)$ and use $f(t)$ real of order at least two. Thus $f(t)\sim-A t^e/2$ and the local degree is zero for even $e$ and $-\operatorname{sgn}A$ for odd $e$. This reduction preserves orientation by the positive transverse derivative.

The $e-1$ attracting directions of $S$ are the unit directions $\xi$ with $A\xi^{e-1}$ negative real. The germ $\tau$ permutes them by conjugation. There is one real direction for even $e$, two for odd $e$ and $A<0$, and none for odd $e$ and $A>0$. Hence the number of direction orbits is exactly $(e+i_z)/2$. By [Milnor, §7, especially Corollary 7.10](https://arxiv.org/pdf/math/9201272#page=44), each attracting petal's immediate basin contains a critical point of $S$. As above this gives a critical point of $T$, either that point or its $T$ image. The latter's $S$ orbit approaches along the conjugate direction by commutation and the leading term of $\tau$. Points in these basins approach through the petals and do not eventually land on the neutral point. Distinct direction orbits or distinct fixed points therefore cannot charge the same critical point. This proves the claim even for higher order neutral points.

All critical points charged to lower half-plane images lie below the line, since upper and real points, including the real sphere's pole orbits, cannot converge to a lower image. The derivative $P'$ has exactly $g-1$ zeros below counted with multiplicities. Its numerator has degree $2g-2$, it has no real zeros, all poles are simple for $P$, and infinity is unramified. The upper image contributes just one unit. Thus $\sum(e+i_z)/2\le g$. Subtracting (2) proves (1).

## 4. Exactly when a downstream binary pair fails to be isolated

In a two-plane binary block with source zero divide its last equation by its positive coupling $\epsilon$, and write $d=1+1/\epsilon,\ f=P_{\rm first},\ g=P_{\rm second}/\epsilon$. Use independent conjugate variables $w,v$ for the two rays $z,y$. The equations are
$$
 z-y=f(w),\quad w-v=f(z),\quad dy-z=g(v),\quad dv-w=g(y).                \tag{3}
$$
The [length lemma](length.md) gives at most 31 units of isolated physical length. Its nonreal target extension gives at most 33 and rules out nonisolated roots for that target. A real terminal target $t$ can be translated to zero, shifting both pole lists by $-t$.

**Ring criterion.** A pole-free complex curve of solutions of (3) exists exactly when the pole lists and residues can be ordered as
$$
 \begin{aligned}
 f(s)&=\frac{n}{s-A}+\frac{m}{s-B},&
 g(s)&=\frac{m}{s-A}+\frac{p}{s-C},\\
 B&=dC,\quad T=B-A\ne0,\quad t=(C-A)/T\ne0,&
 n&=T^2-m/t,\qquad p=dnt^2 .
 \end{aligned}                                                       \tag{4}
$$
All residues are positive. Here a pole-free curve means a positive dimensional family in the open domain of the equations. In testing (4) the source has already been translated to zero. In particular only one common pole is necessary. For instance $d=2,\ A=1,\ B=4,\ C=2,\ m=1,\ n=6,\ p=4/3$ gives such a curve.

Take the smooth projective model of any irreducible curve meeting this domain, with the four coordinates viewed as meromorphic functions. Composing with $f$ or $g$ doubles degree, and a linear combination has degree at most the sum of degrees. Thus
$$
 2\deg w,\,2\deg v\ \le\deg z+\deg y,\qquad
 2\deg z,\,2\deg y\ \le\deg w+\deg v .
$$
All inequalities must be equalities on summation. All four degrees coincide and are positive since the curve is nonconstant. There are no simultaneous poles of $z,y$ or of $w,v$, since that would make a degree inequality strict.

At every pole of $z$, the values of $w,v$ tend to poles of $f,g$ by the first and third rows of (3), and they agree since $w-v=f(z)\to0$. At every pole of $y$ the limits are poles with $w=dv$ since $dv-w=g(y)\to0$. The orders of contact of $w,v$ with those values equal the order of the relevant pole of $z$ or $y$, since the deflections have simple poles.

It follows that one matching accounts for each whole fiber. Here are details to avoid assuming that assertion. If there is just one common pole $A$, the pole divisor of $z$ exhausts both fibers $w=A$ and $v=A$, as their degrees agree. The pole divisor of $y$ must then exhaust the other two fibers $w=B,\ v=C$ and $B=dC$. If the lists coincide, they cannot also coincide after multiplying one by $d>1$, since at least one member is nonzero and the maximum absolute value would change. There is then just one possible matching $B=dC$ for the poles of $y$, exhausting both corresponding fibers. The remaining poles must agree at $A$ for the poles of $z$. In this case $B=C=0$ and $A\ne0$.

Write $n,m$ for the residues of $f$ at $A,B$, and $q,p$ for those of $g$ at $A,C$ for now. At poles of $z$,
$$
 w-A\sim n/z,\qquad v-A\sim-q/z,\qquad w-v\sim(n+m)/z ,
$$
so $q=m$. At poles of $y$ one has $w-B\sim-m/y,\ v-C\sim p/(dy)$. Equality of the just identified fiber divisors shows that the meromorphic function
$$
 \frac{(v-A)(w-B)}{(v-C)(w-A)}
$$
is a nonzero constant. In particular $v$ is a Möbius function of $w$, sending $A$ to $A$ and $B$ to $C$, with derivatives $-m/n$ and $-p/(dm)$ there. Their product equals $((C-A)/(B-A))^2$ by the formula for a Möbius difference. Hence $p=dnt^2$.

Now $(d-1)y=f(w)+g(v)$ and $z=y+f(w)$, so $z,y$ are rational functions of $w$. Since all degrees coincide, both are Möbius functions. Their poles and principal parts give
$$
                 z=L+\frac{n}{w-A},\qquad y=L-\frac{m}{w-B}
$$
with equal constants by $z-y=f(w)$. As $w\to\infty$ the coordinate $v$ stays finite, because its pole divisor cannot meet that of $w$. Then $f(z)=w-v$ and $g(y)=dv-w$ force $L$ to be common, with residues $n$ for $f$ and $m$ for $g$. If the lists coincide, $L=B=C$ would require $n=m=p$ and $p=dn$, impossible. Thus $L=A$. We have
$$
                   v=A-\frac{m}{z-B}.
$$
At $w=B$ this gives $C=A-mT/(n-T^2)$, exactly $n=T^2-m/t$. This proves necessity.

Conversely, subject to (4) set
$$
 z=A+n/(w-A),\qquad y=A-m/(w-B),\qquad v=A-m/(z-B).
$$
Substitution gives (3) as rational identities. Taking $w=\bar z$ on $|z-A|^2=n$ gives $v=\bar y$, hence an actual circle of physical solutions away from any forbidden points. A physical curve cannot contribute regular images along it. The classification is used only to ensure isolation in the complementary case, without bounding the number of images that may split from such a circle.

## 5. Applying the estimates

For $(3,2)$ the last binary at target zero has three distinct real images. If there is a pair of nonreal images, all five are simple by §3. Each real target of the first plane costs at most six units and each nonreal one at most eight by (1). The total is at most $3\cdot6+2\cdot8=34$. Without a pair all output lengths are axial and sum to at most five, giving at most $5\cdot6=30$. This covers the neutral case as well. More generally the same argument bounds the weak coupling count for $(g,2)$ by $9g+7$ for $g\ge2$, using $5(g+3)\le9g+7$.

For $(2,2,2)$ and $\epsilon_2\to0$ the last two planes form the binary pair of §4. Excluding (4), every physical root is isolated, since a nonisolated algebraic zero off the poles would lie on a curve. The total length is at most 31. Each first-plane binary has length at most five for any target, hence the product bound 155. If both couplings vanish the three successive binary bounds instead give $5^3=125$.

For $\epsilon_3\to0$ with $\epsilon_2$ retained, the last binary again has three distinct real roots with at most one nonreal pair. For each real root $\xi$ exclude the ring (4) in the first two planes after translating by $-\xi$ and using $d=1+1/\epsilon_2$. The length bound there is 31. For a nonreal $\xi$ use the extension in [length.md](length.md) with $\rho=\xi/\epsilon_2$ for 33. This gives at most $3\cdot31+2\cdot33=159$, or $5\cdot31=155$ if the last lens has only real images. In each case §2 promotes the limiting calculation to a uniform bound.

## 6. Attainment at fixed remaining data

**First row.** Take the first plane with poles $-1,0,1$ and masses $M=3/5,\ m=1/1000,\ M=3/5$. On the second plane take poles $\pm b$ with $b=1/100$, each mass $(r^2+b^2)/2$ with $r=1/30$. At zero coupling the binary has the five distinct regular solutions
$$
                0,\quad \pm\sqrt{r^2+2b^2},\quad \pm\mathrm{i}r .
$$
For each real target $w$ in $[-1/25,1/25]$ the first plane has four axial roots, one in each of the intervals
$$
 (-1.50,-1.45),\quad(-0.04,-0.01),\quad(0.01,0.04),\quad(1.45,1.50).
$$
Indeed $x^4-wx^3-(1+2M+m)x^2+wx+m$ changes sign in each interval for both extreme targets with the same endpoint signs, hence for every intervening value by affinity. At each outer root $|P'_1|$ is at least $M/(1/2)^2>1$. At each inner root it is at least $2M/(1.04)^2>1$. All four have local index $-1$. Equation (2), which holds for real targets too, requires another two units of positive index. Section 3 gives exactly one simple conjugate pair. This accounts for six regular roots per real target.

For $\mathrm{i}r$ the [rational disk test](check.py) gives eight disjoint regular roots. For clarity, at each of the listed rational centers $z_0$ let $F(z)=z-P_1(\bar z)-\mathrm{i}r$, $B=-P'_1(\bar z_0)$ and $R=10^{-8}$. The derivative $h\mapsto h+B\bar h$ has inverse norm at most $K=(1+|\Re B|+|\Im B|)/|1-|B|^2|$. The derivative is Lipschitz on the disk with constant at most
$$
 H=2\sum_j m_j/(\max(|\Re z_0-a_j|,|\Im z_0|)-R)^3 .
$$
All denominators are positive. With $\|\,\cdot\,\|_1$ the sum of absolute real and imaginary parts, the exact check gives
$$
                K(\|F(z_0)\|_1/R+HR)\le 71/10^6<1 .
$$
Thus the map $z\mapsto z-DF(z_0)^{-1}F(z)$ is a contraction mapping the closed disk strictly into itself in Euclidean distance and $DF$ stays invertible there. Reflection handles the other target. These eight exhaust the length bound. There are exactly 34 regular joint images at the split. By §§2,5 the same count holds for all sufficiently small positive $\epsilon_2$.

**Second row.** Use the [symmetric example of Zhang and Cui](https://github.com/DelicateNorman/collinear-lens-path/blob/0005cad68b53dc98c9290078c060a5491476da43/mirror/cubic.md) for planes two and three. Write $a=59/25$, $d=a^2$, $\epsilon_3=1/(d-1)$. Plane two has positions $a,41/5$ with masses $33,21/5$. Plane three has positions $1,205/59$ with those masses divided by $d-1$. We use their 31 regular images as input, also verified by the separate cubic and quartic test in our work on PC-90309. The pole sets are disjoint. Every initial ray of this block has modulus less than 100. Indeed for $|z|\ge100$, the first deflection has modulus below 1 and so $|y-z|<1$. Then $|dy-z|\ge(d-1)|z|-d>1$ whereas $|g(\bar y)|<1$.

Prepend the binary with poles $\pm R$ and masses $R^2$ each for $R=10^7$. After scaling by $R$ its targets have modulus less than $10^{-5}$. The unit binary at zero target has the five simple images $0,\pm\sqrt3,\pm\mathrm{i}$. In disks of radius $10^{-3}$ about them the inverse norm at the center is one, the distance from the center to each pole is greater than $0.7$ and the derivative Lipschitz constant is below 12. The same contraction argument works since $10^{-5}/10^{-3}+12\cdot10^{-3}<1$. This gives 155 regular images, which persist and exhaust the bound for small positive $\epsilon_2$.

**Third row.** Take the last binary at unit scale and the middle and first copies at scales $10^7$ and $10^{14}$, multiplying masses by the squares of the scales. Every scaled target at the previous step has modulus less than $2/10^7$ by the same five disks. All 125 joint roots are regular and persist for both couplings sufficiently small and positive.

These constructions use the block composition idea in [Keeton, Lundberg and Perry](https://arxiv.org/abs/2302.11735) and related work discussed in [sources and scope](review.md). The limiting upper bounds require extra information about singular images and the ring. Neither a general finite-coupling upper bound below the quoted 52 or 189 nor a single universal coupling cutoff is claimed.
