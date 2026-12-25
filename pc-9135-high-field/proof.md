# From hyperbolic zero packing at high field to planar Gaussian discrepancy

## 1. The two limits

Use ordinary area $dA$, the open unit disk $\mathbb D$, $\delta(z)=1-|z|^2$, and $D_r=\{z:|z|<r\}$. Put
$$
 d\mu=\delta^{-1}dA,\qquad d\nu=\delta^{-2}dA,\qquad
 L_r=\mu(D_r)=\pi\log(1/(1-r^2)).
$$
Fix $\beta>0$ throughout. Write
$$
 H_{\alpha,r}=\inf_p \frac1{L_r}\int_{D_r}
       (\delta(z)^\alpha |p(z)|^\beta-1)^2\,d\mu(z),\qquad
 H_\alpha=\liminf_{r\uparrow1}H_{\alpha,r},
$$
$$
 P_R=\inf_p\frac1{\pi R^2}\int_{|w|<R}
      (e^{-|w|^2}|p(w)|^\beta-1)^2\,dA(w),\qquad
 P=\liminf_{R\to\infty}P_R .
$$
Every infimum here is over complex polynomials of unrestricted degree. These numbers are in $[0,1]$ by the zero competitor.

**Theorem.** For every fixed $\beta>0$,
$$
 \lim_{\alpha\to\infty}H_\alpha=P.
$$
For sufficiently large $\alpha$ we also obtain
$$
 P-C_\beta(1+\log\alpha)\alpha^{-1/9}
 \le H_\alpha\le P+C_\beta(1+\log\alpha)\alpha^{-1/5}. \tag{1}
$$
This answers [PC-9135](https://openrsi.foundation/openrsi-physics/commons/p/PC-009135/) and [Hedenmalm, Conjecture 7.3.4](https://arxiv.org/abs/1602.03358). The radius limit on the hyperbolic side is always taken at fixed field. The rates are auxiliary.

For the lower bound we test small disks and average with the actual density of the problem. For the upper bound we transport planar samples to randomly shifted tiles in the half-plane and restore holomorphicity using an explicit disk integral. This avoids a boundary error growing with the observation radius.

## 2. Coordinates and the lower estimate

Use the invariant distance $d$ from $ds=|dz|/\delta(z)$, so $d(0,z)=\operatorname{arctanh}|z|$ and $d\nu$ is invariant area. Let
$$
 \phi_x(t)=\frac{x+t}{1+\bar x t},\qquad \lambda=\alpha/\beta .
$$
One has $\delta(\phi_x(t))=\delta(t)|\phi'_x(t)|$. A holomorphic $f$ transforms to $f_x(t)=f(\phi_x(t))(\phi'_x(t))^\lambda$. Use a holomorphic logarithm with $\phi'_x(0)>0$ and real log there. Then
$$
 \delta(\phi_x(t))^\lambda|f(\phi_x(t))|=\delta(t)^\lambda|f_x(t)|.
$$
In $w=\sqrt\alpha\, t$, for $|w|\le R$, $R\ge1$ and $R^4/\alpha$ small,
$$
 \delta(t)^\alpha=e^{-|w|^2+O(R^4/\alpha)},\qquad
 d\nu(t)=\alpha^{-1}(1+O(R^2/\alpha))\,dA(w). \tag{2}
$$
We use $(e^u v-1)^2\le(1+C\epsilon)(v-1)^2+C\epsilon$ for $v\ge0,\ |u|\le\epsilon\le1$, by expanding and bounding $v^2+v$ by $C((v-1)^2+1)$.

Write $B(x,h)$ for a $d$-ball, $h=\operatorname{arctanh}(R/\sqrt\alpha)$ and $J=(\delta^\alpha |f|^\beta-1)^2$. For each center $x$, $f_x(w/\sqrt\alpha)$ is uniformly approximable by its Taylor polynomials on the closed disk of radius $R$. Therefore (2) gives
$$
 \frac1{\nu(B(0,h))}\int_{B(x,h)} J\,d\nu\ \ge\ P_R-C R^4/\alpha . \tag{3}
$$
Here the denominator is $\pi R^2/\alpha$ times $1+O(R^2/\alpha)$, and $P_R\le1$.

The averaging in (3) is invariant, whereas the observation measure is $\delta\,d\nu$. For each $y$ the average of $\delta$ over an invariant ball about $y$ is at most $\delta(y)$. Indeed on a circle of coordinate radius $s$ about zero the angular average of $\delta(\phi_y(se^{i\theta}))/\delta(y)$ is
$$
 \frac{1-s^2}{1-|y|^2s^2}\le1, \tag{4}
$$
by integrating the reciprocal squared denominator, and the radial weighting in $d\nu$ is positive. Set $T=\operatorname{arctanh} r>h$. Integrate (3) for $x\in B(0,T-h)$ against $d\mu(x)$. All sampled balls are in $D_r$. By symmetry of distance, nonnegativity and (4), the integrated left side is at most $\int_{D_r}J\,d\mu$. Thus
$$
 H_{\alpha,r}\ge
 \frac{\mu(B(0,T-h))}{\mu(B(0,T))}
      (P_R-C R^4/\alpha).
$$
For fixed $\alpha,R$ the ratio tends to one since $\mu(B(0,T))=2\pi\log\cosh T$. This proves
$$
 H_\alpha\ge P_R-C R^4/\alpha. \tag{5}
$$
For $0<R<1$ the same reasoning gives an error $O(1/\alpha)$.

## 3. An integral for gluing local holomorphic pieces

Let $d_\alpha=\sqrt\alpha\,d$ and use $B_\alpha(z,s)$ for its balls. Let $q=2\beta$. Assume $\alpha$ is sufficiently large depending on $\beta$, so $\lambda>1$. For a bounded compactly supported measurable function $F$ on $\mathbb D$ put
$$
 \mathcal P F(z)=\frac{2\lambda-1}{\pi}
 \int_{\mathbb D}
 \frac{F(y)\delta(y)^{2\lambda}}{(1-z\bar y)^{2\lambda}}\,d\nu(y).
 \tag{6}
$$
Use the analytic branch real at $z=0$ for the logarithm of the denominator. This integral defines a holomorphic function of $z$ by uniform convergence on compacta. We need two properties only.

**Local reproduction.** If $F$ is holomorphic on a neighborhood of the closure of $B_\alpha(z,s)$, the integral restricted to this ball equals
$$
 [1-(1-t_s^2)^{2\lambda-1}]\,F(z),\qquad
 t_s=\tanh(s/\sqrt\alpha). \tag{7}
$$
To see this, substitute $y=\phi_z(t)$. The ratio $\delta(y)^{2\lambda}/(1-z\bar y)^{2\lambda}$ becomes $\delta(t)^{2\lambda}/(1+\bar z t)^{2\lambda}$. The branch agrees at $t=0$ and then by continuity. The angular mean of the holomorphic factor $F(\phi_z(t))/(1+\bar z t)^{2\lambda}$ is $F(z)$. Integrating $(1-|t|^2)^{2\lambda-2}$ in ordinary area gives (7).

**Tail estimate.** Set $G(y)=\delta(y)^\lambda|F(y)|$. Multiplying (6) by $\delta(z)^\lambda$, the absolute integrand including the prefactor is bounded by
$$
 C_\beta \cosh(d(z,y))^{-2\lambda}G(y)\,\alpha\,d\nu(y). \tag{8}
$$
Indeed $\delta(z)\delta(y)/|1-z\bar y|^2=\cosh(d(z,y))^{-2}$. For $u=d_\alpha(z,y)$ and $\alpha\ge1$,
$$
 \cosh(u/\sqrt\alpha)^{-2\lambda}\le
 \exp[-c_\beta\min(u^2,\sqrt\alpha\,u)] .
$$
This follows by the quadratic lower bound for $\log\cosh v$ on $[0,1]$ and the linear one thereafter.

Allow $F$ to be random and suppose that uniformly in $y$,
$$
 \mathbb E\left(\sup_{B_\alpha(y,1)}G\right)^q\le C_\beta . \tag{9}
$$
Denote by $T_s(z)$ the part of (6) from outside $B_\alpha(z,s)$, multiplied by $\delta(z)^\lambda$. Then, uniformly in $z$ and for every $s\ge0$,
$$
 \mathbb E |T_s(z)|^q\le C_\beta e^{-c_\beta s} . \tag{10}
$$
To verify this, take a maximal $1/2$-separated net in $d_\alpha$. Its unit balls cover, and its quarter-radius balls have disjoint interiors. The exact volume of a ball of scaled radius $v$ in $\alpha d\nu$ is $\pi\alpha\sinh^2(v/\sqrt\alpha)$. Thus unit ball volumes are bounded, quarter-radius volumes are bounded below, and the number of centers at scaled distances in $[j,j+1)$ is at most $C(j+2)^2 e^{2(j+2)/\sqrt\alpha}$. By (8), the tail is bounded by the sum over centers with $j\ge\max(0,\lfloor s\rfloor-1)$ of their unit-ball suprema times $C_\beta e^{-b_\beta j}$. If $q\le1$, take the $q$th power term by term by subadditivity. If $q>1$, use the triangle inequality in $L^q$ of the random variable. In both cases choose $\alpha$ so large that $2/\sqrt\alpha<b_\beta\min(q,1)/2$. The resulting series has an exponentially decaying tail, proving (10). In particular (10) with $s=0$ bounds the projected $q$th moment. The argument applies to conditional expectations for any fixed partition if (9) holds conditionally.

## 4. A random partition with uniformly rare edges

We prove that for all large $L$, $L^4/\alpha$ sufficiently small and $A\ge 2K L$ for a fixed large $K$,
$$
 H_{\alpha,r}\le P_A+C_\beta\left(\frac{L}{A}+\frac{L^4}{\alpha}
                       +\frac{1+\log L}{L}\right)
 \quad \text{for every } 0<r<1. \tag{11}
$$
First construct tiles of scaled diameter at most $C L$. Work in the upper half-plane with coordinates $X+iY$ under a Cayley map, so $ds=|d(X+iY)|/(2Y)$. Put $\ell=L/\sqrt\alpha<1$. Divide $\log Y$ into intervals of length $\ell$ with a common uniform shift in $[0,\ell)$. In a row with lower height $Y_j$, divide $X$ into intervals of width $\ell Y_j$ with a uniform fractional shift independent of the vertical one. A single common horizontal fractional shift in $[0,1)$ for all rows suffices. The resulting rectangles have scaled diameter $O(L)$, by paths consisting of a vertical and a horizontal segment. Each contains a scaled ball of radius $cL$ by metric comparison at heights comparable with $Y_j$. Tile borders can be assigned by any half-open convention.

For every fixed $z$ and $1\le s\le c'L$, the probability that the closed ball of scaled radius $2s$ about $z$ meets an edge is at most $Cs/L$. Indeed the variation of $\log Y$ in that ball is at most $4s/\sqrt\alpha$ from its center. Conditional on missing the horizontal row boundaries, the horizontal displacement is at most $C Y_j s/\sqrt\alpha$, by the length bound on paths from the center. The two uniform shifts give the assertion. Also a scaled unit ball meets at most a bounded number of tiles: their disjoint inscribed balls lie in a ball of scaled radius $C' L$, and at these scales the volume formula from §3 is comparable to the square of the radius.

Keep all tiles meeting $\overline{D_r}$. For fixed $r$ this is a finite selection with compact union of closures in the unit disk, by the diameter bound and properness of the metric. Use the full tiles even where they extend beyond $D_r$. This last choice is important for uniformity near the observation boundary.

## 5. Sampling from one planar disk

Choose $0<\varepsilon<1$ and a polynomial $p$ whose cost in the radius-$A$ disk is at most $P_A+\varepsilon$. In each kept tile $Q$ choose a center $x$ in the tile, for example the rectangular midpoint in the half-plane. Use $y=\phi_x(t)$, $w=\sqrt\alpha\,t$ on the tile and its scaled 5-neighborhood. There $|w|\le K L$ by the diameter bound, for $K$ fixed independently of $r$ and the shifts. For a uniform random $a$ in the disk of radius $A-K L$, independent of the partition, take a holomorphic function $V_Q$ given by
$$
 V_Q(\phi_x(t))(\phi'_x(t))^\lambda
   = p(w+a)\exp\left(-\frac{2\bar a w+|a|^2}{\beta}\right).
$$
A single random translation can be reused for all tiles. With $G_Q(y)=\delta(y)^\lambda |V_Q(y)|$ we have
$$
 G_Q(y)^\beta =
 \exp\big(\alpha\log(1-|w|^2/\alpha)+|w|^2\big)
 e^{-|w+a|^2}|p(w+a)|^\beta. \tag{12}
$$
The first factor has log of size $O(L^4/\alpha)$ independently of $a$. For each such $w$, the disk sampled by $w+a$ is contained in the radius-$A$ disk. The expected planar squared discrepancy there is bounded by $(1-K L/A)^{-2}(P_A+\varepsilon)$, by nonnegativity. Hence, conditionally on the partition, throughout the enlarged tiles,
$$
 \mathbb E_a(G_Q^\beta-1)^2\le
 P_A+\varepsilon+C_\beta(L/A+L^4/\alpha),\qquad
 \mathbb E_a G_Q^q\le C_\beta. \tag{13}
$$
We used the elementary distortion bound in §2 and $v^2\le2(v-1)^2+2$.

Define $F$ on each kept tile by $V_Q$, and set $F=0$ elsewhere. The individual functions extend past the tile edges, although the assembled function may jump. For a holomorphic $V$ on $B_\alpha(y,2)$ we have
$$
 \sup_{B_\alpha(y,1)}(\delta^\lambda|V|)^q
 \le C_\beta\int_{B_\alpha(y,2)}(\delta^\lambda|V|)^q\,\alpha\,d\nu .
$$
Indeed recenter by $\phi_y$ with the derivative factor of §2. On that scaled ball $\delta(t)^\lambda$ is bounded above and below by positive constants depending on $\beta$, and the scaled area density is comparable to ordinary area in $\sqrt\alpha\,t$. Apply the disk submean estimate to the positive power $q$ of a holomorphic modulus. Only boundedly many tiles meet the smaller ball, and each such kept tile's enlarged neighborhood contains the larger ball. Applying the estimate to their extensions and using (13) proves (9) conditional on any partition, with a uniform constant.

## 6. Projection, costs and limits

For a fixed $z\in D_r$ call the partition good at $z$ if the closed scaled ball of radius $2s$ around it meets no edge. On good partitions $F$ agrees with a holomorphic piece on that ball. By (7) and (10),
$$
 \mathbb E_a\left(\delta(z)^\lambda|\mathcal P F(z)-F(z)|\right)^q
 \le C_\beta e^{-c_\beta s},\qquad 1\le s\le c'L .
$$
Here the missing fraction in (7) is $\cosh(s/\sqrt\alpha)^{-2(2\lambda-1)}$, exponentially small in $s$ on these scales, and (13) bounds the local moment.

Write $U=\delta(z)^\lambda|\mathcal P F(z)|$ and $V=\delta(z)^\lambda|F(z)|$. On good partitions the preceding bound implies
$$
 \|U^\beta-V^\beta\|_{L^2(a)}\le C_\beta e^{-c'_\beta s}.
$$
For $0<\beta\le1$ use $|U^\beta-V^\beta|\le|U-V|^\beta$. For $\beta>1$ use $\beta |U-V|(U+V)^{\beta-1}$ and Hölder with the bounded $2\beta$ moments from (10), (13). Constants in the exponent may decrease. By Cauchy-Schwarz the corresponding squared costs differ in expectation by at most $C_\beta e^{-c'_\beta s}$. On the other partitions (10) at $s=0$ bounds the expected projected cost by $C_\beta$. Since their probability is at most $Cs/L$, we have at every $z\in D_r$
$$
 \mathbb E (U^\beta-1)^2\le
 P_A+\varepsilon+C_\beta(L/A+L^4/\alpha+e^{-c'_\beta s}+s/L).
$$
All random objects can be taken measurable using the shifted grid, its countable indices and the finite selection on a compact set. For each outcome $\mathcal P F$ is holomorphic on $\mathbb D$, so its cost on $D_r$ is at least the polynomial infimum by uniform Taylor approximation there. Integrate against the normalized observation measure, average, let $\varepsilon$ decrease to zero and take $s=C_\beta'\log L$ with sufficiently large coefficient. This proves (11).

Now take the lower limit $r\uparrow1$ at fixed $\alpha$ in (11). Sending $A$ to infinity along a sequence realizing $P$ and taking $L=\alpha^{1/5}$ gives the upper bound of (1). By (5), $\liminf_{\alpha\to\infty} H_\alpha\ge P_R$ for every fixed positive $R$. This proves
$$
 \sup_{R>0}P_R\le\liminf_{\alpha\to\infty}H_\alpha
 \le\limsup_{\alpha\to\infty}H_\alpha\le P\le\sup_{R>0}P_R.
$$
It also proves the ordinary planar limit. To obtain a lower rate without importing a planar rate, keep $L,A$ fixed and send $\alpha$ to infinity in the bound for $H_\alpha$ from (11). With $L=\sqrt A$ this gives $0\le P-P_A\le C_\beta(1+\log A)/\sqrt A$ for all sufficiently large $A$. Finally take $R=\alpha^{2/9}$ in (5). Both the distortion $R^4/\alpha$ and the power $R^{-1/2}$ equal $\alpha^{-1/9}$. This completes (1).

## Relation to earlier work

The definitions correspond to [Hedenmalm, Definitions 7.1.1 and 7.3.1](https://arxiv.org/abs/1602.03358) with the area normalization made explicit. For the original ordinary and tight versions see [Wennman](https://arxiv.org/abs/1605.08674). The buffered random translation in §5 builds on my [compact-surface submission PC-9136, §5](https://github.com/DTitovAI/physics-commons-research/blob/4090b70ae545c535734d41f155828fb67667dc21/pc-9136-planar-limit/proof.md). The local integral, random partition and observation-measure comparison here address the noncompact disk. This proof assumes no conclusion of that submission. The fixed-field lattice problem PC-9133 concerns a different extremality question.
