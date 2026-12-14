# A universal positive growth exponent

This argument strengthens [the logarithmic growth test](growth.md) and needs only Sections 1–3, 4 and 8 of [the main proof](proof.md) for notation and local identities, and the finite-mass theorem for the conclusion. The two growth arguments are independent.

**Theorem.** There is a numerical $\gamma>0$ with the following property. If at one nonzero time slice
$$
 \int_{|v|\le R} f(t_*,v)\,dv \le C_*(1+R)^\gamma \qquad(R\ge1),
$$
then $f$ is a stationary Maxwellian. The constant $C_*$ need not be uniform in time. In particular the assumption allows arbitrary powers of $\log R$ and even $\exp((\log R)^\beta)$ for every fixed $0<\beta<1$. We do not evaluate an optimal exponent. This intermediate argument alone does not cover the mere potential bound. See the later [proposed classification](rigidity.md) for that step.

The point of the scale selection below is to avoid a loss depending on the ratio between the maximum density and the typical density at the chosen scale. We require estimates polynomial in the two mass parameters with **no** dependence on the maximum. A fixed small polynomial growth exponent then suffices.

## 1. A normalized estimate

Use the equation of the main proof. Scale space in velocity and time freely: for scales $R,M>0$, the density
$$
 u(s,v)= (R^3/M) f(t_*+(R^3/M)s,Rv)
$$
solves the same equation. Below we call this new density $f$ and its time $t$. It has a finite upper bound, possibly very large. The weighted integral is finite on each slice. Write $m_t(d)=\int_{B_d}f(t)$. Fix $p=1/4$.

**Separation estimate.** Suppose for some integer $h\ge4$ and $0<\delta\le1$, $B\ge2$,
$$
 m_0(2^{-h})=1,\qquad m_0(1)\le2,\qquad
 m_0(2)-m_0(1)\ge\delta,\qquad m_0(d)\le B d^p\quad(d\ge1).
 \tag{1}
$$
Then, with a numerical constant $C$,
$$
 h\le C(1+\log(B/\delta)). \tag{2}
$$
Throughout $L=2+B+\delta^{-1}$. The notation $P$ means an upper bound $C L^C$ with numerical constants that may increase at each use. The eventual exponent in (2) depends only on these numerical constants.

Take a smooth central weight $\psi_1$, one on $B_{1/8}$ and supported in $B_{1/4}$, and a second weight $\psi_2$ supported in a ball of radius $1/8$ about a point of the unit-to-two shell. Both are between zero and one. A finite cover with smaller balls ensures the second integral at time zero is at least $c_0\delta$ for a fixed $c_0>0$. Their barycentres stay a fixed distance apart whenever both integrals are positive. Write
$$
 d_v=(1+|v|^2)^{1/2},\quad q=d_v^{-1},\quad \chi=q^{1/2},
 \quad q_b(v)=(1+|v|^2/b^2)^{-1/2}.
$$
At time zero $\int q_b f\le C_0 B b^p$ for all dyadic $b\ge1$, by annular summation. On an interval ending at zero assume
$$
 \int q_b f\le2 C_0 B b^p,\quad
 \int \psi_1 f\ge1/2,\quad \int\psi_2 f\ge c_0\delta/2. \tag{3}
$$
We will prove that such an interval has length at least $L^{-C}$. In particular (3) gives $m_t(d)\le C B d^p$, $\int_{|v|\ge d}f/d_v\le C B d^{p-1}$ for $d\ge1$.

These assumptions hold on some interval initially. For rigor, on compact subintervals of the nonzero component the weighted integral is bounded by Section 2 of the main proof, also for any finite density bound $F$. The estimate (12a) in [growth.md](growth.md) follows there with an extra factor $F^{1/3}$ on the first term, by potential splitting. In fact for $b$ large one already has $\int q_b f\le b\int qf=O(b)$, hence its variation is $O_F(b^{-1/3}+b^{-1})$ on each such compact interval with constants also depending on that interval. Thus all sufficiently large dyadic constraints are strict there if the interval contains time zero. The finitely many other integrals are continuous. This preliminary argument allows dependence on $F$. All quantitative estimates below are independent of it.

## 2. Weighted entropy and variation

On (3) put $e=\nabla\log f$ on the positive set, zero elsewhere, and
$$
 D=\tfrac12\iint ff_* |\chi(v)e(v)-\chi(w)e(w)|_{K(v-w)}^2,\quad
 G=\iint \frac{ff_* (1+|\log f(v)|)^2}{d_v^3|v-w|},\quad
 H=f(1-\log f).
$$
Use zero for the weighted integrands at vacuum. The following inequalities hold in integrated form, with $H_q(t)=\int qH$. In the second one $\phi$ is the square of a fixed smooth cutoff equal to one on $B_{1/8}$ and supported in $B_1$, between zero and one.
$$
 H_q' \ge D/2-CG,\qquad
 (\textstyle\int\phi H)'\ge-CG. \tag{4}
$$
Here are details for the boundary terms. For a compact weight $\sigma$ with $|\nabla^j\sigma|\le C d_v^{-1/2-j}$ for $j=0,1,2$, use (12) of the main proof with $\sigma^2$. Replacing the diagonal difference by $D_\sigma$ costs at most $CG$. Indeed the cross term after two integrations by parts has the diagonal delta term and errors with $\nabla\sigma(v)\otimes\nabla\sigma(w)$ or $b(z)$ paired with $\sigma(w)\nabla\sigma(v)-\sigma(v)\nabla\sigma(w)$. The latter vector has size at most $C|z|(d_v^{-3}+d_w^{-3})$, by the mean value bound for $|z|\le\min(d_v,d_w)/2$ and direct bounds otherwise. The Hessian error is covered by $G$.

In the drift $2\iint H(v)f_* b(z)\cdot\nabla(\sigma^2)(v)$ integrate $(\operatorname{div}_v-\operatorname{div}_w)K$ by parts. As in Section 8, the term with $f_*\nabla f$ integrates once more and its drift symmetrizes, costing at most $CG$. In the remaining term split
$$
 \sigma(v)(e-e_*)=\sigma(v)e-\sigma(w)e_*+(\sigma(w)-\sigma(v))e_* .
$$
The first difference costs at most $D_\sigma/2+CG$. For the second, integrate $f_*e_*=\nabla f_*$ in $w$ **before** taking absolute values. Its cost is bounded by a constant times
$$
 \iint \frac{|H(v)| f_*}{|z|} |\nabla\sigma(v)|
 \left( |\nabla\sigma(w)|+\frac{|\sigma(w)-\sigma(v)|}{|z|}\right).
$$
The parenthesis is bounded by $C(d_v^{-3/2}+d_w^{-3/2})$. Young's inequality with the log on the $v$ factor shows the cost is at most $CG$. This proves the compact version.

To justify passage to $\chi$, one may initially use the actual finite $F$. At scale $d\ge1$, on $|v|\le2d$ the potential is $O_F(B d^{2p/3})$ by splitting, and the integral of $f(1+|\log f|)^2$ there is $O_F(B d^p(1+\log d)^2)$ by splitting at $(2d)^{-10}$. Thus $G$ is integrable in time on compact intervals in (3), and $H_q$ has uniformly summable spatial tails. Use $\sigma=\chi$ times a cutoff at radius $N$ with the same derivative bounds. The compact inequality gives an integrated bound for $D_\sigma$, hence also for the diagonal integral $\int \sigma^2 f|e|_{K*f}^2$ since their difference is bounded by $\int q f^2+CG$. Fatou gives integrability of the complete weighted diagonal. This also justifies the integrations in the exterior variable for a compact weight: alternatively start with (12), keeping the exterior integrations by parts in distributions, and first truncate that variable at a much larger radius. In those integrations boundary derivatives cost $O(1/|w|)$ against $K$ and disappear by weighted integrability. The compact estimates requiring only $D_\sigma$ involve exterior log gradients solely through the combination $\sigma(w)e_*$, the rest having been integrated back in $w$. For the limit, the diagonal bound dominates all the compact squares and the estimates above give the two-sided error bound $|(\int\sigma^2H)'-D_\sigma|\le D_\sigma/2+CG$. Thus $H_q$ is absolutely continuous and (4) follows. The same local regularization at vacuum as in Section 8 works for $F>1$, using $H$ also where it is negative.
For $u=q_b,\psi_i,\phi$ we have uniform derivative bounds $|\nabla^j u|\le C d_v^{-j}$ for $j=1,2$. Then
$$
 \left|\frac{d}{dt}\int u f\right|\le P (1+\sqrt D). \tag{5}
$$
Indeed the weak form is the integral of $-ff_*(\nabla u(v)-\nabla u(w))\cdot K(z)(e-e_*)/2$. Put $a=\min(d_v,d_w)$, $b'=\max(d_v,d_w)$. Split the last vector as
$$
 \frac{2(\chi(v)e-\chi(w)e_*)}{\chi(v)+\chi(w)}
 +\frac{\chi(w)-\chi(v)}{\chi(v)+\chi(w)}(e+e_*).
$$
For $|z|\le a/2$ the squared test factor for the first term is bounded by $C a |z|/a^4\le C/(ab')$. Otherwise it is at most $C a/(a^2 b')$ since $|z|\ge c b'$. Thus the first term costs at most $C(\int qf)\sqrt D$. In the second term integrate the sum of gradients by parts in the simultaneous translation direction. This leaves $K(z)$ unchanged. The ratio is bounded by $C\min(1,|z|/a)$ and its first derivatives by $C/a$. The differentiated product of the ratio and the gradient difference, divided by $|z|$, is at most $C/(a^2 b')$ in both ranges. This costs $C(\int qf)^2$. One can first take $u$ compact with the same derivative bounds and cut off the other variable far outside its support. Differentiation of that extra cutoff has the same integrable majorant and its contribution tends to zero. The integrated estimate extends to $q_b$ by approximation. This proves (5).

## 3. Concentration costs and logarithms

All estimates in this section are instantaneous at finite $D$. Write $A=1+\sqrt D$ and $y_i=(\int \psi_i f)^{-1}\int w\psi_i f$. Testing rotations as in (6) of the main proof gives for $d\ge1$
$$
 \int_{B_{2d}}|(v-y_i)\times \chi(v)\nabla f(v)|\,dv
 \le P\{d^{(3+p)/2}\sqrt D+d^{1+p}\}.
$$
Indeed the pair term uses $|z|\le C d$ and pair mass at most $P d^p$. In the other term the derivative falls on $\psi_i\chi$ on a fixed ball and costs at most $P d$ per unit local mass. Divide by the weight mass, at least $1/P$. Subtraction and $\chi^{-1}\le C\sqrt d$ bound the projection perpendicular to $y_1-y_2$ by
$$
 \int_{B_{2d}}|\Pi\nabla f|\le P d^{2+p/2} A. \tag{6}
$$
Use a cutoff supported on $B_{2d}$ and integrate the divergence of the transverse unit radial vector centred at any $w$. The divergence in the plane is the reciprocal transverse distance, with no delta at the axis. This bounds the Coulomb potential of the population in $B_d$ by $P d^{2+p/2} A$, uniformly in $w$. The outer population at radii beyond $4d$ contributes at most $CB d^{p-1}$ when evaluating on $B_d$. In particular the complete potential on $B_d$ is at most $P d^{2+p/2} A$.

A third centre gives control of logarithms. Take a transverse unit vector $\nu$ and use (6) at $d=1$. On the strip $|\nu\cdot(v-y_1)|<s$ the integral of $\psi_1 f$ is at most $P s A$ by the one-dimensional fundamental theorem. Choose $s=c/(P A)$ so at least $1/4$ of the mass of this weighted population in absolute units remains outside. The weight $\psi_1(1+\nu\cdot(w-y_1))$ is nonnegative, has unchanged mass and bounded first derivatives. Its barycentre is at distance at least $1/(P A^2)$ from the line of the first two by the variance bound. Subtracting the rotation estimates at these nonparallel separations gives
$$
 \int_{B_{2d}}|\nabla f|\le P d^{2+p/2} A^3,\qquad
 \|f\|_{L^{3/2}(B_d)}\le P d^{2+p/2} A^3,
$$
using the Sobolev inequality after cutoff. Consequently
$$
 \int_{B_d} f(1+|\log f|)^j
 \le C B d^p(1+\log L+\log d+\log A)^j,\qquad j=1,2. \tag{7}
$$
For the low side split at $(2d)^{-10}$. For the high side split at $(2LdA)^{C_1}$ with a sufficiently large numerical $C_1$. Above that threshold use $s(1+\log s)^2\le C s^{3/2}(2LdA)^{-C_1/4}$ and the preceding Sobolev bound. The contribution above the high threshold is at most one. This last observation also bounds $\int\phi f\log^+ f$ by $1+C(\int\phi f)(1+\log L+\log A)$.

Multiplying (7) by the potential bound and summing over dyadic annuli in $G$ costs the convergent series with terms $d^{-1+3p/2}(1+\log d)^2$. Summation in $H_q$ costs $d^{-1+p}(1+\log d)$. The upper bound there uses only small densities, or $s(1-\log s)\le s\,10\log(2d)+(2d)^{-10}$ on each annulus. We obtain
$$
 G\le P(1+D)^{3/4},\qquad
 -C B(1+\log L+\log(1+D))\le H_q\le C B.
 \tag{8}
$$
Here $A(1+\log A)^2\le C(1+D)^{3/4}$. This distinguishes bounds which are polynomial in $L$ from ones which must grow only logarithmically after division by $B$.

## 4. A window independent of the height

By (4), (8) and Young's inequality,
$$
 H_q'\ge D/4-P,\qquad
 D/4\ge L^{-C}\exp(-H_q/(C B))-1.
$$
For any interval $[a,a+l]$ in (3) with $0<l\le L^{-C_2}$, choose $C_2$ large enough that $(1+P)l\le1$. Multiplying the differential inequality by $\exp(H_q/(CB))/(CB)$ and using the scalar integrating factor gives
$$
 \exp(H_q(a+s)/(C B))\ge L^{-C}s\quad(0<s\le l).
$$
In particular
$$
 \int_{a+l/2}^{a+l}D\le C B(1+\log L+|\log l|).
$$
The lower bound at the midpoint and upper bound at the end suffice. On the first half one repeats the estimate with half the length. Summing the square-root estimates on these dyadic pieces gives, by (5),
$$
 \operatorname{osc}_{[a,a+l]}\int u f
 \le P\sqrt l(1+|\log l|)^{1/2}\quad(u=q_b,\psi_i,\phi). \tag{9}
$$
Everything is uniform in $b$ and the actual density height.

Take $l=L^{-C_3}$ with a sufficiently large fixed exponent. The right side of (9) for any length up to $l$ is less than $\min(c_0\delta/4,1/4)$. By continuity (3) holds on $[-l,0]$. In detail, a finite endpoint at a zero slice is excluded by the strictly positive central test. At a nonzero endpoint the preliminary large-$b$ control following (3) on a slightly enlarged compact interval reduces extension to finitely many strict inequalities.

On the last half there is a time $s$ with $D(s)\le P$ where (7) holds. By (9) we have $\int\phi f(s)\le3$. Hence the localized high-density bound after (7) yields $\int\phi H(s)\ge-C(1+\log L)$. The loss in (4) between $s$ and zero is at most
$$
 C\int_{-l/2}^0 G\le P l^{1/4}(1+|\log l|)^{3/4}\le1
$$
by increasing $C_3$ if necessary. In contrast the terminal mass one inside $B_{2^{-h}}$ contributes at most $1+\log |B_{2^{-h}}|$ to the entropy by Jensen, and the remaining support of $\phi$ contributes at most $|B_1|$ since $H\le1$. Comparing proves (2).
## 5. Selecting a scale before the next doubling

Return to the original density and put $m_j=\int_{B_{2^j}}f(t_*)$. Suppose the mass at that time is infinite but $m_j\le C_*'2^{\gamma j}$. Let $0<\epsilon<p$ and set $\gamma=\epsilon/2$. We choose $\epsilon$ sufficiently small below, independent of the solution. The sequence $2^{-\epsilon j}m_j$ tends to zero, so it has a positive maximum over integers $j\ge0$. Choose a maximizing $j$. Then
$$
 m_{j+i}\le 2^{\epsilon i}m_j\qquad(i\ge0).
$$
Let $H_*$ be the first positive integer with $m_{j+H_*}\ge2m_j$. For $4\le h<H_*$ put $R=2^{j+h}$ and $M=m_j$. These scales give the first two requirements in (1). They also give the last with $B=2\cdot 2^{\epsilon h}$ by dyadic rounding and $\epsilon<p$. Set $a_h=(m_{j+h+1}-m_{j+h})/m_j$. If positive, apply (2) with $\delta=\min(1,a_h)$ to get
$$
 \min(1,a_h)\le C'\exp[-(1/C-\epsilon\log2)h].
$$
Take $\epsilon\log 2\le1/(2C)$. Fix a numerical integer $h_0\ge4$ large enough that the sum of $C'\exp(-h/(2C))$ over $h\ge h_0$ is below $1/4$. Each of these bounds is then strictly below one and controls $a_h$ itself, **including the shell that would first cause doubling**. Choose $\epsilon$ still smaller if needed so $2^{\epsilon h_0}<3/2$. Thus $H_*>h_0$ but
$$
 m_{j+H_*}/m_j
 = m_{j+h_0}/m_j+\sum_{h=h_0}^{H_*-1}a_h <3/2+1/4<2.
$$
This contradiction proves finiteness. Apply the one-slice theorem.

**What remains.** For any putative non-Maxwellian, at every nonzero slice the ratio of accumulated mass to $R^\gamma$ must be unbounded. The argument gives some $\gamma>0$, not all $\gamma<1$. For example single profiles with a larger power below one are compatible with the weighted integral. No assertion of existence of an ancient evolution with such a profile is made.
