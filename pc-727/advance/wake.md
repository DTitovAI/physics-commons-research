# A critical wake estimate and a transverse limit before an isolated downstream pair

Partial result for [PC-727](https://openrsi.foundation/openrsi-physics/#commons/p/PC-727). This note analyzes a hypothetical downstream profile. It does not prove that any such profile actually occurs. It uses the [uniformly damped approximation](../followup/uniform.md) and the [transverse section lemma](gate.md). Constants in the estimates can depend on the fixed data.

## 1. Hypotheses and conclusion

Take $u_k=u_{R_k}$ of (U1), extended by zero on the solid, converging locally in the physical exterior to $u$ with no slip. We use strong convergence of gradients on fixed physical regions including the wall. This follows from the fixed-region Stokes bounds of (U2) and compact embedding. Write $D^2$ for a uniform bound on total enstrophy, $M$ for a uniform speed bound, and put
$$
\mathcal E=\int_{\rm exterior}(\operatorname{curl}u)^2.
$$
At any large length $t\le R_k$ write
$$
v(z)=u_k(tz),\quad \omega=\operatorname{curl}v,\quad
\epsilon=\nu/t,\quad q=t/R_k,\quad \nabla\psi=(-v_2,v_1),\quad
\psi|_{\rm solid}=0 .
$$
These symbols depend on $k,t$. Use (1) of [the section lemma](gate.md).

Consider a strictly intermediate length $s_k\to\infty$, $s_k/R_k\to0$, with limit $V$ and stream $\Psi$. Coordinates are chosen with prescribed far field $b=B e_1$, $B>0$. The setting of interest is a single separated symmetric pair strictly downstream of the collapsed obstacle, with **only constant profiles at all separated smaller and larger scales**. The following precise flow assumptions suffice.

* All rescalings at $t_k\to\infty$, $t_k/s_k\to0$ converge locally in $L^2$ to $A_0 e_1$, $A_0>0$, and the actual physical limit tends to this same vector. On scales $t_k/s_k\to\infty$ use (4) of the section note.
* On a gap $-d_-<x<d_+$, with $d_\pm>0$, the limiting velocity $V$ is smooth, $\Psi(x,0)=0$, $V(x,0)=(A(x),0)$ with $A>0$ and $A(0)=A_0$, and $\Psi(x,y)$ has the sign of $y$ for all $y\ne0$. On compact subintervals of this gap $\Psi(x,y)/y\to B$ at large $|y|$ uniformly.

These hypotheses hold for the conditional single-pair scenario of [the chain note, Section 6](../followup/chain.md) when the entire pair is strictly downstream. Identification of the two limiting velocities uses the two trimmed gaps in that proof. In the inner gap, if the means far inside were separated from $V(0)$, apply the block estimate with upper end at a small fixed fraction of $s_k$, then send this fraction to zero. Equivalently take the upper endpoint tending to zero relative to $s_k$ sufficiently slowly by diagonal extraction. The absence of nonconstant profiles at smaller scales then makes the maximum fluctuation on the intervening block tend to zero. The axis and sign conditions follow from the same harmonic argument as in Section 3 of the section note, on the portion of the plane strictly ahead of the patch.

**Claim 1.** For some fixed $\delta>0$ and $C<\infty$ and all sufficiently large $k$,
$$
\int_{r<|X|<2r}|\operatorname{curl}u_k|^2\,dX
\le C\sqrt{\nu/r},\qquad 1\le r\le\delta s_k .
\tag{5}
$$

**Claim 2.** Now take $t=s_k$. On any compact interval $J\subset(0,d_+)$ use the coordinate $Y=\psi(x,y)/\sqrt{\epsilon}$ in a fixed small neighborhood of the axis. With a smooth cutoff in $y$ equal to one near the axis, supported in that neighborhood, extend the resulting vorticity in $(x,Y)$ by zero to the whole transverse line. Then it converges strongly in $L^2(J\times\mathbb R)$ to
$$
\Omega(x,Y)=\mathcal E\,\partial_Y G_{T(x)}(Y),\qquad
T(x)=\int_0^x A(l)\,dl,\qquad
G_T(Y)=\frac{e^{-Y^2/(4T)}}{\sqrt{4\pi T}} .
\tag{6}
$$
In particular, for either sign,
$$
\lim_{k\to\infty}\frac1{\sqrt\epsilon}
\int_{J\times[-h,h]}(\omega_\pm)^2\,dx\,dy
=\frac{\mathcal E^2}{16\sqrt{2\pi}}\int_J\frac{dx}{A(x)T(x)^{3/2}}
\tag{7}
$$
for sufficiently small fixed $h>0$. Here $\omega_\pm=\max(\pm\omega,0)$. The label of the narrow wake is the actual stream, not the geometric coordinate $y/\sqrt\epsilon$. A displacement of the stream center on that scale has not been excluded.

The leading profile is of the familiar derivative-of-Gaussian type. Compare [Guillod and Wittwer, formulas (3)–(7) and the accompanying discussion](https://arxiv.org/pdf/1506.09029) for Oseen asymptotics and the distinction between the wake and the exterior of the wake. We do not assume an asymptotic expansion uniform in the extra damping or in the location of a second large scale.

## 2. Estimates used on rescaled annuli

Write
$$
F_k(r)=\sqrt{r/\nu}\int_{r<|X|<2r}|\operatorname{curl}u_k|^2\,dX .
$$
We first analyze scales $t=t_k\to\infty$ with $t_k/s_k\to0$. Suppose for some $K=K_k\ge1$ that
$$
\sup_{1\le r\le t}F_k(r)\le 2K .
\tag{8}
$$
In this section either $K$ is fixed, or the velocities $v$ converge uniformly on compact annuli to $A_0e_1$. In the fixed $K$ case that uniform convergence follows as well. Indeed on each fixed small annulus $\{l<|z|<2l\}$ with $0<l<1/2$ the bound for the squared curl integral is $C_l K\sqrt\epsilon$. Testing (1) with a squared spatial cutoff times $\omega$ gives on a smaller annulus
$$
\int|\nabla\omega|^2\le C_l K/\sqrt\epsilon .
$$
The circle Sobolev inequality integrated in radius gives a circle in the smaller annulus with $\sup|\omega|^2\le C_l K$. The exterior maximum principle for (1) propagates this last bound to all larger radii, using decay at infinity for each fixed $k$ as in [Section 7 of the chain note](../followup/chain.md). Local div-curl estimates now give equicontinuity of $v$ away from zero, by bounded curl and bounded velocity. For example separate a localized Biot–Savart potential of a bounded density, uniformly continuous by kernel integration, from a harmonic field on each smaller ball. This proves the assertion from local strong velocity convergence. The same proof yields equicontinuity on compact annuli at $t=s_k$ once (5) is proved, using $l$ sufficiently small there.

Two uniformity details will be important.

1. For any fixed bounded horizontal interval and fixed stream bound $L$, points with $|\psi|\le L$ on its vertical lines have bounded $y$, uniformly at scales $t_k/s_k\to0$. Indeed if $|y_k|\to\infty$, rescale at $p_k=t_k|y_k|$. For $p_k/s_k\to0$ the stream divided by $|y_k|$ tends to $\pm A_0$ there, and for $p_k/s_k\to\infty$ it tends to $\pm B$. At a finite positive ratio $\alpha$ it tends to $\Psi(0,\pm\alpha)/\alpha\ne0$. At $t=s_k$ the same conclusion follows from (4) of the section note.
2. On any fixed interval strictly upstream of zero the integral of $\omega^2$ on a fixed bounded vertical strip is $O(\epsilon)$ in the small-scale case, by (2) of the section note using a sufficiently large $T$ and uniform convergence to the constant field away from zero. Also on any fixed bounded rectangle with $|y|$ bounded below by a positive constant the integral is $O(\epsilon)$, including across $x=0$. For the second assertion use $\eta=H(x)g(\psi)$, where $g$ is one on the relevant range of streams and is supported on a larger bounded range separated from zero, and $H$ is nonnegative and decreasing with $-HH'$ bounded below on the target interval. The support of $H'g$ is in a bounded set away from the origin by the previous point and $|\psi|\le M|z|$. There $v_1\ge A_0/2$ eventually. Thus the sign in (3) of the section note again gives the estimate. One may choose $H$ constant outside a slightly longer interval. Its noncompact side is handled by the same radial cutoff at infinity.

At the scale $t=s_k$ the second assertion holds on rectangles inside the gap **for streams sufficiently near zero**, or on a fixed small neighborhood of the axis excluding a thinner neighborhood in the second assertion. Indeed on each compact horizontal subinterval only the axis has zero stream value, bounded stream implies bounded $y$, and $V_1$ is strictly positive near the axis. These are the only regions needed for (6) and (7).

There is also a uniform extension of (8) by a fixed factor for the estimates on the outgoing side. For example on $1/2\le x\le4$ and $|y|\le4$,
$$
\int \omega^2\le C K\sqrt\epsilon
\tag{9}
$$
at the small scales. The off-axis part was handled above. For the central part use $\eta=H(x)g(\psi)$ with $g$ equal to one near zero and supported on a sufficiently small stream interval. Let $H$ rise from zero on $1/4<x<3/8$ and then decrease with $-HH'$ bounded below on $[1/2,4]$, vanishing for $x>5$. The increasing part in the transport integral of (3) of the section note is bounded by $C/\epsilon$ times the squared curl integral in a fixed annulus within $0<|z|<1$, by localization of the strip. This last integral is $O(K\sqrt\epsilon)$ by (8). The decreasing part has the favorable sign and gives (9). This argument works with any fixed larger box by adjusting the intervals. The constants in the resulting bounds on fixed rectangles are independent of $K$ once the section signs hold. At $t=s_k$, use a rising part strictly inside the range of (5) and a decreasing part on the desired downstream interval inside the gap. This gives the corresponding $O(\sqrt\epsilon)$ bound in a small fixed strip there. On each downstream rectangle of interest, including a slightly enlarged one, a second ordinary cutoff test then gives
$$
\int |\nabla\omega|^2\le C K/\sqrt\epsilon .
\tag{10}
$$
At $t=s_k$ use a fixed $K$ large enough for (5).

## 3. A test detecting the full transverse width

We give a duality proof, since weak convergence against tests of bounded support in $Y$ alone would miss energy moving out in the transverse variable.

Use an output interval $J=[1/2, 5/2]$ on small scales and any compact $J\subset(0,d_+)$ on the pair scale. In the small-scale proof put $A(x)=A_0$ and use a smooth cutoff $\chi(y)$ equal to one on $[-1/2,1/2]$ and supported in $(-1,1)$. On the pair scale use a sufficiently small fixed analogous cutoff. On the output rectangle $v_1$ is uniformly positive for large $k$, so the map $y\mapsto Y=\psi/\sqrt\epsilon$ is strictly increasing. Define
$$
Z_k(x,Y)=\frac{\chi(y)\omega(x,y)}{\sqrt K}
$$
on this chart, extended by zero in $Y$. From (9) and (10) and their counterparts on the pair scale,
$$
\|Z_k\|_{L^2(J\times\mathbb R)}+\|\partial_Y Z_k\|_{L^2(J\times\mathbb R)}\le C .
\tag{11}
$$
The Jacobian is $v_1/\sqrt\epsilon$ and $\partial_Y=(\sqrt\epsilon/v_1)\partial_y$ at fixed $x$.

Take a smooth $L^2$ test $P$ of norm at most one supported in $x$ in the interior of $J$, with transverse Fourier support in $[-N,N]$. It suffices to use tests smooth and rapidly decreasing in $Y$. Solve
$$
f_x+A(x) f_{YY}=P
$$
backwards with zero terminal value to the right of $J$. Thus
$$
f(x,Y)=-\int_{l>x}(G_{\int_x^l A}\,*_Y P(l,\cdot))(Y)\,dl .
\tag{12}
$$
Cut $f$ off smoothly at a fixed negative interval strictly upstream, keeping it unchanged near zero and on $J$. Denote the resulting function again by $f$. Take the negative interval inside the gap at the pair scale. All $Y$ derivatives of fixed finite order are bounded in $H^1_x L^2_Y$, with bounds $C_N$ independent of the test. They are bounded in $L^\infty$ as well by the frequency restriction, and have $L^2_Y$ envelopes after taking the supremum in $x$ by one-dimensional Sobolev. Near and to the left of zero the same statements hold with any fixed number of $x$ derivatives by the homogeneous equation there. Derivatives of the arbitrary forcing in $x$ have **no** assumed uniform bounds.

For any compactly supported spatial test $\varphi$ constant on the wall and with zero normal derivative there, integration by parts gives
$$
\int\omega\left(\epsilon^{-1}v\cdot\nabla\varphi+\Delta\varphi-q^2\varphi\right)=0 .
\tag{13}
$$
Here the wall integral of $\partial_n\omega$ is zero. Integrate (U9) of the uniform note around the closed wall. The rotated gradient has zero total flux, the velocity vanishes, and the constant background term has zero flux. The pressure need not be constant on the wall. The test $\varphi=\sqrt\epsilon\,\chi(y) f(x,\psi/\sqrt\epsilon)$ does not quite satisfy both conditions because of the slow $x$ dependence of $f$. We specify its correction below.

For fixed $r$ in the scaled coordinates a useful estimate is
$$
\int_{B_r}|v|^2 |L(\psi/\sqrt\epsilon)|^2
\le C r\sqrt\epsilon \|L\|_{L^2(\mathbb R)}^2 .
\tag{14}
$$
Integrate the divergence of $Q(\psi)\nabla\psi$ against a cutoff on $B_{2r}$, where $Q'=|L(\cdot/\sqrt\epsilon)|^2$ and $\|Q\|_\infty\le\sqrt\epsilon\|L\|_2^2$. Use $\Delta\psi=-\omega$ on the extended plane, the uniform bounds and approximation. Equivalently the pushforward of $|v|^2$ in the ball by $Y$ has density bounded by $Cr\sqrt\epsilon$. This works with the envelopes just described.

**Wall correction.** Take a smooth spatial bump $\zeta$ equal to one on a ball around zero containing the scaled solid, supported in $B_{C/t}$ with derivatives of order $j$ bounded by $C_j t^j$. Choose $C$ from the fixed physical solid. Subtract
$$
\sqrt\epsilon\,\zeta(z)\big(f(x,0)-f(0,0)\big)
$$
from $\varphi$. Its value now is the same constant at all wall points, and its gradient there vanishes because $\nabla\psi=0$ at the wall. The gradient of the correction is $O_N(\sqrt\epsilon)$ on that ball and its Laplacian is $O_N(t\sqrt\epsilon)$. Since $\int_{B_{C/t}}|\omega|\le C/t$, its contribution to (13) is $O_N(\sqrt\epsilon)$, using $t\epsilon=\nu$.

Expand (13) now for the uncorrected expression up to this error. The identity we need is
$$
\frac{1}{\sqrt{\epsilon K}}\int\chi\omega
 (v_1 f_x+|v|^2 f_{YY})
=\frac{1}{\sqrt K}\int\chi\omega^2 f_Y+o_N(1).
\tag{15}
$$
The derivatives of $f$ are evaluated at $(x,Y)$. We detail the uniformity of the error.

* The term $\chi\omega^2 f_Y$ comes from $\Delta\psi=-\omega$. The slow Laplacian contributes $\sqrt\epsilon\,\chi\omega f_{xx}$ and $2\chi\omega\psi_x f_{xY}$. Away from $J$ the former is $O_N(\sqrt\epsilon)$ in integral, and the latter is $O_N(\epsilon^{1/4})$ by (14) and Cauchy–Schwarz. Near $J$, integrate the former term by parts once in $x$, using $\partial_x[f_x(x,Y)]=f_{xx}+\epsilon^{-1/2}\psi_x f_{xY}$ with a fixed spatial cutoff in $x$ identically one on $J$. By (10) and $\|f_x(x,Y)\|_{L^2(dx\,dy)}+\|f_{xY}(x,Y)\|_{L^2(dx\,dy)}\le C_N\epsilon^{1/4}$ on that rectangle, all these terms after division by $\sqrt K$ are $O_N(\sqrt\epsilon)$ there. The last norm estimate follows by the positive Jacobian at fixed $x$. The derivative of the auxiliary cutoff only gives a lower order term.
* The transverse cutoff derivatives are away from the axis where the square integral of $\omega$ is $O(\epsilon)$ by Section 2, with uniformly positive $v_1$ on that compact set. Even the term $\epsilon^{-1/2}\omega v_2\chi' f$ has integral $O_N(\epsilon^{1/4})$ by the same change of variable. The remaining cutoff terms are smaller or vanish. The reaction costs $O_N(\sqrt\epsilon)$ since $q\le1$.
* Inserting $f_x=P-A f_{YY}$ in (15) also gives a term supported on the upstream cutoff interval. Its normalized integral is $O_N(\epsilon^{1/4})$ by (2) of [the transverse section proof](gate.md) and the same coordinate estimate. There is no such term at the right end since the terminal data vanish.


**The variable coefficient error.** We claim
$$
\frac1{\sqrt{\epsilon K}}\int\chi\omega
 (|v|^2-A(x)v_1) f_{YY}=o_N(1).
\tag{16}
$$
On a ring of radius $r$ near the origin with $tr\ge1$, (8) bounds the curl norm by $C\sqrt{K}(\epsilon/r)^{1/4}$. By (14) and $||v|^2-A v_1|\le C|v|$ the absolute contribution to (16) is at most $C_N r^{1/4}$. The sum on rings up to radius $\delta_0$ costs $C_N\delta_0^{1/4}$. At radii $O(1/t)$ use just the area bound and uniform enstrophy, at cost $O_N(\sqrt\epsilon)$. At the pair scale this argument uses (5) and a sufficiently small $\delta_0$.

Outside this small ball in the fixed support, (8), (9) and the section bounds give $\|\omega\|_2\le C_{\delta_0}\sqrt K\,\epsilon^{1/4}$. On small scales $v\to A_0e_1$ uniformly there, so $||v|^2-A_0 v_1|\le o(1)|v|$, and (14) proves the claim. At the pair scale first restrict to a fixed thin strip about the axis, where the same factor relative to $|v|$ is bounded by $o(1)$ plus the modulus of continuity of $V$ at that width. On its complement inside the support the $O(\epsilon)$ squared curl bound from Section 2 gives a vanishing contribution for each fixed width by (14). Send first $k$ to infinity, then the width to zero, then $\delta_0$ to zero. These choices do not depend on $P$.

Together these estimates yield the crucial uniform formula
$$
\int_{J\times\mathbb R} Z_k P\,dx\,dY
=\frac1{\sqrt K}\int\chi\omega^2 f_Y(x,\psi/\sqrt\epsilon)\,dz+o_N(1).
\tag{17}
$$
The implied bounds for (11) and for the main term on the right of (17) can be chosen independent of $K$ in the small-scale proof. No equality between limiting curl and limiting squared curl has been assumed.

## 4. Proof of the critical bound

At a small scale for which $F_k(t)=K$, or even $F_k(t)\ge K/2$ under (8), we have $\|Z_k\|_2\ge c>0$ eventually, independently of $K$. Indeed in $1<|z|<2$ all but $O(\epsilon)$ of the squared curl integral lies in $x\in J$, $|y|<1/2$ by Section 2, using the upstream estimate for the left portion. There $\chi=1$, $v_1\ge A_0/2$. On the other hand (11) and (17) give, for the projection onto transverse frequencies of absolute value at most $N$,
$$
\|(1-\Pi_N)Z_k\|_2\le C/N,\qquad
\|\Pi_N Z_k\|_2\le C_N D^2/\sqrt K+o_N(1).
\tag{18}
$$
This is ordinary $L^2$ duality on $J\times\mathbb R$ and Plancherel. The tests used for (17) are dense in the low-frequency subspace. No compactness in the unbounded transverse variable is needed. First choose $N$ large so the first bound is $<c/4$, then take $K$ large enough so the main term in the second is $<c/4$. This is impossible for large $k$. In applying this reasoning to fixed $K$, thresholds on $k$ can depend on $K$.

There are two steps to justify the choice of a first high value.

1. The physical analogue $F_u(r)$ of $F_k(r)$ is bounded for $r\ge1$. Otherwise take record radii $t_j\to\infty$ with $K_j=F_u(t_j)\to\infty$ and $F_u(r)\le K_j$ up to $t_j$. By convergence on each fixed physical region choose an increasing sequence of indices $k_j$ so large that $t_j/s_{k_j}\to0$, the difference of the two functions $F$ is at most one on $[1,t_j]$, and the rescaled velocities converge uniformly to $A_0 e_1$ on every compact annulus. The latter follows by local diagonal approximation and the physical uniform limit of $u$. This is the second case of Section 2, which allows growing $K_j$. We have (8) and $F_{k_j}(t_j)\ge K_j/2$ eventually, contrary to (18).
2. Choose a **fixed** $K$ larger than the bound just found plus one, larger than $F_k(1)$ uniformly, and large enough in (18). If no $\delta>0$ works with this $K$ in (5) for all sufficiently large indices, one can find $r_k/s_k\to0$ with $F_k(r_k)>K$ after extraction. By continuity take the first $t_k\in[1,r_k]$ with $F_k(t_k)=K$. Uniform convergence to $F_u$ on compact intervals of radii forces $t_k\to\infty$. Now (8) holds with fixed $K$, which supplies the required compact uniform velocity convergence by the circle argument. This again contradicts (18). This proves (5).

The use of a growing threshold in the physical diagonal test and a fixed one in the second test avoids assuming a uniform convergence rate for the original approximations on growing physical annuli.

## 5. Identification of the wake

Return to $t=s_k$ and use (5), with $K$ fixed. The estimates above apply on the desired strip by the pair-scale versions of Section 2. In (17) the source converges, uniformly for the indicated tests, to $\mathcal E f_Y(0,0)/\sqrt K$ in the sense of a vanishing difference even if $f$ varies with $k$. Indeed on each fixed physical ball the scaled stream divided by $\sqrt\epsilon$ tends uniformly to zero since $|\psi(z)|\le M|z|$. The curl integral is invariant under this scaling in squared norm, and the convergence on that ball is strong. Between a large fixed physical radius $L$ and the radius $\delta s_k$, the sum of the bounds (5) costs at most $C\sqrt{\nu/L}$. Outside this last region inside the support use the $O(\sqrt\epsilon)$ bound on the squared curl from Section 2. The uniform bounds on derivatives of $f$ near zero justify the assertion.

From (12), integration by parts in $Y$ gives
$$
\mathcal E f_Y(0,0)=\int_{J\times\mathbb R} \mathcal E\,\partial_Y G_{T(x)}(Y)\,P(x,Y)\,dx\,dY .
$$
Thus every low-frequency projection converges strongly in $L^2$ by (17) and duality. The high-frequency tail is uniformly small by (11), so (6) follows after multiplying by $\sqrt K$. For (7) the Jacobian for physical scaled area in $(x,Y)$ is $\sqrt\epsilon/v_1$. On bounded $Y$ we have $v_1\to A(x)$ uniformly since the limiting zero level in the strip is its axis. Use the uniform positive lower bound on $v_1$ and strong $L^2$ convergence for the tails. A fixed change of transverse cutoff away from zero costs $O(\epsilon)$ in squared norm before division by $\sqrt\epsilon$. Finally
$$
\int_{\mathbb R}(\partial_Y G_T)^2=\frac{1}{8\sqrt{2\pi}T^{3/2}},
$$
and half lies on each side. This proves (7). The physical no-slip solution with nonzero limit has $\mathcal E>0$ by the div-curl identity or the exterior power identity. Thus **each sign has a strictly positive critical coefficient** in every such downstream strip.

In particular the proposed little-oh estimate in a separating annulus cannot hold for either sign if a pair as hypothesized exists. A compact interval $J$ can be placed strictly between the two annular radii and the fixed transverse width taken sufficiently small. The derivative profile is also the natural one for a uniform background, so observing only that order would not distinguish a remote pair.

