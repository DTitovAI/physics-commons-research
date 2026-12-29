# A directional criterion for Leray's expanding disks in the plane

**PC-727 — partial result.** For a fixed converging Leray sequence, attainment of the imposed stream is equivalent to loss of area fraction in **one** prescribed open cone of velocity directions separated from that stream, uniformly over escaping annuli. Even a small cone works. We prove a quantitative estimate that prevents many almost constant annuli from jointly carrying a finite change of velocity. For a second exhaustion with a penalized outer traction, we prove convergence at the scale of the whole disk for arbitrary data, even with the absolute boundary error going to zero. In this family only intermediate scales need the directional test. The outstanding existence issue is to control them for every datum.

## 1. Statement

Take the exterior of a bounded smooth simply connected obstacle containing the origin in its interior. Coordinates can be translated to arrange this. Fix viscosity $\nu>0$ and constant $b\ne0$. Consider classical steady solutions on the exterior truncated at circles of radii $R_n\to\infty$, with zero velocity on the solid and constant velocity $b$ at the outer circle. They satisfy

$$
-\nu\Delta u_n+(u_n\cdot\nabla)u_n+\nabla p_n=0,\qquad \operatorname{div}u_n=0.
$$

Use a Leray subsequence with uniformly bounded Dirichlet integrals converging locally smoothly in the exterior to a finite-Dirichlet solution $u$ with no slip. We denote its uniform limit at infinity by $a$. Extend $u_n$ by zero in the solid and by $b$ outside the disk. Throughout use

$$
\sup_n\|u_n\|_\infty\le M,\qquad \sup_n\|\nabla u_n\|_2\le D .
$$

The background results used here are listed in [Sources](sources.md). In particular the uniform bound is available for the classical invading disks. There is no smallness requirement on $M,D$ or $|b|/\nu$. The extensions are solenoidal, locally $H^1$ and have the same gradient integrals. The equations are used only in the fluid.

For $A=\{1<|x|<2\}$ and a proper nonempty open arc $I\subset S^1$ with $b/|b|\notin\overline I$, put $C_I=\{tq:t>0,\ q\in I\}$. Zero has no direction. Define

$$
B_I(L,n)=\sup_{r\ge L}\frac{|\{x\in rA:u_n(x)\in C_I\}|}{|rA|}.
$$

Write $\mathrm{avg}$ for area average. The extension at the outer edge just counts the outside area as having direction $b$. One may equally use dyadic radii, since two adjacent dyadic annuli cover an arbitrary such annulus with bounded area ratio.

**Theorem 1.** The following conditions are equivalent for this subsequence.

1. $a=b$.
2. $\lim_{L\to\infty}\limsup_n B_I(L,n)=0$ for one such arc chosen independently of $n,r,L$.
3. For every $s_n\to\infty$, every subsequential local strong $L^2$ limit of $u_n(s_n\,\cdot)$ is a constant vector.
4. $\lim_{L\to\infty}\limsup_n\sup_{r\ge L}\mathop{\mathrm{avg}}_{rA}|u_n-b|^2=0$.

In condition 2 one can also use the entire backward half-circle, testing only the sign of $u_n\cdot b$. If matching fails, a single subsequence of rescalings has a nonconstant Euler limit on the plane or on a disk. In that limit **each** open arc occurs with positive area at positive speed, possibly on different subannuli. Its angular gradient energy is exactly equidistributed in angle, as specified below. No equidistribution of unweighted area is asserted.

The implication $3\Rightarrow4$ is central. Condition 3 permits a different constant at each scale. A Dirichlet bound alone permits a logarithmically slow transition. We give the needed estimate first.

## 2. A quantitative estimate on a long block of radii

Drop the subscript $n$. Rotate coordinates so $b=(B,0)$, $B>0$. Let $r_j=2^j$, $U_j(z)=u_n(r_j z)$, $\Omega_j=\partial_1 U_{j,2}-\partial_2 U_{j,1}$. Use a nonnegative smooth radial weight $\rho$ supported in $1<|z|<3/2$ of integral one. Set

$$
A_*=\{1/8<|z|<8\},\quad
m_j=\int \rho U_j,\quad
a_j=\|U_j-m_j\|_{L^2(A_*)},\quad
e_j=\|\Omega_j\|_{L^2(A_*)}.
$$

In particular $\sum_{j\in\mathbb Z}e_j^2\le C D^2$ by bounded overlap, and $|m_{j+1}-m_j|\le C a_j$. For $S=\{1/2<|z|<4\}$ define the local weak curl size

$$
N_j=\sup\{|\int\Omega_j g|:g\in C_c^\infty(S),\ \|g\|_{C^2}\le1\}.
$$

Always $N_j\le C e_j$.

**Proposition 2.** Suppose $[l,H]$ is an integer interval with $2^l\ge\max(1,16R_*)$, where the obstacle lies in $B_{R_*}$, and $2^H\le2R_n$. For constants $\delta>0$, $\eta_0>0$, $C<\infty$ depending only on $M,D,B,\nu$ and the fixed cutoffs, if

$$
\sup_{l\le j\le H}a_j\le\eta\le\eta_0,\qquad |m_H-b|<\delta/4 ,
$$

then

$$
\sum_{j=l}^{H-1}|m_{j+1}-m_j|\le C\eta^{1/4}. \tag{1}
$$

The constants do not depend on the length of the interval. No optimal exponent is claimed. In proving this we first assume all $|m_j-b|\le\delta$, then remove that assumption.

### 2.1. A stream-function test

Write $d_j=\min(j-l,H-j)$. On a block satisfying the extra assumption, we claim

$$
N_j\le C\big(2^{-d_j/2}+ e_j a_j\big). \tag{2}
$$

For $d_j$ below a fixed constant this follows from $N_j\le C D$ with an enlarged constant. Otherwise put $r=r_j$, $T=2^{d_j}/32$, $U=U_j$, $\Omega=\Omega_j$, $m=m_j$. We take the fixed lower cutoff for $d_j$ large enough that $T>20$. The rectangle $|x|,|y|\le 3T$ in these coordinates lies strictly inside the outer circle. Also $r\ge2^{d_j}$. Use $\psi(0)=0$, $\nabla\psi=(-U_2,U_1)$ on the plane, so $\psi$ is $M$-Lipschitz, $U\cdot\nabla\psi=0$, $\Delta\psi=-\Omega$. The global extension ensures a single-valued stream function.

Here are details of the uniform geometry used below. Given any sufficiently small fixed $\epsilon>0$, choose $\delta,\eta_0$ small and the lower cutoff for $d_j$ large so that

$$
|\psi(z)-By|\le\epsilon\max(1,|z|),\qquad |z|\le 5T . \tag{3}
$$

Indeed for $1\le s\le5T$ the normalized $L^2$ norm of $U-b$ on $B_{2s}$, divided by $s$ when using ordinary Lebesgue norm, is bounded by $C(\eta+\delta+M2^{l-j})$. Cover from radius $2^{l-j}$ by shells of the block and sum the areas geometrically. Use the uniform bound on the remaining core. After rescaling by $s$, the function $(\psi(sz)-Bsz_2)/s$ vanishes at zero, has a fixed Lipschitz bound and arbitrarily small $L^2(B_2)$ gradient. Its supremum on $B_1$ is arbitrarily small by compactness, since every uniform limit is a constant vanishing at zero. This proves (3).

Write $\ell(z)=m_1 y-m_2 x$, take $c$ the average of $\psi-\ell$ on $A_*$ and set $Y(x,t)=(t+m_2 x-c)/m_1$. Then $m_1>B/2$, $|c|\le 8(\epsilon+\delta)$, and Poincaré gives

$$
\|Y(x,\psi(z))-y\|_{L^2(A_*)}\le C a_j. \tag{4}
$$

For $g$ in the definition of $N_j$ split it by a fixed smooth partition on $S$ into pieces supported where $x>1/8$, $x<-1/8$, or $|y|>1/8$. For one piece, still called $g$, put

$$
F(x,t)=g(x,Y(x,t)),\qquad H_F(t)=\int_\mathbb R F(s,t)\,ds .
$$

These have bounded derivatives through order two, with $F$ supported in $|x|\le4$, and both supported in $|t|\le K$ for a fixed $K$ depending on $B$. In the third piece they vanish for $|t|\le B/32$ by taking the errors small. Choose a smooth nonnegative bump $\zeta$ of integral one supported in $(1,2)$ for the first and third pieces, in $(-2,-1)$ for the second. Form

$$
Q(x,t)=\int_{-\infty}^x [F(s,t)-T^{-1}\zeta(s/T) H_F(t)]\,ds.
$$

Its support is in $|x|\le2T$, $|t|\le K$. In the first two pieces it stays in the same $x$ half-plane away from $|x|<1/8$. The third piece vanishes near $t=0$. Thus $\phi(z)=Q(x,\psi(z))\chi(y/T)$ vanishes near the solid, where $\psi=0$, with $\chi$ smooth, equal to one on $[-1,1]$ and supported in $(-2,2)$. By (3) we have $|\psi|>K$ whenever $T\le|y|\le2T$, $|x|\le2T$ after increasing the lower cutoff. Hence derivatives of $\chi$ do not contribute. This test does not require $\psi$ to be a coordinate or the flow to have one sign.

In the test rectangle the pulled-back target $F(x,\psi(z))$ is supported in $A_*$ whenever nonzero. Indeed on $|x|\le4$ equation (3) makes $|Y(x,\psi(z))-y|$ at most $C_B(\epsilon+\delta)(1+|y|)$. Thus $|Y|\le4$ first forces $|y|\le5$ and then the support in $S$ and the same estimate put $z$ inside $A_*$. The target in this rectangle is unaffected by $\chi$.


We need the weighted area estimate

$$
\int_{\{|x|,|y|\le2T,\ |\psi|\le K\}} |U|^2\le C T . \tag{5}
$$

Take a bounded smooth primitive $P$ whose derivative is nonnegative, compactly supported and at least one on $[-K,K]$. Integrate $\operatorname{div}(P(\psi)\nabla\psi)$ against a nonnegative cutoff equal to one on the square of half-side $2T$, supported in the square of half-side $3T$ and with gradient bounded by $C/T$. The terms with $\Delta\psi$ and the gradient of the cutoff are bounded by $C D T$ and $C M T$. This calculation is legitimate across the solid for the extended stream function, independently of the fluid equation there.

In the fluid the scaled vorticity equation tested against $\phi$ reads

$$
\int \Omega U\cdot\nabla\phi=-(\nu/r)\int \Omega\Delta\phi .
$$

The left derivative is $U_1\chi(F(x,\psi)-T^{-1}\zeta(x/T)H_F(\psi))$. The compensator paired with $\Omega$ is bounded by $C T^{-1/2}$ by (5) and Cauchy–Schwarz. Also $\|\Delta\phi\|_2\le C\sqrt T$. Indeed the four terms, apart from $\chi$, are

$$
Q_{xx},\quad 2Q_{xt}\psi_x,\quad Q_{tt}|\nabla\psi|^2,\quad Q_t\Delta\psi .
$$

The first is bounded on a vertical strip of width 8 and $O(T^{-2})$ elsewhere. The middle two use (5), the uniform bounds on the derivatives of $Q$, and $|U|\le M$. The last uses the $L^2$ bound of $\Omega$. We obtain

$$
\left|\int \Omega U_1 F(x,\psi)\chi(y/T)\right|
\le C(T^{-1/2}+\sqrt T/r).
$$

Replacing the factor $U_1 F\chi$ by $m_1g(x,y)$ costs at most $C e_j a_j$ in the pairing by (4) and the support check. Divide by $m_1$ and sum the pieces to obtain (2). Moving the compensator to the correct end for the negative $x$ piece avoids a test through the obstacle.

### 2.2. Turning weak curl into velocity control

The mean difference is a fixed smooth test of scaled vorticity:

$$
|m_{j+1}-m_j|\le C N_j. \tag{6}
$$

In fact $q(z)=\rho(z/2)/4-\rho(z)$ is radial with zero integral. There is a radial $P_0$ with $\Delta P_0=q$ and gradient supported in $S$, by $P_0'(t)=t^{-1}\int_0^t s q(s)\,ds$ (take its exterior constant zero). Use $\Delta U_j=(-\partial_2\Omega_j,\partial_1\Omega_j)$ distributionally and integrate by parts. The potential itself may be constant and nonzero near the origin.

For $0<h<1/32$ the following estimate holds for the extension, independently of the equation:

$$
a_j\le C h\sum_{|k-j|\le6}e_k+
 C h^{-3}\sum_{k\in\mathbb Z}2^{-|k-j|}N_k . \tag{7}
$$

To see this, write $u_n-b=K_0*\operatorname{curl} u_n$ with the planar Biot–Savart kernel $K_0(z)=(-z_2,z_1)/(2\pi|z|^2)$. The extension minus $b$ is solenoidal, compactly supported and $H^1$, so this is the usual div-curl identity, with no boundary measure. Apply a smooth dyadic partition of unity to the vorticity, using a factor $\lambda$ supported in $1/2<|w|<2$ on the unit scale. In $j$ coordinates the $k$ term is

$$
V_{jk}(z)=\int \lambda(w)\Omega_k(w) K_0(2^{j-k}z-w)\,dw.
$$

For $|j-k|\le6$ remove a ball of radius $h$ about the kernel singularity with a smooth cutoff transitioning between $h$ and $2h$. The removed part has $L^2(A_*)$ norm bounded by $Ch e_k$ by Young's inequality and the bounded scale ratio. The remaining kernel times $\lambda$ has $C^2$ norm in $w$ bounded by $C h^{-3}$. For $j-k>6$ this norm for the original term is already at most $C2^{k-j}$ on $A_*$. For $k-j>6$ subtract $K_0(-w)$ inside the integral. This is a constant in $z$ after integration and the difference has $C^2$ norm at most $C2^{j-k}$ after multiplication by $\lambda$. Subtract the $\rho$-average in each term, a bounded operation on $L^2(A_*)$, and sum. The distant series after subtraction converges by the geometric bound. Equivalently take finite partitions first and pass to the limit, since the curl is in $L^2$ with bounded support for each $n$. This proves (7).

### 2.3. Summation and removal of the cone assumption on the means

Take $0<\eta\ll1$, $p=\lceil 2\log_2(1/\eta)\rceil$. Write $J_s=\{j\in[l,H]:d_j\ge s\}$. From (2),

$$
\|N\|_{\ell^2(J_p)}
\le C(2^{-p/2}+\eta D)\le C\eta .
$$

On $J_{2p}$ the contribution in (7) of indices outside $J_p$ is bounded in $\ell^2$ by $C h^{-3}2^{-p} D$, using the tail of the convolution kernel and the global bound $N_k\le Ce_k$. Young's inequality in (7), with $h=\eta^{1/4}$ for sufficiently small $\eta$, gives

$$
\|a\|_{\ell^2(J_{2p})}\le C(h+h^{-3}\eta)\le C\eta^{1/4}.
$$

Sum (6) over these interior indices using (2) and Cauchy–Schwarz. This costs at most $C(2^{-p}+D\eta^{1/4})$. For indices within $2p$ steps of an end sum the elementary estimate $C a_j\le C\eta$ at cost $C p\eta$, also valid if the interior is empty. This proves (1) under the extra assumption. If $\eta=0$ the elementary estimate suffices.

Starting from $H$, take the longest terminal block where $|m_j-b|\le\delta$. If it stops above $l$, (1) on that block and one elementary step show that the next mean is at distance at most $\delta/4+C\eta^{1/4}+C\eta<\delta$ from $b$ for small enough $\eta_0$. This contradiction concludes Proposition 2.

## 3. Rigidity of possible velocity profiles

We give details at the weak regularity used here. Suppose $v$ is bounded, divergence-free, locally $H^1$ with finite Dirichlet integral, and satisfies the stationary Euler equation in the plane in solenoidal tests. Alternatively let it be a bounded $H^1$ stationary Euler solution in a centered disk with trace $b$. Set

$$
J_i=v_1\partial_i v_2-v_2\partial_i v_1,\qquad
d\mu=\mathbf1_{\{|v|>0\}}\,|J|^2 |v|^{-2}\,dz .
$$

**Lemma 3.** The pushforward of $\mu$ by $v/|v|$ is $\mu(\text{domain})\,d\theta/(2\pi)$. Unless $v$ is constant, this mass is strictly positive.

First $\operatorname{div}J=0$ in distributions. For smooth solenoidal fields $\operatorname{div}J=v\cdot\nabla\operatorname{curl}v=\operatorname{curl}((v\cdot\nabla)v)$. Interior convolution followed by passage to the limit gives the identity at this regularity. The last curl vanishes by the Euler equation. Also $J\in L^2$ and the density in $\mu$ is bounded by $|\nabla v|^2$.

Let $G$ be a smooth periodic function of angle. In the disk subtract its value at the direction of $b$. Multiply $G(\arg v)$ by a smooth radial cutoff in speed which is zero below $\sigma$ and one above $2\sigma$ with derivative bounded by $C/\sigma$. This composition is a valid $H^1_0$ test in the disk, extended by value zero at zero speed. In the plane multiply additionally by a spatial cutoff equal to one on $B_L$, decreasing logarithmically to zero on $L<|z|<L^2$. The spatial error tends to zero since $\|J\|_2<\infty$ and the cutoff gradient has norm $O((\log L)^{-1/2})$. In either case the speed cutoff error is bounded by $C\int_{0<|v|\le2\sigma}|\nabla v|^2$, tending to zero. On positive speed, the angular differential is $J/|v|^2$. Thus $\int G'(\arg v)\,d\mu=0$. This proves the assertion about the measure.

If its mass vanishes, $J=0$ almost everywhere. At nonzero $v$ each derivative is parallel to $v$, so $\nabla v=v\otimes w$ and $v\cdot w=0$ by incompressibility. Hence $(v\cdot\nabla)v=0$ almost everywhere, including at zero velocity. In the disk case extend by $b$ to the whole plane. The trace ensures local $H^1$, and the same identities then hold almost everywhere on the plane.

Here is a direct rigidity argument avoiding any pointwise assumption at stagnation. For each smooth compactly supported $\Phi(x,q)$ the integral

$$
\int_{\mathbb R^2}\Phi(x+t v(x),v(x))\,dx
$$

is constant in $t$. Differentiate and integrate the divergence of $v(x)\Phi(x+t v(x),v(x))$. All terms differentiating $v$ drop out by the two identities above, and the support in $x$ stays bounded on compact time intervals. Therefore the graph measure $dx\,\delta_{v(x)}(dq)$ is invariant under $(x,q)\mapsto(x+tq,q)$. Choose a Borel representative of $v$. For each $t$ this implies $v(x+t v(x))=v(x)$ for almost every $x$, and by Fubini for almost every $x$ and almost every positive $t$.

For almost every radius the circular trace is absolutely continuous and its oscillation squared has finite integral in $dr/r$ on $(1,\infty)$ by the angular derivative bound. Use the representative given by these continuous traces, which agrees almost everywhere and may be chosen Borel by angular averaging. The graph argument applies to that representative. Take any two starting points from the full-measure set above with nonzero velocities. Each forward ray meets every sufficiently large circle, and carries its starting velocity on almost every such radius since $t\mapsto |x+t v(x)|$ is Lipschitz and eventually strictly increasing. Choose common radii tending to infinity with oscillation tending to zero. The two velocities must coincide. Consequently $v$ takes at most two values, zero and one fixed nonzero vector, almost everywhere. A locally $H^1$ function with finite range on a connected domain is constant, by absolute continuity on lines. This proves Lemma 3.


## 4. Proof of Theorem 1

**Profiles and the direction test.** For $s_n\to\infty$ use the uniform bounds, weak $H^1$ compactness and local Rellich compactness on the extensions. Pass to a subsequence with $R_n/s_n\to R\in[0,\infty]$. For $R=0$ the profile is already $b$. For $0<R<\infty$ it is $b$ outside the disk of radius $R$, with that trace from inside. In the open disk, or in the plane for $R=\infty$, it is a steady Euler field. Away from zero this follows by testing the equation with solenoidal fields, since the rescaled viscosity $\nu/s_n$ tends to zero and the quadratic term converges in local $L^1$.

To include zero, write any smooth compactly supported solenoidal test as a rotated gradient of a scalar potential. Subtract the value of the potential at zero and multiply by a radial cutoff vanishing on $B_\alpha$, equal to one off $B_{2\alpha}$. The new vector test differs only on $B_{2\alpha}$ and its gradient there is $O(1/\alpha)$ since the adjusted potential is $O(\alpha)$. The Euler stress of the bounded profile thus changes the integral by $O(\alpha)$. This cutoff is performed after the inviscid limit. No condition on a pressure at the collapsed obstacle is needed.

Under condition 2 the limit takes values outside $C_I$ almost everywhere. Indeed, on each fixed annulus bounded away from zero one covers by finitely many scaled annuli, and passes to almost everywhere convergence using openness of $C_I$. Lemma 3 precludes any nonconstant profile. This proves $2\Rightarrow3$. Conversely, any nonconstant profile sees every open arc with positive $\mu$ and hence positive area. Exhaust the cone by compact subsets bounded away from zero speed, and the spatial domain by countably many annuli. A positive-area part survives in some annulus and persists in the approximants by strong convergence. This justifies the failure statement once the equivalence is established.

**From constant profiles to matching.** Condition 3 implies

$$
\lim_{l\to\infty}\limsup_n \sup_{j\ge l} a_j=0.
$$

Otherwise a diagonal choice of $j_n\to\infty$ and compactness would produce a nonconstant limit on $A_*$. Choose $H=\lceil\log_2 R_n\rceil$ so $m_H=b$ exactly. Proposition 2 implies uniform closeness of all $m_j$ to $b$ on the tail, in the same iterated limit. This also holds for $j>H$ by the extension. Every annulus of radii $r,2r$ lies in the dilation of $A_*$ for $j=\lfloor\log_2 r\rfloor$. Combining the mean and fluctuation bounds gives 4. Taking first $n\to\infty$ at each large fixed radius and then $r\to\infty$ gives 1 by uniform convergence of $u$ to $a$.

**Converse and energy tightness.** When $a=b\ne0$, the force and dissipation identities of Korobkov–Ren, Lemma 13 in [their paper](https://arxiv.org/pdf/2105.08898), give

$$
\lim_n \int |\nabla u_n|^2=\int |\nabla u|^2.
$$

One can reduce viscosity to one by replacing $u_n,b,p_n$ by $u_n/\nu,b/\nu,p_n/\nu^2$. The finite-radius power is force paired with the outer vector, the forces converge by a fixed enclosing contour, and the exterior power is the same pairing with the nonzero actual limit. The small-data theorem of that paper is not required. Weak global $L^2$ convergence of extended gradients follows from boundedness and identification against compactly supported tests, so the norm equality gives strong convergence. In particular the Dirichlet integrals on escaping annuli go to zero and all profiles are constant by Poincaré on annuli. Thus $1\Rightarrow3$. Finally $4\Rightarrow2$ since the distance from $b$ to $C_I$ is positive. This also proves equivalence with tightness of the Dirichlet integrals.

## 5. Consequences for fixed outer velocities

A convenient sufficient condition is that for some $p>0$ the area on which $u_n\cdot b<0$ inside $B_s$ be at most $C s^{2-p}$ for all sufficiently large $s$, uniformly in $n$. More generally any uniform $o(s^2)$ bound suffices, and it need only concern a single fixed backward cone. The same criterion can be imposed with the speed-weighted quantity $\mathop{\mathrm{avg}}_{rA} ((-u_n\cdot b)_+)^2$ in place of the area test. Vanishing of this quantity passes to every profile, which must then avoid the backward open half-plane. Necessity follows from 4. These tests permit arbitrarily large total Dirichlet bounds.

The proof does not give a bound on the area of a reverse-flow region generated by an arbitrary obstacle. Even if a particular Leray sequence were to miss $b$, that would not show nonexistence for the exterior problem. The results are conditional criteria for the specified approximants and a quantitative estimate on blocks, leaving unconditional existence at arbitrary Reynolds number open.


## 6. An exhaustion that eliminates nonconstant outer profiles

The next result is unconditional in the data and changes the *artificial* outer condition. It does not claim that the same conclusion holds for every fixed-velocity truncation.

**Theorem 4.** Let $R\to\infty$, $\alpha_R>0$, $\alpha_R\to\infty$, $\alpha_R/R\to0$ (e.g. $\sqrt R$ in fixed units). Use the original unforced equations and the no-slip condition on the solid, with the following natural condition at $S_R=\partial B_R$, in the weak sense below:

$$
\nu\partial_n w-p n=\tfrac12(w\cdot n)(w-b)-\alpha_R(w-b).
\tag{8}
$$

There exist such solutions $w_R$. Every such family has

$$
\nu\int|\nabla w_R|^2+\alpha_R\int_{S_R}|w_R-b|^2\,ds\le C,\qquad
\frac1{R^2}\int_{B_R}|w_R-b|^2\,dx\longrightarrow0 ,
\tag{9}
$$

where the velocity is set to zero in the obstacle. In fact $w_R(R\,\cdot)\to b$ strongly in every finite $L^q(B_1)$, $1\le q<\infty$. The boundary mismatch tends to zero in unnormalized $L^2(ds)$. The conditions on the penalty matter for the proof.

### 6.1. Construction

On the truncated fluid region take the space of solenoidal $H^1$ fields with trace zero on the solid, allowing free outer trace. The weak equation for every test $z$ in this space is

$$
\nu\int\nabla w:\nabla z+\int ((w\cdot\nabla)w)\cdot z
+\int_{S_R}\left(\alpha_R-\tfrac12 w\cdot n\right)(w-b)\cdot z=0.
\tag{10}
$$

All products exist by two-dimensional Sobolev and trace embedding. We only need interior pressure, whose additive constant is immaterial. Choose a smooth solenoidal lift $H=b+h$ vanishing on the solid, with $h$ supported in a fixed small collar. We use a weighted bound on the lift, as follows.

Take the affine stream function $\psi_b$ of $b$ and let $h$ be the velocity with stream function $-\xi(d)\psi_b$, where $d$ is distance to the solid in a smooth collar. Here $\xi$ is one next to the solid and zero for $d\ge d_0$, with $|d\xi'|\le\tau$. A smooth cutoff on a sufficiently long interval of $\log d$ does this. Then

$$
\sup d|h|\le d_0|b|+C\tau\sup_{\{d<d_0\}}|\psi_b|.
$$

Only this weighted bound is taken small. The unweighted norm of the resulting fixed lift can be large. The collar Hardy estimate $\|w/d\|_2\le C\|\nabla w\|_2$ follows along inward collar coordinates from the one-dimensional Hardy inequality and the zero wall trace. Thus $d_0,\tau$ can be fixed with

$$
\left|\int ((w\cdot\nabla)h)\cdot w\right|
=\left|\int ((w\cdot\nabla)w)\cdot h\right|
\le(\nu/2)\|\nabla w\|_2^2.
$$

Use $z=w-H$ in (10). The surface convection $\tfrac12\int_{S_R}(w\cdot n)|z|^2$ cancels its boundary counterpart, and $\int ((w\cdot\nabla)h)\cdot H=0$ by the constant outer value of $H$ and zero total flux. Hence

$$
\nu\|\nabla w\|_2^2+\alpha_R\|w-b\|_{L^2(S_R)}^2
=\nu\int\nabla w:\nabla h-\int ((w\cdot\nabla)h)\cdot w .
\tag{11}
$$

Young's inequality proves the first part of (9). To obtain existence, project the equation for $z$ onto increasing finite-dimensional subspaces with dense union in the test space. Use gradient norm, a Hilbert norm for each fixed $R$ by the wall condition. The pairing of the residual with $z$ is positive on a sufficiently large sphere by the same estimate, since $\|\nabla w\|_2\ge\|\nabla z\|_2-\|\nabla H\|_2$. Brouwer gives zeros with the uniform estimate. Weak $H^1$ convergence and strong $L^4$ convergence in the domain and on the boundary pass the equation to the limit for fixed $R$. Standard local Stokes regularity and iteration in dimension two give smoothness in the fluid and up to the smooth no-slip wall, away from $S_R$. No regularity at the artificial circle beyond the weak formulation is used.

### 6.2. The limiting pressure and the disk identity

Write $V_R(z)=w_R(Rz)$ extended by zero in the solid, $\epsilon_R=\nu/R$. These fields are bounded in $H^1(B_1)$ by (9) and Poincaré with boundary trace. Their traces converge to $b$ with error $O((\alpha_R R)^{-1/2})$ in $L^2(S_1)$. Extract a weak $H^1$ and strong finite-$L^q$ limit $V$ of trace $b$.

For smooth solenoidal tests on the closed disk vanishing near zero, scale (10) and divide by $R$. The gradient term tends to zero. The penalty term is $O(\sqrt{\alpha_R/R})$ and the other surface term is $O((\alpha_R R)^{-1/2})$ by Cauchy–Schwarz. Thus $\int_{B_1}((V\cdot\nabla)V)\cdot z=0$ for these tests. Extend $V$ by $b$ outside $B_1$. The extension has no derivative measure on the circle. It satisfies stationary Euler on the entire plane, because tests crossing the circle are allowed and the cutoff at zero from Section 4 is bounded in value with shrinking support, so it works in the advective formulation with $(V\cdot\nabla)V\in L^1_{\rm loc}$.

Choose the Euler pressure $P$ zero off the disk. Indeed the solenoidal test identity gives $\nabla P=-(V\cdot\nabla)V$ on the plane, with the right side zero in the connected exterior. This pressure has a continuous representative. Here are details to avoid a trace regularity assumption. In two dimensions $\Delta P=2\det\nabla V$ distributionally by local approximation. For a smooth compactly supported pair $f,g$, convolution of their Jacobian with $(2\pi)^{-1}\log|x|$ has sup norm bounded by $C\|\nabla f\|_2\|\nabla g\|_2$. In polar coordinates centered at the evaluation point, integrate by parts to obtain, up to sign and the constant,

$$
\int_0^\infty\frac{1}{r}\int_0^{2\pi}(f-\bar f(r))\,\partial_\theta g\,d\theta\,dr.
$$

Apply circular Poincaré and Cauchy–Schwarz. Approximate the two components of $V-b$ in $H^1$ by smooth functions supported in a common ball. The logarithmic potentials converge uniformly by bilinearity. The difference of $P$ and the resulting potential (with factor $2$) is a harmonic distribution, hence smooth. This proves continuity, including at the center and across the unit circle.

Set $\Phi=P+|V|^2/2$. Taking the trace of Euler stress via the divergence of $(V\otimes V+PI)x$ gives

$$
2\int_{B_1}\Phi=\int_{S_1}(b\cdot n)^2\,ds=\pi |b|^2.
\tag{12}
$$

Equivalently subtract $b\otimes b$ first and test the resulting divergence-free compactly supported tensor against $x$ cut off outside the disk. We next prove $\Phi\le |b|^2/2$ almost everywhere.

### 6.3. Passing head inequalities on circles

For any fixed compact annulus strictly inside the punctured disk the $V_R$ are uniformly bounded there. Apply the disk-center estimate of Korobkov–Ren (Corollary 4 of [the velocity estimates](https://arxiv.org/pdf/2405.17884)) on small disks contained in a slightly larger annulus, choosing radii by the local $L^2$ bound. The estimate is invariant under velocity division by the viscosity followed by multiplication back. The scaled pressure $P_R$ satisfies $\nabla P_R=\epsilon_R\Delta V_R-(V_R\cdot\nabla)V_R$. Its gradients are bounded in local $L^2$ there. To see this, with $W_R=\operatorname{curl}V_R$ test its equation with $\zeta^2 W_R$ for a smooth compactly supported cutoff in the larger annulus. Integration by parts and absorption give

$$
\epsilon_R\int\zeta^2|\nabla W_R|^2
\le C\epsilon_R\int |\nabla\zeta|^2 W_R^2+
 C\int |V_R||\zeta\nabla\zeta| W_R^2 .
$$

In particular $\epsilon_R\nabla W_R\to0$ in local $L^2$ and $\Delta V_R=\nabla^\perp W_R$ with the convention in (6). Normalize $P_R$ by matching the average of $P$ on one fixed interior annulus. Connectedness, Poincaré and compactness give, after extraction, $P_R\to P$ strongly in local $L^2$ away from zero and the outer boundary.

For almost every radius in $(0,1)$ the traces of both fields converge in $L^2$ on its circle after one diagonal extraction on compact annuli. Their summed squared tangential derivative norms have finite liminf there by Fatou. For a fixed such radius one can thus take a further subsequence with uniform convergence on that circle by one-dimensional compactness. For a **pair** of radii take the inner one first, then select an outer one from the full-measure set for the resulting subsequence. There is no assumption of simultaneous derivative bounds at independently selected radii.

Find inner radii tending to zero with $\operatorname{osc}_{S_r}\Phi\to0$. The circular energy $E(r)=\int|\partial_\theta V|^2d\theta$ is integrable in $dr/r$, and $|\bar V(r)|=O(1+\sqrt{\log(1/r)})$ by radial Cauchy–Schwarz from a fixed regular radius. Select radii where $(1+\log(1/r))E(r)\to0$ using divergence of $\int_0^{1/2}dr/(r(1+\log(1/r)))$. The oscillation of $|V|^2$ then vanishes by the circular Sobolev estimate, and $P$ is continuous. All choices can be made inside any prescribed full-measure set.

Outer radii $s\uparrow1$ can likewise be chosen with $\|\Phi-|b|^2/2\|_{L^\infty(S_s)}\to0$. On $1-2h<s<1-h$ the $L^2(d\theta)$ norm of $V-b$ is $o(\sqrt h)$ by the trace and the radial derivative energy in the shrinking collar. At suitable radii its angular derivative norm is $o(1/\sqrt h)$ by averaging. The one-dimensional squared sup norm is bounded by a constant times the squared $L^2$ norm plus the product of these two norms. Use continuity of $P$ and its exterior normalization. Thus for each inner radius above choose a paired outer radius as close to one as needed, with both circles admitting simultaneous uniform convergence along a further subsequence.

For the viscous head $\Phi_R=P_R+|V_R|^2/2$ we have

$$
\epsilon_R\Delta\Phi_R - V_R\cdot\nabla\Phi_R=\epsilon_R W_R^2.
\tag{13}
$$

Whenever $r<s$ enclose the solid and lie strictly inside the outer boundary,

$$
\min_{S_r}\Phi_R\le\max_{S_s}\Phi_R .
\tag{14}
$$

Otherwise choose a regular value strictly between those extrema in the annulus. Fill the inside of $S_r$ down to the solid and adjoin the superlevel part between the circles. Its free boundary consists of level curves with strictly negative outward derivative of the head. The advective flux integrates to zero by incompressibility since the level is common and the wall velocity vanishes. On the wall $\partial_n\Phi_R=\partial_n P_R=\epsilon_R n\cdot\nabla^\perp W_R$, whose integral vanishes by tangential differentiation around the closed wall. The integral of the left side of (13) would be negative, a contradiction. This argument uses a minimum on the inner circle and does not require constant pressure on the obstacle.

The maximum principle on the intervening annulus now gives
$$
\sup_{r\le|z|\le s}\Phi_R\le\max_{S_s}\Phi_R+\operatorname{osc}_{S_r}\Phi_R .
$$
Pass to each chosen pair by the two uniform circle convergences and local convergence in measure in the annulus. Send the inner radius to zero and the outer one to one. This proves the asserted upper bound on $\Phi$.

By (12) the head is constant almost everywhere. Euler's equation yields $(\operatorname{curl} V)V^\perp=0$ almost everywhere. On the zero set of $V$ its weak derivatives vanish almost everywhere by Sobolev locality. Thus the curl vanishes throughout in the weak sense. Incompressibility and the constant trace give $V=b$ by harmonicity. All subsequential limits agree, proving (9).


## 7. What is left for the traction family

Take a subsequence of Theorem 4 converging on fixed compact sets to an exterior solution $w$. Such subsequences exist by (9), Poincaré from the wall on bounded sets and stationary interior and local wall regularity. Let $a$ again be the actual uniform limit of $w$ at infinity.

**Corollary 5.** For this subsequence, $a=b$ if and only if for one fixed arc $I$ as in Theorem 1 the area fraction in $C_I$ vanishes on every sequence of annuli $s_R A$ with

$$
s_R\longrightarrow\infty,\qquad s_R/R\longrightarrow0 .
\tag{15}
$$

This is a condition only on strictly intermediate radii. No test is needed at the scale of the artificial boundary.

Here are the adaptation details.

*Uniform interior control.* In physical variables the mean on $S_R$ tends to $b$ by (9). Apply Theorem 2 of [Korobkov–Ren](https://arxiv.org/pdf/2405.17884) on annuli with outer end tending to $R$. For inner radius $t\ge 2R_*$ the factor in that estimate is at most $C\sqrt{\log(2+ C\nu/(tB))}$ since the maximum absolute mean is at least $B/2$ for large $R$. Traces of circular means converge to the boundary mean for each fixed $R$ by $H^1$. Consequently all these means are bounded. Circular Poincaré and the energy bound give uniform scaled $L^2$ bounds on annuli of fixed radius ratio. Corollary 4 of the same paper on interior disks of radii comparable to distance to the origin (choose the circle by averaging) gives a pointwise bound up to $R/2$ outside a fixed core. In the core the uniform local estimate follows from the wall condition and local stationary regularity. In detail, on fixed bounded collars the $H^1$ bound gives $L^4$ control, hence $L^{4/3}$ control of convection. Local Stokes estimates give $W^{2,4/3}$ velocity control on smaller collars including the smooth Dirichlet wall, which embeds into $L^\infty$ in dimension two. The pressure modulo constants needed locally is controlled by the divergence estimate on fixed smooth bounded subdomains applied to the equation in $H^{-1}$ (equivalently test with a bounded right inverse of divergence on mean-zero data). These estimates also justify local compactness at the wall.

*Extension for the kernel estimate.* Extend each $V_R-b$ solenoidally beyond the unit disk by taking its stream function of mean zero in $B_1$, extending in $H^2$ and multiplying by a fixed smooth cutoff equal to one near the closed disk and zero outside $B_2$. Then take the rotated gradient. This is possible by simple connectivity, zero extension of the velocity in the solid before subtracting $b$, and the ordinary Sobolev extension on the disk. The stream functions have bounded $H^2$ norms by Poincaré and the rescaled $H^1$ bound. Rescaling back and adding $b$ gives uniform gradient control on the plane. For (2) the pointwise bound is used only when $d_j$ is large and only up to radius $5T r_j$ (or $10T r_j$ for the area covering). Take $H=\lfloor\log_2(R/32)\rfloor$. These radii are then well inside $R/2$, so no sup bound on the Sobolev extension is used. For small $d_j$ the elementary curl bound suffices. Equation (7) only needs the gradient bound and the compact support of the difference from $b$.

*Sufficiency.* By (15) and Lemma 3 every intermediate profile is constant, using the same cutoff at zero as before. At fixed positive ratios to $R$, Theorem 4 gives $b$ in the disk, in particular on all the annuli used up to $H$. Therefore the diagonal argument of Section 4 gives vanishing tail fluctuations up to $H$, and $m_H\to b$. Equation (1) applied to the extension proves $a=b$.

*Necessity.* If $a=b$, the right side of (11) tends to
$\nu\int \nabla w:\nabla h-\int ((w\cdot\nabla)h)\cdot w$,
by fixed-support convergence. This is the exterior force paired with $b$ in the convention of the power identity. Indeed integrate the momentum equation against $h$ on a fixed enclosing region, using $h=-b$ at the wall, $h=0$ on the enclosing contour and no slip. The traction may equivalently be computed with the symmetric stress since $(\nabla w)^T n=0$ on the no-slip wall by tangential differentiation and incompressibility. The exterior energy equality used in Section 4, valid for a nonzero far vector, identifies the pairing with $\nu\int|\nabla w|^2$. Since the penalty term is nonnegative, lower semicontinuity gives convergence of gradient norms and tightness in the physical fluid disks (extend the gradients as arrays by zero). All intermediate profiles are therefore constant. The argument just given then gives uniform closeness of annular means to $b$ in the tail up to $H$, proving (15)'s area condition.

Theorem 4 and Corollary 5 still allow a nonconstant Euler limit on the whole plane at an intermediate scale. Uniformity on the unit disk after rescaling is in finite integral norms, so it cannot exclude this possibility in a shrinking region. The missing unconditional step is to rule out such an event for at least one family or to construct an exterior flow by another route.


## 8. A necessary loss of vorticity regularity

The intermediate obstruction can be restricted further. This step applies to either exhaustion, with no smoothness assumption on the velocity convergence.

**Proposition 6.** Let $v$ be any velocity profile at scales (15), and $\omega=\operatorname{curl}v$. If

$$
\omega\in W^{1,1}_{\rm loc}(\mathbb R^2\setminus\{0\}),
\tag{16}
$$

then $v$ is constant. In particular Theorem 4 gives the prescribed far field if every intermediate profile has (16). If matching fails for this family, one whole-plane profile both sees every angular sector and fails (16). The point removed in (16) is where the obstacle collapsed.

**Proof.** Denote the rescaled velocities by $v_k$, the viscosities by $\epsilon_k\to0$ and the curls by $\omega_k$. Use stream functions $\psi_k$, $\nabla\psi_k=(-v_{k,2},v_{k,1})$, normalized at zero via the extensions. On bounded sets they converge uniformly along a subsequence by local uniform velocity bounds and strong local $L^2$ convergence. Denote the limit by $\psi$. In particular the profile is globally bounded with finite enstrophy. All differential tests below stay on fixed compact subsets of the punctured plane and are eventually in the fluid.

First (16) gives continuity of $v$ off zero. Localize $\omega$ there with a smooth compactly supported cutoff. For any smooth compactly supported scalar $f$,
$$
2\pi\|K_0*f\|_\infty\le\sup_z\int\frac{|f(y)|}{|y-z|}\,dy\le\|\nabla f\|_1 .
$$
Indeed write the integral in polar coordinates about $z$, use the integral of the absolute radial derivative from the current radius to infinity, and reverse the integrations. By smooth approximation, the velocity of the localized vorticity is continuous. The difference from $v$ is harmonic wherever the cutoff is identically one, by the div-curl identities. Thus $\psi$ is $C^1$ off zero. It is also locally $W^{2,2}$. The critical values off zero have measure zero by the [Sobolev Morse–Sard theorem](https://arxiv.org/pdf/1201.1416), Theorem 4.1, applied to compactly supported localizations in $W^{2,1}$ and then a countable exhaustion. Omit also the value $\psi(0)$.

On any regular coordinate chart $(s,t)$ with $t=\psi$ the Euler equation gives $v\cdot\nabla\omega=0$ almost everywhere. In fact $\operatorname{div}(\omega v)=0$ by taking the curl, and one can apply the product rule by local smooth approximation of $\omega$ in $W^{1,1}$ and $L^2$, since $v$ is bounded and solenoidal. Thus $\omega$ is a function of $t$ alone in each small coordinate rectangle, by the Sobolev chain rule and absolute continuity on lines. The one-dimensional function belongs locally to $W^{1,1}$, with a continuous representative, so these representatives agree on overlapping charts. In particular $\omega$ is constant along each connected component of a regular level.

By coarea, for almost every such level $t$ the integral of $|\omega|^2/|v|$ along it is finite. A component with nonzero vorticity must therefore have finite length since $v$ is bounded. It is closed in the plane, avoiding zero and with no critical point, and hence is a simple closed curve. In detail, a connected unbounded curve has infinite length, and a compact connected regular one-manifold without boundary is a circle.

Take one such circle and a thin annular tube of nearby regular levels, away from zero. It exists by using a smooth auxiliary vector field transverse to the compact curve, with positive derivative of $\psi$ throughout a small neighborhood. In the tube $\omega=f(\psi)$ with $f$ locally $W^{1,1}$. We claim $f'=0$ in a smaller tube.

First choose a smooth cutoff $g(\psi_k)$ with $g$ supported strictly between the two bounding level values and equal to one on an inner interval. Uniform convergence ensures it vanishes on neighborhoods of the two boundaries, so extend the test by zero outside the tube. The equation for $\omega_k$ tested with $g(\psi_k)^2\omega_k$ gives

$$
\int g(\psi_k)^2|\nabla\omega_k|^2
\le 4\int |g'(\psi_k)|^2 |v_k|^2\omega_k^2 .
$$

Convection drops out exactly and the viscosity cancels. Hence on a slightly smaller tube $\nabla\omega_k$ converges weakly in $L^2$ to $\nabla\omega$ after extraction, by the uniform velocity and enstrophy bounds.

Now use any smooth $h$ supported strictly inside the smaller range of levels, and a primitive $H'=h$. With $J_0(x_1,x_2)=(-x_2,x_1)$, the exact head identity is

$$
J_0\nabla\Phi_k=-\epsilon_k\nabla\omega_k+\omega_k v_k .
$$

Its pairing in the tube with $\nabla H(\psi_k)$ integrates to zero. Indeed $H(\psi_k)$ is constant on each bounding loop, possibly with different constants, and the flux of the rotated gradient of the single-valued head is zero on each loop separately. This holds also for loops surrounding the obstacle. Since $v_k\cdot\nabla\psi_k=0$, divide by $\epsilon_k>0$ to get

$$
\int h(\psi_k)\nabla\omega_k\cdot\nabla\psi_k=0 .
$$

Pass by weak-strong convergence and use coarea to obtain
$$
\int h(t) f'(t)\left(\int_{\{\psi=t\}\ {\rm in\ tube}} |v|\,d\ell\right)dt=0.
$$
The weight is positive there, proving the claim.

These tubes cover all points with nonzero vorticity on the good regular levels. Use a countable subcover of the smaller open tubes on which the claim holds. Off the critical set the omitted values have area-null preimage by coarea. On the critical set the velocity vanishes and thus the curl vanishes almost everywhere. On the zero set of $\omega$ its gradient is zero almost everywhere by (16). Consequently $\nabla\omega=0$ almost everywhere on the punctured plane. By connectedness and global square integrability the constant is zero. The curl of the locally $H^1$ velocity cannot carry a point mass. Hence $v$ is a bounded entire harmonic field and is constant.

The closed-streamline mechanism is related to the Prandtl–Batchelor principle. This proof uses compactness of vorticity **inside regular tubes**, without assuming strong gradient convergence on entire annuli. A sufficient, stronger test in the traction construction is a uniform bound on $s^{2-2/p}\|\nabla\operatorname{curl}w_R\|_{L^p(sA)}$ along intermediate scales for one $p>1$. Scaling and local Poincaré with the enstrophy bound then give (16) on each compact annulus by weak compactness, using finitely many overlapping annuli at comparable scales. More generally it suffices that on each compact annulus, along any intermediate rescaling, the rescaled vorticity gradients be uniformly integrable in $L^1$. Weak compactness in $L^1$ then identifies the distributional derivatives of the weak $L^2$ limit as $L^1$ functions. A bare bounded $L^1$ norm does not justify this step. These conditions have not been established for arbitrary data. In particular this argument does not rule out limiting vorticity with interfaces away from the collapsed point.

