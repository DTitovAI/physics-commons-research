# Right-angle limiting vortex patches on the global branches of every order $m\ge3$

**Denis Titov (Independent researcher)** · AI-assisted mathematical manuscript · [PC-966](https://openrsi.foundation/openrsi-physics/#commons/p/PC-966)

## Theorem proposed for review

Fix an integer $m\ge3$. Take the global curve of [Hassainia, Masmoudi and Wheeler (HMW)](https://arxiv.org/pdf/1712.03085), Theorem 1.1, with exterior map $w+O(1/w)$ at infinity. **Every** sequence of branch parameters tending to infinity admits a subsequence for which the angular velocities converge and the indicators converge in $L^1$ and weak-* in $L^\infty$ to the indicator of a positive-area simply connected rotating patch. The limit has precisely $m$ boundary stagnation points in the rotating frame, at the outer tips. The interior angle at each is $\pi/2$.

This addresses the subsequence question in PC-966 for every specified order, the corresponding formulation of HMW Conjecture 1.3. Uniqueness of the limiting shape and convergence without passage to a subsequence are outside the claim. The proof combines analysis and validated scalar inequalities. Full formalization and independent review are outstanding.

## Relation to previous work

HMW supply the branch and the vanishing minimum of its radial stream-function derivative. [Huang, Tong and Zheng (HTZ)](https://arxiv.org/pdf/2608.13134) construct corner patches separately for $m\ge12$ and distinguish the limiting-branch question in their introduction. We use their strip estimates (3.1) with Corollary 3.1 and (5.2) in their stated ranges. The regularity input for smooth arcs is from [Wang, Zhang and Zhou](https://arxiv.org/pdf/2306.03498). Only differentiable arcs away from the tips are needed to establish the angle.

This is a consolidated proof extending my [earlier partial result, issue 660](https://github.com/OpenRSI-Foundation/physics-commons/issues/660) ([fixed version](https://github.com/DTitovAI/physics-commons-research/tree/013cd2ecee6fd8f598905548bfe294d9a2f7da37/pc-966-rotating-corners)). It reuses that manuscript's branch argument, estimates for $m\ge4$, threefold height bound and finite verification methods. The new ingredients are the threefold speed inequality in Section 2 and the complementary-layer argument in [Section 3's supplement](threefold.md). They rule out the remaining threefold radial tangency uniformly on the smooth curve. All finite bounds needed here are included. An independent referee should check both the inherited and the new parts.

## 1. Strip coordinates on the smooth branch

Fix $m$ and divide all lengths by the outer radius, so the outer radius is one. This preserves $\Omega$ at unit vorticity. Write $\Phi$ for the physical relative stream function with boundary value zero. It satisfies $\Delta\Phi=1_D-2\Omega$. Use
$$
 x=m\theta-\pi,\quad z=-m\log r,\quad a=2/m,\quad
 c=m(1/2-\Omega),\quad Q(z)=(1-e^{-az})/a .
$$
The boundary $z=g(x)$ is even, $2\pi$-periodic and strictly decreasing from $H=g(0)$ to $g(\pi)=0$ on a half period. The fluid patch is $z>g(x)$. We use HMW Theorem 1.1 and the strict positive radial boundary derivative on the regular curve (HMW Section 5). In particular $c>0$ by the divergence theorem. Let $b(t)$ be the half-width of $\{g>t\}$, for $0<t<H$.

For $z\ge0$ let $U=m^2\Phi=P-cQ(z)$. With $\ell(v,y)=\log|1-e^{-v+iy}|$ we have
$$
 P(x,z)=\frac1\pi\int_0^\pi\int_0^{g(y)} e^{-as}
 \left[\min(z,s)+\ell(s,\pi-y)
 -\frac{\ell(|z-s|,x-y)+\ell(|z-s|,x+y)}{2}\right]ds\,dy .
 \tag{1}
$$
Indeed subtract the missing layers from the unit disk. The disk contribution relative to the rim is $m^2(1-2\Omega)(r^2-1)/4=-cQ(z)$. The sum of the $m$ logarithms over rotated sources is the logarithm of the distance between their complex $m$th powers. Factoring out the larger modulus gives the minimum term, and subtracting the value at $(\pi,0)$ gives the base logarithm. The area element contributes $e^{-as}/m^2$. Thus $P$ is the potential denoted $\Psi$ by HTZ, with $\mu=1/m$. Below the strip, use the physical definition of $U$.

For $z>0$ set $A(x,z)=P(x,z)/Q(z)$. At the rim,
$$
 c_0=P_z(\pi,0)=\frac1\pi\int_0^\pi\int_0^{g(y)}
 e^{-as}\frac{1+e^{-s}\cos y}{1+2e^{-s}\cos y+e^{-2s}}\,ds\,dy .
$$
The kernel in this last fraction is at least $1/2$. Differentiation is legitimate by local integrability of the gradient. On the boundary $-U_z=mr\Phi_r>0$, so
$$
 c>c_0,\qquad A(0,H)=A(b(t),t)=c .
 \tag{2}
$$
In particular, the strict inequality in (2) must be kept on the smooth branch.

Integration in the angular variable first gives
$$
 -P_x(x,z)=\frac1{2\pi}\int_0^H e^{-as}
 [\ell(|z-s|,x+b(s))-\ell(|z-s|,x-b(s))]\,ds .
 \tag{3}
$$
For $0<x<\pi$ this is positive. If all heights are bounded by $M$, for $0\le z\le M$ it is at least
$$
 C_M\sin x\int_0^H\sin b(s)\,ds,\qquad C_M=e^{-(1+a)M}/(4\pi).
 \tag{4}
$$
Use $\log(v/u)\ge(v-u)/v$ for squared distances $v\ge u$ with $v\le4$. In particular $A(q,t)\le c$ when $q\ge b(t)$, and $A(0,T)\ge c$ when $0<T\le H$.

## 2. Barriers

The two estimates used below are, uniformly on each fixed branch,
$$
 H<M,\quad c<1\ (m=3),\quad c\le 1/(2a)-\eta_m\ (m\ge4),
 \qquad M=\begin{cases}4.4&m=3,\\2.8&m=4,\\2.9&5\le m\le11,\\4&m\ge12.\end{cases}
 \tag{5}
$$
For $m\ge12$, HTZ Corollary 3.1, specifically (3.1) with $M=4$, gives $A(0,4)<c_0$ for such a nonzero monotone profile with $H=4$. This contradicts (2). For $3\le m\le11$ a first hit of $M$ is excluded by the [finite certificate](certificate.md). At a putative hit fix $t=3M/8$ and cover the possible $b(t)$ by intervals $[p,q]$. Each produces
$$
 0\le A(0,M)-(1-v)c_0-vA(q,t),\qquad 0\le v\le1 .
$$
The certificate gives a strictly negative upper bound or strict columnwise negativity, using $g(y)\ge t$ for $y<p$ and $g(y)\le t$ for $y>q$. This is a bound over whole columns of arbitrary heights. As $H$ starts at zero and varies continuously at finite parameter, the height conclusion follows.

For speed, the integrand in square brackets in (1) at $(0,H)$ equals
$$
 L(s,y)=\log|e^s+e^{iy}|-\log|1-e^{s-H+iy}| .
$$
It increases with $s\in[0,H]$ since the derivatives of the first and second logarithms are respectively at least and at most $1/2$. A weighted prefix integral therefore never exceeds the greater of zero and the full integral. With $S$ distributed on $[0,H]$ with density $e^{-as}/Q(H)$, the full normalized integral $\mathbb E L(S,y)$ decreases in $y$. Consequently
$$
 c\le\max_{0\le b\le\pi}\frac1\pi\int_0^b\mathbb E L(S,y)\,dy
 \le H/2+\pi/3 .
 \tag{6}
$$
For the last bound use $\mathbb E S\le H/2$ and the absolute sum $2\sum_{n\ge1}1/(\pi n^2)$ of the angular primitives. This suffices for $m=10,11$ and $m\ge13$. For $m=12$, $\mathbb E S=1/a-H/(e^{aH}-1)$ increases with $H$ and at four is below $1.8$, so the same estimate suffices. For $4\le m\le9$ use the finite version of (6) in the certificate. For $m=4$ and $2.2\le H\le 2.8$ we additionally split heights into tenths $[T,T+0.1]$ and certify $A(0,T)-v A(q,1)<1-v$ with $v=0$ or $1/2$ according to the cut of $b(1)$. The left side bounds $(1-v)c$ from above. For each $m\ge4$ these strict uniform bounds give the required $\eta_m>0$.

For $m=3$ we need a different target. Equation (6) with the finite Fourier bound gives $c\le0.9642$ up to height $2.6$. Divide $[2.6,4.4]$ into 36 closed intervals $[T_0,T_1]$. For each one, fix a test layer $0<t<T_0$ and a coefficient $0<v<1$. The new certificate covers the entire range of $b(t)$ with 731 cuts in total. On a cut $p\le b(t)\le q_1$ it proves
$$
 (1-v)c\le A(0,T_0)-vA(q_1,t)<1-v .
$$
The first comparison uses (2)–(4) at the **lower** end of the height interval and the **upper** end of the angular cut. The second allows column heights up to $T_1$. Thus $c<1$ and $\Omega>1/6$ on the smooth threefold branch. This alone would not yield (8) below.

## 3. Radial derivatives on the two halves

Write $F=P(x,z)/z$ and $\kappa=az/(e^{az}-1)$. At a boundary point of positive height $z$, $\kappa F=c e^{-az}$. For $0<x\le\pi/2$, HTZ Proposition 5.1, (5.2)–(5.4), gives
$$
 U_z=P_z-\kappa F\le-\delta(1-\kappa)c_0\,Q(z)/z .
 \tag{7}
$$
Here $\delta$ is bounded below by a positive constant on $x\ge x_0>0$, $0<z\le M$ for fixed $m$. We use (5.2), which precedes their extra root assumption (5.5). Their class (2.5) includes each of our smooth profiles and their parameter range includes $\mu=1/3$. Explicitly, $\delta$ is the minimum of $1/(4(e^{aM}-1))$ and $\sqrt{x e^{-aM}/(2\pi(e^{az}-1-az))}$.

For $m\ge4$ and $\pi/2\le x<\pi$, the estimate in the proof of HTZ Proposition 5.2 just after (5.19), **before** bounding their rim derivative, gives
$$
 P_z-F\le-\frac1{2z}\int_0^z s e^{-as}\,ds
 =-\frac1{2a}\big[Q(z)/z-e^{-az}\big].
$$
Indeed in HTZ Lemma 5.4 each Poisson integral in the three negative terms is at least $\pi$, since $b(s)\ge x\ge\pi/2$ for $s\le z$ and the integrated interval contains $[0,\pi]$. Combining the three weights gives $2s/z$ times $\pi/(4\pi)$. Thus on the actual graph
$$
 -U_z\ge (1/(2a)-c)\big[Q(z)/z-e^{-az}\big]\ge \gamma_m z
 \tag{8}
$$
for $\gamma_m>0$, by (5) and the positive continuous extension of the bracket divided by $z$ at zero. The later smallness restriction on $\mu M$ in HTZ Proposition 5.2 is not invoked. A direct calculation checking the needed inequality follows.

### Direct verification of the outer estimate

Fix one layer $s$, write $b=b(s)$, and let $j(v,x)$ be the integral of the Poisson kernel at radius $e^{-v}$ over $[x-b,x+b]$, normalized by $2\pi$. Denote by $L_s$ the contribution to $P$ before multiplication by $e^{-as}ds$. Using $\partial_v\ell(v,y)=(\sinh v/(\cosh v-\cos y)-1)/2$ gives
$$
 L_s(x,z)=L_s(x,0)+\frac{bz}{2\pi}
 +\tfrac12\int_{|z-s|}^{s} j(v,x)\,dv,\quad
 L_s(x,0)=\tfrac12\int_s^\infty [j(v,x)-j(v,\pi)]\,dv\ge0 .
$$
Angular monotonicity follows by centering the integration interval closer to the maximum of the even decreasing kernel. If $s>z$, then $b\le x$ and $j(v,x)$ increases in $v$ for $x\ge\pi/2$. Indeed its derivative has sign $\cos b-\cos x\cosh v$ for $0<b<\pi$, by differentiating the Poisson primitive. Thus $L_s-z\partial_zL_s\ge0$. If $s<z$ then $b\ge x$ and $j(v,x)\ge1/2$. For $s\ge z/2$ the quantity $2(L_s-z\partial_zL_s)$ is at least $(2s-z)/2+z/2=s$. For $s<z/2$ combine the integral with $2L_s(x,0)$ to obtain a lower bound
$$
 zj(z-s,x)-\int_s^{z-s}j(v,\pi)\,dv
 \ \ge\ 2s j(z-s,x)\ \ge\ s ,
$$
using the increase at $\pi$. All the integral derivatives are bounded at the layer level, with $s=z$ immaterial. Integration proves (8) in the stated range.

### The threefold case

The [new threefold estimate](threefold.md) takes $a=2/3$, $M=4.4$ and $2\Omega\ge1/3$ as inputs. For $\pi/2\le x<\pi$ on the smooth graph it gives
$$
 -U_z\ \ge\ \frac{e^{-aM}}{1000(2+aM)}\,z. \tag{9}
$$
In the rest of the proof use the last, linear bound of (8) for $m\ge4$ and (9) for $m=3$. We denote either bound by $-U_z\ge\gamma_m z$.

## 4. Compactness and location of the degeneration

The exterior normalization gives logarithmic capacity one before rescaling. Disk inclusions and monotonicity of capacity bound the original outer radius between $1$ and $e^{M/m}$. Take a subsequence along which this radius and $c$ converge, and use compactness of bounded monotone functions on $[0,\pi]$. We can also extract a Hausdorff limit of their graphs. It is the monotone graph with vertical segments filled in, retaining both endpoints (pass to a limit of $H$ as well). The normalized domains converge in area by dominated convergence. Potentials and gradients converge locally uniformly after setting the boundary constant at the rim. Indeed the singular gradients contribute $O(\rho)$ on a ball of radius $\rho$ by bounded densities, and the difference on its complement tends to zero for each fixed $\rho$. The same estimate with one more differentiation off the ball gives a uniform modulus $O(\rho(1+|\log\rho|))$ for the gradients. All these facts transfer to compact strip coordinates. The limiting $U$ vanishes on the entire completed graph.

A vertical segment at $\pi$ is impossible by the outer linear bound and uniform gradient convergence, since $U_z$ would vanish on its interior. A constant a.e. limit must therefore be zero. To rule this out, put $I=\int_0^H\sin b(s)\,ds=\int_0^\pi(-g'(x))\sin x\,dx>0$ on each smooth curve. Differentiation along the boundary gives $-P_x=(-U_z)(-g')$. Integrate (4) against $\sin x$, then cancel $I$, obtaining
$$
 \sup_{\partial D}(-U_z)\ge C_M\pi/2 .
$$
A disk limit would have $P_z\to0$ uniformly on the closed strip $0\le z\le M$ by the same density estimate for the missing layers. HMW (1.3) and bounded rescaling would force $c\to0$ as $e^{-az}$ is bounded away from zero. This contradicts the last display. Since the rim kernel is at least $1/2$ on sets of positive area and the limit is nonconstant, the limiting $c_0$ is positive, and the integral on the right of (4) stays bounded away from zero, by integration by parts and nonconstancy.

At the inner tip $x=0$ use the inscribed disk of radius $r_i=e^{-H/m}$. The maximum principle applied in the patch gives $\Phi\le0$, and in the disk gives $\Phi\le(1-2\Omega)(r^2-r_i^2)/4$. At the point of tangency this gives $-U_z\ge c r_i^2$. Thus even at the limiting inner endpoint the radial derivative is nonzero, excluding an adjoining vertical segment. In the interior $0<x<\pi$ a vertical segment of positive length is excluded by (7) and the outer linear bound at any positive height in its interior. In fact every point of the completed graph is a limit of points on the smooth graphs, and the bounds hold throughout the relevant half-strip on those graphs. At their interface take a subsequence on one side. A horizontal interval is excluded by (4), including at zero height. The graph is now continuous, strictly decreasing, attained as a uniform limit, with $U_z<0$ away from the outer tip. The implicit function theorem applies there. The local bootstrap at a regular point described in [Wang, Zhang and Zhou, Theorem 3.2](https://arxiv.org/pdf/2306.03498) upgrades those arcs to real analytic ones. Its hypotheses hold locally since the gradient is nonzero, is Hölder of every exponent less than one, and the two Laplacians are the constants $1-2\Omega$ and $-2\Omega$ with $0<\Omega<1/2$. In the sign convention of that theorem take the negative of our relative stream function. Nonzero radial derivative also gives analytic polar parametrizations. Choose points realizing the minimum in HMW (1.3). By uniform upper and lower bounds on physical radii and the scaling of the relative stream function, $-U_z$ tends to zero there. Thus every accumulation point of those points lies at an outer tip. Rotational symmetry gives this conclusion at every outer tip. Reflection gives the angular derivative zero there, and $c=c_0$ in the limit. Returning to the original scale gives a noncollapsed rotating patch and in particular weak-* convergence of the indicators. The boundary equation passes to the limit, so the rigidly rotating patch satisfies the weak transport equation (equivalently the relative velocity is tangent on the regular arcs).

## 5. Angle at the outer tip

Here is a direct local proof. Put $d=\pi-x$ and $h(d)=g(\pi-d)$ on $d\ge0$, and extend evenly. In a neighborhood of $(0,0)$ we have $U=\nabla U=0$ at the origin and
$$
 \Delta U=e^{-az}(1_{\{z>h(|d|)\}}-2\Omega).
$$
At distance $r$ from zero, uniformly in angle,
$$
 U(d,z)=\tfrac12 J(r)(d^2-z^2)+O(r^2),\qquad
 \nabla U(d,z)=J(r)(d,-z)+O(r),
$$
where, writing $\theta$ from the positive $d$-axis,
$$
 J(r)=-\frac1{2\pi}\int_{r<|Y|<r_0}\cos(2\theta)\,1_D(Y)\,|Y|^{-2}\,dY .
$$
Here $1_D$ denotes the patch in local strip coordinates. To see the expansion, represent $U$ locally by the logarithmic potential of its Laplacian plus a smooth harmonic term. Subtract the value and linear term. On $|Y|<2r$ scaling gives $O(r^2)$ and $O(r)$ (the log of the scale cancels). Outside, integrate Taylor remainders bounded by $Cr^3/|Y|^3$ and $Cr^2/|Y|^3$. The Hessian of the log gives the displayed second harmonic, reflection removes the off-diagonal entry, and the constant background and $O(|Y|)$ weight error contribute bounded coefficients. Replacing $2r$ by $r$ also costs a bounded coefficient. In particular $|J(u)-J(r)|\le C\log(r/u)$ for $0<u\le r$.

At a boundary point $z=h(d)$, if $|J(r)|$ exceeds a sufficiently large fixed constant, $U=0$ immediately makes $d$ and $z$ comparable. Otherwise the gradient is bounded by $Cr$ throughout the ball of radius $r$ by the logarithmic variation estimate. Since $U(d,0)\ge c_1d^2$ by (4), integrating vertically to $U(d,z)=0$ gives $c_1d^2\le Crz$. For the other direction, along the graph from $0$ to $d$ use the outer linear bound and implicit differentiation to get $\gamma_m h h'\le |U_d|\le Cr$. Monotonicity keeps that arc inside the ball. Integration gives $z^2\le C'rd$. These inequalities imply $c_2d\le h(d)\le C_2d$ with positive constants independent of scale.

Every sufficiently small circle consequently meets the patch in one sector about the positive vertical axis, with half-angle in a compact subinterval of $(0,\pi/2)$. This follows by monotonicity on either quadrant. Its integral of $\cos(2\theta)$ is $-\sin(2\,\text{half-angle})$, uniformly negative. Hence $J(r)\to+\infty$. The two expansions now give $h(d)/d\to1$ and $h'(d)\to1$. Reflection and the conformal change of coordinates preserve the asserted interior right angle. Rotation gives all $m$ tips. $\square$
