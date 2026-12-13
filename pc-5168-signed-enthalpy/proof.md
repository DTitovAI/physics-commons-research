# Uniqueness across moving vacuum boundaries and countably many compressions

**PC-5168 · Denis Titov, Independent researcher · Partial result**

## 1. Results and scope

Take the [one-dimensional Cauchy problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5168) with $a>0$, $\gamma>1$,

$$
 \rho_t+m_x=0,\qquad m_t+(\rho u^2+p(\rho))_x=0,\qquad
 m=\rho u,\qquad p(\rho)=a\rho^\gamma .
$$

Physical boundedness means bounded density and bounded velocity on the gas. Put $u=0$ on vacuum for evaluating products with density. All assertions of uniqueness concern $(\rho,m)$ almost everywhere. It suffices that the competitor have local $L^1$ initial attainment and satisfy the mechanical energy inequality. This includes all competitors in the question, since the mechanical pair is smooth convex in the gas and extends continuously on bounded physical cones.

* **Theorem 1** below gives comparison estimates across vacuum using a signed extension of the reference enthalpy. **Corollary 2** gives uniqueness up to any time of smooth physical-vacuum motion with separated free boundaries. Compression, multiple components and nonzero acceleration of a vacuum edge are allowed.
* **[Theorem 3](clouds.md)** gives global uniqueness for a class of data made of countably many clouds. The solution can have nonintegrable maximal compression rate at the initial time. For $\gamma>3$ its density can have infinite variation on a fixed compact interval at every finite time. For $\gamma=3$ we give an explicit class with infinitely many rebounds accumulating at zero.
* **[Theorem 4](rarefaction.md)** treats general bounded nondecreasing characteristic invariants, with both expanding families, allowing initial jumps and vacuum. This uses the zero-cost part of the comparison. No affine structure is needed there.

These are sufficient conditions on the reference or on the initial data. None restricts the competitor to the same form. Uniqueness for arbitrary bounded physical data, in particular through general interacting shocks, remains open here.

## 2. A signed comparison

Let $H(s)=a s^\gamma/(\gamma-1)$, $\eta=\rho u^2/2+H(\rho)$, $q=u(\eta+p(\rho))$. Use Lipschitz comparing functions $U,B$ and put

$$
 r=\left(\frac{\gamma-1}{a\gamma} B_+\right)^{1/(\gamma-1)},\quad
 \Pi(B)=p(r),\quad \Pi'(B)=r .
$$

$B$ equals the specific enthalpy $H'(r)$ where $r>0$. In empty space it may be negative. Define

$$
 \begin{aligned}
 D&=\eta-Um+(U^2/2-B)\rho+\Pi(B)
    =\tfrac12\rho(u-U)^2+J,\\
 J&=H(\rho)-B\rho+\Pi(B),\\
 Q&=q-U(\rho u^2+p(\rho))+(U^2/2-B)m+U\Pi(B)\\
  &=uD+(u-U)(p(\rho)-p(r)).
 \end{aligned} \tag{1}
$$

For $B>0$, $J=H(\rho)-H(r)-H'(r)(\rho-r)$. For $B\le0$, $J=H(\rho)+\rho|B|$. Thus $D\ge0$ and it vanishes exactly at the reference state $(r,rU)$. The extra term $\rho|B|$ pays for errors in extending the velocity across a free surface.

**Theorem 1.** On a finite time interval let $B,U$ be bounded and locally Lipschitz up to the initial slice. Define

$$
 E=U_t+UU_x+B_x,\qquad L=B_t+UB_x,\qquad k_-=(-U_x)_+ .
$$

Assume almost everywhere in $B>0$ that $E=0$ and $L=-(\gamma-1)B U_x$. In $B\le0$ suppose $|E|\le e(t)\sqrt{|B|}$, $L\ge -l(t)|B|$ for nonnegative functions $e,l$. The following pointwise-in-space costs suffice, taking any common nonnegative integrable majorant $K(t)$,

$$
 \begin{cases}
 \max(2,\gamma-1) k_- & (B>0),\\
 \max(2,\gamma-1) k_-+l(t)+ e(t) & (B\le0).
 \end{cases} \tag{2}
$$

Here $e,l$ can also be chosen locally in each piece if the displayed total is majorized. Then for almost every $t$ and any $R>0$,

$$
 \int_{|x|<R}D(t,x)\,dx
 \le \exp\!\left(\int_0^t K\right)
 \int_{|x|<R+C t}D(0,x)\,dx. \tag{3}
$$

The speed $C$ depends only on upper bounds on the densities and velocities and on $a,\gamma$. For finite total relative energy one may take the whole line. In particular, if the reference is a physical solution, any bounded admissible competitor with its initial data coincides with it.

**Proof.** Use the test multipliers $-U$ and $U^2/2-B$ in the momentum and mass equations and add the energy inequality. The derivatives of the two pressure terms in (1) contribute $rL+U_x\Pi(B)$. Directly,

$$
 D_t+Q_x\le
 -\rho(u-U)E-U_x[\rho(u-U)^2+p(\rho)-p(r)]-(\rho-r)L . \tag{4}
$$

This uses no derivative of $r$. The chain rule for the continuously differentiable $\Pi$ suffices. Smooth the locally Lipschitz multipliers on compact sets and use local $L^1$ convergence of their derivatives. All products at the initial slice have the required traces by uniform continuity on bounded physical cones.

In the gas the right side is $-U_x[\rho(u-U)^2+(\gamma-1)J]$. In vacuum use

$$
 \rho |u-U|\sqrt{|B|}\le \tfrac12\rho(u-U)^2+\rho|B|,\qquad
 p(\rho)=(\gamma-1)H(\rho).
$$

This proves $D_t+Q_x\le K D$ in distributions, including across the moving boundaries.

For clarity, $|Q|\le C D$ uniformly down to vacuum. At $r=0$ this follows immediately. If $\rho<r/2$, then $|p(\rho)-p(r)|\le C J$ by scaling to $\rho/r\in[0,1/2]$. Otherwise

$$
 |p(\rho)-p(r)|^2 \le C\rho^\gamma J\le C'\rho J.
$$

Indeed scale by $\rho$ and take $r/\rho\in[0,2]$. The ratio of the two dimensionless factors is bounded, with a removable limit at one by Taylor expansion. Young's inequality now gives the claim. Multiply by the time factor $\exp(-\int_0^s K)$ and test with an increasing approximation of the step in $R+C(t-s)-|x|$. The slope term is nonpositive. Passing to Lebesgue times yields (3), first for rational radii and then for all radii by continuity. Increasing $R$ gives the global form. $\square$

## 3. Smooth physical vacuum

**Corollary 2.** Suppose on $[0,T]$ the gas consists of finitely many bounded moving intervals whose closures stay separated, with smooth edge paths moving at the fluid velocity. In the gas suppose the density is positive, the Euler equations hold classically, and the velocity $U$ and enthalpy $B=H'(r)$ have bounded $C^2$ extensions to the closed gas regions. Assume $B=0$ at the edges with strictly negative outward derivative bounded away from zero. Extend mass and momentum by zero. Then the resulting solution is unique in the bounded physical entropy class on this interval.

Indeed the two equations in the gas for $U,B$ in Theorem 1 are just Euler divided by positive density and the enthalpy transport law. The physical balances extend distributionally. To see this for any smooth entropy pair continuous at the reached vacuum states, subtract the constant vacuum pair and integrate inside the moving intervals truncated a distance $\epsilon$ from the boundaries. The edge terms tend to zero by continuity, bounded speeds and finite boundary length. The initial trace follows by dominated convergence. No derivative of the density at the boundary is required.

In an exterior collar of a right or left edge $x=s(t)$ set $d=\sigma(x-s(t))$, $\sigma=1$ or $-1$ pointing out of the gas, and put

$$
 U(t,x)=s'(t),\qquad B(t,x)=-h(t)d,\qquad h=-\sigma B_x(t,s(t)_{\rm gas})>0.
$$

The signed acceleration satisfies $s''=\sigma h$ by the interior velocity equation at the moving boundary. Thus $E=0$ and $L=-h'd$ in this collar. The ratio $|h'|/h$ is bounded. Use collars of fixed small width and smoothly interpolate in their outer halves to $U=0,B=-1$. The interpolated $B$ stays strictly negative there, bounded away from zero. All costs in (2) are bounded, proving the corollary. This permits an outward acceleration even though there is no fluid outside the edge.

## 4. A useful consequence for approximation

Let $(r_j,U_j,B_j)$ obey Theorem 1, with uniform bounds on density and velocity. For any bounded physical data $Y_0$ suppose for each fixed $R,T$,

$$
 \exp\!\left(\int_0^T K_j\right)
 \int_{|x|\le R+CT} D_j(Y_0)(0,x)\,dx \longrightarrow 0 . \tag{5}
$$

Then there is at most one bounded entropy solution with those data. Indeed any two such solutions approach the same comparisons in measure on every bounded spacetime cylinder by (3). To justify this, $D$ dominates the usual relative energy with enthalpy $H'(r)$, also at $r=0$. On compact physical cones this latter expression is continuous in $(\rho,m,r,U)$, zero exactly when $(\rho,m)=(r,rU)$. Its minimum at any fixed positive separation is positive. For different solution bounds take a common larger $C$. There is no need for $\int K_j$ itself to stay bounded. Condition (5) controls the product of the initial relative error with the amplification.
