# Horizon rotation need not extend under an unrestricted conserved source with null energy

## Scope

This addresses the counterexample alternative in [PC-5094](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5094). Use signature $(-+++)$ and the Ricci convention of positive curvature on the round sphere. Take the Einstein equation $G+\Lambda g=8\pi T$ with **an arbitrary analytic conserved stress tensor satisfying the null energy condition**. There is no separate prescribed matter equation. We exhibit a local real analytic stationary solution, with a compact spherical section and a nonclosed rotation one-form, for which no nonzero rotation of the horizon data extends as a Killing field commuting with the stationary generator. This settles only what follows under the indicated stress-tensor hypotheses. It does not assert a counterexample in vacuum, electrovacuum or an independently specified matter model.

## 1. Metric and horizon

Let $\sigma$ be the unit round metric on $S^2$, $Z=\partial_\phi$ the axial generator and $f=\sin\theta\cos\phi$ the first Cartesian coordinate restricted to the sphere. On $\mathbb R_v\times(-\epsilon,\epsilon)_r\times S^2$ put

$$g=2\,dv\,dr-r^2dv^2+
 w^2\{d\theta^2+\sin^2\theta(d\phi+ar\,dv)^2\},\qquad
 w=1-r^2+r^4 f.$$

Here $a$ is any sufficiently small nonzero real constant and then $\epsilon$ is sufficiently small. The apparent polar singularities are removable. The angular part is $w^2\sigma(dx+ar Z\,dv,dx+ar Z\,dv)$ in invariant notation. It is analytic globally, as are $f,Z$. This coframe change preserves the Lorentz signature. The stationary field $K=\partial_v$ has norm squared $r^2(-1+a^2w^2\sin^2\theta)$, strictly negative off the horizon in the chosen neighborhood. On $r=0$, $K^\flat=dr$ and the differential of its norm squared vanishes. Thus this is a degenerate Killing horizon with compact spatial section.

Its Gaussian null data include $\gamma_0=\sigma$, $h_0=a\sigma(Z,\cdot)$ and $F_0=-1+a^2|Z|_\sigma^2$. The normal-bundle rotation form agrees with $h_0$ up to a conventional nonzero factor and sign. Since $dh_0=2a\cos\theta\,d{\rm area}_\sigma$ is not identically zero, it is not exact. A continuous group of isometries preserving these data must centralize $Z$ in the round sphere rotation algebra, so its only possible nonzero generator up to scalar is $Z$. Preservation of the curvature $dh_0$ alone also forces this axis. The near-horizon limit sets $w=1$ and has the circle symmetry.

## 2. No commuting extension, including tilted sections

Let $Y$ be a Killing field commuting with $K$ extending a rotation. Its coefficients are independent of $v$. Its local flow preserves $g(K,K)$ and hence the set $r=0$. Allow any generator shift there,

$$Y|_{r=0}=F(x)\partial_v+c Z,\qquad c\ne0.$$

Set $\gamma=w^2\sigma$. From $(\mathcal L_Y g)_{rr},(\mathcal L_Y g)_{rA},(\mathcal L_Y g)_{rv}=0$ one obtains exactly

$$\partial_rY^v=0,\qquad
\partial_rY^A=-\gamma^{AB}\partial_B F,\qquad
\partial_rY^r=ar ZF.$$

In particular $Y^r=O(r^2)$, and $Y^A=cZ^A-r\nabla^A_\sigma F+O(r^2)$. Since $\gamma=\sigma+O(r^2)$, the coefficient of $r$ in the angular Killing equation is

$$-2\nabla^2_\sigma F+h_0\otimes dF+dF\otimes h_0=0.$$

Trace and integrate against $F$ over the entire compact section. The drift integrates to zero since $Z$ preserves area. Thus $\int|\nabla F|^2=0$, so $F$ is constant. The three radial equations now imply $Y=F K+cZ$ throughout a neighborhood. But the angular Lie derivative there is $2cw r^4(Z f)\sigma$, nonzero at some points arbitrarily close to the section. This is a contradiction. It also rules out an extension obtained by a change of section.

## 3. The null energy inequality

For an effective source it remains to prove $\operatorname{Ric}_g(L,L)\ge0$ for every null vector. This requires care because the limiting metric saturates the inequality on two null lines.

Fix any $r=\rho\ne0$ and use $r=\rho R,\ v=V/\rho$. At $R=1$ the metric is part of a smooth family $g_{a,s}$, with $s=\rho^2$, base $B=2\,dV\,dR-R^2dV^2$, connection $aR\,dV$ along $Z$, and $w=1-sR^2+s^2 R^4 f$. This works for either sign of $\rho$. At $R=1$ identify all null rays using the vector

$$L=(u,\,-a Z\,dV(u)+w^{-1}U),\qquad B(u,u)+\sigma(U,U)=0,$$

where $u$ is a base vector and $U\in T_xS^2$. Normalize $(u,U)$ with any fixed positive definite product norm. The resulting parameter space over the section is compact and independent of $(a,s)$. Let $F(a,s,x,u,U)=\operatorname{Ric}_{a,s}(L,L)$ on it.

**At zero scale.** At $s=0$ all local orientation-preserving isometries of the base lift locally to connection-preserving isometries. Indeed $d(aR\,dV)$ is proportional to the area form of $B$. The difference between a pulled-back connection and the original is locally exact and is canceled by a base-dependent axial rotation. The primitive can be taken zero at a fixed base point. The fiber metric is round and independent of that rotation. The base is locally of constant curvature $-1$, as is seen by $z=1/R$, $t=V+z$, giving $B=z^{-2}(-dt^2+dz^2)$. Consequently its point stabilizer contains continuous Lorentz boosts. For example, translations in $t$, simultaneous dilations and the field $(t^2+z^2)\partial_t+2tz\partial_z$ are Killing and generate this isotropy.

These lifted stabilizers act by boosts on the two horizontal directions and by the identity on the vertical space. In a horizontal null basis the two eigenvalues are $e^b,e^{-b}$. Invariance of Ricci therefore eliminates all mixed terms and the two horizontal null squares. The horizontal restriction is $\lambda B$, and the vertical one is a quadratic form $Q$. Hence

$$F(a,0,x,u,U)=(Q-\lambda\sigma)(U,U).$$

At $a=0$ the base and unit sphere form a product and this equals $2|U|^2$. Smoothness and compactness over the sphere give $F(a,0,x,u,U)\ge |U|^2$ for all sufficiently small $|a|$. This step uses the exact symmetry at $s=0$ to control arbitrarily small vertical components.

**First variation at the two zeros.** With $a=0$, the first variation in $s$ agrees in all metric derivatives through order two with that of a warped product having warping $1-sR^2$, since the nonaxisymmetric term starts at $s^2$. For a horizontal null vector the warped product Ricci tensor is $\mathrm{Ric}_B-2w^{-1}\mathrm{Hess}_B w$ on the base. This follows by substitution of the two mixed Christoffel symbols $\Gamma^i_{\alpha j}=w^{-1}w_\alpha\delta^i_j$ and $\Gamma^\alpha_{ij}=-w\nabla^\alpha w\,\sigma_{ij}$ for vertical indices $i,j$. The base identity $\mathrm{Hess}_B R=RB$ then gives

$$\partial_s F(0,0,x,u,0)=2\,\mathrm{Hess}_B(R^2)(u,u)=4\,dR(u)^2.$$

At $R=1$ the two base null lines have representatives $(0,1)$ and $(1,1/2)$ in $(V,R)$ coordinates. This derivative is respectively $4$ and $1$ before normalization, and is uniformly positive on the normalized zero set.

**Uniformity.** By continuity the derivative stays positive on a common open neighborhood of the normalized horizontal null directions for $|a|$ and $0\le s$ sufficiently small. There $F(a,s)\ge F(a,0)\ge0$. On its compact complement $|U|$ is bounded away from zero, so the positive bound at $s=0$ persists on a smaller common range of $s$. This proves the null inequality at every $0<|r|<\epsilon$ uniformly in the angular point and null direction. The null cones vary smoothly in the original nonsingular metric, so the inequality holds also on the horizon by continuity.

## 4. Source and conclusion

Define $T=(G(g)+\Lambda g)/(8\pi)$ for any fixed cosmological constant. It is analytic, stationary and divergence-free by the contracted Bianchi identity, and $8\pi T(L,L)=\operatorname{Ric}(L,L)\ge0$ on all null vectors. Thus analyticity, stationarity, the Einstein equation with a conserved source, and the null energy condition by themselves permit the failure in Section 2. A theorem for a given matter dynamics could impose more transverse equations. No conditions at infinity or event-horizon interpretation are used.
