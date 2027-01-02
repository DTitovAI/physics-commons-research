# A curvature test for the surface-gravity inequality and an obstruction to the smooth distance argument

[PC-91604](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91604) · Denis Titov · Partial result

## 1. Claim

We treat the surface-gravity inequality in [Yang, Li and Cai, Conjecture 1, equation (3)](https://arxiv.org/abs/2205.08246). The [proposal by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/15761) allows general matter. This paper uses the ADM endpoint method, rotation tensor and mass flux of [曹皓玮 (gitchw), #16015](https://github.com/OpenRSI-Foundation/physics-commons/issues/16015), specifically [the pinned proof, ``2–4](https://github.com/gitchw/physics-commons-contributions/blob/63bb6f46ac90230859282d11dbab7d607d14435f/pc91604/proof.md). That proof assumes a smooth global distance foliation in $N^2 h$. Its arbitrary-speed first variation is the starting point here.

Our contributions are a scalar test on cuts of a proper Morse function, passage through the critical levels, and a smooth family satisfying the null energy condition (NEC) in which the inequality holds by the new test while the smooth distance hypothesis provably fails. The obstruction persists with a nonspherical slice and nonzero shift. No claim is made that every exterior admits a function passing the test.

Use the spacetime hypotheses of PC-91604 with the following slice assumptions, closely following #16015. Let $g=-N^2dt^2+h(dx+\beta\,dt,dx+\beta\,dt)$ be stationary on the exterior with one rest end. Take a smooth complete slice $(X,h)$ with compact connected minimal boundary $B\simeq S^2$ of area $A$. Let $N>0$ inside, with $N=0$ and normal derivative $\kappa>0$ towards the exterior on $B$. Use zero shift in the static case. In the circular stationary case use $\beta=-\omega\Phi$, with $\Phi$ axial Killing on the slice, invariant fields, regular axis and constant horizon angular velocity. The shift vanishes at infinity. Use asymptotically Cartesian rest coordinates with
$$
 h-\delta=O_2(r^{-p}),\quad N-1=O_2(r^{-p}),\quad 1/2<p<1 ,
$$
one additional inverse power per derivative, with finite ADM energy $M$ in this frame. Take the usual rest-frame shift decay, for instance $\omega=O_1(r^{-3})$. Write $R_H=\sqrt{A/(4\pi)}$.

Let $s$ be a proper exhaustion from the horizon, a smooth submersion near $B=\{s=0\}$ with $s>0$ inside, equal to coordinate radius on the end, with at most finitely many nondegenerate interior critical points. Assume connected sublevels. The regular cuts $\Sigma_s$ can have several components. Use the outward unit normal $\nu$, total area $A_s$, Gauss curvature $K$, mean curvature $H=\operatorname{div}_{\Sigma_s}\nu$ and speed $f=1/|ds|_h$. The Laplacian is divergence of gradient.

**Theorem.** Suppose the following single integrated test holds, taking the liminf over upper cutoffs.
$$
 \liminf_{b\to\infty}\int_0^b E(s)\,ds\ \ge 0,\qquad
 E(s)=\int_{\Sigma_s}\left[
 f N(4\pi/A_s-K)-\langle\nabla_\Sigma f,\nabla_\Sigma N\rangle\right]dA.
 \tag{1}
$$
Then
$$
 3M\ge \kappa R_H^2+R_H ,
$$
with equality only for a Schwarzschild exterior. The normalized Schwarzschild example attains equality. A sufficient condition is $E\ge0$ on every regular cut. On connected spherical cuts the curvature term is minus the area times the covariance of $fN$ and $K$. Thus constant-curvature spheres with leafwise constant speed allow arbitrary angular lapse. Cuts with leafwise constant $fN$ give a nonnegative gradient term, recovering the local good sign used in #16015. No distance constraint is imposed in (1).

## 2. Flux and critical levels

Put $S=N\operatorname{Ric}_h-D^2N+\Delta_hN\,h$. With $n$ the future slice normal, $e=\Phi/|\Phi|_h$, $q=|\Phi|_h d\omega/(2N)$, the slice identity of #16015 reads
$$
 S/N=\operatorname{Ric}_g|_{TX}+\operatorname{Ric}_g(n,n)h
 +2(|q|^2h-q\otimes q+|q|^2e^\flat\otimes e^\flat).
$$
Indeed in the convention $K_{\rm ext}=-\mathcal L_n h/2$ the extrinsic curvature is $-e^\flat\otimes q-q\otimes e^\flat$ and is trace free. In the stationary Gauss and normal evolution identities, the terms added to $S/N$ to obtain the spacetime Ricci sum are $-2K_{\rm ext}^2-|K_{\rm ext}|^2h+N^{-1}\mathcal L_\beta K_{\rm ext}$. The last term equals $4q\otimes q$, giving the formula. The Ricci sum is nonnegative by averaging the two null contractions along $n\pm v$ for unit spatial $v$. The extra tensor has eigenvalues $0,2|q|^2,4|q|^2$. Use continuity at the axis and omit rotation terms for static data. Thus $S\ge0$ and $\operatorname{tr}_\Sigma S\ge2N|q|^2$.

Set
$$
 F(s)=\int_{\Sigma_s}(\nu N-NH/2)\,dA,\qquad
 z(s)^3=R_H^3+\frac{3}{4\pi}\int_{0<s(x)<s}N\,dV_h,\qquad
 \mathcal M=F/(4\pi)+z .
$$
By [Borghini and Fogagnolo, Corollary 1.1 and Theorem A](https://arxiv.org/abs/2307.14618v1), $A_s\ge4\pi z^2$. The slice is substatic in dimension three with a minimal horizon boundary, nonvanishing boundary lapse gradient and one asymptotically flat end in their Definition 4.8. The theorem applies to the smooth compact sublevels at regular values.

On a regular interval, normal variation gives $4\pi z^2z'=\int fN$ and
$$
 F'=\int_{\Sigma_s} f\left(\tfrac12\operatorname{tr}_\Sigma S+\Delta_\Sigma N-NK\right)dA .
$$
Indeed the first flux varies by $\int f\Delta_h N$. For the second use $H'=-\Delta_\Sigma f-f(|L|^2+\operatorname{Ric}_h(\nu,\nu))$ with $L$ the second fundamental form, differentiate area, integrate the Laplacian by parts and use the Gauss equation. Hence
$$
 4\pi\mathcal M'=\frac12\int f\operatorname{tr}_\Sigma S+
 \left(\frac1{z^2}-\frac{4\pi}{A_s}\right)\int fN + E(s).
 \tag{2}
$$

This also holds in integrated form across critical levels. Here are details to rule out an unrecorded flux jump. At distance $\rho$ from an interior Morse point, $|ds|\asymp\rho$, $|\nabla\nu|=O(\rho^{-1})$, $|\nabla^2\nu|=O(\rho^{-2})$. Thus $K=O(\rho^{-2})$ and $|\nabla f|=O(\rho^{-2})$. Under coarea, $ds\,dA=|ds|_h\,dV_h$ where the first $ds$ denotes level integration. All terms in (2) are locally integrable, using the positive lower area bound. The vector field $D N-(NH/2)\nu$ has size $O(\rho^{-1})$ and divergence $O(\rho^{-2})$. Its flux through an excised sphere is $O(\rho)$. The divergence theorem on a slab with those balls removed therefore represents the difference of the two endpoint values of $F$ by an integrable volume density. Coarea gives absolute continuity through critical values. The volume term is absolutely continuous as well. This proves the assertion without assigning a topology or curvature to a singular cut.

## 3. Endpoint and equality

At the horizon $\mathcal M=\kappa R_H^2+R_H$. For clarity, here is the ADM comparison, specializing the argument of #16015 to coordinate spheres on the end. Use angular means $\langle\cdot\rangle$, $k=h-\delta$, $a=\langle k_{rr}\rangle$, $b=\langle\operatorname{tr}_\delta k-k_{rr}\rangle$ and $u=\langle N-1\rangle$. The ADM integral is
$$
 m(r)=r(2a-b-rb')/4\longrightarrow M .
$$
This follows by rotational averaging of its linear expression. Average the radial and half-tangential contractions of $S$ on Euclidean spheres. The linear terms equal those of the rotation averages, by equivariance of linearization. For the averaged metric the radius change $y=r(1+b/4)$ gives radial metric coefficient $1+2m/r$ to first order. The radial and tangential linearized Ricci components in unit directions are $2(m/r)'/r$ and $m'/r^2+m/r^3$, respectively, by the warped metric formulas. The lapse contributes $2u'/r$ and $u''+u'/r$. With quadratic errors bounded by $O(r^{-2-2p})$ the signs yield
$$
 (u+m/r)'\ge-O(r^{-1-2p}),\qquad
 ((r^2u'+m)/r)'\ge-2m/r^2-O(r^{-1-2p}).
$$
Integrate to infinity. Thus $u\le-m/r+O(r^{-2p})$ and $r^2 u'\le M+o(1)$. Integration of the latter gives $u=-M/r+o(1/r)$.

Expansion of the volume density gives
$$
 (z^3)'=3r^2(1+u+a/2+b/2+O(r^{-2p}))=(y^3)'+o(r).
$$
Hence $z=y+o(1)$. The flux of $DN$ divided by $4\pi$ is $r^2 u'+o(1)$. The integral of $NH$ divided by $8\pi$ is
$$
 r+rb/2+r^2 b'/4-ra/2+ru+o(1)=y-m+ru+o(1).
$$
For this expansion use the radial derivative of the area density divided by the radial normal speed. Its tangential shift term at first order integrates to zero by the surface divergence theorem. All omitted integrated terms are $O(r^{1-2p})$. Therefore $\limsup\mathcal M\le3M$. Integration of (2) and (1) now proves the bound.

Equality forces the integrals of both nonnegative terms preceding $E$ in (2) to vanish. Thus $q=0$ on the regular set and by continuity the shift is zero by normalization. Every regular sublevel saturates the weighted isoperimetric inequality. Its cited rigidity gives a warped exterior
$$
 h=dR^2/N(R)^2+R^2\gamma,\qquad |\gamma|=4\pi ,
$$
with equality cuts given by the radial spheres. The vanishing tangential trace then reads $(K_\gamma-U)/R^2+U''/2=0$ for $U=N^2$. The Gauss curvature of $\gamma$ is constant, hence one. The two solutions of the homogeneous radial equation are $R^2$ and $1/R$. The two endpoint values give $U=1-R_H/R$, as claimed.

The selection of cuts matters. Even for Schwarzschild, deform coordinate spheres on a compact annulus by a small angle-dependent radial bump, retaining a smooth nested sweep. A nonconstant-lapse cut is strict in the weighted inequality by its rigidity. Then (2) and the two unchanged endpoints force the integral in (1) to be negative. Thus one cannot simply invoke NEC for an arbitrary exhaustion.

## 4. A family beyond the smooth distance condition

Here we exhibit a regular static exterior satisfying the theorem where no smooth global proper $s_0$ with $|ds_0|_h=N$ and horizon value zero exists. This concerns distance in $N^2 h$, distinct from the optical metric $N^{-2}h$. We also explain how to break the spherical symmetry of the spatial metric and add stationary rotation.

### 4.1. Collar and end

Let $0<\epsilon\ll1$. For $r>1$ put
$$
 h=\frac{dr^2}{F_0(r)}+r^2d\Omega^2,\qquad
 N=\sqrt{F_0}\,[b(r)+\epsilon^2 C(r)P(\theta)],\qquad P=-\tfrac12\cos^2\theta .
$$
Here $d\Omega^2$ is the unit round metric and $\theta$ colatitude. The coefficients below are smooth and the profiles other than $F_0$ are fixed independently of $\epsilon$.

* On $[1,2]$ take $F_0=\epsilon^2 j(r)$ with $j(1)=0,\ j'(1)>0$, $0<j\le1$ for $r>1$ and $j=1$ near 2. Take $F_0=\epsilon^2$ up to 100. Beyond 100 write $F_0=1-2m(r)/r$. Start with $m(100)=50(1-\epsilon^2)$ and a smooth nonincreasing derivative equal initially to $(1-\epsilon^2)/2$ and zero beyond 102. This keeps $F_0>0$.
* Let $u,w$ be nonnegative smooth bump densities of integral one, positive exactly on $(4,5)$ and $(3,6)$, respectively. Take
$$
 b(1)=1/5,\qquad b'=3u/4+w/20,\qquad C=(9/5)r(3u/4).
$$
Thus $b=1$ beyond 6 and the lapse is positive inside for small $\epsilon$. The end is exactly Schwarzschild. Near the horizon $b=1/5$ and $C=0$. The simple zero gives a regular bifurcation collar in proper distance, with $\kappa=b(1)F_0'(1)/2$. Equivalently the ingoing time $t+\int dr/(b F_0)$ gives a smooth horizon chart. One may extend $F_0$ negatively just inside with decreasing future radius there and continue the trapped interior. Every exterior point admits a future escaping causal curve since $F_0,N>0$ there. The boundary is a connected spherical event horizon. Take the stress tensor to be the Einstein tensor divided by $8\pi$.

### 4.2. Full NEC

For a static metric the time-space Ricci components vanish, so $S\ge0$ is equivalent to NEC in the open exterior. Use an orthonormal frame with radial vector $\partial_\ell=\sqrt{F_0}\,\partial_r$. Where $b$ is constant and $C=0$, the radial eigenvalue of $S/N$ is zero and the angular eigenvalues are
$$
 (1-F_0)/r^2+F_0''/2.
$$
They are positive on the inner collar for small $\epsilon$, positive on the plateau, and nonnegative on the joining end since there they equal $2m'/r^2-m''/r$.

On the variable-lapse part of the plateau the two-dimensional angular block is $\epsilon b\,\mathrm{Id}/r^2+O(\epsilon^3)$. The exact radial component is
$$
 S_{\ell\ell}=2\epsilon^2 N_r/r+\Delta_{\mathbb S^2}N/r^2
 =\frac{\epsilon^3}{r}\left(2 b'+\frac{C}{r}\Delta_{\mathbb S^2}P+2\epsilon^2 C'P\right).
$$
Indeed the radial second derivative cancels, and $\Delta_{\mathbb S^2}P=3\cos^2\theta-1\ge-1$. Thus the leading bracket on $[4,5]$ is at least $(1/5)(3u/4)+w/10$, uniformly positive there. The mixed components are $O(\epsilon^4)$, since they come from $-\epsilon r^{-1}\nabla_{\mathbb S^2}(N_r-N/r)$. The Schur complement error is $O(\epsilon^7)$. Outside the support of the angular term the mixed components vanish and the radial sign follows from $b'\ge0$. These estimates are uniform on the compact transition region. By regularity NEC extends to the horizon.

For the new test take round coordinate spheres, parametrized by proper distance at the horizon and smoothly reparametrized to coordinate radius near infinity. Both $f$ and $K$ are constant on each cut. Thus $E=0$ even on the angular lapse shell.

### 4.3. Loss of a minimizing ray

The outward equatorial radial ray is a geodesic of $N^2h$. Test it from the horizon to the equator at radius 100 by meridians $\theta=\pi/2+\tau\chi(r)$. Take $\chi=1$ up to 5 and $\chi=(1/r-1/100)/(1/5-1/100)$ thereafter. The start is free on the horizon and the endpoint fixed. The weighted length is
$$
 \int_1^{100}(b+\epsilon^2 C P(\pi/2+\tau\chi))
 \sqrt{1+F_0 r^2\tau^2(\chi')^2}\,dr .
$$
At zero its first derivative vanishes, and the second derivative is at most
$$
 \epsilon^2\left(\int_5^{100} r^2(\chi')^2\,dr-\int_4^5 C\,dr\right)
 \le\epsilon^2(100/19-27/5)=-13\epsilon^2/95<0.
$$
We used $P''(\pi/2)=-1$, $b\le1$ and the unit integral of $u$. The piecewise smooth variation suffices. The equatorial ray loses global minimality.

A smooth distance exhaustion as in #16015 would equal distance from the horizon. The eikonal equation bounds its increase by length. Following its negative unit gradient in $N^2h$ gives the reverse inequality by properness and convergence to the zero boundary in distance. Indeed it cannot stop in the interior, and the cost of joining a point near the horizon to the boundary tends to zero. In the radial collar that distance is radial, by the radial lower bound on length. The outgoing gradient curves are unit geodesics, so uniqueness of interior geodesic continuation forces the equatorial one to stay radial and minimize to radius 100. This contradicts the variation.

Finally one may perturb the angular metric smoothly, positively and axisymmetrically, supported on a compact subshell of $3<r<4$, keeping the radial coefficient and absence of radial cross terms. One may also add a sufficiently small smooth axial shift supported there. For fixed small $\epsilon$, strict NEC on the chosen compact support persists by continuity over normalized null directions. The lapse and radial speed remain leafwise constant on this subshell, so Gauss–Bonnet still gives $E=0$. The old radial ray is unchanged and the trial meridians have constant angle throughout that shell. Thus the obstruction persists. For instance an angular conformal perturbation proportional to the degree-two zonal harmonic makes intermediate cuts nonround. A nonconstant compactly supported dragging potential gives nonzero rotation.

## 5. Scope

The test bypasses some cut loci using a different exhaustion. It does not continue the distance flow through a general shock. The unresolved step is to obtain a suitable exhaustion or another estimate for the accumulated defect for arbitrary allowed data. Degenerate horizon ends are also outside this proof.
