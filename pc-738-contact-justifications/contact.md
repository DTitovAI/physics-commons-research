# A closing-gap estimate and a central contact alternative for the corotating pair

**Denis Titov (Independent researcher)** · AI-assisted research note · [PC-738](https://openrsi.foundation/openrsi-physics/#commons/p/PC-738) · Original version dated 12 December 2026. Two justifications corrected following [DelicateNorman in review #2006](https://github.com/OpenRSI-Foundation/physics-commons/issues/2006).

## What is proved

We study the pair on the curve of [García and Haziot (GH)](https://arxiv.org/abs/2204.11327v2). We use their equations (1.5), Theorem 1.1, Section 2 and Theorem 3.1(i). The parameter is $\varepsilon$ and the conformal centers are $\pm l$. Put
$$
 X=z/\varepsilon,\quad L=l/\varepsilon,\quad
 u(X)=\pi(\Psi(\varepsilon X)-\Psi_{\partial}),\quad
 \omega=\pi\varepsilon^2\Omega,\quad E=(D_1\cup D_2)/\varepsilon .
$$
Then
$$
 \Delta u=1_E-2\omega,\quad 0<\omega<1/2,\quad
 u=0\text{ on }\partial E,\qquad u<0\text{ in }E .
$$
The boundary constant is common by symmetry. GH (3.2) gives $0<\omega\le 1/2$. To exclude equality, observe that at $\omega=1/2$ the harmonic function $u$ would vanish inside each patch by its boundary values. Writing $A=|E|$, the logarithmic potential in (1.5) then gives
$$
0=\int_E X\cdot\nabla u(X)\,dX
=\frac{A^2}{4\pi}-\frac12\int_E |X|^2\,dX<0.
$$
Indeed the kernel $X\cdot(X-Y)/|X-Y|^2$ is integrable on $E\times E$ and its sum with the swapped kernel is one off the diagonal. Its prefactor is $1/(2\pi)$ in the normalized stream function. For the strict inequality, the centered disk of area $A$ has moment $A^2/(2\pi)$. Exchanging equal areas across its radius strictly increases the moment unless the sets agree up to null sets. The separated reflected patches miss a strip about the symmetry line and cannot equal this disk. This excludes equality for each smooth pair, with no uniform margin implied. Now $\Delta u>0$ inside the patches and the maximum principle gives $u<0$ there. The two axes are reflection axes. The polar graph property is relative to the conformal centers. Each normalized component has area at most $\pi$ by the exterior area theorem (its normalized exterior map has leading coefficient one). The normalized velocity estimate below uses this area bound. We use a diameter bound separately to pass from a physical to a normalized gap.

**Theorem 1.** Write $2h=\operatorname{dist}(D_1,D_2)/\varepsilon$. At any nearest right-hand point $p$, as $h\downarrow0$,
$$
 0<|\nabla u(p)|\le \frac h\pi\log(1/h)+O(h).
 \tag{1}
$$
There is an explicit nonnegative angular deficit from the leading bound, given below. Thus physical contact along the infinite end forces the first quantity in GH (1.6) to tend to zero as well. The velocity here is the full normalized relative velocity at a closest point. The GH radial quantity is bounded by its magnitude divided by $\pi$.

**Theorem 2.** Suppose along such a sequence the nearest points are $(\pm h,0)$, $L$ stays bounded below by a positive constant, and $\omega\to\omega_*\in(0,1/2)$. Extract a locally weak-* limit $\rho$ of $1_E$ and the corresponding local limit $u_*$ of the stream functions. For each such subsequence exactly one of the following holds.

1. At the origin the limiting patches have interior right angles. On small annuli the two occupied sectors are about the horizontal axis and the four boundary arcs tend in direction and tangent to the diagonals. Moreover along the smooth sequence
$$
 |\nabla u(h,0)|\sim \frac h\pi\log(1/h).
 \tag{2}
$$
2. Under every further magnification of the limit at the origin,
$$
 \rho(r\,\cdot)\ \rightharpoonup^*\ 2\omega_*,
 \qquad r^{-2}u_*(r\,\cdot)\longrightarrow0
 \quad\text{in }C^1_{\rm loc}\text{ for the second convergence.}
 \tag{3}
$$

3. The patch has zero density at contact, with the following limits in the same topologies
$$
 \rho(r\,\cdot)\ \rightharpoonup^*\ 0,
 \qquad r^{-2}u_*(r\,\cdot)\longrightarrow-\omega_*X_2^2 .
 \tag{4a}
$$

For example, a sequence of radii $r_k\downarrow0$ with a ball of radius $\delta r_k$ of occupied phase inside $B_{2r_k}$, for any fixed $\delta>0$, forces the first outcome. Indeed after rescaling and passing to a convergent sequence of centers a fixed smaller ball stays occupied, contrary to either constant density. Local $L^1$ precompactness of the rescaled limiting indicators along a sequence with a positive lower bound on the occupied area in the unit disk also suffices. We do not assume limiting tangents, uniform Lipschitz graphs, or a density in advance.

The branch might fail to approach contact. We have not ruled out off-center closest points, loss of the parameter hypotheses, (3), or (4a). In particular this is a **partial result**. We do not infer attainability of the coefficient in (1) on the actual branch without the hypotheses of the first alternative.

## 1. An identity at finite separation

The right component lies in the right half-plane by connectedness, reflection and disjointness. Its minimum first coordinate is $h$, since reflection supplies a partner at precisely twice that distance. Write $p=(h,t)$ and $o=(0,t)$. The boundary normal at $p$ is horizontal. By the Hopf lemma $u_x(p)<0$ and $u_y(p)=0$. Reflection gives $u_x(o)=0$.

For $0<r<1$ set
$$
 B_o(r)=\int_0^{2\pi}1_E(o+r e^{i\theta})\cos(2\theta)\,d\theta,\qquad
 K_o(r)=\frac1{2\pi}\int_r^1 B_o(s)\frac{ds}{s}.
$$
The potential is the logarithmic convolution with $1_E/(2\pi)$ minus $\omega |X|^2/2$ up to a constant. Expansion of the gradient about $o$ gives
$$
 -u_x(p)=h K_o(h)+O(h).
 \tag{4}
$$
Indeed, the integrals of the two singular gradients within $2h$ cost $O(h)$. Outside, the horizontal Hessian of the log is $-\cos(2\theta)/r^2$, and the Taylor remainder integrates to $O(h^2\int_{2h}^1 r^{-2}dr)=O(h)$. The far field costs $O(h)$ by the area bound, changing $2h$ to $h$ costs $O(h)$, and the rotation term also costs $O(h)$. Constants are uniform, including in $t$.

Let $W=\{\theta:\cos 2\theta>0\}$ and $F_r=\{\theta:o+r e^{i\theta}\in E\}$. Then
$$
 2-B_o(r)=\int_{W\triangle F_r}|\cos 2\theta|\,d\theta .
 \tag{5}
$$
The integral over $W$ is exactly 2. Equations (4) and (5) give (1) and the claimed deficit. Equality to leading order holds precisely when the logarithmic average of $|W\triangle F_r|$ over $[h,1]$ tends to zero. Indeed split into $|\cos 2\theta|\le\delta$ (length $O(\delta)$) and its complement, then let $\delta\downarrow0$. This is an optimal angular rearrangement inequality.
**From physical to normalized contact.** GH Theorem 5.12(b) assumes (3.16), including separation. Here is a direct argument that needs no uniform separation. For a normalized closed component with exterior conformal map $\phi(w)=w+O(1)$, take distinct points $a,b$ of the component. The map $1/(\phi(1/z)-a)$ extends univalently to the disk with value zero and derivative one at zero. It omits $1/(b-a)$, so Koebe's quarter theorem gives $|b-a|\le4$. Both physical components thus have diameter at most $4\varepsilon$. They contain their respective centers $\pm l$ by GH (2.11e). For the physical gap $d$ the triangle inequality through nearest points gives $2l\le d+8\varepsilon$. Consequently $\liminf\varepsilon\ge l/4$ as $d\to0$, and $h=d/(2\varepsilon)\to0$. Positivity of the regular radial derivative follows from star-shapedness and Hopf. The limiting speed hypothesis in Theorem 2 remains separate.

## 2. Central magnification

Now take the hypotheses of Theorem 2, with index $j$ on smooth pairs. Omit the subscript $o=0$. Reflection gives $\nabla u_j(0)=0$. Also $|u_j(0)|\le C h_j^2(1+\log(1/h_j))$ by integration from the closest point using the log-Lipschitz estimate for the gradient. This estimate follows by the same near/far split as (4). The uniform area bound and those estimates give local $C^1$ compactness. In the limit $u_*(0)=0$, $\nabla u_*(0)=0$ and $\Delta u_*=\rho-2\omega_*$. Each connected open component of $\{u_*\ne0\}$ has constant phase zero or one, by local uniform convergence and the boundary equation. Positive values force the empty phase.

For both the smooth and limiting functions, uniformly on $|X|=r<1/4$, we have
$$
 u(X)-u(0)=-\tfrac12 K(r)(X_1^2-X_2^2)+O(r^2),\qquad
 \nabla u(X)=K(r)(-X_1,X_2)+O(r).
 \tag{6}
$$
Here use the relevant density in $K$. The calculation is (4) with both components, subtracting the constant in the potential before scaling the inner disk. The mixed Hessian vanishes by reflection. The potential error from $2r$ to 1 is bounded by $Cr^3\int_{2r}^1s^{-2}ds$. For the limit one can also pass to (6) at each fixed $r$ using weak-* convergence. The variation of $K$ over a factor of two is bounded by $\log(2)/\pi$.

We record two consequences of the geometry.

* On every sufficiently small annulus each smooth pair with $h\ll r$ contains the part of the positive horizontal axis between radii $r/2$ and $2r$, since the segment from the tip to the center is inside. Hence $u\le0$ there, including in the limit. This rules out large **negative** $K$ on those scales when $|u(0)|\le r^2$.
* Any weak limit of magnifications of $\rho$ at zero has $\partial_{X_1}\rho_{\rm tan}\ge0$ distributionally in $X_1>0$. Indeed for a smooth right patch star-shaped about $(L,0)$ the distribution $(L e_1-X)\cdot\nabla 1_E$ is a nonnegative boundary measure in that half-plane. Divide by $L$, pass to the weak limit along a subsequence with $1/L$ convergent, then rescale. The term with $X/L$ disappears on compact sets as the magnification radius tends to zero. The same property holds for repeated magnifications of any such tangent. Both reflections persist.

## 3. The unbounded second harmonic

For $K(r)$ sufficiently large and positive and $|u(0)|\le r^2$, (6) shows that in the annulus $r/2<|X|<2r$ the rescaled potential divided by $K(r)$ is $C^1$-close to $-(X_1^2-X_2^2)/2$ in rescaled variables. The error is $O(1/K(r))$. The angular derivative of this quadratic is bounded away from zero in fixed sufficiently small angular neighborhoods of the diagonals in that annulus. Hence the zero set consists of four arcs there, with one simple angular zero near each diagonal at each radius. Outside those neighborhoods the signs are fixed. The positive sectors must be empty, and the two negative sectors occupied, since each contains the corresponding horizontal axis segment in the smooth approximants. This last argument applies to the limit as well by fixing a compact path within each negative sector and passing from the approximants. Consequently
$$
 B(s)=2+O(1/K(r))
$$
for almost every $s$ in the annulus, with a universal error constant (once inside the center scale). In particular it is at least 1 for $K(r)$ above a fixed large threshold.

For the limiting function, if $K_*$ is unbounded toward zero then it exceeds this threshold at some small radius. As a function of $\log(1/r)$ its derivative is $B_*(r)/(2\pi)$ almost everywhere. It therefore stays above threshold and grows to infinity. This proves the four arcs, their limiting slopes by (6), and the two interior angles. Locally the limit is an indicator up to null sets, with two occupied components separated by the empty sectors.

To transfer this to the finite gaps, fix any larger threshold $A$ and choose such a fixed small radius $r_0$ with $K_*(r_0)>2A$. Weak-* convergence implies $K_j(r_0)>A$ eventually. On $h_j\log^2(1/h_j)\le r\le r_0$ the hypotheses of the annulus argument hold, so the same continuation gives $B_j(r)=2+O(1/A)$ almost everywhere there. The omitted logarithmic lengths are at most $\log(1/r_0)+2\log\log(1/h_j)$, negligible after division by $\log(1/h_j)$. Taking $j\to\infty$ and then $A\to\infty$ in (4) proves (2). This is a two-scale assertion, beyond just identifying a tangent of a limiting domain.

## 4. The bounded second harmonic

Suppose instead $K_*$ is bounded near zero. Equation (6) gives uniform quadratic growth and a linear gradient bound. Use the Weiss formula with our sign convention, as in [Wang, Zhang and Zhou, Lemma 2.1](https://arxiv.org/pdf/2306.03498), first on each smooth pair. For $f=1_E-2\omega$ set
$$
 \mathcal W(r)=r^{-4}\int_{B_r}(|\nabla u|^2+2fu)
 -2r^{-5}\int_{\partial B_r}u^2 .
$$
The increment from $a$ to $b$ is
$$
 2\int_a^b r^{-4}\int_{\partial B_r}(\partial_\nu u-2u/r)^2\,d\sigma\,dr .
$$
This identity follows by integration by parts in the two phases, with interface terms containing $u$ zero and gradients matching. It applies at the center even before contact. Pass at fixed radii by local $C^1$ convergence and weak-* convergence of the densities. The limiting functional is bounded by the quadratic estimates, hence has a finite limit at zero.

Along any sequence $r\downarrow0$ extract a subsequence with $u_*(rX)/r^2\to v$ locally in $C^1$ and $\rho(rX)\rightharpoonup^* q$. For compactness use the uniform quadratic bounds on each fixed ball and the bounded right hand sides in interior Poisson estimates. On every fixed annulus the Weiss increment tends to zero, hence $v$ is homogeneous of degree two. Therefore $q=\Delta v+2\omega_*$ is homogeneous of degree zero. Write $v=R^2 V(\theta)$ in polar coordinates. The distributional equation
$$
 V''+4V=q(\theta)-2\omega_*
$$
forces $\int_0^{2\pi} q(\theta)\cos 2\theta\,d\theta=0$. In the first quadrant $q$ is nonincreasing in angle by the horizontal monotonicity from Section 2 and homogeneity. The strictly decreasing function $\cos 2\theta$ has mean zero on that quadrant. Its covariance with a nonconstant nonincreasing function is strictly positive, by integrating the product of pairwise differences. The reflections and orthogonality thus force $q$ to be constant almost everywhere.

If the constant is strictly between zero and one, $v$ vanishes everywhere because each ball on which $v$ has a strict sign would have pure phase. To see this for the second limiting operation, on such a ball the preceding rescaled $u_*$ have strict sign for all sufficiently small radii in the subsequence, so their densities are constant zero or one on the ball. If $q=1$, then $v\le0$ and $\Delta v=1-2\omega_*>0$ contradict the maximum principle at zero. If $q=0$, the limit need not have a sign throughout the empty phase. Instead the equation and symmetry give $v=-\omega_*|X|^2/2+\lambda (X_1^2-X_2^2)$. On the positive horizontal axis $v$ cannot be strictly negative, since a strict negative neighborhood of a point there connects to the occupied axis segment in the smooth approximants and is necessarily occupied. Likewise $v$ cannot be positive on that axis. Thus $v=-\omega_* X_2^2$.

These two remaining possibilities cannot alternate on different scales. The limiting value of $\mathcal W$ equals the unit-scale functional on every blow-up, by the same passage to the limit. For a degree-two profile the boundary terms cancel by integration by parts, leaving $\int_{B_1}(q-2\omega_*)v$. This is zero for the mixed case and $\pi\omega_*^2/2$ for the zero-density case. The values are distinct. Since every subsequence admits a further subsequence with the same limit pair, the convergence in (3) or (4a) holds without a scale subsequence. This proves the alternative. $\square$
