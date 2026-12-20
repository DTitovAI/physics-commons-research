# A signed projection test and a supporting-cap obstruction for the off-center circle

Denis Titov · Independent researcher · Partial result for [Physics Commons PC-90461](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90461)

## 1. Statements and normalization

Use the Fourier sign of [Yu's problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3613). Rotate to $c=(a,0)$, $0<a<\kappa$, put $r=\sqrt{\kappa^2-a^2}$, and translate the perpendicular projection to $(-H,H)$. Write $x,y$ for the parallel and perpendicular coordinates. Set
$$
 g(t)=\frac12\left(|D_{Ht}|+|D_{-Ht}|\right),\quad 0<t<1,
 \qquad D_y=\{x:(x,y)\in D\},\qquad q=rH .
$$
Lengths add over all components. Concavity of the even profile means that $g(|t|)$ agrees almost everywhere with a concave function on $(-1,1)$. Use one-sided endpoint limits.

I obtain the following obstructions to vanishing on the whole circle.

* If the even profile is concave, vanishing requires $q\in\pi\mathbb N$, $g(1)=0$ and a finite piecewise linear profile with slope changes only at the lattice $qs\equiv q\bmod 2\pi$. In particular the areas of **both** end caps of depth $h$ would be $O(h^2)$. Section 2 gives a quantitative real-circle test even for some nonconcave perturbations.
* Let $E$ be the unbounded component of $\mathbb R^2\setminus\overline D$. If just one point $P$ of the closure on either perpendicular support line has a neighborhood $U$ with $|U\setminus(D\cup E)|=0$, then the cap at that end must instead have area divided by $h^2$ tending to infinity. Thus concavity of the even profile excludes vanishing under this local condition. This includes bounded simply connected Lipschitz domains, and many nonconvex domains. The cap lemma itself works for any supporting line.
* Without exterior access, in **any** direction with nonincreasing even profile, the larger positive radial zero forced by the two circles times the half-width must exceed the first positive solution $\alpha=4.493409\ldots$ of $\tan\alpha=\alpha$. Perpendicular to $c$ this improves $2Hr>2\pi$ to $2Hr>2\alpha$ for that class.

There is no restriction on the number of components of the slices. I do not exclude arbitrary nonmonotone projections. The local exterior condition in the second statement does not follow just from simple connectivity.

## 2. The signed test

Write $F=F_D$. As in [Hovsepyan and Vogelius, Lemma 3.3](https://arxiv.org/abs/2610.30329v1), a real density gives the reflected circle by conjugation. The two tangents at $(0,r)$ are independent. Vanishing forces $F=\nabla F=0$ there. Thus
$$
 I(q)=I'(q)=0,\qquad I(u)=\int_0^1g(t)\cos(ut)\,dt ,
$$
since $\operatorname{Re}F(0,u/H)=2H I(u)$. Define
$$
 \mathcal D_q(g)=\sin q\,(u^2I(u))'|_{u=q}-\cos q\,q^2I(q).
$$

For an even concave profile, on $[0,1]$ there is a representation
$$
 g(t)=b+\int_{[0,1)}(1-\max(t,s))\,d\nu(s),\qquad b=g(1)\ge0.
$$
Indeed put mass $-g'_+(0)$ at zero and use the increase measure of $-g'_+$ in the interior. Integration of the slope to the endpoint gives the formula and $\int(1-s)d\nu=g(0)-b<\infty$. This permits infinite slope at the outer endpoint. The hinge contributes $\cos(us)-\cos u$ to $u^2 I(u)$, and the constant contributes $bu\sin u$. Values and first derivatives of the hinge expression are locally bounded by a constant times $1-s$. Consequently
$$
 \mathcal D_q(g)=b\sin^2 q+
 \int_{[0,1)}\big(1-\cos q\cos(qs)-s\sin q\sin(qs)\big)\,d\nu(s).
 \tag{2.1}
$$
The kernel is at least $1-\sqrt{1-(1-s^2)\sin^2q}$ by Cauchy–Schwarz. If $\sin q\ne0$ the right side is strictly positive for nonzero $g$. If $\sin q=0$, zero requires all slope mass on the indicated finite lattice. Then the hinge derivatives vanish at $q$ and $(u^2 I(u))'|_q=bq\cos q$ forces $b=0$. The constant-only case is thereby excluded too. Linearity near one with zero endpoint gives
$$
 |\{(x,y)\in D: |y|>H-h\}|=2H\int_{1-h/H}^1 g(t)\,dt=O(h^2).
$$
The crossing argument alone genuinely has equality cases, for instance $g=1-t$ at $q=2\pi$. The cap argument below uses the full circle.

### A bound on the maximum

In these translated coordinates let $R$ bound the distance to the origin on $D$. Set $K=|D|(R^2+R/\kappa)$ and $M=\max_{|z-c|=\kappa,\ z\in\mathbb R^2}|F(z)|$. A second derivative along either real circle in arclength has modulus at most $K$ by differentiation under the integral. A centered difference at distance $\delta$ bounds a first derivative by $M/\delta+K\delta/2$, hence by $\sqrt{2KM}$. At the crossing take the difference of tangents $(r,\pm a)/\kappa$. It gives
$|\partial_2 F|\le(\kappa/a)\sqrt{2KM}$. Therefore
$$
 |\mathcal D_q(g)|\le A M+B\sqrt M,\quad
 A=\frac{|2q\sin q-q^2\cos q|}{2H},\quad
 B=\frac{q^2|\sin q|}{2H^2}\frac{\kappa}{a}\sqrt{2K}.
 \tag{2.2}
$$
For any test profile $g_0$, replace the left side by the possibly smaller
$$
 T=\left(|\mathcal D_q(g_0)|-
 (|2q\sin q-q^2\cos q|+q^2|\sin q|)\|g-g_0\|_{L^1(0,1)}\right)_+ .
$$
If $T>0$, then $M\ge[2T/(B+\sqrt{B^2+4AT})]^2$. This estimate needs no boundary hypothesis.

## 3. Supporting caps

Here is a local argument to handle the exceptional linear tips. It uses the volume-potential formulation of non-scattering, as in [Salo and Shahgholian](https://arxiv.org/abs/2106.15154), and the degree-two Weiss functional (see [Ros-Oton's notes](https://www.ub.edu/pde/xros/CIME2019-obstacle.pdf)). Details are supplied since global boundary regularity and a sign assumption on the potential would be extra hypotheses.

Suppose $F$ vanishes on the real circle. Let $P$ satisfy the local exterior condition at an arbitrary supporting line. Solve
$$
 (\Delta+\kappa^2)U=e^{ic\cdot(X-P)}{\bf1}_D
$$
by convolution with the outgoing fundamental solution with this sign convention. Its far field is a constant times $e^{-ic\cdot P}F(c-\kappa\omega)$ in direction $\omega$ by the outgoing Hankel asymptotic. Rellich uniqueness outside a ball and unique continuation give $U=0$ on $E$. Equivalently, each outgoing angular Hankel coefficient on an enclosing circle is zero by the vanishing far field. The logarithmic local singularity gives a bounded potential locally, and interior elliptic estimates give $W^{2,p}_{\rm loc}$ for every finite $p>1$ and hence $C^{1,\gamma}_{\rm loc}$ for $0<\gamma<1$.

Use coordinates centered at $P$ with $D$ below $X_2=0$ and rotate $c$ accordingly. For $u=\operatorname{Re}U$ on a small ball,
$$
 \Delta u=f{\bf1}_D,\quad f=\cos(c\cdot X)-\kappa^2 u,\quad f(0)=1,\qquad
 u=\nabla u=0\quad\text{almost everywhere off }D .
 \tag{3.1}
$$
Indeed the exterior vanishes up to the supporting point, and the portion outside $D\cup E$ is null locally. Take $f\ge1/2$. The entire upper half-ball has zero data.

**Growth bounds.** On small balls $c_1 h^2\le\sup_{B_h}|u|\le c_2 h^2$. For the upper bound let $S_j=\sup_{B_{2^{-j}}}|u|$. If $4^j S_j$ were unbounded take record indices $j$ tending to infinity. Rescale $u(2^{-j}X)/S_j$. It is bounded by four on $B_2$, has supremum in modulus one on $B_1$, and Laplacian tending uniformly in essential norm to zero. Interior estimates and compactness give a harmonic limit zero on an upper half-ball, a contradiction. Dyadic comparison suffices between scales.

For the lower bound $u$ is subharmonic and positive somewhere in every $B_{h/2}$ by the strong maximum principle, since $u(0)=0$ and $D$ has positive area in each such ball. Choose such an $X_0$. In $\{u>0\}\cap B_{h/2}(X_0)$ the function $u-|X-X_0|^2/8$ is subharmonic by (3.1). Its positive maximum on the closure must be attainable on the spherical part, giving $\sup_{B_h}u\ge h^2/32$.

**Homogeneity.** Write $u_h(X)=u(hX)/h^2$. On each fixed ball these rescalings are uniformly bounded in $W^{2,p}$ for finite $p>1$ by interior estimates on a larger ball, hence precompact in $C^1$ locally. Put
$$
 \mathcal W(h)=\int_{B_1}(|\nabla u_h|^2+2u_h)
                      -2\int_{\partial B_1}u_h^2 .
$$
Differentiating and integrating by parts gives, for a.e. $h$,
$$
 h\mathcal W'(h)=2\int_{\partial B_1}(X\cdot\nabla u_h-2u_h)^2
 +2\int_{B_1}(1-\Delta u_h)(X\cdot\nabla u_h-2u_h).
 \tag{3.2}
$$
Here $h\partial_h u_h=X\cdot\nabla u_h-2u_h$. Sobolev differentiation, or local smooth approximation on compact scale intervals, justifies the identity and local absolute continuity. The last integral is $O(h)$ because the second factor vanishes almost everywhere outside the rescaled domain and $f(hX)=1+O(h)$ on $B_1$. Thus $\mathcal W(h)+Ch$ is increasing for sufficient $C$, with finite limit at zero by boundedness. Integrating (3.2) from $h b_1$ to $h b_2$ after division by scale, for fixed $0<b_1<b_2$, shows every subsequential limit $V$ of $u_h$ is homogeneous of degree two. Indeed the radial defect has vanishing square integral on each such interval with measure $db/b$, and passes to the limit by local $C^1$ convergence.

**Angular classification.** The nonzero limit vanishes in the upper half-plane, satisfies $0\le\Delta V\le1$ distributionally, and has $\Delta V=1$ on $\{V\ne0\}$. The last property follows from local uniform convergence, (3.1) and the local exterior condition, on compact subsets of that open set. In lower-half polar coordinates $X=(\rho\cos\theta,-\rho\sin\theta)$ write $V=\rho^2 h_0(\theta)$, $0\le\theta\le\pi$. Then $h_0''+4h_0=k$, $0\le k\le1$, with both value and derivative zero at both ends. The function $k$ is nonzero on a set of positive measure by the initial data and nondegeneracy. Let $\beta$ be the essential left endpoint of its support. The solution formula
$$
 h_0(\theta)=\tfrac12\int_\beta^\theta \sin(2(\theta-t))\,k(t)\,dt
$$
is positive for $\beta<\theta<\min(\pi,\beta+\pi/2)$. Consequently $k=1$ there. Solving with the zero data at $\beta$ and continuing while positive gives $h_0=(1-\cos(2(\theta-\beta)))/4$ up to $\pi$, as its first subsequent zero would be at $\beta+\pi$. The boundary value at $\pi$ forces $\beta=0$. Hence every limit is $V=(X_2)_-^2/2$.

**Cap contradiction.** For every fixed $A>0$, on the rectangle $[-A,A]\times[-3/4,-1/4]$ the limit is bounded away from zero. Compactness and uniqueness imply $u_h>0$ throughout that rectangle for all sufficiently small $h$. By (3.1) almost all of the scaled-back rectangle belongs to $D$. The cap area is therefore at least $Ah^2$ eventually for every fixed $A$. This proves divergence of the ratio and contradicts the linear tips in Section 2. No uniformity in $A$ is required.

## 4. A different width test

Let $e$ be any real unit vector. Center the projection on $e$ with half-width $H_e$, and define its even slice profile as before. The positive frequencies on the ray from the two circles are
$$
 u_\pm=\sqrt{r^2+(c\cdot e)^2}\ \pm |c\cdot e|.
$$
If they coincide the crossing gives a double zero along the ray. Suppose the even profile is nonincreasing on the positive half. Its layer decomposition expresses the real transform on that ray as a positive mixture of $2b\,\operatorname{sinc}(bu)$ with $0<b\le H_e$, where $\operatorname{sinc}(x)=\sin(x)/x$. These functions decrease strictly up to $u=\alpha/H_e$, since $\sin x-x\cos x>0$ for $0<x<\alpha$. If $u_-<u_+$ there cannot be two zeros there. In the repeated case, a zero derivative at $\alpha/H_e$ would require the mixture concentrated at $b=H_e$, which has nonzero value. Thus $H_e u_+>\alpha$. The argument uses only positivity, monotonicity of the symmetrized profile and bounded support.

## 5. Scope and a nonconvex family

For an example set $c$ horizontal and take
$$
 -1<y<1,\qquad |x-2y^2|<\sqrt{1-y^2}\,(1+\tfrac12\sin(10y)).
$$
This is an analytic diffeomorphic image of a disk, with a connected exterior. Its slice length has positive second derivative at $y=3\pi/20$ (there the sine is $-1$). A convex planar domain would have concave slice length, by taking convex combinations of intervals. Yet the even profile is $2\sqrt{1-t^2}$, so Section 2 alone rules out all such circles with that direction of center.

Simple connectivity alone cannot be used to assert that the exterior solution is zero on every complementary region. For instance a radially slit annulus is simply connected but the unbounded component outside its closure misses the inner disk. This only illustrates the topological distinction. The cap lemma needs the stated condition locally at one support point. The argument gives neither a general nonexistence proof nor a witness for arbitrary domains.
