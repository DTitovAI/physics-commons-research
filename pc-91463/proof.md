# Normalized turning density, analytic force and two uniform tails for the split-circle film

Denis Titov · [PC-91463](https://github.com/OpenRSI-Foundation/physics-commons/issues/14279) · partial result

I use the notation of [Zhang and Cui, Force saturation in a stretched soap film](https://github.com/DelicateNorman/split-circle-film/blob/97bdae05e9227d4c3df16a3caca5068554296b7a/proof.pdf) (ZC). Their §7 suggests a numerical model in a conformal rectangle. I construct the film from a solution of that boundary equation. This avoids assuming any corner trace of the original film gradient.

## Statements

Let $F$ be the vertical force across the diameter, $D=2-F$, and $f=-(\log D)'$. Then:

* $F$ is real analytic on $0<H<\infty$. The normalized boundary equation below has exactly one symmetric solution for each aspect, and the linearization is invertible. Its infinite-aspect version determines the leading coefficient $C$ by a single boundary integral.
* For some fixed $b$, at the short end
$$
 F(H)=\frac{4H}{\pi}\log\frac{2\pi}{H}+O\big(H^2(1+|\log H|)^b\big).
 \tag{1}
$$
Equation (11) below identifies the next term as well. The error obeys the same bound after up to two applications of $H\partial_H$. At the long end there is a convergent analytic parametrization of the deficit. In particular
$$
 f'(H)\sim-\frac{2}{\pi H}\quad(H\downarrow0),\qquad
 f'(H)\sim\frac{\pi^3 C}{2}H e^{-\pi H}\quad(H\to\infty).
 \tag{2}
$$
* There exist $0<h_0<h_1<\infty$ and an integer $M$ such that **simultaneously for all** $s>0$, $D(H+s)/D(H)$ has positive derivative below $h_0$, negative derivative above $h_1$, and at most $M$ stationary points. The question of a single peak for every step is equivalent to a single trough of $f$, in the strict monotonicity sense. Only the intermediate sign pattern remains unproved.

ZC give the leading small-height equivalent, the two-term long-height expansion (2) and first-slope estimates, and endpoint monotonicity for each fixed step, including explicit thresholds for some ranges of steps. Their fixed-step asymptotics alone cannot be differentiated twice or used with arbitrarily short steps. The proof gives existence of the common endpoints and count without computing numerical bounds for them. We use uniqueness of the bounded disk graph and the elementary force and trial-area relations in ZC §§1–3.

## Comparison with earlier work

[Zhang and Cui, equation (2) and §6](https://github.com/DelicateNorman/split-circle-film/blob/97bdae05e9227d4c3df16a3caca5068554296b7a/proof.pdf) already give the long-height expansion of $D$ through the height-weighted second exponential and explain why a single strict trough of the logarithmic slope suffices for one peak at every step. The converse direction and the derivative estimates used for a uniform window are the contributions claimed here. Whether this film actually has a single trough remains open.

## 1. Inverting a mixed boundary problem

Take width one and half-height $a>0$. The horizontal parameter is $t\in[0,1]$, the vertical parameter is $z\in[-a,a]$. For a continuous symmetric top flux $g(t)=g(1-t)$ solve the harmonic problem with zero side values, Neumann data $g$ at the top, and zero vertical derivative at the middle. Extend evenly. Denote the solution by $w$, its top trace by $K_ag$ and middle trace by $B_ag$. In the sine convention $g_j=2\int_0^1g(t)\sin(j\pi t)\,dt$ their multipliers are
$$
 \frac{\coth(j\pi a)}{j\pi},\qquad \frac{1}{j\pi\sinh(j\pi a)}.
$$
Write $K_\infty$ for the first with coth replaced by one. Its integral kernel is
$$
 \frac1{\pi}\log\frac{\sin(\pi(t+u)/2)}{|\sin(\pi(t-u)/2)|}.
 \tag{3}
$$
The remaining kernels have exponentially decreasing coefficients for $a$ bounded below. In particular $K_a$ maps bounded subsets of $L^p$ for $p>1$ compactly to continuous functions. This follows by translation continuity of the log-sine kernel in $L^{p/(p-1)}$ and Hölder's inequality. For bounded input the modulus is $O(h(1+|\log h|))$ by splitting the logarithm integral at distance $2h$. The operators are positive by the mixed maximum principle (or reflection at the middle).

The equations for the turn density and scale $l$ are
$$
 h=K_ag,\qquad g=l\cosh h,\qquad
 \int_0^1 g=\pi,\qquad l=\pi/\int_0^1\cosh h .
 \tag{4}
$$
Let $\beta_t=-w_z,\ \beta_z=w_t$ with $\beta=0$ at the middle. Then $\beta=0$ on the centerline $t=1/2$. For general symmetric $g$ the top angle is $\beta(t,a)=\int_t^{1/2}g$. These identities hold up to the corners by integrating the series. In particular the cosine series of the angle has absolutely summable coefficients by Cauchy–Schwarz. The same holds for the sine series of $w$ at fixed positive $a$. Interior harmonic extensions and their first parameter variations are continuous up to the boundary when expressed at fixed relative height $z/a$. For example differentiation of the nonconstant hyperbolic factors in $a$ brings bounded multiples of $(1+j(a-|z|))e^{-j\pi(a-|z|)}$ on compact aspect intervals, in addition to the original $1/j$.

The forms
$$
 Z_t=l e^{i\beta}\cosh w,\qquad Z_z=i l e^{i\beta}\sinh w
 \tag{5}
$$
integrate to a complex horizontal coordinate $Z$ by the two first-order identities. Direct differentiation shows that $(Z,lz)$ is harmonic and conformal, with metric $l^2\cosh^2 w$ times the Euclidean metric. The two sides project to points. For all symmetric $g$ equating the real displacement along the middle and top gives
$$
 I_a(g):=\int_0^1\cosh(B_ag)=\int_0^1\cos(\beta(t,a))\cosh(K_ag).
 \tag{6}
$$
If $g=l\cosh h$ has total turn $\lambda\le\pi$, this reads $lI_a(g)=2\sin(\lambda/2)$.

### Existence

First solve (4) with $\pi$ in the normalization replaced by $0<\lambda<\pi$. On the symmetric continuous functions let $T(h)=K_a(\lambda\cosh h/\int\cosh h)$. For any such input the bound (3) and Jensen's inequality with the normalized source give
$\int\exp(pT(h))\le C(a,\lambda,p)$ for $1<p<\pi/\lambda$: the only singular majorant needed is $|t-u|^{-p\lambda/\pi}$. The same holds for $h=\tau T(h)$, $0\le\tau\le1$. Their sources are consequently bounded in $L^p$, so the possible $h$ are bounded uniformly in sup norm. Existence follows by applying Schauder to $T$ radially retracted into a closed ball of strictly larger radius. A fixed point on the sphere would give the excluded scaled equation.

For any $a\ge a_0>0$ the kernel of $B_a$ is bounded uniformly. Hence for $\pi/2\le\lambda\le\pi$, (6) bounds $l$ below by a positive constant, and so $g\ge l\ge c>0$. Remove the constant source $c$ before applying Jensen. Its potential is uniformly bounded and the remaining mass is at most $\pi-c$. Thus the same compactness argument is uniform up to $\lambda=\pi$, including along sequences $a\to\infty$. Passage to the limit proves existence for (4) and for its infinite-aspect version.

### Identifying the graph

With $\lambda=\pi$, put the collapsed side points at $-1,1$. Equation (5) traces the upper unit semicircle from left to right, since $\beta_t=-l\cosh h$ there. The other half is its reflection. In the open rectangle $w>0$, and the horizontal Jacobian is $l^2\cosh w\sinh w>0$. The image lies in the disk by harmonicity and convexity. The boundary winding number is one about every interior point. The degree formula, or the same formula on nested inner rectangles, now gives a single sheet. This constructs the bounded graph with half-height $H=al$. The vertical flux along the middle is $l$ by (5), so
$$
 F(H)=l,\qquad H=aF(H).
 \tag{7}
$$

The ratio $F(H)/H$ is strictly decreasing and has a strict derivative bound wherever differentiable. In fact if $E(H)$ is the area, $E'(H)=2F(H)$ by ZC §1. For $s=H^2$ use the trial graph $\sqrt s\, u_H/H$ with fixed reference $H$. Its area is strictly concave in $s$ with strictly negative second derivative, by differentiating under the integral (the bound on compact $s$ intervals follows from finite area). It majorizes $E(\sqrt s)$ with equality at the reference value. This gives strict concavity by taking the trial at an interior convex combination, and strict negativity of the second derivative at every point where this second derivative exists. In particular the same aspect gives only one $H$. Uniqueness of the graph then fixes the parametrization since $lz$ and its harmonic conjugate on the surface fix the physical rectangle coordinates, up to the already fixed orientation and translation. Thus (4) has just one symmetric solution at finite $a$. Conversely every $H$ occurs by taking $a=H/F(H)$ and using strict decrease.

## 2. Real analyticity at every finite height

For fixed physical $H$ regard $g,a$ as unknowns, with equations $g-(H/a)\cosh(K_ag)=0$ and $\int g=\pi$. The map on symmetric continuous functions and one scalar is analytic and its derivative is Fredholm of index zero, by compactness of $K_a$ and the finite-dimensional terms. We prove its kernel is trivial.

Take a kernel vector $\dot g,\dot a$. In the corresponding linear variations of (5), with $\dot l/l=-\dot a/a$, the two side projections have zero variation if the left endpoint is fixed: the top speed agrees with $g$ to first order and the total turn has zero variation. The moving top and bottom arcs vary only tangentially, their heights being fixed. Use a genuine linear variation of the data to form the varied harmonic immersions by (5). They need satisfy the circular boundary condition only to first order. In the interior, on each compact piece of the original graph they give local graphs for small variation. Their height variation at fixed horizontal point is
$$
 v=-\nabla u_H\cdot\dot Z
$$
where $\dot Z$ is taken at fixed $t,z/a$ and the dot product is planar. It solves the linearized minimal graph equation
$\operatorname{div}(A\nabla v)=0$ with $A=D_p(p/\sqrt{1+|p|^2})$ at $\nabla u_H$. It vanishes on the two open arcs by tangency. The functions are smooth up to compact subarcs, by local harmonic boundary regularity applied first to the Hölder data in (4) and then iteratively to that equation and its linearization.

Importantly $v$ is bounded even near the two ends. Equation (5) gives $|\nabla u_H|=1/\sinh w$. Comparing with a small multiple of $\sin(\pi t)\cosh(\pi z)$, using $g\ge l$ on the top, gives $w\ge c_a\sin(\pi t)$ throughout. Also $\dot Z_t$ is uniformly bounded by the series bounds above, and $\dot Z$ vanishes on both sides. These estimates cancel the possible inverse distance. Test the linearized equation by $v\chi^2$ with logarithmic cutoffs at the two endpoints. Since $0<A\le I$ and $\int|\nabla\chi|^2\to0$, the weighted Dirichlet energy is zero. Interior positivity and the arc data give $v=0$.

The variation is therefore tangential. In the original conformal coordinates at fixed $t,z$ write it as $U\partial_t+V\partial_z$ acting on the immersion. Preservation of conformality to first order gives $U_t=V_z,\ U_z=-V_t$ by differentiating the metric. The vertical coordinate gives $V=z\dot l/l$, so $U=t\dot l/l+\text{constant}$. It vanishes on both vertical sides, where the variation is tangent to the side and the metric is nondegenerate. Thus $\dot l=\dot a=0$ and the variation is zero, including the top angle derivative $\dot g$. The analytic implicit function theorem applies. The strict derivative bound following (7) now gives $(H/F)' >0$, hence analyticity in either parameter and invertibility also in the fixed-aspect formulation (a kernel at fixed aspect would be tangent to the same fixed-height solution curve).
## 3. The infinite rectangle

Put $q=e^{-2\pi a}$. The operators $K_a$ and $q^{-1/2}B_a$ are analytic at zero on symmetric data: only odd $j$ occur, and the nonconstant series converge in operator norm near zero. For a limiting solution $g_*$ of (4), $l=2$ by (6). At $a=\infty$ identity (6) has constant left side 1 for every symmetric $g$. Differentiate
$$
 2 I_\infty(g)-2\sin\big(\tfrac12\int g\big)
 =\int\cos\beta\, (2\cosh(K_\infty g)-g)
$$
at $g_*$. It gives a strictly positive left eigenfunction $\cos\beta$ in the interior for
$J=2\sinh(K_\infty g_*)K_\infty$ at eigenvalue 1. For real $y$ satisfying $y=Jy$, positivity gives $|y|\le J|y|$, hence equality by pairing with this eigenfunction. Strict positivity of the kernel in the interior then excludes any sign change. In the linearized equations $(1-J)y=\dot l\cosh(K_\infty g_*)$, $\int y=0$, first pair to get $\dot l=0$ and then use the sign argument to get $y=0$. Fredholm invertibility gives an analytic solution near zero. Two distinct limiting solutions would each extend to finite aspects, contradicting uniqueness. This also gives convergence by §1 compactness.

Writing $g_{*,1}=2\int_0^1 g_*(t)\sin(\pi t)\,dt$, (6) yields
$$
 F=2/I_a(g),\qquad D=Cq+O(q^2),\qquad C=2g_{*,1}^2/\pi^2>0.
$$
Indeed the middle trace starts with $(2/\pi)g_{*,1}\sqrt q\sin(\pi t)$. To justify termwise differentiation in physical height, write $D=d(q)$, $x=e^{-\pi H}$ and $y=Hx$. Then $q=xv$ solves
$$
 v=\exp\left[-\pi y\,v\,\frac{d(xv)/(xv)}{2-d(xv)}\right].
$$
This is analytic at $(x,y,v)=(0,0,1)$ with nonzero implicit derivative. It gives $D=Cx(1-\pi C Hx/2+O(x))$ where terms beyond the linear ones in the analytic factor are $O((x+y)^2)$, also under any fixed number of $H$ derivatives. This proves the second equivalent of (2), including its sign.

## 4. The long strip at small physical height

Use $L=\pi/(4a)$, $r=2L(t-1/2)\in[-L,L]$, and vertical coordinate scaled so the half-height is $\pi/2$. Write $h$ for the upper trace in this coordinate. Its upper Neumann datum is $\pi$ times the even probability density $p=\cosh h/\int_{-L}^L\cosh h$. In particular
$$
 H=\frac{\pi^2}{2\int_{-L}^L\cosh h},\qquad F=\frac{4L}{\pi}H .
 \tag{8}
$$
For even sources the trace equation becomes
$$
 h(r)=\int_{-L}^{L}\{L-\log(2\sinh |r-u|)+E_L(r,u)\}\,p(u)\,du,\qquad
 E_L(r,u)=\sum_{k\ne0}(-1)^k b(|r-u-2kL|),\quad b(x)=-\log(1-e^{-2x}).
 \tag{9}
$$
For example the multiplier $\coth(\pi\xi/2)/\xi$ decomposes as
$2/(\pi\xi^2)+(4/\pi)\sum_{k\ge1}(\xi^2+4k^2)^{-1}$ by the vertical Neumann eigenfunctions. The first Dirichlet Green function against an even source gives $L-|r-u|$ after the factor $\pi$. The others give $\sum_{k\ge1}e^{-2k|r-u|}/k=b(|r-u|)$ and their alternating reflected images at the two sides, using evenness. This proves (9) including the normalization.

### Whole-line comparison and the inverse

Let $d\mu(u)=du/(\pi\cosh u)$, $k(r,u)=-\log(2\sinh |r-u|)$ and
$h_0(r)=L-\log(2\cosh r)$. Then
$$
 h_0=L+\int k(r,u)\,d\mu(u).
$$
Indeed put $\sin\theta=\tanh r,\ \sin\phi=\tanh u$. Then $\mu=d\phi/\pi$ on $[-\pi/2,\pi/2]$, and
$$
 k=-\log(2|\sin\theta-\sin\phi|)+\log\cos\theta+\log\cos\phi .
$$
The first term has zero mean in $\phi$ and expansion
$2\sum_{j\ge1}\cos(j(\theta+\pi/2))\cos(j(\phi+\pi/2))/j$
by the log-sine series. Also $\int\log\cos\phi\,d\phi/\pi=-\log 2$.

Define $A v=\int k(r,u)(v(u)-\mu v)\,d\mu(u)$ on even continuous functions of the compactified line, with endpoint values defined by continuity. The angular kernel after centering has uniformly bounded row $L^2$ norm, with continuous rows in $L^2$ by the square-summable series. Thus $A$ is compact. After removing the output mean the nonconstant eigenvalues on the even subspace are $1/j$ for even $j\ge2$. Constants are sent to zero before this projection. Consequently $1-A$ has a bounded inverse in the uniform norm: its kernel is zero by the $L^2$ calculation and its index is zero. Restriction to even perturbations removes the translation mode.

### Finite-interval estimates

Here are details tracking derivatives of the comparison, since a value asymptotic without this step would be insufficient. Use $t=r/L,\ s=u/L$ in this paragraph, so the unknown correction $v=h-h_0$ is in the fixed Banach space of even continuous functions on $[-1,1]$. Denote the right side of (9), evaluated at $h_0+v$, by $T_L(v)$. Write $O_{\rm p}(e^{-L})$ for $O((1+L)^b e^{-L})$ for a fixed finite exponent, allowed to increase from line to line. Then
$$
 \|\partial_L^i(T_L(0)-h_0)\|_\infty=O_{\rm p}(e^{-L})\quad(0\le i\le2).
 \tag{10}
$$
Moreover the inverse of $1-T_L'(0)$ in $v$ is bounded independently of large $L$. Partial derivatives of $T$ of order up to three in $v,L$ are polynomially bounded on $\|v\|_\infty\le1$.

To verify these assertions, normalize the integrands by multiplying $\cosh(h_0+v)$ by $4e^{-L}/\pi$. At $v=0$ the resulting measure in $s$ is exactly
$$
 \frac{L}{\pi}\big(\operatorname{sech}(Ls)+4e^{-2L}\cosh(Ls)\big)\,ds,\qquad |s|\le1 .
$$
Its first variation replaces the plus by minus and multiplies by the variation. The second summand and its derivatives on the interval are $O_{\rm p}(e^{-L})$ in sup norm. The omitted whole-line density for $|s|\ge1$ and its fixed-$s$ derivatives up to order three are bounded by a polynomial in $L,|s|$ times $e^{-L|s|}$. Their integrals, also against $1+L|t-s|+b(L|t-s|)$, are $O_{\rm p}(e^{-L})$ uniformly in $t$. For the log singularity use the integrability of $b$ on the half-line, and for its derivatives use boundedness of $x^i b^{(i)}(x)$ for $1\le i\le3$. This justifies differentiating even where an endpoint meets the log kernel by using the fixed scaled interval.

For images with $|k|=1$ the distance is at least $L(1-|s|)$. At distance $d\ge1$, $b(d)$ and its first three derivatives are $O(e^{-2d})$, and $2d+L|s|\ge L$. At distance below one the density already has size $O_{\rm p}(e^{-L})$ and the translated logarithm is integrable uniformly. The further images sum geometrically, also after differentiation. The density denominator is $1+O_{\rm p}(e^{-L})$ at zero and bounded away from zero on the indicated real ball. These estimates give (10), the derivative bounds, and the operator norm comparison
$$
 \|T_L'(0)-R_L A E_L^0\|=O_{\rm p}(e^{-L}),
$$
where $R_L$ restricts to $[-L,L]$ and rescales, and $E_L^0$ undoes the rescaling and extends constantly outside. Indeed differentiating the probability normalization subtracts the $\mu$ average, up to the same error. Also $\|A E_L^0 R_L-A\|\to0$, because the change is supported in the two tails in the input and the centered kernel has uniformly bounded row $L^2(\mu)$ norm. This gives the inverse assertion by perturbation of $1-A$ and the identity
$(1-R_L A E_L^0)^{-1}=1+R_L(1-A E_L^0 R_L)^{-1} A E_L^0$.

Apply contraction to $v-(1-T_L'(0))^{-1}(v-T_L(v)+h_0)$ in a ball of twice the inverse bound times the residual bound in (10). The polynomial second-derivative bound times the radius tends to zero. This supplies a solution for every sufficiently large $L$. It is the physical one by §1. Differentiate its equation once and twice. The inverse at the solution is still bounded. The terms at zero are controlled by (10), and all other terms contain $v$ or a lower derivative, times polynomial bounds. Thus $v,\partial_L v,\partial_L^2v$ are $O_{\rm p}(e^{-L})$. From (8),
$$
 H=2\pi e^{-L}\big(1+O_{\rm p}(e^{-L})\big)
$$
with the same control of the parenthesized error and its first two derivatives. Inverting gives (1). In particular $F''\sim-4/(\pi H)$ and $(F')^2=O(\log^2 H)$, which proves the remaining part of (2).
### Resolving the next term

In fact the correction to (1) can be made explicit:
$$
 F(H)=\frac{4H}{\pi}\log\frac{2\pi}{H}
       -\frac{16}{\pi^3}H^2+O\big(H^3(1+|\log H|)^b\big).
 \tag{11}
$$
Again the error estimate survives up to two logarithmic derivatives. The mechanism is that truncating the whole-line source removes as much mass to first order as the second exponential of the cosh adds, but their first moments differ.

Here are details. In addition to sup norm use norms $L^p_L$, $p=1,2$, against $\mu$ restricted to $[-L,L]$ (pulled back to the fixed interval for differentiation). Below all estimates with $O_{\rm p}$ have the same meaning for the new exponential order. Put $B=T_L'(0)$, where the prime is in $v$. The following three estimates hold also after zero, one or two fixed-coordinate $L$ derivatives of the expressions on their left:
$$
 \begin{split}
 &\int_{-L}^L(\operatorname{sech} u+4e^{-2L}\cosh u)\,du/\pi=1+O(e^{-3L}),\\
 &\|B1\|_\infty=O_{\rm p}(e^{-L}),\\
 &\|T_L(0)-h_0-(8/\pi)e^{-L}\|_{L^1_L}=O_{\rm p}(e^{-2L}).
 \end{split}
 \tag{12}
$$
In the first line derivatives apply to the difference from 1. The two omitted tails have mass $4e^{-L}/\pi+O(e^{-3L})$ and the added mass is $8e^{-2L}\sinh L/\pi$. The second line follows directly by differentiating the normalization for the constant input, since the only sign change in the raw variation is on the added mass.

For the third line first consider $L-|r-u|$. Paired over $\pm u$, its average is $L-\max(|r|,u)$ for $u\ge0$. The **removed** tail integral was $-4e^{-L}/\pi+O(e^{-3L})$. The **added** integral is exactly $8e^{-2L}(\cosh L-\cosh r)/\pi$. Their difference gives the indicated term with error $O_{\rm p}(e^{-2L})$ in the weighted norm. The log part $b$ costs only $O_{\rm p}(e^{-2L})$ in this norm. For clarity, the double integrals have the following exponential majorants before the kernel factor, up to polynomials:
$$
 e^{-|r|-|u|}\ \ (|u|\ge L),\quad
 e^{-|r|+|u|-2L}\ \ (|u|\le L,\ \text{added term}),\quad
 e^{-|r|-|u|}\ \ (\text{images}).
$$
For the first two the kernel supplies $e^{-2|r-u|}$, and for the nearest images $e^{-2(2L-|r|-|u|)}$. In each case the product is at most $e^{-2L}$, with integrable exponential decay beyond the interval in the first case. Within distance one multiply this bound by a constant times $1+|\log(\text{distance})|$. The additional log is integrable as before. Fixed-coordinate differentiation costs at most polynomial factors, since every argument of $b$ scales with $L$. This proves (12).

The operators $B,\partial_L B,\partial_L^2B$ have at most polynomial bounds from $L^1_L$ to $L^2_L$ and from $L^2_L$ to sup norm. Indeed the density factors for the normalized input and all these derivatives are bounded by polynomials times the measure density, since $4e^{-2L}\cosh^2u$ is bounded on this interval. The kernel and its derivatives have polynomially bounded row and column $L^2_L$ norms by (9). In particular $(1-B)^{-1}$ on continuous functions is polynomially bounded in the $L^1_L$ norm, using $1+B+(1-B)^{-1} B^2$ and the previous sup norm inverse bound.

Taylor expansion of the equation for $v$ gives $(1-B)v=T_L(0)-h_0+O_{\rm p}(e^{-2L})$ in sup norm, also after up to two derivatives, by the proved bounds on $v$ and the explicit density formula (whose further mixed derivatives have polynomial bounds by the same argument). Subtract $(1-B)(8e^{-L}/\pi)$, then apply the weighted inverse and (12). Repeating on the once and twice differentiated equations gives $v=8e^{-L}/\pi+O_{\rm p}(e^{-2L})$ in $L^1_L$ with this derivative control. Thus the normalized denominator in (12) with $v$ included is $1+8e^{-L}/\pi+O_{\rm p}(e^{-2L})$. Equation (8) gives $H=2\pi e^{-L}(1-8e^{-L}/\pi+O_{\rm p}(e^{-2L}))$. Solving for $L$ yields (11).

## 5. What this says for every step at once

We have $(\log R_s)'=f(H)-f(H+s)$. By (2) $f$ is increasing on a common right tail. It decreases on a left tail and diverges there by (1), whereas it is bounded off that tail. Shrink the left tail until its values dominate the supremum beyond the original left tail. This gives the two common thresholds, even when the second argument is on a different tail.

On the remaining compact $H$ interval normalize the difference by dividing by $\min(s,1)$. It extends continuously in $C^k$ there for each fixed $k$ to $s=0$ as $-f'$ and $s=\infty$ as $f-\pi$, by the real analyticity and the convergent parametrization in §3. Each limiting or interior function is real analytic in $H$ and none is identically zero, by the strict tail signs or the endpoint limits. Each therefore has only finitely many zeros on the compact interval. On a small interval about a zero of order $j$, its $j$-th derivative keeps one strict sign, also for nearby parameters. Rolle's theorem bounds the count there by $j$. On the complement there are no zeros for nearby parameters. A finite cover of the compactified step interval gives $M$.

Finally, if $f$ decreases strictly up to a point and increases strictly afterwards, the difference is positive before both arguments can straddle that point, negative after they leave it, and strictly decreasing in the straddling interval. Conversely if $f'$ is positive somewhere and negative at a later point, all sufficiently small steps give a negative ratio derivative followed by a positive one, which is impossible under the proposed monotonicity. By (2) and analyticity, excluding this sign pattern gives exactly the strict trough. This reduction requires only the weak signs of $f'$ on either side of the trough. It leaves open whether an extra pair of signs can occur in the compact middle range.

The numerical file is diagnostic. It tests integral identities and locates the apparent transition, without certifying the compact sign pattern.
## 6. Convergence of the discretized branch and the remaining numerical question

The observation of a single trough can be made into a concrete sign test. Use the long-strip variable $L$ and write $M=\int_0^1\cosh h$, $a_1=(\log M)'$, $a_2=a_1'$ where primes now refer to $L$. From (7) and (8), wherever $a_1>0$,
$$
 f=\frac{4L^2 a_1}{\pi(1+La_1)D},\qquad
 G=(\log f)'=\frac2L+\frac{a_2}{a_1}
 -\frac{a_1+La_2}{1+La_1}-\frac{a_1 F}{D}.
$$
Since $L$ decreases with $H$, the expected signs of $G$ in increasing $L$ order are minus and then plus. A zero at which $G'>0$ would be a strict local minimum of $f$.

Here is a convergence statement specific to this numerical reduction. On any fixed compact subinterval of $0<L<\infty$, a branch of the midpoint sine equations exists for all sufficiently large even mesh sizes $n$, unique in a fixed small uniform tube about the exact branch. It converges in sup norm with error $O(n^{-1})$, also for each fixed number of $L$ derivatives. Thus the same holds for the computed $G,G'$ on compact sets with $a_1>0$. This statement does not give a numerical error bar for a specified grid.

Indeed let $W=\pi K_a$, $a=\pi/(4L)$, and let $W_n$ replace its input coefficients by the midpoint rule at $t_i=(i+1/2)/n$ and keep only $j<n$. Use symmetric inputs so the even $n$ cutoff mode vanishes. Write $T(h)=W(\cosh h)/\int\cosh h$ and $T_n$ with the same midpoint replacement also in the denominator. The discrete sine coefficients have bounded $\ell^2$ norm on sup-norm balls by discrete Parseval. The multipliers are $O(1/j)$ uniformly, as are all their fixed parameter derivatives on the compact interval. Tails above $J$ therefore contribute $O(J^{-1/2})$ in sup norm. This proves collective compactness and convergence on each fixed continuous input by first passing to the limit in finitely many modes. Both conclusions hold also for the linearizations on the exact solution curve, by uniform convergence of multipliers in the input functions when the parameters converge, and the scalar normalization formula.

Consequently $1-DT_n(h)$ has a uniformly bounded inverse on the exact curve for all sufficiently large $n$. Otherwise finite rank gives unit vectors with residual tending to zero along a subsequence. Take converging parameters. Collective compactness forces a further subsequence of vectors to converge in sup norm. Its limit is a unit kernel vector for $1-DT(h)$, contradicting §2 (eliminate the normalization scalar). The nonlinear second derivatives are bounded on a fixed neighborhood, by uniform operator bounds and the positive normalization.

For the rate, $W$ maps bounded data into a bounded set of $H^1$ by its multipliers. This applies to the parameter derivatives as well, so all exact input functions needed for differentiation have uniformly bounded $H^1$ norms. For such an input $p$, its midpoint step function differs from it by $O(n^{-1})$ in $L^2$, by integrating the derivative cell by cell. Its exact sine coefficients are the discrete ones times $\operatorname{sinc}(j\pi/(2n))$. Up to $n$ the factor loses at most $C(j/n)^2$ and is bounded away from zero. The exact coefficients of $p$ are $O(1/j)$ by integration by parts, including the endpoint values. In the weighted sum after applying the multiplier, restoring the sinc factors thus costs $O(n^{-1})$: sum $C j^{-2}(j/n)^2$ and bound the step-function discrepancy by Cauchy–Schwarz and Parseval. The exact tail costs $O(n^{-1})$ too. This proves consistency with that order, including the denominator by direct integration. The fixed inverse argument as in §4 gives a unique nearby discrete solution and an $O(n^{-1})$ error. Successive parameter differentiation of the equations, using the same inverse and consistency on the exact differentiated inputs, proves the derivative statement by induction.

The [diagnostic](check.py) solves for the first three derivatives by the linearized discrete equations. It also estimates a truncated Hilbert–Schmidt norm of the derivative of $T$: if $p=\cosh h/M$, $m_1=\sinh h/M$ and $e_j=\sqrt2\sin(j\pi t)$, the squared norm on symmetric data is
$$
 \sum_{j\ {\rm odd}} \frac{\coth^2(j\pi a)}{j^2}
 \int m_1^2 \left(e_j-\int e_jp\right)^2.
$$
This follows by differentiating the normalization and applying Parseval to the output. The calculation suggests a transition around $L=2.99498$, $H=0.27461$ and good conditioning. A complete sign certificate would still need rigorous enclosures for the branch, its derivatives and the omitted modes, with overlap to quantitative endpoints. The convergence theorem by itself does not exclude additional sign changes between the sampled parameters.
