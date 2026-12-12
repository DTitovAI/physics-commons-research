# A viscosity-uniform window from the same initial bounds

Denis Titov (DTitovAI), independent researcher · PC-714 · 12 December 2026 · Developed with OpenAI Codex

## 1. Statement

Use dimensionless velocity and length units $U_0,L_0$ and time unit $L_0/U_0$. On $\mathbb R^3$ the unforced equations are
$$
 \partial_t u+u\cdot\nabla u+\nabla p=\nu\Delta u,\qquad \operatorname{div}u=0 .
$$
Take $0<\nu\le1$ and the projected mild convention specified below. For every sample let the initial field $a$ be solenoidal with
$$
 \max(\|a\|_\infty,\|\nabla a\|_\infty,[\nabla a]_{1/2})\le1.
$$
All vectors and ordered derivative tensors use Euclidean and Frobenius norms. The seminorm uses square root of distance. No assumption on the future solution enters.

**Theorem 1.** There is a unique bounded mild evolution through $T=1/8$, with
$$
 U=\|u\|_\infty<3.3,\qquad G=\|\nabla u\|_\infty<14,\qquad
 B=[\nabla u]_{1/2}<204,\qquad \int_0^T G\,dt<5/16 .
$$
These are sufficient bounds. This sufficient time is 64 times the sufficient $1/512$ in [the earlier initial-data theorem, issue 644](https://github.com/DTitovAI/physics-commons-research/blob/62c69ad65458012789ab607ca474c44b650635a5/pc-714-broadband-closure/initial-data.md). Neither time is a proposed optimal lifespan.

Here is a more useful comparison curve. With $0\le s\le5/16$, put
$$
 f(s)=12.6s-\frac{70}{33}(1-e^{-3.3s}),\qquad t(s)=\int_0^s e^{-f(y)}dy .
$$
At this physical dimensionless time use the respective majorants
$$
 \bar U=e^{3.8s},\qquad \bar G=e^{f(s)},\qquad \bar B=e^{17s}.
$$
An overbar means a function of physical time by inversion of $t(s)$.

## 2. Pressure estimates

Write $M=\nabla u$, $M_{ij}=\partial_j u_i$, $H=\operatorname{tr}(M^2)$ and $F=u\otimes u$. Thus $\|H\|_\infty\le G^2$, $[H]_{1/2}\le 2GB$, $H=\partial_i\partial_jF_{ij}$. Let $g_r$ be the heat kernel of covariance $2r I$. We take
$$
 \nabla p=\int_0^b\nabla g_r*H\,dr+
       \int_b^\infty\nabla\partial_i\partial_jg_r*F_{ij}\,dr
$$
for any positive split $b$, with repeated indices summed. This fixes the spatially constant acceleration. Convolution with another heat kernel gives the usual projected heat formula by shifting the lower endpoint of the integral with $F$. It solves $-\Delta p=H$.

For the gradient, testing along a unit vector gives kernel bounds $r^{-1/2}/\sqrt\pi$ and $\sqrt{5/2}\,r^{-3/2}$ respectively. The first is the Gaussian absolute first moment. For the second use the root mean square of the Frobenius norm of the contracted third derivative divided by $g_r$, computed below. Optimizing the split yields
$$
 \|\nabla p\|_\infty\le 4\sqrt{\sqrt{5/2}/\sqrt\pi}\ UG <3.8 UG
$$
when $UG>0$, with the zero case by a limit.

Only the trace-free part $P_0$ of the pressure Hessian is needed in the gradient equation. For a symmetric trace-free unit matrix $D$ set $K_r=D:\nabla^2g_r$. The following constants are upper bounds:
$$
 c=0.55,\qquad d=0.60,\qquad e=0.93.
$$

* $\|K_r\|_1\le c/r$. For $r=1$, $K_1(x)=g_1(x)x^\top D x/4$. On the unit sphere the average of the square of $\theta^\top D\theta$ is $2/15$, by rotational symmetry and trace zero. Use the fourth spherical moment $(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/15$. The Gaussian radial second moment is 6. Thus the constant can be taken as $\sqrt{3/10}$.
* $|K_r*H|\le d r^{-3/4}[H]_{1/2}$. At each radius the positive and negative angular weights have the same mass and are even. Couple the two normalized weights independently up to sign and choose signs so the dot product is nonnegative, with a common fair global sign to restore the two marginals. Points paired at radius $R$ have distance at most $\sqrt2 R$. The mass is half the absolute mass. Thus the constant is bounded by
$$
  2^{-3/4}\sqrt{2/15}\,(6^3\,60)^{1/4}/4<d .
$$
Here $\mathbb E |X|^{5/2}\le(\mathbb E|X|^2)^{3/4}(\mathbb E|X|^4)^{1/4}$ for $X$ of law $g_1$.
* For unit $\omega$, $|\partial_\omega K_r*H|\le e r^{-5/4}[H]_{1/2}$. Antisymmetrize the odd kernel at opposite points. This gives a factor $2^{-1/2}|x|^{1/2}$. Cauchy–Schwarz gives the remaining constant $\sqrt{3/4}\sqrt{4/\sqrt\pi}$, using the third derivative contracted with $D$ and $\omega$, and $\mathbb E|X|=4/\sqrt\pi$.
* $\big|\sum_{ij}\partial_i\partial_j K_r*F_{ij}\big|\le 2 r^{-2} U^2$. In the convolution notation both derivatives act on the kernel. The root mean square constant before rounding is $\sqrt{15/4}$.

For the derivative computations, at heat time one the covariance of two ordered Gaussian derivatives of the same order $m$, after division by the Gaussian density, is $2^{-m}$ times the sum of index matchings over all $m!$ permutations. This follows by expanding the expectation of $g_1(X+y)g_1(X+z)/g_1(X)^2=\exp(-X\cdot(y+z)/2-(|y|^2+|z|^2)/4)$, whose expectation is $\exp(y\cdot z/2)$. Contracting a third derivative with a tensor of norm one gives second moment at most $6/8$. Summing the fully ordered squares gives $3\cdot4\cdot5/8$, so fixing one unit direction and summing the remaining squares gives one third of this by isotropy. For the fourth derivative with two slots contracted against $D$, the sum over the two remaining slots is an invariant quadratic form in $D$, hence a combination of $(\operatorname{tr}D)^2$ and $|D|^2$ by diagonalization. Substitution of $\operatorname{diag}(1,-1,0)/\sqrt2$ gives $60/16$ by the matchings. [The arithmetic check](verify.py) enumerates them.

Consequently the following monotone function bounds $\|P_0\|_\infty$:
$$
 \Phi(U,G,B)=\int_0^\infty\min\{2d GB r^{-3/4},\ cG^2/r,\ 2U^2/r^2\}\,dr.
$$
For the Hessian difference over a displacement of length $l>0$ use at each $r$ the least of
$$
 2d r^{-3/4},\quad cl^{1/2}/r,\quad e l r^{-5/4}
$$
times $[H]_{1/2}$. Integrate, splitting at $r=(c/(2d))^4 l^2$ and $r=(e/c)^4 l^2$. This gives
$$
 [P_0]_{1/2}\le c(8+4\log(2de/c^2))\,2GB .
$$
Taking a supremum over symmetric trace-free $D$ costs no dimension factor. Both integrals use the local $H$ representation at any finite heat time, regardless of the split for the far tail.

## 3. Transport and comparison

For smooth starts the equation for $M$ has material source $-(M^2)_0-P_0$ in addition to diffusion. The radial component of $(M^2)_0$ is bounded more tightly than its norm. Write $M=S+W$ with $S$ symmetric and $W$ skew. Then
$$
 M:M^2=\operatorname{tr}(S^3)-\operatorname{tr}(S W^2),\qquad
 |M:M^2|\le |M|^3/\sqrt6 .
$$
Indeed $\operatorname{tr}S=0$, $\|S\|_{\rm op}\le\sqrt{2/3}|S|$ and $|\operatorname{tr}S^3|\le |S|^3/\sqrt6$ by maximizing over three eigenvalues of fixed sum zero and fixed sum of squares (at an extremum two coincide). Also $W^2=w w^\top-|w|^2I$ and $2|w|^2=|W|^2$. This proves the inequality.

The transport maximum principle and the equation for gradient differences give upper differential inequalities, equivalently their integrated versions,
$$
 U'\le3.8UG,\qquad G'\le 0.41 G^2+\Phi(U,G,B),\qquad B'\le17GB .
$$
For $G$ use the scalar norm inequality, first regularized at zero. For $B$ the quadratic source costs $2GB$. Apply the backward transport-diffusion representation at two positions using the same Brownian increments. Separation grows at rate at most $0.817G$ by the strain bound. Taking its square root adds $0.817 GB/2$. The sum with the pressure difference coefficient is less than 17. Equivalently this argument on each subinterval gives the integrating-factor inequality for $B$. Bounds on the whole space follow from the same representation for bounded solutions.

Evaluate $\Phi$ on the barred quantities, where $r_0=(c\bar G/(2d\bar B))^4\le r_1=2\bar U^2/(c\bar G^2)$. Indeed $r_1/r_0=(2/c)(2d/c)^4\exp(75.6s-6f(s))$ and $f(s)\le12.6s$. The integral equals $c\bar G^2(5+\log(r_1/r_0))$. In particular
$$
 0.41+c\big[5+\log((2/c)(2d/c)^4)\big]<5.6,
 \qquad f'=5.6+c(75.6s-6f).
$$
Since $dt/ds=1/\bar G$, the barred functions are supersolutions with initial value one. The right sides are monotone, locally Lipschitz in the positive octant by the integral or its explicit pieces. Standard comparison, or a strict supersolution limit, gives the bounds.

For completeness, the bounded mild equation has local contraction time depending only on $\nu$ and the velocity bound. The heat-regularized projected divergence has integrable kernel norm at most $12/\sqrt{\nu t}$ by the Gaussian first derivative and integral of third derivatives. Derivatives of smooth bounded starts persist by commuting them through the mild formula and absorbing the terms linear in the highest derivatives on short subintervals. Thus the bounds justify continuation. Spatial mollification preserves the three initial bounds. Convergence in uniform velocity for each positive viscosity follows by consecutive contractions, and uniform gradient convergence follows by difference quotients and the common half-Hölder estimate. This proves the comparison for the original starts as well.

## 4. Numerical margins and increasing moment order

[verify.py](verify.py) uses rational Taylor bounds for exponentials, exponentiated comparisons for logarithms, and lower and upper Riemann sums. It proves $t(5/16)>0.12520$ and the displayed upper bounds. The earlier [initial-only polynomial construction](https://github.com/DTitovAI/physics-commons-research/blob/62c69ad65458012789ab607ca474c44b650635a5/pc-714-broadband-closure/initial-data.md), §§3–7, now applies on this interval with $M=3.3$, gradient bound 14 and weighted stability constant $\exp((55\cdot14+279\cdot3.3+1)/8)$. In the patch search one can use clipping radius $3.3$ because of the strict velocity margin. This supplies a viscosity-uniform approximation in increasing initial moment order on the longer interval, with very large sufficient cost. The [direct low-order rules](forecast.md) avoid that construction.
