# The first nonuniqueness activity for large hard spheres in hyperbolic three-space

## 1. Claim and normalization

This is a proposed proof for [PC-14287](https://openrsi.foundation/openrsi-physics/commons/p/PC-014287/). Work on hyperbolic three-space of curvature $-1$. Write $R=2r$ for the distance of exclusion, $V=\pi(\sinh(2R)-2R)$ for the volume of one exclusion ball, and
$$
 \lambda_*(r)=\inf\{\lambda>0:\text{there are two distinct Gibbs laws at }(r,\lambda)\}
$$
with empty infimum $+\infty$. The claim is
$$
 \lim_{r\to\infty}V\lambda_*(r)=e.
 \tag{1}
$$
More explicitly, for every $\eta>0$ and **every** sufficiently large real $r$, there is a spatially constant activity with $e\le V\lambda<e+\eta$ and two different laws. The distinguishing observable is the expected number of particles in a small ball. The laws need not be invariant. No monotonicity, attainment of the infimum or high-activity coexistence is asserted.

Write $d\mu=d\mathrm{vol}/V$, $z=V\lambda$, and use $m$ for intensity relative to $\mu$. All kernel products use $\mu$. Put
$$
 K(x,y)={\bf1}_{d(x,y)<R}.
$$
This symmetric kernel has row mass one. In upper half-space, use height $h$ and horizontal coordinate $u\in\mathbb R^2$. Under a step from $x$, the increment $s=\log(h(y)/h(x))$ has density
$$
 p_R(s)=\frac{2\pi}{V}e^{-s}(\cosh R-\cosh s){\bf1}_{|s|<R}.
 \tag{2}
$$
Indeed from height one, the horizontal squared section radius is $2e^s(\cosh R-\cosh s)$ and the volume element is $e^{-2s}du\,ds$. Thus $Kh=\theta h$ and the weighted Schur test gives
$$
 \|K\|_{2\to2}\le\theta=\frac{4\pi(R\cosh R-\sinh R)}{V}=O(R e^{-R}).
$$
For $j\ge2$, $0\le K^j(x,y)\le\theta^{j-2}$ by taking one row in $L^2$ at each end, each with norm one.

The main step below is an inverse problem. For **prescribed** bounded intensity $m$ we produce a Gibbs law with log activity $\log m+Km+E(m)$, where the Lipschitz constant of $E$ tends to zero in the supremum norm. Small $L^2$ norm alone would not give this conclusion on a space of infinite volume. Sections 3–5 establish the uniform estimate, including the cancellation that permits inversion above row mass one. Sections 6–7 choose a nonconstant $m$ giving constant activity.

## 2. Deletion recursion and the lower bound

In a bounded measurable set $U$, use the grand partition function $\mathcal Z_U$, the sum of the integrals of $\prod_i z(x_i)/n!$ over $R$-separated tuples in $U^n$, including the empty tuple. For a probe $x$ anywhere put
$$
 p_U(x)=\mathcal Z_{U\setminus B_R(x)}/\mathcal Z_U,\qquad m_U(x)=z(x)p_U(x).
$$
Balls are open. On $U$ this is the intensity by singling out one point. For $0\le z\le Z$, $e^{-Z}\le p_U\le1$ by dropping all interactions with the removed part in an upper bound on the denominator. We use the hard-core form of the distance-ordered recursion of Michelen and Perkins [2, Theorem 8],
$$
 \log p_U(x)=-\int_{U} K(x,y)\,m_{U\setminus B_{d(x,y)}(x)}(y)\,d\mu(y).
 \tag{3}
$$
In fact $\mathcal Z_U-\mathcal Z_{U\setminus B_t(x)}$ is the integral over $y\in U\cap B_t(x)$ of $z(y)\mathcal Z_{U\setminus(B_{d(x,y)}(x)\cup B_R(y))}$, by the closest point to $x$. Ties have zero volume. Taking the logarithmic derivative of $\mathcal Z_{U\setminus B_t(x)}$ in $t$ and integrating up to $R$ proves (3) by polar integration. This argument allows arbitrary measurable previous deletions.

For completeness, if $z\le z_0<e$, the map in (3) from child square roots $v$ to the parent square root $\sqrt{z(x)}\exp(-\int v^2/2)$ has sup norm Lipschitz constant at most $\sqrt{z_0/e}$. The integral is on the available part of the unit-mass row. Differentiate on the line between two inputs and use $\int |v|\le\sqrt{\int v^2}$ and $b e^{-b}\le1/e$ for $b\ge0$. Boundary conditions delete a subset of the boundary layer of thickness $R$. At a point more than $(n+1)R$ from the outer boundary the first $n$ recursions use identical domains locally for all boundary conditions. The bound on the difference of square roots is at most $\sqrt{z_0}(z_0/e)^{n/2}$. It holds also with a common activity change $z\mapsto z e^{-t f}$ for bounded nonnegative compactly supported $f$ and $0\le t\le1$. The log conditional Laplace functional is $-\int_0^1\int f m_{U,t}\,d\mu\,dt$ by differentiating partition functions with the same exterior deletions. Its boundary oscillation tends to zero. Averaging the conditional functionals for any two Gibbs laws proves equality of their Laplace functionals. This gives the lower bound in (1), in the spirit of [3].

## 3. Finite-volume response and influence of an older deletion

Fix $Z\ge1$ and take $Z\theta<1/2$. Let $D$ be bounded and for now $0<\mathrm{ess\,inf}_D z\le z\le Z$. All derivatives here are Fréchet derivatives in $L^\infty(D)$. The finite partition functions are polynomials in bounded activities on a bounded region by packing, their denominators stay positive, and differentiating (3) is valid uniformly over subregions of $D$. In particular the logarithmic derivative of any partition function in direction $f=\delta\log z$ has magnitude at most $Z\mu(D)\|f\|_\infty$ by the intensity formula.

For a path $x_0,\ldots,x_n$ in $D$ define, for $0\le a<i$,
$$
 U_{a,i}=D\setminus\bigcup_{j=a}^{i-1}B_{d(x_j,x_{j+1})}(x_j),
 \qquad w_{a,i}={\bf1}_{x_i\in U_{a,i}}z(x_i)p_{U_{a,i}}(x_i).
$$
These are defined even on paths with an earlier factor zero. Write $W_n$ for the operator integrating $f(x_n)\prod_{i=1}^n w_{0,i}$ over paths starting at $x_0$ with step measures $K(x_{i-1},x_i)d\mu(x_i)$ restricted to $D$. Differentiating (3) and iterating gives
$$
 S=\frac{d\log m_D}{d\log z}= I+\sum_{n\ge1}(-1)^n W_n.
 \tag{4}
$$
Indeed each differentiation of a child $m$ gives the child value times the derivative of its logarithm. The operator norms on $L^2$ are at most $(Z\theta)^n$. On $L^\infty$ at fixed $D$ the row masses are at most $Z^n\theta^{n-1}\mu(D)^{1/2}$ by smoothing at the first step. This tends to zero even multiplied by the uniform derivative bound $1+2 Z\mu(D)$ for the remainder. The same expansion works with any initial subregion and any initial probe (using $\delta\log p$ for the terms of positive order).

For $A\subset B_R(u)$ and $U\subset D$ we have
$$
 |p_{U\setminus A}(x)-p_U(x)|\le \sum_{j\ge1} Z^j K^{j+1}(x,u).
 \tag{5}
$$
Interpolate by multiplying $z$ by $\exp(-s{\bf1}_A)$ and integrate the derivative of $\log p$ over $0\le s<\infty$. In the term of length $j$ the last weight is bounded by $Z e^{-s}$ on $A$ and all earlier weights by $Z$. Extend the integrals to unrestricted walks and bound ${\bf1}_A(y)$ by $K(y,u)$. The exponential from $\log p$ back to $p$ is 1-Lipschitz on the negative half-line. This proves (5), including the limit at infinite $s$ by finite-volume convergence.

Put $G=\sum_{j\ge0}Z^j K^{j+1}$. On paths supported by the step kernels,
$$
 |w_{a,i}-w_{a+1,i}|\le z(x_i)\min(1,G(x_a,x_i)),\quad a\le i-2 .
 \tag{6}
$$
The $K$ term accounts for the indicator, and (5) accounts for the change in the probe. For $w_{i-1,i}$ compared with $m_D(x_i)$ only $G-K$ is needed since the immediately preceding open ball does not delete its endpoint. Finally, for $k\ge1$,
$$
 \int K^k(u,y)G(u,y)d\mu(y)
 =\sum_{j\ge0}Z^j K^{k+j+1}(u,u)
 \le\theta^{k-1}/(1-Z\theta).
 \tag{7}
$$
For $k=1$ and $G-K$ the bound is $Z\theta/(1-Z\theta)$.

## 4. Cancelling the cuts in the inverse

On $L^2(D)$, $\sum_{n\ge1}\|W_n\|<1$, so the inverse series can be grouped absolutely by total length. Its length-one term is $W_1$. For length $n\ge2$ the kernel on the path measure, before integrating intermediate coordinates, is
$$
 (-1)^{n+1}\sum_{C\subset\{1,\ldots,n-1\}}(-1)^{|C|}
 \prod_{i=1}^n w_{\ell_C(i),i},\qquad
 \ell_C(i)=\max(\{0\}\cup\{j\in C:j<i\}).
 \tag{8}
$$
Indeed each ordered composition of $n$ contributes the product of the corresponding $W$ operators, resetting the deletion history at the end of each block. A cut at $i$ resets the **next** factor.

Here are details of the bound on (8). For each $i$ expand
$$
 w_{\ell,i}=w_{i-1,i}+\sum_{a=\ell}^{i-2}d_{a,i},
 \qquad d_{a,i}=w_{a,i}-w_{a+1,i}.
$$
Choosing $d_{a,i}$ forbids precisely cuts $a+1,\ldots,i-1$. The base term forbids none. The cut sum cancels every product of choices except those forbidding all internal cuts, each of which has coefficient one apart from the global sign.

A separate regrouping keeps the count exponential. Initially all cuts $1,\ldots,t$ with $t=n-1$ need coverage, with unused factors $1,\ldots,s$ for $s=n$. For $t>0$ select the largest $i\le s$ covering $t$, so $i>t$, and retain its chosen difference $d_{a,i}$ with $0\le a<t$. All factors $j$ with $i<j\le s$ cannot cover $t$. Since $j>t$, they also cannot cover any smaller cut and their allowed choices sum to $w_{t,j}$. Now recurse with $s=i-1$ and $t=a$. Indeed the retained factor covers all previously required cuts from $a+1$ through the old $t$ and none below. At $t=0$ sum each remaining factor to $w_{0,j}$. Impossible branches give zero. This partitions the surviving products exactly. The lists of retained $i$ and of retained $a$ are both strictly decreasing, so there are at most $4^n$ groups.

In each group the retained intervals $[a,i]$ have lengths at least two and cover $[0,n]$ because their interiors cover all integer internal cuts with integer endpoints. Greedily take a longest remaining interval and discard all other intervals meeting its interior in positive length. Each discarded interval lies within the threefold concentric dilation of the one that discarded it. The selected intervals have disjoint interiors and total length at least $n/3$.

Use (6) with $G$ on these selected intervals only. Bound all other factors in absolute value by the corresponding $z(x_i)$. Extend the walk integration to the full space. By integrating the selected intervals in reverse order, (7) applies conditionally at their starting points, including when two intervals share an endpoint. Unconstrained intervening steps have mass one. The resulting row bound per group is at most
$$
 Z^n\prod_{\text{selected }[a,i]}\frac{\theta^{i-a-1}}{1-Z\theta}
 \le (2Z)^n \theta^{n/6}.
$$
Thus if $B_n$ denotes the integrated term of (8), then
$$
 \|B_n\|_{\infty\to\infty}\le q^n,\qquad
 \|B_n M_{1/m_D}\|_{\infty\to\infty}\le e^Z q^n,\qquad
 q=8 Z\theta^{1/6}.
 \tag{9}
$$
Here $M_f$ means multiplication by $f$. The second bound uses $z(x_n)/m_D(x_n)\le e^Z$ in place of the last $Z\ge1$. It is uniform even for arbitrarily small positive densities. All these kernels are supported at distances at most $nR$. Take $R$ large enough that $q<1$. Since $\mu(D)<\infty$, on bounded inputs the resulting uniformly convergent inverse agrees with the $L^2$ inverse. Together with (4) this proves two-sided invertibility on $L^\infty(D)$.

At a positive profile in the range of the activity map write $L_D(m)=\log(z/m)$. In a local inverse chart,
$$
 D L_D=(S^{-1}-I) M_{1/m},\qquad
 \|D L_D-K_D\|_{\infty\to\infty}
 \le \epsilon_R=e^Z\left(\frac{Z\theta}{1-Z\theta}+\frac{q^2}{1-q}\right)
 \ \longrightarrow\ 0.
 \tag{10}
$$
Here $K_D$ is restricted to $D$. For the length-one difference $W_1M_{1/m}-K_D$ use (5) and (7) with $G-K$ as noted above. Formula (9) handles every other term. All constants are independent of $D$.

## 5. Prescribing the intensity, taking the limit and verifying the specification

Fix $M=2$ and choose a fixed $Z>2M e^M$. Increase $R$ so $M e^{(1+\epsilon_R)M}<Z$. We claim that (10) gives an inverse throughout $0\le m\le M$.

First suppose $m\ge\delta>0$. At zero activity the map $z\mapsto z p_D$ is analytic on an $L^\infty$ neighborhood with derivative the identity. Its small inverse at $t m$ is positive and bounded below for small $t>0$ since $p_D$ is uniformly near one. Continue along the ray to $t=1$. At positive $t$ the derivative of the activity-to-intensity map is invertible by (4)–(9) and multiplication by the positive functions $m_D$ and $1/z$. While the activity is at most $Z$, integrate (10), starting with $L_D(0)=0$, to obtain
$$
 \|L_D(tm)-tK_Dm\|_\infty\le t M\epsilon_R,\qquad
 t\delta\le z_t\le M e^{(1+\epsilon_R)M}<Z.
$$
The derivative bound on $L_D$ gives a norm limit at every positive continuation endpoint, hence also for $z_t=tm\exp L_D(tm)$. The strict bounds, continuity of the direct map and local invertibility continue it there. The inverse is unique among bounded positive activities with bounded log ratio. The log partition function along the straight segment in log activities has second derivative the variance of the sum of the log ratio over the points. This is strictly positive for a nonzero log ratio on a positive-volume subset, by the empty and singleton configurations. Equal intensities would give equal endpoint derivatives.

Integrating (10) on line segments gives a Lipschitz bound $\epsilon_R$ on $E_D=L_D-K_D$ throughout the positive box bounded away from zero. Extend to the closed box by uniform limits. The activity is $m\exp L_D(m)$ and $L_D(m)=-\log p_D$ there too. This includes points of zero intensity by the probe definition and continuity of partition functions. Uniqueness follows on the common support by the same variance argument, since any two such bounded solutions have bounded log ratio there. Extending a profile by zero to a larger domain therefore preserves the inverse on the smaller one.

There is also a local estimate. For two profiles bounded by $M$ agreeing on the $NR$ neighborhood of a set $A$, $N\ge1$, the difference of their $L_D$ values on $A$ is bounded in essential supremum by
$$
 M e^Z \sum_{n>N} q^n.
 \tag{11}
$$
Indeed along the segment all shorter derivative kernels vanish on the difference by their support. Approximate both profiles by the same positive floor for the endpoint case. The same argument, or replacing one profile outside the neighborhood first, bounds differences by (11) plus $(1+\epsilon_R)$ times the local profile difference when they agree only approximately.

Exhaust the space by balls and prescribe the restriction of $m$ in each ball. By zero extension and (11), $L_D(m|_D)$ converges uniformly on compact subsets in essential supremum, independently of the exhaustion. Write $L(m)$ for the limit. It commutes with isometries and $E=L-K$ is $\epsilon_R$-Lipschitz in uniform norm. The local estimate survives. In particular, local uniform convergence of inputs in the box gives local uniform convergence of outputs. Outputs have continuous representatives because the finite-volume probes do, by the vanishing volume of symmetric differences of nearby balls. These representatives can be used throughout.

For a continuous strictly positive profile in the box, take the finite-volume laws above with activities $z_D=m\exp L_D(m|_D)$, empty outside. Every compact set has a deterministic upper bound on its point count by separation. Vague subsequential limits in law exist by compactness on a countable exhaustion, and are supported on separated configurations. Expected integrals against continuous compactly supported tests pass to the limit by that count bound, giving intensity $m\,d\mu$. The local activities converge uniformly to $z=m\exp L(m)$.

To verify the Gibbs property, fix an open ball $B$ of finite radius and a bounded continuous local observable. Eventually the finite laws are invariant under resampling $B$ with the hard-core specification at $z_D$ and the current outside points. The limiting intensity gives zero probability of a point on $\partial B$. At every separated configuration with this boundary property, resampling expectations converge along vaguely converging exteriors induced by the full configurations. Indeed only a bounded neighborhood of $B$ matters for exclusions, and it can be cut off at a larger sphere missing the limiting points. In the finite tuple integrals, ties at distance $R$ are null for volume sampling, the activities converge uniformly, and the normalizing sum is at least one. Dominated convergence gives the assertion. Hence the limiting law is invariant under the specification on $B$ by weak convergence. This is equality of laws since continuous local tests determine them. Resampling keeps the exterior, so it gives the conditional distribution as well. Consistency by splitting the same finite tuple integrals yields the specification on every bounded measurable subset of $B$. When $z$ is constant this is exactly the required Poisson conditioning at activity $z/V$.

## 6. The height kernel and its first harmonic

For $\omega>0$ put $m(u,h)=v(\omega\log h)$ with $v$ continuous and $2\pi$-periodic. Horizontal translations and the dilation of ratio $\exp(2\pi/\omega)$ preserve the profile, hence also $L(m)$. This defines operators $L_\omega,K_\omega,E_\omega$ on the same circle (with $R$ understood). Constant inputs give constant outputs. The error has the same Lipschitz constant and vanishes at the zero input. For fixed $R$ these operators are jointly continuous in frequency and input at positive frequencies. Indeed the lifted inputs converge locally uniformly, so (11) applies and one evaluates at $h=\exp(t/\omega)$ for $0\le t\le2\pi$ on a common compact set with $u=0$.

By (2), $K_\omega$ averages $v(t+\omega s)$ and has multiplier $q_R(n\omega)$ on $\exp(int)$, with
$$
 q_R(w)=\int p_R(s)e^{iws}ds=e^{-iwR}(\beta(w)+o(1)),\qquad
 \beta(w)=\frac{2}{(1-iw)(2-iw)} .
 \tag{12}
$$
The error is uniform for all real $w$. In fact $p_R(u-R)$ tends in $L^1$ to $2(e^{-u}-e^{-2u}){\bf1}_{u\ge0}$ by (2) and domination by $C e^{-u}{\bf1}_{u\ge0}$ for $R\ge1$. For $\omega$ in a compact subinterval of $(0,\infty)$, folding the latter majorant after scaling by $\omega$ and translating gives a uniform bound on the circle convolution density, by summing a geometric series. Thus $K_\omega:L^2\to C$ is uniformly bounded (normalized circle measure). For fixed $R$, scaling and folding the $L^1$ density is continuous in $\omega$ in $L^1$, hence $K_\omega$ varies continuously in $C\to C$ norm.

Fix a small $\omega_*>0$ and set $a_*=1/|\beta(\omega_*)|<3/2$. On a small interval $|\phi|\le\phi_0$ choose
$$
 \omega=\omega_R(\phi)=\frac{\arg\beta(\omega_*)-\pi-\phi+2\pi k_R}{R}
$$
with $k_R$ a nearest integer making $\omega_R(0)$ closest to $\omega_*$. Then $\omega_R(\phi)\to\omega_*$ uniformly, and
$$
 q_R(\omega_R(\phi))=-e^{i\phi}/a_*+o(1).
 \tag{13}
$$
This tuning is available at **every** large $R$.

Let $Q$ delete the mean and frequencies $\pm1$ from real continuous functions on the circle. This is bounded in the supremum norm. Choose $1<a_-<a_*<a_+<3/2$ sufficiently close to $a_*$ that $1/a_+>|\beta(2\omega_*)|$, possible by strict decay of $|\beta|$ on the positive axis. For $a\in[a_-,a_+]$ and all large $R$, (12) gives a positive uniform lower bound on $1/a-|q_R(n\omega)|$ for $|n|\ge2$. Consequently
$$
 D_{a,\omega}=a^{-1}I+K_\omega
$$
on $QC$ has a uniformly bounded inverse in the supremum norm. To see this, solve first on $QL^2$ by Fourier series with the uniform gap. For continuous data $f$, the solution $g$ satisfies $g=a(f-K_\omega g)$ and thus has a continuous representative bounded by a constant times $\|f\|_\infty$ by the smoothing just proved. For fixed $R$ the inverse is norm-continuous in the parameters.

## 7. Killing all oscillations of the activity

Write $v=a+b\cos t+g$ with $b>0$ small and $g\in QC$. We keep $1/2<v<2$. For $N_a(y)=\log(a+y)-\log a-y/a$, set
$$
 g=-D_{a,\omega}^{-1}Q\left[
 N_a(b\cos t+g)+ E_\omega(v)-E_\omega(a)\right].
 \tag{14}
$$
On $\|g\|_\infty\le b$, the right side has Lipschitz constant at most $C_1(b+\epsilon_R)$ and norm at most $C_2(b^2+b\epsilon_R)$ by Taylor's theorem and (10). Constants here can depend on the fixed frequency neighborhood. Choose $b$ small, then $R$ large. Contraction gives a continuous family of fixed points in $(a,\phi)$, by uniform contraction and joint continuity. In particular $\|g\|_\infty=O(b^2+b\epsilon_R)$. This solves the $Q$ projection of the equation that $\log v+L_\omega(v)$ be constant.

Let $F$ be $2/b$ times the coefficient of $e^{it}$ in this last expression, using Fourier coefficients with $e^{-it}$ in the integral. Since $g$ has no first harmonic,
$$
 F(a,\phi)=1/a-e^{i\phi}/a_*+O(b)+o_R(1).
 \tag{15}
$$
The error follows from (13), the quadratic Taylor remainder, and the bound $\epsilon_R\|v-a\|_\infty$ for the nonconstant error before coefficient extraction. Choose $0<\phi_0<\pi/2$ small enough that $\cos(\phi_0)/a_*>1/a_+$. The leading real part is strictly positive on the $a_-$ face and strictly negative on the $a_+$ face. The leading imaginary part is strictly positive at $-\phi_0$ and strictly negative at $+\phi_0$. After shrinking $b$ and enlarging $R$, the signs hold uniformly for $F$. The continuous map adding $(\Re F,\Im F)$ to $(a,\phi)$ and clipping to the rectangle has a Brouwer fixed point. These signs exclude its boundary, so $F=0$. The conjugate coefficient also vanishes. Thus the normalized activity $z=v\exp L_\omega(v)$ is constant.

The nonzero cosine coefficient makes $v$ different from its shift by $\pi$. The isometry dilating both $u$ and $h$ by $\exp(\pi/\omega)$ shifts the phase by $\pi$ and preserves the constant activity. Section 5 supplies a Gibbs law, and its image has a different intensity and hence is a different Gibbs law at exactly the same pair of parameters. Finally
$$
 |\log z-(\log a+a)|\le C b+2\epsilon_R
$$
by $\|v-a\|_\infty\le2b$, the unit row mass and (10). Given $\eta>0$, first take $\omega_*$ sufficiently small so $a_*$ is near one, then a sufficiently narrow $a$ interval and phase rectangle, then a sufficiently small **fixed** $b>0$, then all sufficiently large $R$. This puts $z<e+\eta$. The lower bound in Section 2 finishes (1).

## Sources and scope

1. Bowen, Michelen and Perkins, [A phase transition for the hard sphere model on the hyperbolic plane](https://arxiv.org/abs/2607.23873), introduction and §8.1. The three-dimensional question here is the Commons formulation. The packing route discussed in §8.1 is not assumed.
2. Michelen and Perkins, [Analyticity for classical gasses via recursion](https://arxiv.org/abs/2008.00972), Theorem 8. We derive the needed real-activity metric version in (3).
3. Michelen and Perkins, [Potential-weighted connective constants and uniqueness of Gibbs measures](https://arxiv.org/abs/2109.01094). The low-activity estimate is included for normalization and completeness.
4. Göbel et al., [Uniqueness, analyticity and mixing for Gibbs point processes via spectral gaps](https://arxiv.org/abs/2606.28009). The argument above uses hyperbolic growth and the vanishing norm of a single large-ball average, and makes no Euclidean assertion.

The proposed contribution is the volume-uniform inverse estimate at bounded normalized intensity together with the choice of a height wave producing constant activity. It does not require a claim about any maximizing packing.

For earlier work on the general problem of recovering activities from densities, see also Jansen, Kuna and Tsagkarogiannis, [Virial inversion and density functionals](https://arxiv.org/abs/1906.02322), abstract. Inversion itself has precedent. The quantitative estimate needed here concerns bounded normalized profiles even across the onset of coexistence, for a kernel whose row mass stays one while its square-integrable operator norm goes to zero.
