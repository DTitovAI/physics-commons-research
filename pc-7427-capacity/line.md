# Removing spectral loss from the whole-line achievability argument

Proposed partial result for [PC-7427](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7427). This addresses the lower-bound direction. The [previous fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/eabffea37a2b17134e9bbb516f1fba29cac2302b/pc-7427/proof.md) assumes strictly positive distributed spectral loss. No uniformity in its loss coefficient is used here. The [companion result](filtered.md) improves the lower bounds for that earlier channel separately.

## 1. Claim and conventions

Fix dispersion $D=\pi^{-2}$, Kerr coefficient $\gamma=1$, spectral loss $a=0$, bandwidth $[-\pi,\pi]$, length one, $k(t)=\sin(\pi t)/(\pi t)$, and complex circular space-distance white noise $\mathcal W$ of unit covariance. In retarded time $t$ and distance $z$ let
$$
 dU=i(\pi^{-2}U_{tt}-|U|^2U)\,dz+\sqrt v\, k*d\mathcal W,\qquad U(0)=f .
 \tag{L1}
$$
Time is measured in inverse bandwidths, propagation distance in link lengths. The Fourier convention is $\widehat f(\omega)=\int e^{-i\omega t} f(t)\,dt$. The pairing conjugates its first argument. Use the Itô convention. Noise is additive, white in distance and exactly bandlimited in time. There is no projection of the nonlinear evolution. Observe only $Y_j=\langle k(\cdot-j),U(1)\rangle+\sigma Z_j$, $0\le j<b$, with independent standard circular Gaussians independent of everything else. The launch is bandlimited with total energy at most $bP$ per word. The standard for achievability is maximal error tending to zero at increasing duration. These codes also satisfy the mean energy constraint. The rate statement concerns the supremum over admissible codes, including the constructed ones. The power ceiling is slack for them. No small-nonlinearity expansion is used.

**Line theorem.** For the solution constructed below, any lower rate certified by the growing-circle Gaussian code in [the coding argument](coding.md) transfers to this whole-line experiment. In particular at $P=1$ the two separate operating points $v=\sigma^2=10^{-3},10^{-4}$ admit rates above 3.53 and 5.63 bits per normalized time unit, respectively. The proof below includes the infinite-noise-volume limit and the sharp receive slots. The [energy converse](converse.md) and [finite programs](proof.md) address arbitrary codes separately.

The issue is that even zero launch has infinite total noise energy on the line. We construct a flow for finite-energy bandlimited launches, with pathwise uniqueness in the growth class in §6. This specifies the physical realization used here. The finite-volume estimates are uniform for the Gaussian launches used in coding. The constants for a deterministic launch may depend on its size. The input-dependent window size needed for the converse is established in (U2).

## 2. Finite auxiliary experiments

Set $x=\pi t$ and $u(z,x)=U(z,x/\pi)/\sqrt{2}$. Then
$$
 du=i(u_{xx}-2|u|^2u)\,dz+Q\,dW.                                  \tag{L2}
$$
The deterministic equation is the one-dimensional defocusing integrable cubic NLS. Brownian coordinates may be written as real coordinates in complex function spaces. The constants below absorb this convention and the fixed change of units. We work first on a circle of length $B$ in $x$, with $B$ large.

Here are the finite data used throughout. One option is the full circle of length $B=\pi b$, $b$ odd, with the $b$ in-band modes and the normalization of (L1) in the orthonormal basis on length $b$. The launch coefficients are independent circular Gaussians of variance $p$. A second option takes a line field, or a patch shorter than a larger circle, with the launch and the **already bandlimited noise** multiplied by the same smooth cutoff and then extended periodically. For circumference $B$ the cutoff equals one on $|x-x_0|\le B/8$ and vanishes beyond $B/4$. Take a fixed rescaled Gevrey-2 cutoff with derivatives bounded by $C^{j+1}(j!)^2 B^{-j}$, obtainable from a normalized integral of $\exp(-1/(1-s^2)){\bf1}_{|s|<1}$. The launch on the line may be a deterministic finite-energy bandlimited function or a sum of sinc pulses at any finite subset of integer slots with independent Gaussian coefficients of variance $p$. Zero launch is included.

The cutoff derivative bound follows, for example, by applying Cauchy on a disk of radius a small fixed fraction of the distance to the endpoint. The exponential there is bounded by $C e^{-c/d}$ at endpoint distance $d$, and $d^{-j}e^{-c/d}\le C^j j!$.

We list the uniform data estimates, with constants allowed to depend on $v,p$ or the deterministic bound on the launch. Write $C_m=\exp(C(m+1)\log(m+2))$ with a variable constant $C$. For $j\le m$,
$$
 \|\partial_x^j Q\|_{\ell^2\to L^2}\le C_m,\qquad
 \sup_x\sum_l|\partial_x^j Q_l(x)|^2\le C_m.                       \tag{L3}
$$
The Gaussian launch map satisfies the same bounds. A deterministic launch has $\|\partial_x^j u(0)\|_\infty\le C_m$. These facts follow by orthogonality, the band restriction and the product rule. In line units the sinc translates are an orthonormal basis for the band. Restriction to a shorter interval does not increase the $L^2$ norm. The bounds also hold for a fixed finite number of nested cutoffs varying on scales at least one. Local comparisons below do not require arbitrary repeated cutoffs.

At each fixed $B$ the stochastic convolution is continuous in every spatial Sobolev norm by unitarity and (L3). The mild equation is locally well posed in $H^1$ by its algebra property. Mass and $\int(|u_x|^2+|u|^4)$ are deterministic conservation laws. Their Itô drifts have sum bounded by $C(B+\|u\|_2^2)$, giving nonexplosion by stopping. Higher smoothness persists by the product estimate $\||u|^2u\|_{H^j}\le C_{j,B}\|u\|_\infty^2\|u\|_{H^j}$ and iteration. These manipulations can first be made up to higher norm exits, since data are smooth, with the $H^1$ bound then excluding any such finite-time failure. All polynomial Itô identities below follow for the smooth solution, by finite Fourier projection and convergence on bounded higher norm sets. The projections are not assumed to conserve the higher integrals.

We will also use a crude moment bound. For every fixed $r\ge2$,
$$
 \mathbb E\sup_{0\le z\le1}\|u(z)\|_2^{2r}\le C_r B^r.            \tag{L4}
$$
Indeed the mass drift is $O(B)$, and the martingale bracket rate is bounded by $C\|u\|_2^2$ using the operator norm in (L3). The maximal martingale inequality followed by Young's inequality and stopping proves (L4). The initial moments follow by spatial integration of the pointwise moments.

## 3. Local sixth-power energy on many scales

This step supplies a bound on the coefficient in a difference equation. It cannot be replaced by a global bound proportional to volume. Write primes for $x$ derivatives and set
$$
 e(w)=|w''|^2+6|w|^2|w'|^2+((|w|^2)')^2+2|w|^6 .
$$
For deterministic (L2), $\partial_z e$ is a spatial divergence. A derivation by the recursion is given in §4. More precisely its flux is a linear combination of quadratic terms $w'''\bar w''$ and conjugates, quartic terms of total derivative order two and sextic terms without derivatives. To see the order assertion, remove the quadratic divergence by taking $2\Re(i w'''\bar w'')$. What remains in the derivative is quartic of total order three and sextic of total order one. The octic terms vanish. Each homogeneous part integrates to zero for arbitrary smooth periodic initial data by the conserved integral. After polarization and symmetrization the Fourier polynomial therefore vanishes when the signed frequencies sum to zero. Integer frequencies on that hyperplane suffice for a polynomial identity. Division by their signed sum supplies the stated flux. Formal variables $w,\bar w$ can be polarized separately by treating the complex coefficients and their conjugates as independent polynomial variables.

**Local estimate.** For every $d>0$ there are constants $K_d,C_d$ such that outside an event of probability $O_d(B^{-d})$,
$$
 \sup_{0\le z\le1}\|u(z)\|_\infty\le C_d(\log B)^{3/5}.           \tag{L5}
$$

Take dyadic lengths $R=B/2^j$ down to the smallest length at least $K_d(\log B)^3$. At $R=B$ use the full energy and $w_B=u$. At every smaller scale put $N=R^{3/4}$ and $w_R=P_Nu$ with a real even smooth Fourier multiplier equal to one through $N$ and zero past $2N$. This is an observation of the full solution. Cover the circle by intervals of length $R$ from a regular mesh and take smooth nonnegative cutoffs equal to one on them, supported in their doubles with derivative bounded by $C/R$. For any translated interval of length a fixed multiple of $R$ a bounded number of mesh cells suffice. Stop at the first time any of the localized integrals of $e(w_R)$ reaches $A R$, with the top integral over the whole circle. Choose $A$ large and fixed before choosing $K_d$.

Here and below $L^q_R$ in an estimate means the supremum of $L^q$ norms on intervals of length $R$, without division by length. Before stopping,
$$
 \|w_R''\|_{L^2_R}+\|w_R\|_{L^6_R}^3\lesssim_A\sqrt R,\qquad
 \|w_R\|_\infty\lesssim_A R^{1/5},\quad
 \|w_R'\|_\infty\lesssim_A R^{2/5}.
$$
For the last two estimates use the rescaled one-dimensional Sobolev estimate on length $h=R^{-1/5}$, bounding derivative $j=0,1$ by $C(h^{-j-1/6}\|w\|_6+h^{3/2-j}\|w''\|_2)$. Also $\|w_R'\|_{L^2_R}\lesssim_A\sqrt R$ by unit-scale interpolation.

**Tail control using larger windows.** At any nontop scale write $l=P_{N/16}u$ and $a=u-l$. Then
$$
 \|a\|_{L^2_R}\lesssim_A\sqrt R\,N^{-2},\qquad
 \|a\|_\infty\lesssim_A\sqrt R\,N^{-3/2}.                         \tag{L6}
$$
Here is a precise summation argument. Use a smooth dyadic shell decomposition starting at frequency comparable to $N/16$. For a shell of frequency $F$, choose the first of $R,2R,\ldots,B$ whose low pass is identically one on the shell, with the top always admissible. Its length $S$ satisfies $S\lesssim R(F/N)^{4/3}$ with an absolute constant, also for the unbounded sequence of shells at the top. Apply the smooth inverse second derivative on the shell to $w_S''$. Its convolution kernel is the periodization of a kernel bounded by $C_j F^{-1}(1+F|x|)^{-j}$. Summing over translated intervals gives $L^2_R$ norm at most $C_A F^{-2}\sqrt S$ and supremum at most $C_A F^{-3/2}\sqrt S$ by Young and Cauchy–Schwarz. Both geometric series converge. The same estimates hold for $P_Na$ and $u-w_R$. The notation $a$ for the local high frequency part in §§3–4 is unrelated to the spectral-loss parameter, which remains zero. In particular convolution shows that $l=P_{N/16}w_R$ and $l'$ obey the same supremum estimates as $w_R$ and $w_R'$.

**Commutator and flux.** Put $F(u)=|u|^2u$, $D_R=P_N F(u)-F(w_R)$. Pure low terms cancel. Every term linear in the high part $a$ is a commutator with a product of two low factors, or its conjugate, because $P_N$ is real and even. The difference of the product at two points is at most $C_A R^{3/5}$ times their separation. The kernel has first absolute moment $O(N^{-1})$. For the other terms use one high factor in local $L^2$ and at least one in supremum. Thus
$$
 \|D_R\|_{L^2_R}\lesssim_A \sqrt R\,N^{-2}
 \left(R^{3/5}/N+R^{1/5}\sqrt R\,N^{-3/2}+R N^{-3}\right)
 =o_A(\sqrt R\,N^{-2}).
$$
Derivatives of orders one and two cost $O(N)$ and $O(N^2)$ since $D_R$ is supported through $6N$. The extra deterministic drift in the localized energy from $-2iD_R$ is $o_A(R)$ by the product rule. In detail, the coefficients multiplying $D_R'',D_R',D_R$ in the first variation have respective local $L^2$ bounds $C_A\sqrt R$ times $1,R^{2/5},R^{3/5}+R^{2/5}$. For the last bound use $|w||w'|^2$ and $|w|^5$ with $\|w^3\|_{L^2_R}\lesssim_A\sqrt R$. For the flux, $\|w_R'''\|_{L^2_R}\lesssim_A N\sqrt R$ by the same kernel argument. Quartic flux terms use either $|w|^2|w'|^2$ or $|w|^3|w''|$. The cutoff derivative makes the whole contribution $O_A(1+N)=o_A(R)$. At the top the commutator and the spatial flux both vanish.

**Stochastic estimates.** On a cell $J$ of length between one and two write $H_J=1+\int_J e(w_R)$. One-dimensional interpolation on that cell gives $\int_J |w_R'|^2\lesssim H_J^{2/3}$, using $\|w_R\|_2\lesssim H_J^{1/6}$ and $\|w_R''\|_2\le H_J^{1/2}$. By (L3), also valid for $P_NQ$ with fixed derivative orders, the Itô drift on a cell is bounded by $C\int_J(1+|w|^4+|w'|^2+|w|^2)\lesssim H_J^{2/3}$. The first variation involves the three derivative orders of the noise, with coefficient $L^1(J)$ norms at most $C H_J^{5/6}$. Indeed $|w|^5$ has that bound, $|w||w'|^2$ uses the product of the $L^2$ norms of $ww'$ and $w'$, and $|w|^2|w'|$ uses $\|w\|_4^2\|w'\|_2$. Bounded cutoffs do not enlarge these estimates. Crucially the bracket rate of the localized martingale is at most
$$
 C\sum_{J} H_J^{5/3}\ \le\ C_A R^{5/3}.
$$
For this, apply the first variation to the image of a single unit vector of noise coordinates. The sum of squared cell suprema of that image and its first two derivatives is at most $C$ by the $L^2\to H^3$ bound and unit-cell embedding. Duality and Cauchy–Schwarz give the claimed rate. Cells intersecting the support lie in a bounded enlargement. Their total $H_J$ is at most $C(1+A)R$. The total Itô drift is at most $C(1+A)^{2/3}R$ by Hölder. Choose $A$ so this is below $AR/8$. For large $B$ the deterministic cutoff errors are below $AR/8$ as well.

The initial localized energy is less than $AR/4$ except with probability at most $C\exp(-c_A R^{1/3})$, after increasing $A$. To see this, each of $w_R,w_R',w_R''$ has expected $L^6$ norm on the support bounded by $CR^{1/6}$, by the Gaussian sixth moment and (L3). These norms are uniformly Lipschitz in the standard Gaussian coordinates by $L^2\to H^3$ and Sobolev embedding. Gaussian concentration with deviation a fixed multiple of $R^{1/6}$ gives the assertion by Hölder on a set of size $O(R)$. The deterministic case follows from the derivative bounds. The stopped exponential martingale inequality gives the same probability order for an upward excursion of $AR/4$. A union bound over $O(B\log B)$ tests and the choice of $K_d$ now exclude stopping with probability $1-O_d(B^{-d})$. At the smallest scale, $R\le 2K_d(\log B)^3$, the supremum estimate and (L6) prove (L5).

## 4. Growing derivative order

Only a global bound is needed at high derivative orders. We give the conservation argument to keep track of the dependence on order. For context see [Mendelson, Nahmod, Pavlović and Staffilani](https://arxiv.org/abs/1612.09236) for the cubic NLS conservation hierarchy. Here the normalization and estimates are derived directly.

For the deterministic equation write $v_*=\bar u$ and form the formal Laurent series $r=\sum_{j\ge1}r_j\lambda^{-j}$ satisfying
$$
 r_x=v_*-\lambda r-u r^2,\qquad
 r_1=v_*,\quad r_{j+1}=-r_j'-u\sum_{a+b=j}r_a r_b .
$$
The indices in the sum are positive. With $u_z=i(u''-2u^2v_*)$ the companion identity is
$$
 r_z=i(\lambda v_*-v_*')-i(\lambda^2-2uv_*)r-i(\lambda u+u')r^2 .
$$
In fact the nonnegative powers on the right cancel, and subtracting this right side from the differentiated series gives a defect $h$ with $h_x=-(\lambda+2ur)h$ by substitution. Its leading coefficient must vanish, recursively giving zero. Direct substitution then gives
$$
 (ur)_z = \partial_x\big[-iuv_*+i(\lambda u+u')r\big].
$$
Consequently $I_m=(-1)^m\Re\int u r_{2m+1}$ is conserved. At $m=2$ the recursion gives
$$
 r_5=v_*''''-u''v_*^2-6u'v_* v_*'-5u(v_*')^2-6uv_*v_*''+2u^2v_*^3 ,
$$
so integration by parts gives exactly the integral of $e$ in §3.

In general $I_m$ has principal term $\|u^{(m)}\|_2^2$ and lower terms with $s$ factors, $4\le s\le2m+2$, of total derivative order $2m+2-s\le 2m-2$. By integration by parts one can arrange all their derivative orders at most $m-1$. At most one exceeds that threshold, and while reducing it none of the others can overshoot the threshold. The sum of absolute coefficients is at most $\exp(Cm\log(m+2))$. Indeed the coefficient sum for $r_{j+1}$ is bounded by $j$ times that for $r_j$ plus the convolution of preceding sums, giving $C^j j!$ by induction. The subsequent integrations cost at most $(2m+2)^{2m}$.

Take $m=\lceil(\log B)^{1/4}\rceil$. We claim that for every fixed $d$, outside an event of probability $O_d(B^{-d})$,
$$
 \sup_{z\le1}\|u(z)\|_{H^{2m}}\le B^{C_d}.                       \tag{L7}
$$
To prove it let $k=2m$, $Z=B^{-1}\|u^{(k)}\|_2^2$, and stop as in §3. On paths up to that stop, with a further stop if the bound in (L5) is exceeded, put $M=1+C_d(\log B)^{3/5}$. In normalized spatial norms, for $0<j<k$,
$$
 \|u^{(j)}\|_{2k/j}
 \le (2k)^{j(k-j)/2}M^{1-j/k} Z^{j/(2k)} .
$$
Indeed integration by parts and Hölder bound the square of the left-side norm by $2k$ times the neighboring norms. The endpoint at zero derivative uses the supremum norm. Discrete log-convexity after dividing by the stated factor proves the bound, also by continuity for vanishing derivatives.

For $I_k/B$, the total absolute lower terms and the absolute Itô drift together are at most
$$
 \exp\!\left(C k^2\log(k+2)+C k\log(2+M)\right)
 (1+Z)^{1-1/k} \le \tfrac14 Z+B^{o(1)}.                          \tag{L8}
$$
For lower terms multiply the interpolation bounds and use $\sum j\le2k-2$. Itô contractions replace two factors by a covariance of differentiated noises bounded by (L3). The principal term has just the trace drift after division by $B$. The deterministic evolution cancels exactly. The last inequality uses Young and $k^3\log(k+2)+k^2\log(2+M)=o(\log B)$. This is why the order grows slowly.

For precision if the initial low-energy tests fail, disregard those paths from the outset. They form an event measurable at distance zero with the probability already bounded. Stop also when $Z$ hits $B^{d+2}$, including an initial crossing. The initial expectation of $Z$ is $B^{o(1)}$ by (L3). Itô's identity, (L8) and Gronwall give $\mathbb E[{\bf1}_{\rm initial\ good} Z(z\wedge\tau)]\le B^{o(1)}$ uniformly in $z$. The stopped martingale is integrable, by further localization if needed and the norm bounds before the stops. Markov at the stopped final time bounds the probability of the high-order stop before the low-order one by $B^{-d-2+o(1)}$. Together with §3, ordinary Sobolev interpolation proves (L7).

## 5. A nested comparison with identical local noise

Compare two finite solutions on circles of comparable lengths, at scale $B$, on a common coordinate interval of length $cB$. Their additive noise increments agree there as functions of space for the entire distance interval. In this section no difference of random forcing remains inside the interval. This condition will be used only for comparing a field with its own localized copies.

Take a nonnegative smooth cutoff $\chi$ supported in the common interval, equal to one on a fixed inner fraction, with $\|\chi'\|_\infty\le C/B$. For $w=u-\tilde u$ write
$$
 A_j=\|\chi^{m-j}\partial_x^j w\|_2,\qquad 0\le j\le m,\qquad y=A_0 .
$$
The norm at $j=m$ is on the common interval. Integration by parts gives for $1\le j<m$
$$
 A_j^2\le A_{j-1}A_{j+1}+C m B^{-1}A_{j-1}A_j .
$$
If $A_1/A_0>2Cm^2/B$ then consecutive ratios decrease by at most $Cm/B$ at a step, so all are at least half the first. The other case gives a direct bound. Thus, also in the zero cases by the inequality or continuity,
$$
 A_1\le 2y^{1-1/m}A_m^{1/m}+2Cm^2 B^{-1}y .
$$
The difference equation on the common interval has finite variation in $z$. In the derivative of $y^2$, integration by parts of the imaginary second derivative leaves at most $C(m/B)y A_1$. The cubic term is bounded by a constant times $(\|u\|_\infty^2+\|\tilde u\|_\infty^2)y^2$. On the good event (L5), (L7) of both experiments, integration of the inequality for $y^{1/m}$ yields
$$
 \sup_{z\le1} y(z)
 \le \exp(C_d(\log B)^{6/5}+C m^3/B^2)
 \left(y(0)^{1/m}+\frac C B B^{C_d/m}\right)^m .                 \tag{L9}
$$
One may regularize the norm by $(y^2+\epsilon^2)^{1/2}$ before taking the root. If initial data agree on the common interval, the log of the bound is at most
$$
 -m\log B+C_d\log B+O(m)+O_d((\log B)^{6/5}).
$$
Since $5/4>6/5$, this is at most $-\frac12(\log B)^{5/4}$ eventually. Here $5/4$ is from the increasing number of weighted integrations, while $6/5$ comes from squaring the amplitude in (L5). This comparison is asymptotic, with no claim of a practical onset length. For unequal initial data, separating the two terms using $2^{m-1}$ gives an initial-error coefficient at most $\exp(C_d(\log B)^{6/5})$.

For equal local data, the same superpolynomial smallness, with a smaller positive constant in the exponent, holds on a further inner fraction in $C_z H^m$. Indeed multiply by a rescaled Gevrey cutoff there, use (L7) and the product rule to bound the $H^{2m}$ norm by a fixed power of $B$, and interpolate with the small $L^2$ norm after zero extension. The derivative cost $\exp(O(m\log(m+2)))$ is subpolynomial in $B$. For just $C_zL^2$ on an inner fraction the bound is $O_L(B^{-L})$ in every fixed finite probability norm, for any $L$. Use (L4) on the exceptional event with $d$ sufficiently large depending on that norm and $L$.

## 6. The line flow and its observations

For each dyadic $B$ take the cutoff experiment of §2 with a common center at zero and a common white driver on the entire line. Consecutive solutions have exactly identical data and driving fields in the inner patch of the smaller circle. By §5 and summability of exceptional probabilities, almost surely from some scale on, consecutive differences have $C_zH^{m(B)}$ norm at most $\exp(-c(\log B)^{5/4})$ on $[-c'B,c'B]$ for some absolute $c,c'>0$. Thus there is convergence locally in all fixed spatial Sobolev norms uniformly in $z$. Passing to the integrated equation on each compact interval gives (L2). The solution is adapted and is obtained by measurable limits of finite solutions. For random independent finite-energy inputs one may condition on the input, with the same measurable construction.

For clarity, a pathwise uniqueness class on the line is the following. On every sufficiently large dyadic $B$, throughout $z\in[0,1]$ and $|x|\le B$, impose
$$
 |u|\le C(\log B)^{3/5},\qquad
 \|\partial_x^{m(B)}u\|_{L^2([-B,B])}\le B^C ,
 \quad m(B)=\lceil(\log B)^{1/4}\rceil.                           \tag{L10}
$$
Constants may be path dependent. Require spatial smoothness with all derivatives locally continuous in distance. The constructed limit has these bounds. Start the telescope at a fixed larger dyadic multiple of $B$ so the interval lies in the inner fraction. Use (L5), (L7) on the first term and sum the high-order differences. Here and below the inhomogeneous Sobolev norms can be taken with Fourier weight $(1+|\xi|^2)^{m/2}$ so decreasing order costs nothing on cutoff extensions. Applying (L9) directly to two such solutions with equal initial data and common noise proves equality on every compact interval. Changes of fixed center do not affect the construction, either by this comparison or by comparing overlapping finite patches. In particular zero launch gives a spatially stationary field. There is no uniqueness assertion outside (L10).

A useful consequence is a **local approximation uniform in position**. On any unit cell at any center the root mean square $C_zL^2$ error from replacing the line by its radius-scale $B$ cutoff experiment at that center is $O_L(B^{-L})$ for every $L$. This follows by summing the nested $L^2$ estimates in §5, which are uniform in the center. The bound holds for integer or real $B$ large, since a fixed-factor change of scale with overlapping identical data has the same estimate. It applies also to a full periodic experiment of circumference much larger than $B$. Double the local patch up to a scale between one quarter and one half the circumference, then compare with the full circle on the final inner patch. No comparison with a different noise kernel is involved in this step. In particular the root mean square $C_zL^2$ norm on each unit cell is bounded uniformly in position and length, by comparison with a fixed large patch and (L4). This applies uniformly to the Gaussian launches and zero launch. For bounded deterministic input data the constants may depend on the bounds in §2.

**Sharp observations.** Write $N=U^0(1)$ for the zero-launch field and $V=U^f(1)-N$ using a common noise. For $N$, stationarity and the finite local second moment give a finite spectral measure. For example, spatial mollifications at a point are Cauchy in mean square by stationarity and local $L^2$ convergence. This gives a mean-square continuous version for integration. The Fourier transforms of sinc rows truncated symmetrically about the slot are uniformly bounded by the sine-integral bound and converge pointwise to the rectangular multiplier with half values at the endpoints, times the translation phase. Dominated convergence in the spectral measure defines the zero-launch slot in mean square.

For $V$, on a unit time cell $I_i$ at $i\in\mathbb Z$, the nested estimates followed by (L9) for the two scale-$B$ experiments with identical noise give
$$
 (\mathbb E\|V\|_{L^2(I_i)}^2)^{1/2}
 \le C_L B^{-L}+
  e^{C_L(\log B)^{6/5}}(\mathbb E\|f\|_{L^2([i-CB,i+CB])}^2)^{1/2}.       \tag{L11}
$$
In this comparison take cutoffs equal to one near $I_i$ with support in the shared patch. Bound the exceptional event by (L4). The statement applies to a fixed deterministic input or to the Gaussian code ensemble before shell conditioning. The factor $\pi$ in lengths only changes constants.

For slot $j$ group cells with $2^h\le |i-j|<2^{h+1}$. In each group set $B$ comparable to $\exp(\sqrt h)$, at least a fixed large constant. By Minkowski, the sinc decay and Cauchy–Schwarz over the cells, the group's root mean square contribution is bounded by
$$
 C_L e^{-L\sqrt h}
 +C2^{-h/2}\exp(C_L h^{3/5}+\sqrt h/2)
       (\mathbb E\|f\|_2^2)^{1/2}.                               \tag{L12}
$$
Indeed the expanded input windows overlap at most $O(B)$ times. This bound sums over $h$, including partial groups. It proves mean-square convergence of the sinc integrals of the difference, and bounds the root mean square of each raw slot by $C(1+\sqrt b)$ for the Gaussian launch on $b$ slots. No uniform constant for all unbounded launch ensembles is asserted. For a general deterministic finite-energy bandlimited launch all fixed derivatives are bounded by Fourier Cauchy–Schwarz. This gives a transition law for each such launch. 

## 7. Comparison at an interior cell

Return to time units $t$. Couple the launches with the same $b$ independent time coefficients $g_0,\ldots,g_{b-1}$ of variance $p$. On the line use $\sum g_j k(t-j)$, and on the circle use the translates of
$$
 k_b(t)=\frac{\sin(\pi t)}{b\sin(\pi t/b)}
$$
with removable values for odd $b$. These translates are an orthonormal basis of the $b$ in-band modes on the length-$b$ circle. Similarly use the same independent Brownian time coefficients for the two drivers on these slots, with independent extra coefficients at the remaining integers on the line. This realizes the prescribed noise on both domains. The launch norms coincide exactly. Throughout §7 the comparison is on the unconditioned Gaussian experiment.

Let a cell recede from both record ends. At any fixed patch size around this cell the launch maps and the noise maps approach one another in Hilbert–Schmidt norm into $H^1$ on the patch. For bounded offsets the kernels and their first derivatives converge uniformly. For the other offsets use $C/(1+\operatorname{dist})$ for both the kernels and their derivatives, with distance to the nearest periodic copy for $k_b$. This follows by differentiating the formula on $[-b/2,b/2]$. For a fixed offset cutoff $s$, the sum of the squares beyond $s$ is $O(1/s)$, and eventually all offsets within $s$ of the cell are common. Slots outside the record cannot give a close periodic copy in this interior comparison. First fix $s$, then send $b$ and the cell depth to infinity, then send $s$ to infinity.

Make two auxiliary experiments of **the same fixed circumference** $B$ by localizing these two data sets. The cutoff is common. The just-proved convergence implies convergence of the initial difference and the stochastic convolution difference in mean-square $C_z H^1$ for the latter and mean-square $H^1$ for the former, by unitarity and the martingale maximal inequality. On this fixed circle, local Lipschitz continuity up to $H^1$ exits and the uniform fixed-volume mass and Hamiltonian estimates give convergence of the nonlinear difference in probability in $C_z H^1$. The mass moments (L4) upgrade the output $L^2$ difference to convergence in mean square. Now remove the auxiliary experiments by §6. Since $B$ can be chosen arbitrarily large before taking the interior limit, this proves
$$
 \mathbb E\|U^f(1)-U_b(1)\|_{L^2(I_i)}^2\longrightarrow0
 \quad\text{if }\min(i,b-1-i)\longrightarrow\infty .              \tag{L13}
$$
The estimate holds along every such sequence of cells. Using (L9) directly to amplify the small but nonzero discrepancy of sinc noises on a growing volume would not prove (L13).

## 8. A decoder using only the available samples

Take a real even $C^\infty$ multiplier $h$ with $0\le h\le 1$, equal to one except within a fraction $\delta$ of the band edges inside the band and supported strictly inside $(-\pi,\pi)$. Let $h_l$ be samples of its inverse Fourier transform, so $(h_l)$ decreases faster than any power. First multiply the observed vectors in both experiments by the gain $a_0$ of (C3). Use the digital filter $(h_l)$ on the **available** $b$ slots with zero extension on the line, and circular convolution by its periodization on the circle. These operations contract Euclidean norms.

For the untruncated line output the full discrete convolution of raw samples agrees with the smooth continuous test with multiplier $h$. Indeed the Fourier series of the filter gives the sinc interpolation identity. For the zero-launch field this holds in the spectral representation as $h$ vanishes at the band endpoints. For the difference one can exchange the series with integration in mean square by (L12) and absolute summability. At depth at least $\sqrt b$ the discrepancy caused by omitted slots tends to zero in root mean square by rapid decrease, (L12) and the bound $C(1+\sqrt b)$. On the circle the same filter is exactly the periodization of the continuous test by Fourier series. The two continuous tests agree asymptotically in mean square by trimming to a fixed distance, using (L13) there and the uniform cell estimates in §6 for the remaining tails. Couple the $b$ detector noises identically, with independent extra terms on the line if needed. The wrap and omission errors also tend to zero on this interior. Thus the mean squared discrepancy per slot after filtering and zeroing the outside $\lceil\sqrt b\rceil$ slots at both ends tends to zero.

Let $X$ be the unitary linear reference vector at the output from [the periodic calculation](coding.md), expressed in the time coordinates. The receiver compares to the same vector computed from each candidate launch, with no noise knowledge. If the gain-scaled noisy circle output has squared distance per slot at most $d+o_{\Pr}(1)$ from the true reference, the operations above contract that error. The reference changes by at most $\sqrt{p\delta}+o_{\Pr}(1)$ in norm per square root of duration, by independent Gaussian Fourier coordinates. Zeroing the two margins adds $o_{\Pr}(1)$ by their expected energy. The triangle inequality gives for the processed line observation $Y_{\rm proc}$
$$
 b^{-1/2}\|Y_{\rm proc}-X\|_2\le
 \sqrt d+\sqrt{p\delta}+o_{\Pr}(1).
$$
For the averaged convergence used here, failure of uniform convergence at the stated interior depths would give a sequence of cells contradicting (L13). This applies first for fixed smooth tests, with the tails uniformly bounded as above. All comparisons hold before conditioning on the typical launch shell. Conditioning on this event of probability tending to one preserves them. Choose a fixed small radius slack and then $\delta$ sufficiently small. The volume argument in the coding calculation proves reliable rates arbitrarily close from below to $\log_2(p/d)$ on the line. For even duration use the previous odd duration and ignore one slot. The total launch energy is exactly the time-coefficient energy by orthogonality on the whole line. No out-of-record samples, tapering of the physical propagation, or periodic boundary conditions on the physical channel are used.

## 9. Limits of the conclusion

This establishes the Gaussian-code lower bound within the indicated defocusing, band-noise, finite-distance model. For comparison, [Klaus](https://arxiv.org/abs/2609.29147) treats deterministic defocusing cubic NLS in a modulation space using localized conservation laws and forward Weyl ratios. The estimates above use stochastic localized polynomial energies of a low pass, an increasing order of the NLS conservation hierarchy and comparison of nested copies with exactly shared forcing. The periodic code uses the same noise in a linear reference and the nonlinear evolution for the analysis only. These are internal arguments awaiting specialist review.

In a converse, a duration-$b$ mean budget allows launches with amplitude of order $\sqrt b$ at one time. Then the uniform Gaussian-data estimates used in (L5) need not hold. For instance the admissible launch $\sqrt{bP}\,k(t)$ has sixth-power integral of order $b^3$ over a fixed neighborhood of zero. In a circle of comparable size this defeats the starting bound for §3. This excludes using that estimate on circles of comparable size. In (U2) the auxiliary circumference instead grows exponentially in launch energy. The ensuing flux estimate (U3) returns to physical observation intervals.
