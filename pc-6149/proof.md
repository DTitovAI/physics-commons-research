# No macroscopic or mesoscopic holes in hard-wall Riesz jellium at zero temperature

Denis Titov · PC-6149 · proposed proof

## 1. Result and normalization

Let $\omega$ be a smooth bounded domain of volume one in $\mathbb R^d$, $d\ge1$. We use domain in the usual sense of a connected open set. Write $L=N^{1/d}$ and $\Omega=L\omega$. Let $\mu=\sum_{i=1}^N\delta_{x_i}$ on $\overline\Omega$, $b=1_\Omega\,dx$ and $\nu=\mu-b$. For $-2<s<d$ minimize
$$
 \sum_{i<j}g_s(x_i-x_j)-\int(g_s*b)\,d\mu+\tfrac12\int(g_s*b)\,db
$$
where $g_s$ is $|x|^{-s}$ for $s>0$, $-\log|x|$ for $s=0$ and $-|x|^{-s}$ for $s<0$. Such minimizers exist by compactness and lower semicontinuity. For the singular kernels they have distinct points.

**Theorem.** There is a constant $C=C(d,s,\omega)$ such that every ball of radius $C$ contained in $\Omega$ contains a particle of every minimizer. In particular one can take $D=C$ in [PC-6149](https://openrsi.foundation/openrsi-physics/commons/p/PC-006149/). Dilation by $\rho^{1/d}$ reduces the density $\rho$ problem to this one, as it multiplies the energy by a positive factor or adds a configuration-independent constant.

The covering question occurs in [Lewin, p. 31](https://arxiv.org/pdf/2202.09240#page=31). The Coulomb case is included for convenience. [Peilen and Serfaty](https://arxiv.org/abs/2511.18623) study local laws in the super-Coulombic regime with a confining potential. The positive scale construction in [PC-9466, §2](https://github.com/DTitovAI/physics-commons-research/blob/1a91718220d240961b76b5479d22cfa19d9a9c15/pc-9466-free-locations/proof.md) and earlier [PC-4057](https://github.com/OpenRSI-Foundation/physics-commons/issues/4419) concerned thermodynamic limits. We change to compact convolution kernels and a maximum over local balls. The uniform covering conclusion needs control of exceptional locations, which spatial averaging by itself does not give. Here the only equilibrium measure used is the actual background in a hard container. The proof covers the sub-Coulombic side as well. It does not establish crystallization.

Put $2a=d-s$, so $0<a<d/2+1$. We work at the critical normalization for which a local mean-square energy per volume has the same units as squared discrepancy times radius to the $2a$. The main difficulty is that constancy of the potential on a limiting half-space can leave a boundary mode. We estimate the jump of an order-zero quantity by summing increments over successively larger scales of the **finite** system.

Use $f_t(x)=t^{-d}f(x/t)$ and Fourier symbol $i\xi$ for the gradient. Constants denoted by $C$ may change. Fix a nonnegative radial smooth probability density $p$, supported in a unit ball, positive near zero. Set $K=p*p$. Up to multiplication by a positive number and addition of a constant, our kernel is
$$
 \int_0^\infty t^{2a}\big[K_t(x)-1_{t\ge1}K_t(0)\big]\,dt/t .
 \tag{1}
$$
Indeed, subtraction at infinity converges by evenness and $2a<d+2$. Scaling gives the assertion for $s>0$, for $s=0$ by the logarithmic change of cutoff, and for $s<0$ by subtracting at all scales and using $K(0)>K(x)$ for $x\ne0$. The Fourier multiplier off zero is $c_a|\xi|^{-2a}$ with $c_a=\int_0^\infty t^{2a}|\widehat p(te_1)|^2dt/t>0$.

Write $V=\int_1^\infty t^{2a}K_t*\nu\,dt/t$, $J=\int_0^1t^{2a}K_t\,dt/t$. Thus $J\ge0$ is integrable and compactly supported. Neutrality makes $V$ converge locally. We use two elementary bounds.

1. The global estimate is
$$
 \int_1^\infty t^{2a}\|p_t*\nu\|_2^2\,dt/t\le C L^d. \tag{2}
$$
In twice the energy for (1), the large-scale part is exactly this integral, the diagonal subtraction being canceled by the constant in (1) since the signed off-diagonal mass is $-N$. The short part is bounded below by $-2N\|J\|_1$. For an upper bound, partition into volume-one cells of uniformly bounded diameter and choose independent uniform points, one per cell. The expectation for the original kernel is minus half the sum of the within-cell background integrals, of absolute value at most $CN$. To obtain the partition for large $L$, take a maximal unit-separated net in the closure. Voronoi cells have bounded diameter and volumes bounded below by smoothness. Joining centers within distance three gives a connected graph of bounded degree. Walk a spanning tree in both directions, splitting the cell of each vertex into equal volumes among its visits. In walk order split the resulting list into unit volumes, cutting pieces measurably as necessary. Only boundedly many consecutive visits are needed per unit. Bounded $L$ is immediate.
2. Moving just particle $x$ to $y\in\Omega$ gives, for almost every $y$,
$$
 V(x)-V(y)\le C+(J*\mu)(y)+C F(|x-y|), \tag{3}
$$
where $F(u)=1$ for $s>0$, $\log(2+u)$ for $s=0$, and $u^\sigma$ with $\sigma=-s$ for $s<0$. Indeed discard the nonnegative short interactions with the other particles at $x$, bound the short background and retain the removed long self term $\int_1^\infty t^{2a}(K_t(0)-K_t(x-y))\,dt/t$. Splitting at $\max(1,|x-y|)$ gives (3). Comparisons below integrate (3) through couplings with absolutely continuous second marginal.

## 2. A bad ball and estimates available on all larger balls

Define
$$
 E(z,r)^2=r^{-d}\int_1^r t^{2a}\int_{B(z,r)}|p_t*\nu|^2\,dx\,dt/t,\qquad E(r)=\sup_z E(z,r).
$$
If arbitrarily large empty interior balls exist, at half their radii the quantity $E(r)/r^a$ is bounded below uniformly, by integrating over a fixed fraction of the radii and the inner half ball. Pass to a sequence and choose $\epsilon\downarrow0$ so slowly that the last radius $h$ with $E(h)\ge\epsilon h^a$ has $\epsilon h^a\to\infty$. This radius exists by continuity and (2). Set
$$
 M=\max_{r\ge h}E(r)=E(z_*,R),\qquad
 \delta_r=M r^{-a}.
$$
The maximum exists by (2) and compact support for bounded radii. Then $M\to\infty$, $\delta_R\le\epsilon$, $R/L\le C M^{-2/d}$, $R\to\infty$. The center is within $2R$ of the closure. Below $r\ge R$ and $z$ is arbitrary. In rescaled coordinates put
$$
 \eta=\nu(z+r\,\cdot)/\delta_r,\qquad
 U=V(z+r\,\cdot)/(M r^a),\qquad D_r=(\Omega-z)/r .
$$
A rescaled measure here has the density convention, i.e. includes $r^{-d}$ in its action. Denote rescaled $\mu,b$ by $m,b_r$, so $m=b_r+\delta_r\eta$. For $u\ge1/r$,
$$
 U=\int_{1/r}^\infty u^{2a}K_u*\eta\,du/u,\qquad
 \int_{1/r}^A u^{2a}\|p_u*\eta\|_{L^2(B_A)}^2\,du/u\le A^d\quad(A\ge1)
 \tag{4}
$$
for any ball of radius $A$. This estimate also works with rapidly decaying weights by summing over unit balls when $u\le1$.

### Local smoothing estimates

Use $\|\cdot\|_{\rm loc}$ for the supremum of $L^2$ norms on unit balls. For dyadic lengths $l$, let $\Delta_l$ be smooth annular Fourier projections at frequency $1/l$ forming a partition away from zero. Cutoffs on slightly enlarged annuli are interchangeable in estimates. We use the following consequences of (4), uniformly as $r\to\infty$.

* A smooth compact test of $\eta$ on a fixed ball is bounded by a fixed finite number of its derivatives. The rescaled mass of $m$ there is bounded. For $l\ge1$, $\|\Delta_l\eta\|_\infty\le C l^{-a}$. For $l<1$ it is bounded by $C l^{-B}$ with a fixed sufficiently large $B$.
* For any fixed smooth compact kernel $q$, including signed ones, one has
$$
 \sum_{1/r\le l\le 1} l^{2a}\|q_l*\eta\|_{L^2(B_1)}^2\le C_q,\qquad
 \|q_l*\eta\|_{\rm loc}\le C_q l^{-a}\quad(1/r\le l\le1).
 \tag{5}
$$
The sum is for dyadic lengths. The estimate also holds with each length replaced by a comparable length in the range, with uniformly smooth kernels of bounded support. For $l\ge1$ one has $\|q_l*\eta\|_\infty\le C_q l^{-a}$, also for a bounded family of Schwartz kernels.
* For smooth compact $\chi$ the following commutator estimate holds for $1/r\le u\le1$,
$$
 \|p_u*(\chi\eta)-\chi(p_u*\eta)\|_{L^2}\le C_\chi u^{1-a}. \tag{6}
$$

Here are details to account for the unsmoothed particles in these statements. At a dyadic $l\ge C_0/r$ recover $\Delta_l\eta$ by applying a uniformly Schwartz convolution at length $l$ to $p_v*\eta$ for any $v\in[c l,2c l]$. Take $c$ small so $\widehat p$ is bounded away from zero there on the rescaled annulus, and $C_0$ large. Average in $dv/v$. For $l\le1$, Young's inequality with a polynomial weight gives
$$
 \sum_{C_0/r\le l\le1} l^{2a}\|\Delta_l\eta\|_{L^2(B_1)}^2\le C.
$$
Indeed the weighted right side uses (4) in each translated unit ball with summable weights. For $l\ge1$ use Cauchy-Schwarz on balls of radius $l$ in the same representation and (4), giving the claimed supremum. Unit-scale low passes are also bounded by this division argument, now on a frequency ball.

For the remaining frequencies choose $v\in[1/r,2/r]$ locally with $L^2$ norm of $p_v*\eta$ at most $Cr^a$ on a ball of radius three, by (4). Since $p$ is positive near zero and $\delta_r^{-1}\le r^a$, convolution of $|\eta|$ by a normalized ball at length $1/r$ has local $L^2$ norm at most $Cr^a$ (cover the ball by a fixed number of smaller translates). Thus for $l<C_0/r$ the local $L^2$ bound for $\Delta_l\eta$ is $C r^a(1+(rl)^{-d})$ by convolution and summable tails. Annular convolution upgrades all the small-length estimates to a polynomial supremum bound. These bounds against rapidly decreasing Fourier tails give the smooth-test assertion, including its finite seminorm version, hence the mass bound by positivity.

To see (5) decompose into a unit low pass and the remaining annuli. An annulus at $l'$ in $q_l*$ costs a factor $C_k\min(1,(l'/l)^k)$ in local $L^2$ by inserting a wider annular cutoff, for any $k$. The estimates hold with summable weights on translated balls since the convolving kernels have the same bounds on weighted $L^1$ norms. Multiplication by $l^a$ gives summable ratios on both sides of $l'=l$ for $k>a+d$, including the above polynomial bound below $C_0/r$. Discrete convolution proves (5). The large-length assertion follows by applying the unit smooth-test bound with $r$ replaced by $lr$ and translating the center. For (6) the rescaled integration kernel is $p(y)(\chi(x-uy)-\chi(x))/u$. It has uniform smooth bounds in $y$ and bounded support. The same annular estimates hold pointwise by a common integrable majorant for each composed kernel, by integration by parts in $y$. Restricting to the fixed enlarged support and multiplying back by $u$ proves (6).

## 3. Local redistribution

In this section $z$ is within $3r$ of the closure and $r/L$ is smaller than a fixed geometric constant. In the one-dimensional Coulomb case skip to the last paragraph of §7. A fixed ball about the origin, say of radius 10 in scaled variables, contains a ball of fixed positive radius inside $D_r$, by the smooth boundary charts. Choose a smooth probability density $\phi$ on the latter ball with uniformly bounded derivatives. Choose $0\le\chi\le1$ smooth, one on the ball of radius 12 and zero outside radius 16. In dimension one use a monotone taper on each side. Put $e=\int\chi\,d\eta$, which is bounded. The measures
$$
 \chi m,\qquad \beta=\chi b_r+\delta_r e\phi\,dx
$$
have the same mass and $\beta$ is nonnegative for large indices. We also use $\beta\pm\tau\psi\,dx$, where $\int\psi=0$, $|\psi|\le1$ and $\psi$ is supported in $B_{10}\cap D_r$. Take $\tau\le1/4$. All target densities are bounded. The integrated contribution of $1+J*\mu$ to (3), per $r^d$ in physical units, is bounded by the local mass estimate and $\|J\|_1$.

We claim there is a coupling for the unperturbed target in which the integral of $F$ of **physical** distance is $o(M^2)$ with the scaled measures. For the perturbed target we will use the trivial bound $C F(32r)$ except when $s<0$ and $\sigma>a$. This exception requires $d=1$, $1<\sigma<2$, $a=(1+\sigma)/2$. Equality $\sigma=a$ would require $d=\sigma=1$, the one-dimensional Coulomb case. It is treated separately at the end. Write
$$
 H=M^{1/a},\qquad u_0=H/r=\delta_r^{1/a}.
$$
Thus $H\to\infty$ and $u_0\to0$ uniformly.

**Transport for $\sigma<a$ and for the logarithm.** For a positive power $\sigma<a$, the average cost is $O(H^\sigma)$. The logarithm is bounded by a constant plus any fixed positive power less than $a$, so this suffices. Here is a smooth multiscale coupling argument. Take tensor products of cardinal B-splines of a fixed sufficiently large degree, on grids of step $l$ from 1 down to a dyadic length comparable to $u_0$. They form nonnegative partitions of unity. Their refinement expresses each parent as a nonnegative combination of children, with coefficients summing to one over parents for each child. This follows by convolving the two-half subdivision of $1_{[0,1]}$ repeatedly and taking products. All supports have diameter $O(l)$. Finite smoothness suffices in (5), as only finitely many derivatives were needed.

At each level the sum of absolute mass differences on these weights is at most $C\delta_r l^{-a}$. For the $\chi\eta$ term this follows from (5) with the factor $\chi$ inside convolution as in (6), including spatial derivatives of the convolved spline through order $d+1$ multiplied by the corresponding powers of $l$. Local Sobolev evaluation on grid cells bounds the sum of $l^d$ times the absolute sampled values by these norms on the enlarged fixed ball. The $\phi$ term costs $O(\delta_r)$. Split both measures with the finest weights, match equal mass there, then distribute residuals to the parents with the refinement coefficients, matching again. The residual at any node has the signed mass difference for that node. Sum all last residuals across the top scale. This gives the cost bound
$$
 C H^\sigma+C\sum_{u_0\lesssim l\le1}(rl)^\sigma\delta_r l^{-a}\le C' H^\sigma.
$$
For $s>0$ no transport bound is needed.


**One-dimensional transport for $\sigma>a$.** Write $D' =m-b_r$ for a primitive on $(-20,20)$. There is a choice of additive constant with
$$
 \|D\|_{L^2(-18,18)}\le C u_0 .
$$
Indeed smooth the primitive at a dyadic scale $l_0\asymp u_0$ with a compactly supported smooth probability bump of radius one in its own units. Removing the smoothing costs $O(l_0)$ in $L^2$, since the pointwise error is bounded by the total positive mass of $m+b_r$ in an $l_0$ neighborhood and (5) gives a bounded local $L^2$ norm for its normalized average. Increasing the smoothing dyadically from $l$ to $2l$ costs $C\delta_r l^{1-a}$ by (5) applied to the compact primitive of the difference of bumps. This sums to $O(u_0)$ since $a>1$. At unit scale use the derivative estimate and subtract a constant. If an endpoint of $D_r$ occurs in $[-16,16]$, choose $D=0$ outside on that side instead, at comparable cost by the available exterior interval. There is at most one such endpoint.

Let $B$ be the primitive from $-\infty$ of $\chi m-\beta$. It vanishes beyond the support interval and
$$
 \int_{\{\chi b_r>0\}} |B|^\sigma\chi^{1-\sigma}\,dx \le C u_0^\sigma .
$$
On the plateau use integration by parts against $D$ and $|\delta_r e|\le C\delta_r$. On each taper integrate from its outer end, giving $|B(x)|\le\chi(x)|D(x)|+\int_{\text{outer end to }x}|\chi'||D|$ with unoriented integral. Jensen with total weight $\chi(x)$ and integration prove the bound. For a perturbed target add $C\tau^\sigma$ since the new primitive term stays on the plateau in the interval $D_r$.

For clarity, between the target density $b_0$ and the particle measure use the linear interpolation of measures in a parameter $v\in[0,1]$. The increasing quantile coupling has speed in absolute value $|B|/((1-v)b_0)$ at continuous-density points, and zero inside atomic quantile intervals, with $B$ modified for the perturbation. This follows by differentiating the cumulative distribution between successive atoms. For almost every mass label the quantile is locally absolutely continuous for $v<1$ by the positive background on the open support interval, with only finitely many crossings of the linearly moving endpoints of the atomic intervals. The limit at one gives the atomic quantile almost everywhere. Jensen and change of mass variable bound the integrated $\sigma$-power displacement by $\int_0^1(1-v)^{1-\sigma}dv$ times $\int |B|^\sigma b_0^{1-\sigma}dx$. The integral in $v$ converges, and $b_0\ge\chi/2$ on the interior support. Thus physical cost is $O(H^\sigma+(r\tau)^\sigma)$, with zero perturbation allowed. This proves the claims because $\sigma<2a$.

## 4. Small interior potential and persistence of the discrepancy

The part $U_<$ of (4) from $1/r$ to 1 is bounded in local $L^2$ by Cauchy-Schwarz and $\int_0^1 u^{2a}du/u<\infty$. In addition
$$
 \langle\chi\eta,U_<\rangle =
 \int_{1/r}^1 u^{2a}\int\chi|p_u*\eta|^2\,dx\,du/u+O(1).
 \tag{7}
$$
The error from lengths below $v\le1$ is at most $Cv$ by (4),(6) and Cauchy-Schwarz. For the part $U_>$ above 1 subtract its Taylor polynomial $P$ at the origin of fixed degree $k>\max(a,2)$. Its remainder has bounded derivatives of every fixed order on fixed balls, since derivatives of order $j$ of $K_u*\eta$ cost $C_j u^{-a-j}$ by §2. Integrate the remainder using $k+1>a$. We may disregard the constant term of $P$ in all zero-mass pairings. Denote the norm of the other coefficients by $A$.

The two signs of the perturbed comparison in (3) now give
$$
 \delta_r\langle\chi\eta-e\phi,U\rangle
   +\tau|\langle\psi,U\rangle|
 \le C\,\frac{1+\text{transport cost}}{M r^a}.
 \tag{8}
$$
The first pairing without its prefactor is bounded in absolute value by $C(1+A)$ from (4),(7) and the smooth-test estimates. First take $\tau=1/4$ for the bounded, logarithmic and $\sigma<a$ cases. In the exceptional one-dimensional case take $\tau=\delta_r^\lambda/4$ with $1/a<\lambda<1$. Then for some fixed $\gamma>0$,
$$
 |\langle\psi,U\rangle|\le C\delta_r^\gamma(1+A).
 \tag{9}
$$
In fact $1/(Mr^a)=\delta_r/M^2$, and the crude cost $r^\sigma$ contributes $M^{\sigma/a-2}\delta_r^{1-\sigma/a}$ when $\sigma<a$. For $\sigma>a$ the perturbed cost after dividing by $\tau$ contributes at most a constant times
$M^{\sigma/a-2}(\delta_r^{1-\lambda}+\delta_r^{1-\sigma/a+\lambda(\sigma-1)})$.
Both exponents of $\delta_r$ are positive. The logarithm may again be majorized by a smaller power than $a$.

Testing (9) on the interior ball of §3 bounds $A$ by $C+C\delta_r^\gamma(1+A)$ since on polynomials modulo constants the supremum over bounded zero-integral tests on any such ball is a norm, uniformly by compactness of its possible centers. Thus $A\le C$. For the **full** potential
$$
 W=U+\int_0^{1/r}u^{2a}K_u*\eta\,du/u
$$
the same smallness estimate holds, without $1+A$, by the local mass bound and $r^{-2a}/\delta_r=\delta_r/M^2$. In particular for any fixed size of test support, by applying the argument at a fixed larger multiple of $r$,
$$
 |\langle W,\psi\rangle|\le C\delta_r^\gamma\|\psi\|_\infty
 \quad(\operatorname{supp}\psi\subset B_{10}\cap D_r,\ \int\psi=0).
 \tag{10}
$$
Only small $r/L$ and proximity to the domain as specified in §3 are needed. Off frequency zero $\widehat W=c_a|\xi|^{-2a}\widehat\eta$. Pairing with compact smooth tests of vanishing moments through $k$ may be computed by summing annuli. For example (1) paired with such a test gives the multiplier integral by Fubini on finite scales followed by absolute convergence at zero ($k+1>2a-d$) and rapid decay at infinity. Here $k$ may be increased at will. In the notation for annuli, use a real even partition and a second cutoff identically one on each annular support, so that frequency localization can be inserted on both sides of any such pairing.

Take $r=R$, $z=z_*$. Extract a distributional limit $\eta_*$ by the uniform smooth-test bounds, which also ensure convergence on Schwartz tests. **It is nonzero.** Otherwise take $\tau=0$ in the unperturbed comparison (8) without the $\psi$ term. The right side is $o(\delta_R)$ by §3. The pairing with $e\phi$ tends to zero after subtracting $P(0)$, since $e\to0$. The $U_>$ term paired with $\chi\eta$ tends to zero by smooth compactness modulo its constant. For $U_<$ the scales in $[v,1]$ give a vanishing contribution for every fixed $v>0$, by smooth convergence of the convolutions. In (7) the remaining error is at most $Cv$. This forces the energy integral on the unit ball to tend to zero by first taking the sequence limit and then $v\downarrow0$. It equals one by the choice of $R$. This proves persistence.

## 5. One-sided filters and a cutoff estimate

For clarity the following construction takes place in the rescaled whole space, with last coordinate pointing inward at a boundary point. Set
$$
 Q_\pm(\xi)=|\xi'|\pm i\xi_d,\qquad Q_+Q_-=|\xi|^2 .
$$
Use principal powers and in $d=1$ omit the tangential term. On annuli define
$$
 w=Q_+^{-a}\eta=c_a^{-1}Q_-^a W
 \tag{11}
$$
in multiplier notation. We only pair $w$ with smooth mean-zero tests, summing annuli. For $l\ge1$ its annular pieces are uniformly bounded, by §2 and the kernel bounds below. Their derivatives cost $O(l^{-1})$. At $l\le1$ the bounds are polynomial in $1/l$ and smooth tests give arbitrary additional powers by annular localization. The same construction applies to distributional limits of $\eta$. These pairings pass to such limits. Indeed a fixed annular piece of $\eta$ converges locally smoothly and is globally bounded, and the extra multiplier on the enlarged annulus has integrable kernel. The extreme scales are uniformly summable on each mean-zero smooth test. More explicitly, at lengths above one subtract the value at the origin from each piece before summing. The derivative bound gives local convergence, and the small lengths sum distributionally by annular cancellation. This fixes a representative up to one constant.

Here is the quantitative localization used on either side. If $f$ is a fixed smooth compact mean-zero test supported in $x_d>1/2$, set $h_+=Q_+^a f$. If it is supported in $x_d<-1/2$, set $h_-=Q_-^{-a} f$. These are the **transposed** tests for (11). They are smooth, supported respectively above $1/2$ and below $-1/2$. Indeed the negative power is the integral of $t^{a-1}e^{-tQ_-}/\Gamma(a)$ for $t>0$. The semigroup translates to the negative side and applies tangential Poisson convolution. The positive power follows by applying an integer power of $Q_+$ to a negative power with the same sign, or by Taylor-subtracted semigroup integration. To avoid singular negative powers at zero, for noninteger $a$ use $Q_+^{\lceil a\rceil}$ times $Q_+^{-(\lceil a\rceil-a)}$. The latter order is less than one. For $Q_-^{-a}$ on $f$, insert $e^{-\varepsilon t}$ and pass to the limit by $|\widehat f(\xi)|=O(|\xi|)$ and $a<d+1$. For the positive power the same damping argument applies before taking the integer factor. Fourier inversion gives smoothness.

For $T\ge4$ choose smooth cutoffs equal to one in $B_T$, zero outside $B_{2T}$ by dilation of a fixed cutoff. Truncate $h_-$ by this cutoff. Truncate $h_+$ and correct all its moments through $k$ to zero by smooth functions in a ball of radius $T/4$ centered at $T e_d$. Denote the resulting tests by $h_{\pm,T}$. They have uniformly bounded supremum norms and bounded derivatives of any fixed order. We claim
$$
 \begin{split}
 \langle w,f\rangle &=c_a^{-1}\langle W,h_{+,T}\rangle + O(T^{-\kappa})\quad\text{on the positive side},\\
 \langle w,f\rangle &=\langle\eta,h_{-,T}\rangle + O(T^{-\kappa})\quad\text{on the negative side}
 \end{split} \tag{12}
$$
for a fixed $\kappa>0$, uniformly in the systems and $r\ge R$.


**Proof of (12).** We give details since simply bounding a potential by a power at infinity can lose tangential integrability here. Write $b'=a$ or $-a$ for the order, $h$ for the corresponding uncut test, and $h_j=\Delta_j h$ at dyadic length $j$. The normalized annular multiplier $Q_\pm^{b'}$ cut off at unit frequency has an inverse transform integrable with weight $(1+|x|)^\theta$ for any $0<\theta<1$. The same is true with further uniformly smooth annular factors. Away from $\xi'=0$ this is ordinary integration by parts. Near that axis $|\xi_d|$ stays away from zero. Subtract the value at $\xi'=0$ times a smooth cutoff. On $|\xi'|\asymp 2^{-m}$ the remainder, after tangential rescaling, has every fixed derivative $O(2^{-m})$, also in $\xi_d$. Integration by parts on these pieces costs at most $C2^{-m(1-\theta)}$ in weighted $L^1$. In dimension one the annular symbol is smooth.

Consequently $h_j$ has $L^1$ bound with weight $(1+|x|/j)^\theta$ of
$$
 A_j=C j^{-b'-1}\ (j\ge1),\qquad A_j=C_P j^P\ (j<1)
$$
for arbitrarily large fixed $P$. This uses $\widehat f(0)=0$ on the large scales and rapid decay on the small ones. The same bounds hold for any fixed number of scaled derivatives $j\partial$ and for annular inverse derivatives, i.e. $h_j$ can be written as sums of $(j\partial)^\alpha$ of functions with these bounds for any fixed total order. Supremum bounds cost an extra $j^{-d}$. The sum defining $h$ converges locally smoothly since $d+b'+1>0$.

Let $\zeta_T$ denote the cutoff. For $|\xi|\le C/T$,
$$
 |\partial^\alpha\widehat{\zeta_T h}(\xi)|\le C_\alpha T^{|\alpha|-b'-1}.
$$
This follows by convolving the Fourier bound $C|\xi|^{b'+1}$ with derivatives of the dilated Schwartz kernel, since $b'+1>-d$. Thus moment corrections can be made using $T^{-d-b'-1}$ times uniformly smooth functions of $x/T$ on the prescribed ball, by inverting the finite polynomial Gram matrix with a positive bump. This proves the claimed boundedness of the tests.

It remains to estimate the annular $L^1$ norms of $h-h_T$ multiplied by $l^{b'}$ for lengths $l\ge1$ and by $l^{-B'}$ for $l<1$ with any sufficiently large fixed $B'$. These weights bound the supremum norms of the corresponding enlarged projections of $W$ or $\eta$, by §2 and the Riesz symbol. For $l\ge T$, the uncut term contributes $O(T^{-1})$ after summation. The cut term has annular $L^1$ norm at most
$$
 C T^{-b'-1}(T/l)^{k+1}\quad(b'=a),\qquad C T^{-b'-1}\quad(b'=-a).
$$
Indeed apply the last Fourier derivative bound on the rescaled annulus and Taylor's formula for the canceled moments in the first case. Both weighted sums are $O(T^{-1})$.

For $l<T$ and $j\le T$, the $L^1$ norm of $\Delta_l[(1-\zeta_T)h_j]$ is at most
$$
 C_K A_j(j/T)^\theta\min((l/j)^K,(j/l)^K).
$$
For $l\le j$ differentiate the product, using the annular inverse derivatives of the projection. For $l\ge j$ move the inverse-derivative representation of $h_j$ onto the cutoff and projection by parts. Every derivative then costs at most $C/l$ and the functions are integrated on $|x|\ge T$. For $j>T$, the uncut piece contributes only where $l\asymp j$. For the cut piece derivatives on $B_{2T}$ give the bound $C_K T^d j^{-d-b'-1}(l/T)^K$. The moment corrections cost $C_K T^{-b'-1}(l/T)^K$. Take $K,P$ larger than $2B'+2|b'|+10$. Summing the ratios for $j\le T$ costs at most a constant times
$$
 T^{-\theta}\left(1+\sum_{1\le j\le T}j^{-1+\theta}\right)
$$
on the dyadic lengths. The remaining terms cost $O(T^{-1})$. This proves (12), with $\kappa=\theta$, using the annular pairing identity of §4 for the positive test. For the negative test ordinary Fourier inversion against the finite measure suffices. All annular products can equivalently be interpreted as convolutions with integrable kernels before passing to the limit.

## 6. Transport of the boundary value from large scales

At any boundary point $z$ use a rotated frame with inward last axis. Fix smooth probability bumps $f^\pm$ supported in small balls about $\pm 2e_d$, of radii $1/4$. Write $w_r$ for (11) at this center and scale, and
$$
 B(r)=\langle w_r,f^+-f^-\rangle .
$$
Dilation gives $w_{2r}=w_r(2\,\cdot)$ modulo constants, because the charge has scaling exponent $a$ and the multiplier has order $-a$. In particular $B(r)-B(2r)$ uses the two same-side tests $f^\pm-(f^\pm)_2$. Both have zero mean. For $r\ge R$ with $r/L$ small, choose
$$
 T=\min(\delta_r^{-\beta},(L/r)^\beta)
$$
for $\beta>0$ sufficiently small. When $T\ge4$ and $CT^2r/L$ is small the boundary in $B_{2T}$ deviates from the tangent plane by less than $1/4$ in the rescaled units. Thus the negative cut test misses $\eta$ altogether. For the positive cut test apply (10) at radius $Tr$. Under this rescaling $\eta_{Tr}=T^a\eta_r(T\,\cdot)$ and $W_{Tr}=T^{-a}W_r(T\,\cdot)$. Its contribution is bounded by $C T^{d+a}\delta_{Tr}^{\gamma}$. Choose $\beta<1/2$ and $\beta(d+a)<\gamma/2$. From (12) we obtain, for some $\lambda_0>0$,
$$
 |B(r)-B(2r)|\le C\big(\delta_r^{\lambda_0}+(r/L)^{\lambda_0}\big).
 \tag{13}
$$
All constants are uniform over the boundary.

To anchor this estimate let $r_f$ be a dyadic multiple of $R$ in $[L M^{-1/d},2L M^{-1/d})$. This is possible for large indices by §2. At that scale (2) gives
$$
 \int_{1/r_f}^\infty u^{2a}\|p_u*\eta_{r_f}\|_2^2\,du/u\le C (L/r_f)^d/M^2\to0 .
$$
Every fixed annulus of $\eta_{r_f}$ consequently goes to zero by the division argument in §2. The uniform high and low frequency tails for (11) imply $B(r_f)\to0$. Summing (13) from $R$ to $r_f$ costs at most $C(\delta_R^{\lambda_0}+(r_f/L)^{\lambda_0})=o(1)$. Hence $B(R)\to0$ even for varying wall centers.

## 7. Elimination of all limiting modes

If the distance from $z_*$ to the boundary divided by $R$ stays bounded along a subsequence, recenter at a closest boundary point and rotate as in §6. Extract a converging subsequence of rotations and bounded scaled translations. The limiting charge is still nonzero, and the limiting domain is the upper half-space. Otherwise the center is deep inside and the limiting domain is all space, by the support observation in §2.

In the half-space case (12) applies to any fixed compact smooth mean-zero test strictly on either side, with its own positive clearance in place of $1/2$ and sufficiently large $T$. Hold $T$ fixed, use (10) on the positive side and support on the negative side, then let $T\to\infty$. The limit $w_*$ is constant on each open side, with the same constant by $B(R)\to0$. In all space translate the last-coordinate origin below any fixed mean-zero test and use the positive-side proof alone. A fixed translated origin at distance $O(R)$ from $z_*$ poses no problem since the balls are eventually interior.

We verify that no distribution on the dividing plane can be left over. At $l\le1$ the limiting annular pieces of $w_*$ have uniformly bounded local $L^2$ norm by the annular square estimate in §2 and the integrable annular kernels of §5, since multiplication by $Q_+^{-a}$ costs $C l^a$. For the individual bounds here one only needs the kernel $L^1$ norms, by Minkowski and the supremum over unit-ball centers. For a compact test supported in a strip of width $v$ about the plane, of the form $\varphi(x)\zeta(x_d/v)$ with fixed smooth factors, the pieces $v\le l\le1$ pair to $O(v^{1/2}(1+|\log v|))$ in total. For $l<v$, transfer two scaled derivatives to the test by annular inverse differentiation, gaining $(l/v)^2$ on the bound $C v^{1/2}$. The low frequencies $l>1$ after subtraction at the origin sum locally smoothly by the derivative bounds in §5. Hence the strip pairing tends to zero. Taking $\zeta=1$ near zero excludes a residual distribution supported on the plane.

Finally the annular pieces of $\eta_*$ are obtained from those of $w_*$ by the inverse annular multiplier, with enlarged cutoffs. This identity passes from the finite systems by local convergence and integrable tails as in §5, so needs no multiplication of a general distribution by a nonsmooth symbol. Constancy gives zero on every annulus. Indeed the product of the two localized inverse symbols gives the smooth annular cutoff exactly, with all kernels in $L^1$. A tempered distribution supported in frequency at zero is a polynomial in space. The smooth-test estimate at length $l\ge1$ from §2 gives $O(l^{-a})$ for its normalized averages at all centers, forcing that polynomial to vanish. This contradicts §4.

For completeness the equality case set aside in §3, $d=1,s=-1$, is outside the requested range. Translate the interval to $[0,N]$ and order the points. The variable part of its energy is $\sum_{i=1}^N (x_i-(i-1/2))^2$ up to a constant, by expanding the background integral. Thus even this case has the asserted covering property. This ends the proof.

