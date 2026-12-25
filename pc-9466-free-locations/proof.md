# Neutral jellium with free particle locations and a sharp background

[PC-9466](https://openrsi.foundation/openrsi-physics/commons/p/PC-009466/)

## 1. Statement and comparison

Normalize the reference domain $\omega$ to volume one. Take $D=L\omega$ with $L^d=V=N$ integral, background $\lambda=1_D dx$, and $N$ points anywhere in $\mathbb R^d$, with the pair, cross and background energy of Section 2. Let $d\ge1$ and
$$
 -2<s<\max(0,d-2).
$$
For every fixed bounded domain with smooth or piecewise smooth boundary as in the question, the proposed theorem is
$$
 \lim_{N\to\infty}\frac1N\min_{(\mathbb R^d)^N}H
 =\lim_{N\to\infty}\frac1N\inf_{D^N}H
 =\inf_{P:\,\rho=1}e(P)\in\mathbb R .
$$
In particular the value is independent of shape. With $\alpha=d-s$, every sequence within $o(N)$ of the free minimum has
$$
 \#\{i:x_i\notin D\}=o\!\left(L^{d-1+1/(1+\alpha)}\right).
$$
We count even points on the boundary as exterior. As usual a domain is connected, hence an interval in one dimension. This matters. Section 7 gives a counterexample for a broader reading allowing separate intervals. The proof includes the known one-dimensional $s=-1$ case. Piecewise smoothness is used through the tubular volume bound for a fixed compact boundary covered by finitely many smooth pieces with edges. Translating the domain is immaterial.

[Lewin, Lieb and Seiringer, equations (27)–(28) and the discussion following them](https://arxiv.org/abs/1905.09138) discuss the unrestricted problem and conjecture existence more broadly. We do not consider $s=-2$. See also [Lewin, Theorems 23, 24 and 40](https://arxiv.org/abs/2202.09240), and [Lauritsen, Theorem 3.1](https://arxiv.org/abs/2103.07975) for prescribed lattice configurations. [Lee and Rose, Example 2.1, Theorems 4.1 and 5.4 and the integrated lower bound](https://arxiv.org/abs/2612.24325) give overlapping results with explicit lattice values. In particular their lower bound for arbitrary locations and matching upper bound in cubes cover intervals for $-2<s<0$, and cubes in dimensions 8 and 24 for $d-4<s<d$ with positive $s$. Their two-dimensional lattice conclusion uses an additional hypothesis. No optimal-lattice statement is required or claimed here.

My [#4419](https://github.com/OpenRSI-Foundation/physics-commons/issues/4419) imposed confinement. Its upper construction is useful but a lower bound with a wall does not bound the free minimum from below. We supply the exterior estimate by testing only a reserved part of the energy, and a separate finite-particle binding argument. The companion PC-4058 changes the count inside the container instead.

## 2. Positive scales and a bulk variational value

Here and in Sections 3–4 we give the common part of the argument for PC-4058 and PC-9466. It develops the confined construction in my [PC-4057 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/4419), including a normalization correction below. We supply the details to make the two extensions independently checkable.

Write $D=L\omega$, $|\omega|=1$, $V=L^d$, $\lambda=\rho 1_D\,dx$, $\nu=\sum_{i=1}^n\delta_{x_i}$ and $q=\nu-\lambda$. The energy $H$ is half the double integral against $q$ with just the individual atomic self terms omitted. Use $r^{-s}$ for $s>0$, $-\log r$ for $s=0$ and $-r^{-s}$ for $s<0$. Here $-2<s<d$, and $n=\rho V$ is required when $s\le0$. All spatial Fourier transforms use $e^{-ik\cdot x}$, with inverse integration measure $d\bar k=dk/(2\pi)^d$.

Use $G_t(x)=\exp(-|x|^2/t^2)$, $\widehat g_t=\sqrt{\widehat G_t}$ and $A_t(q)=\|g_t*q\|_2^2=\iint G_t(x-y)dq(x)dq(y)$. Set $c_s=2/|\Gamma(s/2)|$ except $c_0=1$. For $s<0$ put $J=(0,\infty)$, $K=0$, $b_s=0$. Otherwise put $J=[1,\infty)$ and
$$
 K(x)=c_s\int_0^1G_t(x)t^{-1-s}dt,\qquad
 b_s=\begin{cases}
 -c_s/s & s>0,\\
 \int_0^1 e^{-1/t^2}dt/t+\int_1^\infty(e^{-1/t^2}-1)dt/t &s=0.
 \end{cases}
$$
Then $K\ge0$, $\kappa=\int K<\infty$. With $\alpha=d-s$ define
$$
 \mathcal L(q)=c_s\int_J A_t(q)t^{-1-s}dt=\int m(k)|\widehat q(k)|^2d\bar k,
 \qquad m(k)=c_s\pi^{d/2}\int_J t^{\alpha-1}e^{-t^2|k|^2/4}dt .
$$
The exact splitting is
$$
 2H=\mathcal L(q)+\sum_{i\ne j}K(x_i-x_j)-2\nu(K*\lambda)
        +\lambda(K*\lambda)+b_s n. \tag{1}
$$
Indeed integrate $G_t$ for positive powers, $G_t-1$ for negative powers and $G_t(x)-G_t(e_1)$ for the logarithm, against $c_st^{-1-s}dt$ over all scales. Substitution of $|x|^2/t^2$ gives the stated kernels, integrating by parts for negative powers. For $s\le0$ the constant terms integrate against total signed pair mass $-n$ after omission of the individual diagonals. For $s<0$ the integrated diagonal vanishes. Finite cutoffs followed by convergence give (1) also in the singular cases (infinite for collisions). In particular
$$
 2H\ge\mathcal L(q)+\sum_{i\ne j}K(x_i-x_j)-(2\rho\kappa+|b_s|)n .
$$
Write $\mathcal L_U,m_U$ for the part $t\ge U$, $U\ge1$. At $k\ne0$,
$$
 c |k|^{-\alpha}e^{-U^2|k|^2}\le m_U(k)\le m(k)\le C |k|^{-\alpha}. \tag{2}
$$
Integrate over $[M,2M]$ with $M=\max(U,1/|k|)$ for the first inequality. The constants do not depend on $U$. At infinity $m$ decays exponentially for $s\ge0$ and is proportional to $|k|^{-\alpha}$ otherwise.

Let $P$ be a stationary law of locally finite counting measures $\xi$ on all space with intensity $\rho$ and finite second moments on bounded sets. Multiplicities are allowed. Put $X=\xi-\rho\,dx$. Let $S$ satisfy
$\mathbb E|X(f)|^2=\int|\widehat f|^2dS$ for Schwartz $f$. This is the Bochner–Schwartz theorem for the reduced covariance. In coordinates $(x,y-x)$ the covariance is Lebesgue measure in $x$ times a signed measure of uniformly bounded variation on unit cubes by stationarity and Cauchy–Schwarz. Its positive definiteness follows by testing the variance. The positive spectral measure also has uniformly bounded masses on unit cubes, by modulating a Schwartz function with Fourier modulus at least one on a unit cube and bounding the variance uniformly by the local count moments.

For a unit cube $Q$, write
$$
 A(P)=\int m\,dS=c_s\int_J \mathbb E|(g_t*X)(0)|^2t^{-1-s}dt,\quad
 B(P)=\mathbb E\sum_{x_i\in Q}\sum_{j\ne i}K(x_i-x_j),\quad
 e(P)=\tfrac12[A(P)+B(P)-\rho^2\kappa+b_s\rho]. \tag{3}
$$
Here the points in $B$ are those of $\xi$. Define $e_{<U}$ by retaining $t<U$ in $A$ only. Finite $A$ excludes an atom of $S$ at zero.

When entropy is needed use $H_D(P)=D_{\rm KL}(P_D\Vert\Pi_D)$ relative to unit Poisson and $h(P)=\sup_{r>0}H_{Q_r}(P)/r^d$ for cubes of side $r$. It is the cube limit by superadditivity and tiling. Also $\limsup H_D(P)/V\le h(P)$ for finite $h$: enclose $D$ in a cube of side $CL$, subtract the entropies of all disjoint fixed grid cubes contained in the complement by superadditivity and then send the grid size to infinity after $L$. At fixed grid size the unused volume is $o(V)$.

Both $\inf_P e(P)$ and $\inf_P[e(P)+(h(P)-1)/\beta]$ for fixed $\beta>0$ are finite. For the upper bounds take one independent uniform point in each cube of volume $1/\rho$ and shift the entire grid by a uniform phase. The pair density is bounded by $\rho^2$, the entropy per cell before shifting is finite (condition a Poisson cell to have one point), and restriction and convexity give finite $h$ by the cube limit. Summing conditional cell variances, using also cell Poincaré, gives
$$
 \mathbb E|X(g_t)|^2\le C_\rho\min(\|g_t\|_2^2,\|\nabla g_t\|_2^2)
 \le C_{d,\rho}\min(1,t^{-2}).
$$
**Normalization correction to Section 3 of #4419.** For this convolution square root the squared norms are $G_t(0)=1$ and $-\Delta G_t(0)=2d/t^2$. The powers $t^d,t^{d-2}$ given there for these norms do not apply. With the corrected bound the large-scale integral converges for $s>-2$, and the integral down to zero is needed only for $s<0$. Positivity in (3) gives the lower bounds.

## 3. A lower bound retaining the energy at the largest scales

Suppose finite configurations, possibly random, satisfy
$$
 \mathbb E n/V\longrightarrow\rho,\qquad
 \mathbb E\nu(D^c)=o(V),\qquad \mathbb E\mathcal L(q)=O(V).
$$
One can use the closed container here if desired. View $\nu$ from an independent uniform point of $D$. Its mean measure in these coordinates is bounded above by $(\mathbb E n/V)dx$, even for particles outside. For fixed $r$,
$$
 \mathbb E\int_{\mathbb R^d}\nu(B_r(x))^2 dx\le C_r V . \tag{4}
$$
Indeed $g_t$ has a uniform positive lower bound on that ball about the origin for $1\le t\le2$, and $\|g_t*\nu\|_2^2\le2A_t(q)+2\rho^2 V\|g_t\|_1^2$. Integrate over this range of $t$. The expected number of particles at bounded distance from the boundary is $o(V)$ by integrating unit-ball counts over a thickened strip of volume $o(V)$ and applying (4) with Cauchy–Schwarz.

Local tightness for vague convergence gives a subsequential law $P$, stationary since translating the observer region a fixed distance changes a vanishing fraction of its volume. Second moments pass as bounds and ensure uniform integrability of first moments. Each interior particle farther from the boundary than the support radius of a compact test contributes the entire test integral to the spatial integral. The strip estimate and exterior hypothesis therefore give intensity exactly $\rho$.

On this subsequence, for every fixed $U\ge1$,
$$
 \liminf\frac{\mathbb E[H-\mathcal L_U(q)/2]}{V}\ge e_{<U}(P). \tag{5}
$$
For fixed $t$ the smoothed discrepancy at the observer converges in distribution to $(g_t*X)(0)$ by compact truncation, using the mean bound for Gaussian tails and the vanishing boundary fraction for the background. Its mean square is bounded by $\mathbb EA_t(q)/V$. Apply lower semicontinuity and Fatou on $J\cap(0,U)$. For the pair sum count first points in a translated unit cube about the observer. Each ordered pair has weight at most $1/V$. Use bounded continuous compact truncations from below for the kernel and the cube interior. The factorial measure on compact tests is continuous by taking the product and subtracting just the individual diagonal. Monotone approximation gives $B(P)$ since the cube boundary is null almost surely. Finally $\nu(K*\lambda)\le n\rho\kappa$ and $\lambda(K*\lambda)/V\to\rho^2\kappa$ by integrability and fixed translations.

For laws $\mathcal Q_L$ confined in $D$, one additionally has $\liminf D_{\rm KL}(\mathcal Q_L\Vert\Pi_D)/V\ge h(P)$. Integrate the entropy of restrictions to $x+Q_r\subset D$ over eligible observers $x\in D$. That integral divided by $r^d$ is bounded by the full entropy by averaging disjoint grid packings over offsets. Use convexity for the mixture of eligible observers, which have relative volume tending to one. Their restriction laws converge to $P_{Q_r}$ since the boundary of the test cube is null. Use lower semicontinuity and take the supremum over $r$.

## 4. Confined recovery and the cost of rounding

Take a stationary $P$ with finite $e(P)$, and finite $h$ if entropy is needed. At fixed small $\epsilon>0$ choose a closed core $C$ compactly contained in $\omega$, with null boundary and $|\omega\setminus C|\le C_\omega\epsilon$. A finite union of interior cubes suffices. Choose smooth $a,b$ compactly supported in $\omega$, $0\le a\le1$, $a=1$ on $C$, $b\ge0$, $\int b=1$, and $a=0$ on an open set containing the support of $b$. On a unit interval use $C=[2\epsilon,1-2\epsilon]$, and $a$ monotone on each side, zero within $\epsilon$ of the endpoints. Write
$$
 a_L=a(\cdot/L),\quad b_L=L^{-d}b(\cdot/L),\quad
 Z_L=X(a_L),\qquad q_L=a_LX-Z_L b_L dx .
$$
At fixed mask,
$$
 \mathbb E|Z_L|^2=o(L^{d+s}),\qquad
 \lim_{L\to\infty}V^{-1}\mathbb E\mathcal L(q_L)=\|a\|_2^2 A(P). \tag{6}
$$
For the first integrate $L^\alpha|\widehat a(Lk)|^2$ against $S$. Near zero it is dominated by $C|k|^{-\alpha}$, integrable by finite $A$, and at infinity by arbitrary inverse powers. It converges to zero off the origin. For the second, Tonelli and the spectral identity give the weight against $S$ as
$$
 W_L(k)=L^d\int m(\zeta)
 \left|\widehat a(L(\zeta-k))-\widehat a(-Lk)\widehat b(L\zeta)\right|^2d\bar\zeta .
$$
On $|\zeta|\ge |k|/2$ this is bounded by $C m(k/2)$ by radial monotonicity and Plancherel. It tends for fixed $k\ne0$ to $m(k)\|a\|_2^2$ there by substituting $z=L(\zeta-k)$ in the first squared term and taking the vanishing norm of the second term. On $|\zeta|< |k|/2$ the difference vanishes at zero and has bound $C_M L|\zeta|(1+L|k|)^{-M}$ by differentiation on the segment. This part is at most
$$
 C_M |k|^{-\alpha}(L|k|)^{d+2}(1+L|k|)^{-2M},
$$
since $\alpha<d+2$. It tends to zero and has an integrable majorant for sufficiently large $M$, using the uniform unit-cube bound at infinity. The same integrability holds for $m(k/2)$ since $\alpha>d$ in the only case without exponential decay. This proves (6). Subtracting the mass before estimating the singular multiplier is important here.

Choose an integer $n$ with $\delta=n-\rho V$ bounded, $\delta=0$ if $s\le0$. Condition the input on $G=\{(|Z_L|+|\delta|)\|b_L\|_\infty\le\rho/2\}$, of probability $p\to1$ by (6) and $s<d$. Then
$$
 \nu'=\lambda+q_L+\delta b_L dx=a_L\xi+u dx,\qquad
 u=\rho(1_D-a_L)+(\delta-Z_L)b_L
$$
is nonnegative, has mass $n$, and $\rho(1_D-a_L)/2\le u\le2\rho 1_{D\setminus LC}$. The extra term for $s>0$ has squared $\mathcal L$ norm $O(L^{-s})$ by (2) and scaling. Conditional expectations of nonnegative costs increase by at most a factor $1/p$. Thus (6) still supplies the required upper bound after this adjustment by the triangle inequality in mean square. We let $L$ tend to infinity before shrinking $\epsilon$.

### 4.1. Rounding when $d+s>0$

Each old atom carries an inclusion weight $a_L(x_i)$ and position law $\sigma_i=\delta_{x_i}$. Split $u\,dx$ by unit grid cells into pieces of mass $p_i\le1$, using several pieces per cell if necessary. Each positive piece is a fresh label of weight $p_i$ with position law equal to that piece divided by $p_i$. Drop zero weights. The weighted sum of the laws is $\nu'$.

Use nested dyadic boxes up to one box of side $O(L)$ containing $D$. Starting with unit boxes, while two weights in a box are fractional, move the pair randomly to an endpoint of its constant-sum segment in the unit square with probabilities preserving conditional means. At most one fractional label survives per box, and none at the root by integrality. Sample each retained position independently from its law. Choices can be made measurable by ordering cells and points lexicographically, counting multiplicities. The result $Y$ has exactly $n$ points with conditional mean measure $\nu'$. The two-weight step also occurs in my [PC-5578 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/2298). For any subset of labels the product of its weights is a supermartingale: when both modified weights belong, the conditional expected product of these two decreases by the increment variance. Thus joint inclusion probabilities are bounded by products of initial weights.

A mean-measure increment in a box of side $r\ge1$ is a multiple of $\sigma_i-\sigma_j$ with absolute multiplier at most one. Its squared $\mathcal L$ norm is at most
$$
 C\int m(k)\min(1,r^2|k|^2)d\bar k\le Cw(r),
 \quad w(r)=\begin{cases}1&s>0,\\1+\log r&s=0,\\r^{-s}&s<0.\end{cases}
$$
Split at $1/r$ and 1, using $\alpha<d+2$ and integrability at infinity. Each final draw costs at most $Cw(1)$ in the same way. Successive martingale increments in this Fourier norm are orthogonal in expectation, including against the initial discrepancy. At unit scale the expected number of fractional labels and samples needing randomization is $O(\epsilon V)+o(V)$ by the collar volume, bounded density of $u$, the null boundary of the core, and the intensity bound $\mathbb E[\xi\mid G]\le\rho\,dx/p$. At larger dyadic side $r$ the number of swaps is at most $C V/r^d$ since each child supplies at most one weight. For each fixed $r$ the contributing boxes meet the collar, so their number is $O_r(\epsilon V)+o_r(V)$ by the same volume estimate. The summability of $\sum_{j\ge0}2^{-jd}w(2^j)$ permits first truncating at fixed levels. The normalized excess tends to zero in the stated order of limits.

The expected ordered short pair sum between old labels is at most $VB(P)/p$ by joint inclusion and stationarity. Pairs involving fresh labels contribute $O(\epsilon V)$ by product domination, bounded $u$, its support in the collar, integrability of $K$, and the conditional mean bound on the old points. In the negative cross term keep just the core. Its preconditioning expectation divided by $V$ tends to $\rho^2\kappa |C|$ by the positive core distance in scaled coordinates. Conditioning changes this by $o(1)$ by Cauchy–Schwarz and the $O(V^2)$ second moment of the input count in $D$ (tile by unit cubes). With (1) this gives
$$
 \limsup_{\epsilon\downarrow0}\limsup_{L\to\infty}\mathbb E H(Y)/V\le e(P). \tag{7}
$$

## 5. Recovery on an interval when the dyadic sum fails

The remaining case $d+s\le0$ is $d=1$, $s=-a_0$ with $1\le a_0<2$. We need only ground energy. Take $D=(0,L)$ by translation, $L=N$. Use Section 4 through (6) with $\rho=1$, $\delta=0$. The support of the mask and correcting density stays a positive relative distance from the endpoints. Keep $q_L$ fixed and translate the background interval to $(z,L+z)$, where $z$ is the fractional part of the original mass of $\nu'$ in the left collar $(0,2\epsilon L)$. For large $L$ this removes mass $z$ from the left collar and adds it to the right, outside the supports. The translated target $1_{(z,L+z)}dx+q_L$ is positive with both collar masses integral because the unchanged core has integral mass. There are almost surely no input atoms at its fixed endpoints. After rounding, translate everything back. This leaves the energy unchanged and produces points confined to the original interval.

On each collar partition the target in increasing order into pieces of mass one by quantiles, splitting atoms if necessary. Draw one independent point per piece and keep the core points. Each piece occupies an interval with length $h$, the interiors being disjoint. The mean discrepancy is $q_L$ before translating back. A centered draw costs at most $C h^{a_0}$ in expected squared $\mathcal L$ norm by the multiplier $C|k|^{-1-a_0}$ and the bound $\min(2,h|k|)$ on the transformed increment. Independence adds these costs.

We detail why long quantile intervals are rare even though their endpoints are random. For any deterministic interval $I$,
$$
 \sup_I\mathbb E|\xi(I)-|I||^2<\infty .
$$
Indeed $|\widehat{1_I}(k)|\le2/|k|$, whose square is dominated near zero by a constant times $m(k)$ when $a_0\ge1$. At infinity sum over unit intervals using the uniform bound for $S$. Mollification followed by Fatou proves this for indicators since fixed endpoints are almost surely uncharged.

For $t\ge32$, a piece of length $h\ge t$ has $\int_I(1-a_L)\,dx\le2$ on its open span $I$ by the lower bound for the diffuse part, valid on the translated collar. On the half toward the core we have $a_L\ge1/2$ by monotonicity, since any violation would force integral at least $h/4$. Thus some deterministic grid interval of length $t/8$ strictly inside that half has input count at most two. Distinct pieces use distinct witnesses. There are at most $C(\epsilon L/t+1)$ possible grid intervals in the collars enlarged by one, independently of $z$. Each has probability at most $C/(p\,t^2)$ after conditioning by the last variance bound and Chebyshev's inequality. Consequently the expected sum of $h^{a_0}$ for $h\ge32$ is at most
$$
 C\sum_{t=32,64,\ldots} t^{a_0-2}(\epsilon L/t+1)=O(\epsilon L+1).
$$
For smaller lengths use disjointness and $h^{a_0}\le32^{a_0-1}h$. There is no short pair term, so (7) follows on the interval as well. Coincidences, if any, may be approximated by distinct interior locations by continuity.

## 6. Arbitrary particle locations

### 6.1. Existence of the finite minimum

For $s>0$ hold the background of mass $N$ fixed. Induct from zero particles to $N$. Given a minimizer with $j<N$ particles, adding a distant point of radius $r$ changes the energy by $(j-N+o(1))r^{-s}<0$. The infima therefore decrease strictly. From an escaping minimizing sequence extract a subsequence along which each point either converges or goes to infinity. Escaping points have vanishing background attraction and all their additional pair terms are nonnegative, giving a lower limit at least the minimum for the remaining smaller count, a contradiction. Lower semicontinuity gives attainment. Background convolution is continuous by local integrability.

For $s\le0$ and fixed $N,D$, suppose the largest particle radius is $r$. For all sufficiently large fixed $T=T(N,D)$ and $T\le t\le r/2$, we have $\lambda(G_t)\ge N-1/4$ and $\nu(G_t)\le N-1+e^{-4}$. Positive definiteness gives $A_t(q)\ge|q(G_t)|^2\ge1/4$ by testing against a point at the origin. The integral of $t^{-1-s}$ on this range diverges as $r\to\infty$. Equation (1) gives coercivity and hence attainment. For negative $s$ a minimizer cannot have coincidences: moving a coincident pair to $x\pm h$ gains $(2|h|)^{-s}$ in energy decrease, and any remaining coincident particles help. All other terms change by $o(|h|^{-s})$. For the background this follows by dominated convergence of the symmetric second difference divided by $|h|^{-s}$, uniformly bounded by scaling and the Hessian bound away from the origin, with pointwise limit zero off it.

### 6.2. A test detecting exterior particles

Let $M=\nu(D^c)$, $S_L=L^{d-1}$, and $1\le U\le R\le L$. Put $D_R=\{x\in D:\operatorname{dist}(x,D^c)>R\}$, $f=1_{D_R}$ and $\psi=f*\eta_R$, with $\widehat\eta_R=e^{-R^2|k|^2}$ a probability Gaussian in physical space. The bound $0\le\psi\le1$ improves to $\psi\le1-c_d$ on $D^c$ because the Gaussian ball of radius $R$ there misses $D_R$. The missing volume $|D\setminus D_R|$ is at most $C S_L R$. Integrating the translation bound $|D\triangle(D+y)|\le C S_L |y|$ against the Gaussian gives $N-\lambda(\psi)\le C S_L R$. Both bounds follow by scaling the boundary strip estimate, with the trivial volume bound for large translations. Thus
$$
 c_d M\le C S_L R+|q(\psi)|. \tag{8}
$$
This does not require smoothness of the eroded boundary. Indeed $\|f(\cdot-y)-f\|_2^2\le C S_L(R+|y|)$ by comparison with $1_D$. Average against $\eta_{1/r}$ and use Plancherel with multiplier $2(1-e^{-|k|^2/r^2})$ to obtain
$$
 \int_{r\le|k|\le2r}|\widehat f(k)|^2d\bar k\le C S_L(R+r^{-1}).
$$
Equation (2) and $R\ge U$ then give
$$
 \int|\widehat\psi|^2/m_U\,d\bar k
 \le C S_L\sum_{r=2^j/R,\ j\in\mathbb Z}
 r^\alpha e^{-R^2r^2}(R+r^{-1})
 \le C S_L R^{1-\alpha}.
$$
Here $\alpha>1$ throughout the question, so even the negative dyadic tail converges. By Fourier Cauchy–Schwarz,
$$
 M\le C S_L R+C\sqrt{S_L R^{1-\alpha}\mathcal L_U(q)} . \tag{9}
$$
All constants in (9) are independent of $U,R,L$ and the particle locations. The test uses only the sharp background and does not impose any exterior cutoff on particles.

### 6.3. Taking the limits

The confined upper construction gives a free upper bound of order $N$. For configurations with $H\le C N$, (1) gives $\mathcal L=O(N)$. Take $U=1$ and $R_*=L^{1/(1+\alpha)}$ in (9). Then $M=O(S_L R_*)=o(N)$. Apply (5) to a subsequence realizing the lower limit, then let $U\to\infty$ to obtain the lower bound $\inf_P e(P)$. The confined upper bound (7) matches after taking the infimum. This proves both limits.

For configurations within $o(N)$ of the free minimum,
$$
 \lim_{U\to\infty}\limsup_{L\to\infty}\mathcal L_U(q)/N=0 .
$$
Otherwise along a subsequence there are growing cutoffs with tail at least a fixed positive fraction of $N$. Extract a single observer limit there. By monotonicity each fixed cutoff retains that fraction eventually. Equation (5) followed by $U\to\infty$ contradicts the limiting minimum. In (9) now take $R=\delta R_*$ at fixed $\delta>0$, eventually larger than fixed $U$. Divide by $S_L R_*$, take the upper limit in $L$, then send $U$ to infinity. The remaining upper bound is $C\delta$. Sending $\delta$ to zero gives the claimed little-oh bound.

## 7. Why the word domain matters in one dimension

If disconnected sets are permitted, take two intervals of length $1/2$ with a fixed positive gap and the origin inside one. Let $s=-a_0$, $1<a_0<2$. Choose $0\le f\le1$ smooth and compactly supported, one on the first interval and zero on the second. Write $f_L=f(\cdot/L)$. For odd $L=N$, $\lambda(f_L)=N/2$ is a half-integer. Rounding each $f_L(x_i)$ to a nearest integer costs at most $2f_L(x_i)(1-f_L(x_i))$. Therefore, even if some particles are in the gap or far outside,
$$
 \tfrac12\le |q(f_L)|+2q(f_L(1-f_L)).
$$
The second test has zero background integral. For each test the squared Fourier dual norm against $m=C|k|^{-1-a_0}$ is $O(L^{-a_0})$ by scaling. Hence $2H=\mathcal L(q)\ge c L^{a_0}$. For even $N$, divide both intervals into unit cells and independently draw one uniform point per cell. Centered independent cell discrepancies have zero mean and bounded individual expected cost, giving $\mathbb E H=O(N)$. The two subsequences are incompatible. This is a qualification on a broader geometry, not a restriction on connected domains.
