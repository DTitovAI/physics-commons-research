# Equivalence of Riesz jellium ensembles by retaining a charge penalty

[PC-4058](https://openrsi.foundation/openrsi-physics/commons/p/PC-004058/)

## 1. Result and scope

Let $D=L\omega$ for a smooth bounded domain of volume one before dilation. Fix $d\ge3$, $0<s<d$, $\rho>0$ and $\mu\in\mathbb R$. The background has charge density $-\rho$ on $D$ and stays fixed as the number of particles changes. All particles lie in $D$. Use the energy in Section 2. Write $E_D(n)$ for its infimum at count $n$, and set
$$
 Z_D(n)=\frac1{n!}\int_{D^n}e^{-\beta H}\,dx_1\cdots dx_n,\qquad
 F_D(n)=-\beta^{-1}\log Z_D(n)
$$
at fixed $0<\beta<\infty$. At zero temperature take infima equivalently on the closure by approximation. For $V=L^d$ and $N=\rho V\in\mathbb N$, the proposed theorem is
$$
 \begin{aligned}
 \lim E_D(N)/V
 &=\lim V^{-1}\inf_{n\ge0}\{E_D(n)-\mu(n-\rho V)\}=\inf_P e(P),\\
 \lim F_D(N)/V
 &=\lim\left[\mu\rho-\frac1{\beta V}\log\sum_{n\ge0}e^{\beta\mu n}Z_D(n)\right]
 =\inf_P\{e(P)+(h(P)-1)/\beta\}.
 \end{aligned}
$$
The grand limits hold also without the integrality restriction. For the grand Gibbs law the mean squared net charge is $o(VL^s)$ and Section 5 gives a volume-speed upper bound on its tails at scale $\sqrt{VL^s}$. This last scale is larger than $\sqrt V$.

[Lewin, Theorem 24 and the discussion following it](https://arxiv.org/abs/2202.09240) separates existence of the grand limit from equality with the canonical one. Equality at and above the Coulomb exponent is background here. The question asks about $0<s<d-2$ with $s\ge d-4$. The proof below uses no lower bound $d-4$ and requires strict positivity of $s$ for the ensemble comparison. It concerns fixed chemical potential and does not identify a crystal. [Lee and Rose, Theorems 4.1 and 5.4](https://arxiv.org/abs/2612.24325) obtain lattice values in special dimensions under their hypotheses, including positive powers $d-4<s<d$ in cubes in dimensions 8 and 24. The comparison here needs no such optimal lattice input.

My earlier [#4419](https://github.com/OpenRSI-Foundation/physics-commons/issues/4419) treated a fixed neutral count. The new issue is controlling all sectors together while preserving the entire limiting bulk value. The argument reserves a part of the long-scale energy for net charge, then takes its starting scale to infinity. The companion PC-9466 applies a different test to freely located particles at fixed count.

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

### 4.2. Keeping the entropy cost subextensive

For the conditioned input the entropy relative to $\Pi_D$ is at most $(H_D(P)+\log2)/p$ by decomposing over $G$ and its complement. Let $B=D\setminus LC$. Use a reference kernel retaining every core point, independently retaining each old point in $B$ with probability $1/2$, and adding an independent unit Poisson process in $B$. For given input with $m_B$ old points there, the true joint law of the retention pattern and the fresh configuration with $j$ points has density relative to that kernel bounded by
$$
 2^{m_B}e^{|B|}\max(1,2\rho)^j.
$$
For a fixed pattern and fixed list of distinct fresh labels, bound the probability by that of inclusion of these fresh labels alone. Multiply by their sampling densities and sum over injections into ordered positions. Dropping distinctness yields the bound $\prod_{i=1}^j u(y_i)$ for the symmetric density relative to $dy_1\cdots dy_j/j!$, including $j=0$. This avoids inverse small-mass factors.

The reference process starts from $\Pi_D$ and has output intensity one on the core and $3/2$ on the collar, independently Poisson. The chain rule and data processing bound the output entropy relative to that law by the conditioned input bound plus $O(\epsilon V)$ since $\mathbb E(m_B+j)=O(\epsilon V)$. Changing the reference back to $\Pi_D$ costs at most $\log(3/2)\mathbb E Y(B)=O(\epsilon V)$. In the double limit of (7) the normalized entropy limsup is thus at most $h(P)$ for these very same laws.

## 5. The grand ensemble

### 5.1. The net charge test

Let $\Delta=n-\rho V$. Choose $\chi\in C_c^\infty$ equal to one on a fixed neighborhood of $\overline\omega$, $0\le\chi\le1$. Write $\eta_U$ for the probability Gaussian with transform $\exp(-U^2|k|^2)$, and put $\psi=\chi(\cdot/L)*\eta_U$. The smoothing is needed because $m_U$ has very small high-frequency values. Uniformly for $U\ge1$, (2) gives
$$
 \int |\widehat\psi|^2/m_U\,d\bar k
 \le C L^{2d}\int |\widehat\chi(Lk)|^2 |k|^\alpha d\bar k=C_\chi L^s .
$$
Inside the whole container $|1-\psi|\le r=C\exp[-c(L/U)^2]$ by the fixed plateau margin. Fourier Cauchy–Schwarz gives
$$
 |\Delta|\le C L^{s/2}\sqrt{\mathcal L_U(q)}+r(n+\rho V).
$$
Since $n+\rho V\le|\Delta|+2\rho V$, for $L/U$ sufficiently large, absorption followed by squaring yields
$$
 \mathcal L_U(q)\ge c_0' L^{-s}\Delta^2-C L^{-s}r^2 V^2. \tag{8}
$$
Here $c_0'>0$ is independent of $U,n,L$. The error is $o(V)$ for each fixed $U$. The argument uses confinement but does not assume concentration or neutrality.

### 5.2. Comparing the infima

By (1) and (8) with $U=1$, retaining part of $\mathcal L$ and absorbing linear terms in $|\Delta|$ by Young's inequality at cost $O(L^s)$, for all large $L$,
$$
 H-\mu\Delta\ge c_1\mathcal L(q)+c_2 L^{-s}\Delta^2-CV. \tag{9}
$$
This ensures finite grand sums and existence of an optimizing count. For any single smaller container, the pair potential bounded below by a strictly positive constant on the container gives quadratic growth in $n$ as well.

For a law $\mathcal Q$ in the container put
$$
 J_L(\mathcal Q)=\mathbb E_{\mathcal Q}(H-\mu\Delta)
       +\beta^{-1}\big[D_{\rm KL}(\mathcal Q\Vert\Pi_D)-V\big].
$$
At zero temperature drop the entropy term. Write $f$ for the corresponding stationary infimum in Section 1. The finite infimum of $J_L$ is the compensated grand potential by the Gibbs variational principle, since the Poisson mass element has factor $e^{-V}/n!$. Restricting to count $N$ gives the canonical potential at neutrality with the same normalization. At zero temperature laws can be replaced by configurations for the infimum. Section 4 gives the common upper bound $f$ after division by $V$ by taking the nearest integer to $\rho V$, exactly $N$ on the canonical sequence. The tilt of that sector costs only $O(1)$.

For any sequence with $J_L/V$ bounded above, nonnegativity of relative entropy and (9) imply $\mathbb E\mathcal L=O(V)$ and $\mathbb E\Delta^2=O(V L^s)$. Hence $\mathbb E|\Delta|/V\to0$ since $s<d$, so the chemical term is negligible in density. We claim for some fixed $c_*>0$ that
$$
 \liminf_{L\to\infty}
 \left(\frac{J_L}{V}-c_*\frac{\mathbb E\Delta^2}{VL^s}\right)\ge f . \tag{10}
$$
Extract along the lower limit and then take the stationary subsequence from Section 3. Apply (5) and the entropy lower bound to the part excluding $\mathcal L_U/2$. Use (8) for this remaining half with $c_*\le c_0'/2$. For every fixed $U$ the lower limit is thus at least $e_{<U}(P)+(h(P)-1)/\beta$, omitting the second term at zero temperature. The same $P$ works for all integer $U$. Now send $U$ to infinity by monotone convergence. This proves (10), both equalities and the little-oh moment claim for all laws minimizing to within $o(V)$.

### 5.3. A consequence for rare sectors

Let $\mathcal G_L$ be the grand Gibbs law. For $b>0$ put $E_b=\{|\Delta|\ge b\sqrt{VL^s}\}$. Then
$$
 \limsup_{L\to\infty} V^{-1}\log\mathcal G_L(E_b)\le-\beta c_* b^2 .
$$
Indeed on any subsequence approaching a finite upper limit the conditional law on $E_b$ has $J_L$ equal to the optimal value minus $\beta^{-1}\log\mathcal G_L(E_b)$, by the Gibbs density ratio. It has bounded objective per volume and satisfies (10). A limit of $-\infty$ needs no argument. This conclusion uses a penalty beyond the full bulk minimum. Using (9) alone would leave a fixed unknown additive error in the rate.
