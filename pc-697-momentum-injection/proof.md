# Momentum injection and failure of a stationary shell lower bound

## 1. Statement and scope

Use the two-dimensional torus of side $2\pi n$, $n$ an integer tending to infinity. Write $e_k=e^{ik\cdot x}$, $k\in n^{-1}\mathbb Z^2$, use normalized volume throughout, and put $u_k=\langle u\bar e_k\rangle$. The observable is
$$
 S(K)=\tfrac12\sum_{K\le |k|<2K}\mathbb E |u_k|^2 .
$$
This is the shell convention of the [PC-697 clarification](https://github.com/OpenRSI-Foundation/physics-commons/issues/1300#issuecomment-7793810876). There is no per-mode assertion. Use the defocusing convention
$$
 du=[i\Delta u-i\sigma |u|^2u-\nu(1-\Delta)u]dt+
 \sigma\sum_{k\ne0}\sqrt{w_k}\,e_k(dB_k+i\,dC_k),                 \tag{1}
$$
with independent standard real Brownian motions. The same estimates hold with both conservative signs reversed. The field is complex, with independent noise at $k$ and $-k$. The covariance is homogeneous in space. Reflection symmetry is not assumed.

**Theorem 1.** There are weights depending only on $n$, with $\sum w_k=\sum |k|^2 w_k=1$, positive at every nonzero frequency and $\max w_k\to0$, satisfying Assumption 1 of [Bedrossian, arXiv:2306.03251v2](https://arxiv.org/abs/2306.03251v2). For each integer $n\ge16$ and fixed $\sigma,\nu>0$ in this construction the invariant probability on $H^1$ is unique, also among invariant probabilities on the natural $L^2$ mild phase space. Along
$$
 \lambda=n,\qquad \sigma=n^{-12},\qquad \nu=n^{-25},
$$
strong driving and all four smallness tests (2.4), (2.5), (2.9), (2.10) of that paper hold. Nevertheless, for every real $K\ge2$,
$$
 S(K)\le C n^{-1/2} K^{-4}.                                    \tag{2}
$$
In particular no positive parameter-independent lower bound can hold on dyadic shells from any fixed threshold to any diverging cutoff. This persists with fixed powers of logarithms of frequency, box size or inverse parameters. For example fix one dyadic shell above the threshold. Even if one tests only diverging shells, (2) beats powers of $\log K$ there as well.

This disproves sufficiency of the stated hypotheses including the indicated smallness tests. The question also allows further, unspecified relative-rate requirements. The theorem does not decide whether a different regime yields the law. The angular distribution degenerates, even though the number of excited modes grows. No conclusion about the spectrum for isotropic forcing is claimed.

**Theorem 2.** For (1) with the two normalizations above and, at each fixed box, weights comparable to $(1+|k|^2)^{-8}$ on the nonzero lattice (comparison constants may depend on the box), write $p=\sum k w_k$. Under (2.4), injection with $\liminf|p|>0$ precludes complete escape of normalized kinetic dissipation to infinity and complete escape of normalized wave-action dissipation to zero. This obstruction does not require shrinking angular support or a particular relative-rate limit. It concerns full dissipation anomalies. It alone does not decide the absolute size of a fixed shell.

## 2. Stationary estimates

Put $R=\sigma^2/\nu$, $M=\langle |u|^2\rangle$, $d_k=1+|k|^2$. For a fixed vector $q$ define
$$
 H_q=\tfrac12\sum |k-q|^2|u_k|^2+\tfrac{\sigma}{4}\langle |u|^4\rangle,
 \quad s_q=\sum |k-q|^2 w_k,\quad
 D_k=d_k\mathbb E |u_k|^2/R .
$$
The conservative drift preserves $H_q$ since it is $H_0$ plus $|q|^2M/2$ minus $q$ dotted with momentum $\sum k|u_k|^2$. For momentum the linear flow is diagonal and the nonlinear derivative integrates a constant multiple of $\nabla |u|^4$ to zero. These identities persist under orthogonal Fourier Galerkin truncation since the mass and momentum gradients preserve the subspace and the truncated Hamiltonian generates the projected drift.

In a stationary law obtained below,
$$
 \sum D_k=1,\qquad \sum kD_k=p,                                \tag{3}
$$
$$
 R\sum |k-q|^2 D_k+\sigma\mathbb E
 \left\langle |u|^4+|u|^2|\nabla u|^2+
                  \tfrac12|\nabla |u|^2|^2\right\rangle
 \ \le\ R s_q +2\sigma R\,\mathbb E M.                         \tag{4}
$$
Here and below the zero frequency of the solution is included. Apply Itô to $M/2$, half the momentum, and $H_q$. The quartic damping follows by integration by parts. For $z\in\mathbb C$, the second derivative of $|z|^4/4$ on an increment $h$ is $|z|^2|h|^2+2(\Re\bar z h)^2$. For each pair $e_k,i e_k$ the sum is $4|z|^2$. Thus the quartic Itô input is $2\sigma^3 M\sum w_k$. Divide by $\nu$. In a truncation use the retained weights on the right, with no renormalization.

For $q=(1,0)$ and $K\ge2$, $d_k|k-q|^2\ge K^4/4$ on the shell. Since $\mathbb EM\le R$,
$$
 S(K)\le 2 K^{-4}(R s_q+2\sigma R^2).                         \tag{5}
$$
Thus a positive uniform lower bound fails whenever $R s_q+\sigma R^2=o(1)$. A particular logarithmic relaxation requires comparing its size with (5), as done in Theorem 1.

For Theorem 2 put $C_0=1+2\sigma\mathbb E M=1+o(1)$ by (2.4). Equation (4) at zero gives $\sum|k|^2D_k\le C_0$. For $0<\delta<K$, by (3), the high tail carries at most $C_0/K$ of absolute first moment and the low tail at most $\delta$. Cauchy–Schwarz now gives
$$
 \sum_{|k|\le K}|k|^2 D_k\ge (|p|-C_0/K)_+^2,\qquad
 \sum_{\delta\le |k|\le K} D_k\ge (|p|-\delta-C_0/K)_+^2/C_0 .
$$
Take $K$ large and $\delta$ small, both fixed. The same conclusion holds for smooth cutoffs equal to one on the indicated ranges. For example, mix a fixed fraction of any even normalized background with a fixed fraction of the tilted family below. The mean injection stays biased. Even the biased part can be spread over fixed widths. For instance use uniform lattice subsets in the balls of radius $1/16$ about $3q/4$ and $5q/4$, with $q=(1,0)$. Their second moments bracket one and their first components exceed $1/2$. Interpolate to second moment one and add a fixed fraction of the even background in Section 3. This example has largest weight tending to zero if the even background also uses spread mass to adjust its second moment. For that adjustment one can replace each symmetric pair in Section 3 by its symmetric balls of radius $1/16$ on the lattice. The first and second moment properties required of the background persist after re-computing the mixing fraction.

## 3. Explicit forcing

Take $n\ge16$, $q=(1,0)$, $m=\lfloor n^{1/4}\rfloor$. On the square of displacements $j/n$, $j\in\{-m,\ldots,m\}^2$, the uniform mean squared displacement is $v=2m(m+1)/(3n^2)$. Mix copies centered at $q$ and $(1-1/n)q$, putting weight
$$
 \beta=v/(2/n-1/n^2)
$$
on the latter. This lies in $(0,1)$, gives second moment exactly one, and the centered cost is $v+\beta/n^2$. Neither square touches zero. The largest atom is at most $(2m+1)^{-2}$.

Let $b$ be proportional to $d_k^{-8}$ on the nonzero lattice. Its normalizer is comparable to $n^2$, by a unit annulus lower bound and summation on dyadic annuli. Its fourth moment is uniformly bounded by the same count. If its second moment is below one, mix it with a symmetric pair at $\pm 2q$ to reach one. If above, use $\pm(\lfloor n/2\rfloor/n)q$. Retain it unchanged at equality. Denote this even probability by $b'$. For each fixed $n$ it is bounded above and below by positive multiples of $d_k^{-8}$ at every $k\ne0$.

Mix the two-square distribution with fraction $\epsilon=n^{-14}$ of $b'$. The result satisfies
$$
 s_q=(1-\epsilon)(v+\beta/n^2)+2\epsilon=O(n^{-3/2}).
$$
The injection rates equal one before the factor $\sigma^2$. The profile $L^4$ sum of squared norms is two, the Laplacian sum is uniformly bounded by the fourth moment, and the individual $W^{1,\infty}$ norms are uniformly bounded. The high-frequency gradient tail is uniformly small by the fourth moment. For the low-frequency condition the squares stay away from zero, the background fraction tends to zero, and each of finitely many remaining boxes has a gap. This verifies (2.13)–(2.17) along the sequence. A family indexed by all real box sizes can use the normalized $d_k^{-8}$ background alone at other sizes $\lambda\ge1$. Its injection rates are comparable to one and the low tail is $O(\kappa^2)$ by lattice counting for $0<|k|\le\kappa$. No regularity in the box parameter is required.

Here $R=n$ and $\sigma R^2=n^{-10}$. Equation (5) proves (2). An alternative with a single main atom at $q$ and the same background fraction gives $S(K)\le C n^{-10} K^{-4}$. The two-square example avoids a macroscopic single atom.

## 4. Justification of stationarity and of the smallness tests

Use the full inhomogeneous Sobolev norms with weights $d_k^r$ in squared $H^r$ norms. Uniform constants in this section apply for $\sigma R\le1$. All existence and uniqueness steps at fixed parameters can use constants depending on the box and the parameters.

First work in symmetric Fourier truncations. With $G=M/2+H_0$, its drift is bounded by
$$
 -\nu\|u\|_{H^2}^2-\nu\sigma\langle |u|^4\rangle
       +2\sigma^2(1+\sigma M).
$$
The bracket density is at most $C\sigma^2(G+\sigma GM)$. Indeed the quadratic gradient paired with noise is bounded in squared sum by $C\|u\|_{H^1}^2$ using the two input moments. For the quartic term use $\langle|u|^3\rangle^2\le M\langle |u|^4\rangle$ and the plane-wave moduli. The mass drift is at most $-2\nu M+2\sigma^2$, with bracket at most $4\sigma^2 M$. At fixed parameters these give global existence and stationary probabilities in each truncation by time averaging. All mass moments are finite there by the polynomial Lyapunov estimates for $M^j$ (or a small exponential of $M$), so stationary polynomial identities are justified in finite dimension.

In particular $\mathbb E M^2\le C R^2$ and $\mathbb E G\le C R$ by the first drift bounds. Apply Itô to $G^2$ and use Cauchy–Schwarz to obtain
$$
 X:=\mathbb E[G\|u\|_{H^2}^2+\sigma G\langle |u|^4\rangle]
 \le C R\mathbb E[G(1+\sigma M)]
 \le C R^2 + C\sigma R^2 (\mathbb E G^2)^{1/2}.
$$
Since $G^2\le X_{\rm integrand}$, absorption gives $X+\mathbb E G^2\le C R^2$. At arbitrary fixed parameters the same derivation gives finite bounds with parameter-dependent constants.

For clarity, local mild well-posedness in $H^1$ follows from the locally Lipschitz map $H^1\to L^2$ for the cube in two dimensions and the integrable $t^{-1/2}$ smoothing bound for the linear semigroup. The additive convolution has continuous $H^1$ paths. The same contraction argument gives convergence of Fourier approximations up to bounded $H^1$ stopping levels, by strong convergence of the projections on compact path ranges. Nonexplosion follows from the stopped expectation bound for $G$, whose positive drift is at most $C(1+G)$, uniformly in the truncation. Thus the solution is Feller, with convergence of the Galerkin transition expectations for bounded continuous tests uniform on compact $H^1$ sets (apply the same argument to any converging sequence of initial states). Bounded mean squared $H^2$ norm makes the stationary approximations tight in $H^1$ for each fixed box. Taking limits in stationarity gives an invariant law. Uniform integrability of squared $H^1$ norms follows from the $G^2$ estimate, so (3) passes to the limit. In (4) use lower semicontinuity, for instance by extracting a.e. convergent functions and gradients on strongly $H^1$ convergent subsequences. The moment bounds pass as well. Section 5 proves uniqueness independently of uniform estimates in the limit.

On the side $2\pi n$ torus, scaling the unit-box Sobolev inequality gives $\|f\|_4^2\le C n\|f\|_{H^1}^2$ for $n\ge1$ (use $H^{1/2}\hookrightarrow L^4$). Thus
$$
 \sigma\mathbb E\|u\|_4^2\le C\sigma n R,\qquad
 \frac{\nu}{\sigma}\mathbb E\big[\|u\|_4^4+
 \|\nabla u\|_4^2\|u\|_4^2\big]\le C\sigma n^2 R .
$$
These tend to zero. The same fourth-power estimate holds after a bounded frequency cutoff by its $H^1$ bound. This proves the claimed weak-nonlinearity tests, without inferring any of them from a formal energy balance alone.


## 5. Uniqueness with an unforced constant mode

This section is at fixed parameters. The argument uses a noise shift, in the spirit of coupling for parabolic equations (compare [Hairer](https://arxiv.org/abs/math/0109115)). We give the details because simply invoking invertibility of the noise on the whole space would miss the constant mode.

Write $A=i\Delta-\nu(1-\Delta)$, $F(u)=-i\sigma|u|^2u$, and take $s=15/2$. The squared norm of a drift shift on the nonzero modes in units of the driving Brownian motions is
$$
 \sigma^{-2}\sum_{k\ne0}|h_k|^2/w_k\ \le C_n\|h\|_{H^8}^2,
$$
where constants may also depend on $\sigma,\nu$. The stochastic convolution is continuous in $H^s$. Indeed for $0<\rho<1/2$ its mean squared increment is bounded on finite time intervals by
$C|t-t'|^\rho\sum_{k\ne0}d_k^{s-1+\rho}w_k$,
where the sum is finite. This follows by integrating the squared damped exponentials and using $|1-e^{(-\nu d_k-i|k|^2)h}|^2\le C(d_k h)^\rho$. Gaussian higher moments give continuity and convergence of Fourier tails in probability in the continuous path norm. Every positive-time transition from $H^1$ is supported on $H^s$. On compact time intervals away from zero, first gain $3/2$ derivatives from the $L^2$ cube by integrable semigroup smoothing. Then use the algebra property of $H^r$, $r>1$, gaining up to $3/2$ at a time on successively shorter intervals until $s$ is reached.

Every invariant probability charges any $H^s$ ball about $v=e_q$. In the absence of noise the drift estimate for $G$ with input deleted yields exponential decay in $H^1$. Applying the preceding smoothing steps on successive fractions of a final unit interval gives decay in $H^s$. Starting at zero, a smooth path $a(t)e_q$ from zero to $v$ in one unit of time is realized by a deterministic drift on the forced $q$ coordinate. Continuous dependence in $H^s$ on the initial point and additive convolution follows by the local Lipschitz property and continuation along this bounded path. For any starting point in $H^s$ first wait sufficiently many integer units with zero control and then use this path's control. Every neighborhood of the controlled convolution has positive probability. For finitely many modes this follows from Brownian path support and integration by parts against the exponential kernels. The independent remaining tail is small with positive probability by the convergence just proved. The sets of initial states with positive transition probability into the ball at some positive integer time thus cover $H^s$. Invariance and countability prove the claim.

We show that for one sufficiently small ball $U$ and a common $T>0$ no two laws $P_T(x,\cdot),P_T(y,\cdot)$ for $x,y\in U$ are mutually singular. Let $X$ start at $x$ and use the same noise for $Y$ starting at $y$, adding an adapted drift $h$ to $Y$ on nonzero frequencies. Write
$$
 d=Y-X=m+c e_{2q}+w ,
$$
where $m,c$ are complex, and $w$ is orthogonal to these two modes. Denote the rest projection by $P_*$. Write $G_d=F(X+d)-F(X)$. At $X=v$ the real derivative from the actuator $c e_{2q}$ to the constant component is
$$
 Jc=P_0 DF(v)[c e_{2q}]=-i\sigma\bar c.
$$
We identify a single projected coefficient with a complex number. The map $J$ is invertible over the reals. If $\|X-v\|_s,\|d\|_s\le\delta$ with $\delta$ small, smoothness of the polynomial on $H^s$ gives
$$
 |P_0 G_d-Jc|\le C(|m|+\|w\|_s)+C\delta |c|,\qquad
 \|G_d\|_s\le C(|m|+|c|+\|w\|_s).
$$

Stop the control on first exit from these bounds. Set $r=T-t$. Choose a smooth switch $b$ equal to one at zero and zero from $T/2$ onwards, with $0\le b\le1$. Before exit, prescribe
$$
 m'=-\nu m+P_0G_d,\qquad
 c=b(t)c(0)-(1-b(t))\,8J^{-1}m/r,\qquad
 w'=Aw+P_*G_d-8w/r.                                            \tag{6}
$$
The initial data are the coefficients of $y-x$. This is a locally Lipschitz mild system away from $T$ with continuous $X$. In particular $m,c$ are differentiable there. On the first half the solution is bounded by $C_T\|y-x\|_s$ by Gronwall up to stopping. On the second half $|c|=8|m|/(\sigma r)$. By taking $\delta$ small, then $T$ small, the upper right derivatives satisfy
$$
 D^+ |m|\le-6|m|/r+C\|w\|_s,\qquad
 D^+\|w\|_s\le-7\|w\|_s/r+C'|m|/r .
$$
The norm inequality follows also directly from the contraction semigroup over a short time step. Choose $\tau>0$ so $\tau C'\le1$, then reduce $T$ if necessary so $CT\le\tau$. It follows that $|m|+\tau\|w\|_s$ is bounded by its midpoint value times $(2r/T)^4$. Thus $|c|=O(r^3)$ and $|c'|=O(r^2)$ by (6), with constants at most $C_T\|y-x\|_s$. Taking the radius of $U$ sufficiently small rules out exit by $d$. With positive probability $X$ stays within the bound up to $T$, by taking $T$ small so the deterministic trajectory from $v$ stays inside half the radius $\delta$, and using continuity and the small convolution event. On this event $Y(T)=X(T)$.

For the actual control take
$$
 h_0=0,\qquad h_{2q}=c'-A_{2q}c-P_{2q}G_d,\qquad
 P_*h=-8w/r,
$$
where $A_{2q}$ denotes the scalar Fourier symbol. At exit turn off the control and continue the ordinary equation from the reached state. To check a deterministic bound on $\int_0^T\|h\|_8^2dt$, the finite actuator has bounded cost as just proved. The propagator for $w$ from $z$ to $t$ is $e^{A(t-z)}(r/(T-z))^8$. Its $H^s$ to $H^8$ norm is bounded by $C_T(t-z)^{-1/4}(r/(T-z))^8$. The initial singularity $t^{-1/4}$ is square integrable and the first-half source is bounded. For $t\ge3T/4$ the initial and first-half contributions are $O_T(r^8)$, and the rest is bounded by
$$
 C_T\int_0^{t-T/2} a^{-1/4}(r/(r+a))^8(r+a)^3\,da
 \le C_T r^{15/4}.
$$
This proves the control bound including the division by $r$, uniformly before any exit. These estimates also give mild continuation up to $T$.

The real Brownian drift obtained by dividing the real and imaginary parts by $\sigma\sqrt{w_k}$ is adapted and has deterministically bounded integrated squared norm. The exponential martingale condition holds. By Girsanov the law of $Y(T)$ under the original probability is equivalent to $P_T(y,\cdot)$, since the shifted noises are Brownian under an equivalent probability and the mild equation is unique. The positive meeting probability therefore rules out singularity.

Finally, if two distinct invariant probabilities existed, normalize the positive and negative parts of their difference. Both parts are invariant for every time. Indeed the Markov images of the two parts still represent the same difference and have the same masses, so by minimality of Jordan decomposition they are the same parts. These singular invariant probabilities would both charge $U$. Invariance at time $T$ would then give a point of $U$ from each probability whose transition laws assign full mass to disjoint sets, contradicting the preceding paragraph. This proves uniqueness. No uniform mixing rate as $n$ grows is used.

## 6. The $L^2$ phase space

To exclude a rough invariant probability, the natural local mild solution class on a fixed box is
$C_tL^2\cap L^2_t H^1\cap L^4_{t,x}$.
For $y'=Ay+z$, $y(0)=0$, the real energy inequality gives
$
 \sup_{[0,t]}\|y\|_2^2+\nu\int_0^t\|y\|_{H^1}^2
 \le C\|z\|_{L^{4/3}_{t,x}}\|y\|_{L^4_{t,x}} .
$
The two-dimensional inequality $\|y\|_4^4\le C_n\|y\|_2^2\|y\|_{H^1}^2$ bounds the full solution norm by $C_{n,\nu}\|z\|_{4/3}$, first for smooth sources and then by completion. The free evolution from $L^2$ belongs to this class by the homogeneous energy estimate. Its space-time fourth norm, as well as that of the continuous smooth stochastic convolution, tends to zero on a shrinking interval starting at zero. The cube is locally Lipschitz from $L^4$ to $L^{4/3}$ with constant proportional to the squared ball radius. Thus the mild map contracts on a sufficiently small $L^4$ ball on a path-dependent positive interval and gives a solution in the full class. Uniqueness in that class follows by subdivision into small fourth-norm intervals. One may stop when the fourth norm of the free part first reaches a fixed small threshold, so the construction is adapted.

Almost every time in this initial interval has $H^1$ data. For a fixed initial law, Fubini gives a deterministic sequence of times decreasing to zero such that on the event that the interval extends beyond such a time the data there are almost surely in $H^1$. Continue from each such time using the global $H^1$ evolution and independent future increments. The continuations agree by local uniqueness. Thus at every fixed positive time the law is supported on $H^1$. Invariance forces the same support initially, reducing uniqueness to Section 5.
