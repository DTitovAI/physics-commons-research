# A finite positive persistence prefactor for the equilibrium exclusion current

**PC-91456. Proposed solution.** Use independent fair occupations on the whole integer line, independent rate-$1/2$ interchange clocks on the bonds, and the net current $J$ to the right at $(0,1)$, starting at zero. Write $S_T=\{\sup_{0\le t\le T}J_t\le0\}$ and $D=\{(\eta_0(0),\eta_0(1))=(1,0)\}$.

**Theorem.** The answer is yes. There exists $c\in(0,\infty)$ such that
$$
 \mathbb P(S_T)\sim cT^{-3/4}.
$$
The limit tests the whole continuous path. No value of $c$ needs to be fitted.

### Idea and dependencies

[Zhang and Cui, §§1–4](https://github.com/DelicateNorman/single-file-current-persistence/blob/7af4aa673fd743632f66de87ea0a6857c09b12bb/proof.pdf) give the record identity, the equivalent for the conditional start $D$, a lower bound and an upper bound with a subpower loss for the mixture. We use their record identity and heat martingale, deriving both below. The new step is to prove convergence **relative to the same Gaussian survival probability** for the numerator with either starting event $D$ or $\Omega$. The record identity then fixes the normalization.

Use $H=1/4$, $v=1/4$, $\sigma^2=v\sqrt{2/\pi}$. Let $X$ be fractional Brownian motion of index $H$ with variance $\sigma^2$ at time one. Set
$$
 a_T=\mathbb P\{X_t\le1,\ 0\le t\le T\}.
$$
Section 1 gives the hard-wall estimates. Sections 2–3 construct a coupling with a power saving, including its dependence on local random inputs. Section 4 uses this locality to handle rare conditioning. Section 5 proves the limit. The coupling by itself, even with high unconditional moments, would not justify the rare-event comparison.

The equilibrium functional limit is known from [Peligrad and Sethuraman](https://arxiv.org/abs/0711.0017). [Mönch, arXiv:2607.21374](https://arxiv.org/abs/2607.21374) treats sharp persistence for rough fractional Brownian motion and uses the Stieltjes precision property. Here even the sharp Gaussian equivalent is dispensable. For the two Gaussian ingredients see also the [association discussion in Fallat et al.](https://arxiv.org/pdf/1510.01290) and [Prékopa's marginal theorem in Saumard and Wellner](https://arxiv.org/abs/1404.5886). We specify all uses of these facts.

## 1. The Gaussian estimates

### 1.1. Association under caps

The path has positive association for decreasing events, also after imposing deterministic upper bounds on any collection of times considered below, of positive joint probability. Here are details to justify the conditional assertion. On real compactly supported smooth functions use the squared seminorm
$$
 \mathcal E(f)=\iint_{\mathbb R^2}\frac{(f(x)-f(y))^2}{|x-y|^{2+2H}}\,dx\,dy.
$$
Equivalently this is a positive constant times $\int |\widehat f(\xi)|^2|\xi|^{1+2H}d\xi$ by Plancherel and scaling the difference integral. The exponent in the double integral is $2+2H=5/2$. Evaluation differences extend continuously to the Hilbert completion by Cauchy–Schwarz in Fourier variables. Their squared dual norm is a positive constant times $|x-y|^{2H}$ by translation and dilation. Fix the normalization so this constant is $\sigma^2$. Polarization now identifies the Gram matrix of $f(t_i)-f(0)$ with the fBm covariance $\Sigma$. It is nonsingular at distinct nonzero times by interpolation with smooth bumps.

The least squared norm interpolating a vector $z$ of these differences is $z^\top\Sigma^{-1}z$ by orthogonal projection. Replacing $f$ by $|f-f(0)|-|f(0)|$ can only decrease the energy and changes the differences to their absolute values. This compactly supported Lipschitz function is approximated by smooth mollifications in energy and uniformly. Equivalently take smooth near minimizers, apply the contraction and pass to the limit in the finite quadratic form. Thus the form decreases under coordinatewise absolute value, so the off-diagonals of $\Sigma^{-1}$ are nonpositive (test $e_i-e_j$).

Consequently Gaussian densities are log-supermodular. Multiplication by upper-box indicators preserves the lattice inequality. FKG gives the association, and deterministic dense grids with endpoints give the assertion on compact continuous intervals. In particular conditioning on a longer flat cap can only increase the conditional probability of a fixed decreasing test on an earlier interval. Apply association under the shorter cap to that test and the additional cap on the extension. All wall events used below are continuous-interval inequalities, possibly on a union of intervals with separate endpoint tests.

### 1.2. The cost of a wall displacement

On $I\subset[r,2r]$, $r>0$, let a nonnegative upper wall be shifted by $u r^H$, leaving any other fixed nonnegative constraints in force. Denote the probability by $p(u)$. By Prékopa's theorem $\log p$ is concave, first on finite grids and then in the limit. Association gives
$$
 p(-1)\ \ge\ p(0)\,\mathbb P\{\sup_{[1,2]}X\le-1\}=c_*p(0),\qquad c_*>0.
$$
Indeed a smooth bump below $-2$ on $[1,2]$ is a Cameron–Martin shift by the interpolation space above, and a uniform neighborhood of zero has positive probability for a continuous centered Gaussian path. Concavity on $[-1,0]$ and its slope bound to the right of zero give
$$
 p(d)\le e^{Cd}p(0),\qquad p(-d)\ge e^{-Cd}p(0)\quad (0\le d\le1),\tag{1}
$$
with the first inequality valid for all $d\ge0$. This controls contacts with a wall even if the contact occurs in a very short terminal interval. Corners at shared endpoints may be imposed twice.

For $1\le b\le T$ the probability of the zero wall only on $[b,T]$ is at most $C b^C a_T$. To see this, put back the zero wall on dyadic blocks from 1 to $b$, each at fixed positive probability cost by association and scaling, and impose the cap 1 on $[0,1]$. The resulting event implies the flat cap. The same upper bound holds for a wall
$$
 w(t)=t^{H-\delta} \quad(t\ge b),\qquad 0<\delta<H,
$$
by (1) and the summability of $r^{-\delta}$ over dyadic scales. A further constant upward shift $z\ge0$ costs at most a factor $C(1+z)^C$, by discarding the beginning up to $\max(b,(1+z)^{1/H})$ and then applying (1). If that cutoff exceeds $T$, use $1/a_T\le C T^C$, proved by the same dyadic argument. In particular
$$
 \mathbb P\{X\le w+z\text{ on }[b,T]\}\le C (1+b+z)^C a_T. \tag{2}
$$
All constants denoted by $C$ can increase, and may depend on $\delta$. The same comparisons hold for any smaller wall. For the flat cap one can add the constraint on $[0,1]$ at fixed cost.
### 1.3. Ratios and the upper normalization

For every fixed $b\ge1$ and bounded continuous $f$ on $[b,\infty)$,
$$
 \mathbb P\{ X\le f\text{ on }[b,T]\}/a_T
 \quad\text{has a finite limit.} \tag{3}
$$
First condition on the constant cap $K>\max(1,\|f\|_\infty)$ over $[0,T]$. A further fixed decreasing test on a finite interval has a limit by §1.1. Extending the test $X\le f$ from $[b,L]$ to $[b,T]$ changes the conditional probability by at most $C_K L^{-H}$. In fact on each dyadic block with left endpoint $r\ge L$ we only need to lower the constant cap by at most $2K$, and (1) bounds the chance of a violation under the cap by $C_Kr^{-H}$. The conditional probability of the flat cap 1 also converges by this argument, retaining the extra test on $[0,b]$, and is bounded away from zero by (2) with $b=1$. This proves the ratio limit with the extra cap $K$. Removing it costs at most
$C_{b,f}\mathbb P(\sup_{[0,b]}X>K)$ in the ratio by unconditional association and (2). Let $K\to\infty$.

We will use
$$
 a_T\le C T^{H-1},\qquad T\ge1. \tag{4}
$$
Use a two-sided version, with the same variogram, and set $Y=\mathbb E(X_1\mid X_s,\ s\le0)$. Its independent Gaussian prediction error has positive variance, since a smooth function supported near 1 can change the value at 1 while vanishing on the past (or use the evaluation-difference representation in §1.1). On the event $A=\{\sup_{[-T,0]}X\le1\}$ the variable $Y$ is uniformly tight. If its variance is positive, decompose the past as an independent residual plus $\beta(s)Y$. Here $\beta$ is bounded on the entire past since $\operatorname{Cov}(X_s,X_1)=\sigma^2(|s|^{2H}+1-|1-s|^{2H})/2$ there. On $j\le |Y|<j+1$, independently replacing $Y$ by a copy of modulus at most 1 raises the wall by at most $C(j+2)$. The replaced past is independent of the original $Y$. Thus (2), applied by reflection, bounds $\mathbb P(A,j\le|Y|<j+1)$ by $C(2+j)^C a_T \mathbb P(j\le|Y|<j+1)$. The zero-variance case is immediate. The independent prediction error therefore gives $\mathbb P(A,X_1>2)\ge c a_T$. On this event the increase in the maximum from $[-T,0]$ to $[-T,1]$ exceeds 1. By stationary increments and scaling its expectation equals
$\mathbb E[\sup_{[0,1]}X]\cdot((T+1)^H-T^H)$, proving (4).

## 2. A local Gaussian coupling

We give the details since locality matters to the limit. Use two independent real white noises $W_0$ on the line and $W$ on space-time, and independent auxiliary uniforms. Write $B(x)=\sqrt v\int_0^x W_0(dy)$ with oriented integration and let $g_t$ be the normal density of variance $t$. Use the Gaussian process
$$
 X_t=\int g_t(x)B(x)\,dx+\sqrt v\int_0^t\int g_{t-s}(x)\,W(dx\,ds). \tag{5}
$$
This has the required law. In fact for $t,u>0$ the first covariance is $v(\sqrt t+\sqrt u-\sqrt{t+u})/\sqrt{2\pi}$ by averaging the two-sided Brownian covariance. The second is $v(\sqrt{t+u}-\sqrt{|t-u|})/\sqrt{2\pi}$ by convolution. We take continuous versions.

### 2.1. The occupation variables

Use the height $h(0)=0$, $h(j)-h(j-1)=1/2-\eta_0(j)$. On each side, independently on successive spatial blocks of lengths $1,2,3,\ldots$ starting at zero, use the Gaussian increment to quantile-couple the block sum of these centered steps to the corresponding increment of $B$, reversing the orientation if necessary. Randomize the ordering given the sum with independent uniforms. Thus the bits have the required product law.

Here and below a quantile coupling of laws with uniformly bounded moments of every fixed order and Kolmogorov distance $d\le1$ has root mean square error $O(d^{1/4})$. Indeed its mean absolute difference is the integral of the CDF difference, bounded by $O(d^{3/4})$ by truncating at $d^{-1/4}$ and using fourth moments. Interpolate between norms 1 and 4. In particular the normalized sum on a block of length $l$ has root mean square coupling error $O(l^{-1/8})$ by Berry–Esseen. Full-block errors are independent and centered. Summing their variances over the first $n$ blocks gives $O(n^{7/4})$. Individual errors have $p$-norm $O_p(\sqrt l)$ by the ordinary moment bounds (subscripts on constants indicate dependence on $p$). By Rosenthal's inequality, including the last incomplete block,
$$
 \|h(j)-B(j)\|_p\le C_p(1+|j|)^{7/16},\qquad p\ge4. \tag{6}
$$
Indeed the other term from the sum of $p$-moments is at most $C_p n^{1/2+1/p}$.

### 2.2. Unit time slabs

For each integer $k\ge0$ tile the line by disjoint consecutive cells of $L=\lceil(k+1)^{1/4}\rceil$ sites, identified with the intervals $[j,j+1)$ of their left bond labels. Start the tiling at 0. Split each cell into consecutive groups of length $\lfloor\sqrt L\rfloor$, allowing a last shorter one. Use reflecting dynamics for one unit of time in each group, dropping connecting bonds. This is an auxiliary process restarted from the actual state at time $k$.

Write $M_j$ for the martingale current at bond $j$ obtained by subtracting the integral of $(\eta_s(j)-\eta_s(j+1))/2$ from its net current. In a reflecting group use the same definition for internal bonds only. Let $U_C$ be the sum of these internal reflecting martingale increments over the slab and cell $C$. Conditional on the starting configuration, match $U_C$ by quantiles to
$$
 G_C=\sqrt v\,W(C\times[k,k+1)).
$$
Use the corresponding conditional law of the internal Poisson clocks given $U_C$ to realize that match. A regular conditional distribution exists on the standard space of finite point configurations, and there are only finitely many starting bit patterns in a cell. Use fresh independent uniforms for this conditional sampling and independent clocks on all deleted bonds. Run the **actual** process with all of these clocks, keeping the internal clocks identical in the reflecting comparisons. Given the past, their joint marginal is exactly the independent Poisson law. Over infinite space the unit slab is well defined by the usual finite clock-path construction. Thus the construction preserves the SSEP law including independence from the initial bits. It uses the noise of this cell and the starting bits of this cell only to generate its internal clocks.

Here are estimates for the coupling. For compensated jump integrals we use the scalar bound, $p\ge2$,
$$
 \big\|\textstyle\int F\,d\widetilde N\big\|_p
 \le C_p\left(\|(\textstyle\int |F|^2\,d\lambda)^{1/2}\|_p+
 (\mathbb E\textstyle\int |F|^p\,d\lambda)^{1/p}\right)
$$
with Poisson intensity $\lambda$, including counting over bonds. This also follows by the jump Taylor bound for $|x|^p$, Hölder and Doob's inequality, absorbing the term involving the maximal norm to power $p-2$. The group sums on a group of size $l$ therefore have conditional $p$-norm at most $C_p\sqrt l$ for every initial condition. Given the starting bits these sums are independent and centered. The conditional variance $V$ of $U_C$ is a sum of group variances each bounded by $C l$. Over the product starting law they are independent, and $\mathbb E V=v(L-\#\text{groups})$ by stationarity in each group and the bracket. Hence
$$
 \|V/(v L)-1\|_2\le C L^{-1/4}.
$$
On $V\ge v L/2$ conditional Berry–Esseen gives distance at most $C L^{-1/4}$ to the normal of matching variance for the normalized sum, using $\sum l^{3/2}\le C L^{5/4}$. Use the quantile estimate above, then compare Gaussian standard deviations. The complementary configurations cost $O(L^{-1/2})$ in normalized mean square by Chebyshev and the uniform conditional second moment. This proves, unconditionally,
$$
 \|U_C-G_C\|_2\le C\sqrt L\, L^{-1/16},\qquad
 \|U_C-G_C\|_p\le C_p\sqrt L. \tag{7}
$$
The discrepancies are independent across cells in any one slab because the actual configuration at its start is product and the fresh inputs are independent. Across slabs their weighted sums with deterministic coefficients are martingale differences. Independence across slabs is unnecessary.
## 3. Saving a power in the path error

For each sufficiently large integer $n$ we claim
$$
 \|J_n-X_n\|_p\le C_p n^{H-1/128},\qquad p\ge 8. \tag{8}
$$
We give details with slack in the exponents. Let $p_s(j)$ be the rate-one symmetric continuous-time walk kernel. The discrete current decomposition is
$$
 J_n=\sum_j p_n(j)h(j)+\sum_j\int_0^n p_{n-s}(j)\,dM_j(s).
$$
Indeed the evolving height $h(j)+J_s^j$, where $J^j$ is the net current at $j$, has drift half its discrete Laplacian and slopes $1/2-\eta_s(j)$. The backwards kernel cancels that drift. Truncations converge by the walk tails and the bracket estimate.

We use the following elementary kernel estimates. For $r\ge2$, $r-1\le s\le r$, the $L^2(dx)$ distance between $p_s(\lfloor x\rfloor)$ and $g_r(x)$ is at most $C r^{-3/4}$, and their $L^2$ norms are $O(r^{-1/4})$. Indeed on $[-\pi,\pi]$ the difference of $e^{-s(1-\cos\xi)}$ from $e^{-r\xi^2/2}$ is bounded by $C(\xi^2+r\xi^4)e^{-cr\xi^2}$. The other periods in the Fourier series of the sampled Gaussian contribute exponentially little. Parseval gives $O(r^{-5/4})$ on the lattice and the interpolation costs $O(\|g_r'\|_2)=O(r^{-3/4})$. For a cellwise constant approximation $w_C$ equal to the mean of $g_r$ in each length $L$ cell the distance from either kernel, or from $g_s$, is at most $C L r^{-3/4}$ by the interval Poincaré inequality. We have
$$
 \max |w_C|\le C r^{-1/2},\qquad \sum_C L w_C^2\le C r^{-1/2}.
$$
For the initial term (6) averaged against $p_n$ costs $C_p n^{7/32}$. The cost of replacing $\sum p_n(j)B(j)$ by $\int g_n B$ is $O_p(1)$ in norm. Rounding the Brownian argument costs a bounded amount. For the density difference restrict first to $|x|\le n^{5/8}$, use the $L^2$ kernel estimate and $\|B(x)\|_p\le C_p\sqrt{|x|}$, giving $O_p(n^{-3/4}n^{5/8})$. Outside, the walk and Gaussian tails are smaller than any power by the exponential moment (for the walk use $e^{n(\cosh u-1)}$).

For the noise terms, put $r=n-k$ on slab $k$. Omit from both comparisons the slabs $k<n^{4/5}$ and $r<n^{4/5}$, charging $O_p(n^{1/5})$ in norm. In fact the bracket is bounded by $C\int (1+n-s)^{-1/2}ds$ over those slabs for the discrete integral, and by the analogous integrable singular kernel $(n-s)^{-1/2}$ for the continuum. The discrete integrand is bounded by one, so the $p$-jump term is also covered.

On retained slabs approximate both kernels by the constants $w_C$ above. Since $L\le C n^{1/4}$ and $r\ge n^{4/5}$, the relative $L^2$ error on the scale $r^{-1/4}$ is $O(n^{-3/20})$. The sum of squared errors is at most $C n^{1/2-3/10}$. This bounds the variances for both integrals and the deterministic bracket bound for the discrete error. Its bounded jumps give an $L^p$ norm of order at most $C_p(1+n^{1/10})$ by the jump estimate.

Compare the actual martingale with constant weights to the sum of the reflecting ones. In a group, at an internal bond distance $d$ from a deleted bond the integrands can differ only if influence came from a boundary in at most one time unit. This has probability at most $Ce^{-c d}$ by the ordered nearest-neighbor clock paths (at distance $d$ use $\sum_{l\ge d}2^l/l!$). At deleted bonds use the bound one on probability. The $L^{p/2}$ norm of the integrated squared difference of the unweighted integrands, summed over a cell, is therefore $O_p(\sqrt L)$ by Minkowski, summing $C_p e^{-c_p d}$ per group. The weighted total bracket has $L^{p/2}$ norm at most
$$
 C_p\sum_{k\ {\rm retained}} L^{-1/2}r^{-1/2}\le C_p n^{1/2-1/10}.
$$
Here $L\ge n^{1/5}$. The bounded jumps and the jump estimate again give the required saving. Here both reflecting and true compensated currents are integrated in the filtration of the clocks alone together with the initial bits. We do not reveal the coupled slab normal in that filtration.

Finally by (7) and Rosenthal, in a single retained slab the norm of the sum of $w_C(U_C-G_C)$ is at most
$$
 C_p r^{-1/4}
 \left(L^{-1/16}+(L/\sqrt r)^{1/2-1/p}\right)
 \le C_p r^{-1/4} n^{-1/80}.
$$
For the second term use $\sum |w_C|^p\le \max|w_C|^{p-2}\sum w_C^2$. Sum in quadrature over slabs by the discrete martingale square-function inequality and Minkowski. This gives $C_p n^{1/4-1/80}$, completing (8). All sums of integrals may first be cut off spatially and then passed to the limit in these same bounds.

Between consecutive integers the current oscillates by at most the number of central clock rings, and the Gaussian oscillation has bounded moments of every order by stationarity of increments and Gaussian continuity. Thus the supremum error on $[s,2s]$ has $p$-norm at most $C_p s^{H-1/128+1/p}$ for $s\ge1$. Fix $\delta=1/512$. For the event
$$
 F_s=\{\exists t\in[s,2s]\colon |J_t-X_t|>t^{H-\delta}\},
$$
we have $\mathbb P(F_s)\le C_N s^{-N}$ for every $N$, by choosing $p$ sufficiently large. We next ensure that a suitable bound still holds after payment for a long future survival.

## 4. Local tests and exceptional intervals

### 4.1. Local absolute continuity on the survival scale

Call a test local of size $L\ge 2$ if it is measurable in the restrictions of $W_0,W$ to $[-L,L]$ and $[-L,L]\times[0,L]$, respectively, and independent auxiliary randomness. Write $A(b,T)=\{X\le w\text{ on }[b,T]\}$ with $w$ from (2), using the whole space for an empty interval. For any such event $E$,
$$
 \mathbb P(E,A(b,T))\le C(1+L+b)^C\mathbb P(E)^{1/2}a_T,\qquad b,T\ge1. \tag{9}
$$
Resample these local Gaussian inputs independently, denoting their original contribution to (5) by $V_t$ and the copy by $V'_t$. The supremum norm of $V$ on all times has moments of every order bounded by a polynomial in $L$. To verify this, increments on $[0,2L]$ have variance bounded by that of the full increments by orthogonal projection, so a dyadic chaining sum gives $C_p(2L)^H$ in norm for the maximum (use $p>1/H$). For later times the initial term is bounded by the supremum of the Brownian motion stopped in space at both ends of the interval. The time derivative of the noise term there has $p$-norm at most $C_p\sqrt L\, t^{-5/4}$ by the Gaussian kernel derivative on $[t-L,t]$, integrable from $2L$ onwards. These estimates give continuous versions by the same integrals.

With probability at least $1/2$ the new supremum is at most $K=C(1+L)^C$. On $j\le\|V\|_\infty<j+1$ and this copy event the resampled path satisfies the wall with extra height $j+1+K$. The resampled path is independent of $E$ and the old $V$. Thus (2) bounds the left side of (9) by
$$
 C a_T\sum_{j\ge0}(1+b+j+K)^C\mathbb P(E,j\le\|V\|_\infty<j+1).
$$
Apply Cauchy–Schwarz. Case $b>T$ follows from $1/a_T\le C T^C$.

For any fixed $b,L$ and local $E$ the ratio
$$
 \mathbb P(E,\ X\le0\text{ on }[b,T])/a_T \tag{10}
$$
converges. To see it first use a finite list of Gaussian integrals of local deterministic $L^2$ functions. Under a real exponential tilt by a linear combination $Z$ of these integrals, the wall becomes $-\operatorname{Cov}(X_t,Z)$ and the multiplier is $\exp(\mathbb E Z^2/2)$. This is a bounded continuous wall by the estimate on $V$, so (3) gives convergence of every such Laplace transform. These are finite measures with uniformly bounded exponential moments in every fixed direction, hence they converge weakly by tightness and uniqueness of the Laplace transform. By (9) all limits are absolutely continuous with respect to the unconditional finite-dimensional Gaussian law (approximate null sets by open sets). Independent uniforms may be adjoined. Continuity sets formed by cylinder rectangles approximate every local event in unconditional probability. By (9) this approximation is uniform in the normalized measures, proving (10).

### 4.2. Localization of the coupling

For clarity we verify that the events used with (9) really can be localized. For $s\ge1$ and $L\ge C(1+s)^4$ we can approximate $J,X$ on $[0,2s]$ by local processes $J^{[L]}, X^{[L]}$ of size $L$, so that for every $N$,
$$
 \mathbb P\{J^{[L]}\ne J\text{ somewhere, or }
 \sup_{[0,2s]}|X-X^{[L]}|> L^{-1}\}\le C_N L^{-N}. \tag{11}
$$
For (5) restrict the white noises to the stated box. At every time the discarded variance is smaller than any inverse power of $L$ by the Gaussian spatial tail, also for the integrated initial term by Minkowski (use $|x|>L$). To pass to the supremum use a grid of mesh $L^{-16}$ and the increment bound from §4.1 on each mesh interval. The maximum oscillation costs $C_p(1+2s L^{16})^{1/p}L^{-16H}$ in $p$-norm. This proves the asserted probability by taking $p$ arbitrarily large.
For $J$ compute initially the bits in $[-L/2,L/2]$ using whole initial blocks, which fit in the input box. At each unit slab retain a smaller interval by losing $\lfloor L/(16\lceil 2s\rceil)\rfloor$ sites at each end. Generate clocks of the full cells contained in the old interval, and the independent connecting clocks there. Artificially reflect at the outer edges of this union. Wherever the old states agree in those cells the clocks agree exactly because the generating functions use only those starting cells. Any first failure of agreement inside the smaller interval needs a clock influence path from the omitted boundary of length at least half the loss, since the cell length is $O((1+s)^{1/4})$. The complete clock field on a slab has product Poisson law. The ordered path bound in §3 and a union bound over slabs and sites prove (11). This argument also covers the actual central current throughout the slab. The local construction can assign arbitrary outputs if a size is too small, as only the indicated sizes are used.

For dyadic $s$ we deduce the uniform weighted bound
$$
 \mathbb P(F_s,A(2s,T))\le C_N s^{-N} a_T\qquad(N>0). \tag{12}
$$
Indeed use $L_0=\lceil C(1+s)^4\rceil$, $L_i=2^i L_0$. A local error exceeding half the original threshold at $L_0$ has superpolynomially small probability by (8) with the path extension and (11). At successive sizes charge a mismatch of currents or a Gaussian difference larger than $2/L_i$ on $[0,2s]$. These local events have probabilities $O_N(L_i^{-N})$ by (11). Since $\sum_i2/L_i=4/L_0$, these events cover $F_s$ up to null sets by almost sure convergence. Apply (9) at each size, choosing the initial powers large enough to absorb every polynomial cost. The same successive-size argument for current mismatches alone shows that in (10) we may use the event $D'\cap S_b$, $D'\in\{\Omega,D\}$, for fixed $b$. More explicitly, replace $J$ up to $b$ by its local version, then bound the error in (10) by the sum of normalized mismatch probabilities from that size on. This sum tends to zero uniformly in $T$. The two initial bits already use local inputs.

## 5. Comparison and calibration

Set $D'=\Omega$ or $D$. Each fixed dyadic $b$ now gives a convergent ratio
$$
 \frac{\mathbb P(D',S_b,\ X\le0\text{ on }[b,T])}{a_T}. \tag{13}
$$
To replace this mixed test by $D'\cap S_T$ we need a uniform error estimate. Fix first a large dyadic $R$, then $b\ge 2R$ dyadic and $T\ge b$. Either event requires current survival to $b$. Above $b$ it requires one of the two survivals. If a block $[s,2s]$ with dyadic $R\le s\le T$ fails the comparison in §3, use the **last** such block. Whichever survival is imposed, the Gaussian wall $w$ holds on $[2s,T]$ since all later blocks are good. The normalized cost over these alternatives is $O_N(R^{-N})$ by (12), including when the last block extends beyond $T$.

If no block fails, either event implies $A(R,T)$. A difference of the two events requires a block $I=[s,\min(2s,T)]$, $b\le s\le T$ dyadic, on which $X$ exceeds $-w$ somewhere. Under $A(R,T)$ the chance of this is at most $C s^{-\delta}$ by (1), lowering the wall by $2(2s)^{H-\delta}$ on that block. Sum the geometric series and use (2). Therefore the absolute difference of the two probabilities divided by $a_T$ is bounded by
$$
 C_N R^{-N}+C(1+R)^C b^{-\delta}.
$$
First choose $R$, then $b$. By (13) this proves convergence to finite limits
$$
 \frac{\mathbb P(S_T)}{a_T}\longrightarrow l,\qquad
 \frac{\mathbb P(D,S_T)}{a_T}\longrightarrow l_D.
$$
In particular this step does not equate Gaussian survival at zero starting at time zero with lattice survival.

For calibration put $M_T=\sup_{0\le t\le T}J_t$. Each strict record costs one right jump when the current equals its maximum and the central state is 10. Reversing the stationary segment at a deterministic time $u$ maps the record test to $S_u$, with the central pair now initial. This uses reversibility of the interchange clocks and product law. The jump compensator thus gives, as in Zhang and Cui,
$$
 \mathbb E M_T=\tfrac12\int_0^T\mathbb P(D,S_u)\,du.
$$
By summing the $L^p$ dyadic path estimates after (8) with $p$ large, $\mathbb E\sup_{[0,T]}|J-X|=o(T^H)$. Consequently $\mathbb E M_T\sim m_X T^H$ with $m_X=\mathbb E\sup_{[0,1]}X>0$. The integrand is nonincreasing. Difference quotients on $[T,(1+\epsilon)T]$ and $[(1-\epsilon)T,T]$, followed by $\epsilon\downarrow0$, give
$$
 \mathbb P(D,S_T)\sim 2H m_X T^{H-1}.
$$
By (4) this forces $l_D>0$, and $l\ge l_D$. Finally
$$
 \boxed{\displaystyle \lim_{T\to\infty}T^{3/4}\mathbb P(S_T)
 =2H m_X\,l/l_D \in(0,\infty).}
$$
The two ratios characterize the prefactor. No independence of the current increments or of the approximation error from future persistence has been assumed.
