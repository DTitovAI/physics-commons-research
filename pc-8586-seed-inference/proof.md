# Which seed fractions survive growth, selection and noisy mass measurements?

[PC-8586](https://openrsi.foundation/openrsi-physics/commons/p/PC-008586/)

## Answer and scope

There is no universal accuracy, even with infinitely many detections. Without growth and delay restrictions the whole light/mixed/heavy simplex can be invisible. Given physical and detector restrictions there is a sharp inverse problem with observable certificates for **every** linear contrast. There is a necessary and sufficient identifiability test over unrestricted distributions on a history space. Even when the test passes, inference need not have a power-law rate. For two separated reachable bands and Gaussian measurement, we derive the exact leading minimax exponent as a function of the retained measurement window. A fixed one-sided threshold and a fixed bounded window have different exponents.

These are population and sampling statements. No response matrix, measured catalogue, specified growth prior, event-rate normalization or mission duration is supplied in the question. Numerical examples below are controlled experiments. Rates count retained independent events.

### 1. What can be erased before detection

A history $x$ includes both birth labels, initial masses, integrated growth, spins, redshift, pairing history and the **common** delay to coalescence. One possible constraint is
$$\log m_i=\log m_{i,\rm pair}+\int_0^\tau g_i(t)\,dt,\qquad 0\le\tau\le T(z).$$
Impose seed-to-pair growth restrictions too. A coupling of spins to growth or of the two accretion paths belongs in this history set. The intrinsic measure $\mu$ is for merging systems in the chosen source population, with any source-time to observer-time conversion specified in defining it. Use $h=(0,1/2,1)$ on LL, mixed and HH to count heavy components. With the mixed indicator $j$ this recovers HH as $E h-E j/2$ and LL as $1-E h-E j/2$. A binary fraction and a component fraction differ.

As a possible history class take $z\simeq10$, final masses $50000,50000$ in solar units, seeds $100,10000$ at pairing, effective e-folding times at least 45 Myr, independent rates down to zero and a common 300 Myr available. Each light component needs about 279.66 Myr at maximum growth, each heavy one 72.42 Myr. All labels can end at exactly the same state if the spin ranges overlap. The construction persists on a neighbourhood of the masses. Take any common distribution there and mix labels at will. Any instrument depending only on the final state gives the same catalogue and detection probability. Even knowing the number missed does not help. Minimax absolute component-share error is then exactly $1/2$ by the two endpoints and the constant estimate $1/2$. This is an admissible illustration if formation is early enough and this growth is allowed, not a claim about duty cycles. Cutting available growth to 100 Myr under the same assumptions excludes both light components. Ratios may force mixed pairs if the two final masses lie in different exclusive regions. Spin information helps only if it changes reachable histories or the calibrated response.

### 2. Exact recovery sets

Write $K(dy|x)$ for the joint probability of retention and reported data $y$ given $x$. Include masses, ratio, redshift-distance errors, spin uncertainties, orientations and triggering on the same noisy data as used for inference. Let $s(x)=K(Y|x)$ and $Z=\int s\,d\mu>0$. Conditional on sample size the law is $D=K\mu/Z$. For a calibrated absolute merger rate add the rate constraint instead of discarding it. Repeated images must be grouped into independent events or a different sampling model used.

For clarity take compact history space, continuous $h$ (discrete labels), weakly continuous response with continuous $s$, and compact reported space or its compactification. Require $Z\ge z_0>0$ or take the union over $z_0\downarrow0$. Allow finitely many population constraints $\int g_i\,d\mu\le0$ with continuous $g_i$, including $z_0-s$. For example a fixed bound on missing mass can use a tagged blind stratum. Arbitrary pointwise physical constraints can be imposed by the choice of history space. For each **common** nuisance law do the following separately and take the union over permitted laws. Mixing different common parameters event by event can give spurious solutions.

For any scalar contrast $h$ take all probability measures with the stated constraints and
$$\int (K(\cdot|x)-s(x)D)\,d\mu(x)=0.$$
The lower and upper endpoints of $\int h\,d\mu$ are sharp. Conditional on feasibility the upper one is exactly
$$
\inf_{\lambda_i\ge0,\,v\in C(Y)}
\max_x\{h(x)-\lambda\cdot g(x)+K^*v(x)-s(x)D(v)\},
\quad K^*v(x)=\int v\,dK(\cdot|x).
$$
Negate $h$ for the lower one. Indeed on the compact convex probability simplex infimizing the integrated expression over multipliers gives the objective on feasible laws and minus infinity elsewhere. The affine continuous minimax theorem interchanges sup and inf. Equivalently, for any test level above the primal maximum each measure admits a multiplier giving strictly less than the level. A finite subcover by continuity and finite-dimensional separation of the resulting compact convex payoff vectors from the upper orthant at that level give one convex combination working for all measures. The maximum for fixed multipliers occurs at a point. Every feasible measure is a generating population, so all intermediate values occur for a fixed law. For $J$ measured bins there are $J-1$ independent equalities at most. Matching these functions, the $q$ constraint functions and the objective by convex combinations needs at most $J+q+1$ histories by Carathéodory. This yields finite witnesses even when the physical space is continuous. On a finite grid this is a linear program. Certified gridding requires outer errors on the functions.

For noiseless labels of the final state and positive selection conditional on that state, the marginal is proportional to $D/s$. Pointwise maximization over reachable labels followed by averaging with that marginal is precisely the visible case of [submission 3930](https://github.com/OpenRSI-Foundation/physics-commons/issues/3930). With measurement scatter, applying inverse selection weights to reported masses can fail. For instance two pure histories with columns $(.36,.04)$ and $(.12,.68)$ have efficiencies .4 and .8. Intrinsic heavy share .30 gives detected heavy share .46154 and reported bin-two share .44615. Normalizing the inverse matrix applied to the two reported frequencies returns .30 at population level.

**Criterion for all populations.** Drop population constraints and require only $Z>0$ with some detectable history. For nonconstant $h$, its mean is identifiable for every population iff **both** $1$ and $h$ are in the uniform closure of $\{K^*v:v\in C(Y)\}$. Indeed equal catalogues amount to $K\nu_1=K\nu_2$ for suitably scaled positive measures, and the two means are ratios $H(\nu)/M(\nu)=\nu(h)/\nu(1)$. Membership forces both integrals to agree. Conversely for any signed $\sigma$ with $K\sigma=0$, compare its Jordan parts after adding the same $t\eta$ to each, with $\eta$ any detectable probability. Equality of ratios for all $t>0$ gives from the linear coefficient
$$H(\sigma)=H(\eta)M(\sigma).$$
There are at least two such means, by mixing one detectable law with point masses at varying $h$. Thus $H(\sigma)=M(\sigma)=0$. Separation of a closed linear subspace of continuous functions by a signed measure proves necessity. In bins this is simply two row-space tests. The constant contrast is always identified. With shared unknown calibration one must still compare laws across calibrations.

### 3. Finite catalogues

For $J$ bins and any observed frequency vector, intersect the simplex with simultaneous intervals of half-width $\sqrt{\log(2J/\beta)/(2n)}$ about it. By Hoeffding and a union bound this covers the true vector with probability at least $1-\beta$. Each endpoint constraint on $D_j$ becomes linear on multiplying by $Z$. Project as above. These intervals are conservative. A sharper design question is whether fractions at most $l$ can be distinguished from fractions at least $u>l$.

For fixed law and convex history restrictions as above with $Z\ge z_0$, the two attainable catalogue sets are compact convex (rescale by $1/Z$, or interpolate with selection-adjusted weights). Suppose both nonempty and all bin probabilities positive. Maximize affinity $\sum_i\sqrt{p_iq_i}$ over the two sets, obtaining $p_*,q_*$ and $\rho$. The minimax larger of the two error probabilities obeys
$$
(1-\sqrt{1-\rho^{2n}})/2\ \le e_n\le \rho^n.
$$
Indeed with $w_i=\sqrt{q_{*,i}/p_{*,i}}$, directional derivatives at the maximum give $p\cdot w\le\rho$ and $q\cdot(1/w)\le\rho$. Compare the product of the $n$ weights to one. Markov bounds both errors. For the lower bound restrict to the maximizing pair, use product affinity and Cauchy-Schwarz on the difference of square roots times their sum to bound total variation. This adapts the convex testing method of [Goldenshluger, Juditsky and Nemirovski](https://arxiv.org/abs/1311.6765). With a nonconvex union one can still use feasible pairs for lower bounds and convex hulls for conservative tests. In the two-column example $l=.2,u=.5$ gives bin-two probabilities .35 and .60 at the nearest endpoints, $\rho\simeq.96816$, and 93 detections suffice for this test at .05 maximum error. This example assumes the two columns are known.

### 4. A sharp answer when the channel is informative but severely blurred

Here is a solvable experiment without fixed within-channel templates. Restrict to a stratum where a calibrated discriminant $x$ (for instance log mass in units of its error after conditioning on redshift and spins) is reachable on
$$S=[-B,-a]\cup[a,B],\qquad 0<a<B,$$
negative for light and positive for heavy. Allow every distribution on this support. One realization has equal-mass LL and HH systems, so the heavy share is the probability of the right band. Conditional on $x$, the readout is $y=x+N(0,1)$, retained on $W_n=[u,u+L_n]$ with fixed $u$, $L_n=L_0(\log n)^\gamma$, $L_0>0$, $0\le\gamma\le1/2$. Alternatively take $[u,\infty)$ or the whole line, both assigned $\gamma=1/2$. Assume no further informative coordinates. This is an effective response experiment, not a claim that LISA triggers on a single noisy mass. Reachability and response must be checked before applying the result. It also gives hard subexperiments for larger classes which contain these populations with no extra information.

Let $R_n$ be the minimax expected absolute error for the intrinsic heavy share over all those distributions from $n$ conditionally iid retained measurements. With natural logarithms,
$$
\boxed{\displaystyle
\lim_{n\to\infty}\frac{\log(1/R_n)}{\log n/\log\log n}
=\frac{\log((B+a)/(B-a))}{4(1-\gamma)}.}
$$
Infinite-data uniqueness alone misses the factor of two between a fixed window and a threshold. Indeed equality of conditional densities gives equality up to scale of entire Gaussian convolutions on an interval, hence everywhere, then normalization and nonvanishing Gaussian Fourier transform identify the law. Without a positive gap, allowing concentrated light and heavy populations arbitrarily close to zero from either side gives total variation arbitrarily small for fixed $n$ by continuity, so the minimax error is $1/2$.

**Upper bound.** Write $\phi$ for the standard normal density, $\nu(dx)=e^{-x^2/2}\mu(dx)/Z$. The detection probability has a uniform positive lower bound by compactness and a fixed retained subinterval. The density on the window equals $\phi(y)\int e^{yx}d\nu$. We want the ratio of the $\nu$ integrals of
$$g_1=e^{x^2/2}{\bf1}_{x>0},\qquad g_0=e^{x^2/2},$$
whose denominator is $1/Z\ge1$. Put $r_*=(B+a)/(B-a)$. For any $1<r<r_*$ each function admits degree-$k$ approximation with error at most $C_r r^{-k/2}$ on $S$ and sum of absolute coefficients at most $\exp(O(k))$. To see this write $g_1=(e^{t/2}+x e^{t/2}/\sqrt t)/2$ for $t=x^2$. On $[a^2,B^2]$ approximate both analytic factors by polynomials of degree $\lfloor(k-1)/2\rfloor$. For $c=(B^2+a^2)/2$, $d=(B^2-a^2)/2$, the substitution $t=c+d(z+1/z)/2$ stays in the right half-plane for $1/r\le|z|\le r$. Cauchy's estimate bounds the Laurent coefficients by $C_r r^{-|j|}$. Pairing opposite powers gives the Chebyshev series, with exponentially bounded monomial norms by the three-term recurrence on the fixed rescaled interval.

Fix $0<\delta<1$ and choose
$$ k=\left\lfloor\frac{(1-\delta)\log n}{2(1-\gamma)\log\log n}\right\rfloor.$$
Work on $I=[u,u+L]$ with $L=\min(L_n,\sqrt k)$, using $L=\sqrt k$ for unbounded windows and $u=0$ on the full line. Then $\log L=(\gamma+o(1))\log k$ and $L$ is bounded below. For a polynomial $p=\sum p_jx^j$ as above let $p_j=0$ beyond $k$. Take a polynomial $Q$ with
$$\int_I Q(y)y^j\,dy=j!p_j,\qquad j=0,\ldots,2k.$$
Specifically for the orthonormal shifted Legendre basis $P_i$ through $2k$ take $Q=\sum_i P_i\sum_{j\le k}j!p_j[y^j]P_i$. The identity follows by expanding each monomial. By the Legendre recurrence on $2(y-u)/L-1$, $|[y^j]P_i|\le e^{O(k)}L^{-j}$ (expand in $y/L$ with bounded shift), and $\sup_I|P_i|\le e^{O(k)}$. Thus
$$\|Q\|_\infty\le e^{O(k)}k! L^{-k},$$
since $j!L^{-j}$ is log-convex with maximum at an endpoint and $L\le\sqrt k$.

Average ${\bf1}_I(y)Q(y)/\phi(y)$ over the **original retained count** $n$. Its standard deviation is at most $n^{-1/2}e^{O(k)} k! L^{-k}$ since $1/\phi\le e^{O(k)}$ there. Its bias relative to $\nu(p)$ is bounded by
$$e^{O(k)} k! L^{-k}L^{2k+1}/(2k+1)!$$
from Taylor's remainder for $e^{xy}$, absorbing the integration length and fixed constants. The first error is $n^{-\delta/2+o(1)}$ and the second is at most $\exp(-(\tfrac12+o(1))k\log k)$. Truncate the estimated denominator below at one and the ratio to $[0,1]$. Absolute error is bounded by the sum of the two integral errors since the true ratio lies in that interval. The approximation error dominates. Let $\delta$ decrease to zero and $r$ increase to $r_*$.

**Matching lower bound.** Choose $k$ as above replacing $1-\delta$ by $1+\delta$, rounding up to a multiple of four, and write $k=2m$. For $\theta$ uniform on $[0,\pi]$ set $t=c+d\cos\theta$. Define a signed measure by putting weights
$$\pm e^{t/2}\cos(m\theta)/\sqrt t\quad\text{at }\ \pm\sqrt t$$
and averaging over $\theta$. Its Jordan masses are equal and bounded above and away from zero independently of $m$, since each side is parametrized injectively and the average absolute cosine is $2/\pi$. Normalize its two parts separately to probabilities $\mu_+,\mu_-$. Their difference tilted by $e^{-x^2/2}$ annihilates all powers through $k$. Even powers cancel and odd powers give cosines of order $m$ against polynomials in $\cos\theta$ of degree at most $m-1$.

The share difference is at least $c_0 r_*^{-m}/\sqrt m$ for sufficiently large even $m$. It suffices to bound the order-$m$ cosine integral of $e^{t/2}/\sqrt t$. Use
$$e^{t/2}/\sqrt t=\pi^{-1/2}\int_{-1/2}^\infty (v+1/2)^{-1/2} e^{-vt}\,dv.$$
The cosine coefficient of $e^{-vt}$ is nonnegative for even $m$ for every real $v$, by the exponential series and cosine powers. Interchange is justified by $a>0$. On $v\ge1$ compare the weight with $\sqrt{2/3}\,v^{-1/2}$. The omitted $[0,1]$ part in the corresponding representation of $t^{-1/2}$ has coefficient $O(C^m/m!)$ by Taylor truncation and orthogonality. Finally
$$t=\tfrac14(B+a)^2(1+q e^{i\theta})(1+q e^{-i\theta}),\qquad q=1/r_*.$$
In the product of inverse square root binomial series all terms for the same Fourier mode have the same sign. Its absolute coefficient is at least $2\binom{2m}{m}4^{-m}q^m/(B+a)$, as required by Stirling's formula.

Write $f_\pm$ for the raw convolution densities. For $j=k+1$ moment cancellation gives
$$|f_+-f_-|\le 2\phi(y)e^{B|y|}(B|y|)^j/j!,\qquad f_-\ge e^{-B^2/2}\phi(y)e^{-B|y|}.$$
For conditional densities $p_\pm$ on $W_n$, the chi-square divergence is at most $Z_-/Z_+^2$ times $\int_{W_n}(f_+-f_-)^2/f_-$, because centering $f_+/f_-$ under $p_-$ reduces squared error relative to the constant one. Thus it is bounded by $e^{O(k)} L_n^{2j}/(j!)^2$ for the finite windows. On the whole line or a half-line it is at most $e^{O(k)}/j!$ since $\phi(y)e^{3B|y|}\le C e^{-y^2/4}$ and the even moment integral is at most $C^{j+1}j!$. In either case $n\chi^2\le n^{-\delta+o(1)}$. Product chi-square is $(1+\chi^2)^n-1$, so product total variation tends to zero. Integrating both absolute errors against the common part of the product measures gives worst risk at least half the share difference times one minus total variation. Let $\delta\downarrow0$ to match the claimed exponent.

### 5. Interpretation and antecedents

The physical motivation is [Volonteri et al.](https://arxiv.org/abs/2110.10175). [Toubiana et al.](https://arxiv.org/abs/2106.13819) study inference with mixing scenarios. [The high-redshift lensing analysis](https://arxiv.org/abs/2607.03345) motivates including selection and propagation in the forward law. The joint delay test and noiseless visible frontier are prior contributions of [3930](https://github.com/OpenRSI-Foundation/physics-commons/issues/3930). Polynomial moment methods and matching indistinguishable mixtures have substantial antecedents, including [Wu and Yang](https://arxiv.org/abs/1807.07237). The contribution here is the response-level answer for uncertain histories and the matching window-dependent asymptotic for an arbitrary within-band distribution and intrinsic share. Section 4 requires a known positive separation and calibrated scatter. A parametric population, correlated event process, informative rates or a different response need their own analysis. The implementable starting point in those circumstances is to specify admissible joint histories and forward probabilities, then test the ranges and alternatives in Sections 2–3.

**Related statistical results located in the comparison check.** [Nguyen, Le, Bariletto and Ho, Local Latent Recovery in Infinite Gaussian Mixtures](https://arxiv.org/abs/2612.13478), in particular Theorem 2(b) and the discussion after Theorem 6, give a separated-block bound and near-polynomial recovery theory for full observations, with constants in rate exponents not generally optimized. Thus the scale $\log n/\log\log n$ in full-data log risk has a direct antecedent. [Tai and Aragam, Learning Mixtures of Gaussians with Censored Data](https://proceedings.mlr.press/v202/tai23a.html) study recovery of finitely many Gaussian components under censoring. Here the target is one block mass with arbitrary mixing within two prescribed bands, the likelihood is normalized on retention, and the exact leading constant varies with the width exponent of the window. We claim neither the general near-polynomial order nor the idea of recovering censored Gaussian mixtures as new.

### 6. End-to-end merger catalogue stress test

At $z\simeq10$ take four source cells with masses in solar units $(5000,5000)$, $(90000,5000)$, $(50000,50000)$, $(90000,90000)$, overlapping spin ranges and the seed and growth conventions of Section 1. The mass pairs include both total-mass and mass-ratio information. Let intrinsic cell weights be $(.2,.3,.4,.1)$ and detection efficiencies $(.2,.5,.75,.6)$. Given detection, report the true cell with probability .85 and draw a uniformly random cell otherwise. These are specified mock inputs, not an estimate of mission performance.

With at most 180 Myr for common growth, $100\exp(180/45)$ is between 5000 and 50000 and the heavier seed can reach 90000. Only LL, mixed, HH and HH respectively are possible, hence heavy share .65. Allow 300 Myr and the light seed can reach 50000 but not 90000. Now the third cell permits every label and the sharp result is $[.25,.65]$ with **exactly the same** reported law. The missing label information is in the growth history. Multiplying detections cannot remove this width.

For illustrative observed cell counts $(88,241,442,109)$ the simultaneous 95 percent construction of Section 3 gives ranges about $[.506,.830]$ and $[.140,.830]$, respectively. For counts $(874,2370,4410,1146)$ matching the expected frequencies at 8800 detections, the ranges are about $[.602,.703]$ and $[.214,.703]$. The script subtracts the uniform floor and divides by .85, then intersects the resulting box for the true selected-cell probabilities with their simplex. At a vertex all but at most one coordinate are endpoints. Dividing by efficiencies and renormalizing maps any segment to a segment, so checking its vertices attains both extrema of this confidence procedure. The confidence bound is conservative and assumes the specified confusion matrix and physical restrictions.
