# From the four-mode moment bound to the positive steady state

This appendix specializes the argument of [issue 870](https://github.com/OpenRSI-Foundation/physics-commons/issues/870) to four modes. It includes the steps needed for [the main proof](proof.md), so a review of this case does not require a verdict on the general result. The useful feature of four modes is that each interior site has its own adjacent bath.

## A. State space and occupation limits

Use all four doubled angles after removing the common velocity, with coefficients as in Section 1 of the main proof. Their successive differences have precisely the law on the card, since reversing the sign of one angular Brownian motion preserves its law. Allow the two interior actions to vanish and retain the angles there. The bath actions stay strictly positive.

Here are details on lifetime. Until a cutoff, an interior coordinate is its initial value times $\exp\int r_j\,ds$, with $r_j=2\sum_{k\sim j} I_k\sin(\alpha_j-\alpha_k)$. On $S\le N$, for $0<a<3$ a bath satisfies
$$
 LB_i^{-a}\le -a\gamma T_i(3-a)B_i^{-a-1}/4+C_{a,N}B_i^{-a}.
$$
Stopping also at $B_i=\delta$ for either bath and applying Gronwall to the sum of the inverse powers makes the probability of hitting this lower cutoff before a fixed horizon and the upper exit tend to zero with $\delta$. The expected stopped total action is at most $S(0)+\gamma T_*t$. Hence the probability of an upper exit by $t$ tends to zero as $N\to\infty$. Local Lipschitz uniqueness, localization and continuous dependence give a conservative Feller process, also at interior zeros. The estimates are locally uniform in the starting point.

From a positive start the time averages of the transition laws on this extended space are tight. The upper tail follows from (1). For the lower bath tails use $a=1$ in the same generator calculation without the upper cutoff. Since $|r_i|\le2A_i$ at a bath,
$$
 LB_i^{-1}\le -\gamma T_i B_i^{-2}/2+
           (2+2\gamma)A_i/B_i+\gamma B_i
 \le -\gamma T_i B_i^{-2}/4+C(1+S^2).
$$
Stopping first, using (1) on the positive error and then Fatou on the loss gives bounded mean $B_i^{-2}$ in the time averages over $t\ge1$. The angles are compact. Each subsequential weak limit $\mu$ as $t\to\infty$ is invariant by the Feller property and the time shift of the averages. It has finite exponential moments by (1) and lower semicontinuity. For each interior $j$, convergence of the averages of $r_j$ follows from continuity and uniform integrability. Thus
$$
 \int r_j\,d\mu
  =\lim_{k\to\infty}\frac{\mathbb E\log I_j(t_k)-\log I_j(0)}{t_k}\le0 .
$$
Indeed $r_j$ is integrable over finite horizons and Jensen bounds the expected log by $\log(S(0)+\gamma T_*t_k)$.

## B. A pathwise density argument

We give the noise facts used below. At a bath set $c_i^2=\gamma T_i/2$ with $c_i>0$ and use $2\sqrt{B_i}/c_i$ as radial coordinate. The noise in it is additive with coefficient one. The angular noise coefficient $\sigma=\sqrt{\gamma}g(A_i)$ is continuously differentiable in time since the interior action is. Its integral against Brownian motion $W$ equals $\sigma(t)W_t-\int_0^t W_s\dot\sigma(s)\,ds$. On subtracting the additive paths and $\sigma W$ the remaining equations form an ODE, with $\dot\sigma=\sqrt\gamma g'(A_i)A_i r_{\rm near}$. On the open set of driving paths that stay in the bath chart up to the terminal time, the solution depends continuously differentiably on the driving paths in the uniform norm. This follows by the parameter dependence theorem for ODEs since $g$ is $C^2$. This path construction agrees almost surely with the SDE.

Equivalently one can locally vary the continuous bath state paths with their initial values fixed. Solve the interior equations, recover the additive paths by subtracting initial coordinates and drift integrals, and recover the angular paths by integrating $1/\sigma$ against the angular increment minus drift. The integral is again defined by parts. These inverse operations are continuously differentiable, and compose to the identity by the product rule or by approximation with smooth paths. Every smooth positive choice of bath paths used below is attainable by continuous driving paths. Work in continuous lifts of the angles.

We use the following consequence of a surjective derivative of an endpoint map. Choose as many piecewise linear driving directions as output coordinates, with images forming a basis, by density. Orthonormalize in the Cameron–Martin inner product. Brownian motion decomposes along them into independent standard Gaussian coordinates and an independent remainder. For piecewise linear directions the coordinate projections are continuous functions of finitely many path increments. The remainder has full support on the complementary subspace, by full support of Brownian motion on continuous paths starting at zero. In a product neighborhood of the given path the inverse function theorem in the finite coordinates gives a change of variables for each remainder. Thus the output law restricted to that neighborhood has a density. By shrinking the neighborhood it also dominates a positive multiple of volume on a common ball about the given output, since the determinant is bounded above there, the Gaussian density is bounded below and the remainder neighborhood has positive probability. This conclusion holds inside any neighborhood of the given path. Countably many charts suffice by separability.

## C. Each missing interior site grows transversely on average

Condition an invariant law of finite first moment on a fixed pattern of zero actions of positive probability. This preserves invariance because patterns cannot change. Suppose a particular interior action vanishes. Write $y$ for its angle and $X$ for all active sites in absolute coordinates. The active sites are autonomous. The bath adjacent to the missing site evolves independently of the other active paths for fixed initial data, with angular noise $\sqrt\gamma$ and radial bath drift $\gamma(T_i-B_i^3)$. With $B,\beta$ denoting this bath and $U,\xi$ the other neighbor, the passive equation is
$$
 \dot y=2B\cos(y-\beta)+2U\cos(y-\xi),
 \qquad r=2B\sin(y-\beta)+2U\sin(y-\xi).
$$
The second term is zero if the other interior site is also missing. The time-one circle map $F$ at fixed active paths is an orientation-preserving diffeomorphism with $\log F'(y_0)=-\int_0^1 r(s)\,ds$.

Condition on the initial data and the other active paths. The endpoint of the direct bath together with $y(1)$ has a density by B. Indeed variation of the bath with compact time support changes the final passive angle by integrating against a positive scalar propagator times the vector $(2\cos(y-\beta),2B\sin(y-\beta))$, never zero. Varying the two terminal bath coordinates freely supplies the remaining rank. By mixing and disintegrating, stationarity now gives an angle density $\rho_X$ for the conditional law $\nu_X$ of $y$ given $X$. More explicitly, any set with angle-null sections at final active states has zero probability by Fubini over the two bath coordinates and angle at a fixed other endpoint, followed by averaging. One may restrict to the full-measure set of active states where those sections are null.

Given $X_0$ and the future active noises, $y_1$ has law $F_\#\nu_{X_0}$. Given only $X_1$ the mixture is $\nu_{X_1}$. Almost surely the former law is absolutely continuous with respect to the latter, by the densities and zero expected mass on $\{\rho_{X_1}=0\}$. The log density ratio sampled at $y_1$ is
$$
 Z=\log\rho_{X_0}(y_0)-\log\rho_{X_1}(y_1)-\log F'(y_0).
$$
Its negative part has expectation at most $1/e$ by $-s\log s\le 1/e$. The last term is integrable. The difference of the two identically distributed finite log densities therefore has integrable negative part and expectation zero. To see this, clip both variables to $[-N,N]$. The two parts of the clipped difference increase separately to the corresponding parts, and have equal means. Consequently
$$
 \int r\,d\mu=\mathbb E\,{\rm KL}(F_\#\nu_{X_0}\,\|\,\nu_{X_1})\ge0
$$
where here $\mu$ denotes the conditioned stationary law.

If equality holds, fix a typical initial active state and other active history for which $F_\#\nu_{X_0}=\nu_{X_1}$ for almost all direct bath paths. Two controlled paths ending at the same bath endpoint must give the same pushforward. Otherwise disjoint weak neighborhoods of their pushforwards would each be attained on a path neighborhood whose endpoint law dominates volume on a common ball by B, applied just to the bath endpoint. The same measurable function of that endpoint would then take values in both disjoint sets almost everywhere on the ball.

Keep the bath endpoints fixed. Take smooth positive bath paths of vanishing integrated action, joining the prescribed ends in shrinking collars. Compare with paths having in addition a nonnegative smooth pulse of integral one immediately after the first collar, with $\beta=0$ on its support, also shrinking to time zero. The two limiting passive maps are $R$ and $R\circ K$, where $R$ is evolution with only the other neighbor and $K$ is the unit flow of $\dot y=2\cos y$. Indeed the other path is bounded, hence negligible during the pulse. Reparametrizing by integrated pulse action gives $K$, with errors tending uniformly to zero by Gronwall since the integrated Lipschitz constants stay bounded. As $R$ is invertible, $\nu_{X_0}$ must be invariant under $K$. This contradicts its density, because $\sin y$ strictly increases except at the two fixed points. Thus $\int r\,d\mu>0$ on the chosen pattern.

On a pattern where the chosen coordinate is positive, the mean of its $r$ is zero by stationarity of $\log I$ and integrability of its increment, using the same clipping argument. For each interior site, A now rules out any pattern of positive mass on which that site is missing. Projection yields a stationary probability in the required positive sector.

## D. Positive transitions and convergence

For a positive trajectory use $q_j=(\log I_j,\alpha_j)$ at the two interior sites. Each directly driven bath influences just its own interior velocity. In log-action and angular coordinates the Jacobian of this contribution is
$$
 2B_i\begin{pmatrix}
 -\sin d&-\cos d\\
 \cos d&-\sin d
 \end{pmatrix},\qquad d=\alpha_i-\alpha_{\rm near}.
$$
Its determinant is $4B_i^2$. Thus variations of both baths with compact time support give a surjective derivative of the terminal interior pair. In the linearized equation the block diagonal input matrix and the fundamental solution are invertible at every time. A covector annihilating all variations must annihilate their product identically. Add terminal bath variations to obtain surjectivity of the whole endpoint. This proves absolute continuity by B.

For every prescribed positive endpoint and time one can reach the endpoint by smooth positive bath paths. Prescribe smooth interior paths joining the states. Match their first derivatives at the two ends to the velocities given by the specified full states. Such paths exist by cubic interpolation in the lifted coordinates. At each time subtract the self and other interior contributions from the required velocity, leaving the pair $(u_j,v_j)$. The bath is reconstructed by
$$
 B_i e^{\mathrm i\alpha_i}=e^{\mathrm i\alpha_j}(v_j-\mathrm i u_j)/2.
$$
Both residual pairs are nonzero at the ends. To avoid zeros in between, perturb each of the four interior coordinates by $(a+bt)s(t)$ with independent parameters and $s$ smooth, positive on the open time interval and vanishing to second order at both ends. At every interior time these parameters span the values and first derivatives. Each residual pair is thus a submersion in the parameters, since its dependence on its own velocity is the identity. Its zero set in parameters and time has codimension two. Its projection onto the parameter space has measure zero by Sard's theorem in countably many charts. Avoid both exceptional projections. The reconstructed bath paths are then smooth and positive with the required endpoints. The lower density assertion in B at each endpoint and a countable cover prove equivalence to volume. Projection to the relative angles preserves equivalence.

For completeness, let $\pi$ be a stationary probability on the positive sector and $P$ its time-one transition kernel. Equivalence to volume implies $P(x,\cdot)\sim\pi$ for every $x$. For a probability with density bounded by $K\ge1$ relative to $\pi$ this bound persists under iteration. Let $d$ be its total variation distance to $\pi$ in the supremum-over-sets convention. The positive and negative parts of the signed difference both have mass $d$. If $d\ge\delta>0$, normalize these parts to probabilities and couple them independently. Their product law is bounded by $(K/\delta)^2\pi\otimes\pi$. For every pair the overlap
$$
 b(x,y)=1-\|P(x,\cdot)-P(y,\cdot)\|_{\rm TV}
$$
is positive. It is measurable by using a countable generating algebra. Choose $\epsilon>0$ so that $\{b<\epsilon\}$ has $\pi\otimes\pi$ measure less than $(\delta/K)^2/2$. The product coupling therefore averages at least $\epsilon/2$ of overlap. Integrating the difference of the kernels against it shows that the next distance is at most $d(1-\epsilon/2)$. Hence $d\to0$. Truncation and contraction give convergence from any absolutely continuous probability, thus from every point after one step. Contraction covers fractional times. Integrating over any second invariant law proves uniqueness. This is the regular-transition principle used in [issue 870](https://github.com/OpenRSI-Foundation/physics-commons/issues/870).
