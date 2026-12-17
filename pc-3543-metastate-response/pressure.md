# A dimension-free pressure test

This supplements [the reconstruction and fluctuation argument](proof.md). Take the same hypotheses, using the almost-sure finite-resampling formulation (1) of covariance. In this note the unperturbed kernels are translation covariant, supported on Gibbs states, and in the even version supported on symmetric Gibbs states. The test concerns the **uniqueness of a metastate**, a sufficient condition for a common pure self-overlap. It is not asserted necessary for the latter.

For one allowed cluster $S$ and any bounded continuous function $f$ of finitely many coupling coordinates use the added log weight
$$
 t\sum_{x:\ x+S\subset V} f(\tau_x J)\sigma_{x+S},
 \qquad (\tau_x J)_X=J_{x+X}.
$$
The disorder field exists on the entire lattice. Let $p(t)$ be the limit of the expected log partition function per site in cubes with free boundaries. The disorder distribution is held fixed, and the perturbation need not preserve independence of the resulting effective interactions.

**Claim.** The set of values
$$ a(\kappa)=\mathbb E_\nu[f(J)\rho_J(\sigma_S)] $$
on covariant metastates of the unperturbed system is exactly $[p'_-(0),p'_+(0)]$. Thus the kernel is unique if and only if **every** such probe has differentiable pressure at zero. One countable family suffices. This does not prove differentiability of that family.

### 1. Pressure and tangents

Existence follows by first truncating interactions by diameter. The change in expected log partition function per site is bounded by $\beta\sum_{X\ni0,\ {\rm diam} X>R}\mathbb E|J_X|$, uniformly in size. For fixed cutoff, tile a large cube with cubes of side $k$, discarding interactions between tiles. Their expected cost per volume is $O_R(1/k)$ for fixed $t$, by counting sites within the fixed interaction range of tile boundaries. The remaining uncovered strip has vanishing volume fraction for fixed $k$. Its spins can be left free with a bounded expected cost per site. Translation invariance makes the expected log partition function of each tile the same. Thus the limsup and liminf differ by $O_R(1/k)$, and the cutoff can then be removed. Convexity and the Lipschitz bound $\|f\|_\infty$ pass to the limit.

For any kernel, condition the sampled Gibbs state on the exterior of $V$. The conditional log partition function with the added weight differs from the free-boundary one by at most $\beta$ times the sum of absolute crossing couplings. This is $o(|V|)$ in mean by truncation as above, uniformly in the exterior. Use convexity at zero for the conditional partition function with this fixed exterior. Average over the exterior with the **unperturbed** state, the kernel and disorder. The mean tangent per site is the number of summands divided by $|V|$ times $a(\kappa)$ by the Gibbs property and stationarity. Passing to the limit gives $p(t)\ge p(0)+ta(\kappa)$ for every real $t$.

### 2. Realizing the two endpoints

Take differentiability points $t_j\downarrow0$ of the convex function $p$. At each such point the derivatives of the finite-volume expected pressures converge to $p'(t_j)$ by the upper and lower secant bounds. Take successively larger free cubes with derivative within $1/j$. Extend their finite Gibbs laws outside by independent fair spins. Recenter both disorder and the random law at a uniformly chosen site of each cube. The expected observable $f(J)\Gamma(\sigma_S)$ in the resulting joint laws approaches $p'_+(0)$, since the missing summands have vanishing density. These laws have a weakly convergent subsequence by tightness of the common disorder marginal and compactness of the spin-measure space. Use the countable product topology for disorder and weak convergence for spin measures. The observable is bounded continuous. The limiting joint law is translation invariant by the vanishing boundary fraction for each fixed shift. Symmetry in the even case passes to the limit.

Here are details of the two covariance issues in that limit.

* For any fixed finite spin set $U$ and bounded cylinder observable, test the absolute discrepancy between its expectation under the random law and after applying the Gibbs specification on $U$. For a fixed cutoff $R$ the unperturbed truncated test is bounded continuous in the joint variables. With probability tending to one, the $R$-neighbourhood of $U$ and the needed translates of $S$ lie in the original cube. There the discrepancy is bounded in expectation by a constant times
$$ |U|\big(\beta\sum_{X\ni0,\ {\rm diam} X>R}\mathbb E|J_X|+|t_j||S|\|f\|_\infty\big). $$
Indeed interpolate the local exponent and bound the derivative of an observable by twice its sup norm times the sup norm of the exponent change. The infinite-volume cutoff error has the same bound at $t=0$. Pass to the limit at fixed $R$, then let $R$ increase. A countable set of cylinder indicators yields the unperturbed Gibbs property almost surely.
* For a finite list $A$ of disorder coordinates adjoin an independent copy of their values $K_A$. Call the replaced field $J'$. At finite volume the joint law with endpoints exchanged and with the state recomputed at the replaced disorder is the original law of $(J,K_A,\Gamma)$, by product sampling, also conditional on the choice of root. When the changed clusters are interior, recomputing the state amounts to (1) plus a change in the perturbing exponent of sup norm at most $2|t_j|\|f\|_\infty |A|\,|\operatorname{supp}_{J} f|$, where the last factor counts disorder coordinates. Only that many translates of $f$ can change. Thus the correction vanishes uniformly in total variation, including for unbounded couplings, because it is applied **after** the main tilt. The exceptional roots have vanishing fraction. The map $(J,K_A,\Gamma)\mapsto(J',J_A,T_{J'-J}\Gamma)$ is continuous for finite tilts. Hence the limiting law is invariant under this swap. Disintegration gives (1) on almost every resampled pair. This proof retains the old values alongside the new ones, which is essential for conditional covariance.

This yields an admissible endpoint kernel. Approaching from below gives the other one. Convex mixtures give every intervening tangent. If every interval collapses, equality for a countable separating family of $f$ gives equality of all MASs almost surely (use, for instance, real and imaginary parts of characteristic functions of finite coordinate vectors at rational frequencies). Apply reconstruction A. Conversely, uniqueness makes the two endpoints equal.

The added probes are allowed to depend on nearby disorder. Smoothness for a uniform magnetic field or variation of temperature alone is a weaker test. The result concerns the resampling class. If covariance is instead required for a stronger choice of versions at every off-support point, sufficiency of differentiability still holds for that subclass.
