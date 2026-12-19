# Scope, priority comparison and adversarial checks

## What is claimed

This is a proposed full solution to [PC-90379](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90379). It assumes the exact first three moments of each species (orders zero, one, two), individual absolute errors at most $2^{-N/2}$ in orders three through $N$, and no higher-order constraints. The equilibrium densities and the shifted wavenumber are fixed by the question. The upper proof covers atomic inputs that vary with order. There is no norm or probabilistic model for the errors. The extremizing construction is allowed to depend on $N$. The calculation concerns the upper half-plane and both of the specified linear dispersion relations.

No claim is made about nonlinear flavor evolution, general wavevectors, a universal closure scheme, or a maximum over the wavenumber. Nor does the limit specify the exact optimum at finite order.

## Comparison

- The [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3394) and its [technical note](https://github.com/DelicateNorman/fast-flavor-moment-precision/blob/f7ec63ec9f5395b953ee5b48709e9587a208f6e9/proof.md) by Xinglang Zhang and Zhiqing Cui are the direct sources for the model and the previous bounds. The exact-data asymptotic and the independent six-moment question are distinct from the noisy problem. The earlier noisy lower argument hid all moments and the upper argument used a truncated Chebyshev series. Here a single potential resolves the different costs of the measured block and the unmeasured tail.
- [Statistical estimation of a density from Hausdorff moments](https://arxiv.org/abs/0705.1235) has a statistical reconstruction objective. [Moment-based neutrino stability analysis](https://arxiv.org/abs/2311.11968) provides physical context. These background comparisons use the abstracts. Neither is used as a lemma establishing this coefficient.
- I found no prior matching answer in the issue texts and listed contributions examined. Priority and mathematical correctness still need independent evaluation. The methods draw on standard complex analysis, potential theory, duality and the positivity argument of the proposers.

## Independent routes within the internal check

For the exterior estimate, one can first truncate the expansion of the Cauchy kernel itself. For $|z|\ge1$ off the slit,
$$
 \frac1{z-v}-\sum_{j=0}^{N-1}\frac{v^j}{z^{j+1}}=\frac{v^N}{z^N(z-v)}.
$$
After multiplying by $P_N(z)$, subtract $P_N(v)/(z-v)$ on the right. For a monomial $P_N(t)=t^i$ the difference reduces to $-\sum_{j=i}^{N-1}v^j z^{i-1-j}$, also valid for $i=N$ by the empty sum convention. All powers of $z$ are negative. The exact finite test uses a third difference of point masses to remove the first three moments. Omitting the negative powers fails at all tested exterior arguments. This check targets a possible exponential loss near the two real ends of the ellipse.

For the free arcs, the condition of harmonic gluing across the upper unused arcs is $2h_r=1$. The boundary equation $\operatorname{Re}W=0$ there implements it. On the active arcs $W$ is positive real, so the jump defines positive mass. Reflecting with the opposite sign in the exterior would fail continuity and the unit-flux test at infinity. The one-sided normal derivative at zero also follows from $D'(0)=-is/2$ in the appendix.

The bound on a polynomial near zero and the off-interval approximation are opposite uses of the same potential. The compensated lower construction needs the former direction only. The latter uses weak convergence of discrete zeros only on fixed compacts before the annulus comparison. No unproved rate of convergence of discrete potentials in an $O(1/N)$ layer is required.

See [enclosure.md](enclosure.md) for additional failure tests. The check is internal, with no independent expert decision or formal verification.
