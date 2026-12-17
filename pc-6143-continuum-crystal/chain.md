# Rigidity of the auxiliary chain at its minimum energy density

Companion proof for [PC-6143](proof.md). This part is independent of the continuum reduction.

**Lemma.** Let $I=(-a,a)$, $a,\kappa,J>0$. Give each site of $\mathbb Z$ the space $L^2(I)$ with Dirichlet kinetic energy $-\kappa\partial^2$ and nearest-neighbor interaction $J(q_i-q_{i+1})^2$. Write $e$ for the open-chain limiting ground energy per site. Among shift-invariant locally normal states with mean energy $e$ there is exactly one. It is pure. Its position law is space-ergodic and, on every finite block conditional on the exterior positions, has density bounded above and below by positive constants times the product of squared first Dirichlet eigenfunctions. Constants may depend on the block and parameters.

The proof first identifies the position law, then uses the kinetic term to reconstruct the quantum state. No uniform spectral gap as $\kappa$ tends to zero is used.

## A. Space-time specification and compactness

Use continuous paths in $I$ indexed by the sites and time $t\in\mathbb R$. In a finite spatial interval times $[u,v]$, condition on the two time faces and on the paths just outside. Use independent Brownian bridges of variance parameter $2\kappa$ killed at the walls, normalized conditional on survival and the endpoints. Multiply by
$$
 \exp\left(-\int_u^v\sum_{i}J(q_i-q_{i+1})^2\,dt\right)
$$
and renormalize, taking links meeting the interval. Ordinary time slicing or the Feynman-Kac formula gives this specification, consistent under restriction by the Markov property. An infinite path law satisfying these conditionals is called a Gibbs law here.

Some details ensuring compactness and legitimate limiting conditionals follow. Write $\phi$ for the positive normalized Dirichlet first eigenfunction, $p_t$ for the killed heat kernel. For sufficiently large fixed $T$,
$$
 c_T\phi(x)\phi(y)\le p_T(x,y)\le C_T\phi(x)\phi(y),\qquad x,y\in I. \tag{A1}
$$
Indeed the $k$th sine divided by the first has modulus at most $k$, and $\sum_{k\ge2} k^2\exp[-(k^2-1)\kappa\pi^2 T/(4a^2)]<1$ for large $T$. The same holds for every longer fixed time. On any fixed interior time window, condition one site from $T$ earlier to $T$ later. Its conditional path law restricted to the window is bounded above and below by fixed positive multiples of the stationary ground-state transformed killed motion. For the bridge without interaction this follows by placing the two $p_T$ kernels on its ends and dividing by the whole-time kernel. The stationary reference has endpoint weights $\phi$ on the path segment with a fixed scalar normalization. The two incident links change the bounds by only a constant since they are bounded on the entire conditioning interval. This also works with a uniformly bounded, fixed-range, diagonal perturbation per translate, with a fixed number of terms meeting the site. For several sites at time zero, take a finite block of bridges with endpoints at $\pm T$ and apply the same bounds to the joint density. In particular the asserted conditional density bounds still hold after averaging given just the other positions at time zero.

These comparisons give tightness on compact windows for any exhausting sequence, including arbitrary interior endpoints approaching the walls and bounded spatial boundary paths in $\bar I$. They also keep subsequential limits inside $I$ on every compact time window, by domination by the stationary reference. For fixed interior endpoints, integration against the conditional kernels is continuous for bounded continuous cylinder tests under convergence of the endpoints and uniform convergence of the neighboring paths. Use common free bridges plus linear interpolants, restrict to survival (grazing without crossing has probability zero), and use dominated convergence. Thus local weak limits obey the specification by testing the conditional identities on bounded continuous exterior cylinders. Perturbations tending uniformly to zero on each local action also disappear. Countably many sites and compact time windows suffice for compactness. These arguments use probability measures on continuous path spaces with the local uniform topology.

## B. Strict comparison without a numerical contraction constant

Increasing boundary data give stochastically larger fields in any finite rectangle. For clarity, approximate the bridges by times on a common mesh and impose the walls at mesh points. The density on the product of intervals has nonnegative mixed quadratic couplings, from the Gaussian increments and the links. Each one-coordinate heat bath is an interval-truncated Gaussian, increasing in the neighbors, endpoints and truncation limits under quantile coupling. Cyclic heat baths converge at fixed mesh by a positive density lower bound on the compact product for a full sweep. This proves the stochastic comparison, also for ordered sitewise interval bounds. Pass along nested refinements by continuity of bridges, survival as above and Riemann sums. Equivalently the finite-dimensional orders extend to an ordered coupling of the path laws by tightness using a dense sequence of times.

There are stationary upper and lower Gibbs laws dominating and dominated by every other one. Here are details concerning the time faces. In a finite rectangle put spatial boundary paths at $+a$ and all terminal values at $r<a$, then let $r\uparrow a$ in the order of interior distributions. Bounded increasing cylinder expectations have limits and determine the interior laws, with tightness away from the time faces as in A (one can always leave large margins for the fixed observation window). For two nested rectangles the upper prescription on the larger is bounded on interior tests by the upper prescription on the smaller. Indeed condition on the smaller rectangle first. Its finitely many terminal values are strictly interior almost surely and are bounded by some $r<a$ depending on the conditioning data. Its spatial neighbors are at most $a$. Take the supremum over $r$. The same comparison applies to any Gibbs law. Now exhaust space and time, equivalently choosing $r$ close enough to the wall for successively more tests from a countable determining family. Compactness and consistency from A give the upper law. Its expectations are independent of cofinal exhaustion by the comparison, hence invariant under spatial and time shifts. Reverse the inequalities for the lower law. Take a coupling of these laws ordered at all sites and times, by the closed-order coupling theorem or the finite-mesh couplings and compactness. Stationarity of the coupling itself is unnecessary.

Write $\delta$ for the difference of their means at a point, independent of site and time. In this coupling condition each law by its own single-site bridge specification on $[-T,T]$ at site zero. Only the boundary data are taken from the coupling. Let $l,r$ be the upper minus lower neighbor paths, $b_\pm$ the endpoint differences. Let $h$ solve
$$
 -h''+8\kappa J h=4\kappa J(l+r),\qquad h(\pm T)=b_\pm. \tag{B1}
$$
It is nonnegative by the maximum principle. Before imposing the walls, the two conditional Gaussian path laws differ by translation by $h$. Indeed the action has derivative term $\dot q^2/(4\kappa)$ and spatial term $2Jq^2-2Jq(q_{-1}+q_1)$ up to constants. Completing the square gives (B1), or use the tridiagonal finite differences and pass to the limit. The centered fluctuations are identical. For the upper bridge translated back by $h$, both walls have moved down by $h(t)$. Interval comparison for the same Gaussian law therefore places it below the lower bridge. One can apply this argument directly on each mesh with the discrete solution of (B1), which converges uniformly for continuous data by the one-dimensional Dirichlet Green function, or stability and approximation by smooth data.

Thus the difference of conditional means at zero lies between zero and $h(0)$. The upper bound is **strict** if $h(0)>0$. Equality would force two stochastically ordered bounded one-time laws with equal means to be identical, whereas the translated upper and original lower marginals have different supports. Both untranslated bridge densities are positive throughout $I$ by the killed kernels. On averaging (B1), the endpoint and both neighbor mean differences equal $\delta$, so $\mathbb E h(t)=\delta$ by the constant solution. If $\delta>0$, the strict inequality holds with positive probability, contradicting the mean difference $\delta$. Hence $\delta=0$. The ordered paths coincide at all rational times almost surely and therefore everywhere. This proves uniqueness.

The unique law is tail trivial. Conditioning on any space-time tail event of positive probability would give another Gibbs law. In particular its time-zero law $\nu$ has trivial spatial tail, also in the completed sense using almost-sure exterior versions for each finite set. It is spatially mixing for fixed bounded cylinder tests, by conditioning on the exterior of increasing spatial blocks and reverse martingale convergence. This implies spatial ergodicity.

## C. Every mean-energy minimizer has this diagonal

The finite cyclic chain ground states have shift-invariant local limits by the kinetic bound and compact resolvent as in the main proof. Their mean energy is $e$ by lower semicontinuity and the open interval lower bound for invariant states. For any real continuous $f$ of finitely many successive positions on the closed intervals, add $\tau$ times its translate at each site on the cycle. Let $e(\tau)$ be the limiting energy density, which exists by cutting and joining, since the total norm of terms crossing a single cut is bounded independently of length. For any sequence of lengths tending to infinity and $\tau\to0$, the perturbed cyclic ground states have position marginals converging to $\nu$.

Indeed use the stationary Euclidean path law on the finite spatial cycle for its positive Dirichlet ground function $\psi$. The kernel of the process over time $s$ is the heat kernel of the perturbed operator multiplied by $e^{sE}\psi(y)/\psi(x)$, with stationary density $\psi^2$ and ground energy $E$. In a time bridge the extra endpoint factors cancel. Conditional on neighboring paths the specification inside a spatial block follows by factoring the finite bridge density. Hence A applies to any growing cycles and vanishing perturbations, and B identifies the limit. Only the unperturbed specification needs monotonicity.

For a stationary minimizer $\sigma$ the interval variational principle gives $e(\tau)\le e+\tau\sigma(f)$. Conversely the perturbed finite cyclic ground states tested against the unperturbed energy give
$$
 E^{\rm cyc}_l(\tau)/l\ \ge\ E^{\rm cyc}_l(0)/l+\tau\langle f\rangle_{l,\tau}.
$$
For each nonzero $\tau$ tending to zero choose $l\to\infty$ so that both finite energy densities are within $\tau^2$ of their limits. Taking both signs yields $\sigma(f)=\nu(f)$. This fixes every finite diagonal.

## D. From the diagonal to purity

For a finite set $B$ let $p_B$ be the position density of $\nu$ there and write
$$
 F_i(B)=\int|\partial_i\sqrt{p_B}|^2,\qquad i\in B .
$$
These numbers increase when more coordinates are included, and are bounded by the mean one-site kinetic energy divided by $\kappa$, denoted $K$. Both assertions follow by differentiating the Hilbert-space norm of a vector of functions. For a density matrix take the vector of its eigenfunctions weighted by square roots of eigenvalues. For marginalization take the vector in the $L^2$ space of the eliminated variables. In either case the weak gradient of the scalar norm has no larger squared integral. Approximation or the norm Lipschitz inequality gives the same conclusion at zeros. Dirichlet traces are preserved at the remaining faces.

Write $F_*=\sup_{B\ni0}F_0(B)$. By stationarity this is independent of the chosen reference site. The normalized trial function $\sqrt{p_{[1,l]}}$ has exactly the same diagonal link energies as $\sigma$ on the interval and kinetic energy at most $l\kappa F_*$. Thus
$$
 \kappa K+\sigma(J(q_0-q_1)^2)=e
 \le\kappa F_*+\sigma(J(q_0-q_1)^2).
$$
So $K=F_*$. This argument uses all long intervals, rather than assuming a finite reduced matrix is already pure.

Now fix a finite contiguous block $B$. Condition its density matrix on **all exterior positions** $y$, using the disintegration in Section 4 of the main proof, here for the slot tensor product. Denote it by $\rho_B(y)$ and its diagonal by $p(x\mid y)$. For $i\in B$,
$$
 K\ \ge\ \int\!\!\int |\partial_i\sqrt{p(x\mid y)}|^2\,dx\,d\nu_{\rm ext}(y)
 \ \ge\ F_* . \tag{D1}
$$
The first inequality uses the norm-gradient bound inside each conditional matrix and integration of the kinetic form by positive truncations. For the second, retain any finite set of exterior positions and average over the rest. The derivative is only in $x_i$, so the same norm-gradient bound for the mixture gives a lower bound by $F_i$ on the enlarged finite set. The mixing measure at fixed retained exterior positions is independent of $x$. Take the supremum.

Equality in (D1) for every $i\in B$ forces $\rho_B(y)$ to be the pure projector onto $\sqrt{p(\cdot\mid y)}$ almost surely. Indeed its vector of weighted eigenfunctions $v(x)$ has norm $\sqrt{p(x\mid y)}$. This is bounded away from zero on each compact interior subbox by A. The unit vector $v/\|v\|$ is locally Sobolev, and the squared derivative splits into the squared norm derivative plus $\|v\|^2$ times the squared derivative of the unit vector, using the real part of the inner product. The second term vanishes for each coordinate. Connectedness makes the vector constant, including its complex phase. Integration over the exterior determines the whole quantum marginal from $\nu$, proving uniqueness.

Finally suppose the state is a proper convex mixture. Both components are locally normal by domination. Given exterior positions their block densities must coincide with the pure conditional projector wherever the component has positive conditional weight. Thus the position law of either component has Radon-Nikodym derivative relative to $\nu$ measurable with respect to the exterior of every block, since the conditional position laws inside agree. By spatial tail triviality the derivative is constant one. The same conditional matrices integrated against the same exterior law give identical quantum marginals on all blocks. This proves purity. $\square$
