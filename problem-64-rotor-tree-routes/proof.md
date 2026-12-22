# Leaf elimination for invariant rotor correlations at all coupling strengths

## Statement

For unit spins on $S^{n-1}$, $n\ge3$, take density proportional to
$\exp(\sum_{i<j}J_{ij}\sigma_i\cdot\sigma_j)$ against the product of uniform probability measures, with all $J_{ij}\ge0$. Write $\mathcal C$ for the cone of polynomials with nonnegative coefficients in **all** pairwise dot products. Members can have either pointwise sign. Say a law has property G if $\operatorname{Cov}(f,g)\ge0$ for all $f,g\in\mathcal C$.

**Theorem.** Adjoining a new spin with a single ferromagnetic bond of any strength to a law of this form preserves G. Conversely G on the enlarged graph implies G on the old graph. Hence G holds on every forest. More generally G on a graph is equivalent to G on its 2-core with the original couplings. The support restriction concerns only positive interactions. The two tests may have arbitrary degree and can involve pairs across branches and disconnected components.

For a connected tree we additionally characterize independence and strict positivity by intersection of paths, in the last section.

This is a partial exclusion for [Problem 64](https://openrsi.foundation/openrsi-physics/#task-frontier-on-rotor-griffiths2). A possible counterexample must survive deletion of all leaves as a violation on a nonempty core. No sign is asserted for general cores. The argument extends the one-site heat-flow method of [Herbst](https://arxiv.org/pdf/2209.11850) for noninteracting rotors. The new issue here is the conditional distribution at an interacting leaf.

## Two positivity facts

Write $P_t=\exp(t\Delta/2)$ for the heat semigroup on a single unit sphere, acting on the spin $x$. For a product of $k$ factors $x\cdot u_i$ the Laplacian is

$$
2\sum_{i<j}(u_i\cdot u_j)\prod_{\ell\ne i,j}(x\cdot u_\ell)
-k(k+n-2)\prod_i(x\cdot u_i).
$$

This follows by separating radial and angular derivatives of the homogeneous polynomial. Repetitions are allowed. Consequently $P_t$ preserves $\mathcal C$ without increasing total dot-product degree. Indeed on formal monomials up to a fixed degree the generator has nonnegative off-diagonal entries, so its exponential is nonnegative by adding and removing a scalar multiple of the identity. Evaluating $x$ at another spin preserves the cone as well.

For $f,g,H\in\mathcal C$ the integral of $H\,\nabla_x f\cdot\nabla_x g$ against independent uniform spins is nonnegative. Rotate $x$ to the pole. The differentiated factors contribute
$u\cdot v-(u\cdot x)(v\cdot x)$, precisely the dot product of their transverse coordinates. Every undifferentiated factor is a sum of coordinate products with nonnegative coefficients. After expansion, each surviving monomial has even powers in every free coordinate by reflections. This argument also permits exponential ferromagnetic factors by uniform Taylor approximation.

It also permits a heat transition from a remaining spin $p$ to $x$ of any time $s\ge0$ in the integral. Here are details to justify this extension. A step with density proportional to $\exp(\kappa p\cdot x)$ preserves the integral sign just proved, as do any finite number of successive steps by integrating their intermediate independent spins. For $s>0$, $m$ such steps with $\kappa=m/s$ converge on polynomials to $P_s$. Indeed the one-step operator preserves each finite space of spherical harmonics of bounded degree by rotation symmetry. If $z=p\cdot x$, its density is proportional to $e^{\kappa z}(1-z^2)^{(n-3)/2}$. Substitution $v=\kappa(1-z)$ and dominated convergence give $\kappa E(1-z)\to(n-1)/2$ and $E[(1-z)^2]=O(\kappa^{-2})$. The transverse direction is uniform. In geodesic coordinates the steps therefore have mean zero and covariance $\kappa^{-1}I+o(\kappa^{-1})$, with third absolute moment $O(\kappa^{-3/2})$ by the same substitution. Taylor expansion gives the operator $I+\Delta/(2\kappa)+o(\kappa^{-1})$ on the fixed finite space. Taking the power proves the assertion. At $s=0$ take a limit. Boundedness allows integration against the other spins.

## One fixed heat time

Let $\mu$ be the old law with G. Sample $x$ from $P_t(p,dx)$ conditional on the old spins, where $p$ is the parent. For any two tests, their conditional expectations are in the old cone by the first fact. Their covariance under $\mu$ is nonnegative. The other term in the total covariance is the $\mu$-average of

$$
P_t(fg)(p)-P_tf(p)P_tg(p)
=\int_0^t P_s\left(\nabla_x P_{t-s}f\cdot\nabla_x P_{t-s}g\right)(p)\,ds .
$$

Differentiate $P_s((P_{t-s}f)(P_{t-s}g))$ to obtain the identity. Each integrand **after averaging** is nonnegative by the two positivity facts. No pointwise sign of the conditional covariance is required.

## Mixing times

For $f\in\mathcal C$ let $m_f(t)=E_\mu[P_t f(p)]$. It is nonincreasing. To see this, integrate out all old spins except $p$ from the unnormalized integrand before applying $P_t$. Expand the old interactions. Each term becomes a polynomial in $p\cdot x$ with nonnegative coefficients. Indeed uniform even moments on the sphere sum all coordinate pairings with the same positive multiplier, by normalizing a standard Gaussian by its independent radius. Contract at each eliminated spin. Closed chains give positive factors and open chains give dot products. The integrals converge uniformly by Taylor approximation, and the marginal of $p$ is uniform.

It remains to prove monotonicity for each power $(p\cdot x)^k$. The first fact gives a polynomial in $z=p\cdot x$ with nonnegative coefficients after applying $P_t$. For any such polynomial $h$, $\Delta h(1)=-(n-1)h'(1)\le0$ in zonal coordinates. This is twice the time derivative when $h=P_t(z^k)$. The uniform limit preserves monotonicity.

Mix now with any probability distribution on heat times independent of the old spins. The fixed-time covariance is nonnegative. The covariance of $m_f(t),m_g(t)$ under the mixing distribution is nonnegative too, since both are nonincreasing (use two independent copies and multiply the differences). This proves G for the mixture.

## From heat times to a physical bond

For clarity we give a derivation of the mixing step. Start Euclidean Brownian motion at $p$ with generator $\Delta_{\mathbb R^n}/2$. Its radius $R$ is the Bessel process starting at one, with generator $(\partial_{rr}+(n-1)r^{-1}\partial_r)/2$. Take an independent spherical Brownian motion $U$ starting at $p$. The process
$R_s U_{\int_0^s R_v^{-2}\,dv}$ has the law of the Euclidean motion. In polar coordinates its generator is the radial generator plus $\Delta/(2r^2)$, hence the Euclidean generator. Equivalently its Cartesian coordinates are continuous local martingales with covariations $\delta_{ij}s$ by applying the generator to linear and quadratic functions, which characterizes Brownian motion. Localization away from zero is legitimate because the Euclidean radius does not hit zero for $n\ge3$ (stop the harmonic function $r^{2-n}$ on annuli).

At time one, condition on the radius belonging to an interval of positive radii shrinking to $J>0$. By the independent angular process, the direction is a mixture of heat transitions with mixing law independent of the old spins. By the Gaussian density at $r x$, conditional on radius $r$ the angular density is proportional to $\exp(r p\cdot x)$. Continuity gives the desired bond of strength $J$ in the limit, and all tests are bounded. For $J=0$ take $J\downarrow0$.

The bond normalizer is independent of $p$ by rotation symmetry, so the old marginal is unchanged. Restriction of tests gives the converse. One spin has G trivially, and an isolated spin can be added as a zero-strength leaf. Repeated application proves the theorem. If a negative covariance is projected to the core, some pair of monomials there also violates G by bilinearity. This mathematical reduction does not guarantee any particular Taylor order or computational budget in the checker.

## Strictness and independence on a connected tree

Assume the positive support is a tree on all the sites. The route set of a monomial is the union of the simple tree paths for each of its dot-product factors. Extend to a polynomial by taking the union over terms with positive coefficients in its given expression. The empty product uses no edges.

**Theorem.** If two route sets are disjoint, the two random variables are independent. If they share any edge, their covariance is strictly positive. Sharing a vertex by itself is irrelevant. This assertion about strictness requires a connected tree and strictly positive strengths along its edges.

### Disjoint routes

Root the tree, take a Haar orthogonal frame at the root, and attach an independent relative orthogonal matrix $U_e$ to each oriented edge. Use Haar probability tilted by $\exp(J_e e_1^T U_e e_1)$. The frame at a child is the parent frame multiplied on the right by $U_e$. Each spin is the first column of its frame. Conditional on the parent frame the child's spin has exactly the desired normalized bond law and this law depends only on the parent spin. The construction therefore samples the tree Gibbs law. For a dot product the frame factors on the common prefix cancel, leaving only matrices or their transposes on the path. Functions of disjoint sets of these matrices are independent, even if their paths meet at a vertex.

### The time distribution of a positive bond is nontrivial

Use the mixing construction above with $J>0$. Taking a subsequential weak limit of the interval-conditioned mixing laws on the compactified time interval $[0,\infty]$ gives a mixing probability for the exact bond. On polynomials $P_t$ is continuous even at infinity, where it gives the spherical average, by the harmonic expansion. Thus the limit has the right integrals for all polynomials and hence the right law. The mixing probability does not depend on the parent.

This probability cannot concentrate at a single time. For orthogonal unit vectors $p,q$ consider the harmonic polynomial $((p+\mathrm i q)\cdot x)^k$ of degree $k\ge1$ with complex bilinear dot product. Harmonicity follows from $(p+\mathrm i q)\cdot(p+\mathrm i q)=0$. Its expected value for a heat step from $p$ is $\exp(-k(k+n-2)t/2)$. Under the physical bond the expectation is at least
$$
 e^{-J}\frac{J^k}{n(n+2)\cdots(n+2k-2)} .
$$
Indeed in the expansion of $\exp(Jp\cdot x)$ every surviving uniform pairing must pair each complex vector with $p$, and all its factors are then one. Keeping degree $k$ of the exponential gives $k!$ such pairings and the normalizer is at most $e^J$. The lower bound decays no faster than $\exp(-O(k\log k))$ for fixed $J,n$. It excludes every fixed strictly positive heat time, including infinity. Zero time gives a point mass, impossible at finite $J$.

### A common edge makes both means strictly decreasing

Cut a shared edge, keep its two spins $p,x$ as roots and grow the other branches by the original physical transitions. With the cut edge restored as a fixed heat transition of time $t$, the full law has G. Indeed start with that pair, using the fixed-time argument, and then attach the remaining physical leaves one at a time. The two positivity facts continue to apply in this induction because the one retained heat transition can be approximated by the exponential chains described above. In the monotonicity step, integrate the intermediate spins of the approximating chains just like other spins and pass to the limit of the scalar means. At infinite time the roots are independent.

Given $p,x$, integrate a test $f$ on the two rooted branches, leaving the roots fixed. Its mean is a uniformly converging sum of nonnegative multiples of powers of $z=p\cdot x$. This follows by the pairings argument with the two root spins left unintegrated. All bond normalizers on the branches are positive constants. The sum of coefficients is finite by evaluating at $z=1$ and using boundedness. Moreover if a monomial of positive coefficient traverses the cut, the sum has some positive coefficient in positive degree. To see this, route each endpoint occurrence in the test to its root along its own branch. In the interaction expansion take exactly one copy of a bond factor per passage along it. Pair the consecutive coordinate indices at each integrated spin along these routes, counting repeated passages separately. Every required Taylor coefficient and pairing weight is positive. At the roots, each original factor with endpoints on the same side gives a unit norm squared and each crossing factor gives $z$. This is a surviving term of positive degree.

For each $k\ge1$, the mean of $z^k$ under a heat step is strictly decreasing at every finite time. The heat polynomial in $z$ has nonnegative coefficients and its degree-$k$ coefficient stays $\exp(-k(k+n-2)t/2)>0$. Thus its derivative in $z$ at one is strictly positive, and the time derivative of its value at one is strictly negative as above. The same strict ordering holds against the limit at infinity. Both test means therefore decrease strictly with the chosen time. Total covariance is the sum of a nonnegative average of fixed-time covariances and a strictly positive covariance of means under the nontrivial mixing law. This proves the theorem.

The criterion applies to tests with arbitrary cross-branch factors, but it does not supply a sign for general cyclic interaction cores.
