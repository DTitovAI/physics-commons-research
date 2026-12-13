# Thermodynamic and time limits

Use the notation of [the main proof](proof.md). All limits of dynamics in this appendix concern observables, so no infinite-dimensional generator core is required.

## 1. Static estimates

Integrate out the independent Gaussian momenta. The symmetric kernel
$$
 \mathcal T(x,y)=\exp\{-[m^2(x^2+y^2)/4+V(y-x)]/T\}
$$
is positive pointwise and Hilbert–Schmidt. Divide by its largest eigenvalue to get $K_0$. This notation is for an integral operator, distinct from the bond stiffness. Compactness and positivity give a unit positive top eigenfunction $\psi$ with simple eigenvalue one and a strict absolute gap. Indeed replacing a sign-changing real eigenfunction by its absolute value strictly increases the absolute Rayleigh quotient by strict positivity, excluding both degeneracy and an eigenvalue $-1$. The infinite equilibrium position law is the stationary Markov chain with one-site density $\psi^2$ and kernel $K_0(x,y)\psi(y)/\psi(x)$.

Ring expectations are normalized traces with denominator $\operatorname{Tr}K_0^N\to1$. Local position marginals converge in total variation by replacing the complementary arc by the top projection. More explicitly, for an arc of length $l\ge1$ its unnormalized density is the product of the $l$ kernels times $K_0^{N-l}(x_l,x_0)$. The integrated absolute error of replacing the latter by $\psi(x_l)\psi(x_0)$ is bounded by the product of the Hilbert–Schmidt norms of $K_0^l$ and $K_0^{N-l}-|\psi\rangle\langle\psi|$. The second is exponentially small for a long complement. Fixed polynomial insertions, or functions dominated by polynomials, can be put inside the arc integral. The resulting kernel is still Hilbert–Schmidt by the Gaussian factors from pinning. The same proof allows a small exponential of a local square and gives uniform sub-Gaussian one-site tails. For two separated fixed local tests use two such insertions and expand each intervening arc into its projection and remainder. The covariance is bounded by a constant depending on the tests times a sum of exponentials in the two gaps. Momentum integrations only change the local insertions. Estimates for fixed polynomial tests hold locally uniformly for positive $T$ and for $\beta$ on compact subsets of $[0,\infty)$, by Hilbert–Schmidt continuity, the strict gap and domination. Differentiating the finite-volume canonical energy density at fixed coefficients gives $N^{-1}\operatorname{Var}(\sum e_i)/T^2$, which converges locally uniformly by these estimates.

For any fixed local $F,G$, centered as necessary, it follows that the normalized constant-weight or long-wave inner products converge to
$$
 (F,G)_*=\sum_{j\in\mathbb Z}{\rm Cov}_\infty(F_0,G_j).
$$
For cosine weights this follows by summing the weight products, which give $\cos(kj)$ after division by $N$. The normalized gradient weights $d/\sqrt a$ have the same property. For a general square-integrable block test $F$ on $l$ consecutive sites the limiting seminorm satisfies
$$
 (F,F)_*\le (2l+C)\operatorname{Var}_\infty F .
$$
Indeed for disjoint blocks, conditional expectation onto the nearest endpoints and the $L^2$ gap of the stationary transition kernel give geometric decay with that variance prefactor. This defines the continuous extension from smooth tests for fixed block length. We use this extension only after taking the limit.

## 2. Current correlations at fixed time

Let $C_N(t)=\langle J,e^{tL}J\rangle$. It is uniformly bounded by the static estimates, and is the sum of correlations of the time-$t$ bond current at zero with the initial currents at all sites. Here are details ensuring that taking $N\to\infty$ commutes with this sum.

For fixed $t$ the maximum of $|q_i(s)|$ for $0\le s\le t$ has a sub-Gaussian tail uniform in the site and volume. Use $|q_i(0)|+\int_0^t|p_i(s)|ds$, Jensen and stationarity. Consider two equilibrium realizations with identical initial states and flip clocks on an arc of radius $l$ about the observed bond. The estimate below applies on the event of agreement, including when agreement results from coupling. Except on a set of probability at most $C_t(l+1)e^{-c_t l^{1/2}}$ in the two original marginals, all their positions on this arc stay bounded by $l^{1/4}$ up to a harmless constant. The endpoint momenta at initial and final times can also be required bounded by the same cutoff on the arc, at the same cost.

On that event the difference of the two accelerations at an interior site is bounded by $C(1+\sqrt l)$ times the sum of the three neighboring position differences, including the site itself. Matched flips preserve absolute momentum differences. Iterating the integral inequalities for the two differences from zero initial values, a term reaching the observed bond from the end of the arc must take at least $l-O(1)$ successive integrations. More precisely, retain internal position and momentum differences and treat only the two outermost **position** differences as inputs bounded by $2l^{1/4}$. The nonnegative comparison matrix has range one and row sums at most $C(1+\sqrt l)$. Its Duhamel series bounds the central error by
$$
 C l^{1/4}\sum_{h\ge l-O(1)}
                 \frac{[C(1+\sqrt l)t]^h}{h!}.
$$
This decreases faster than every inverse power. Passing to the current costs a polynomial in the cutoff. On the exceptional event use uniform moments of the time-$t$ currents and Cauchy–Schwarz.

First take two conditionally independent copies given the arc's initial state and local clocks. The estimate shows that the $L^2$ error of projecting the time-$t$ current onto this information decreases faster than every inverse power of $l$, uniformly for sufficiently large rings containing the arc. Its projection has zero correlation with an initial distant current, by centering in that distant independent momentum. Taking $l$ a fixed fraction of the shorter distance gives a summable majorant. Second, couple two different ring sizes on each fixed arc using total variation convergence and common clocks. Failure of initial agreement has probability tending to zero, with its contribution controlled by the same uniform moments. Taking $l$ large proves convergence of each fixed-distance correlation. These two arguments prove existence of $C(t)=\lim_N C_N(t)$.

Consequently $F(\lambda)=\int_0^\infty e^{-\lambda t}C(t)\,dt$ exists for each $\lambda>0$ by dominated convergence. The function $C$ is continuous, for instance $\|LJ\|$ is uniformly bounded by the fixed-range static estimates and $|C_N(t+h)-C_N(t)|\le h\|J\|\|LJ\|$.

## 3. A variance limit without assuming fast temporal mixing

Extend $C$ evenly to negative times. It is positive definite by stationarity and pointwise passage to the limit. Let $\sigma$ be its finite spectral measure, with $C(t)=\int\cos(t\xi)\,d\sigma(\xi)$. Put
$$
 V(t)=\lim_N {\mathbb E}\left(\int_0^t J(s)\,ds\right)^2
 =2\int_0^t(t-s)C(s)\,ds
 =\int\frac{2(1-\cos(t\xi))}{\xi^2}\,d\sigma(\xi).
$$
At zero the integrand is $t^2$. Since $F(\lambda)=\int \lambda/(\lambda^2+\xi^2)\,d\sigma$, we have $V(t)\le 8t F(1/t)\le C_1 t$ by (5) in the main proof. The functions $V(Rs)/R$ are equicontinuous on compact intervals by the stationary-increments inequality
$|\sqrt{V(t)}-\sqrt{V(s)}|\le\sqrt{V(|t-s|)}$, valid first on finite rings. Their Laplace transforms at $b>0$ equal $2F(b/R)/b^2$. Thus every locally uniform subsequential limit has transform $2K/b^2$ by the linear majorant. Uniqueness of Laplace transforms gives $V(R)/R\to2K$ as claimed.
