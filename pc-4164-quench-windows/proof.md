# Gibbs support and growing conditional equilibrium windows after a spin-glass quench

Denis Titov · Independent researcher

## Setting and results

Use the [public PC-4164 formulation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4164) of [Read, Sec. VII, discussion before (7.11)](https://arxiv.org/abs/2406.13071). On the edges of $\mathbb Z^d$, $d\ge1$, take iid centred Gaussian couplings $J_e$ of variance $\sigma^2$, fixed inverse temperature $0<\beta<\infty$, nearest-neighbour Ising weights $\exp(\beta\sum J_{xy}s_xs_y)$ and rate-one single-site heat baths. Start with iid fair spins. Throughout, $\rho_t=\rho_{J,t}$ averages the initial condition and the dynamics, at fixed $J$. Probability and expectation outside this law are over $J$. Use natural logs and $\|\mu-\nu\|_{\rm TV}=\sup_A|\mu(A)-\nu(A)|$ for probabilities.

Let $P_B$ replace the finite block $B$ by its Gibbs conditional, keeping the entire exterior, and put
$$
 b_B(t,J)=\|\rho_t-\rho_t P_B\|_{\rm TV},\qquad
 D_x(t,J)=b_{\{x\}}(t,J).
$$
This distance is the mean TV distance of the two block conditionals given the full exterior, averaged over the actual exterior. It is not a supremum over boundary conditions.

**Theorem 1.** For almost every $J$, $b_B(t,J)\to0$ for every fixed finite block. Every weak accumulation point of $\rho_t$ is a spin-flip invariant DLR Gibbs state. The joint laws of $(J,\rho_t)$ are tight and *every* subsequential limit along deterministic times tending to infinity has this Gibbs support. Thus the existence question has an affirmative answer at every positive temperature. No coupling covariance of the limiting kernel is assumed or concluded.

**Theorem 2.** For $d\ge2$ there is a constant $c>0$ depending only on $d,\beta,\sigma$ such that for cubes $B_L$ of side $L$ with a fixed corner at the origin,
$$
 \lim_{t\to\infty}\ \sup_{s\ge t}
 b_{B_{\lfloor c(\log\log t)^{1/(d-1)}\rfloor}}(s,J)=0
 \quad\text{almost surely}.
$$
The integer side can also grow as $\lfloor t^{1/48}\rfloor$ in dimension one. This is local equilibration against the moving exterior. It gives no full-volume equilibration time. See [windows.md](windows.md) for the proof and estimates.

**Theorem 3.** The joint law converges if there is a unique spin-flip invariant DLR state for almost every $J$. In particular convergence holds if
$$
 (2d-1)\,\mathbb E\tanh(\beta|J_e|)<1.
$$
This includes all finite $\beta$ in dimension one. An extension to the equality case in higher dimension is given below. Unconditional uniqueness of the time limit in higher dimensions outside the regimes proved here is open in this work.

## 1. A finite budget for defects against the entire exterior

Use periodic tori of side $m\ge 4$ with fresh iid bonds, the same initial law and kernels, and finite Gibbs law $\pi$. Subscripts $m$ denote the periodic quantities. Define
$$
 H_m(t)=m^{-d}\mathbb E\,{\rm Ent}(\rho_{m,t}\mid\pi),\qquad
 A_m(t)=\mathbb E D_{m,0}(t,J)^2.
$$
Conditioning on all other spins at an update site $x$, let $p$ and $r$ be the probabilities of plus for the current and Gibbs laws. With the exterior drawn from the current law the site's negative entropy derivative is the mean of
$$
 (p-r)\left(\log\frac p{1-p}-\log\frac r{1-r}\right)\ge4(p-r)^2 .
$$
Indeed the exterior masses cancel in the log difference and the derivative of the log odds is at least four. The mean of $|p-r|$ is exactly $D_{m,x}$. Add over sites and use spatial stationarity after averaging disorder. Jensen's inequality for the initial partition sum gives
$$
 4\int_a^b A_m(s)\,ds\le H_m(a)-H_m(b),\qquad
 0\le H_m(0)\le d\beta^2\sigma^2/2.                    \tag{1}
$$
The initial entropy at fixed bonds equals $\log(2^{-m^d} Z)$ since each bond has zero uniform spin average. The Gaussian expectation of $2^{-m^d} Z$ is $\exp(m^d d\beta^2\sigma^2/2)$. Entropy dissipation can first be integrated at fixed bonds and then averaged. No uniform lower bound on a heat-bath probability is used.

Construct the infinite dynamics by independent clocks and uniform marks. For finitely many target sites and a fixed time horizon, an ancestor chain of length $k$ needs ordered rings and at most $(2d)^k$ choices per starting site, giving an upper bound $(2dt)^k/k!$ per site. Periodic bonds can be coupled to agree on increasing interior cubes. Thus on each fixed cylinder we have convergence at any fixed time, including after one site replacement. This argument also gives a measurable kernel and continuity in time on cylinders. The TV distance is the increasing supremum of distances of finite marginals by the generating cylinder algebra. This gives lower semicontinuity under the coupled limit, and for
$A(t)=\mathbb E D_0(t,J)^2$,
$$
 4\int_a^\infty A(s)\,ds\le \liminf_{m\to\infty} H_m(a).       \tag{2}
$$
Fatou applies first on finite intervals, then take the supremum. The inequality holds also along any sequence of increasing torus sizes.

## 2. Removing time averaging

Write $P_x=P_{\{x\}}$. Suppress only the clocks at neighbours of $x$ and call the resulting semigroup $S^0$. This semigroup commutes with $P_x$. Each remaining update either is $P_x$ or acts at a non-neighbour with a compatible conditional. For the infinite system take finite active-site approximations on local functions and use the ancestor bound. Adding back the finitely many suppressed rates gives the bounded perturbation identity
$$
 \rho_t=\rho_s S^0_{t-s}+
 \sum_{y\sim x}\int_s^t \rho_r(P_y-I) S^0_{t-r}\,dr
 \quad(t\ge s).
$$
One can differentiate the finite active-site identity and pass to local tests by bounded convergence. Apply $I-P_x$ on the right. A Markov kernel contracts the TV norm of mass-zero signed measures. Hence
$$
 D_x(t)\le D_x(s)+2\sum_{y\sim x}\int_s^t D_y(r)\,dr.        \tag{3}
$$
All estimates can first use cylinder events, then their supremum. Averaging $s$ over $[t-1,t]$ and applying Cauchy–Schwarz gives for $T\ge1$
$$
 \mathbb E\sup_{t\ge T}D_x(t)^2
 \le (1+4d)^2\int_{T-1}^\infty A(r)\,dr .                 \tag{4}
$$
The supremum is measurable since the distances are suprema of countably many continuous functions. Equations (1)–(4) imply almost sure convergence to zero at all sites simultaneously by monotonicity of the tail supremum.

For each fixed nonempty finite $B$, let $Q$ pick a uniform site of $B$ and update it. At fixed bonds a prescribed sweep can set every spin to plus with a strictly positive probability bounded below uniformly over initial spins and exterior values. Thus $Q^{|B|}$ contracts distances on each fibre by $1-\epsilon_B(J)<1$ and fixes the block Gibbs distribution. The two measures compared in $b_B$ have identical exterior. Telescoping $|B|$ updates from $\rho_t$ therefore gives $\epsilon_B b_B\le\sum_{x\in B}D_x$. This already proves fixed-block convergence.

## 3. The two kinds of limit

For local $f$, $\rho P_B f$ is continuous jointly in $(J,\rho)$ by the finite interaction boundary. Almost sure fixed-block convergence thus implies the DLR identities at every quenched limit by a countable family of tests. Global spin flip is preserved at each time. The space of probability laws on the compact spin space is compact metrizable, the disorder marginal is fixed and tight, and the product is Polish. Along any weakly converging subsequence of joint laws, pass the bounded continuous quantities $|\rho f-\rho P_B f|$ to their expectations. They tend to zero. This argument places the random state itself in the Gibbs set, including when the conditional distribution of that state given $J$ is nontrivial. The conditional mean is Gibbs by linearity. Picking a subsequence of integer times gives the requested deterministic sequence.

If the flip-invariant Gibbs set is almost surely a singleton, compactness gives quenched convergence, hence joint convergence. More generally each quenched cluster set is connected, being the intersection of nested compact connected closures of continuous tails. The same holds for joint cluster sets by tightness and weak continuity. This connectedness does not give uniqueness in a convex Gibbs set.

## 4. A sufficient uniqueness region without bounded couplings

Here is the boundary influence proof for arbitrary bond signs. In a finite vertex set with fields and interior strengths $K_e=\beta J_e$, write $h_u$ for half the log odds at $u$. Removing $u$ and telescoping the change from $-K_{uv}$ to $+K_{uv}$ in its neighbours' fields gives
$$
 h_u=H_u+\sum_{v\sim u\ {\rm interior}}
       {\rm arctanh}\big(\tanh K_{uv}\,\tanh h_v^{(u)}\big).
$$
In each summand the earlier neighbours have their fields shifted up by their signed strengths, later ones down, and $v$ has neither shift. The identity follows from the ratio of the two expectations of $\exp(\pm K_{uv}s_v)$ in that deleted system. Each summand is $|\tanh K_{uv}|$-Lipschitz in its message by differentiation. Exterior spins contribute directly to $H_u$.

Comparing any two boundaries and iterating deletion, the difference of the root messages is at most the sum over self-avoiding paths up to first exit of
$$
 2 |K_{\rm last}|\prod_{e\ {\rm before\ last}}|\tanh K_e|. \tag{5}
$$
The same estimate applies with a fixed common set of spins pinned inside, deleting those vertices and adding identical fields. The root probability is Lipschitz in its message. In growing boxes around the origin all exit lengths for a fixed root tend to infinity at least linearly. Distinct edges on each path are independent. The number of paths of length $n$ is at most $2d(2d-1)^{n-1}$, so (5) vanishes almost surely by summability over box radii in the displayed strict region. In $d\ge2$ even equality is allowed. After the first step, among every $(2d-1)^3$ nonbacktracking triples at least one completes a square back to the previous vertex (perpendicular, reverse original, reverse perpendicular). The path count gains a factor $(1-(2d-1)^{-3})^{\lfloor(n-1)/3\rfloor}$. More generally it suffices that the product in Theorem 3 times $(1-(2d-1)^{-3})^{1/3}$ be strictly below one for $d\ge2$.

Use a countable intersection over roots and finite pins. Multiplying the successive conditional probabilities of any prescribed finite spin string now yields a boundary-independent limit, using the vanishing oscillation and the DLR property of any candidate states. Existence also follows from compactness and local specifications. This proves uniqueness in the stated region. The path argument is a sufficient criterion only. We do not claim a critical point or novelty for self-avoiding-path estimates.
