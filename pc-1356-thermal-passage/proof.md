# A spatial first-passage law for a thermal Mpemba transition

We address the construction question in [PC-1356](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1356) for a first-order transition in two dimensions. The example is deliberately designed to permit a controlled calculation. It does not purport to describe water. We use the term *phase fraction* operationally for the concentration of the low-temperature sign. In particular, its first passage through 1/2 is a magnetization sign crossing.

## 1. Fixed microscopic rules and predictions

Use a square torus of side $N$ (at least 5), lattice spacing and Boltzmann constant one. Fix an integer $L\ge2$ **before** both preparations. Each site has a sign $s_i=\pm1$, an internal label with one possible value for plus and $L^{16}$ for minus, and a binary activity $a_i\in\{0,1\}$. Let
$$
 \mathcal H=-\tfrac14\sum_{\langle i,j\rangle}s_i s_j
 -2\log L\sum_i s_i+2\log L\sum_i a_i .
$$
Count each nearest-neighbor bond once. The label has zero energy. Start in the finite-volume Gibbs law at inverse temperature $\beta=1$ (hot) or $2$ (cooler). Both are quenched to inverse temperature $8$. Thus the hotter starting temperature is farther from the final one.

At every site use two independent rate-one Poisson clocks, independent also between sites and of the initial law.

* At the activity clock redraw the bit from its Gibbs distribution.
* At a spin clock redraw the sign and its label from their conditional Gibbs law **if** the site's bit is one or at least one neighbor is plus. Otherwise keep the state.

The condition is invariant under the update of the site's sign and label. Each move satisfies detailed balance, and any spin can update by first activating its own site. The dynamics is irreducible and reversible at each finite temperature. All rates after the quench are common to the two runs. The same rules at the preparation temperatures admit exactly the required equilibrium laws.

Summing labels gives the ordinary square ferromagnetic Ising model with dimensionless coupling $\beta/4$ and field $(2\beta-8)\log L$. This is the usual entropic field from a degeneracy ratio. Activity is independent product Bernoulli with
$$
 p_\beta=(1+L^{2\beta})^{-1}.
$$
There is one phase in each nonzero field. At $\beta=4$ the field changes sign at coupling $1>\frac12\log(1+\sqrt2)$, so there are two coexisting phases with opposite nonzero spontaneous magnetizations. We use the classical nonzero-field uniqueness and low-temperature magnetization theorems for the planar nearest-neighbor Ising ferromagnet. In particular the thermal path crosses a first-order line. The coexistence states have equal mean bond energy by sign flip and equal activity energy, but their physical field energies differ by $4\log L$ times the positive spontaneous magnetization per site. The two initial preparations are on the same minus side. The finite torus is used for passage times, not to assert a finite-volume singularity.

Write $F(t)=N^{-2}\#\{i:s_i(t)=+1\}$ and
$$
 \tau_\theta=\inf\{t\ge0:F(t)\ge\theta\},\qquad 0<\theta<1 .
$$

**Theorem 1 (finite distribution test).** At $L=4096$ and every $N\ge 16L$, the hot run passes $1/2$ by $6L$ with probability greater than $0.99999$. The cooler run passes $1/2$ by $16L$ with probability less than $0.009$. Thus for any coupling the probability that the hot time is strictly smaller exceeds $0.99$. This comparison includes first crossings that later reverse. No scaling limit is used here.

**Theorem 2 (spatial law and ordering criterion).** Allow the initial $\beta$ to be anywhere in a compact subset of $(0,4)$, including sequences depending on $L$. Keep the same Hamiltonian and the same final temperature. Let
$$
 r_\beta=e^{-2\beta}L^{4\beta-16},\qquad
 \ell_\beta=(p_\beta/2+r_\beta)^{-1/2}.
$$
Take $L\to\infty$ and $N/\ell_\beta\to\infty$ for each preparation compared. For the pair $1,2$ it suffices that $N/L^2\to\infty$.
There is a deterministic centrally symmetric convex unit ball $B\subset\mathbb R^2$ with area $0<V=|B|<\infty$, specified by a unit-rate lattice growth process below, such that for fixed $u>0$,
$$
 F(u\ell_\beta)\ \longrightarrow\ 1-e^{-Vu^2},\qquad
 \frac{\tau_\theta}{\ell_\beta}\ \longrightarrow\
 \sqrt{\frac{-\log(1-\theta)}{V}}
 \tag{1}
$$
in probability. The two times satisfy $L\tau_\theta^{\rm hot}/\tau_\theta^{\rm cooler}\to 1$ in probability on the event of positive denominator, whose probability tends to one. The shape constant cancels. At any fixed quantile strictly between zero and one the same leading time formula holds. The probability that specified points $\lfloor\ell_\beta z_j\rfloor$ are all minus at this time tends to
$$
 \exp\!\left(-\left|\bigcup_j(z_j+uB)\right|\right).
 \tag{2}
$$
For fixed $\beta$ the time exponent in $L$ is $\min(\beta,8-2\beta)$. For two fixed inverse temperatures on the low-$\beta$ side of $8/3$ the hotter system crosses sooner with probability tending to one. Above $8/3$ and below 4 the cooler one crosses sooner. Across the two regimes compare the two $\ell_\beta$ including their constants. Specifically, if the ratio of predicted times has limit strictly below one, the corresponding strict ordering holds with probability tending to one. A leading tie is left open.

In the crossover $\beta=8/3+w/\log L$ at fixed real $w$, the limiting time in (1) in units of $L^{8/3}$ is
$$
 \left(\frac{-\log(1-\theta)}
 {V\big[\tfrac12 e^{-2w}+e^{-16/3}e^{4w}\big]}\right)^{1/2}.
$$
The slowest point of this limiting curve is $w=(16/3-\log4)/6$, by differentiation. This is a prediction for passage, distinct from thermodynamic coexistence at 4.

Equation (2) shows that spatial correlations persist on the growth scale. For example overlapping distinct translates have strictly larger joint survival probability than the product. The result derives a site-saturated nucleation and growth law in a regime of a reversible thermal system. The exponent two in the area law itself is classical.

## 2. Local estimates and a nonasymptotic test

The conditional odds of plus at inverse temperature $\beta$ are
$$
 L^{4\beta-16}\exp\left(\tfrac{\beta}{2}\sum_{j\sim i}s_j\right).
$$
Hence initial plus probabilities are at most $e^2 L^{-12}$ or $e^4 L^{-8}$, uniformly in the neighbors. At the final temperature each enabled sign update produces minus with probability at most $\delta=e^{16}L^{-16}$. We can mark potential failures by independent uniform marks at all sign rings with probability $\delta$ (or one if larger). Every activity refresh draws one with probability $p_8\le L^{-16}$.

A site with initial activity whose first spin ring comes before the first activity refresh and by time $b$ is an early seed. These events are independent over sites with probability
$$
 d_\beta(b)=\tfrac12 p_\beta(1-e^{-2b}).
 \tag{3}
$$
They force plus by $b$ in the absence of potential failures there, regardless of the neighbors. Early seeds are independent of all clocks after $b$. This competition of two exponentials accounts for the factor $1/2$.

For a fixed site in the hot run take $r=4L$, $b=32$ and $t=6L$. The taxicab ball of radius $r$ has $A_r=1+2r(r+1)$ sites. If there is an early seed in the ball, choose one using only data up to $b$, and follow a fixed shortest path from it to the site. In the absence of failure marks anywhere in the ball up to $t$, plus persists there and each next site takes at most the wait for its next spin ring. The auxiliary path time after $b$ is a sum of at most $r$ independent mean-one exponentials. We bound bad events by a union, without conditioning the rings on absence of failures. Thus
$$
 \Pr(s_i(t)=-1)
 \le e^{-A_r d_1(b)}+A_r t\delta
 +e^{-(t-b)/4}(4/3)^r .
 \tag{4}
$$
The last term uses exponential Markov at $1/4$. Markov on the fraction minus gives $\Pr(\tau_{1/2}>t)$ at most twice (4).

For the cooler run take $T=16L$, $R=12T$. Any appearance of plus up to $T$ needs an initial plus, initial activity or a fresh active bit somewhere in its ancestry. Otherwise each creating ring must use a neighboring plus. Tracing backward from a specified site ever plus, either there is a possible origin in its radius-$R$ ball or at least $R$ time-ordered spin rings along a nearest-neighbor path. Even for repeated vertices the factorial moment measure of the Poisson processes gives expected ordered count $T^R/R!$ per prescribed sequence. There are at most $4^R$ choices. This argument can equivalently use first appearances and a simple path. Therefore
$$
 \Pr(\exists t\le T:s_i(t)=+1)
 \le \big[1+2R(R+1)\big]\big(e^4 L^{-8}+p_2+T L^{-16}\big)+(e/3)^R .
 \tag{5}
$$
The ball count is an upper bound even with wrapping. A first passage implies at least half the sites have been plus by $T$, so twice (5) bounds its probability. Substitution proves Theorem 1. For explicit arithmetic use $8/3<e<11/4$, $\log(4/3)<1/3$ and the rational certificate in `check.py`.

Two controls separate possible explanations.

* With the neighbor option removed, any hot site ever plus by $6L$ requires its own initial plus, initial activity or activation. Twice $e^2L^{-12}+p_1+6L\,L^{-16}$ bounds passage probability, below $10^{-6}$ for Theorem 1. Rare hot activations alone cannot switch a macroscopic fraction this quickly.
* With **all** spin rings enabled the cooler copy is stochastically faster at the fixed parameters. The largest hot conditional odds are $e^2 L^{-12}$ and the smallest cooler odds are $e^{-4}L^{-8}$. They are ordered for $L^4>e^6$. This gives a sitewise ordered coupling even by successive sampling of equilibrium signs, since partial conditional probabilities are mixtures of full conditionals. Common final spin rings and uniforms preserve the order by ferromagnetic monotonicity. Thus the reversal requires the kinetics as well as the initial thermal ordering in this example.

## 3. From the quenched dynamics to random seeds

We prove Theorem 2. Constants in local estimates can be chosen uniformly for the indicated compact set of $\beta$. Abbreviate $\ell=\ell_\beta$ and $r=r_\beta$; both $r$ and $p_\beta$ tend to zero. We have $\ell\le C L^{8/3}$, and $\ell$ grows at least as a positive power of $L$. We will work in windows of diameter $O(\ell)$ for times $O(\ell)$. This avoids any union bound over a potentially much larger torus.

**Initial signs.** If all four neighbors are minus, the conditional plus probability is $q=r/(1+r)$. In every configuration it is between $q$ and $e^{4\beta}r$ since the odds are multiplied by at most $e^{4\beta}$. The unconditional excess over $q$ is at most $4e^{8\beta}r^2$ by bounding the probability of any plus neighbor. Generate the equilibrium signs in a fixed order from the successive true conditional probabilities using independent uniforms, and use the same uniforms with threshold $q$ for independent Bernoulli signs. Every successive conditional probability is at least $q$. Hence the coupling is ordered and the discrepancy at each site is bounded by the preceding unconditional excess. With probability $1-o(1)$ there is no discrepancy in any fixed such window since $\ell^2 r^2\to0$. This replacement is local and does not require assuming independent Gibbs signs.

**Dynamics up to the observation.** In the same enlarged window, the expected number of fresh one-bits or potential sign failures up to $u\ell$ is $O_u(\ell^3 L^{-16})=o(1)$. On their absence plus is permanent, initial activities die on their first refresh and the other way to create a plus is by growth from a neighboring plus. These statements concern the window. Outside influence can be removed at probability cost $o(1)$: a chronological path of length $k$ from a given site in time $t$ has union probability at most $(4et/k)^k$ for $k>4et$, by the ring argument in (5), forward or backward. Take a buffer of width greater than $12(u+1)\ell$, and union bound even over the $O_u(\ell^2)$ possible sites under consideration. Only nearest-neighbor rings can transmit dependence between different sites. The resulting windows lift to the plane since $N/\ell\to\infty$.

Take $b=10\log L$ and $h=\lceil 40b\rceil$. With probability $1-o(1)$ all initial activities in the enlarged window have refreshed by $b$ (use $O_u(\ell^2)e^{-b}$). At each site take the union of the independent replacement plus and the successful early seed from (3). The resulting set $D$ is independent over sites with density
$$
 d=q+(1-q)d_\beta(b),\qquad d\ell^2\longrightarrow1.
$$
It is independent of the ring processes after $b$. We do not condition its law on the high-probability events. In the interior at $b$, the true plus set contains $D$ and is contained in the taxicab $h$-enlargement of $D$, except on an event of probability $o(1)$. Indeed every plus can be traced to an initial plus or an initially active site whose own first spin ring preceded its refresh. Longer paths are ruled out by $O_u(\ell^2)(4eb/h)^h=o(1)$. Thereafter we can sandwich it locally between two permanent growth processes driven by the same subsequent clocks, starting from the two sets just described. The condition for permanent infection of a vacant site is a spin ring with some infected neighbor. All errors are union bounds on the original coupling.

## 4. The growth body

We detail the shape argument because the constant in the law must use the site's clock, regardless of the number of infected neighbors. Put independent exponential random variables of mean one on the vertices of $\mathbb Z^2$. The time $D(x,y)$ from $x$ to $y$ is the infimum over nearest-neighbor paths of the sum of vertex weights **including the departure vertex and excluding the terminal one**. Here $D(x,y)$ denotes a distance, distinct from the seed set $D$ above. Write $\mathcal B(t)=\{y:D(0,y)\le t\}$.

For a site at a fixed observation time, trace all possible sources backward. Once a site enters this exploration, its first backward ring adds all four neighbors simultaneously. The site remains a possible source, since an infected site stays infected. Each newly reached site has an unexamined Poisson process before its arrival, so the waits for its first backward ring are independent rate-one exponentials by deferred decisions. Equivalently run first-arrival exploration, revealing each vertex wait only upon its first entry. This proves that the backward set of possible starting sites has the law of $\mathcal B(t)$ up to translation and torus projection within the buffer. It explains the departure convention. We use only marginal shape bounds for several sites, without assigning independent clocks to overlapping explorations.

Here are details establishing the needed deterministic shape. For each nonzero integer direction $v$, the subadditive ergodic theorem applied to $D(iv,jv)$ gives $D(0,kv)/k\to\nu(v)$ almost surely and in mean. Translation by $v$ is ergodic on the independent environment, the path concatenation is subadditive, and a fixed coordinate path supplies the integrable linear upper bound. Expectations and lattice symmetries give the triangle inequality and symmetry, and integer homogeneity follows by subsequences. Moreover the probability of any simple path from 0 of length $k$ costing at most $ck$ is at most $(4ec)^k$, by the simplex volume bound on $k$ exponential weights. Loops can be deleted. Summing over lengths proves a positive linear lower bound for sufficiently small $c>0$ and rules out explosion. Thus $\nu$ extends by homogeneity and continuity to a norm with $c\|v\|_1\le\nu(v)\le\|v\|_1$.

For clarity, the directional limits imply a uniform shape on the scale $t$. With probability tending to one all vertices of $\mathcal B(t)$ lie in a taxicab ball of radius $Ct$ by the same long-path estimate for large $C$. In that box use a finite rational $\varepsilon$-net of the rescaled box, represented by integer multiples of finitely many direction vectors within bounded rounding error of the net times $t$. At the representatives the time errors are $o(t)$ in probability. For any vertex and a nearest representative, fixed paths in either direction have length at most $2\varepsilon t$ for large $t$. Their costs exceed $8\varepsilon t$ with exponentially small probability by the exponential moment at $1/2$, even after a union over the box. Subadditivity in both directions compares the times from the origin, and the norm is Lipschitz. Taking $\varepsilon$ small proves, for every fixed $\eta>0$ smaller than one,
$$
 (1-\eta)tB\cap\mathbb Z^2\subseteq\mathcal B(t)
 \subseteq(1+\eta)tB\cap\mathbb Z^2
$$
with probability tending to one, where $B=\{\nu\le1\}$. This derivation uses no isotropic disk approximation.


## 5. Passage and joint fluctuations

Apply the two growth comparisons at time $u\ell$ with elapsed growth time $u\ell-b$. For the inner process, infection means the backward set intersects the seeds. For the outer process it means the backward set enlarged by $h$ intersects the seeds. Since $h+b=o(\ell)$, for every fixed $0<\eta<u$ the actual indicator of plus at $x$ lies between the indicators of a seed in
$$
 x+(u-\eta)\ell B\qquad\text{and}\qquad x+(u+\eta)\ell B
$$
up to an event of probability tending uniformly to zero. The same sandwich applies to *ever* plus by this time, since on the good local event sign failures are absent. Deterministic comparison regions avoid any independence assumption about the random shapes. Boundary errors from integer rounding are negligible.

For any fixed number of sites as in (2) use the void probability $(1-d)^k$ with $k$ the lattice size of the union of the deterministic regions. Dividing $k$ by $\ell^2$ gives the corresponding area in the limit, since a convex body has null boundary. Let $\eta\downarrow0$ to obtain (2). This also identifies the one-site mean. For spatial averages, the two deterministic-region seed indicators at sites separated by more than $C_u\ell$ use disjoint independent seeds. Each bounding fraction therefore has variance $O_u(\ell^2/N^2)$, and the mean fraction of failed comparisons goes to zero. Markov, Chebyshev and then $\eta\downarrow0$ give the fraction limit in (1) for both present and ever-plus fractions.

Before the proposed time constant, the ever-plus fraction is below $\theta$ with probability tending to one. After it, the present fraction exceeds $\theta$ with probability tending to one. This proves the passage limit without assuming monotonicity of the original process. Convergence to a positive constant gives convergence of all fixed interior quantiles after rescaling. The temperature comparisons follow from the explicit length, using a union bound under any coupling. They need no assumption about means of rare very late passages.

## 6. Scope

The order reversal is a competition between thermally populated short-lived activity and already present droplets of the favorable sign. Both can give spatially growing sources, with the former dominating the pair $1,2$. The general ordering in Theorem 2 holds in the indicated many-domain regime. Theorem 1 gives a separate fixed-Hamiltonian finite test. Neither theorem identifies a transition time at a continuous critical point, asserts first-order stochastic dominance at all times, or infers a crossing from equilibration times. See [review.md](review.md) for comparisons and [README.md](README.md) for the finite tests.


## 7. A separate small-torus certificate

Here is a rigorous distribution test also at the parameters of the simulation, $N=256$, $L=12$. Use a permanent-growth comparison process starting all minus with the correct independent activities. Let these bits die on first refresh and let every enabled ring set plus. By the same graphical coupling, on the entire torus up to $t$ the probability of any sign path discrepancy is at most
$$
 E_\beta(t)=N^2\left(e^{2\beta} L^{4\beta-16}
    +t(1+e^{16}) L^{-16}\right).
$$
Use the same activity draw and clocks, excluding any initial plus, fresh one or sign failure. This bound is on events of the path, including passage. It is not a sampling error.

For the hot comparison process take early seeds up to time 2. Condition on their locations and follow a fixed shortest path after time 2 from the nearest seed to the test point. If that path has length $j$, the probability of not reaching the test point by time 32 is at most $\Pr(K<j)$ for an independent $K\sim{\rm Poisson}(30)$, by summing exponential waits. With no seed set the distance to infinity. Thus the probability the point is still minus is bounded by
$$
 \sum_{k=0}^{79}\Pr(K=k)(1-d_1(2))^{1+2k(k+1)}+\Pr(K\ge80).
$$
For these radii the torus balls are exact. Double this bound and add $E_1(32)$ to bound late hot passage. For the cooler comparison process passage requires at least one initially active site whose first sign ring beats its refresh. With no such site there cannot be a first plus. Its probability of passing is therefore at most $1-(1-p_2/2)^{N^2}$. Add $E_2(32)$.

The rational calculation in `check.py` bounds $e^{-30}$ by the reciprocal of the positive Taylor partial sum for $e^{30}$, and the Poisson tail by a geometric series from 80 onward. For hot void probabilities it uses $(1-d)^{16}\le1/(1+16d)$ and discards incomplete blocks. For the cooler absence probability it uses $(1-p)^{256}\ge1-256p$. The resulting rigorous inequalities are
$$
 \Pr(\tau_{1/2}^{\rm hot}\le32)>0.97,\qquad
 \Pr(\tau_{1/2}^{\rm cooler}\le32)<0.82.
$$
These certify separation of the two CDFs at a specific time for the original thermal process independently of the sample counts.
