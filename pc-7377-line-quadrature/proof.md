# A finite comparison on the line and the distributed-source quadrature limit

## 1. Answer and prior work

Fix a finite sleep rate $\lambda>0$ and use simple symmetric nearest-neighbor jumps of rate one. Write $p=\lambda/(1+\lambda)$ and $q=1-p$. Use the finite-volume interpretation of the quadrature domain, as is needed for the limit of finite measures with the constant tests. Equality of domains means equality up to Lebesgue null sets.

**Answer to PC-7377.** The limit is affirmative. For a bounded open set $A$ with null boundary, the sleeper cells converge weakly, against all bounded continuous functions, to $\zeta_a{\bf1}_{A^*}dx$ as the mesh decreases to zero. The convergence holds almost surely with common stacks on integer coordinates and hence in probability without that coupling. Here $\zeta_a$ is the point-source mass divided by visited volume in the limit. The open set $A^*$ contains $A$ up to null sets and satisfies the stated superharmonic inequalities.

There are two distinct inputs to this answer.

* For $d\ge2$ this is already covered by Y. Shmalo's December 2026 preprints. Theorem 1 of *The density and hockey-stick limits* supplies the cube hypothesis (C) in *Density, aggregate shape and relaxation*. In the latter, the two visited-ball bounds in Theorem 2 give $\zeta_a=\rho_c$ by counting lattice sites and taking a countable sequence of tolerances. Theorem 3 gives the asserted weak limit, quadrature inequality and uniqueness. Its distributional tests include the integrable superharmonic tests of the question by the mean inequality. The passage to cells is in Section 7 below. This use of two stated preprint results does not constitute an independent verification of them.
* The contribution here is a direct finite-scale comparison in $d=1$ for **every fixed deterministic lattice input** subject to mass and range bounds, including concentrated inputs. It compares the actual jumps and every half-line sleeper count with the obstacle output of the **actual atomic input**, without taking a source limit first. We deduce the filled-region statement on the whole line, including all meshes. Shmalo's Proposition 8 already gives a killed weak-output and $L^1$ jump-field estimate under a source-neighborhood hypothesis. His Lemma 9 uses block replay and saturation. We build on these ideas and do not claim priority for the general obstacle approach or for a qualitative implication of that proposition.

On the line let $\rho\in(0,1)$ be the common density from Hoffman, Johnson and Junge (HJJ), Theorem 1.1. Corollary 8.9 and nearest-neighbor connectivity identify the visited-set density in the question with $\rho$. We will use two fixed-tolerance, exponential interval estimates from the same paper. No higher-dimensional result is needed for our line theorem.

## 2. Deterministic comparison object

For a compactly supported positive measure $\mu$ of mass $m$, set
\[
 G(x)=\rho x^2-\int |x-y|\,d\mu(y),\quad
 C=\operatorname{gcm}(G),\quad v=G-C ,
\]
where gcm denotes the greatest convex minorant. We use either a finite atomic measure or ${\bf1}_A dx$. The zero input gives zero output. In both cases
\[
 v\ge0,\qquad v''=2(\sigma-\mu),\qquad
 \sigma=\rho{\bf1}_{\{v>0\}}dx.                                      \tag{1}
\]
All second derivatives here are distributional. Indeed if the support is in $[-B,B]$, then $C=G$ outside $[-B-2m/\rho,B+2m/\rho]$. There the tangent at $x$ lies below $G$ everywhere. For a point $z$ on the same exterior ray the tangent remainder is quadratic, and on crossing the support the possible loss is at most $2m|z-x|$, absorbed by $\rho|z-x|^2$. The constant lower bound on $G$ ensures existence of the minorant.

On each interval of strict separation the minorant is affine. Otherwise lifting a sufficiently short nonaffine piece to its chord in the open gap preserves convexity and contradicts maximality. At contact a downward corner of $G$ is impossible, since a supporting line is required. At every other contact $C'=G'$ by the same supporting-line test. There are no atoms at contact. Between two contacts the slope increase of $C$ is bounded by $2\rho$ times their distance by the formula for $G'$. Filling the affine gaps gives this Lipschitz bound on $C'$ everywhere. No point of the open filled source can be a contact, since $G$ is locally strictly concave there. On the contact set $v'=0$ and $v''=0$ almost everywhere by absolute continuity locally away from the finitely many atoms. These facts give (1), including the singular parts. In particular $\sigma$ has mass $m$ and $v$ is $4m$-Lipschitz by integration from the left.

## 3. Finite line theorem

Take an integer scale $n\ge1$, $K\ge1$, counts $b_i\ge0$ integral, all active, supported on $|i|\le Kn$, with $m=\sum b_i\le Kn$. In (1) take $\mu=\sum b_i\delta_i$ in **lattice units**. Let $u_i$ count jumps from $i$ during whole-line stabilization and $s_i$ be the terminal occupation bit.

Choose $0<\theta<1/2$ with $h(\theta)+(1-\theta)\log q<0$, where $h$ is binary entropy in natural units. Fix $M=\lceil C_0 n\rceil$ with $C_0>K+K/\theta+2K/\rho+5$, $L=2M+1$, and $T=\lceil C_1 n^3\rceil$ for a sufficiently large fixed $C_1$. For $2\le l\le L-2$, $0<\delta<\min(\rho,1-\rho)$ and $E>0$, put
\[
 H=16l^2,\quad B_0=\delta L+l+1,\quad
 R=H+4m+E+2LB_0.
\]
Let $P_l^+$ be the supremum over deterministic all-active inputs on a killed interval of length $l$ of the probability of retaining more than $(\rho+\delta)l$ sleepers. Let $P_l^-$ be the probability of retaining fewer than $(\rho-\delta)l$ starting with one active per site. HJJ Theorem 8.4 and Proposition 8.5, with the interval index adjusted by one, give $P_l^\pm\le C_\delta e^{-c_\delta l}$.

**Finite estimate.** Except with probability at most
\[
 C_2 e^{-cn}+2L\exp(-E^2/(8T))+L e^{-c l^2}
 +L(T+1)^2(P_l^++P_l^-+e^{-c l}),                                     \tag{2}
\]
there is no visit to $|i|\ge M$, and simultaneously
\[
 \sup_i |u_i-v(i)|\le R+E,\qquad
 \sup_{x\in\mathbb R}\left|\sum_{i\le x}s_i-\sigma((-\infty,x])\right|
                 \le 2\sqrt R+4.                                     \tag{3}
\]
Here $c,C_1,C_2$ may depend on $K,\lambda,C_0$. The probability estimate is uniform in the choice of the input, with no assertion of a simultaneous event for all inputs. Each fixed pair of positive tolerances on the $n^2$ and $n$ scales respectively gives failure at most $C e^{-c'n}$ for all sufficiently large $n$. Indeed choose $\delta,l/n,E/n^2$ sufficiently small fixed positive numbers with $l$ rounded down. The polynomial factors in (2) are harmless.

## 4. Localization, fluctuations and interval tests

Kill on arrival at $\pm M$. Use independent stacks of instructions, with a sleep attempt ignored in company. We use the abelian property of legal stabilization, as in Rolla's survey. Equivalently take independent fair jump arrows and independent Bernoulli($p$) bits $\xi_i(j)$ indicating at least one sleep instruction just before arrow $j$ since the preceding arrow. The outgoing response to $j$ total inputs including initial particles is $f_i(j)=j-\xi_i(j)$, with $f_i(0)=0$. Earlier effective sleeps are reversed by later arrivals. The response is nondecreasing. Processing arrivals in rounds gives the least fixed point of the response update with incoming arrows. The finite killed walk stabilizes almost surely, also with local sleeps suppressed, by the walk-lifetime bound below.

For a specified finite set $D$ of sites the probability that all were visited and all end empty is at most $q^{|D|}$. Suppress all sleep attempts on $D$, keeping the arrows. This can only increase jump counts by monotone iteration. On the event in question the original counts also solve the suppressed equations, so both least solutions coincide. At each site of $D$ the bit indexed by its positive suppressed jump count must then vanish. These indices are determined without the bits on $D$. This is a necessary test only, a use of the last-bit argument in PC-11499. A fully visited string of length $j$ therefore contains at least $\theta j$ sleepers except on an event of probability at most
$\exp\{j[h(\theta)+(1-\theta)\log q]\}$, by a union bound on the vacant subsets. Reaching either sink crosses a specified exterior string longer than $Kn/\theta$. Its required mass is impossible. This proves exponential confinement and couples the killed and full systems, the latter almost surely terminating by taking arbitrarily large boxes for fixed data.

Give each initial label a simple random walk up to the sink, revealing fresh steps whenever it jumps. This has the same process law and bounds total jumps by the sum of independent exit lifetimes. The expected exit time is at most $M^2$ by the quadratic martingale. Markov's inequality and restart in blocks of $2M^2$ give a bounded exponential moment at a fixed positive multiple of $M^{-2}$. Chernoff's inequality gives the cap $T$ except with probability $C e^{-cn}$.

Let $d_i$ be right jumps minus left jumps out of $i$, set $d_{\pm M}=0$ and define $D_{-M}=0$, $D_{i+1}-D_i=d_i+d_{i+1}$. For each fixed endpoint $j$, $D_j$ is a sum of predictable weights in $\{0,1,2\}$ times fresh fair signs in a nonanticipating legal schedule. Stop at $T$ jumps and pad with zeros. The martingale bound and union over endpoints give $\max|D_i|\le E$ on the jump cap with the second error term of (2).

Consider any length-$l$ block strictly between the sinks. Its outcome is reproduced by killing on exit and providing the actual two incoming counts at its endpoints in advance. The order inside is legal with the outside arrivals advanced, by local abelianness and monotonicity of legal operations. In detail, the topplings internal to the block can be replayed in order. Extra pending arrivals preserve legality, and commuting each addition past the legal operations preceding its original delivery leaves the same final state. On the cap there are at most $(T+1)^2$ choices. We bound failures for fixed choices and take the union, without conditioning the stacks on the arrivals.

For each choice the upper test fails with probability at most $P_l^+$. If at least $4l^2$ particles enter at the left end, reserve one active there. Route extras from there one at a time through occupied sites until they reach a vacancy or exit, leaving at least one active at every occupied site. Every such jump is legal in company. While a vacancy remains, gambler's ruin gives chance at least $1/l$ to fill the first one before exiting on the left. At least $3l^2$ trials are available, so stochastic binomial comparison gives failure to fill the block at most $e^{-cl}$. After filling, route all excess to the sinks in company. The unused instructions are fresh by adaptive revelation. Starting with one active per site the lower test now fails with probability at most $P_l^-$. This constructs a legal schedule for the fixed-input law.

Except with probability $L e^{-cl^2}$ every site's first $H$ arrows send at least $4l^2$ to the right by the binomial bound, whether or not they are used. Thus any block whose immediate left neighbor has $u_i\ge H$ passes the lower test on the good event. Tiling intervals by blocks and discarding fewer than $l$ end sites, and also the first site for the lower bound, gives
\[
 \sum_I s_i\le \rho|I|+ B_0,\qquad
 \sum_I s_i\ge \rho|I|- B_0\quad\text{if }u_i\ge H\text{ throughout }I. \tag{4}
\]
All probability losses have now been included in (2).

## 5. Current comparison and the half-line bound

Let $f_i$ denote net rightward flux across $(i,i+1)$ in this section. Conservation and the decomposition of jumps give
\[
 f_i-f_{i-1}=b_i-s_i,\qquad
 u_{i+1}-u_i=-2f_i+d_i+d_{i+1}.
\]
On the no-exit event extend $u,s,d$ by zero and $D$ by constants outside the box. Then $\Delta(u-D)=2(s-b)$ on the whole line for $\Delta z_i=z_{i+1}-2z_i+z_{i-1}$. On sampling (1) at integers we also have
\[
 \Delta v(i)=2(r_i-b_i),\qquad
 r_i=\int(1-|x-i|)_+\,d\sigma(x).
\]
This follows by two integrations, or the distributional second derivative of the tent. Here $0\le r_i\le\rho$ and $r_i=\rho$ if $v(i)>4m$, by the Lipschitz bound. Consequently $w_i=u_i-D_i-v(i)$ satisfies
\[
 \Delta w_i=2(s_i-r_i),\qquad |w_{\pm M}|\le E.
\]

Set $a=H+4m+E$. In a component $[j,k]$ of $w>a$, one has $u_i\ge H$. By (4), $\sum_I\Delta w_i\ge-2B_0$ for every subinterval. The entering slope $w_j-w_{j-1}$ is positive. Every slope through the exit is therefore at least $-2B_0$. Summing from any site to $k+1$ bounds the height by $a+2LB_0$. In a component of $w<-a$ one has $v(i)>4m$, hence $r_i=\rho$. The upper inequality in (4) gives the same argument for $-w$. Thus $\|w\|_\infty\le R$ including its constant tails.

Since $|\Delta w_i|\le2$, averaging $h$ consecutive first differences gives
$|w_{i+1}-w_i|\le 2R/h+h-1$ for every positive integer $h$. The first difference is twice the cumulative sum of $s-r$ from the far left. Use $h=\lceil\sqrt R\rceil$. The tents form a partition of unity and the cumulative weights through $\lfloor x\rfloor$ differ from the half-line indicator only in a unit interval, of $\sigma$-mass at most one. This proves (3).

## 6. Passage to one fixed filled source on all meshes

For $\epsilon\downarrow0$ let $n=\lfloor1/\epsilon\rfloor$ and $b_i={\bf1}_A(\epsilon i)$. Fix a common $K$ as above. Under $x\mapsto x/n$ divide measures by $n$ and potentials by $n^2$. The rescaled input converges weakly to ${\bf1}_A dx$ by Riemann integrability and $n\epsilon\to1$. The rescaled $G$ converges uniformly on the common compact interval containing all noncontact regions, by the Lipschitz dependence of $|x-y|$ on $x$ and weak convergence. The convex envelope there depends only on that interval: it agrees with $G$ at both ends and all intervening free chords have both ends within it. Equivalently any convex minorant on the interval is below the global one on the contact set and below each free chord. On a fixed interval the envelope is nonexpansive for the supremum norm by translation by constants. Thus the rescaled $v$ converges uniformly. By (1) and smooth compactly supported tests the rescaled $\sigma$ converges weakly to the corresponding continuum output, since masses and supports are bounded. Its limiting distribution function is continuous.

For fixed $n$ all possible $b$ differ from the choice at $1/n$ only at sites with $i/n$ within $O(1/n)$ of $\partial A$. There are $o(n)$ of these by covering each site by its mesh cell and using the null compact boundary. Hence even the union over all those inputs costs at most $2^{o(n)}$. Use the fixed-tolerance conclusion of (2)–(3), sum over $n$, and apply Borel–Cantelli for a countable sequence of tolerances tending to zero. This proves almost sure uniform cumulative convergence of rescaled terminal counts and uniform convergence of the rescaled jump field on the grid. Rescaling by $\epsilon$ instead gives the same limit. No independence across meshes is needed. If $A$ is empty the claim is immediate.

## 7. Identification and uniqueness of the line domain

Put $\mu={\bf1}_A dx$ and $\Omega=\{v>0\}$. By Section 2 this bounded open set contains $A$. On a component $(a,b)$ of $\Omega$, both $v$ and $v'$ vanish at its two ends. Equation (1) gives matching mass and first moment of $\mu$ and $\sigma$ there. For each $t\in(a,b)$,
\[
 \int_{(a,b)} -|x-t|\,d(\mu-\sigma)(x)=v(t)\ge0.
\]
In one dimension integrable superharmonic tests are concave on each component, up to the usual almost-everywhere representative. This follows also by testing the local mean inequality against smooth nonnegative functions and taking second differences. A piecewise affine concave function is an affine function plus a positive combination of the displayed tests. For an integrable concave function take successive minima of supporting lines at a countable dense set. These decrease to it, with integrable differences from the first line. Passing to the limit and summing over components proves the required inequality.

Conversely let $\Omega'$ be a finite-volume open competitor and put $\sigma'=\rho{\bf1}_{\Omega'}dx$. Use both signs of affine tests supported on a single component to match its mass and first moment. Each component has bounded length, meets the bounded source in positive measure and has length at most $|A|/\rho$, so the entire competitor is bounded. The tests $-|x-t|$ on each component give
\[
 v_*(t)=\int |x-t|\,d(\sigma'-\mu)(x)\ge0,
\]
since other components cancel by their affine moments. Off $\Omega'$ all contributions cancel. Now $G-v_*$ is convex, since its second derivative is $2\rho{\bf1}_{(\Omega')^c}dx$. It is equal to $G$ off $\Omega'$ and affine on each component of $\Omega'$. The chord argument shows it is precisely $C$. Thus $\sigma'=\sigma$. This does not distinguish representatives differing at a contact point.

Finally in any dimension, replacing each atom of weight $\epsilon^d$ by a filled cell of volume $\epsilon^d$ changes the integral of any bounded continuous test by $o(1)$. Indeed weak convergence gives tightness, and the test is uniformly continuous on each enlarged compact set. This completes the answer in the stated topology.

## References and scope

* [PC-7377](https://openrsi.foundation/openrsi-physics/commons/p/PC-007377/), [Levine and Silvestri, §3, Conjecture 6](https://arxiv.org/abs/2306.01698).
* [Hoffman, Johnson and Junge, Theorem 1.1, Theorem 8.4, Proposition 8.5, Corollary 8.9](https://arxiv.org/abs/2406.01731), [Levine and Liang, Theorem 1](https://arxiv.org/abs/2110.14008), [Rolla, stack representation](https://arxiv.org/abs/1906.05037).
* Y. Shmalo, [The density and hockey-stick limits for activated random walk on lattice cubes](https://doi.org/10.5281/zenodo.25160335), Theorem 1, and [Density, aggregate shape and relaxation for activated random walk](https://doi.org/10.5281/zenodo.25160414), Theorems 2–3, Proposition 8, Lemmas 9 and 13.
* [PC-11499, earlier contribution on vacancy](https://github.com/OpenRSI-Foundation/physics-commons/issues/7544). The companion PC-12559 argument uses related line estimates to address a different, local question. No microscopic limit follows from (3).
