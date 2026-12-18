# Fast common-noise coalescence is impossible at and below the pure Curie temperature

Denis Titov · Independent researcher · [PC-1524](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1524)

## 1. Result and quantifiers

Use periodic boxes $(\mathbb Z/L\mathbb Z)^d$, $N=L^d$, $d=2,3$, with independent fair signs $J_{xy}$ on undirected nearest-neighbor bonds. Use a fixed finite inverse temperature $\beta\ge0$. The Gibbs weights are proportional to $\exp(\beta\sum_{\langle x,y\rangle}J_{xy}\sigma_x\sigma_y)$. At each step choose a uniform random site and set it to plus if a fresh uniform number in $[0,1]$ is below its one-site conditional probability of plus. Two copies use the same locations and uniforms. Let $T_L$ be their meeting time in **single-site updates**, with independent uniform spin configurations at time zero, independent of the bonds and updates. Let $\mathbf P$ include all sources of randomness and $\mathbf P_J$ condition on the bonds.

Write $\beta_{\rm F}$ for the inverse critical temperature for unit positive bonds on $\mathbb Z^d$ and zero external field.

**Theorem.** The condition
$$
\limsup_{L\to\infty}\mathbf P\{T_L\le C N\log N\}>0
\quad\text{for some fixed }0<C<\infty
\tag{1}
$$
implies $\beta<\beta_{\rm F}$. In particular the infinite-volume spin glass has a unique Gibbs state, with
$$
\mathbb E_J\left[\langle\sigma_x\sigma_y\rangle_J^2\right]\le A e^{-b|x-y|_1}
\tag{2}
$$
for some $A,b>0$. The high-temperature conclusion will hold even uniformly in the bond signs. For every $\beta\ge\beta_{\rm F}$ and every fixed $C>0$, the left event in (1) has probability at most
$$
\exp\{-N^{1-o(1)}\}.
\tag{3}
$$
The same upper estimate, with possibly different $o(1)$, holds for $\mathbf P_J$ almost surely along the boxes, under any joint realization of the disorder across sizes having the prescribed marginals.

Thus even an annealed success probability bounded below along a subsequence is enough. Almost-sure high-probability fast coupling as in the question, a uniform bound for all pairs of initial states, and simultaneous coalescence from every state are all stronger hypotheses. The same implication holds for a uniformly bounded mean in units of $N\log N$ by Markov's inequality. The random-start result concerns two independent *full* fair configurations. It need not apply to a single prescribed pair or to perturbations at just one site.

Consequently this particular fast-coupling criterion cannot extend paramagnetism to any temperature below the pure Curie temperature. This does not imply that paramagnetism ends there. The theorem makes no converse assertion that this coupling is fast throughout the high-temperature phase. It also makes no assertion about the threshold for growth rates larger than $N\log N$ or about a finite range of simulation sizes.

## 2. Graphical events on two different scales

For the proof, give each site a rate-one Poisson process with independent uniform marks. On a torus the embedded jump attempts give exactly the random-site rule, with a Poisson number of attempts of mean $Nt$ up to time $t$. On the infinite lattice let
$$
p(t)=\mathbf P\{X_t(0)\ne X'_t(0)\},
$$
where time is now continuous and the two starts are independent fair spins at every site.

**Locality.** To determine a value at time $t$ one can follow the most recent update backwards and ask for its neighbors. An influence from distance $r$ requires a time-ordered nearest-neighbor path of at least $r$ steps. The probability of such a path from a specified output is at most
$$
B(r,t)=\sum_{j\ge r}(2dt)^j/j! .
\tag{4}
$$
Indeed a given sequence requires an ordered tuple of Poisson times, of expected count $t^j/j!$, including repeated sites by the factorial moment formula. This also constructs the infinite process at finite times by truncation. For any $b>0$, taking $r=\lceil vt\rceil$ for sufficiently large fixed $v$ gives $B(r,t)\le e^{-bt}$ for large $t$, for example by $B(r,t)\le\exp(2de\,t-r)$. Reading two starts needs just the same graphical cone.

The main step is to show that
$$
\beta\ge\beta_{\rm F}\quad\Longrightarrow\quad
\lim_{t\to\infty}\frac{-\log p(t)}{t}=0 .
\tag{5}
$$
In particular it will suffice to exclude even a sparse sequence of exponential dips. The trivial lower bound $p(t)\ge e^{-t}/2$ follows from no update at the origin.

**How (5) gives (3).** Take $t=2C\log N$ and choose $r=\lceil vt\rceil$ large as above with $b=2$. Pack $M\ge c_d N/(r+2)^d$ separated cubes of radius $r$ in the torus, leaving gaps of at least two sites. In each cube ask for the event that the center's cone stays strictly inside and the two answers disagree. This event can be decided using only the initial spins, bond signs and marked clocks inside the cube. Stop the backward exploration at the boundary and declare failure if it reaches it. The events are independent under the annealed law. Each has probability at least $p(t)-B(r,t)$. Hence the probability of equality of the full configurations at time $t$ is at most
$$
\exp\{-M(p(t)-B(r,t))\}.
$$
By (5) the exponent in magnitude is at least $N^{1-o(1)}$. Once met, the copies stay together. The Poisson clock count is independent of the embedded chain and exceeds $\lfloor C N\log N\rfloor$ with probability tending to one. Divide the continuous-time bound by that probability to get (3). For each positive integer $C$, Markov's inequality at the square root of the annealed upper bound gives summable exceptional probabilities over $L$. Apply Borel–Cantelli and then monotonicity in $C$.

## 3. An auxiliary torus and a rare clean region

Suppose instead that for some $\gamma>0$ there are arbitrarily large times $t$ with $p(t)\le e^{-\gamma t}$. In Sections 3–6 take limits along these times. Use a **different** torus with side $\ell=\lceil 5v t\rceil+5$ and $n=\ell^d$, with (4) for $b>\gamma$. This side is only linear in time. A union bound over its sites gives
$$
\mathbb E_J e_J(t)\le n(p(t)+B(\lceil vt\rceil,t)),\qquad
e_J(s)=\mathbf P_J\{X_s\ne X'_s\ \text{somewhere on the auxiliary torus}\}.
\tag{6}
$$
This follows by matching the environments and clocks on the embedded cube for each separate marginal. It uses no uniform boundary estimate.

Insist that all bonds of a cube of radius $\lfloor t^{1/(2d)}\rfloor+2$ at the origin are positive. The event costs $\exp[-O(\sqrt t)]$, meaning its probability is at least this number. Dividing (6) by this probability shows that one can choose a fixed environment for each $t$ with this growing pure region and
$$
e_J(s)\le e_J(t)\le e^{-\gamma t/2}=:\varepsilon_t,\qquad s\ge t.
\tag{7}
$$
Only the full coalescence event is used for the monotonicity. A single site's disagreement need not decrease. There is no claim that a whole neighborhood of the large, original torus is pure.

## 4. Turning fair starts into approximate equilibrium

Fix the auxiliary environment. Denote the uniform product law by $\nu$, the heat-bath semigroup by $P_s$, and the time-$s$ law by $\mu_s=\nu P_s$. Use $\pi$ for the stationary finite-volume Gibbs law. The crucial point is that two fair starts can agree long before an arbitrary start has mixed. We use no density comparison of $\pi$ with $\nu$.

Write $\Phi_{a,b}$ for the update map from time $a$ to $b$ and $U$ for one independent fair initial vector. For every $v'\ge0$,
$$
\Pr\{\Phi_{-v',t}(U)\ne\Phi_{0,t}(U)\}\le 3n v'\varepsilon_t .
\tag{8}
$$
To see this, extend the lookback time in increments of length $h$. With probability at most $(nh)^2/2$ an increment has at least two attempts. With zero attempts nothing changes. Given exactly one attempt, the new input $V$ to the old map has density at most two relative to $\nu$, since only one fair bit has been replaced. The new bit can be arbitrarily biased given the others. Both $V$ and $U$ are independent of the old map, though they need not be independent of one another. Compare their outputs separately to the output of a third independent fair input under that same old map. Their disagreement probability is at most $2e_J(s)+e_J(s)$, where $s\ge t$ is the old length. Sum over the increments, then take the mesh to zero at fixed $n,t,v'$. This proves (8).

Two consequences will be used. First, $\|\mu_{t+1}-\mu_t\|_{\rm TV}\le3n\varepsilon_t$. Second, for any $u\in[t,t+1]$ and any real function $F$ odd under global spin reversal,
$$
|\mu_u(FP_t F)|\le2\|F\|_\infty^2(1+3nu)\varepsilon_t .
\tag{9}
$$
Indeed take $X_0=\Phi_{-u,0}(U)$, $X_t=\Phi_{0,t}(X_0)$, and compare the latter to $Y_t=\Phi_{0,t}(U')$ for a new independent fair vector $U'$. By (8) and (7) the probability of disagreement is at most $(3nu+1)\varepsilon_t$. The comparison output $Y_t$ is independent of $X_0$. Both have spin-flip symmetric laws, which proves (9).

### A law of small entropy dissipation

Put $\mathcal E(g,g)=-\pi(g\mathcal Lg)$ for the rate-one heat-bath generator $\mathcal L$. There exists a $u\in[t,t+1]$ such that for $\mu=\mu_u$ and $w=\sqrt{\mu/\pi}$,
$$
\mathcal E(w,w)\le \exp(-c t)
\tag{10}
$$
for a fixed $c>0$ and all sufficiently large selected times. Constants below can be decreased while remaining independent of the environment and time.

For the proof, $\log(1/\pi_{\min})\le n(\log2+2d\beta)$. Two laws within TV $z$ have Shannon entropies differing by at most $h_2(z)+z n\log2$ by a maximal coupling and conditioning on the mismatch indicator. Here $h_2$ is binary entropy in nats. Thus the relative entropy drop $D(\mu_t\Vert\pi)-D(\mu_{t+1}\Vert\pi)$ is exponentially small by (8), since all polynomial factors in $n,t$ are harmless. Reversibility and differentiation on this finite state space give
$$
-\frac{d}{ds}D(\mu_s\Vert\pi)=
\mathcal E(f_s,\log f_s)\ge4\mathcal E(\sqrt{f_s},\sqrt{f_s}),
\qquad f_s=\mu_s/\pi .
$$
All densities are positive. Apply $(a-b)(\log a-\log b)\ge4(\sqrt a-\sqrt b)^2$ on each transition, also immediate from Cauchy–Schwarz on the interval between $a,b$. Integrate for one time unit to obtain (10).

**Direct cross-check at the left endpoint.** In fact one can take $u=t$. By (8) with $v'=h$ and the right derivative of the law, $\|\dot\mu_t\|_1\le 6n\varepsilon_t$. The no-attempt event gives $\mu_t(x)\ge 2^{-n}e^{-nt}$ for every $x$. Together with the bound on $\pi_{\min}$ this implies
$$
\|\log f_t\|_\infty\le n(t+\log 2+2d\beta).
$$
The entropy derivative equals $\sum_x\dot\mu_t(x)\log f_t(x)$, since the total mass is constant. Its absolute value is at most $6n^2(t+\log 2+2d\beta)\varepsilon_t$. This proves (10) directly at the dip time without an entropy continuity estimate.

## 5. A magnetic variance bound from an exponentially small correlation

Choose $u$ as in (10). For any fixed finite set $B$ of sites put $F=\sum_{i\in B}\sigma_i$. All the estimates are uniform over its placements on the auxiliary torus. Write $V=\mu(F^2)$, the variance by spin-flip symmetry.

Let $Q(x,y)=\mu(x)P_t(x,y)$. By detailed balance
$$
\langle wF,P_t(wF)\rangle_\pi
=\sum_{x,y}\sqrt{Q(x,y)Q(y,x)}F(x)F(y).
$$
Since $F(x)F(y)$ is symmetric, the difference of this expression from $\mu(FP_t F)$ in absolute value is bounded by
$$
\|F\|_\infty^2\big(1-\langle w,P_t w\rangle_\pi\big)
\le\|F\|_\infty^2\,t\,\mathcal E(w,w).
\tag{11}
$$
Indeed replace $Q$ by its arithmetic symmetrization, subtract the geometric mean, and use $1-e^{-t\lambda}\le t\lambda$ on the spectrum of $-\mathcal L$. This avoids any need to infer that $\mu$ and $\pi$ are close in TV. By (9)–(11), for some fixed $\zeta>0$,
$$
0\le \langle wF,P_t(wF)\rangle_\pi\le |B|^2 e^{-\zeta t}.
\tag{12}
$$

On the other hand the spectral theorem and Jensen's inequality give
$$
\langle wF,P_t(wF)\rangle_\pi
\ge V\exp\{-t\mathcal E(wF,wF)/V\},\qquad V>0 .
\tag{13}
$$
The spectral weights here are nonnegative, including any mass at zero. For the energy split a jump into $w(x)(F(y)-F(x))+F(y)(w(y)-w(x))$. The triangle inequality in the edge norm yields
$$
\sqrt{\mathcal E(wF,wF)}
\le \sqrt{2|B|}+|B|\sqrt{\mathcal E(w,w)} .
$$
The factor two uses a jump of size at most two at rate at most one per site and the half in the Dirichlet form. Along any placements with a positive limit of $V$, take logs in (12)–(13), divide by $t$ and pass to the limit. By compactness, including zero limits,
$$
\limsup_{t\to\infty}\sup_{\rm placements}\mu(F^2)
\le 2 |B|/\zeta
\tag{14}
$$
along the putative dip times. The constant is common to all fixed $B$. The limits are taken before letting $|B|$ grow.

## 6. The pure-region contradiction, including the critical point

For a site $i$ let $K_i$ be conditional spin resampling in the chosen bond environment. It is an orthogonal projection in $L^2(\pi)$. The corresponding summand of $\mathcal E(w,w)$ is $\|w-K_i w\|_{2,\pi}^2$. Consequently, for any bounded function $f$ with $K_i f=0$,
$$
|\mu(f)|=|\pi((w^2-(K_iw)^2)f)|
\le2\|f\|_\infty\sqrt{\mathcal E(w,w)} .
$$
Apply this to $f=g-K_i g$. Average translates of $\mu$ with centers in the middle half of the growing pure cube in Section 3. Periodically extend for this local limit and average also over lattice point symmetries. Take a subsequential weak limit by compactness. The averaging boxes are Følner sets, so the limit is invariant under translations and lattice symmetries. Every fixed local resampling now sees only positive bonds. The bound just proved gives the one-site Gibbs condition in the limit for every local test. It gives the full Gibbs condition since in any finite region conditional single-site resamplings have the finite-region Gibbs measure as their unique invariant law. Spin-flip symmetry persists. All translates and orientations obey (14), so the limit $\nu_*$ satisfies
$$
\nu_*\left[\left(\sum_{i\in B}\sigma_i\right)^2\right]\le2 |B|/\zeta
\quad\text{for every fixed finite }B .
\tag{15}
$$

Here we use two established ferromagnetic Ising results, with the nearest-neighbor unit-coupling normalization in both.

1. [Raoufi, Theorem 1](https://arxiv.org/abs/1710.07608) identifies every invariant ferromagnetic Gibbs state on this amenable transitive graph as a mixture of the plus and minus states. The two have equal even correlations. Thus the two-point function of $\nu_*$ is the plus-state two-point function, which is nonnegative and dominates the finite free-boundary correlations. The last property follows from ferromagnetic monotonicity with respect to bonds and nonnegative fields, by extending the volume and taking the plus boundary limit.
2. The [Duminil-Copin–Tassion finite-set criterion, §2 just after Theorem 2.1](https://arxiv.org/abs/1502.03050) identifies $\beta_{\rm F}$ with the supremum of the inverse temperatures at which some finite set $S\ni0$ has
$$
\varphi_\beta(S)=\sum_{x\in S,\ y\notin S,\ x\sim y}
 \tanh\beta\,\langle\sigma_0\sigma_x\rangle_{S,\beta,0}<1 .
$$
Here the finite expectation is free boundary and the function is continuous for fixed $S$.

Apply (15) to increasing cubes and divide by their sizes. The relative overlap with each fixed translate tends to one. Nonnegativity and Fatou's lemma imply summability of the plus two-point function over the lattice. In particular $\varphi_\beta(S)\to0$ along centered cubes by comparison with the tail of that sum. A strict inequality for one finite cube persists at some slightly larger $\beta$. The criterion gives $\beta<\beta_{\rm F}$, contradicting the assumption in (5). This last continuity argument is needed at equality. It does not assume the absence of spontaneous magnetization at criticality.

We have proved (5) and therefore (3). In particular the cost of asking for an atypical region was paid on an auxiliary torus growing only linearly with time. No estimate uniform over boundary conditions of rare regions below the pure Curie temperature was assumed.

## 7. From the temperature restriction to paramagnetism

For completeness here is a comparison proving the required uniqueness and decay for **every** fixed sign environment once $\beta<\beta_{\rm F}$. In a finite box with fixed exterior spins use the identity
$$
 e^{\beta J_{xy}\sigma_x\sigma_y}
 =e^\beta[(1-p_b)+p_b\,{\bf1}_{\sigma_x=J_{xy}\sigma_y}],
 \qquad p_b=1-e^{-2\beta}.
$$
Take all edges touching the box and treat the exterior endpoints as fixed. The bond law is the ordinary ferromagnetic random-cluster law with parameter two and wired exterior, conditioned on compatibility of all open-edge constraints with the assigned spins. Indeed each connected component missing the exterior gives two sign choices, and a component touching it gives one if compatible. Compatibility is decreasing in the open set. The case $\beta=0$ is immediate.

One can couple two different exterior assignments through the same wired ferromagnetic bond sample. Explore its cluster from the exterior, revealing all edges incident to the growing cluster. Reveal each such edge also for both constrained laws using a common uniform number. The constrained conditional probability is no larger at each step. To verify this, first condition the ordinary law on the constrained past. Positive association of the ordinary law with any past pins implies that further conditioning on the decreasing compatibility event can only lower the opening probability. Increasing the past pins to the dominating past then only raises the ordinary probability. These two properties follow from the random-cluster lattice condition for $q=2$ (or the increasing single-edge conditional odds with the number of connections). The exploration order depends only on previously exposed outcomes. At each step the marginal conditional laws on the unexposed edges can be retained, which justifies the adaptive coupling.

At termination every cut edge is closed in both constrained samples. The untouched interior therefore has the same free signed model in both and can be sampled identically. The disagreement probability at a fixed site is at most its wired connection probability to the exterior, equal to the plus-boundary magnetization of the ordinary ferromagnet by the same expansion. This tends to zero below its critical point. A union bound over any fixed observation region proves infinite-volume uniqueness for the signed model.

With free boundary the identical expansion and domination show that the absolute two-point function is at most the corresponding ferromagnetic free connection probability. A disconnected pair has zero conditional spin product mean, and a connected pair has product of modulus one. Pass to the unique limits. The exponential estimate of [Duminil-Copin and Tassion, Theorem 2.1(3)](https://arxiv.org/abs/1502.03050) bounds the ferromagnetic correlations when $\beta<\beta_{\rm F}$. Squaring and averaging give (2). This completes the proof.

## 8. Quantitative interpretation

The two spatial scales yield an explicit diagnostic even away from the obstruction. Define
$$
\gamma_*=\liminf_{t\to\infty}[-\log p(t)]/t .
$$
The infimum of constants $C$ giving probability tending to one of coalescence by $C N\log N$, under the annealed law, equals $1/\gamma_*$, with $1/0=\infty$.

For $C>1/\gamma_*$ use a continuous time $t=C'\log N$ with $1/\gamma_*<C'<C$. A union bound on the torus and (4) give failure probability tending to zero. With probability tending to one there are fewer than $CN\log N$ attempts by that time. For $0<C<1/\gamma_*$ choose $C'>C$ and $\alpha>\gamma_*$ with $\alpha C'<1$. Along a sequence $t_j\to\infty$ with $p(t_j)\ge e^{-\alpha t_j}$ choose $L_j=\lfloor e^{t_j/(d C')}\rfloor$. The packing bound of Section 2 at $t_j$ gives success probability tending to zero along these sizes, also in the embedded chain. The infimum statement asserts no limit at the boundary. For $\beta=0$, $p(t)=e^{-t}/2$ and the constant is one, in agreement with waiting for the initially differing sites to be updated.
