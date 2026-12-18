# A boundary variance obstruction for activated random walk on a torus

Denis Titov · Independent researcher · PC-12567

## 1. Claim and finite inequality

**No, in every dimension $d\ge2$.** The proposed estimate is uniform over the side lengths. It fails even if the shortest side tends to infinity and the longest side is $o(L)$. The proof works at every fixed $0<\zeta<1$ and $0<\lambda<\infty$, in particular throughout the positive density range in the question. The restriction to arbitrary rectangles is important. No conclusion against power-law suppression for cubes alone, for bounded aspect ratios, or in dimension one is intended.

Use the nearest-neighbor torus $(\mathbb Z/L\mathbb Z)^d$, $L\ge3$, let $n=\lfloor\zeta L^d\rfloor$, and put $\rho=n/L^d$. Write $\xi_x$ for final sleeper indicators, $N_U=\sum_{x\in U}\xi_x$, and $V(U)=\operatorname{Var}(N_U)$. We treat two laws.

* Start in stationarity for the wake chain, wake all particles, and stabilize. The final configuration again has the stationary law.
* Place $n$ active particles at independent uniform sites and stabilize. This gives the law of the free chain at step $n$ from the empty state.

For integers $1\le m,r<L$, let $Q_m=[0,m)^d$ and $B_{m,r}=[0,m)\times[0,r)^{d-1}$ on the lattice. Define
$$
a=\frac{\lambda}{1+\lambda},\qquad b=\frac1{2d(1+\lambda)},\qquad
c=\left(\frac{\min(a,b)}2\right)^7,\qquad \kappa=c(1-c).
$$
For either law,
$$
\boxed{\frac{V(Q_m)}{m^{2d}}+
\frac{d m}{2\kappa\,r^{d-1}} V(B_{m,r})\ \ge\ \rho(1-\rho).} \tag{1}
$$
In particular, taking $m=\lceil\log L\rceil$ and $r=\lfloor\sqrt L\rfloor$ for large $L$, at least one of
$$
V(Q_m)\ge \tfrac12\rho(1-\rho)m^{2d},\qquad
V(B_{m,r})\ge\frac{\kappa\,\rho(1-\rho)}{d m^2}|B_{m,r}| \tag{2}
$$
holds at **each** size. Selecting a violating window requires no assumption on how the particle pattern changes with size.

Indeed, if $V(U)\le C|U|^{1-\varepsilon}$ for both families with any fixed $C<\infty,\varepsilon>0$, the left side of (1) is at most
$$
C m^{-d(1+\varepsilon)}+
\frac{d C}{2\kappa}m^{2-\varepsilon}r^{-(d-1)\varepsilon}\ \longrightarrow\ 0
$$
when $d\ge2$, whereas the right side tends to $\zeta(1-\zeta)>0$. The proof of (1) follows.

## 2. Legal orders and delayed arrivals

Start with any arrangement of $n$ active particles, fixed or sampled independently of the new randomness. Each site has an independent stack of independent instructions. Each instruction is sleep with probability $a$, or a jump in each specified direction with probability $b$. A toppling at a site with active particles is legal. It reads the next instruction. Sleep succeeds only for a single particle, and an incoming particle wakes a sleeper. Multiplicity at least two always means all are active. Choosing a site proportionally to its number of active particles gives the embedded physical dynamics with null attempts added. In particular the jump rate per active particle is one and the sleep rate of a solitary particle is $\lambda$.

Stabilization is almost sure. From any state one can move a surplus particle along a path to an empty site, leaving at least one particle at each previously occupied intermediate site. One may choose the first empty site encountered. Waking sleepers causes no difficulty. Repeat until all occupied sites have one particle, then sleep every active particle. Such a path has positive probability, and there are only finitely many states at fixed mass. For the wake update, every stable $n$-set can be reached from every other after waking, by routing the active particles to the targets with no sleeps en route and then sleeping all. Thus the stationary distribution is unique. It is invariant under translations and coordinate symmetries, as is the law from uniform initial placements.

For clarity, the stack property used below can be seen locally. Moving an arrival earlier across a legal jump at its receiving site preserves legality and the resulting state. It also commutes with a legal sleep. A successful sleep followed by an arrival leaves two active particles, exactly as an arrival followed by an ineffective sleep. The case of an already ineffective sleep follows by counting. Thus at fixed local instruction counts a legal history has a final state determined at each site by the total incoming count and local prefix. More arrivals can be appended last to compare two histories with the same local prefix.

Fix stacks admitting a finite complete legal stabilization, as holds almost surely by the physical dynamics. No legal sequence can first exceed the complete count at a site. Just before that putative toppling the local counts agree and the incoming count there is at most the complete one, because all jumping prefixes are shorter or equal. An active site would remain active under the extra arrivals, contradicting final stability. Hence every legal prefix has bounded length and all complete sequences agree. This also shows that inserting particles one by one with intermediate stabilizations gives the same answer as inserting them all initially. Moving future insertions earlier preserves legality. Using fresh unread stacks after each stage has the required law. This proves the free-chain assertion in Section 1.

Fix any matching of nearest-neighbor edges. Make each matched pair a block and each leftover vertex a singleton. Run the following experiment.

1. Begin with empty blocks and put all the initial particles in a first-in first-out queue as arrival messages, in an order fixed by their initial arrangement.
2. Take the next message. Insert one particle in the specified block at the target vertex. Stabilize that block alone, choosing uniformly among its active sites at each step, with private independent choices in each block. Deliver jumps inside the block immediately. For every jump leaving the block append an arrival to the queue and record the oriented edge used, in order.
3. Repeat until the queue is empty. A call consists of one insertion and the ensuing local stabilization.

Every finite prefix of topplings in this experiment is legal in the ordinary immediate-delivery system with the same stacks. In fact at each site its immediate-delivery state is the queued system's state with all pending arrivals there added. Processing a message keeps this identity, and the local commutations above preserve it during topplings. In particular an active site stays active when pending arrivals are added. The complete ordinary counts bound the number of topplings. The number of messages is at most $n$ plus that bound, so the experiment terminates and its final state agrees with ordinary stabilization. No bound on the expected duration is needed.

## 3. What remains random after recording all traffic between blocks?

Let $\mathcal T$ record the initial arrangement, the input vertex of each call and its ordered list of external jumps. It does not include the internal jumps, number of topplings, clocks or local site choices. The final particle count of each block is determined by conservation. Conditional on this record the final states of different blocks are independent.

To justify this conditioning, fix an initial arrangement and a possible finite record of positive probability. Replay the specified calls separately in each block with its own stacks and site-choice coins. Require each block to return the specified external lists on its specified sequence of inputs, carrying its local state between calls. These are events on disjoint independent random inputs. Their intersection is exactly the prescribed global event. Indeed the queue starts as specified and its entire evolution is forced by the returned lists, including when it becomes empty. Conversely any occurrence of the record passes all local replays. This proves the product assertion even though the number and order of calls were originally random. There are only countably many finite records.

Consider an edge block with final count one. It has a last call, since it started empty. If there were $j$ sleepers just before this call, with $j\in\{0,1,2\}$, then its prescribed list has exactly $j$ external jumps. For **either** chosen terminal endpoint we can produce the list and leave the sole sleeper at that endpoint as follows.

* The new arrival wakes any sleeper at its site. If the opposite endpoint still has a sleeper, make one internal jump to it. Now all $j+1$ particles are active.
* For each of the $j$ prescribed emissions, move an active to the required origin by one internal jump if necessary, then make the specified outward jump. Until the last emission there are at least two particles in the block just before each emission. No sleep is requested.
* Move the remaining active to the chosen endpoint if necessary, then sleep.

This requires at most $1+2j+1+1\le7$ topplings. The selected active site has probability at least $1/2$ at each step and each required instruction has probability at least $\min(a,b)$. Conditional on any past up to the start of the last call, the unused local random inputs are fresh. The joint probability of the prescribed list **and** the chosen side is at least $c$. This estimate is made in the local replay, before conditioning on the last response. Dividing by the probability of the prescribed list, at most one, preserves the lower bound. Averaging over possible earlier local histories preserves it too. There is no further call to this block in the record. Hence for either endpoint $x$ of such a block,
$$
c\le \Pr(\xi_x=1\mid\mathcal T)\le1-c . \tag{3}
$$
A record could bias the terminal side. Equality of the two probabilities is unnecessary.

## 4. The matching estimate and the cube alternative

For any matching $\mathcal M$ and any real function $f$ on the torus,
$$
\operatorname{Var}\!\left(\sum_x f(x)\xi_x\right)
\ \ge\ \kappa\sum_{\{x,y\}\in\mathcal M}
 (f(x)-f(y))^2\,\Pr(\xi_x\ne\xi_y). \tag{4}
$$
Indeed conditional variances add over the blocks. Blocks of count zero or two and all singletons have fixed output. A mixed pair contributes $p(1-p)(f(x)-f(y))^2$ with $p$ satisfying (3). Being mixed is known from the record. Now average and use total variance. This part holds for arbitrary initial placements independent of the stacks, even deterministic placements.

For the two invariant-under-symmetries laws in Section 1 let $D$ be the common probability of disagreement on a nearest-neighbor edge. Use $f=\mathbf1_{B_{m,r}}$ and match the vertices of its face at first coordinate zero with those immediately outside at coordinate $L-1$. They are disjoint pairs and give
$$
V(B_{m,r})\ge\kappa r^{d-1}D. \tag{5}
$$
No estimate from below on $D$ is assumed. For any sites $x,y$, both marginal means are $\rho$ by symmetry and conservation. Their covariance is $\rho(1-\rho)-\Pr(\xi_x\ne\xi_y)/2$. Any two sites of $Q_m$ can be joined by a path of length at most $d(m-1)$, and disagreement requires at least one disagreeing edge on that path. Summing over ordered pairs gives
$$
V(Q_m)/m^{2d}\ge\rho(1-\rho)-d m D/2. \tag{6}
$$
Combining (5) and (6) proves (1).

## 5. Strength and scope

**No universal decay rate in the volume alone.** Suppose $V(U)\le |U|g(|U|)$ for all growing rectangles in the stated regime, where $g(v)\ge0$ tends to zero, however slowly. For each increasing $m$, choose $r\ge m^2$ so large that $g(mr^{d-1})<m^{-3}$, possible for $d\ge2$. Take $L=r^2$. The left side of (1) is at most
$$
g(m^d)/m^d + \frac{d m^2}{2\kappa}g(mr^{d-1})\ \longrightarrow\ 0 .
$$
This contradicts (1). It still allows decay controlled by the shortest side. In particular the conclusion does not imply that the relative variance fails to tend to zero along some growing family.

**If large cubes have concentrating density.** Suppose $V(Q_m)=o(m^{2d})$ along every sequence with $m\to\infty$ and $m=o(L)$. Then $\liminf_{L\to\infty}D>0$. Otherwise take a subsequence with $D\to0$ and choose $m=\lfloor\min(\sqrt L,D^{-1/2})\rfloor$ (use $\sqrt L$ for $D=0$). This contradicts (6). Thus under this weak cube hypothesis the lower bound (5) is of face order for every rectangle. In particular a uniform power saving for cubes with exponent $\varepsilon>0$ would require $\varepsilon\le1/d$. We make no claim that any such exponent for cubes is attained.

The contradiction above answers the high-density uniform-rectangle question on the card and also applies to the corresponding high-density assertion for the free chain. It does not settle the low-density assertions, the one-dimensional question, or a formulation confined to shapes of fixed aspect ratio. Neither part uses a prediction about the value of the critical density.
