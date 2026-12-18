# A moving-site theorem and a single-site response formula for wired activated random walk

Denis Titov · Independent researcher · PC-10347

**Answer under the stated hypotheses: yes.** The implication for the density takes only a moving-origin argument. It needs no abelian estimates. Section 2 shows why the particular wired model allows a stronger uniform conclusion even for very irregular domains. Sections 3–5 give independent finite-volume results, including a return bound and an exact single-site perturbation formula. None of the latter requires any thermodynamic limit.

## 1. From a fixed origin to all bulk sites

Write $\xi(x)=1$ for a sleeper and zero for an empty site. Write $\mu_V$ for the stationary law in a nonempty finite $V\subset\mathbb Z^d$, and $\partial V$ for its inner vertex boundary. Take $B_r=[-r,r]^d\cap\mathbb Z^d$. All window laws below are viewed in coordinates relative to the indicated site. Translating the region translates the law, by translation covariance of the dynamics and uniqueness of its stationary distribution.

Suppose along **every nested van Hove exhaustion** the origin occupancy tends to the same $a$. In fact it suffices that a limit exists along each such exhaustion. One can interlace subsequences of any two of them, taking successive sets large enough to contain the preceding finite set, so the limits must agree.

For any sequence of finite sets $V_n$ with $|\partial V_n|/|V_n|\to0$ and any $x_n$ with $x_n+B_{r_n}\subset V_n$ for $r_n\to\infty$,
$$
\mathbb E_{\mu_{V_n}}\xi(x_n)\longrightarrow a. \tag{1}
$$
Otherwise keep a subsequence with discrepancy at least some $\delta>0$. The translated sets $V_n-x_n$ still have vanishing boundary fraction. From this subsequence select a further one recursively. Make the next centered cube contain the entire previous translated set and $B_j$ at step $j$. This is possible because $r_n\to\infty$. The chosen translated sets are now a nested van Hove exhaustion, contradicting the origin hypothesis. The same proof applies to any fixed finite window with convergence in total variation, since its state space is finite.

For fixed $r$ the proportion of sites with $x+B_r\not\subset V$ is at most $(2r+1)^d|\partial V|/|V|$. Follow a coordinate path in $x+B_r$ to the first exit. Its preceding boundary site is within that cube. Choose integer $r_n$ diverging slowly enough that this fraction tends to zero. Equation (1) gives uniform convergence over the remaining sites by choosing a worst site in each set. Therefore
$$
\mathbb E_{\mu_{V_n}}\frac1{|V_n|}\sum_{x\in V_n}\xi(x)\ \longrightarrow\ a .
$$
The assumed convergence in probability of this fraction to $\zeta_s$ in an exhaustion implies convergence of its mean by boundedness. Thus
$$
\boxed{\pi\{\xi(0)=1\}=a=\zeta_s(d,\lambda)} .
$$
One convergent sequence of means with negligible boundary already suffices for identification. No exchange of a pointwise limit with a growing sum was used. This proves the precise implication in the card for every $d\ge1$ and $\lambda>0$. It does not establish the two existence assumptions in the card or identify $\zeta_s$ with a fixation threshold.

## 2. Removing the shape restriction from the local conclusion

For separated components the stationary law is the product of the individual stationary laws. A step chooses the component proportionally to its size and updates only that component with a uniform insertion there. This preserves the product, so uniqueness gives the assertion.

Fix a finite window $W$. Under the card's window hypothesis let
$$
e_W(r)=\sup_{B_r\subset D,\ D\ {\rm finite}}
\|\mu_D|_W-\pi|_W\|_{\rm TV},\qquad W\subset B_r .
$$
Then $e_W(r)\to0$ **without a restriction on the boundary fraction of $D$**. Otherwise take bad domains with centered radii tending to infinity. Choose a subsequence so each next bad domain contains the entire previous *padded* set and $B_j$. At stage $j$ pad the chosen finite domain with a distant lattice cube with no edge to it. Choose this cube so large that its own boundary fraction and the ratio of the unpadded size to its volume are each below $1/j$. The resulting nested exhaustion has boundary fraction at most $2/j$. Its window law has not changed, a contradiction.

In particular $\pi$ is translation invariant, by applying the window statement at any fixed translate and then comparing with the same coordinates in a centered exhaustion. For any deterministic nonnegative weights $b_x$ summing to one on a finite $V$, the law of the window seen from an independently sampled site of that law differs from $\pi|_W$ by at most
$$
e_W(r)+\sum_{x:x+B_r\not\subset V} b_x . \tag{2}
$$
Use a fixed convention for a missing coordinate. For uniform weights the second term has the boundary estimate from Section 1. Taking $W=\{0\}$ gives the density conclusion using only the corresponding scalar hypothesis. The result concerns laws, without asserting concentration of arbitrary empirical window frequencies.

The hypothesis on all exhaustions matters to this argument. As an abstract comparison, deterministically mark just a central cube of half the side length inside each large centered cube. The origin limit is one and the mean tends to $2^{-d}$. One can assign the same rule to translates. This example is not ARW. It shows why a limit along centered cubes alone cannot justify the averaging step without more input.

## 3. The last active site in a finite domain

For the remainder take a fixed wired domain. The sleep rate at $x$ may be changed to $\theta\ge0$ independently of the rates at the other sites.

We recall the finite abelian argument to specify exactly what randomness is used. At each site put independent instructions, sleep with probability $\lambda_z/(1+\lambda_z)$ and otherwise jump to a uniformly random nearest neighbor. A jump out is lost. A legal toppling reads the next instruction at an active site. A sleep when at least two particles are present is ignored. This also works when a rate is zero. With several active sites the physical process is recovered by choosing sites proportionally to the number active times $1+\lambda_z$, allowing null sleep attempts. Other legal orders give the same stable output for given stacks.

Indeed arrivals can be moved left past any legal departure or sleep at the receiving site. Moving an arrival before a successful sleep leaves two active particles, the same result as waking the sleeper immediately afterwards. The analogous jump identity is ordinary counting. At fixed toppling counts the number of incoming jumps is fixed, so the resulting state is unique. Also, if a legal sequence were first to exceed a complete legal stabilization at some site, there would be equal local counts and weakly fewer incoming jumps there just before that step. With equal local instructions the extra arrivals can be placed last, so that site cannot be active when it is stable in the complete sequence. This proves the least-action comparison and order independence. A finite absorbing path exists from every state by routing active particles to the sink without sleep and including any woken particles. Finiteness at bounded initial mass gives almost sure stabilization. The comparison therefore applies to arbitrary legal schedules. Fresh unread instructions retain their product law after adaptive exploration of finite prefixes.

Use the exact sampler of Levine and Liang. Start with one active particle at each site. To see directly that this gives a stationary law even with different rates, consider inserting an extra active particle. One can route this surplus first until it exits, since one active remains at every site and attempted sleeps of the surplus are ineffective. The unread stacks are fresh. Alternatively one can stabilize the baseline particles first and then insert the extra particle, by the arrival identity. The laws must agree. Uniform drive gives uniqueness, also at $\theta=0$. Indeed from any stable state there is a positive-probability route to the empty state by using insertions at occupied sites and finitely many jumps without sleep to the sink. Thus there is only one recurrent class.

Start the sampler with sleep disabled at $x$. While $x$ has one active particle, keep it there if any other site is active. At two or more there, release surplus by jumps. With zero at $x$ process the other active sites as usual. A **trial** is the instant there is just one active particle anywhere and it is at $x$. Record it before making the forced jump in this disabled run. Continue until stabilization. Let $K$ count these instants. Then $1\le K<\infty$ almost surely, since the initial particle at $x$ is retained until the first trial, and termination holds as above.

Write $b_\theta=1/(1+\theta)$. In a run with local rate $\theta$, thin this same path by independent coins at the trials, taking the jump with probability $b_\theta$ and sleeping otherwise. At $x$ with at least two particles one can skip ineffective sleeps, leaving a uniform jump. At a successful sleep trial the *entire* system is already stable after the sleep. With no successful coin the disabled run ends with $x$ empty. In particular
$$
\boxed{\mu_{V,\theta}\{\xi(x)=1\}=1-\mathbb E[b_\theta^K].} \tag{3}
$$
Here the distribution of $K$ is independent of $\theta$. The rate at every other site stays fixed. The result is strictly increasing and strictly concave for $\theta>0$. More generally the $j$th derivative for $j\ge1$ has sign $(-1)^{j+1}$ by differentiating the geometric powers, uniformly summable against any probability law of $K$ on compact positive rate intervals.

## 4. All tails of the stationary particle count

Let $M_i$ be the number of particles, active or sleeping, at trial $i$, and $M_*$ the count at the end of the disabled path. These quantities are nonincreasing along that path. Write $K_m$ for the number of trials with $M_i\ge m$. For the total stationary sleeper count $N$,
$$
\mu_{V,\theta}\{N\ge m\}
=1-\mathbb E[{\bf1}_{M_*<m}\, b_\theta^{K_m}] . \tag{4}
$$
Indeed, if $M_*\ge m$ all possible stops suffice. Otherwise exactly the first $K_m$ trials offer success for this event. This proves stochastic increase of the count in each site rate separately, with the same weak alternating derivative signs for each tail. Equivalently, using common uniform coins in the trials gives an ordered coupling of counts for different rates at one site. This does not assert ordering of the individual occupations at other sites. No uniform derivative bound at zero is needed.

## 5. A lower bound from returns and an extra active particle

Now set every rate equal to $\lambda>0$ and write $a_0=\lambda/(1+\lambda)$, $b=1-a_0$. For $y\ne x$ let $h_y$ be the probability of reaching $x$ before sleep or exit for a single walker, with sleep probability $a_0$ before each step. Set $h_x=1$ and $h_y=0$ outside $V$. Thus
$$
h_y=b\sum_{z\sim y}h_z/(2d)\quad(y\in V\setminus\{x\}).
$$
Put
$$
F=\frac b{2d}\sum_{y\sim x}h_y,\qquad
D=\frac{a_0}{2d}\sum_{y\sim x}h_y(1-h_y).
$$
We claim the unconditional estimate
$$
\mu_V\{\xi(x)=1\}\ \ge\ \frac{a_0}{1-F}(1+D). \tag{5}
$$
The factor without $D$ is the probability that a lone particle from $x$ falls asleep at $x$ before exiting. The correction is strictly positive when $x$ has any neighbor in $V$.

First, at the initial trial, each $y\ne x$ in $V$ is occupied with probability at least $a_0$. To prove this, retain one active at $x$ until the trial. This restricted stabilization has a unique endpoint for fixed stacks. Equivalently subtract the reserved particle at $x$ and route each arriving surplus there immediately with no sleep, applying the same least-action argument. To test a particular $y$, initially also retain one active at $y$, routing its surplus, until all sites except these two are stable and both retained sites have exactly one active each. This legal partial execution is finite by comparison with complete stabilization. Then release $y$ first. Its next instruction is sleep with probability $a_0$, which leaves exactly the first trial at $x$ and $y$ occupied. The endpoint uniqueness concerns the stage with just $x$ reserved. Different $y$ may use different schedules to bound their marginals. No independence of the occupations is needed.

At any trial a sleep has probability $a_0$ and wins. On a jump to $y$, follow the incoming particle until it hits $x$, exits or encounters a sleep instruction. Other active particles may be deferred. Even an ineffective sleep ends this particular comparison, so the return probability is at least $h_y$. If $x$ is reached again, reserve one there until another trial. For every trial environment the probability of eventually winning is therefore at least $a_0\sum_{i\ge0}F^i$, by iterating the lower bound for a finite number of returns and taking the limit.

We can improve the first return. When $y$ was occupied, arrival produces two active particles. Reserve one at $y$ and route the other. The first jump is forced after ignoring ineffective sleep attempts. Then compare with the killed walk as before. The return probability of this first route is $h_y/b$. On its failure the reserved particle is still active. Follow it as a second killed walk from $y$ using fresh instructions, even if some other active particles were left by the first route. Its conditional return probability is at least $h_y$. Thus with an occupied neighbor the lower bound improves to
$$
h_y/b+(1-h_y/b)h_y=h_y+h_y(1-h_y)/b .
$$
The extra route is simply a legal ordering of active particles. It creates no particle. Averaging the first jump, including its probability $b$, gives at least $F+D$ for a new trial. Combining the first step with the earlier uniform bound gives $a_0+(F+D)a_0/(1-F)$, as claimed.

For instance, in the bulk of a one-dimensional interval the killed hit probability from either neighbor tends to
$t=(1-\sqrt{1-b^2})/b$. This follows from the bounded solution $t^{|z-x|}$ of the recurrence on the line, with boundary error at distance $r$ bounded by the chance $b^r$ of surviving that many steps (from the neighboring start, use its distance to exit). Thus the bulk liminf is at least
$$
\sqrt{\frac{\lambda}{\lambda+2}}\left[1+a_0t(1-t)\right].
$$
At $\lambda=1$ this improves the lone-walk value $1/\sqrt3$ to $(1+(2-\sqrt3)(\sqrt3-1)/2)/\sqrt3$. The comparison is specifically with the lone walk. The proof of the equality in Section 1 is independent of this bound.
