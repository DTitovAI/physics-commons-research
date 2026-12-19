# The square has a component of relative size tending to one

Let $0<\nu<q=d-1$ be the limiting filling. The square has open boundaries. We use only moves inside $3\times3$, including a smaller support inside such a square, so all $k\ge3$ work for $L\ge k$. This argument allows arbitrary fixed interior densities and sequences of centered sectors, including dipole offsets $o(L^3)$ from the center.

## 1. Real feasibility with an integer reserve

Begin with a square $B$ of large fixed side $b$ divisible by four. Use nested rectangles $R_0=B,\ldots,R_J=[0,L-1]^2$, adjoining a column and a row alternately, taking the positive side of the relevant axis while possible, then the negative side. Put $n=b+j/2$ at level $j$. Let the reference array $a$ equal $1/2$ on $B$ and $\nu$ elsewhere. For a large fixed $A$ set
$$
 \delta_j=1/b+A/n,\qquad
 K_j=\{T_{R_j}(a+y): |y_i|\le \delta_j\}.
$$
Here $T$ denotes charge and the two first moments, viewed as a functional on affine tests as in [seed.md](seed.md). Use the norm $\|F\|_R=\sup_{\max_R|p|\le1}|F(p)|$. Choose $H=200(q+1)$, then $A$ sufficiently large depending on $H,q$, then $b$ sufficiently large depending also on $\nu$. All the defining real occupations lie in $[0,q]$. Call a total safe if in $K_j$, and buffered if its entire norm ball of radius $H$ is safe.

There is an absolute $c>0$ such that $\sum_{R_j}|p|\ge c n^2\max_{R_j}|p|$ by a corner square and the two affine slope bounds. Hence the symmetric image of the cube $|y_i|\le u$ contains the full norm ball of radius $cu n^2$, by support functions. In particular the increase in tolerance from $\delta_j$ to $\delta_{j-1}$ on the smaller rectangle absorbs a ball of radius at least $c' A$ with $c'>0$ independent of the level, since $n$ decreases by $1/2$.

Given an integer safe total, take a witnessing real array. Round the new layer only. Keep its three sums initially by passing to an extreme point of the box $[0,q]$ subject to those sums. At most three entries are nonintegral, by linear dependence. Round them arbitrarily to adjacent integers. We can also prescribe any three entries of that layer in $\{0,\ldots,q\}$ by overriding them. Each changed unit has norm at most two on $R_{j-1}$ by affine extrapolation through one row or column. Thus subtracting this integer layer leaves the old real inner total with an error of norm at most $12q$. Choose $c'A>12q+H+10$. The new inner total is buffered with an extra margin of at least 10.

At level zero every safe integer triple is covered by [the seed lemma](seed.md) with $D=A+1$, since $\delta_0 b^2=(A+1)b$. A history at level $j$ means an integer configuration with the given safe total, all strictly smaller prefix totals buffered, and its restriction to the seed in the distinguished component for its seed triple. Such histories always exist by descending rounding. At level zero require just membership in that component.

## 2. Connectivity of all histories at the same total

Use induction in $j$. The seed is settled. Take two histories of a common safe total at level $j>0$. Pass between their outermost layers by unit changes, always monotonically at each site. Order the changes so that all residual triples on $R_{j-1}$ are safe. In fact each unit has norm at most two on that rectangle. By the ordering fact in [seed.md, Section 4](seed.md) the deviation from the straight segment between the two buffered residuals is at most $2\cdot2\cdot7=28$. The segment is buffered by convexity. The intermediate residuals need only be safe.

For a unit increment on the new layer at transverse coordinate $t$, take a neighbor $s$ along that layer. On the nearest inner layer subtract one at $t$ and at $s$, on the next inner layer add one at $s$. This is a conserving move inside $3\times2$. Reverse all signs for a decrement. If $t$ is in the transverse span of the seed, take $s$ within the same transverse tile of the seed. Otherwise take a neighbor outside that span if possible. Any nonempty part on the seed is then a single boundary-tile edit from Section 3 of the seed lemma. Indeed the nearest inner layer, if in the seed, is on its edge. If only the next inner layer is in the seed, just a single boundary site is affected.

We need **simultaneously** an inner history before and an inner history after this move. Start from the safe residual before the edit. In descending rounding prescribe on the three affected inner sites outside $B$ whichever bits enable the edit (one for removal, zero for addition). At every strictly smaller prefix the pre-edit total is buffered with extra margin 10. Its change has norm at most three on that prefix, since only changes inside the prefix count. Thus all needed post-edit smaller totals are buffered as well. The two top inner totals are safe by the ordering. At the seed use the boundary lemma to choose a representative with the required pre-edit triple and corresponding post-edit membership, or use an arbitrary distinguished configuration for an empty restriction. This constructs the two histories. The same reasoning when the inner rectangle itself is $B$ uses just safety of both triples.

The induction hypothesis now allows reconfiguration at fixed outer layer to the pre-edit inner history, then application of the joint edit. Repeat and finish with one inner reconfiguration to the specified terminal history. No restriction to histories is imposed on the connecting paths. This proves the induction.

## 3. Prevalence in the exact sector

The final total is safe for all large $L$ since the prescribed deviations from the reference, in the affine norm, are $o(L^2)+O(b^2)$ and $b$ is fixed. Use the tilted product law of [probability.md](probability.md) conditioned on this total. The means converge uniformly to $\nu$.

For $n$ sufficiently large depending only on fixed parameters, failing the buffered condition at level $j$ has unconditioned probability at most
$$
 C\exp(-c_2 n^2/b^2).
$$
Indeed a ball of radius $c(n^2/b+A n)$ is available around the reference total. The mean displacement is bounded by $O(b^2)+o(1)n^2$ uniformly. Test the fluctuations on $1$ and on the two coordinates each affinely normalized to $[-1,1]$ on $R_j$. The coefficients of any normalized affine test in this basis are bounded by one by averaging at corners. Apply bounded-variable concentration to each sum. For $n\le L/2$ the complement contains a subcube of side comparable to $L$, so the conditional bound has just another constant factor. For $n>L/2$ a factor $C L^5$ suffices by the counting lemma. Summing shows that the conditional probability of any failure for $n>R$ has limsup at most $\epsilon_R\to0$, uniformly in seed placement.

There is a positive probability $p$ **independent of the cutoff $R$** of a distinguished seed and all required buffers through $R$ in the infinite iid model of mean $\nu$, growing in both positive coordinate directions. Here is a construction. Fix each tile at a member of its selected zero label (zero relative charge and both residuals zero). The seed triple is exactly the reference. Fix successive layers through some large $n_0$ by rounding constant filling $\nu$ on each as in Section 1 without overrides. Each layer contributes at most $3q$ error in the norm of that layer's containing rectangle, and also on any larger rectangle by restriction of its affine tests. Thus the accumulated error through $n$ is at most $6qn$, comfortably inside the available radius with margin $H$ by enlarging $A$ initially. This finite event has positive probability. For larger $n$, the fixed error remains at most $6qn_0$ and the remaining sites are independent with the prescribed reference means. The same concentration and a union bound make the probability of any subsequent failure less than $1/2$ by choosing $n_0$ large. This proves the uniform positive lower bound.

Finally fix $K$ seeds with disjoint growth rectangles through $R$, located away from the positive edges for large $L$. The local good events through $R$ have the independent iid limit, with probabilities at least $p$, by the fixed-pattern lemma. For $R$ large enough that $2\epsilon_R<p^2$, every pair of full history events intersects with positive conditional probability for all sufficiently large $L$. Consequently the components containing them coincide by Section 2. The limiting lower bound for the fraction in this one component is
$$
 1-(1-p)^K-K\epsilon_R .
$$
First choose $K$ large, then $R$ large, then $L$. This proves $D_{\max}/D\to1$. The small positive probability of a seed is sufficient. No finite-size rate uniform as $\nu$ approaches an endpoint is claimed.
