# A finite certificate for a Gaussian spin-glass bond and uniqueness on widening strips

Denis Titov (Independent researcher), 11 December 2026. Partial geometric result for Problem 61.

## Statement and scope

Give every edge of a locally finite connected graph an independent standard normal coupling. There is no external field. A ground state is a configuration of spins in $\{-1,1\}$ whose energy cannot be reduced by changing finitely many spins. Energy differences only involve edges incident to the finite set. The graph of interest here has columns $(i,j)$, $i\in\mathbb Z$, $1\le j\le w_i$, with all nearest-neighbor edges joining vertices of the graph, and free upper and lower boundaries. Widths are deterministic positive integers and may be unbounded in both directions.

Let $h_i=\min(w_i,w_{i+1})$, $c=\sqrt{2/\pi}$. If for every rational $s>0$ the series

$$
\sum_{i\to+\infty}\frac{(cs)^{h_i}}{h_i!},\qquad
\sum_{i\to-\infty}\frac{(cs)^{h_i}}{h_i!}
$$

both diverge, almost surely there is exactly one pair of spin-flipped ground states. Every bond product then has a finite certificate valid for all exterior configurations, including exteriors chosen after seeing the disorder. In particular the conclusion holds if, for all sufficiently large $|i|$,

$$
w_i\le\frac{\log |i|}{\log\log |i|}+O(1).
$$

The series precisely characterizes the availability of arbitrarily weak *straight* cuts on each end. There is a quantitative finite-volume bound, and the second-order threshold for arbitrarily weak paths crossing a prescribed height is sharp even when they may bend. On the full square lattice both boundary-budget tests below almost surely fail on all sufficiently large blocks of any exhaustion. The full-plane ground-state question remains open.

## A bond test with arbitrary exterior spins

For a finite induced block $B$ containing both endpoints of $e=\{u,v\}$, drop $e$ from the internal Hamiltonian and let $a_+,a_-$ be the minima under $\sigma_u\sigma_v=+1,-1$, respectively. Put $K=(a_+-a_-)/2$ and $S=\sum_{f\in\partial_E B}|J_f|$, summing edges with exactly one endpoint in $B$. The two minima after reinstating $e$ are $a_+-J_e$ and $a_-+J_e$. Their difference in absolute value is $2|J_e-K|$.

If $2|J_e-K|>S$, every ground state has the sign of $J_e-K$ on $e$. Fix the exterior. A minimizer of the favored internal sector and its global reversal have the same internal energy and opposite boundary energies. One of them has boundary energy at most zero. Any configuration of the disfavored sector has boundary energy at least $-S$. A finite replacement therefore strictly improves that configuration.

The factor cannot be improved uniformly from $S$ alone. Take a block consisting of two spins joined by a positive coupling $J$. Couple the two ends separately, with strength $J$ each, to fixed opposite exterior spins. The two orientations tie at $2|J-K|=S=2J$. With slightly weaker internal coupling the disfavored orientation wins. This is sharpness for determination uniformly over fixed exteriors.

A computable refinement uses the boundary vertex weights $w_u=\sum_{f\in\partial_E B:f\ni u}|J_f|$. Let $P_B$ be the largest, over bipartitions of these vertices, of the smaller of the two weight sums. The test $|J_e-K|>P_B$ suffices and $P_B\le S/2$. Compare any disfavored configuration with a favored internal minimizer and its reversal. Their respective boundary disagreement sets partition the boundary vertices. Choosing the cheaper of these two replacements raises boundary energy by at most $2P_B$. In particular a single attachment vertex costs nothing in this test.

The block may be random provided it is selected without using $J_e$. Conditional on the other couplings, $K,S$ are then fixed. Across any interval of length $S$ a standard normal has probability at most $c S/2$. The bound also applies to a search over exterior cuts followed by the certificate test, because that search uses other couplings only.

## Weak cuts on both ends

Write $U_i$ for the sum of the $h_i$ absolute horizontal couplings between columns $i,i+1$. Different cuts use disjoint independent edge sets. For $h$ standard half-normals and $s>0$, integration over the positive simplex $\sum x_j\le s$ gives

$$
e^{-s^2/2}\frac{(cs)^h}{h!}
\le {\mathbb P}(U_i\le s)
\le \frac{(cs)^h}{h!},\qquad h=h_i .
$$

Indeed $0\le\sum x_j^2\le s^2$ throughout the simplex, whose volume is $s^h/h!$. Both Borel–Cantelli lemmas now give the claimed series test for cuts on an end. The countable intersection over positive rational $s$ suffices.

Fix a bond $e$. On each side search outwards past its endpoints for the first cut of strength at most $1/n$. Take $B_n$ between these cuts. Almost surely these are finite blocks, selected independently of $J_e$, and their boundary budgets are at most $2/n$. The probability of never obtaining a certificate is at most the probability of failure for $B_n$, hence at most $c/n$ for every $n$. This proves almost-sure certification for the fixed bond. Take the intersection over the countable set of bonds. Existence of a ground state follows by taking a diagonal subsequence of free finite-volume minimizers along an exhaustion. Any proposed finite improvement would persist in the minimizers once its supporting vertices and their neighbors stabilize. Equality of all bond products on a connected graph forces equality of the spin configurations up to global reversal.

There is an explicit finite test. Use $L$ consecutive cuts on each side away from $e$, all of height at most $W$. Select the weakest on each side. Adding independent half-normals gives stochastic domination by a sum of $W$. Independence over candidate cuts and the normal density bound give

$$
\mathbb P(\text{test fails})\ \le\
cs+2\exp\!\left(-L e^{-s^2/2}(cs)^W/W!\right).
$$

If the candidate cuts are at distances $L$ through $2L$ from a fixed bond and the width bound in the statement holds, set $t=\log L$, $u=\log t$ and $s=u^{-1/2}$. Then $W\le t/u+O(1)$ and $\log W\le u-\log u+O(u/t)$. Using $\log W!\le W\log W$ gives

$$
\log\!\left(L(cs)^W/W!\right)
\ \ge\ \frac{t}{u}\left(\tfrac12\log u+O(1)\right)\longrightarrow+\infty .
$$

Thus the failure probability tends to zero on these finite windows. This also proves the widening-strip uniqueness assertion directly. A successful block and its incident bonds are sufficient to check its conclusion using finite data.

## How far can weak crossings be pushed?

The following edge-weight statement quantifies the reach of the argument. Take an upper square half-lattice with independent half-normal edge lengths. For base vertex $(i,0)$ let $T_i$ be the infimum of the weight of any finite path to level $h_i$, with horizontal detours and downward steps allowed inside the half-lattice. A straight path uses $h_i$ edges and such paths for distinct $i$ are disjoint. For arbitrary heights and fixed $s>0$,

$$
e^{-s^2/2}\frac{(cs)^{h_i}}{h_i!}
\ \le\ \mathbb P(T_i\le s)
\ \le\ e^{4cs}\frac{(cs)^{h_i}}{h_i!}.
$$

For the upper bound erase loops, so every edge counted on a path is distinct. A path of length $h+k$ to level $h$ has at least $h$ upward steps. Mark $h$ of them, for example the first $h$. At most $\binom{h+k}{k}4^k$ step sequences are possible. For each simple path the simplex upper bound applies with $h+k$ edges. Summing over $k\ge0$ gives the exponential factor. For an infimum, first apply the estimate to paths of cost less than $s+\epsilon$, then let $\epsilon$ decrease to zero. The lower bound uses the straight path. This gives the same convergence/divergence criterion for infinitely many cheap crossings, using independence only for the straight paths in the divergence direction. This path statement compares base-to-level crossings in the half-lattice. It does not require an identification with every possible curved cut of a nonflat roof.

For large positive $i$ write $t=\log i$, $u=\log t$, and set

$$
h_i=\left\lfloor\frac{t}{u-\log u+b}\right\rfloor+O(1)
$$

with fixed real $b$ and bounded deterministic rounding errors. Almost surely

$$
\liminf_{i\to\infty} T_i
=\liminf_{i\to\infty} U_i
=\frac{e^{-b-1}}{c},
$$

where $U_i$ denotes the straight path cost in that half-lattice. To see this, $\log h_i=u-\log u+o(1)$ and $t/h_i=u-\log u+b+o(1)$. Stirling's formula gives

$$
\log((cs)^{h_i}/h_i!)=-t+h_i\,[\,b+1+\log(cs)+o(1)\,].
$$

For $s<e^{-b-1}/c$ the upper probability bound is eventually at most $i^{-1}\exp[-\eta\log i/\log\log i]$ for some $\eta>0$. Summing on dyadic intervals proves summability. For $s>e^{-b-1}/c$ the lower probability for the independent straight paths is eventually at least $1/i$. The stated equality follows by using rational $s$ on either side. At the coarser scale $h_i\sim a\log i/\log\log i$, the small-ball log probability is $-(a+o(1))\log i$, which yields liminf zero for $0<a<1$ and infinity for $a>1$. At $a=1$ the second-order width matters. These thresholds concern weak cuts or crossing weights. They do not imply multiple ground states at greater widths.

## An obstruction on the whole square lattice

Fix a bond near the origin and take arbitrary finite blocks containing larger and larger centered squares. For each $0<\alpha<1/(3ec)$, almost surely every sufficiently long simple dual circuit enclosing the origin has total absolute coupling greater than $\alpha m$, where $m$ is its length and $e$ in this constant denotes Euler's number. Indeed all its vertices are within distance $O(m)$ of the origin. There are at most $C m^2 3^m$ candidate circuits, by choosing a starting vertex and a non-backtracking path. The simplex upper bound and $m!\ge (m/e)^m$ bound the probability for a fixed circuit by $(ec\alpha)^m$. Sum the product over $m$ and apply Borel–Cantelli. The same union-bound argument using the Gaussian tail shows that the largest edge weight within distance $O(m)$ is $o(m)$ almost surely.

The dual edges crossing a finite block boundary form a finite even graph: the four membership changes around each primal face have even parity. Decompose it into simple edge-disjoint cycles. A fixed primal horizontal ray from the origin to infinity crosses the boundary an odd number of times. At least one cycle encloses the origin. All boundary edges lie outside the interior of the centered square in the block, so the length $m$ of such a cycle tends to infinity uniformly as that square grows.

Its total weight is at least $\alpha m$ eventually. Group those edges by their endpoint inside the block; each group has at most four edges, so the largest group weight $M$ is $o(m)$. For any list of nonnegative weights of total $S'$ and maximum $M$, placing successive weights on the lighter of two piles gives final imbalance at most $M$. Hence their optimal smaller pile is at least $(S'-M)/2$. The partition budget $P_B$ for the full boundary dominates the budget of this cycle by componentwise monotonicity. Thus $P_B\to\infty$ for every such exhaustion on one probability-one event, including blocks chosen after observing the disorder. Of course $S/2\ge P_B$.

In contrast, $|K|$ stays bounded. Flipping just $u$ in a free constrained minimizer of the Hamiltonian without the marked edge switches sectors at cost at most twice the sum of the other absolute couplings incident to $u$. Comparing in both directions gives $|K|\le\sum_{f\ni u,\ f\ne e}|J_f|$ in every block containing the bond. Therefore even the smaller partition budget eventually exceeds $|J_e-K|$. This excludes an exhaustion-based proof with these specific worst-case absolute boundary budgets. Some bonds can still have a successful small certificate. Cancellations among boundary energies or a different proof could give more information on the plane.

## Relation to previous results

Arguin, Damron, Newman and Stein studied states arising from a half-plane limiting construction. Arguin and Damron studied critical values for bonds and the number of ground states. The finite-block comparison uses the familiar constrained-energy idea. Here the random weak cuts give simultaneous determination for all boundaries on a different, widening graph. [Half-plane paper](https://arxiv.org/abs/0911.4201) · [Critical values and ground states](https://www.numdam.org/articles/10.1214/12-AIHP499/)

Dario, Harel and Peled give quantitative spatial-average results in low-dimensional disordered systems. Newman and Stein analyze ground states selected by periodic-boundary metastates. The written results above do not extend either full-plane result to arbitrary boundary conditions on the full plane. [Dario, Harel and Peled](https://doi.org/10.1007/s00220-024-05081-9) · [Newman and Stein](https://arxiv.org/abs/2510.27507) · [Official question](https://openrsi.foundation/openrsi-physics/#task-frontier-spinglass-ground-states)

First-passage estimates and positivity of passage speeds are classical. The plane argument uses an elementary path count to apply that obstruction simultaneously to the two absolute boundary budgets. The critical-width result uses fixed-budget small deviations and independence of straight crossings; the lower bound for curved paths does not assume their independence. [Auffinger, Damron and Hanson](https://arxiv.org/abs/1511.03262)
