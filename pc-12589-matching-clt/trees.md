# Local limit for a price threshold

This lemma supplies the local inputs in [Sections 3 and 4](proof.md). All prices are multiplied by $n$. We first treat a single unconditioned graph. Inserting a specified edge at a bounded price is a separate step.

## 1. The tree input

The PWIT has an independent rate-one Poisson process of child prices at each vertex. On a half-tree the outgoing cavity value has the recursion
$$
 X=\min_i(\xi_i-X_i),\qquad f(x)=\mathbb P(X>x)=1/(1+e^x),       \tag{T1}
$$
where the child values are iid and independent of the prices at this vertex. The law follows by the Poisson void probability $\exp(-\int_{-x}^\infty f(u)\,du)=f(x)$. Independent logistic values at the boundary give consistent laws to arbitrary finite depths.

We use the following PWIT results of [Aldous, Definition 10, Lemma 16, Propositions 17 and 18](https://arxiv.org/abs/math/0010063). Among spatially invariant perfect matchings the unique minimum in expected price at the root is the cavity matching. Its root price has mean $\pi^2/6$. Spatial invariance here means invariance under reversal of a distinguished root edge, in the measure summing over all neighbours. The optimum chooses the neighbour minimizing price minus incoming value. Across an edge of price $x$ this is the rule
$$
 x<X_{\rm left}+X_{\rm right},                               \tag{T2}
$$
where the edge has been cut before computing the two half-tree values. The two sides are independent PWITs in the distinguished-edge measure $dx$ times their two probability laws, by Poisson insertion. The cited finite assignment model is bipartite. We use only the infinite-tree assertions.

The required measurability is the logistic endogeny result of [Bandyopadhyay](https://arxiv.org/abs/math/0401389). Here is a short verification. Given the entire tree of prices draw two conditionally independent copies of the recursive values. Their joint law recurses with the same prices, because the marked child trees are independent and this product decomposition persists on conditioning on their respective prices. Put $J(x)=\mathbb P(X>x,X'>x)$ and $D=f-J$. Then $0\le D\le f(1-f)$ by conditional Jensen. The Poisson formula gives $J=f^2\exp(\int_{-x}^\infty J)$, hence
$$
 D(x)/f(x)=1-\exp(-\int_{-x}^\infty D(y)\,dy).
$$
Bound this by $\int_{-x}^\infty D(y)\,dy$ and integrate against $g(x)=-f'(x)=f(x)(1-f(x))$. Both sides give the same finite number $\int (1-f)D$, since $\int_{-y}^\infty g(x)\,dx=1-f(y)$. The bound is strict wherever the inner integral is positive, forcing $D=0$. Thus the copies agree almost surely. This identifies each value as a measurable function of its own half-tree and the matching as a factor of the unmarked prices.

## 2. Why the finite undirected optimum has this local limit

Explore from a uniform root at any fixed depth and fixed price cutoff $L$. Each newly examined vertex has asymptotically Poisson$(L)$ fresh neighbours with iid uniform $[0,L]$ prices. A bounded number of queries produces a collision or an extra short edge with probability $O(1/n)$. The size of a fixed-depth exploration is tight by the bounded expected number of short simple paths. Truncating the exploration size and then removing that truncation proves convergence. Varying integer cutoffs and depths generates the full rooted tree.

Mark the selected edges by bits. Subsequence compactness follows by diagonal extraction on those same finite explorations with finitely many possible markings for each finite shape. For every bounded continuous local test summed over root edges with prices at most $L$, interchanging endpoints preserves the finite expectation. The short degree has bounded second moment, so reversal passes to the limit. These tests determine the distinguished-edge measures by increasing cutoffs and a monotone class argument. At most one edge is marked at a vertex. By the uniform matched-price tail in [Section 2](proof.md), the root has one almost surely, and then so does every vertex by reversal along bounded-price edges, iterated over the countable levels. The mean matched price converges along this subsequence by uniform integrability.

To prove optimality it remains to obtain an upper bound. On the PWIT let the root propose its optimum neighbour when priced at most $L$, and otherwise abstain. This rule is reciprocal on the retained edges. A deterministic finite-exploration rule can approximate this proposal with error probability $\epsilon$ at the root, still proposing only edges priced at most $L$. Indeed encode the proposal by rank in price order, truncate the short degree, condition on increasing finite explorations, and approximate the resulting finite decision sets by continuity sets of their price coordinates. This is possible by regularity on each finite shape with a continuous price law. Invalid proposals are discarded. Keep only mutual proposals. Loss of a correct proposal from an error at the opposite end has probability at most $\epsilon$ by edge reversal on the canonical matching. Thus the exposed fraction in expectation is at most $\mathbb P(Y_\star>L)+2\epsilon$, where $Y_\star$ is the canonical root price. The expected matched price, zero on exposed roots, is at most $\mathbb E Y_\star+L\epsilon$.

Apply the very same local rule and mutual check on the finite graph. Both bounded expectations converge to the tree values. Complete the partial matching by [Section 1](proof.md), choosing $p>3$. If the exposed fraction is $s$, the additional twice-total-price divided by $n$ is at most $2C_p s\log^2(e/s)$, with value zero at zero. On failure even arbitrary completion costs at most $n$ per vertex. The displayed function of $s$ is bounded and continuous at zero, so its expectation goes to zero in the successive approximation limit by Markov's inequality. First take $n\to\infty$ in the upper bound, then $\epsilon\downarrow0$, then $L\to\infty$. Optimality of the finite solution bounds every subsequential mean at most by $\mathbb E Y_\star$. Proposition 18 therefore identifies the entire marked limit. This argument uses no bipartition or finite bipartite cost identity.

## 3. Passing to a single distinguished edge

For an edge $e$ delete it and inspect its two endpoint neighbourhoods in this deleted graph. For fixed $L$ approximate the event (T2) at a distinguished price $0\le x\le L$ by a local decision $a(x)$ on the two halves and the price, with integrated error less than $\epsilon$ under $dx$ times two independent PWITs. For example approximate each message by a finite-valued function on finite explorations with continuity decision sets and compare the sum to $x$. Ties in this comparison are null under $dx$. Use any fixed default on collisions. Write $a_n(x)$ for this rule in the deleted finite graph and $I_n(x)$ for the actual optimum inclusion with price $x$ reinserted.

The expected sum of absolute decision errors over all short edges of a uniform finite root is precisely
$$
 \frac{n-1}{n}\int_0^L\mathbb E|I_n(x)-a_n(x)|\,dx .
$$
For $n>L$ this follows from exchangeability and the uniform price density. It converges to the corresponding PWIT sum by Section 2, the continuity choice and short-degree uniform integrability. Poisson insertion and (T2) identify that limiting sum with the integrated error above. Consequently
$$
 \limsup_n\mathbb E\left|T_e\wedge L-\int_0^L a_n(x)\,dx\right|
 \le\epsilon.                                                \tag{T3}
$$
Here $T_e\wedge L=\int_0^L I_n(x)\,dx$ by the one-crossing property. The tree analogue of (T3) holds for $(X_{\rm left}+X_{\rm right})_+\wedge L$. Integration avoids any assertion of pointwise convergence of the finite optimizer conditional on a rare price.

## 4. Coupled explorations and disjoint queries

For the two completions at a query of time $t$, ordinary edges independently share a uniform price with probability $t$, otherwise using independent prices. In a coupled pair of half-trees the daughters common to both have Poisson rate $t$ with identical prices and recursively coupled descendants. Each side also has its own rate $1-t$ daughters with independent ordinary descendants. These three Poisson processes are independent. Indeed at cutoff $L$ the expected number per vertex of simultaneous short edges from independent prices is at most $L^2/n$. The shared short edges and the two types of private short edges converge by multinomial thinning. The same finite exploration argument as in Section 2 gives this branching coupling. Opposite endpoints of the deleted query have independent limiting pairs.

For two queries with four distinct endpoints and fixed distinct times, the entire per-edge input vectors are independent over unordered edges outside the two specified edges. Their components may be dependent between the two pairs. To see why this causes no difficulty, explore the **union graph** of all edges short in at least one of the four components, with marks recording the short components and their prices. Suppress the two specified edges, which are deleted for their own query and short with probability at most $2L/n$ in the other pair. The remaining vectors are iid. Each is a random partition into blocks of identical price, determined by reveal time and the use of actual or fresh randomness, followed by independent uniforms on the blocks. The union probability is at most $4L/n$. The probability that two distinct blocks are short is $O_L(n^{-2})$. For any nonempty subset of components the probability that it is the unique short block is $L/n$ times its probability of being a block, up to $O_L(n^{-2})$. Its price conditional on this event is uniform on $[0,L]$. Thus this marked graph has independent limiting trees at the four fixed roots, by the same exploration argument. For example the expected number of paths of any fixed length $j$ between two given roots is bounded by $(4L)^j/n$. Retaining only edges of the relevant components along each path recovers the desired paired explorations. This proves independence between the limiting groups even when actual prices are reused across queries.

The estimates in (T3) apply separately in each completion, whose marginal prices are iid even at fixed query times. Thus the joint vector of truncated thresholds converges by bounded Lipschitz testing and then $\epsilon\downarrow0$. For integrated local decisions one can use the explicit clipped sum of the finite-valued approximations. Finally remove $L$ via (4) in the main proof and logistic tails on the tree. This proves the joint convergence used in (6)–(7), including convergence of the required product moments.
