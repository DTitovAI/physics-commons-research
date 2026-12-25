# A finite comparison for the periodic monomer–dimer limit without moment assumptions

**Claim (PC-1528).** For any $d\ge2$ and any nonatomic probability law $\nu$ on the real line, the joint laws in the question converge along all side lengths. The limiting matching is a measurable, translation-equivariant function of the i.i.d. costs (up to null sets). In particular this holds for the uniform law on $(0,1)$. We give a quantitative finite-volume approximation by free boxes. We do not assert uniqueness among all possible infinite configurations stable against finite changes.

**Context.** [Krishnan and Ray](https://arxiv.org/abs/2406.13089), Theorem 1.1 and §7, prove the periodic statement under distributional assumptions and ask for general nonatomic weights. Their method uses alternating paths, constrained minimizers and weight modifications. [Kang and Liu](https://arxiv.org/abs/2612.23299), Theorems 1–2 and Corollary 1, treat bipartite limits with integrable weights (reverse signs to compare objectives). Their uniqueness results are already directly relevant to the uniform case. In particular the limiting lattice is bipartite even when the approximating tori are odd. We do not claim priority for uniform weights. Our contribution is a finite cut estimate without bipartiteness, a density, or even a first moment. The companion PC-1531 uses the same path calculation for rates. The proof here stands alone.

## The finite comparison

Take a finite simple graph with independent identically distributed real costs on its vertices and edges. A configuration is a matching completed by monomers at every unmatched vertex. The cost counts each selected item once. A nonatomic law rules out ties between distinct configurations, also under any fixed constraints used below, by conditioning on one cost on which their indicators differ.

Let $U$ be a deterministic set of $V$ vertices with at most $dV$ internal edges. Compare the full minimizer $M$ on $U$ to an optimum $N$ with some edges cut. We use either the free induced graph on $U$ (ignore everything outside), or $U$ equal to the whole graph and a deterministic set of deleted edges. Call the edges available in both problems common. In the induced case the cut edges are those leaving $U$. Let $s$ bound the number of vertices in $U$ incident to cut edges, and put $b=s/V$. Count a disagreement at a vertex if its partner, including the monomer option, changes.

**Paths.** Retain only common edges in the symmetric difference of the two dimer sets. Each nonempty component is a simple alternating path or an even cycle. Call a vertex blocked if $M$ uses a cut edge there. Any component avoiding blocked vertices can be exchanged in both optima, including monomers at the ends. One of the two exchanges would strictly improve cost. Thus all components are paths meeting a blocked vertex, necessarily at an end. Isolated blocked vertices can also disagree. The number of paths plus such isolated vertices is at most $s$. If $m$ on a path counts common edges used just by $M$, the path has at most $2m+2$ vertices. Thus the total number of disagreements is at most
$$
  2T+2s,\qquad T=\sum_{\rm paths}m.                                      \tag{1}
$$

**Scores on one path.** Orient each path by a fixed ordering of its endpoints. For $m>0$, discard any initial or final edge used only by $N$ for indexing purposes. Write the remaining segment as
$$
 v_0,w_0,v_1,w_1,\ldots,v_{m-1},w_{m-1}.
$$
Write $a_i=J(v_iw_i)$ for the $M$ costs and $b_i=J(w_i v_{i+1})$ for the intervening $N$ costs. Set
$$
 S_0=0,\qquad S_{i+1}=S_i+a_i-b_i,\qquad H_k=S_k+a_k-J(w_k).
$$
For every $i,k$,
$$
 H_k\le S_i+J(v_i),\qquad
 \max_k H_k-H_i\le D_i:=J(v_i)+J(w_i)-a_i.                               \tag{2}
$$
Indeed for $k\ge i$, on $[v_i,w_k]$ replace the full dimers by the intervening cut-problem dimers and the two endpoint monomers. The old dimer sum minus the new dimer sum is $S_k-S_i+a_k$. For $k<i$, on $[w_k,v_i]$ replace the cut-problem dimers by the intervening full dimers and endpoint monomers. Now the difference is
$\sum_{j=k}^{i-1} b_j-\sum_{j=k+1}^{i-1}a_j=S_k-S_i+a_k$.
Both exchanges start and end with an edge being removed. Thus no outside edge is disturbed in the optimum being tested. This proves (2), including $k=i$.

**Window count.** Fix an integer $K\ge1$ and $\epsilon>0$. At each level $j=1,\dots,K$ use the complete consecutive blocks $[p,p+4c)$ of length $4c=4^j$ aligned at index zero. Discard the last incomplete block. In each complete block test every cut $p+c\le i<p+3c$. Write
$$
 G_i=\max_{i\le k<p+4c} H_k-\max_{p\le k<i}H_k .
$$
Call a test near if $|G_i|\le\epsilon$ and far otherwise. Summed over paths, the total test count is at least
$$
 KT/2-(2/3)4^K s.                                                       \tag{3}
$$
Each level loses less than $4^j/2$ tests per path to truncation.

When $G_i>\epsilon$, the first quarter has maximum more than $\epsilon$ below the block maximum. For $G_i<-\epsilon$ use the last quarter. Each such losing quarter of length $c$ pays for at most $2c$ tests. Count the losses along nested blocks containing a fixed index $k$. The drops of their maxima telescope to at most $\max H-H_k$, since at the bottom the blocks are singletons. Completeness at one level ensures completeness of every child down to the bottom. Hence
$$
 \#\{\text{far tests}\}\le 2\sum_{\rm paths}\sum_{k=0}^{m-1}
                   \min(K,D_k/\epsilon).                                \tag{4}
$$

**A one-cost calculation.** Fix a common edge $e$ and a level, and reveal every cost except $J(e)$. Compute the full optimum forced to include $e$ and the cut optimum forced to omit $e$. Both configurations are fixed under this conditioning since the variable cost is constant within each constraint. On the event that $e$ is an $a_i$ these are exactly the actual configurations. Thus the path, orientation, index, block and eligibility of the cut in that pair are determined before sampling $J(e)$. In the candidate scores every $H_k$ for $k<i$ has coefficient zero in $J(e)$ and every $H_k$ for $k\ge i$ has coefficient one. Consequently a near test at this edge and level requires $J(e)$ in one fixed interval of length $2\epsilon$. Discarding the requirement that both candidates win can only enlarge that event. This calculation never conditions the unexposed cost on the actual disagreement path.

## A bound depending only on the weight law and the boundary fraction

Put $Q_\nu(\epsilon)=\sup_t\nu([t-\epsilon,t+\epsilon])$ and, for three independent samples $X,Y,Z$ from $\nu$, put
$$
  T_\nu(u)=\mathbb E\min(1,(|X|+|Y|+|Z|)/u).
$$
The expected near count is at most $KdV Q_\nu(\epsilon)$. To bound the expectation of (4), majorize $D_i$ by the absolute costs of the edge and its two endpoints added together, and sum over *all* common edges. This avoids treating a selected cost as an unbiased sample. Combining (1), (3), (4) gives the following upper bound on the expected fraction of changed partners:
$$
 E_\nu(b,K,\epsilon)=
 2b+\frac{8\cdot 4^K b}{3K}+4d Q_\nu(\epsilon)+8d T_\nu(K\epsilon).          \tag{5}
$$
In fact the bound on $\mathbb E T/V$ before (1) is
$4\cdot 4^K b/(3K)+2d Q_\nu(\epsilon)+4d T_\nu(K\epsilon)$.

Take an induced cube of side $L\ge16$ in a torus with $n\ge 2L+1$, so $b\le 2d/L$. Set
$$
 K=\lfloor\log_4\sqrt L\rfloor,\quad \epsilon=K^{-1/2},\quad
 e_L=\min(1,E_\nu(2d/L,K,\epsilon)).
$$
First, for the uniform law, $Q_\nu(\epsilon)\le2\epsilon$ and $T_\nu(\sqrt K)\le3/(2\sqrt K)$. Thus $e_L=O_d((\log L)^{-1/2})$.

For every nonatomic law $Q_\nu(\epsilon)\to0$ by uniform continuity of its continuous distribution function with finite limits at both infinities. The other law term vanishes by bounded convergence, even for infinite absolute mean. Hence $e_L\to0$ in full generality.

## From a typical vertex to a measurable joint limit

Give the origin a uniform position inside a side-$L$ cube by choosing its lower corner uniformly in $\{1-L,\ldots,0\}^d$, independently of the costs. Use the optimal free-cube partner at the origin as predictor. By translation invariance the probability of error is exactly the expected fraction of partner errors in a fixed cube. Hence it is at most $e_L$. There is no inference here from a spatial average to a deterministic central site of a box.

Sample one i.i.d. environment on the lattice. For each $n\ge3$ take a centered fundamental domain as representatives for vertices and positive coordinate edge tails, retaining separate coordinates for directions, then extend periodically. This has exactly the required torus law. For each fixed vertex $x$ and $L$, once $n$ is large, all the shifted predictor boxes containing $x$ use exactly the original environment. Two such tori of sizes $n,n'$ therefore have the same predictor, including its auxiliary shift. The triangle inequality gives
$$
 \mathbb P\{\text{partners at }x\text{ differ in the two tori}\}\le 2e_L.
$$
The partner is encoded by zero or one of $2d$ unit directions. Letting first both sizes and then $L$ tend to infinity gives the Cauchy property in probability. A single deterministic subsequence converges almost surely at every vertex (choose successive discrepancy probabilities summable on growing boxes). Its limit is measurable in the lattice environment alone, as the torus minimizers use no predictor shift. The Cauchy property upgrades this to convergence in probability of the full sequence at each site.

Local partner consistency passes to the limit, as do the local optimality inequalities for every finite exchange by the almost-sure subsequence. The weights agree eventually on finite sets. Coordinate convergence in probability yields joint convergence in probability for a summably weighted bounded product metric, hence the requested weak convergence. Translation invariance of the joint limit on the graph of a measurable map gives equivariance almost surely, simultaneously for the countably many translations. This also explains why the finite-volume seam and parity cannot select different limits.
