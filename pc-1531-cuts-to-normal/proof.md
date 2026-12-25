# Explicit spatial and normal approximation bounds for the disordered monomer–dimer minimum

**Claim (PC-1531).** On the nearest-neighbor side-$n$ torus in fixed $d\ge2$, write $V=n^d$, $H$ for the minimum cost and $I_x$ for occupation of any element (edge or monomer). Under the law in the question we obtain
* an explicit $O_{d,\nu}((\log R)^{-1/2})$ covariance bound for all pairs of elements at separation at least $2R$, for $R\to\infty$, $R=o(n)$, in (7);
* an explicit law-dependent Kolmogorov bound tending to zero in (12). It involves only $n,d$, moments and one-dimensional operations on the given density. For standard Gaussian costs it gives $O_d((\log n)^{-1/6})$.

We use only the finite fourth moment and the density positive on its interval of support $(a,\infty)$, allowing $a=-\infty$. In particular we do not need a uniform upper or lower density bound, or the additional shift hypothesis.

**Context.** [Krishnan and Ray](https://arxiv.org/abs/2406.13089), Theorem 1.4 and Question 7.3, obtain a qualitative central limit theorem and ask for rates. [Lam and Sen](https://arxiv.org/abs/2511.18861), discussion following Theorem 1.4, distinguish the torus problem from their estimates for exponential edge costs. [Kang and Liu](https://arxiv.org/abs/2612.23299), Theorem 1 and Corollary 1, give qualitative uniqueness and local convergence under bipartite hypotheses. Here we need only a coupled comparison with deterministic cuts. This does not control a supremum over adversarial boundary choices. The finite path calculation is shared with the companion PC-1528 and proved here in full.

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

## Quantitative comparison for densities

Let $p$ denote the density, $X$ a generic cost, $D=2d$ and $\mu_1=\mathbb E|X|$. Take, for example, the first positive integer $A$ with
$$
 \alpha=\mathbb P(p(X)>A)\le(8D^2)^{-4}.
$$
This exists since the density is finite almost everywhere. Call the edges on which $p(J(e))>A$ exceptional. For a fixed simple path of $2m-1$ edges, the probability that at least $m/4$ of its edges in odd positions are exceptional is at most $2^m\alpha^{m/4}$ by independence. There are at most $VD^{2m}$ oriented candidates in $U$. Hence the expected sum of $m$ over actual paths with $m\ge K$ violating the desired fraction is at most $V\sum_{m\ge K} m4^{-m}$. Indeed their trimmed segments are distinct candidates. This count is made before conditioning on the optimum. With $T_{\rm bad}$ counting $a$-edges on these paths and on all paths with $m<K$,
$$
 \mathbb E T_{\rm bad}/V\le Kb+\tau_K,\qquad
 \tau_K=\sum_{m\ge K}m4^{-m}=4^{-K}(4K/3+4/9).
$$

Ignore all tests on those paths, and tests at exceptional edges on the other paths. Among the latter paths at most a quarter of their $a$-edges are exceptional, each costing at most $K$ tests. Thus at least
$K(T-T_{\rm bad})/4-(2/3)4^K s$ tests remain. The one-cost calculation bounds their expected near count by $2A\epsilon K d V$ since the integration is over the part of an interval where $p\le A$. The expected far count is at most $6d V\mu_1/\epsilon$ by (4), extending the sum of the three absolute costs to all common edges without any conditioning. Consequently
$$
 \mathbb E T/V\le Kb+\tau_K+8\cdot4^K b/(3K)
                 +8Ad\epsilon+24d\mu_1/(K\epsilon).
$$
For $L\ge16$ take
$$
 b_L=2d/L,\quad K=\lfloor\log_4\sqrt L\rfloor,\quad
 u_L=\min\left\{1,\,2b_L+2\left(Kb_L+\tau_K+
 \frac{8\cdot4^K b_L}{3K}+\frac{8Ad+24d\mu_1}{\sqrt K}\right)\right\}.       \tag{5}
$$
By (1) with $\epsilon=K^{-1/2}$ this bounds the expected fraction of changed partners whenever $b\le b_L$. In particular $u_L=O_{d,\nu}((\log L)^{-1/2})$. A large constant can make this asymptotic estimate uninformative at moderate sizes.

## Covariance

For $n\ge 2L+1$ the free induced cube of side $L$ has the required boundary fraction. Take an anchor vertex for $x$, either its sole vertex or one fixed endpoint of its edge. Put the anchor at a uniformly random position in a cube with independent shift, and predict $I_x$ from its partner in the cube optimum, counting an edge leaving the cube as absent. Translation invariance shows that the anchor partner error is the spatial average in a fixed cube. Thus
$$
 \mathbb P(\widehat I_x\ne I_x)\le u_L.                                    \tag{6}
$$
Choose $L=\lfloor R/d\rfloor$. For $L\ge16$, $n\ge2L+1$, and separation at least $2R$, each prediction depends on internal costs in a ball of radius $d(L-1)<R$ around its anchor, and on its own independent shift. The two predictions are independent. Replacing the two indicators in turn in the covariance, using $|\operatorname{Cov}(B,C)|\le\mathbb E|B|$ for $0\le C\le1$, proves
$$
 |\operatorname{Cov}(I_x,I_y)|\le\min(1/4,2u_L).                           \tag{7}
$$
Use $1/4$ if the size conditions fail. This covers vertex–edge pairs as well.

## Energy approximation without pointwise control of switching thresholds

Now take $L=\lfloor\sqrt n\rfloor\ge16$. Divide each coordinate circle into $\lfloor n/L\rfloor$ consecutive intervals of lengths between $L$ and $2L$ by appending the remainder to the last. Remove edges between the resulting boxes. At most $2dV/L$ vertices touch these edges. Let $G$ be the new optimum cost, a sum of independent block costs. For each cost coordinate $i$ (including deleted edges), let $D_i(t)$ now denote the probability over all *other* costs that the two occupation indicators at $i$ differ with this cost set to $t$. Here $D_i(t)$ is unrelated to the path slack in (2). Ties at isolated switching values may be resolved either way. With $\widetilde I_i$ the cut indicator,
$$
 \sum_i\int D_i(t)p(t)\,dt
 =\sum_i\mathbb P(I_i\ne\widetilde I_i)\le (d+1)V u_L.                     \tag{8}
$$
Indeed each changed vertex can change its own monomer status and has at most $2d$ incident edges. Each changed edge has two changed endpoints.

Define, with $Y$ independent of $X$ and $F$ the distribution function,
$$
 h(t)=\mathbb E[(Y-X)\mathbf1_{\{X<t<Y\}}]
     =F(t)\mathbb EX-\int_{-\infty}^t x p(x)\,dx,
 \qquad B_L=(d+1)\inf_{\lambda>0}
   \left\{\lambda u_L+\int_{\mathbb R}(h-\lambda p)_+\,dt\right\}.          \tag{9}
$$
Here $\int h=\operatorname{Var}X$ by integration over the random interval. The infimum can be replaced by the explicit choice $\lambda=u_L^{-1/2}$. In either case $B_L\to0$ by dominated convergence, since $h=0$ almost everywhere off the positivity interval of $p$. This is the step that uses connected support with a positive density.

We claim $\operatorname{Var}(H-G)\le V B_L$. The variance of a function of independent variables is bounded by half the sum of the expected squared differences under single-coordinate resamplings. To see this, reveal coordinates in order and use orthogonality of the successive conditional mean increments. The contribution at one reveal is half the squared change of that conditional mean averaged over two draws of the coordinate. Jensen's inequality removes the averaging over the unrevealed coordinates, keeping them common to both draws.

With other costs fixed, each optimum is the minimum of affine functions with slopes zero or one, and its derivative almost everywhere is the occupation indicator. Thus for two draws $X,Y$ at $i$, the squared change in $H-G$ is at most $|X-Y|$ times the integral of the indicator of disagreement over the interval between them, by Cauchy–Schwarz. Integration gives $\int h(t)D_i(t)\,dt$ after the factor $1/2$. Sum and use $h\le\lambda p+(h-\lambda p)_+$, (8), and $0\le D_i(t)\le1$ on all $(d+1)V$ coordinates. This proves the claim even when both solutions switch but at different thresholds.

## Normal approximation with constants

Take $l=F^{-1}(1/4)$, $u=F^{-1}(3/4)$ and define
$$
 q=[F(u)(1-F(2u))]^{2d},\qquad
 c=F(l)(1-F(u))q^2(u-l)^2>0 .
$$
For either Hamiltonian, consider a vertex with cost set to $t\le u$. If all neighboring costs are at most $u$ and all incident edge costs exceed $2u$, it must be a monomer, since removing an incident dimer and taking two monomers would lower cost. The event uses only other coordinates and has probability $q$. On it the optimum increases by $u-l$ between $l$ and $u$ and elsewhere it is nondecreasing. The conditional mean given this vertex cost therefore has variance at least $c$ by comparing two independent draws on opposite sides of $[l,u]$. The centered one-vertex projections are mutually orthogonal, and their sum is an orthogonal projection of the centered cost. Hence both variances are at least $cV$.

Write $M_4=\mathbb E|X-Y|^4$. For one block with $r$ internal cost coordinates, let $W$ be its centered minimum. Then $\mathbb EW^4\le4 r^2 M_4$. Indeed the conditional-mean martingale increments $Z_j$ have conditional absolute moments of orders $k=2,4$ at most $\mathbb E|X-Y|^k$, by Jensen and the one-coordinate Lipschitz bound. With partial sum $S$ before increment $j$, expand $(S+Z_j)^4$, drop the term linear in $Z_j$ in expectation and bound $4|S||Z_j|^3\le 2S^2 Z_j^2+2Z_j^4$. Since $\mathbb ES^2\le(j-1)\mathbb E|X-Y|^2$, the fourth moment increases by at most $(8(j-1)+3)M_4$. Summing proves the bound.

Using $r\le(d+1)(2L)^d$ and $\sum r\le(d+1)V$, the sum of the third absolute moments of the independent centered block costs divided by $\sigma_G=\sqrt{\operatorname{Var}G}$ (each block normalized before taking the third moment) is at most
$$
 \beta_L=\frac{(4M_4)^{3/4}(d+1)^{3/2}}{c^{3/2}}
                 (2L/n)^{d/2}.                                           \tag{10}
$$
For completeness replace each normalized block in turn by an independent centered Gaussian of the same variance. Approximate a half-line indicator from above by 1 to the left of the threshold, $1-10s^3+15s^4-6s^5$ on the next interval of length $z$ in normalized interval coordinate $s\in[0,1]$, and 0 thereafter. Translate by $-z$ for a minorant. The second derivative is Lipschitz with constant at most $60/z^3$, including across both joins. Taylor expansion to order two cancels the first two moments in each replacement, leaving at most $10/z^3$ times the sum of the two third absolute moments. The Gaussian third absolute moment is at most twice that of its partner by scaling and Lyapunov's inequality. The final Gaussian is standard, with interval probabilities at most $z$. Taking $z=\beta_L^{1/4}$ gives
$$
 d_K((G-\mathbb EG)/\sigma_G,\mathcal N(0,1))\le31\beta_L^{1/4}.           \tag{11}
$$

Finally the $L^2$ distance between the two separately standardized costs is at most $2\sqrt{B_L/c}$ by the triangle inequality and $|\sigma_H-\sigma_G|\le\sqrt{\operatorname{Var}(H-G)}$. A threshold displacement by $z$ therefore costs at most $4B_L/(cz^2)+z$ in addition to (11), by Chebyshev and the normal interval bound. Choosing $z=(4B_L/c)^{1/3}$ (or taking a limit at zero) yields
$$
 \boxed{d_K((H-\mathbb EH)/\sigma_H,\mathcal N(0,1))
      \le \min\{1,31\beta_L^{1/4}+2(4B_L/c)^{1/3}\}.}                    \tag{12}
$$
Use 1 for $n<256$. The right side tends to zero with no unknown spatial convergence modulus. In particular the first term before clipping is $O_{d,\nu}(n^{-d/16})$. For standard Gaussian costs $h=p$ and $\lambda=1$ in (9) gives the stated logarithmic rate. For unit exponential costs $h(t)=t p(t)$ on the positive half-line, so $B_L\le(d+1)u_L(1+\log(1/u_L))$ by choosing $\lambda=\log(1/u_L)$ with a limit at $u_L=1$. No optimality of these rates is claimed.
