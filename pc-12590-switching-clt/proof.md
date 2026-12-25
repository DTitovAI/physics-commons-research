# A switching proof of the annealed matching CLT

**Theorem (PC-12590).** Let the graphical degree lists be deterministic, bounded by a fixed $D$, and have sums $N=N_n\ge n$. In the uniform labelled simple graph with these degrees give edges independent weights of any fixed atomless law $F$ on $[0,\infty)$ with finite, positive variance, independently of the graph. If $W_n$ is the maximum total matching weight, then
$$
 \operatorname{Var} W_n=\Theta(n),\qquad
 (W_n-\mathbb EW_n)/\sqrt{\operatorname{Var}W_n}\ \Longrightarrow\ \mathcal N(0,1).
$$
The moments are joint over graph and weights. This includes uniform weights, singular continuous laws and degree lists with no limiting frequencies.

**Background and strategy.** [Jing, Lam and Sen](https://arxiv.org/abs/2609.39219), Theorem 1.1 and the paragraph following it, give the exponential case and ask about other continuous weights. Their proof separates graph and weight fluctuations. [Lam and Sen](https://arxiv.org/abs/2511.18861) obtain quantitative decay for exponential weights. [Kang and Liu](https://arxiv.org/abs/2603.19003), Theorem 1, §5.2 and Appendix B, use an inverse generating function and propagation of equality for tree messages, with a support condition in their theorem. Their [bipartite graph paper](https://arxiv.org/abs/2612.23299), Theorems 1 and 2, distinguishes optimal-configuration uniqueness from message uniqueness. We adapt the tree argument at zero monomer weight, giving the details and using two support reflections to remove the interval requirement here.

For the CLT we work directly with the joint randomness. We approximate a **single increment** of the optimum at a time. No rate of decay on the tree and no approximation of the entire optimum by a sum of local scores is required. A reversible chain and a coupling give concentration of an averaged product of increments, even at times of order $N$. Finally, finitely many forced edges handle conditioning on simplicity.

## 1. The zero-boundary message interval collapses

For a finite multigraph $H$ ignore loops, keep distinct parallel edges, and write $f(H)$ for its optimum. Put $x_v(H)=f(H)-f(H-v)$. Splitting according to the choice at $v$ gives
$$
 x_v(H)=\max\big(\{0\}\cup\{w_{vu}-x_u(H-v):vu\in E(H),\ u\ne v\}\big). \tag{1}
$$
On a tree ball of depth $R$, put interval $[0,\infty]$ at depth $R$ and propagate by (1), using upper endpoints for lower bounds and vice versa. The resulting interval contains $x_v$ regardless of the exterior. Indeed (1) deletes the ancestors on each branch and the only possible next vertices before depth $R$ are children. Leaf messages above the cutoff with no children are zero. At positive depths of exploration the root upper bound is at most the largest incident weight (zero for an isolated vertex).

Consider an independent branching tree with arbitrary offspring law on $\{0,\ldots,D-1\}$ and i.i.d. edge weights $F$. The bounds at the root are nested as depth increases. Write $L\le U$ for their limits. The limit recursion pairs the lower variable with upper child variables and conversely. Child pairs are independent copies and are independent of the connecting weights. If the offspring number vanishes almost surely both limits are zero. Otherwise its generating function $G$ is continuous and strictly increasing on $[0,1]$. Write $A=G^{-1}$ on $[G(0),1]$.

Let $h_L,h_U$ be the distribution functions. The variables have no atoms above zero since each child score subtracts an independent variable from an atomless weight. For $s\ge0$ and $W$ an independent edge weight,
$$
 A(h_L(s))=\mathbb P(W\le s+U),\qquad A(h_U(s))=\mathbb P(W\le s+L). \tag{2}
$$
Evaluate the first at an independent $L$ and the second at an independent $U$ and take expectations. Both give the same probability with independent summands $L,U$. For either variable $X$, with $\beta=h_X(0)$, the quantile transform gives
$$
 \mathbb E A(h_X(X))=\beta A(\beta)+\int_\beta^1 A(u)\,du.
$$
Indeed the bottom interval of quantile levels of length $\beta$ maps to $\beta$ under the CDF, and above it the CDF is continuous. This holds with gaps in the support as well. This expression is strictly increasing in $\beta$ on the domain: for $b>c$ the difference is $c(A(b)-A(c))+\int_c^b(A(b)-A(u))\,du>0$. Thus $h_L(0)=h_U(0)$.

If $h_L(s)=h_U(s)$ at $s\ge0$, (2) gives
$$
 \int_{w>s} (h_L(w-s)-h_U(w-s))\,dF(w)=0.
$$
Here $w=s$ is immaterial and there are no positive atoms of either message. The integrand is nonnegative and continuous for $w>s$. Equality therefore propagates to $w-s$ for **every** support point $w>s$. Fix $0<t<\sup\operatorname{supp} F$. A bounded interval strictly above $t$ has positive mass and contains pairs of support points $a<b$ with $b-a$ arbitrarily small, by atomlessness. For any equality point $0\le s\le t$, reflection first in $a$ and then in $b$ gives equality at $s+(b-a)$. Starting at zero, reach $\lfloor t/(b-a)\rfloor(b-a)$ and pass to the limit. Continuity gives equality at $t$. At or above a finite upper endpoint the messages are bounded by that endpoint. Thus $L=U$ almost surely by the ordering. This proof works also if the atom at zero were initially unknown to be positive.

## 2. State space, increments and scale

For each vertex make its prescribed number of distinct stubs. Pair all $N$ stubs uniformly, writing $P$ for this pairing. Give stubs independent uniform marks $U_i$ on $[0,1)$, independently of $P$. The weight of a pair $ij$ is the quantile of $F$ at $(U_i+U_j)\bmod 1$ (assign an arbitrary finite value at zero). Conditional on the pairing the weights are i.i.d. Let $X=(P,(U_i))$ and $f(X)$ be the matching optimum, ignoring loops.

Consider an independent proposal $\eta$. With probability $1/2$ do nothing, with $1/4$ refresh one uniformly chosen mark by an independent uniform, and with $1/4$ choose two uniformly random distinct stubs and transpose their labels **in the pairing alone**, keeping the marks at the stubs. Equivalently conjugate the pairing involution by this transposition. Write $X'=X^\eta$, $\delta=f(X')-f(X)$ and $K$ for the transition operator. The chain is stationary and reversible. Its spectrum is in $[0,1]$ by laziness. At most two edges are replaced. Thus $|\delta|$ is bounded by the sum of at most four old and new weights. Given the combinatorial choices each such weight has law $F$. The family of squared increments is uniformly integrable by the finite second moment (bound the sum by four times the largest weight).

For every square-integrable real function $g$,
$$
 \operatorname{Var}g(X)\le C N\,\mathbb E[(g(X')-g(X))^2].             \tag{3}
$$
Here and below constants may change between bounds. For the marks use the independent-coordinate variance inequality. For the pairing, generate a uniform permutation by filling positions and pair successive positions. Reveal the permutation entries in an independently chosen uniform order of positions. For a fixed reveal order, the variance is the sum of mean squared martingale differences. Given the past, the variance of the next conditional mean is half the expected square of its difference at two independent choices of the next value. Couple completions by swapping the current entry with the entry carrying the second choice. Jensen bounds this by half the mean squared change of the full function. In the first completed permutation the position of that second choice is uniform among unrevealed positions including the current one, conditionally on the permutation and reveal order. Averaging over reveal orders, a nontrivial swap is therefore a uniform pair of positions independent of the permutation, equivalently a uniform transposition of labels given it. There are $N$ steps. Applying these bounds to the two independent factors, by conditional variance and Jensen, proves (3). In particular on centered functions the $L^2$ operator norm of $K$ is at most $1-c/N$, by reversibility and the Dirichlet form $\mathbb E[(g(X')-g(X))^2]/2$.

Write $\sigma^2=\operatorname{Var}f(X)$. Equation (3) gives $\sigma^2=O(N)$. For the lower bound, the expected number of loops is $\sum_v\binom{d_v}2/(N-1)=O_D(1)$. A greedy matching chosen without weights takes at least the number of nonloops divided by $2D$ edges. Consequently $\mathbb E f\ge c_0 N$ for large $N$, since $\mathbb E W>0$. Truncating the contribution from weights above a large constant $M$ costs at most $(N/2)\mathbb E[W{\bf1}_{W>M}]$ in expectation. Hence the expected number of selected edges is at least $c_1N$.

Condition on the pairing and all weights except that of one nonloop $e$. Then $f$ is a constant plus $(W_e-T_e)_+$ where $T_e\ge0$ is the value without $e$ minus the value with both its endpoints removed. For loops take $T_e=\infty$. Choose a finite $s$ with $0<\mathbb P(W>s)<c_1$. By atomlessness and the preceding cardinality estimate,
$$
 \mathbb E\sum_e{\bf1}_{T_e\le s}\ \ge\ c_1 N-(N/2)\mathbb P(W>s).
$$
For $T_e\le s$, the covariance in this coordinate with $W_e$ is at least $\operatorname{Cov}((W-s)_+,W)>0$, since the difference of the two positive-part functions is nondecreasing. All other coordinate covariances are nonnegative. Both facts follow by the independent-copy formula for covariance. The conditional mean of each weight is constant, so summing gives $\operatorname{Cov}(f,\sum_e W_e)\ge c_2N$. The second variable, including loop weights, has variance $(N/2)\operatorname{Var} W$. Cauchy-Schwarz gives $\sigma^2\ge c_3N$.

## 3. Local approximation of one increment

Work for now on any subsequence for which the empirical degree frequencies converge to $(p_k)_{k=0}^D$. Put $\mu=\sum k p_k\ge 1$. We show that for every $\epsilon>0$ there are fixed $R,B$ and a function $g(X,\eta)$ bounded by $B$ such that
$$
 \limsup_n\|\delta-g(X,\eta)\|_2\le\epsilon.                         \tag{4}
$$
The function uses just the proposal and bounded-radius neighbourhoods of the chosen stubs and their partners. It is zero for the identity proposal.

Remove the affected old pairs: one for a refresh, two for a transposition of stubs in different pairs. A transposition within a pair changes nothing. Let $H$ be the remaining graph. On the good event the two or four exposed stubs have distinct vertices with disjoint tree balls of depth $R$ in $H$. On these vertices use the lower depth-$R$ messages $\ell_v$ of (1), and denote interval widths by $b_v$. For either list of added pairs (old or new), the true gain over $f(H)$ is
$$
 \max_{S\subseteq \text{list}}\left\{\sum_{e\in S}w_e-
                       [f(H)-f(H-V(S))]\right\},                    \tag{5}
$$
where $V(S)$ consists of the endpoints of $S$. Telescope the bracket by deleting those vertices one at a time. None of the other deletions changes the radius-$R$ ball of the current vertex. By (1) the bracket differs from $\sum_{v\in V(S)}\ell_v$ by at most $\sum_v b_v$ over all exposed vertices. The difference of the two approximate gains therefore estimates $\delta$ within $2\sum_v b_v$. Off the good event use zero, and clip the estimate to $[-B,B]$.

For fixed depth the good event has probability tending to one. Indeed the originally selected stubs are uniform, their as yet unspecified mates are uniform among the remaining stubs, and conditional on those pairs the rest is a uniform pairing. For a bounded number of further exposures the probability of hitting a previously encountered vertex is $O_{D,R}(1/N)$ per step. One may expose an extra layer to check the balls. At a fresh vertex the chance of degree $k$ tends to $k p_k/\mu$, uniformly over these bounded histories. Each exposed root has lost one stub, as has each child reached along an edge when counting its offspring. Thus the limiting balls are independent trees with offspring probabilities $(j+1)p_{j+1}/\mu$. The remaining edge weights are independent with law $F$ given the graph. This exploration also permits a coupling with identical finite balls and weights with probability tending to one. Section 1 makes their widths tend to zero in probability as $R\to\infty$. For fixed $B$, the clipped error against the clipped true increment thus tends to zero in $L^2$ in the successive limits $n\to\infty$, $R\to\infty$, since it is bounded by $2B$. Choosing $B$ first by uniform integrability proves (4).

A deterministic locality consequence will matter. If two states differ by one allowed update, the marks or incident pairs differ at at most four stubs. Only a bounded number $C_{D,R}$ of stubs lie within distance $R+3$ of their vertices in either graph. For the same proposed update outside this set in both states, all local inputs agree, including the good-event test. Thus for a uniform proposal the chance of different $g$ values is $O_{D,R}(1/N)$, for **any** such two states. This uses a worst-case ball-size bound, without a tree assumption on the states themselves.

## 4. A covariance identity with a coupled future

Start two chains at $X$ and $X'=X^\eta$ and use the same independent future updates in both. Write their states at step $j$ as $X_j,X'_j$ and put $\delta_j=f(X'_j)-f(X_j)$, including $\delta_0=\delta$. There is a transported proposal $\eta_j$ taking $X_j$ to $X'_j$:

* A transposition is conjugated by the product of future transpositions. Its two labels remain a uniform distinct pair conditional on the future schedule, since the initial pair is uniform.
* A mark refresh survives with its original label and replacement value until that label is refreshed again, when it becomes the identity. Pairing moves do not move marks.

Here the schedule fixes the types and choices of future labels. Conditional on this schedule, $X_j$ still has the stationary law, since every fixed permutation of the pairing preserves its law and a refresh supplies an independent mark. For a surviving mark proposal the contribution to any nonnegative expectation of a function of $(X_j,\eta_j)$ is bounded by the contribution from a uniform refresh before restricting to survival: sum over the initial uniform label, omitting the overwritten labels. The original replacement mark is independent of $X_j$. Hence for functions vanishing at identity, the squared-increment integrability bounds and the error in (4) hold uniformly in $j$. These statements concern the unconditional stationary experiment.

Define
$$
 H_j(x)=\mathbb E[g(x,\eta)\,g(X_j,\eta_j)\mid X=x].
$$
For two possible initial states related by one update, use the same proposal and future randomness to compare their $H_j$. The two unprimed futures are themselves still related by at most one update, by the same transport rule. Their discrepancy sites at time $j$ are fixed given the initial states and future updates. For both factors, the deterministic locality bound in Section 3 applies upon averaging over the independent initial proposal. For the second factor, conditional on the future updates, the transposed pair is uniform and surviving refresh labels have subprobabilities at most $1/N$ each. Thus
$$
 |H_j(x)-H_j(y)|\le C_{D,R} B^2/N,\qquad
 \operatorname{Var} H_j(X)\le C'_{D,R} B^4/N                         \tag{6}
$$
uniformly in $j$, the latter by (3). In particular the estimate does not deteriorate on a time interval proportional to $N$.

Put $Z=(f-\mathbb Ef)/\sigma$, write $Z'$ for its proposed value, and let $h$ be a bounded smooth function with bounded first two derivatives. For $m=\lfloor aN\rfloor$ with fixed $a>0$, reversibility gives
$$
 \mathbb E[Z h(Z)] =
 \frac{1}{2\sigma}\sum_{j=0}^{m-1}
       \mathbb E[(h(Z')-h(Z))\delta_j]+\mathbb E[h(Z)K^m Z].          \tag{7}
$$
Indeed telescope $(I-K)\sum_{j<m}K^j Z=Z-K^m Z$ and apply the symmetric Dirichlet form. Conditional on $X,X'$ the expected future difference is $K^j f(X')-K^j f(X)$. The remainder has modulus at most $\|h(Z)\|_2\exp(-cm/N)$ by (3). The same identity holds for $h(z)=z$ in $L^2$.

For fixed $a$, Taylor expansion in (7) replaces the sum by
$$
 \frac{1}{2\sigma^2}\sum_{j<m}\mathbb E[h'(Z)\delta\delta_j]+o(1). \tag{8}
$$
In detail the error is bounded by a constant times
$$
 \frac{m}{\sigma^2}\sup_j
  \mathbb E[|\delta\delta_j|\min(1,|\delta|/\sigma)].
$$
Cauchy-Schwarz, uniform second-moment bounds for $\delta_j$ and uniform integrability of $\delta^2$ make this vanish. No third moment is used.

In (8) we may replace each expectation by $\mathbb E[h'(Z)]\mathbb E[\delta\delta_j]$ with an error tending to zero uniformly in $j$. To see this, first replace both increments by their local versions. Cauchy-Schwarz and (4) bound the limsup of each replacement error by $C_h(\epsilon+\epsilon^2)$ uniformly. For the local product the required factorization error is the covariance of $h'(Z)$ with $H_j(X)$, which vanishes uniformly by (6) for fixed $R,B$. Now let $\epsilon\downarrow0$. Since $m/\sigma^2=O(a)$ this suffices for the sum.

Applying (7) to $h(z)=z$ shows that $(2\sigma^2)^{-1}\sum_{j<m}\mathbb E[\delta\delta_j]$ differs from one by at most $\exp(-cm/N)$. First take $n\to\infty$, then $a\to\infty$. We obtain
$$
 \mathbb E[Z h(Z)]-\mathbb E h'(Z)\longrightarrow0.
$$
Tightness and uniform integrability of $|Z|$ follow from its unit second moment. For any subsequential limit, apply the identity to real and imaginary parts of $\exp(it z)$. Its characteristic function satisfies $\phi'(t)=-t\phi(t)$ with $\phi(0)=1$, proving the standard normal limit in the pairing model.

## 5. Conditioning on a simple graph

Let $Y$ count specified defects: each loop (a prescribed same-vertex stub pair) and each double edge (two stubs at each of two distinct vertices paired across by a specified bijection). A triple edge contributes three double edges. Simplicity is exactly $Y=0$. Put
$$
 b_i=\binom{d_i}{2},\qquad \lambda=\lim_n N^{-1}\sum_i b_i
$$
on the current subsequence. We record the factorial moments, including their joint version with $Z$.

A compatible prescription of $l$ distinct stub pairs has probability $\prod_{j=1}^l(N-2j+1)^{-1}$. For a fixed number $k$ of ordered distinct defects, vertex-disjoint choices with $r$ loops and $k-r$ doubles, in prescribed positions, contribute in the limit $\lambda^r(\lambda^2)^{k-r}$. Indeed the unrestricted counts per position are $\sum b_i$ and $2\sum_{i<j}b_i b_j$. Repeated vertices among the positions in these counts cost $O_{D,k}(N^{r+2(k-r)-1})$ choices. For overlapping compatible tuples, let $v$ be their number of vertices and $l$ the number of distinct prescribed edges in their union. A component containing two distinct defects has at least two distinct cycles as a multigraph, so $l>v$ after summing over components, all of which contain cycles. Each of the finitely many patterns has $O_{D,k}(N^v)$ embeddings. Thus overlaps contribute $O_{D,k}(1/N)$, including shared prescribed edges. Incompatible tuples have zero probability. Consequently
$$
 \mathbb E(Y)_k\longrightarrow(\lambda+\lambda^2)^k,
$$
where the subscript denotes a falling factorial.

To condition on any compatible fixed tuple, force its required pairs one at a time. To force $i,j$ already paired to each other do nothing. Otherwise pair them and join their previous mates. Previously forced pairs are untouched. Uniformity on the residual stubs follows by invariance under all permutations fixing the prescribed labels, or by counting preimages. The construction ignores marks. With the same marks we change at most $2k$ pairs of pairs in sequence. For fixed $k$ the expected absolute change of $f$ is $O_k(\mathbb E W)$ uniformly over the prescriptions, by conditioning on the original pairing and using the sum of affected weights. Thus for nonnegative bounded Lipschitz $h$, with $Z$ still centered and scaled by the **unconditional** moments, the expectations given any compatible tuple differ from the unconditional expectation by $O_{h,k}(N^{-1/2})$. It follows that
$$
 \mathbb E[h(Z)(Y)_k]\longrightarrow
 \mathbb E h(G_0)\,(\lambda+\lambda^2)^k,\qquad G_0\sim\mathcal N(0,1).
$$
Apply alternating finite inclusion-exclusion bounds for $1_{\{Y=0\}}$ times $h(Z)$, first letting $n$ and then the truncation order tend to infinity. The limit is $\mathbb E h(G_0)\exp(-\lambda-\lambda^2)$, also valid for $h=1$. This gives positive limiting simplicity probability and conditional convergence to the same standard normal.

The unconditional $Z^2$ are uniformly integrable: they converge in law to $G_0^2$ with expectations exactly one, equal to the limiting expectation (apply bounded truncations). The same tail control holds conditionally by the positive simplicity probability. Therefore the conditional mean of $Z$ tends to zero and its conditional variance to one. We may use the actual conditional centering and variance, which is still of order $N$. Given simplicity every labelled simple graph with the prescribed degrees has the same number $\prod_i d_i!$ of pairing realizations and the weights retain their independent law. This is precisely the annealed experiment in the question.

Finally, from every subsequence one can extract a further subsequence with convergent degree frequencies by compactness. Every such limit gives the same standardized normal law and the pairing-model scale bounds of Section 2, with conditional-to-unconditional variance ratio tending to one. Since $n\le N\le Dn$, this proves the theorem on the original sequence.
