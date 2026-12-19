# Gaussian fluctuations of the undirected random-link perfect matching

Denis Titov · Independent researcher

## Theorem

Take the ordinary complete graph on $n$ vertices, $n$ even, with independent uniform $[0,1]$ edge costs. Write $M_n$ for the minimum **total** cost of a perfect matching. Then
$$
 n\operatorname{Var}M_n\longrightarrow v=2(\zeta(2)-\zeta(3)),\qquad
 \sqrt n(M_n-\mathbb E M_n)\ \Longrightarrow\ N(0,v).           \tag{1}
$$
In particular $0<v<\infty$. The centring is by the exact expectation.

The argument uses the optimal invariant matching on the Poisson weighted infinite tree (PWIT). The individual effect of a finite edge can be approximated locally in an integrated sense. No rate of convergence of the optimizer to its tree limit will be used. Uniform moments come from simultaneous completion estimates, proved first. [Tree lemma](trees.md) and [evaluation of the constant](variance.md) are parts of the proof.

## 1. Completing any partial matching

Work in scaled prices $W_e=nU_e$, $F=nM_n$. Given $p>0$, with failure probability $O_p(n^{-p})$ (the constant depends only on $p$), **every** partial matching with $m>0$ exposed vertices can be augmented by one pair using new edges of total price at most
$$
 B_p\log^2(en/m).                                             \tag{2}
$$
Here and below $e$ inside a logarithm denotes Euler's number. A second consequence is that the partial matching can be completed at additional expense at most $C_p m\log^2(en/m)$.

Indeed put $\alpha=1/128$. For each set $A$ of size $s<\alpha n$, require at least $20s$ distinct neighbours outside it using prices at most $C\log(en/s)$. If the threshold exceeds $n$ this is automatic. Otherwise the failure probability for size $s$ is at most
$$
 {n\choose s}{n\choose 20s}
 \exp[-C s (1-21s/n)\log(en/s)].
$$
Put the possible neighbours into a padded set of size $20s$. Taking $C=C(p)$ large and summing gives $O_p(n^{-p})$, for instance by splitting at $\sqrt n$. Also require every two disjoint sets of size at least $\alpha n$ to have a crossing edge at price at most $C$. The failure probability is at most $3^n\exp(-C\alpha^2 n)$ for $n>C$. Neither event refers to a chosen matching.

Split all exposed vertices into two equal sets. Grow disjoint alternating forests from these two sets of roots. At a stage with frontier size $s$ on each side, all vertices so far used are exposed roots or whole matched pairs. The total used is at most $8s$ by summing the geometric sizes. When $s<\alpha n$, on the first side choose $2s$ fresh matched pairs, each hit at one endpoint from the frontier at the indicated price. Attach one such edge per pair and follow its matching edge, making the other endpoints the next frontier. Do the same on the second side, avoiding the new pairs as well. Even there at most $12s$ vertices are forbidden, leaving at least $8s$ accessible vertices in fresh pairs, more than sufficient. No requirement on the number of children per parent is needed.

When $s\ge\alpha n$ join the two frontiers by one crossing edge. The two ancestral paths and this edge form a simple augmenting path with exposed ends. The number of stages and the price of any one added edge are each $O_p(\log(en/m))$. Removing the old path edges costs nothing. Iterate and use $\sum_{j=1}^m\log^2(en/j)\le C m\log^2(en/m)$ by integration. This proves both assertions, including when the initial frontiers already have the required size.

## 2. Uniform integrability at a distinguished edge

Remove all edges of the perfect optimum priced above $z\ge0$. If $m$ endpoints are exposed, optimality and completion imply $zm/2\le C_p m\log^2(en/m)$ on the good event. Thus the price $Y_n$ matched to a uniform vertex satisfies, for $0\le z\le n$,
$$
 \mathbb P(Y_n>z)\le e\exp(-c_p\sqrt z)+O_p(n^{-p}).
$$
Consequently every fixed positive moment is bounded uniformly in $n$, choosing $p$ large enough.

Freeze all prices except $W_e$. The optimum as a function of this price $x\in[0,n]$ is the minimum of a constant and a line of slope one. Write $T_e\in[0,n]$ for their crossing clipped to the interval, using $n$ when every matching must use the edge. We have
$$
 F_e(x)=F_e(n)-(T_e-x)_+,\qquad
 {\bf1}_{\{e\ {\rm chosen}\}}={\bf1}_{x<T_e}\quad\text{a.e.}    \tag{3}
$$
In particular $T_e$ is independent of $W_e$. Summing over the edges at a root and then integrating in $x$ gives
$$
 \mathbb E Y_n^r=\frac{n-1}{n(r+1)}\mathbb E T_e^{r+1}
 \qquad(r\ge0).                                               \tag{4}
$$
This extra power is useful. The event of choosing a given edge has probability only $1/(n-1)$.

## 3. Conditional variances under random exposure

Give every edge an independent uniform reveal time in $[0,1]$, independent of prices. Reveal the times first, then the prices one at a time in that order. Write $\mathcal P_e$ for the sigma-field just before $e$, including all times. Let $T,T'$ denote thresholds at $e$ in two worlds with the same past and conditionally independent future completions. Put
$$
 S_e(x)=\mathbb E[(T-x)_+\mid\mathcal P_e],\qquad
 H(u,w)=\int_0^\infty(u-x)_+(w-x)_+\,dx .
$$
By (3) the Doob difference for $F$ is
$$
 D_e=-S_e(W_e)+\frac{1}{2n}\mathbb E[T^2\mid\mathcal P_e].
$$
The constant from $F_e(n)$ cancels by independence. Its conditional variance $V_e$ obeys
$$
 n V_e=\mathbb E[H(T,T')\mid\mathcal P_e]
       -\frac{1}{4n}\big(\mathbb E[T^2\mid\mathcal P_e]\big)^2 . \tag{5}
$$
Indeed $S_e(x)^2$ is the conditional product average in the two worlds. For every fixed $k\ge 2$,
$$
 \mathbb E|D_e|^k\le
 \frac{2^k}{(k+1)n}\mathbb E T_e^{k+1}=O_k(n^{-1}).
$$
Also $nV_e$ has bounded moments of every fixed order by Jensen and (4), and the subtracted term in (5) tends to zero in $L^2$. All bounds hold conditional on arbitrary fixed distinct reveal times after averaging over prices.

## 4. Concentration of the bracket

At reveal time $t$, define
$$
 h(t)=\mathbb E H((X_1+X_2)_+,(X'_1+X'_2)_+)
$$
using two independent copies, indexed by 1 and 2, of the coupled logistic tree messages with common branch rate $t$ defined in [trees.md](trees.md). Given the time of $e$, earlier edges share their values in the two completions and later ones are independent. Averaging over the other times gives independently shared edges with probability $t$. By the tree lemma and the moment bounds,
$$
 \mathbb E[nV_e]\longrightarrow\int_0^1 h(t)\,dt.              \tag{6}
$$

For two vertex-disjoint edges $e,f$ the product of the two leading conditional means in (5) has a useful representation. Start with a single actual finite graph and its times. For each query separately, retain actual prices strictly before its time and draw two fresh sets of later prices. Make all four sets of fresh randomness independent given the actual graph and times. The conditional mean of the product of the two $H$'s given this graph and times is the desired product. In particular, past prices at the later query are actual prices, **not** values from a completion for the earlier query.

Fix the two times $s,t$. Away from $e,f$ the four-price vectors are independent across edges, with the within-pair sharing probabilities $s,t$. Cross-pair dependencies are allowed. By the disjoint-root part of the tree lemma the two limiting **pairs** of thresholds are independent. Uniform integrability of the product follows from (4) and Hölder, also at fixed times. Dominated convergence in the times therefore gives
$$
 \mathbb E[(nV_e)(nV_f)]\longrightarrow
 \left(\int_0^1h(t)\,dt\right)^2 .                            \tag{7}
$$
Among ordered pairs of edges only $O(n^3)$ share a vertex or coincide. Their contribution after dividing by $n^4$ vanishes by the second moment bound. By exchangeability, (6)–(7) give
$$
 Q_n=\frac1n\sum_e V_e=\frac1{n^2}\sum_e nV_e
 \ \longrightarrow\ v=\frac12\int_0^1 h(t)\,dt
 \quad\text{in }L^2.                                         \tag{8}
$$
The factor $1/2$ counts unordered edges. Martingale orthogonality yields $\mathbb E Q_n=n\operatorname{Var}M_n$.

## 5. Gaussian limit

For completeness put $d_i=D_e/\sqrt n$ in reveal order and $q_i=V_e/n$. We have $\sum_i\mathbb E|d_i|^3=O(n^{-1/2})$ and $\sum_i\mathbb E q_i^2\le\sum_i\mathbb E d_i^4=O(n^{-1})$. Stop just before the predictable sum would exceed any fixed $K>v$, setting this and all later differences and conditional variances to zero. This changes the sum with probability tending to zero by (8). With the stopped values, for real $a$ multiply the successive factors $\exp(ia d_i+a^2q_i/2)$. The conditional expectation of each factor differs from one by at most
$$
 C_{a,K}(q_i^2+\mathbb E[|d_i|^3\mid\mathcal P_e])
$$
by Taylor expansion. Every preceding product has modulus at most $\exp(a^2K/2)$, so the expectation of the product tends to one by telescoping. The stopped variance sum converges in probability to $v$ and is bounded. Hence the characteristic function of the difference sum tends to $\exp(-a^2v/2)$. The unstopped sum is $(F-\mathbb EF)/\sqrt n$.

The [overlap calculation](variance.md) proves $v=2(\zeta(2)-\zeta(3))$. This completes the argument for (1), with the two linked lemmas.
