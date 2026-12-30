# Small resistance balls in the high-dimensional incipient infinite cluster

Denis Titov · PC-91466 · proposed solution

## 1. Result and inputs

Consider critical nearest-neighbour Bernoulli bond percolation on $\mathbb Z^d$, $d\ge11$. Use the local limit $\mathbb P_\infty$ of $\mathbb P_x=\mathbb P_{p_c}(\,\cdot\mid 0\leftrightarrow x)$, as in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/13669). Write $G$ for the origin cluster, $R$ for unit-edge effective resistance and $V(r)$ for the sum of degrees in the closed resistance ball about 0.

**Theorem.** Almost surely,
$$
 \liminf_{\mathbb N\ni r\to\infty}\frac{\log\log r}{r^2}V(r)<\infty .
 \tag{1}
$$
In particular the liminf in PC-91466 equals zero. For each $0<\beta<1$, the liminf with $(\log\log r)^\beta$ in the numerator is zero as well. This gives the lower-volume condition B(2) of [Fan, Huang and Kumagai](https://arxiv.org/abs/2611.09427) in this setting. Take $r_n=n$, $d_f=2$ and for instance $h_2(n)=(1+\log(1+\log n))^{1/2}$. Indeed this function increases from one, diverges more slowly than every positive power and the bound with $\beta=1/2$ gives the infinitely-often inequality even with $c_2=1$. We do not identify an optimal gauge or claim their other conditions.

Let $B_m$ be the closed intrinsic ball (open-edge distance), $S_m$ its intrinsic sphere and $D_m=R(0,S_m)$ with that entire sphere wired together. Give an inaccessible target infinite resistance. Here are all the quantitative percolation inputs, for $m,h\ge1$ and $0<u<1$:
$$
\begin{split}
 \mathbb P_{p_c}(|C(0)|\ge h)&\le C h^{-1/2},\\
 \mathbb P_\infty(|B_m|>\lambda m^2)&\le C/\lambda\qquad(\lambda>1),\\
 \mathbb P_\infty(D_m\le um)&\le C\sqrt u .
\end{split}\tag{2}
$$
See [Fitzner and van der Hofstad, Corollary 1.3 and Theorem 1.4](https://arxiv.org/abs/1506.07977) for the triangle condition and two-point estimate in these dimensions. The first bound follows by setting the field equal to $1/h$ in the Barsky–Aizenman estimate recalled at the start of §3.2 of [Kozma and Nachmias](https://arxiv.org/pdf/0806.1442). For the other two use the conditional estimates after Lemma 2.6 there and take the local limit for each fixed radius. Indeed the ball and resistance to its sphere can be read by exposing all bonds incident to vertices at distances strictly less than $m$. Constants may depend on $d$.

The idea is to examine a path to the distant conditioning vertex before taking the limit. Two events can be made decreasing in the unused bonds simultaneously. One preserves the selected path and the other prevents low resistance to its tail. This permits a lower estimate for the probability that the initial portion has only small branches, even given the outcome of an earlier finite exploration.

## 2. A local witness

Write $W(s,h)$ for existence of a connected open vertex set $U$ containing 0 with
$$
 |U|\le h,\qquad R(0,U^c)>s.
$$
Here and below connectivity uses open edges with both endpoints inside the set. All vertices outside $U$ form a single grounded target. This event is local at fixed finite $h$, since a connected witness and its incident edges lie in a deterministic lattice box of radius $\lfloor h\rfloor+1$. It implies $V(s)\le 2dh$. In fact every vertex outside $U$ has resistance greater than $s$ by shorting. Equivalently a voltage supported in $U$ gives the same test at each such vertex. This argument works with either free or wired pairwise resistance.

Say $W_L(s,h)$ if also $U\subset B_{L-1}$. This version is measurable after the exploration to $S_L$. One has
$$
 W(2s,h)\cap\{D_L>2s\}\subset W_L(s,h).
 \tag{3}
$$
Take the origin component of $U\cap B_{L-1}$. The conductance from 0 to the union of two targets is at most the sum of the conductances to them. Indeed take the minimum of their two equilibrium voltages (one at 0, zero at the respective targets). Its energy is at most the sum by the edgewise min-max inequality. Apply this to $U^c$ and $B_{L-1}^c$, the latter having resistance $D_L$. Dropping the other components makes no difference since they have no open edges to the origin component.

## 3. The path estimate after an earlier exploration

A history is one atom of the ordinary breadth-first exploration stopped at a bounded intrinsic level, with a stopping rule determined by the revealed edges. It specifies exactly the states of the bonds incident to the strict interior $I$ of the explored ball. The last layer $S$ is its frontier. In particular, under the original product law, unspecified bonds are still independent. An empty history with $I=S=\varnothing$ is allowed.

Fix an integer $m$ and $h\le m^2$ with $h/m$ sufficiently large. Let $F$ be a union of histories of the same exploration such that on each of them
$$
 |I|+|S|\le h/2,\qquad |S|\le m .
$$
There is a constant $C_0$ independent of the history and all parameters such that
$$
 \mathbb P_\infty(F\cap W(s,h))\ \ge\
 \tfrac12 e^{-C_0m^2/h}\,\mathbb P_\infty(F\cap\{D_m>s\}).
 \tag{4}
$$

**Proof.** First work with a fixed history and under the original product law. Take $x$ of lattice distance greater than $m$. On $0\leftrightarrow x$, choose the first shortest open path in a fixed deterministic ordering within each length. Partition by its value $\gamma=(v_0,\ldots,v_\ell)$, $v_0=0$, $v_\ell=x$. For each compatible path fix its edges open together with the history. In the remaining product variables the event $J$ that no preferred path is open is decreasing. The event $H$ that resistance to the fixed set $\{v_m,\ldots,v_\ell\}$ exceeds $s$ is decreasing by Rayleigh monotonicity. On $J$ all the path distances are correct. In particular $D_m>s$ implies $H$, since any route to the tail must hit $S_m$. No monotonicity of $D_m$ in the configuration is used.

Delete all path edges temporarily. Take the union $U$ of the open clusters of $v_0,\ldots,v_{m-1}$ in this deletion graph. The event $A=\{|U|\le h\}$ is decreasing in the remaining variables. On restoring the path, $U$ is connected and every open edge leaving $U$ ends in the tail, even if some tail vertices already belong to $U$. Hence $A\cap H$ gives $W(s,h)$. By Harris's inequality in the remaining product measure,
$$
 \mathbb P(A\cap J\cap H)\ge\mathbb P(A)\mathbb P(J\cap H).
 \tag{5}
$$
This use of positive association is before conditioning on path selection.

Here is a uniform lower bound for $\mathbb P(A)$ in (5). Besides $I\cup S$, $U$ is covered by the free-bond clusters from $S$ and the prefix vertices outside $I$. There are at most $2m$ seeds. Indeed, all revealed open bonds are internal to $I\cup S$, and an excursion leaving the explored set starts on its frontier. Path edges are absent. Each free-bond cluster is stochastically bounded by a fresh critical cluster by completing the missing bonds. Independence between the clusters is unnecessary.

Let $X_i$ be their sizes, counting repeats, and $b=\lfloor(\alpha h/m)^2\rfloor$ for a sufficiently small constant $\alpha>0$. By (2),
$$
 \mathbb P(X_i>b)\le C/\sqrt b,\qquad
 \mathbb E\min(X_i,b)\le C'\sqrt b .
$$
Harris gives $\mathbb P(\max_i X_i\le b)\ge(1-C/\sqrt b)^{2m}\ge\exp(-C_0m^2/h)$ for large $h/m$. Conditioning on this decreasing event can only decrease the expectation of the increasing sum of truncated sizes, again by Harris. Choose $\alpha$ so that this expectation is at most $h/4$. Markov's inequality gives conditional probability at least $1/2$ for their sum to be at most $h/2$. This proves the required lower bound.

Multiply (5) by the probability of the fixed history and its compatible path edges being open. Sum over the mutually exclusive selections and histories, then divide by $\mathbb P_{p_c}(0\leftrightarrow x)$. Although the path partition depends on $x$, the resulting inequality has only local events on both sides. More explicitly, the left side after summation is bounded above by $\mathbb P_{p_c}(F\cap W(s,h)\cap\{0\leftrightarrow x\})$ before division, and the sum involving $J\cap H$ bounds $\mathbb P_{p_c}(F\cap\{D_m>s\}\cap\{0\leftrightarrow x\})$ from below. Passing to the stated limit gives (4). $\square$

## 4. Repetition in one realization

A bound for a fixed scale alone would leave a quantifier gap. Fix $0<c<1/4$ and a constant $A>2C_0$, where $C_0$ is from (4). For all sufficiently large integers $k$ put
$$
 m_k=(k!)^{12},\quad L_k=k^4m_k,\quad r_k=\lfloor c m_k\rfloor,
 \quad h_k=A m_k^2/\log k,\quad E_k=W_{L_k}(r_k,h_k).
$$
Here $h_k\le m_k^2$ eventually. Explore to the first level $j\in[L_i,2L_i]$ with $|S_j|\le i^2 L_i$, stopping at $2L_i$ if necessary. Call a history good if this frontier bound holds at stopping and the total explored vertex count is at most $i^2 L_i^2$. If $|B_{2L_i}|\le i^2L_i^2$, such a layer exists by averaging, so failures have probability $O(i^{-2})$ by (2). All $E_j$ with $j\le i$ are measurable in this exploration.

At step $k$, histories good at $i=k-1$ satisfy both size conditions of (4) for $m=m_k$, $h=h_k$. Indeed $m_k/m_{k-1}=k^{12}$, whereas the frontier costs at most $(k-1)^6m_{k-1}$ and the whole ball at most $(k-1)^{10}m_{k-1}^2$.

Fix a starting index $K$ large enough and let $F_{k-1}$ denote no success from $K$ through $k-1$, with $p_{k-1}=\mathbb P_\infty(F_{k-1})$. Intersect $F_{k-1}$ with the good histories at $k-1$ and use (4) with $s=2r_k$. By (3) and (2),
$$
\begin{split}
 \mathbb P_\infty(F_{k-1}\cap E_k)
 &\ge \delta_k\big(p_{k-1}-O(k^{-2})-C\sqrt{2c}\big)
            -C\sqrt{2r_k/L_k},\\
 \delta_k&=\tfrac12 k^{-C_0/A}.
\end{split}\tag{6}
$$
The last error is summable. The fixed-scale resistance error $C\sqrt{2c}$ is **inside** the factor $\delta_k$, since (4) keeps the resistance test on its right side. If $\lim_k p_k>C\sqrt{2c}$, summation of (6) diverges since $\sum_k\delta_k=\infty$, yet the first-success events on its left are disjoint. Consequently
$$
 \mathbb P_\infty(E_k\text{ only finitely often})\le C\sqrt{2c}
$$
by increasing $K$. No decorrelation or tail zero-one statement is needed.

On infinitely many successes we have $V(r_k)\le 2d h_k$ infinitely often. For fixed $c$, $r_k/m_k\to c$ and $\log\log r_k/\log k\to 1$. Thus the liminf in (1) is at most $2dA/c^2$ on this event. The probability that the liminf is infinite is bounded by $C\sqrt{2c}$ for **every** such fixed $c$. Sending $c$ to zero proves (1). This yields a finite random upper bound on the liminf, without claiming one fixed deterministic bound at the exact gauge. $\square$

## 5. Scope and comparison

The [problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91466) credits Shmalo with upper fluctuations. That description is the source of the comparison here. The argument above uses none of the estimates from that note. The new step proposed here is the conditional small-witness estimate (4) together with localization (3) and the thin-frontier repetition (6). The proof uses only the one-scale inputs (2) and elementary product-measure and electrical network inequalities. It concerns high-dimensional nearest-neighbour percolation and makes no claim about the two-dimensional IIC.


The finite-network [diagnostic](check.py) checks the path deletion and the conductance inequalities with exact fractions. It also exhibits why testing monotonicity of the moving intrinsic sphere instead of using a fixed tail would be unsafe. The proof above does not extrapolate from finite examples.
