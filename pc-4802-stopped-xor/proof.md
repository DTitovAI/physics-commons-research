# The sharp asymptotic XOR gap for single-copy information causality

This is a quantitative strengthening. The negative answer to PC-4802, the Walsh family, the order for its game and the fair-output reduction are already in [Bagci and Oikonomou](https://arxiv.org/abs/2612.21109), hereafter BO. We use the one-use experiment in the [card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4802), with arbitrary finite databases, conditional information given the prefix, Alice sending through a classical channel, and Bob free to use the received symbol in choosing his setting. We impose no restriction on message alphabet or database length. All logarithms below are natural.

## 1. Statement

Write $C_{xy}=\mathbb E[AB|x,y]$ for binary signs, and $G$ for any nonzero real $m$ by $d$ array. Define
$$
 Q(G)=\max_{\|u_x\|,\|v_y\|\le 1}\sum_{xy}G_{xy}\langle u_x,v_y\rangle,
 \qquad B(G)=\sup_{\rm allowed}\sum_{xy}G_{xy} C_{xy}.
$$
$Q$ is the quantum XOR value (Tsirelson's vector characterization), also the correlator support function of macroscopic locality. Indeed a first-level Gram system supplies unit sign vectors and, in reverse, one can put an extra unit vector perpendicular to them and take half its sum and difference with each sign vector as unbiased outcome vectors. The allowed behaviors in $B$ are nonsignalling and pass either all optimized quadratic tests or all actual single-copy channel tests. Alice has $m$ settings. The bounds below apply to both choices. Let $D_m$ be the supremum of $B(G)/Q(G)$ over $d,G$.

Use two scalar functions on $x\ge0$:
$$
 g(x)=(x-1)_+^2+\int_1^{\max(1,x)}(x-u)^2 e^{(u^2-1)/2}\,du,
 \qquad \rho(x)=2\int_0^x e^{v^2/2}\int_0^v e^{-u^2/2}\,du\,dv .
$$
Let $g(a_m)=m$ and $\rho(b_m)=m$. Both positive roots are unique.

**Theorem.** For $m\ge 2$,
$$
 \frac{\sqrt m}{a_m}\ \le\ D_m\ \le\ \frac{\sqrt m}{b_m}.
 \tag{1}
$$
Every fair binary behavior with $\max |C_{xy}|\le 1/a_m$ passes even the full channel tests. For any $m$ by $d$ sign matrix $H$ with $HH^t=dI_m$, its normalized game $G=H/(md)$ has
$$
 Q(G)=1/\sqrt m,\qquad 1/a_m\le B(G)\le 1/b_m .
 \tag{2}
$$
In particular this applies to $m=d=2^n$, $H_{xy}=(-1)^{x\cdot y}$. In the square Walsh case one can impose the tests with either party as sender, simultaneously. For arbitrary $m$ one can take all $2^m$ sign columns for the one-way lower bound. As $m\to\infty$,
$$
 \begin{aligned}
 b_m^2&=2\log m+\log\log m-\log\pi+o(1),\\
 a_m^2&=2\log m+3\log\log m+1+\log 2+o(1).
 \end{aligned}
 \tag{3}
$$
Hence $D_m\sim\sqrt{m/(2\log m)}$ and the Walsh bias is asymptotic to $1/\sqrt{2n\log 2}$. These are leading equivalents. No exact finite optimum or common next term is claimed.

The estimates are useful at finite size as well. For $n=16$ they give $0.17758<B(G)<0.20674$, compared with the sufficient choice $1/\sqrt{e(2\log m-1)}$ and the upper bound $1/\sqrt{n+2}$ in the discussion of BO (14). See `check.py` for rational enclosures. Already for $m=16$, $C=0.31H$ is allowed and exceeds the quantum bias $1/4$.

## 2. A dual form with a terminal maximum

We give details to specify precisely which optimizations enter. Consider all finite probability trees with trivial initial field and one symbol revealed per step. Index the filtration by $j=0,\ldots,N$. For a deterministic schedule $y_j$ and real martingale differences $\xi_j$, put
$$
 Z=\sum_j C_{\cdot y_j}\xi_j,\qquad
 \mathbb E\|Z\|_\infty^2\le\sum_j\mathbb E\xi_j^2 .
 \tag{4}
$$
For a fair box $P(a,b|x,y)=(1+ab C_{xy})/4$, passing all weak tests is equivalent to (4) for every such choice. The condition also suffices for full single-copy IC. For necessity for a general box one can first make both outputs fair, keeping $C$, by a shared simultaneous random sign. Indeed the set passing a family of tests is convex: for each fixed encoding strategy and channel the transmitted mutual information is concave in the input distribution and the retrieval terms are convex in the conditional output laws at fixed database. For a full-support weak channel the gap at zero and its linear term vanish, so this also works for the quadratic test. Local relabeling preserves the sets. This use of symmetrization and the fair-output passage to full IC follow BO (3)–(11). Here is a derivation including the dual step.

Let $X=h(R)e_{x(R)}$ be any real one-coordinate leaf, $V_j=\mathbb E[X|\mathcal F_j]$, $\ell_y(v)=C_{\cdot y}\cdot v$. Weak IC implies
$$
 \sum_j\mathbb E\,\ell_{y_j}(V_j-V_{j-1})^2\le\mathbb E\|X\|_2^2 .
 \tag{5}
$$
Take the channel input to encode $(R,A)$ and the output $z=\pm1$ to have probabilities $(1+\varepsilon z A h(R))/2$. It has full support near zero. The output alone is independent of $R$ and the conditional mean of Bob's sign given $R,z$ is $\varepsilon z\ell_{y_j}(X)$. The entropy deficit
$$
 F(t)=\tfrac12((1+t)\log(1+t)+(1-t)\log(1-t))
$$
is $t^2/2+O(t^4)$. Expanding the information gain from revealing entry $j$ at fixed $z$ gives half the expected square increment times $\varepsilon^2$ by orthogonality. The channel cost has quadratic coefficient $\mathbb E h^2/2$. Finite trees are joint laws of lists, including trees with dummy entries.

For such leaves and differences,
$$
 \mathbb E X\cdot Z=\sum_j\mathbb E[\xi_j\ell_{y_j}(V_j-V_{j-1})].
$$
Given (5), choose $X=Z_i e_i$ on each leaf with $i$ the first maximizing coordinate of $|Z|$. Cauchy–Schwarz proves (4), including the zero case. Given (4), choose $\xi_j=\ell_{y_j}(V_j-V_{j-1})$ and use $|X\cdot Z|\le\|X\|_2\|Z\|_\infty$ for a one-coordinate leaf to get (5). This step is what allows a *stopping decision* in a converse, although Bob never receives any prefix.

For completeness define $r(v)^2$ as the infimum of the right side minus the left side of (5) over trees rooted at $V_0=v$. It is finite (split into coordinate leaves), nonnegative, even and two-homogeneous. For fixed $y$, splitting first into two child roots with setting $y$ and grafting near optimizers proves convexity of $r^2-\ell_y^2$ by the variance identity. The two schedules can be concatenated, inserting deterministic dummy symbols in the inactive branch. Thus $r^2-\ell_y^2$ is nonnegative by evenness, and both $r$ and $r_\perp=(r^2-\ell_y^2)^{1/2}$ are seminorms by convexity of their unit balls. Constant leaves give $r(e_x)\le1$.

On $r(v)\le1$, $F(r(v))-F(\ell_y(v))$ is convex. To recall BO's argument, integrate $-\log(1-u^2t^2)/(2u^2)$ for $0<u<1$ to obtain $F(t)$ (expand in powers). In the difference the log argument becomes $1-u^2r_\perp^2/(1-u^2\ell_y^2)$. The quotient without $u^2$ in the numerator is the supremum over $q\ge0$ of $2q r_\perp-q^2(1-u^2\ell_y^2)$. It is convex, and the negative log of one minus $u^2$ times that quotient is convex increasing in the quotient. Endpoints follow by continuity.

Condition on each received symbol $z$ of positive probability. With this posterior law take $h(R)=\mathbb E[A|R,z]$. The channel cost for deterministic encoding is $I(R,A;z)$ with the output now viewed as random, and the chain terms from the output alone sum to $I(R;z)$. The remaining cost is the average of $F(h)$ by fairness. For request $j$ at this symbol, the additional information from Bob's sign is the expected increase of $F(\ell_{y_j(z)}(V_j))$ from the preceding prefix, with the same setting in both terms. The convex difference bounds it by the increase of $F(r(V_j))$. These bounds telescope to at most the average of $F(h)$. All posterior vectors lie in the unit ball by the leaf bound. Independent strategy coins can be frozen and the results mixed by concavity of the gap as above. Unused information can be retained for the bound. This proves the assertions concerning (4).


## 3. Sufficient bound via a common clock

Assume $|C_{xy}|\le 1/a_m$ and put $S=a_m C$. A finite difference tree as in (4) can be realized sequentially by Brownian increments. At a node partition the children into two groups and run a fresh scalar standard Brownian motion from the parent conditional mean of the next difference until it hits one of the two conditional means. The exit probabilities are the group weights by optional stopping, and the expected duration is the conditional variance of this two-valued step by the square martingale. These statements follow first by stopping at a bounded time and then taking limits, since the stopped positions are bounded. For coinciding means use a free independent coin at duration zero. Continue the binary subdivision to the actual child, retaining its label for future steps. All increments of this subdivision use the same vector $S_{\cdot y_j}$. By variance decomposition the expected total time is $\mathbb E T=\sum_j\mathbb E\xi_j^2$. Concatenating independent Brownian pieces gives a continuous vector martingale $Y$ starting at zero with terminal value distributed as $a_m Z$ and $d[Y_i]_t\le dt$ up to $T$. It need not have independent coordinates. Only finite trees are needed here.

Extend $g$ evenly. It is $C^1$ with locally absolutely continuous derivative, convex and zero for $|x|\le1$. For $x>1$, $g'''=2e^{(x^2-1)/2}$ and the data at $1+$ are $0,0,2$ for $g,g',g''$. Differentiating gives
$$
 g''-xg'+2g=2 \quad(x>1).
$$
Consequently $(t+\eta)g(Y_i(t)/\sqrt{t+\eta})$ has drift at most one for every $\eta>0$ by Itô's formula. There is no derivative jump term. One may also smooth $g$ on compact sets before applying the formula: convolution preserves convexity and the differential upper bound up to a uniformly vanishing error from the coefficient $x$. Stop at bounded time and bounded positions, remove the bounds by Fatou using nonnegativity, and then take $\eta\downarrow0$. This yields
$$
 \mathbb E\,[T g(Y_i(T)/\sqrt T)]\le \mathbb E T
$$
with value zero when $T=0$. The map $s\mapsto g(\sqrt s)$ is convex since $xg''-g'\ge0$ on $x>1$ by monotonicity of $g''$ there. The supporting line at $s=a_m^2$ gives for any vector $w$
$$
 \|w\|_\infty^2\le a_m^2+
 \frac{2a_m}{g'(a_m)}\bigg(\sum_i g(w_i)-m\bigg).
$$
Take $w=Y(T)/\sqrt T$, multiply by $T$ and average. This gives (4). It proves the box guarantee, with no constraint on the number of Bob settings.

## 4. A necessary stopped Gaussian inequality

Fix any column probability law $q$. Write $A=C\,{\rm diag}(\sqrt q)$. For a standard Brownian vector $W$ of dimension $d$ define
$$
 \mathcal N(A)^2=\sup_\tau
 \frac{\mathbb E\|A W(\tau)\|_\infty^2}{\mathbb E\tau},
 \tag{6}
$$
where stops on deterministic finite grids, adapted to the grid observations, with positive mean suffice. The expression is finite by the coordinate square martingales. Extra zero columns do not change it: condition on the entire independent extra path, allowing zero-mean stops with zero numerator. It is invariant under orthogonal rotations of the driving space and under permutations and sign changes of rows. It is a seminorm by the triangle inequality for each fixed stop.

**Claim.** For any allowed $C$, $\mathcal N(A)\le1$.

First use only grid decisions measurable in finite partitions of past observations. In a live interval of length $\Delta$, reveal the independent coordinates of the normal increment successively as entries, using settings $1,\ldots,d$ in that order. Set $\xi_j$ to the corresponding normal increment times $\sqrt{q_y}$ and the indicator that the interval is live. Hence the total expected squared cost is $\mathbb E\tau$, and the terminal transform is $AW(\tau)$. All settings are fixed in advance. For rigor replace every scalar normal increment by its conditional mean in an increasing sequence of finite interval partitions generating its Borel field (including tail bins). Use the **bin labels** for the database. Decisions may use all previously observed bins at completed grid times. For any grid stopping rule its finitely many decision events can be approximated in probability by such past-bin events, by conditional expectation and thresholding at $1/2$. Stop on the first affirmative decision, forcing the last stop. The probability of disagreement tends to zero by a union bound. The transformed sums converge in $L^2$ by convergence of the conditional means in $L^2$ and absolute continuity of the integral of each squared increment on the disagreement event. Costs converge as well. Applying (4) before passage to the limit proves the claim. In particular, a strict violation of (6) produces a finite weak test by Section 2.

For the identity matrix of size $m$,
$$
 \mathcal N(I_m)\ge b_m . \tag{7}
$$
To prove this, use independent coordinates and $0<b<b_m$. Starting at time 1, stop at the first $t\ge1$ with $\|W(t)\|_\infty\ge b\sqrt t$, including an immediate stop. Call this time $\sigma$. On survival the normalized process $X(s)=e^{-s/2} W(e^s)$ lies in the cube of radius $b$ and has generator $L=\tfrac12(\Delta-x\cdot\nabla)$. Extend $\rho$ evenly, so $\rho''-x\rho'=2$. On the closed cube the product $V(x)=\prod_i(1-\rho(x_i)/m)$ satisfies
$$
 V\ge(1-\rho(b)/m)^m>0,\qquad LV=-\frac V m\sum_i\frac1{1-\rho(x_i)/m}\le -V .
$$
Conditional on starting inside, stop $e^s V(X(s))$ at exit or $s=k$. The expected value is bounded by its initial value at most one. Thus $\mathbb E\sigma<\infty$ by monotone convergence of the truncated times. Starting outside costs just one.

To stay within (6), first cap at a deterministic $K>1$, then observe at nested grids containing 1 and $K$ and stop at the first detected crossing or the cap. These stops converge to $\sigma\wedge K$ almost surely. At an interior first contact a hitting coordinate passes strictly outside arbitrarily soon by the strong Markov property and immediate Brownian oscillation against a boundary with bounded derivative (or equivalence with drifted Brownian motion on a short interval). Continuity then gives detection on fine grids. The square of the maximum up to $K$ is integrable by the $L^2$ maximal inequality. Now let $K$ increase. The coordinates at $\sigma\wedge K$ converge in $L^2$ by the square martingale and $\mathbb E\sigma<\infty$. Hence the ratio in (6) is at least $b^2$, since at $\sigma$ the squared maximum is at least $b^2\sigma$. Letting $b\uparrow b_m$ proves (7). This argument uses no infinite database.

## 5. From one game to the optimal XOR ratio

For arbitrary $G$, the vector program defining $Q(G)$ is a Gram SDP with diagonal bounded by one. Its dual minimizes $(\sum_i\lambda_i+\sum_j\mu_j)/2$ over
$$
 \begin{pmatrix}{\rm diag}(\lambda)&-G\\-G^t&{\rm diag}(\mu)\end{pmatrix}\succeq0 .
$$
A small positive identity gives strict primal feasibility. At a dual optimum the sums are equal by reciprocal rescaling, so each equals $Q(G)$. Divide by this value and write $p=\lambda/Q(G)$, $q=\mu/Q(G)$. The block inequality gives
$$
 G=Q(G)\,{\rm diag}(\sqrt p)\,D\,{\rm diag}(\sqrt q),\qquad \|D\|_{\rm op}\le1 .
$$
Zero diagonal entries have zero cross rows or columns and can be filled with zeros in $D$. This is the weighted factorization step (compare [Linial et al.](https://www.cs.huji.ac.il/~nati/PAPERS/complexity_matrices.pdf)).

Append the columns of $(I-DD^t)^{1/2}$ to $D$ to get orthonormal rows $u_i$, and append zeros to $A=C\,{\rm diag}(\sqrt q)$. Let $d_i=\langle u_i,A_{i\cdot}\rangle$. Choose the first $m$ directions in the driving space to be $u_i$. In this basis the first square block has diagonal $d_i$. Average over independent row signs, applying the same signs to the first $m$ columns. By the invariances and convexity in (6), the resulting diagonal with zero padding has $\mathcal N\le1$. On diagonal matrices $\mathcal N^2$ is a symmetric convex function of $(d_i^2)_i$ because the stopped payoff is a maximum of linear functions of these variables and we take a supremum over the same stops. Averaging all permutations and using (7) gives
$$
 1\ge\mathcal N({\rm diag}(d_i))^2\ge
 \frac{\sum_i d_i^2}{m}\mathcal N(I_m)^2
 \ge\frac{b_m^2}{m}\sum_i d_i^2 .
$$
Thus $|\langle G,C\rangle|/Q(G)=|\sum_i\sqrt{p_i}d_i|\le\sqrt m/b_m$.

For the sign games in (2), take Alice's vectors to be the standard basis and Bob's vectors to be the columns divided by $\sqrt m$. Conversely the average over $y$ of $\|\sum_x H_{xy}u_x\|^2$ is $\sum_x\|u_x\|^2\le m$ by row orthogonality. Cauchy–Schwarz gives the matching quantum upper bound. Section 3 supplies the fair behavior $C=H/a_m$. This proves (1)–(2).

Finally $\rho(x)\sim\sqrt{2\pi}e^{x^2/2}/x$ by its integral or l'Hôpital's rule. Three integrations of $g'''$ give $g(x)\sim 2e^{(x^2-1)/2}/x^3$ by the same rule. Taking logs and using first $a_m^2,b_m^2\sim2\log m$ proves (3). In particular the sufficiency and converse constants match at leading order across all XOR games, although the two boundaries in (3) still differ.

This result concerns one use and binary correlator objectives. It gives no characterization of tests under arbitrary wirings of multiple copies or of the full set for biased marginals.

