# IV. Local regularity to all orders in a positive-time limit

Return to $a=1/N$ and $t=a^2s$. Assume (T) of the [statement](proof.md). We only need bounds near certain deterministic compact sets in the lift. Use maximum norm for boxes. No smoothness of the initial links is assumed.

## 1. Where the deterministic analysis applies

Let $F\subset\mathbb R^4$ be compact and coverable by $C_F r^{-2}$ cubes of radius $r$ for all small $r$. Fix $\epsilon>0$. First choose $K$ with $\Pr(E(t_*/a^2)>K)<\epsilon/2$. Use [Yu #4736, (19)](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-D11/proof.md) on that energy truncation, from $\tau/a^2-q^2$ to $\tau/a^2$, $q=\lfloor r/a\rfloor$, $r^2<\tau-t_*$, $r<1/32$. The expected maximum energy per cube of radius $q$, with the truncation indicator, is at most $CKr^4$. Cover $F$ with centers of spacing at most $r/32$ and round to vertices. Project the boxes to the torus. There are $O_F(r^{-2})$ of them even if projections overlap. Choose $r$ so that $C_F' K r^2<\epsilon/2$, absorbing the reciprocal smallness threshold. By Markov and Yu's (2), for all sufficiently fine meshes, with probability at least $1-\epsilon$,
$$
 |Q|\le C/r^2
 \quad\text{on }\ \mathrm{dist}(x,F)<r/8,\quad
 \tau-r^2/16\le t\le\tau . \tag{13}
$$
This includes all signed plaquettes since their positive representatives differ by bounded shifts. Constants may depend on the fixed geometry. In particular this argument does not require uniform small energy everywhere.

## 2. Interior differences on the mesh

Take a deterministic sequence satisfying (13) with fixed constants. On each strictly smaller cylinder, including its terminal slice, all fixed-order covariant spatial differences of $Q$ are bounded independently of mesh. Here is a localization proof. Let $A_k$ be the sum of squared norms of the full array of ordered differences of length $k$, including all signs. Suppose the claim is known through $k-1$ on a larger cylinder. For $B=A_k$, $L_0=\partial_t-\Delta$, [I, (3)–(5)](1-calculus.md) give
$$
 L_0 A_{k-1}\le C_k-B,\qquad
 L_0 B\le C_k(1+B_*)-A_{k+1}.
$$
The star allows shifts of a fixed number of steps depending on $k$. The highest differences enter the differentiated equation linearly.

Choose a fixed smooth cutoff $0\le\eta\le1$ equal to one on the desired set, vanishing near the bottom and spatial boundary of a closed intermediate cylinder. Maximize $\eta^2 B+J A_{k-1}$ there, with maximum $M$. Positive support has a fixed margin from the larger boundary. At a vanishing cutoff the bound is immediate. Where $\eta\le c_k a$ use $B\le C_k/a^2$ by the previous order. Otherwise take $c_k$ sufficiently large that every required shift has cutoff at least $\eta/2$, so $B_*\le4M/\eta^2$. At such a maximum the time derivative is nonnegative (from the left at the top) and the Laplacian is nonpositive.

In the product rule for $L_0(\eta^2 B)$, $|L_0\eta^2|\le C_k$. For a raw neighbor increment $\delta_\nu$, let $Z_\nu$ denote the square sum of the $D_\nu$ derivatives of the order-$k$ array. Then
$$
 |\delta_\nu\eta^2|\le C_k a\eta,\qquad
 |\delta_\nu B|\le 2a\sqrt{B Z_\nu}+a^2 Z_\nu .
$$
Thus the sum of absolute cross terms divided by $a^2$ is at most $\eta^2 A_{k+1}/2+C_k B$ by Young's inequality and a sufficiently large cutoff threshold $c_k$. At the maximum this yields
$$
 0\le C_k(1+M+B)+J(C_k-B).
$$
If $M>2J\sup A_{k-1}$ then $B\ge M/2$. Choose $J$ large compared to the fixed constants, obtaining a bound on $M$ in all cases. This proves the induction. For any finite order one can use as many nested cylinders as necessary within a fixed spare margin. The constants need not be uniform in the order.

## 3. Common frames at terminal time

Suppose $F$ contains the origin and is closed under coordinate prefixes, including partial segments. For $z\in F$ these are points $(z_1,\ldots,z_{i-1},u z_i,0,\ldots,0)$ for $0\le u\le1$. Maximum-norm tubes inherit this property. At time $\tau$ gauge by ordered coordinate paths from zero on the lift. Keep that frame change fixed in time. For positive directions put $A_i=(U_i-1)/a$ in this gauge, now using subscripts $i$ for link components, distinct from the square sums above. At time $\tau$, $A_i=0$ on $x_{>i}=0$. For $j>i$ on $x_{>j}=0$ both $j$ links in the $ji$ square are identity, hence
$$
 \partial_j^a A_i=Q_{ji} U_i,\qquad
 \partial_j^a f(x)=(f(x+j)-f(x))/a. \tag{14}
$$
Signed sums from coordinate zero through successive later axes give uniform bounds for $A_i$ on bounded smaller tubes. All prefix paths have bounded physical lengths there.

We give details for higher ordinary differences. If the $A_i$ have ordinary differences through order $l-1$ bounded, then every fixed covariant jet $X_I$ has ordinary differences through order $l$ bounded. Expand $\partial_i^a X_I$ as $D_i X_I$ minus $(\mathrm{Ad}_{U_i}-I)X_I(x+i)/a$. The last coefficient is a polynomial in $A_i,\overline A_i,a$ with no negative mesh powers. Use induction and the shifted product rule, including translated reverse links. The order-$l$ differences of $U_i$ are also bounded since $U_i=1+aA_i$ and a last ordinary difference costs at most $2/a$. To see the same for $A_i$ at the terminal slice, telescope (14) over $j>i$. Each term is a discrete integral in coordinate $j$ of $Q_{ji}U_i$ evaluated on $x_{>j}=0$. Earlier differences pass into the sum, a $j$ difference removes the sum, and later differences vanish. The integrands have bounded order-$l$ differences by the preceding estimates.

For earlier times in a smaller terminal strip, (1) of I gives
$$
 \partial_t A_i=\big(\sum_{j>0,\ j\ne i}D_{-j}\operatorname{Im}Q_{ij}\big)U_i.
$$
Integrate backwards from the terminal slice, first for order zero and then for ordinary differences of order $l$ using the same induction. The spatial order-$l$ right side again requires only order $l-1$ bounds on $A_i$. Fixed shifts fit by a spare margin. The time-independent gauge is important here.

Time derivatives of $X_I$ are bounded by the equation and two further differences. Consequently after subselection all fixed jets and connection coefficients converge locally uniformly on a common smaller tube up to $\tau$, using grid interpolation, Arzelà–Ascoli and diagonal extraction. Discrete summation along segments identifies the limits of ordinary differences as the ordinary derivatives, with continuity from the same bounds. More explicitly, ordinary differences of each order can be expressed using higher jets, the $A_i$ and their ordinary differences, whose time derivatives follow by the preceding equation. The limiting $A_i$ are imaginary. Forward covariant differences limit to $\nabla_i=\partial_i+[A_i,\cdot]$ and negative ones to $-\nabla_i$. The limiting array consists of covariant derivatives of the limiting curvature, as is also seen by expanding a square. The time-integrated equations pass locally to the limit. In particular each limiting jet satisfies
$$
 (\partial_t-\textstyle\sum_{i>0}\nabla_i^2)X_I=S_I^{\rm lim}
$$
with (4) of I. The assertions hold on compact subsets of an open spatial tube with a positive backward time margin.

## 4. Analytic propagation in the limit

Only now estimate growth with order. On a compact subregion the connection and its first spatial derivatives are bounded. For a backward parabolic cylinder of spatial radius $\rho$ and duration $\rho^2$ sufficiently small, at its top center one has
$$
 |\nabla X|\le C\left(\rho^{-1}\sup|X|
          +\rho\sup|(\partial_t-\textstyle\sum\nabla_i^2)X|\right). \tag{15}
$$
The same constant works for each individual jet. For ordinary heat, multiply by a cutoff equal to one on the inner half, zero near the bottom and sides, and apply the differentiated heat kernel representation. The undifferentiated source costs $C\rho$ by the integrable gradient norm $C/\sqrt t$. The time and second space cutoff derivatives cost $C/\rho$ after this integration. Write the term with a first derivative of $X$ as a divergence of $X$ times a cutoff derivative plus a second cutoff derivative term. The second kernel derivatives against the divergence are integrable away from the central spatial ball, with integrated norm bounded by scaling and Gaussian decay. This proves the ordinary estimate. For bounded lower order coefficients, maximize distance to the parabolic sides or bottom times the ordinary gradient on the cylinder (use the square root of the time margin). Apply the ordinary estimate there at half that distance. The neighboring gradient is at most twice that weighted maximum divided by the distance. The resulting term is absorbed for $\rho$ small. Bounded zeroth order and conversion back to $\nabla$ give (15).

In a fixed small cylinder let $M_k(d)$ be the largest norm of an individual order-$k$ jet at margin at least $d$ from the sides and bottom in parabolic distance. For $0<d\le d_0$ we claim
$$
 M_k(d)\le M H^k k! d^{-k}.
$$
Take $M\ge1$ large enough at order zero. Apply (15) to order $k-1$ with $\rho=d/(2k)$. At margin $d-\rho$, (4) of I and the induction bound give a source at most $C k^2 M^2 H^{k-1}(k-1)!(d-\rho)^{1-k}$. The homogeneous term costs $2Ck/d$ times the previous bound. Since $(d/(d-\rho))^{k-1}\le e$, one fixed $H$ large compared with $C(1+M d_0^2)$ suffices for every $k$. This proves the claim.

Along any coordinate prefix segment in direction $i$ at time $\tau$, $A_i=0$ identically on that coordinate line in the frame above. Repeated ordinary differentiation there equals repeated $\nabla_i$ on each jet. The factorial bounds on compact subsegments imply real analyticity there by Taylor's remainder, also for every fixed higher jet (a fixed shift of the factorial has the same positive radius after reducing it). This limited analyticity is all that is used.

[V. Determination from one site](5-recovery.md)
