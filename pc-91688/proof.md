# The sharp planar upper bound for directed last passage on a Gaussian branching random walk

**Denis Titov (DTitovAI) · PC-91688**

**Theorem.** For the field and paths in [PC-91688](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91688), with $N=2^m$ and $m\ge1$,
$$
 \mathbb E L_N\le C N m^{3/4}
$$
with an absolute constant. Thus the extra $(\log\log N)^{3/4}$ in the upper bound of Shmalo [S, Theorem 1, Remark 3] can be removed. The lower bound from [S] already has this order. The answer to the displayed question is **yes**. The older exponent $1/2$ mentioned in the card title is not the sharp exponent.

We retain the separation into horizontal and vertical lists in [S, §4.1]. The change is to interpolate **the cumulative number of columns below a height**. Interpolating these values at dyadic heights preserves the contributions from all coarser rows exactly. A height interval of size $H$ carrying horizontal length $w$ is refined according to $w^{3/4}H^{1/4}$. A variable-length description of its subdivision, with a precision depending on the refinement stage, pays for large departures from equal splitting only where they occur. Sections 6 and 7 then treat two other questions from the same source, for fixed higher dimensions and for the planar Dirichlet Gaussian free field.

## 1. Exact coefficients

For a nondecreasing list $0\le y_0\le\cdots\le y_{N-1}<N$ of integers, put
$$
 f(a)=\#\{i:y_i<a\}\qquad(0\le a\le N,\ a\text{ integer}).
$$
Thus $f(0)=0,\ f(N)=N$. The horizontal steps of a path give such a list, one height for each of the first $N-1$ columns, extended by repeating its last height. Vertical steps give the transposed construction. The final site and the two extensions cost at most $3\max_v |Y_v|$ in absolute value. The expected maximum is $O(m+1)$ by the Gaussian tail bound on $N^2$ variables of variance $m+1$. It suffices to bound the expected supremum of the absolute list score by $CNm^{3/4}$.

For any nondecreasing real-valued $g$ on the same integer grid, with the same endpoints, define the coefficient of a dyadic square $B=C\times[a,b)$ of side $r$ by
$$
 A_B(g)=|C\cap [g(a),g(b))|,
$$
where $C$ is a dyadic interval on the horizontal axis of length $r$ and bars indicate length. For $g=f$ this counts exactly the entries in the square, including all tie cases. Conversely the coefficients at side one determine the list. The list score is $\langle Z,A(f)\rangle$ with $Z$ the vector of independent labels, including side one. Write $\|\cdot\|$ for the Euclidean norm of coefficient arrays.

Here are two estimates for a row $[a,b)$ of height $r$. For two functions, let $u,u'$ be their respective increments on the row, and suppose the two lower endpoints differ by at most $e$ and likewise the two upper endpoints. Then
$$
 \sum_C (A_B(g)-A_B(g'))^2\le \min\{r(u+u'),4e^2\}.                  \tag{1}
$$
Indeed the absolute differences have sum at most $u+u'$ and also at most the length of the symmetric difference, bounded by $2e$. Each difference has magnitude at most $r$. In particular, over all rows of side $r\le H$ in a dyadic height interval of length $H$ with increments $w,w'$, a uniform endpoint error $e$ gives a squared bound $\min\{r(w+w'),4He^2/r\}$. Summing over these dyadic sides gives at most
$$
 C e\sqrt{H(w+w')},                                                   \tag{2}
$$
by summing the two geometric series on either side of their intersection. The estimate is also valid if that intersection lies outside the range, or one factor is zero.

## 2. The refinement tree and its budget

Write $H_I=|I|$, $w_I=f(b)-f(a)$ for a dyadic height interval $I=[a,b)$, abbreviated as $H,w$. For its left and right child masses put $d_I=|w_L-w_R|/w$ if $w>0$, zero otherwise. Use
$$
 W_I=w^{3/4}H^{1/4},\qquad
 \sum_{H_I>1} d_I^2\sqrt{w_I H_I}\le 8N .                         \tag{3}
$$
For the inequality, the sum of $\sqrt{wH}$ on the two children equals the parent value times $(\sqrt{1+d}+\sqrt{1-d})/2$ when $w>0$. Its square is $(1+\sqrt{1-d^2})/2\le 1-d^2/4$, so the factor is at most $1-d^2/8$. The differences telescope from the root. On each height generation both total mass and total height are $N$, so $\sum_{H_I>1}W_I\le mN$ by Hölder, and $\sum_{H_I>1}w_I=mN$.

At stage $j=0,\ldots,m$ let $K=N2^{-j}$. Starting at the root, split exactly when $H>1$ and $W_I>K$. Let $P_K$ be the piecewise linear interpolant of $f$ at the resulting knots, evaluated at integer heights. It is monotone. $P_N$ is deterministic and $P_1=f$, since any mass on a leaf of height greater than one at $K=1$ must be zero by integrality. The trees are nested because each child's $W$ is at most $2^{-1/4}$ times its parent's.

For $K<N$ the splits newly made from $2K$ to $K$ have $K<W_I\le2K$. A chain contains at most four such intervals. Perform these splits in at most four rounds, taking disjoint intervals in each round. One split preserves the endpoints and changes values by at most $wd_I/2$. Rows coarser than the interval are unchanged since no such grid point is strictly inside it. At finer sides the changes for disjoint intervals use disjoint square coordinates. Thus (2), orthogonality within a round and Cauchy–Schwarz over rounds give
$$
 \|A(P_K)-A(P_{2K})\|^2\le C\sum_{I\ {\rm newly\ split}} d_I W_I^2 .
$$
Divide by $K$ and sum over stages. Each split is new once, and (3) gives
$$
 \sum_{K<N}\frac{\|A(P_K)-A(P_{2K})\|^2}{K}
 \le C\sum_{H_I>1} d_I W_I
 \le C\left(\sum_I d_I^2\sqrt{w_I H_I}\right)^{1/2}
       \left(\sum_I w_I\right)^{1/2}
 \le CN\sqrt m.                                                       \tag{4}
$$
Here and below sums containing $d_I$ range only over nonsingleton intervals.

## 3. Rounding, including rows across knots

Choose the dyadic number $\lambda=2^{-\lceil(\log_2 m)/2\rceil}$, so $1/(2\sqrt m)<\lambda\le1/\sqrt m$. At stage $K$ round every knot value down to a multiple of $e=\lambda K$, then interpolate, giving $Q_K$. The endpoints are unchanged, order is preserved and the uniform error relative to $P_K$ is at most $e$. We have $Q_N=P_N$ and $Q_1=f$.

Every dyadic row interval is either contained in a leaf (including equality), or is itself an internal node of the tree. For the former rows, apply (2) on each leaf and sum. The total increments for each interpolant are $N$ and the total height is $N$, giving at most $CeN$ by Cauchy–Schwarz. For the latter rows use (1), once per internal node. With $b_K$ the number of internal nodes, this proves
$$
 \|A(P_K)-A(Q_K)\|^2\le C(eN+e^2 b_K).
$$
For all dyadic stages,
$$
 \sum_K K b_K=\sum_{I:H_I>1}\ \sum_{K<W_I} K\le2\sum_{I:H_I>1}W_I\le 2mN.
$$
Consequently the sum of the rounding bounds divided by $K$ is $O(N\sqrt m)$. Together with (4), using the squared triangle inequality on the three differences at stages $K,2K$, this yields
$$
 \sum_{K<N}\frac{\|A(Q_K)-A(Q_{2K})\|^2}{K}\le CN\sqrt m .              \tag{5}
$$

## 4. How many bits the rounded functions need

Given the stage, describe the full binary tree in preorder with one bit per node for leaf or split. The root endpoints are known. At every split store the rounded midpoint in units of $e$, **relative to the floor of the mean of the two already rounded endpoint integers**. The resulting signed integer $z$ satisfies
$$
 |z|\le 3+\frac{w_I d_I}{2\lambda K}.
$$
Indeed the unrounded midpoint differs from the mean of the endpoint values by $w_Id_I/2$. A sign bit and the binary expansion of $1+|z|$ prefixed by its length in unary form a prefix code. Recursing reconstructs the knot values and hence $Q_K$. Thus a prefix description of length $\ell_K$ satisfies
$$
 \ell_K\le C\left(1+b_K+\sum_{I\ {\rm split\ at}\ K}
                      \sqrt{\frac{w_I d_I}{\lambda K}}\right),           \tag{6}
$$
since $\log(1+x)\le C\sqrt{x}$. The sum includes every internal node of the stage, not just new ones.

Summing (6) with weight $K$ and using $\sum_{K<W}\sqrt K\le C\sqrt W$ gives
$$
 \sum_K K\ell_K\le CmN+C\lambda^{-1/2}\sum_{I:H_I>1}\sqrt{W_I w_I d_I}
             \le CmN .                                                  \tag{7}
$$
For the last step, write the summand as $(d_I^2\sqrt{w_I H_I})^{1/4} w_I^{3/4}$. By Hölder and (3) its sum is at most $(8N)^{1/4}(mN)^{3/4}$, and $\lambda^{-1/2}\le C m^{1/4}$.

## 5. One Gaussian maximum over coded differences

For $1\le j\le m$, concatenate a unary code of $j$ of length $j+1$ and the two prefix descriptions at $K$ and $2K$. With $N$ fixed this is a prefix code and determines
$$
 V_{f,j}=A(Q_K)-A(Q_{2K}),\qquad
 p_{f,j}=j+1+\ell_K+\ell_{2K}.
$$
By (7), $\sum_{j=1}^m K p_{f,j}\le CmN$ for every list. Many lists may use the same string. Take one copy per distinct string of the ratio
$$
 \frac{|\langle Z,V_{f,j}\rangle|}{\|V_{f,j}\|\sqrt{p_{f,j}}},
$$
setting the ratio to zero for zero vectors. The maximum $R$ has bounded mean independent of $m$. Indeed, for $u\ge2$ its upper tail is at most
$\sum_{\rm strings}2\exp(-u^2 p/2)\le 2\exp(-u^2/4)$
by $p\ge1$ and Kraft's inequality $\sum 2^{-p}\le1$. There is no independence assumption between strings.

For every realization, telescope from the deterministic $Q_N$ to $Q_1=f$. Simultaneously for all lists, by Cauchy–Schwarz and (5),
$$
 |\langle Z,A(f)-A(Q_N)\rangle|
 \le R \left(\sum_j K p_{f,j}\right)^{1/2}
       \left(\sum_j \|V_{f,j}\|^2/K\right)^{1/2}
 \le C R N m^{3/4}.
$$
Finally the squared norm for $Q_N$ is at most $\sum_r r N\le2N^2$ since at each side $r$ the coefficients are nonnegative, at most $r$, and sum to $N$. Its expected absolute score is therefore at most $\sqrt{2}N$. Taking expectations and applying the list reduction proves the theorem, with no small-scale truncation or extra logarithm.

## 6. Additional result for any fixed dimension

**Theorem ([S, §5, question 2]).** For the analogous directed last passage through dyadic cubes for every fixed $d\ge 2$, with or without the single-site level,
$$
 c_d N m^{3/4}\le \mathbb E L_N^{(d)}\le C_d N m^{3/4}
$$
for all large $m$. The lower bound without the single-site level is [S, Theorem 2]. Adding independent centered labels cannot reduce the mean maximum, by conditioning on the other labels and using their maximizing path.

For the upper bound group the steps according to which coordinate increases. For one group there are $N-1$ steps. Indexed by that coordinate, the other $s=d-1$ coordinates of the starting vertices form $s$ nondecreasing lists. Extend each by repeating its last value. The $d$ extensions and one final site cost at most $(d+1)\max_v |Y_v|$, of expectation $O_d(m+1)$. We may maximize independently over the lists in each group.

Encode their cumulative functions $g_1,\ldots,g_s$ as before. The coefficient for a cube with first interval $C$ in the direction of the step and other intervals $[a_i,b_i)$ is
$$
 \left|C\cap\bigcap_{i=1}^s [g_i(a_i),g_i(b_i))\right|.
$$
This is exact for the original lists since their indices are aligned. When changing only $g_i$, at a fixed side $r$ the other intervals together with the column intervals partition $[0,N)$ up to empty pieces. In fact each of the other coordinate partitions consists of consecutive intervals with common endpoints, including for rounded functions. Their common refinement cuts each interval of coordinate $i$ into pieces of length at most $r$. Hence for a row of coordinate $i$ the sum of absolute changes over the other indices and columns is still at most the length of the symmetric difference of its old and new intervals, and (1) holds unchanged. In particular every estimate through (5) for a change in one coordinate is uniform in the fixed values of the other functions. Omitting a level only decreases the squared norms.

To pass from the full tuple at $2K$ to that at $K$, change one coordinate at a time. The squared norm is at most $s$ times the sum of the squared norms of these changes. The proof of (5) applies to each coordinate even if the other functions vary between stages, because the same scalar upper bounds just proved apply at every stage. Concatenate all $s$ descriptions per stage, multiplying the bound in (7) by $s$. The coarse coefficients still have sum $N$ and maximum at most $r$ at each side. Section 5 now gives the assertion.

## 7. Additional result for the planar Dirichlet Gaussian free field

**Theorem ([S, §5, question 4], Dirichlet version).** On the same planar square replace the weights by the discrete Gaussian free field with zero boundary values outside the square. Then for sufficiently large $m$ the mean of the same directed maximum is between $cNm^{3/4}$ and $CNm^{3/4}$. This also holds if the outermost sites themselves are pinned to zero. Fixed normalizations of the field change constants only.

Use the convention in which the inverse covariance is the Dirichlet graph Laplacian. With $u$ zero on pinned sites and outside, let $\mathcal E(u)=\sum_{x\sim y}(u(x)-u(y))^2$ over unordered nearest-neighbour edges. For a linear statistic of the field $\Phi$ with coefficient vector $\mu$,
$$
 \operatorname{Var}\langle\mu,\Phi\rangle
   =\sup_{\mathcal E(u)>0}\frac{\langle\mu,u\rangle^2}{\mathcal E(u)} .    \tag{8}
$$
This is Cauchy–Schwarz for the positive definite Dirichlet matrix on the free sites, with equality by applying the inverse to the restricted coefficient vector. It gives the squared norm for Gaussian comparison and chaining.

### 7.1 Upper bound

Take horizontal steps and use their heights **directly** as a nondecreasing function $f(i)$, $1\le i\le N-1$, in columns $i-1$. Set the two extra endpoints $f(0)=0,\ f(N)=N$. For any interpolant $g$ let $X_g$ be the sum of field values at these $N-1$ columns, at heights $g(i)$ clipped to $[0,N-1]$ and linearly interpolated between lattice sites. By vertical telescoping in each column,
$$
 \mathbb E (X_g-X_{g'})^2\le\sum_{i=1}^{N-1}|g(i)-g'(i)|.                  \tag{9}
$$
Indeed the difference when tested on $u$ is a sum of vertical edge gradients times signed fractions of edges, each of modulus at most one. The sum of the squares of these fractions is at most the right side. Apply Cauchy–Schwarz and (8). The same test from the fixed zero site just below each column gives $\operatorname{Var} X_g\le N^2$.

Use §§2–5 with $W_I=\sqrt{w_I H_I}$ instead. The concavity inequality (3) is unchanged. Children now have $W$ at most $2^{-1/2}$ times the parent's, and $P_1=f$ as before. In (9) the area cost of a single split is at most $d_I w_I H_I=d_I W_I^2$. Costs over successive splits add by the triangle inequality for the right side of (9). Consequently the unrounded squared Gaussian distances divided by $K$ sum to at most $C\sum d_I W_I\le CN\sqrt m$ by (3) and $\sum W_I\le mN$. Rounding costs at most $N\lambda K$ in (9) per stage. This gives (5) for the new Gaussian norm. The code in (6) is unchanged. For (7) use
$$
 \sum_I\sqrt{W_I w_I d_I}
 \le \left(\sum_I d_I^2 W_I\right)^{1/4}
     \left(\sum_I W_I^{1/3}w_I^{2/3}\right)^{3/4}
 \le C N m^{3/4}
$$
by Hölder twice. Hence §5 applies to these centered Gaussian sums. Sum the two directional bounds. The final site has mean zero, being common to all paths.

### 7.2 Lower bound

Use the tent geometry of [S, §3], now with an auxiliary Gaussian process on signs. We give the comparison because the free field has no independent cube labels.

Let $B$ be the smallest dyadic integer at least $256\sqrt m$, let $a=16/B$, and use consecutive generations $j=0,1,\ldots$ for which $D=N16^{-j}$ and $r=D/B\ge4$. There are between $cm$ and $m$ generations for large $m$. Start with $g(x)=x$ on $[0,N]$. At generation $j$ the current function is affine on each of the aligned intervals $I=[p,p+D]$. If its slope on $I$ is in $[1/2,3/2]$, call the interval active and add
$$
 \sigma_I a\min(x-p,p+D-x),\qquad \sigma_I\in\{-1,1\}.
$$
Otherwise leave it unchanged. The signs may be specified on all potential intervals, ignoring inactive ones. The slope stays between $3/8$ and $13/8$. As the derivative of each tent has integral zero on its interval, at every stage $\int_0^N(g'-1)^2\le ma^2N\le N/64$. Thus the active length is at least $15N/16$ per generation. Each interval depends for activity only on its earlier ancestors.

For the final function $F$ set $f_i=\min(N-1,\lfloor F(i)\rfloor)$, $0\le i\le N$. In column $i=0,\ldots,N-1$ visit the sites from $f_i$ to $f_{i+1}$ inclusive in increasing order, taking one right step to the next column except at the end. These are admissible paths. Denote their field sums by $X_\sigma$.

With independent standard normals $G_I$ on all potential intervals define
$$
 Y_\sigma=\sum_{I\ {\rm active\ for}\ \sigma}\sigma_I\sqrt{Dr}\,G_I .
$$
Choose signs by the signs of $G_I$. Activity is independent of the current variable, so taking expectations gives
$$
 \mathbb E\max_\sigma Y_\sigma
 \ge c\sum_j N/\sqrt B\ \ge c' N m^{3/4}.                              \tag{10}
$$

Fix two sign arrays and take the first **active** disagreements along the branches, ignoring signs that did not affect the construction. These intervals have disjoint interiors. Outside their subtrees the coefficients agree. At depth $l$ below one such interval there are $16^l$ potential descendants, each having $D'r'=Dr/16^{2l}$. Therefore
$$
 \mathbb E(Y_\sigma-Y_\tau)^2\le C\sum_{I\ {\rm first}}Dr .                 \tag{11}
$$

For each first disagreement use the common line $g$ on $I$ immediately before the split. Take the function on lattice sites
$$
 u_I(x,y)=r\,\psi((x-p)/D)\,\chi((y-g(x))/r),
$$
zero outside $I$ in the first coordinate. Use continuous piecewise linear cutoffs between zero and one. Take $\psi=1$ on $[3/8,5/8]$, zero off $[1/4,3/4]$, and $\chi=1$ on $[2,10]$, zero off $[1,11]$, interpolating linearly across the two gaps in each case. This test is supported away from the boundary. On the central half the common line is at distance at least $3D/32$ from heights $0,N$ by the global slope bound, and $11r\le 11D/256$. The differences across edges are bounded by an absolute constant since the slope is bounded and $r/D\le1$. At most $CDr$ edges meet its support, so $\mathcal E(u_I)\le CDr$.

On the central half the current tent height is between $4r$ and $8r$, and all later tents change a value by at most $8r/15$. In column $i$ the lowest visited height is at least $F(i)-1$, and the highest is at most $F(i)+13/8$. For the positive sign all these sites are between $g(i)+2r$ and $g(i)+10r$ since $r\ge4$. For the negative sign all are below $g(i)$. The positive path collects at least $Dr/4$ from this test and the negative path collects zero. This uses only common data and remains true for arbitrary later signs.

Sum the tests, choosing each sign so the difference in path evaluations is positive. The supports are disjoint in the first coordinate, and an edge meets at most two supports. Thus total energy is at most $C\sum_{\rm first}Dr$ while the difference of the two path sums evaluated on the test is at least $\sum_{\rm first}Dr/4$. Formula (8) gives
$$
 \mathbb E(X_\sigma-X_\tau)^2\ge c\sum_{\rm first}Dr
 \ge c'\mathbb E(Y_\sigma-Y_\tau)^2 .
$$
With no first disagreement both sides vanish. The finite Gaussian comparison inequality of Sudakov and Fernique now yields $\mathbb E\max X_\sigma\ge\sqrt{c'}\,\mathbb E\max Y_\sigma$. For clarity, interpolate independent copies by $\sqrt t X+\sqrt{1-t}\sqrt{c'}Y$. Gaussian integration by parts for the smooth maximum $\beta^{-1}\log\sum_i e^{\beta z_i}$ gives derivative of its expectation equal to $\beta/4$ times the expected sum of the increment variance differences weighted by $p_i p_j$, where $p_i=e^{\beta z_i}/\sum_k e^{\beta z_k}$. This is nonnegative. Let $\beta$ increase to infinity. Equation (10) finishes the lower bound.

In fact the same order holds with probability tending to one. The Gaussian variance inequality bounds the variance of a finite maximum of linear Gaussian statistics by the largest individual variance (use the convex combinations of gradients of the smooth maximum). Each path has variance $O(N^2)$ by the vertical and horizontal telescoping tests above and a test from outside for the final site. Thus Chebyshev's inequality suffices.

## Sources and scope

* [S] Y. Shmalo, [The exponent of directed last passage on the planar branching random walk](https://doi.org/10.5281/zenodo.25550392), Theorems 1 and 2, Remark 3, §§4–5. The contribution here is the upper bound without the iterated logarithm. Neither the earlier lower bound nor the separation of the two lists is claimed as new.
* [PC-91688, original problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15750). For the earlier hierarchical model see S. Ganguly, V. Ginsburg and K. Nam, [Last passage percolation in hierarchical environments](https://arxiv.org/abs/2411.08018v3). The paragraph after their Theorem 4 discusses passage times for free fields. The Dirichlet comparison above and the higher-dimensional upper bound address separate questions of [S] beyond the planar card. We do not assert a limiting leading constant or resolve [S, §5, question 3] on thick points.
