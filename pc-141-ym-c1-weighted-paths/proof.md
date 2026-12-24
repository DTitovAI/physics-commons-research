# A two-moment bound for alternating updates of four-dimensional SU(2) lattice gauge fields

Denis Titov · Independent researcher · Physics Commons [PC-141, block YM-C1](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C1/)

## 1. Statement and dependencies

Let $E$ be the positive links of a periodic four-dimensional rectangular lattice with each period even and at least four. With one orientation of each elementary plaquette and product Haar probability $\sigma$, write
$$

## 4. Weighted paths and the fiber gap

Fix any deterministic path $i_0,\ldots,i_n$, allowing immediate returns. Starting at any input $z_0$, use successive kernels $z_l\sim\Pi_{i_l}(z_{l-1})$. For each prefix put
$$
 D_n=\prod_{l=1}^n b_{i_l}Q_{i_l}(z_{l-1})^2,\quad
 P_n=E D_n,\qquad M_n(j)=E[D_n u_j(z_n)],\qquad D_0=1.
$$
The index $j$ ranges over **all** sites of the next color. Put $\rho=y^2$ and $K_0=\max(1,b/\rho)/v$. We claim
$$
 P_n\le K_0\rho^n,\qquad M_n(j)\le v K_0\rho^n. \tag{6}
$$
Sufficient conditions, verified for every row, are
$$
 0<y,v<1,\qquad
 15s/8\le\rho,\qquad f_s(R)+6\lambda<1,
$$
$$
 b[1-f_s(R)+(11/2)\lambda b v/\rho]\le\rho,\qquad
 p(6s(1+5bv/\rho))\le v. \tag{7}
$$

For $n=0,1$ use $Q^2,u\le1$. Assume (6) for earlier steps. If $w=W_{i_n}/s<5$, then $P_n\le(15s/8)P_{n-1}$. Otherwise condition through $z_{n-2}$. The weight $D_{n-1}$ is already measurable before drawing $z_{n-1}$. Apply (5) with $\ell=i_{n-1}$. For each of the previous fields,
$$
 E[D_{n-1}u_j(z_{n-2})]\le b M_{n-2}(j).
$$
This discards just the last squared response by bounding it by one, without factoring the expectation. Thus
$$
 \frac{P_n}{K_0\rho^{n-1}}\le
 \frac{3sw}8\left[1-f_s(R)+\lambda(6-w)+(11/2)\lambda b v/\rho\right].
$$
The right side is increasing on $[5,6]$ by (7). Substitution of 6 proves the mass bound.

Next, conditional on $z_{n-1}$, the second moment of $h_j(z_n)$ is at most
$$
 W_j+5\sum_{l\sim j}a_{jl}^2 u_l(z_{n-1}).
$$
The diagonal uses the unit ball. For each off-diagonal pair use conditional independence and twice the scalar product bounded by the two squared means. Each site occurs five times, with $m_6\le m_4$ at the ball. Multiply by $D_n$, measurable before refreshing $z_n$. Use the new bound on $P_n$ in the diagonal and $D_n\le bD_{n-1}$ only in the cross terms. This gives
$$
 E[D_n|h_j(z_n)|^2]/(K_0\rho^n)\le 6s(1+5bv/\rho).
$$
Under the weight $D_n/(K_0\rho^n)$ the mass is at most one. Complete it by an atom at squared field zero. Since $p(0)=0$, Jensen for the increasing concave function $p$ proves the second part of (6). This closes both bounds without an independence assumption across updates.

To iterate (1), bound the terminal $g_{i_n}$ by its supremum. Write each coefficient $(3/8)a_{ij}^2$ as $b_i$ times the reverse transition probability $a_{ij}^2/W_i$ from $i$ to $j$. If $W_i=0$, take any probabilities since the weight is zero. For each fixed endpoint these reverse path probabilities sum to one. The bound for each path holds uniformly over initial inputs. Taking suprema and then summing over starting sites therefore yields
$$
 \sum_j\sup g_j(T^{[n]} f)\le K_0\rho^n\sum_i\sup g_i(f)
$$
for the alternating expectations. In fixed finite volume the oscillation is bounded by the product-ball diameter times the gradient bound. Thus on centered smooth restrictions $\|(T^*T)^m f\|_2\le C(f,\Lambda)\rho^m$. By density of centered polynomial restrictions and the spectral theorem, the norm of the positive operator $T^*T$ there is at most $\rho$. Otherwise a test with spectral mass above $\rho+\epsilon$ violates the bound. The diameter disappears before taking any volume limit.

Maximal correlation of the two colors is at most $y$. On centered functions the sum of projections onto the two colors has norm at most $1+y$ by bounding the squared norm of the addition map from their direct sum. Hence $(1-y)\operatorname{Var}_{\nu_Y}f$ is bounded by the sum of expected variances conditional on each color. Tensorizing the one-spin gap gives
$$
 \operatorname{Var}_{\nu_Y}f\le C_F\nu_Y|\nabla_F f|^2,\qquad C_F=1/(3(1-y)).
$$

## 5. Marginal estimate beyond 0.70

Let $D$ now denote the nonbacktracking matrix on directed fiber edges, $C_l=\max_e(D^l)_{ee}$, $c=m_4(a)$ and $\kappa=3/4$. For $Z(Y)=\int e^S d\sigma_F$ we use the marginal criterion of Z §5. Its inputs are
$$
 12\sum_l C_l t^l\le A,\quad 12\sum_l l C_l t^l\le B_0,\quad
 c e^{\kappa A}\le t<1/5,\quad\kappa B_0<1.
$$
Its conclusions are single-base-link oscillation of $\log Z$ at most $4A$ and Hessian operator norm at most $H=4B_0/(1-\kappa B_0)$.

**Range check.** Z states this criterion through $a=.70$. Here is the change in its proof. In [Z, character bound](https://github.com/powerofjinbo/su2-wilson-inequalities/blob/d367744c4048d58e2340927e223a508d4dc94a5d/submission/full_space_su2.tex#L585-L620) an occupied edge of multiplicity $n\ge1$ and strength $r$ has, after taking the factors from the Haar pairings, coefficient bounded by
$$
 (n+1)2^{-n}I_{n+1}(r)/I_1(r)
 \le c^n R_0^{n-1}/n!,\qquad 1\le R_0=a/(4c)\le1+s/24 .
$$
This holds for all $0\le r\le a$ by the power series ratio and $q_6\le1/6$. All coloring and slot combinatorics in Z are independent of $a$. The numerical cutoff is used in [the cost of internal connections](https://github.com/powerofjinbo/su2-wilson-inequalities/blob/d367744c4048d58e2340927e223a508d4dc94a5d/submission/full_space_su2.tex#L802-L862). In a connected component of $r_0$ circuits put $J_0=\sum_{k_v>0}(k_v-1)$ for visit counts and $D_0=\sum_{n_e>0}(n_e-1)$ for edge multiplicities. Occupied vertices have at least two distinct edges, and total visits equal total slots, so $D_0\le J_0$. Adding a circuit sharing an edge repeats visits at both endpoints, giving $J_0\ge2(r_0-1)$. Thus the remaining factor, including the visit weights of Z, is bounded by
$$
 (2R_0/3)^{J_0}\le 2^{1-r_0},\qquad
 (2R_0/3)^2\le(49/72)^2<1/2
$$
through $s=1/2$. This keeps the same cost $1/2$ for an internal tree edge. With an external cost one on a shared edge and at least two common vertices, the combined cost per pair of common visits is at most $3/4$. Without a shared edge the external cost per pair is at most $2/3$.

The remainder of Z §5 applies unchanged. In detail, the ordered cyclic dart lists have weights $4c^l/(2l)$, with root and orientation counted on labeled slots before summing slot assignments. Marking one vertex gives at most $A$ at weight parameter $t$ and marking one label at most $2A$ because there are six vs twelve starting darts. The corresponding length-weighted bounds are $B_0$ and $2B_0$. A rooted loop of length $l$ acquires at most $\exp(\kappa A l)$ on adding subtrees. Induction on tree height bounds the total by the weight at $t$, and marking total length adds at most $l/(1-\kappa B_0)$. Thus the absolute series giving the logarithm and its first two derivatives converge in each finite volume. Twice the label bound controls oscillation. For base speeds $v_b$ and label counts $N_b$, the squared derivative cost is bounded by $2l_{\rm total}\sum_b N_b v_b^2$, giving $H$. This use of Z is limited to its marginal argument. Its fiber contraction at .70 is replaced by §§3–4 above.

**Counts.** [walks.py](walks.py) follows the integer recurrence in Z Appendix B to length 16. On the cover use the directed edge starting at $(x,g)$ with one of six outgoing codes. Codes 0 and 1 shift along the unselected axis of the group by $+1,-1$. Code $2+2r+u$ crosses at $x+r e_{d_g(x)}$ to the opposite group's link meeting that site at its endpoint $u$ for $r,u\in\{0,1\}$. Propagate by adding all incoming multiplicities minus the unique forbidden reversal. Each row totals $5^l$. There are two initial types. A translation combined with swapping axes within each group whose opposite group parity changes preserves selection. Group exchange and reflections of individual axes reduce the initial parallel or crossing edge to the two representatives at zero. This reduction is on the cover and may permute periods.

For each terminal type and coordinate parity, sum multiplicities along each coordinate line in a residue class modulo an even period at least four. Take the largest such sum and eliminate the coordinate. For returns require the starting type and residue zero in all coordinates. For arbitrary endpoints maximize over residues too. Periods greater than the span give singleton classes and for returns periods above the largest absolute index keep only zero. Line-dependent choices can only increase the maximum over fixed period tuples. The two upper bounds are

| Start | 4 | 6 | 8 | 10 | 12 | 14 | 16 | Max entry at 16 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Parallel | 1 | 29 | 361 | 7764 | 181857 | 4226984 | 102687361 | 104962792 |
| Crossing | 1 | 28 | 369 | 7908 | 182289 | 4239736 | 102864929 | 104962792 |

Take column maxima $d_l$ and $M_{16}$. There are no odd returns or returns of length two. For $l>16$ use $C_l\le5^{l-16}M_{16}$. With $P=12\sum_{l=4,6,\ldots,16}d_l t^l$ and $u=25t^2$ take
$$
 T_0=12 M_{16} t^{16} u/(1-u),\quad A=P+T_0,\quad B_0=tP'+T_0(16+2/(1-u)).
$$

## 6. Complementary splitting and the final constants

By the integrated Bochner identity on the round sphere, the Haar integral of the squared Hessian dominates the gradient energy (Ricci 2, gap 3). Comparing the two integrals in one conditional base coordinate costs a factor at most $e^{4A}$. Sum the diagonal Hessian blocks and apply the weighted Bochner identity to a first nonconstant eigenfunction on the base. This gives a base gap at least $2+e^{-4A}-H\ge G=3-4A-H$ as in Z §6.

On any unit-speed base geodesic,
$$
 (\nu_Y f)'=\nu_Y(f')+\operatorname{Cov}_{\nu_Y}(f,S'),\qquad
 \operatorname{Var}_{\nu_Y} S'=(\log Z)''-\nu_Y(S'')\le H+12a m_4(6a)=:J .
$$
Indeed each second derivative in the action is linear in one spin with coefficient norm at most $a(v_b+v_{b'})^2$ for its two label speeds. Conditioning on all other spins gains $m_4(6a)$. Each label occurs six times and the sum of squared speeds is one.

Write $E_F,E_B$ for the full mean round energies. Variance decomposition and Cauchy–Schwarz first conditionally and then in the base give
$$
 \operatorname{Var}_\mu f\le C_F E_F+G^{-1}(\sqrt{E_B}+\sqrt{J C_F E_F})^2 .
$$
Shifting the selection rule by one step in each of the two groups exchanges $F$ and $B$. The bounds are uniform in the coefficient array, so the swapped inequality holds for the same measure. Average the two and apply $2\sqrt{E_BE_F}\le E_B+E_F$. Since $g_{\rm HS}=2g_{\rm round}$, the variance coefficient doubles on conversion. It suffices that
$$
 C\ge C_F+(1+\sqrt{J C_F})^2/G. \tag{8}
$$

The rational comparisons in [verify.py](verify.py) include (7), the marginal conditions, $G>0$ and (8) for every row. At $x=\kappa A$ use the exponential series through degree five with upper remainder $x^6/(6!(1-x/7))$. Square the positive comparison for $c e^{\kappa A}$ and use $a m_4(6a)=6s q_4(6a)$, so the last row uses only rational arguments. In (8) compare $(C-C_F)G-1-J C_F$ with zero before squaring against $4J C_F$. This completes the stated bounds.
 d\mu\propto e^S d\sigma,\qquad S=\sum_p a_p\,\operatorname{Re}\operatorname{Tr}(U_p)/2,\qquad |a_p|\le a.
$$

**Proposition.** Each row below gives a bound for every such coefficient array and every smooth real function of all links,
$$
 \operatorname{Var}_\mu f\le C\sum_{e\in E}\mu|\nabla^{\rm HS}_e f|^2,\qquad
 g_{\rm HS}(X,Y)=\operatorname{Re}\operatorname{Tr}(X^*Y).
$$

| Cap $a$ | $C$ | $v$ | $y$ | $t$ |
|---|---:|---:|---:|---:|
| $1/2$ | $9/2$ | .14 | .72 | .1245 |
| $3/5$ | 10 | .22 | .855 | .1495 |
| $7/10$ | 250 | .305 | .988 | .1765 |
| $.705$ | 900 | .308 | .995 | .1782 |
| $1/\sqrt{2}$ | 2500 | .31 | .9975 | .1789 |

All finite decimals in this table are rational numbers. Taking $a_p=\beta_W=4\beta$ in the first row covers every $0\le\beta\le1/8$ in YM-C1. The lattice spacing stays fixed. There is no conclusion about the continuum theory, its mass gap, or the optimal value of the Poincaré constant.

This is a quantitative extension of Jinbo Zhang's [submission 4230](https://github.com/OpenRSI-Foundation/physics-commons/issues/4230). Denote the [manuscript at d367744](https://github.com/powerofjinbo/su2-wilson-inequalities/blob/d367744c4048d58e2340927e223a508d4dc94a5d/submission/full_space_su2.tex) by Z. I use the geometry, one-spin gap, weighted ball estimate, differentiated update and marginal expansion of Z. Section 5 below checks the change of range for the marginal argument. I replace the one-step worst-field estimate by a simultaneous induction for mass and field moment under the product of earlier responses. I also use both complementary splittings and extend the count in Z, Appendix B. I make no priority claim for the original target. See [comparisons and reproduction](README.md).

## 2. Conditional update

All norms until the final conversion are round on unit quaternions, or Euclidean on their ambient spaces. Let $p_g(x)=x_{2g}+x_{2g+1}$ modulo two for $g=0,1$. Select the two positive links at $x$ along axes $d_g=2g+p_{1-g}(x)$ for the fiber $F$, leaving the base $B$. In each plaquette two links are selected, opposite within a group and incident across groups. Each defines a vertex in the fiber graph and the plaquette gives an edge with two base labels. Each fiber link has two parallel neighbors along the other axis of its group and two crossing neighbors through each endpoint, all distinct. Each base label occurs six times.

As in Z §2, $h=x_1+x_3+p_0p_1$ modulo two is constant along fiber links and flips on base links. The color $h(x)+g$ flips across fiber graph edges. Orient the fiber links according to the bit $h+p_0+p_1$, which flips precisely along them. Inverting a link preserves Haar measure and the metric. In the trace, the fiber matrices on an edge now occur as $X_i A X_j^* B'$ with $A,B'$ using both labels once in total. Signs can be absorbed into a central factor. Given base configuration $Y$ this gives a conditional law $\nu_Y$ with
$$
 S=\sum_{ij}a_{ij}x_i\cdot R_{ij}(Y)x_j,\qquad 0\le a_{ij}\le a,\qquad
 R_{ij}\in SO(4),\quad R_{ji}=R_{ij}^{t}.
$$
Zero edges are kept. Given one color, the other has independent sphere laws with densities proportional to $\exp(h_i\cdot x_i)$ for $h_i(z)=\sum_{j\sim i}a_{ij}R_{ij}z_j$. The fields also make sense on inputs in the closed unit balls.

For the tilt of $S^{d-1}$ by a field of length $r$ let $m_d(r)$ be the axial mean and put $q_d=m_d/r$ with $q_d(0)=1/d$. The facts used from Z §3 are as follows.

* $m_d$ increases, $q_d$ decreases in $r$, $q_d=1/(d+r^2q_{d+2})$, and the covariance is bounded above by $q_d I$. Also $q_{d+2}\le q_d$, since changing dimension weights the absolute axial coordinate $u$ by $1-u^2$ and reduces the mean of $u\tanh(ru)$.
* The round one-spin gap for $d=4$ is at least 3 for every tilt. The tilt of the uniform four-ball is the four-coordinate projection of the tilted $S^5$ with the two added field components zero.
* If $\nu_h,\bar\nu_h$ denote the tilted sphere and ball, the weighted ball estimate of Z bounds $|D_v\nu_h f|^2$ by $q_4(|h|)^2|v|^2\bar\nu_h|\nabla^{\mathbb R^4}f|^2$ for a smooth extension. Here the derivative is in the field variable. The ball is essential in this formula.

Put $s=a^2$, $W_i=\sum_j a_{ij}^2$, $b_i=3W_i/8$, $b=9s/4$, $Q_i(z)=4q_4(|h_i(z)|)$ and $u_i(z)=m_4(|h_i(z)|)^2$. Let $\Pi_i(z)$ refresh the output color given $z$, replacing only site $i$ by the tilted ball. The actual expectation operator $T$ uses spheres at all sites. With $g_j(f)=|\nabla_j^{\mathbb R^4}f|^2$, differentiation, Jensen over the other spins and the squared sum bound for six neighbors give the iteration of Z §4,
$$
 g_j(Tf)(z)\le\frac38\sum_{i\sim j}a_{ij}^2 Q_i(z)^2\,\Pi_i(z) g_i(f). \tag{1}
$$
This holds in either direction. The two directions restricted to spheres are adjoints in the marginal spaces.

## 3. A conditional bound retaining the previous fields

Set $k=17/16$. On $0\le X\le36s\le18$ we use
$$
 m_4(\sqrt X)^2\le p(X):=\frac{X}{16+13X/10},\quad
 1-16q_4(\sqrt X)^2\ge\frac{X}{12+kX},\quad
 q_6(\sqrt X)\le.81q_4(\sqrt X). \tag{2}
$$
The middle estimate follows from $q_6\ge1/(6+X/8)$, giving the lower bound $X(48+2X)/(24+3X/2)^2$. After cancellation the last comparison uses $X(24-X)/8\ge0$. For the other estimates write the argument as $\sqrt X$. Terminate the continued fraction for $q_d$ at $1/(d+16)$ after eight inversions for an upper bound $U_d(X)$. A lower bound is $L_d(X)=1/(d+XU_{d+2}(X))$. For each hundredth interval $[l,r]$ in $[0,18]$, [verify.py](verify.py) checks
$$
 8L_6(r)+lL_6(r)^2\ge13/10,\qquad U_6(l)\le.81 L_4(r).
$$
These suffice by monotonicity and $q_4^{-2}=16+X(8q_6+Xq_6^2)$.

Consider $h_i$ evaluated **after** an update $\Pi_\ell$ with $\ell\sim i$. All expectations in this section condition on the input to that update. Write $Z_j$ for the six independent terms of the new field, $\mu_j=E Z_j$, $T_j=\operatorname{Cov} Z_j$, and set
$$
 X=|\sum Z_j|^2,\quad M=\sum\mu_j,\quad V=\sum\operatorname{tr}T_j,\quad U=E X=V+|M|^2,\quad w=W_i/s .
$$
On the right of the following bounds, $u_j$ uses the previous input. Sphere terms have trace $a_{ij}^2(1-u_j)$. The ball at $\ell$, before scaling, has trace $1-2q_6-X_\ell q_6^2$ with $X_\ell=|h_\ell|^2$ on the previous input. The two omitted coordinates are transverse. Since $q_8/q_6=(6+X_\ell q_8)/(8+X_\ell q_{10})\ge3/4$,
$$
 1-2q_6-X_\ell q_6^2
 =2/3-X_\ell q_6^2(1-q_8/(3q_6))\ge2/3-u_\ell/2.
$$
Here $(3/4)(.81)^2<1/2$. Using $a_{ij}^2\le s$ in the subtractions gives
$$
 V/s\ge w-1/3-\sum_{j\sim i,\ j\ne\ell}u_j-u_\ell/2. \tag{3}
$$
For $w\ge5$ we also have $V/s\ge5/2$, since $1-p(18)>.54$ and the three transverse coordinates of the ball give at least $3/(6+18/8)>.35$ before scaling. Thus $V/s\ge .54w-.19$.

The orthogonal expansion by subsets of independent inputs, as in Z Appendix A, gives
$$
 \operatorname{Var}X=\sum_j\operatorname{Var}(|Z_j|^2+2(M-\mu_j)\cdot Z_j)+4\sum_{j<l}\operatorname{tr}(T_jT_l).
$$
For a sphere the individual bound is $s|M-\mu_j|^2$. For the ball add $3s^2/4$, using $T_\ell\preceq sI/6$, $\operatorname{Var}|Z_\ell|^2\le s^2/4$ and $\operatorname{Var}(A+B)\le3\operatorname{Var}A+(3/2)\operatorname{Var}B$. The pair sum including its factor four is at most $5sV/2$ since every covariance is bounded by $sI/4$. Now $\sum_j|M-\mu_j|^2=4|M|^2+\sum_j|\mu_j|^2\le4|M|^2+W_i-V$. Retaining the dependence on $V$ gives
$$
 \operatorname{Var}X\le s(4U+27s/4-5V/2). \tag{4}
$$

For $w\ge5$, (2), Cauchy–Schwarz and (4) imply
$$
 E(1-Q_i^2)\ge\frac{U^2}{12U+k E[X^2]}
 \ge \frac{U^2}{kU^2+(12+4ks)U+ks(27s/4-5V/2)}
 \ge f_s(V/s),
 \qquad
 f_s(x)=\frac{s x}{12+ks(x+3/2+27/(4x))}.
$$
For the last step the fraction is increasing for $U\ge V$, since the sign of its derivative is given by $(12+4ks)U+2ks(27s/4-5V/2)\ge(12-ks)V>0$.

Set $L=5/2,\ R=17/3$ and $\lambda=(f_s(R)-f_s(L))/(R-L)$. On $[L,\infty)$ the function increases and is concave. Up to scale it has form $x^2/(x^2+cx+d)$ with $c=12/(ks)+3/2$, $d=27/4$. Its second derivative has sign $d^2-3dx^2-cx^3<0$. Apply the chord on $[L,R]$ at $\min(V/s,R)$. The right side of (3) is itself at most $R$. Consequently
$$
 E Q_i^2\le 1-f_s(R)+\lambda\left(6-w+\sum_{j\sim i,\ j\ne\ell}u_j+u_\ell/2\right). \tag{5}
$$
