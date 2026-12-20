# The exact two-cap Rényi rate and the two finite-support endpoints

Denis Titov · Independent researcher · [PC-5536](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5536)

## 1. Statement

Use natural logarithms, $\hbar=1$, Hermitian interactions, and arbitrary finite local spectators. Write $J$ and $K_0$ for the sum and maximum of the Schmidt coefficients of a vector. The spectral strength $\bar J(V)$ is the supremum of $J(H(a\otimes b))$ over unit product inputs and all such spectators, where $H$ extends $V$ by identities. Let $R_\alpha(g,v,d)$ be the supremum of absolute right entanglement rates for pure states with $\bar J(V)\le g,\ \|V\|\le v$ and the **smaller** active dimension at most $d$. Put $R_\alpha^*=\sup_{d<\infty}R_\alpha(g,v,d)$ with both norm caps fixed. The Rényi entropy of the reduced state is $\log\operatorname{Tr}\rho^\alpha/(1-\alpha)$ with continuous conventions at one and infinity.

**Theorem 1.** For $d\ge1$ integral and $g,v\ge0$,
$$
 R_{1/2}(g,v,d)=R_\infty(g,v,d)=2\min\{g,v\sqrt{d^2-1}\}.               \tag{1}
$$
Zero caps and $d=1$ give zero at all indices. In the rest of the statement $g,v>0,\ d\ge2$.

**Theorem 2.** For $1/2<\alpha<\infty$, put
$$
 t=|1-1/\alpha|,\qquad L_t(y)=\sinh(ty)/t,\qquad L_0(y)=y .
$$
Let $u$ maximize $L_t(y)/\cosh y$ over $y\ge0$ and set $C_t=2L_t(u)/\cosh u$. Then
$$
 R_\alpha^*=\mathcal R_t(g,v),\qquad
 \mathcal R_t(G,v)=
 \begin{cases}
 G C_t & G/v\le\cosh u,\\
 2v L_t(\operatorname{arcosh}(G/v)) & G/v>\cosh u .
 \end{cases}                                                        \tag{2}
$$
At finite support,
$$
 R_\alpha(g,v,d)\le\mathcal R_t\big(\min(g,v\sqrt{d^2-1}),v\big).
$$
The finite-support answer for general intermediate indices is left open. Equation (2) evaluates the variational problem of [my earlier Theorem D, #2318](https://github.com/DTitovAI/physics-commons-research/blob/fc9414a1228a463edb0018438d0ee2233ebcbd99/pc-5536-sharp-rates/variational.md), including the regime beyond its solved interval. In particular, at index one above the transition the exact unrestricted answer is $2v\operatorname{arcosh}(g/v)$.

## 2. Projecting away local changes

For a unit product write
$$
 H(a\otimes b)=\lambda a\otimes b+u_1\otimes b+a\otimes u_2+Z
$$
by the four orthogonal projections onto the indicated lines and complements. Here $\lambda$ is real and $Z\in a^\perp\otimes b^\perp$. Take the left active dimension to be $m\le d$ after swapping if necessary. All left components before projection are in the space $\{(X\otimes I)a:X\in M_m\}$ of dimension at most $m^2$, which contains $a$. The projected space has dimension at most $m^2-1$. Thus
$$
 J(Z)\le \sqrt{d^2-1}\,\|Z\|\le v\sqrt{d^2-1},\qquad J(Z)\le g,
$$
the latter because left and right orthogonal projections contract the nuclear norm of the amplitude matrix. Put $G=\min(g,v\sqrt{d^2-1})$.

At time $s$ the evolving product is, up to $O(s^2)$,
$$
 ((1-is\lambda)a-is u_1)\otimes(b-is u_2)-is Z .
$$
The product term has $J=1+O(s^2)$ by orthogonality. At each fixed finite extension the remainder in $J$ is uniform on unit products by equivalence of norms and the exponential series. Schmidt expansion and the triangle inequality therefore give
$J(e^{-isH}\xi)\le(1+G|s|+O(s^2))J(\xi)$ for every vector. The same holds for the inverse. By duality of nuclear and matrix operator norms and unitarity, the two inequalities also hold for $K_0$. Taking logarithms bounds the absolute rates for $2\log J$ and $-2\log K_0$ by $2G$. Right derivatives exist since on the tangent line each norm is convex and the quadratic remainder is negligible.

## 3. One interaction attaining both endpoints

Let $N=d^2-1$ and $c=\min(v,g/\sqrt N)$. Use all nonidentity Weyl unitaries $W_j$ on $d$ levels, given by cyclic shifts times diagonal powers of a primitive root of unity. They are traceless and $\operatorname{Tr}W_j^\dagger W_k=d\delta_{jk}$. On active dimensions $d,N+1$ put
$$
 T=N^{-1/2}\sum_{j=1}^N W_j\otimes|j\rangle\langle0|,
 \qquad V=ic(T-T^\dagger).
$$
The initial projection of $T$ is $I\otimes|0\rangle\langle0|$, orthogonal to its range. Hence $\|V\|=c$. The **whole** output on any product with spectators has left span contained in the image of the traceless matrices applied to the left input, since all $W_j,W_j^\dagger$ are traceless. This gives $\bar J(V)\le c\sqrt N$ even on inputs with nonzero excited flags.

Take the product $P$ of a left maximally entangled vector with its local spectator and the flag $|0\rangle$. Then $Q=TP$ has $N$ equal Schmidt coefficients $1/\sqrt N$ and both local supports are orthogonal to those of $P$. In particular the spectral strength bound is attained. The evolution rotates $P$ toward $Q$ at speed $c$. Starting at $P$ gives $J=\cos(cs)+\sqrt N\sin(cs)$ for small positive times. Starting instead at $(P-\sqrt N Q)/\sqrt{N+1}$, the $P$ coefficient immediately becomes largest for $c>0$ and has relative derivative $c\sqrt N$. This proves (1), including the right derivative at the degeneracy.

There is also a restriction on equality. For $v>0$, if a product has $J(Z)=v\sqrt N$, then $m=d$ and its left local input must be maximally entangled with a $d$-dimensional spectator subspace. Indeed equality requires $H P=Z$ for this product $P$, $\|Z\|=v$, and equal nonzero Schmidt coefficients on the entire $N$-dimensional projected left space. The left input has local Schmidt rank $d$ since otherwise its unprojected span has dimension at most $d(d-1)$. On its spectator support let the initial marginal be $\sigma$. The final marginal of $Z/v$ there is $(dI-\sigma)/N$. But $H^2P=v^2P$ by saturation of the operator norm and $H$ commutes with spectator observables. Hence $(dI-\sigma)/N=\sigma$, giving $\sigma=I/d$.

## 4. The two budgets

We recall the reduction of [#2318, Theorem A](https://github.com/DTitovAI/physics-commons-research/blob/fc9414a1228a463edb0018438d0ee2233ebcbd99/pc-5536-sharp-rates/sharp.md), with a smaller off-diagonal budget. For positive Schmidt coefficients $\lambda_i$ of the initial vector, in decreasing order with Schmidt products $a_i b_i$, set
$$
 x_i=\lambda_i^\alpha/\sqrt{\sum_j\lambda_j^{2\alpha}},\quad
 M_{ij}=\langle a_i b_i,H a_j b_j\rangle,\quad y_{ij}=\log(x_i/x_j),\quad
 c_{ij}=2x_i x_j\operatorname{Im}M_{ij}\quad(i<j).
$$
The absolute rate is $2|\sum_{i<j}c_{ij} L_t(y_{ij})|$. Indeed the reduced diagonal derivatives are $2\lambda_i\operatorname{Im}\sum_jM_{ij}\lambda_j$. Differentiate the trace power, group opposite entries and use the continuous logarithmic formula at one. Repeated positive eigenvalues enter only through the trace on each eigenspace. New eigenvalues are $O(s^2)$ by the singular-value perturbation inequality and give $o(s)$ for these indices.

For each column, the off-diagonal absolute sum is at most $J(Z)$ by testing the projected product output against the paired basis sum with unit phases (amplitude operator norm one). The matrix is Hermitian. Consequently
$$
 \sum_{i<j}|c_{ij}|\cosh y_{ij}\le G,\qquad
 \left|\sum_{i<j}c_{ij}\sin(r y_{ij})\right|\le v\quad(r\in\mathbb R).   \tag{3}
$$
For the first inequality use $2x_i x_j\cosh y_{ij}=x_i^2+x_j^2$. For the second take the expectation of $(M-\bar M)/2$ on the unit vector with entries $x_j e^{ir\log x_j}$. Its norm as a matrix is at most $v$.

The derivative numerator of $L_t(y)/\cosh y$ is $B(y)=\cosh(ty)\cosh y-L_t(y)\sinh y$. Its derivative is $-(1-t^2)L_t(y)\cosh y$ and it crosses zero once, defining $u$. The first budget alone gives $G C_t$.

## 5. A dual certificate beyond the plateau

Assume $G/v>\cosh u$. Write $L=L_t$ and
$$
 h=\operatorname{arcosh}(G/v),\quad
 \mu=\frac{\cosh(th)}{\sinh h},\quad \nu=L(h)-\mu\cosh h>0,\quad
 b=\frac{\cosh(th)}{\cosh h},\quad a=\frac{\nu}{L(h)-b\sinh h}.
$$
Positivity follows from $B(h)<0$, and $0<a<1$ since the denominator is $\nu+\mu/\cosh h$.

On $[0,h]$ set $F(y)=a(L(y)-b\sinh y)$. Reflect evenly across $h$, extend oddly across zero and periodically with period $4h$. We claim
$$
 F(y)=\sum_{j\ge0}d_j\sin(\omega_j y),\quad
 \omega_j=(j+1/2)\pi/h,\quad\sum_j|d_j|=\nu,\qquad
 |L(y)-F(y)|\le\mu\cosh y\quad(y\ge0).                                \tag{4}
$$

For the series, direct integration on $[0,h]$ with normalization $2/h$ gives
$$
 d_j=\frac{2a}{h}(-1)^j\cosh(th)
        \left(\frac1{t^2+\omega_j^2}-\frac1{1+\omega_j^2}\right).
$$
Indeed $L''=t^2L$ and the two boundary terms use $L(0)=0,\ \cos(\omega_j h)=0$. The coefficients are absolutely summable, the other harmonics vanish by symmetry and the series represents the continuous extension by uniqueness. At $h$ the signs exactly align and $F(h)=\nu$.

For the error on $[0,h]$, $F$ increases from zero to $\nu$ since $\cosh(ty)/\cosh y$ decreases. The error $(1-a)L(y)+ab\sinh y$ is nonnegative. After dividing by $\cosh y$ its derivative has the sign of $(1-a)B(y)+ab$. This decreases to zero at $h$ by $F'(h)=0$ and the definition of $\mu$. Thus the ratio is bounded by $\mu$.

Write $E(y)=L(y)-\mu\cosh y$. For $0\le s\le h$,
$$
 E(h+s)-E(h-s)=2\cosh(th)(L(s)-\sinh s)\le0.
$$
Reflection therefore gives $E\le F$ up to $2h$. On the next segment,
$$
 L(2h+s)+F(s)\le L(2h+s)+L(s)=2\cosh(th)L(h+s)
 \le 2\mu\sinh h\sinh(h+s)\le\mu\cosh(2h+s).
$$
Since $F(2h+s)=-F(s)$ this gives $E\le F$ through $3h$. For $y\ge h$ the ratio $\cosh(ty)/\sinh y$ decreases, so $E$ decreases. At $3h$ it is at most $-\nu$, which suffices forever. The opposite inequality for $y\ge h$ follows from $|F|\le\nu<L(h)$. This proves (4).

Using the sine budget in (3) on the absolutely convergent series and charging the error to the other budget gives
$$
 \left|\sum c_{ij}L(y_{ij})\right|\le \nu v+\mu G=vL(h).
$$
This proves both claimed upper bounds.

## 6. Approaching the value with finite systems

For completeness here is the one-frequency version of the earlier ladder construction. In this section use $G=g$, take $h=u$ for $g/v\le\cosh u$ and $h=\operatorname{arcosh}(g/v)$ otherwise. Set $w=g/\cosh h\le v$. Choose $m+1$ disjoint levels of sizes $n_l=\lceil B e^{2lh}\rceil$ on each side. Let $u_l$ be the normalized uniform sum of matched products $|ii\rangle$ at level $l$. Use the Hermitian
$$
 V=\frac{iw}{2}\sum_{l=0}^{m-1}
 (|u_l\rangle\langle u_{l+1}|-|u_{l+1}\rangle\langle u_l|).
$$
Its operator norm is at most $w$ by the shift norm. On the matched-product subspace each absolute column sum is at most $w(\sqrt{n_{l+1}/n_l}+\sqrt{n_{l-1}/n_l})/2$ with absent terms omitted. This bounds the spectral strength also with spectators. Expand a product input as local sums $|i\rangle a_i,|j\rangle b_j$ and use the triangle inequality and $\sum_i\|a_i\|\|b_i\|\le1$. As $B\to\infty$ with $m$ fixed the column bound is at most $g+o(1)$. Rescale down if needed by a factor tending to one.

Choose $x_i=1/\sqrt{(m+1)n_l}$ on level $l$, realized by normalized Schmidt coefficients proportional to $x_i^{1/\alpha}$. Adjacent log ratios tend to $h$. Summing §4 across each adjacent pair gives a limiting absolute rate $2wm L_t(h)/(m+1)$. Letting $m$ grow proves (2). Only a supremum is asserted here. In (1) there is actual attainment.
