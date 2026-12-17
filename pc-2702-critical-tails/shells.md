# Variable Taylor order and summation over displacements

This proves (4) of [the main note](proof.md). We work in finite volume throughout. For an interaction decomposition call the left side of (4) its cost. Sums or integrals of decompositions cost at most the sums or integrals of their costs, by triangle and the position supremum. Identity terms may retain their assigned supports. Constants below can depend on $D,p$, the envelope and filter, never on the box, the varying order $m$, the dyadic range $r$, or time $t$.

## 1. Exact cancellation at successive ranges

Write $K_r$ for the terms of $K$ of length at most $r$, $R_r=K-K_r$, $W=K_{2r}-K_r$, and $m=m(r)=\lceil\log(e+r)\rceil$. For fixed $t$ abbreviate $f=f_t$. Use the finite polynomial
$$
 J_{r,m}=\sum_{j=0}^{m-1}\frac{D^j f(K_r)[R_r,\ldots,R_r]}{j!}.
$$
When $r$ exceeds the diameter, this is exactly $f(K)$. At $S=K_r+uW$, differentiate the polynomial with center $S$ and increment $K-S$. Terms cancel consecutively, giving
$$
 J_{2r,m}-J_{r,m}
 =\int_0^1\frac{D^m f(S)[W,K-S,\ldots,K-S]}{(m-1)!}\,du.       \tag{5}
$$
The change $m(2r)-m(r)$ is zero or one. In the latter case add
$D^m f(K_{2r})[R_{2r},\ldots,R_{2r}]/m!$.
This term matters. There is no remainder at the final range and no infinite Taylor expansion. In every term of order $m$ the background Hamiltonian has range at most $2r$ and uniformly bounded incident norm, while **every** direction consists of bonds longer than $r$, bounded by $j$.

One can also verify (5) by introducing an independent scalar $v$. At $S=K_r+uW$ the left polynomial before differentiating is the sum of coefficients through degree $m-1$ in $v$ of $f(S+v(K-S))$. The derivative in $u$ equals $(1-v)Df(S+v(K-S))[W]$ under coefficient extraction. The sum thus leaves exactly the coefficient of degree $m-1$ in $Df(S+v(K-S))[W]$.

For clarity, differentiating the exponential of the superoperator $i[S,\cdot]$ inserts $m$ commutators with the directions in all $m!$ orders. The time-simplex volume in each order is $|t|^m/m!$. Move the interleaved background evolutions through the commutators using their automorphism property. This leaves a nested commutator rooted at the evolved $A$, with every direction evolved under $S$ for a time of magnitude at most $|t|$. Its norm costs at most $2^m$ times the product of the individual norms. After summing permutation volumes and including (5), we may use the common prefactor $2^m |t|^m/(m-1)!$. We estimate each ordered nested expression before the time integration. The sign of time is immaterial to the bounds.

## 2. Localization of a single evolved input

Partition the box by the cells $c(x)=\lfloor x/r\rfloor$ componentwise, with at most $r^D$ sites each. A one- or two-site input $B$ has one or two center cells, duplicating the center for a singleton. For $|u|\le T=|t|$ decompose its evolved operator into shells indexed by integers $k\ge0$, supported on the **union** of balls of cell radius
$q_0+k$, $q_0=\lceil C_0(1+T)\rceil$, at its centers. The shell norms are at most $C e^{-k}\|B\|$.

Here are details to ensure no range prefactor enters this step. Let $b_0$ bound the sum of background interaction norms incident to any site. For a unitary $U$ supported on the entire complement of the cell balls of radius $q$, put
$C_U(X,t)=\sup_{\|O_X\|=1}\|[\tau_t^S(O_X),U]\|$.
Differentiating the commutator, only terms meeting $X$ appear in $[S,O_X]$. Jacobi gives a norm-preserving homogeneous commutator with the sum of these evolved terms, and an inhomogeneous term bounded by $2\sum_{Z\cap X\ne\varnothing}\|S_Z\|C_U(Z,t)$. Variation of constants and iteration give paths of overlapping interaction supports starting at $X$ and ending at the exterior, with factor $2(2T)^h/h!$ at length $h$ times the product of norms. The iterated remainder tends to zero by the same factorial bound since each row sum is at most $2b_0$ for $|X|\le2$. A step traverses at most two cells in max distance, so $h\ge q/2$. Multiplying by $e^{2h-q}$ bounds the sum by $2e^{4e^2 b_0 T-q}$. This estimate is independent of the number of exterior sites. Haar averaging over $U$ gives the normalized partial trace approximation. Take that projection at $q_0$ and successive differences of projections, with $C_0>4e^2 b_0+2$. This proves the shell assertion.

## 3. Keeping a common displacement envelope

Allow both orientations for an input edge when bounding its weight. With cell displacement $w$ between its two centers use
$$
 B_r(w)=r^D\sum_{|z/r-w|_\infty\le1}j(z),\qquad
 L_r(w)=r^D\sum_{\substack{|z/r-w|_\infty\le1\\ |z|_\infty>r}}j(z).
$$
For fixed centers these dominate the sum of input norms, respectively for $A$ and for each direction. Indeed each possible displacement has at most $r^D$ choices of starting point. For a fixed $z$ there are at most $3^D$ possible $w$. Thus, writing $\|a\|_{1,1}=\sum_w (1+|w|_\infty)|a(w)|$,
$$
 \|B_r\|_{1,1}\le C r^D,\qquad
 \|L_r\|_1\le C\lambda(r),\qquad
 \|L_r\|_{1,1}\le C r^D .                              \tag{6}
$$
The last crude bound will cost at most one small factor.

Fix the shell indices $k_0,\ldots,k_m$, set $Q=q_0+\max k_i$. Enlarge every ball to radius $Q$ for counting. For a nonzero nested commutator each new input must meet some previous ball union. Label vertices in order from the root out. Choose one predecessor for each new vertex in at most $m!$ ways, choose the meeting endpoints in at most $4^m$ ways, and choose their relative offsets within $2Q$ in at most $[C(1+Q)^D]^m$ ways. The resulting predecessor edges form a tree. These choices only overcount.

Mark $x$ and $y=x+z$ in the union by choosing their respective covering endpoints in at most $[2(m+1)]^2$ ways and offsets from the endpoint cells in at most $C(1+Q)^{2D}$ ways. Fix all these choices and the $m+1$ internal cell displacements $w_i$ of the input edges. Knowing $c(x)$ determines every center by the tree, traversing edges in either direction as needed. In particular $c(y)-c(x)$ is fixed independently of $x$. Its magnitude is at most
$2(m+1)Q+\sum_i |w_i|_\infty$ by the simple path. For each of these choices **all** possible site displacements, even with $x$ varying, lie within max distance $r$ of $r(c(y)-c(x))$. Thus summation over $z$ after taking the supremum costs at most
$$
 C r^{D+1}\left[(m+1)(1+Q)+\sum_i |w_i|_\infty\right].   \tag{7}
$$
There is no separate volume factor for the starting cell. This is the reason for requiring a common majorant. The same counting includes $x=y$.

By (6), summing the bracket in (7) against $B_r(w_0)\prod_{i=1}^m L_r(w_i)$ costs at most
$C^{m+1}(m+1)(1+Q) r^{2D}\lambda(r)^{m-1}$.
Only one displacement at a time carries a first moment. The union has at most $C(m+1)(1+Q)^D r^D$ sites. Its $p$-th size power is allowed in the cost. Multiplying all factors, the tree count $m!$ cancels the denominator $(m-1)!$ up to a factor $m$. For either increment in Section 1, fixed shell indices therefore cost at most
$$
 C_p^{m+1} r^{(p+3)D+1} (m+1)^h
 \lambda(r)^{m-1} T^m (1+Q)^{Dm+h}\exp(-\sum_i k_i) ,    \tag{8}
$$
with any sufficiently large fixed integer $h$, for instance $h=\lceil (p+3)(D+2)+6\rceil$. All estimates apply before taking sums of terms with identical support. In particular (8) does not assume pairwise locality of the resulting generator.

## 4. The high-order balance

Reserve half the exponential in (8) to sum each shell geometrically, costing $C^{m+1}$. The other half bounds $e^{-\max k_i/2}$. Maximizing the remaining power times this exponential replaces $(1+Q)^{Dm+h}$ by at most
$C_p^{m+1}(1+T+m)^{Dm+h}$. This follows by differentiation, with maximum at zero or with the base of the power of order $Dm+h$.

Let $M_m=(m+1)\ell(m+1)^{1+\delta}$. By (3) with $N=(D+1)m+h$, the integral of
$T^m(1+T+m)^{Dm+h}$ against $|F(t)|dt$ is at most $C_p^{m+1} M_m^{(D+1)m+h}$. Indeed bound by $(1+T+m)^N$, split the sum of the two bases $1+T$ and $m$ using $2^N$ and apply (3). Fixed powers of $m+1$ and $M_m$ can be absorbed in a constant to the $m+1$. Hence each integrated increment costs at most
$$
 C_p\, r^{(p+3)D+1}\lambda(r)^{-1}
 \left[C_p\lambda(r) M_m^{D+1}\right]^m .                \tag{9}
$$
Because $m=\lceil\ell(r)\rceil$, the bracket is at most
$C'_p\ell_2(r)^{(1+\delta)(D+1)-b}$ and tends to zero. For every fixed $N_0$ the bracket to the $m$ is eventually at most $r^{-N_0}$. This beats both the displayed power and the lost logarithmic factor, giving dyadic summability. No uniformity in $b\downarrow D+1$ is claimed.

Finally $J_{1,m(1)}$ consists of a fixed number of orders. The same single-input estimate and the two marks give finite cost for order zero directly from $\|B_1\|_{1,1}$ and polynomial moments of $F$. Positive fixed orders use the same tree argument with $1/j!$ and (6) at $r=1$. Summing the telescoping identity proves (4). For each box the sums stop, and for each fixed support the integrated terms are continuous in $s$ by the displayed bounds. Projections and commutators with their factors of $i$ preserve self-adjointness. Only the original Hamiltonians need be gapped.
