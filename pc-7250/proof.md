# A disk compression separates the bounded-subleading subgroup from the commutator

Denis Titov · [PC-7250](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7250)

## 1. Statement and inputs

Let $G$ be the group of compactly supported area-preserving homeomorphisms of the open disk, $C=[G,G]$ its **algebraic** commutator subgroup, and
$$
N=\{g\in\mathrm{Hameo}\mid \mathrm{Cal}(g)=0,\quad
\sup_{k\ge 1}k|f_k(g)|<\infty\}.
$$
Here the disk is a fixed hemisphere, with identity extension, and $f_k=\mu_k-\mu_1$ is the continuous difference of the homogenized link invariants.

**Theorem.** $N$ is not simple. In fact there is a homomorphism $B$ from the additive group of bounded real sequences into $N$ such that $B^{-1}(C)=\{0\}$. Thus $N/C$ contains a copy of that additive group. One fixed disk compression sends every nonidentity element of this copy's lift outside $N$.

This answers [Cristofaro-Gardiner, Question 8.6](https://arxiv.org/pdf/2510.07680#page=56), also discussed in [Symplectic Weyl Laws, §4.2.2](https://arxiv.org/abs/2512.05454). The group and the following inputs are from [Cristofaro-Gardiner, Humilière, Mak, Seyfaddini and Smith, arXiv:2206.10749](https://arxiv.org/pdf/2206.10749), abbreviated CGHMSS.

* We use the disk definition immediately before Proposition 4.1 and normality there. The inclusion $C\subset N$ is given in the question. It also follows from §6 of CGHMSS since every nontrivial normal subgroup of $G$ contains $C$, and $N$ contains the smooth Calabi kernel. In particular $C$ is nontrivial, as two smooth Hamiltonian maps with small intersecting supports can fail to commute. For example, choose one moving a little disk disjointly off itself and the other supported and nonidentity in that disk. Theorem 1.10 proves simplicity of $C$. Only the inclusion and nontriviality are needed.
* Theorems 2.7 and 2.8 give link control and continuity of $f_k$. Use the fraction $x$ of total sphere area swept out from the south pole, with angle of period one. Take sphere area one in formulas for Hamiltonians. For total area $A$, multiply each displayed Hamiltonian by $A$ to generate the same rotations, and divide the corresponding invariant readings by $A$. These changes preserve all zero and boundedness tests.
* For a smooth autonomous radial Hamiltonian $H(x)$ supported in $x<1/2$, the $k$ circles at $j/(k+1)$ cut the sphere into equal areas. The mean corrections cancel by the shift property (7), and $H(1/2)=0$. This is also equation (12) of CGHMSS in the coordinate $x=(1+z)/2$. Writing $\phi_H$ for the time-one map and $n=k+1$, we have
$$
k f_k(\phi_H)=Q_n(H),\qquad Q_n(h)=\sum_{j=1}^{n-1}h(j/n).                 \tag{1}
$$
We take the sign convention of Theorem 2.7. An overall change of sign does not affect the argument.

The twists in §4 of CGHMSS witness unbounded subleading asymptotics. We need simultaneous control of **two** sampling rules on one Hamiltonian. In our construction the uncompressed sums even tend to zero.

## 2. An endomorphism test

Fix $\lambda=1/\sqrt{2}$. In planar disk coordinates take the similarity of length factor $\sqrt\lambda$ about the center. It multiplies area by $\lambda$ and takes $x$ to $\lambda x$. Conjugate by this embedding on its image, extending by the identity outside. This defines an injective group endomorphism $D$ of $G$. Each map is the identity in a collar of the new boundary by compact support. The constant area factors cancel in the conjugation. Multiplication respects restriction to the smaller disk and identity extension. In particular,
$$
D(C)\subset C\subset N.                                      \tag{2}
$$
No invariance of $N$ under endomorphisms is assumed.

For a smooth radial generator the compressed generator is
$$
(SH)(x)=\lambda H(x/\lambda),
$$
extended by zero, since $(SH)'(\lambda x)=H'(x)$ gives the same angular speed. This formula passes to the approximations in §4. Finding $g\in N$ with $Dg\notin N$ suffices by (2).

## 3. Two grids

Fix a real smooth $\eta$ supported in $(-1,1)$ with $\eta(0)=1$ and integral zero, for example the derivative of $s\chi(s)$ for a smooth compactly supported cutoff $\chi=1$ near zero. For $h(x)=\eta((x-c)/w)$ supported in $(0,1/2)$ we have
$$
|Q_n(h)|\le V=\int|\eta'|,\qquad
|Q_n(h)|\le n^{-1}\int|h''|,\qquad n\ge 2.                              \tag{3}
$$
For the first estimate subtract $n$ times the integral on each cell from the right endpoint value and sum the variations. For the second use the trapezoid rule, exact on the linear interpolant. On a cell the derivative of the error is bounded by the integral of $|h''|$ there, so the supremum error is bounded by that integral times the cell length. Both cell sums give $Q_n$ since the endpoints vanish. The second estimate also applies to $Sh$ since $\int Sh=\lambda^2\int h=0$.

We construct a sequence of blocks $r=1,2,\ldots$ containing $r^2$ unit bumps each. Index individual bumps $h_i$ consecutively across all blocks. Start with $K_0=1$. All supports will be pairwise disjoint compact subsets of $(0,1/8)$.

1. At the start of block $r$ choose a strictly increasing integer order $n_r>r^2+1$ so large that
$$
\sum_{i\text{ in earlier blocks}} |Q_{n_r}(Sh_i)|\le 1 .
$$
This is possible by (3) for the finite preceding list. Increase the order as needed so that all centers
$$
c_{r,j}=\frac{j}{\lambda n_r},\qquad 1\le j\le r^2,
$$
are below $1/8$ and below half the least left endpoint of earlier supports, if any. These choices can be made simultaneously since the estimates hold for every sufficiently large order.
2. In order within this block choose the width of bump $i$ at its assigned center. Require its closed supporting interval to lie strictly inside the same bounds on position, and take the width below $1/(4\lambda n_r)$. Require also that the interval avoid all points $\ell/n$ of orders $2\le n\le K_{i-1}$. The center is irrational and this is a finite set. A positive width therefore exists even for the last bump of a very large block.
3. Immediately after each width is set, choose an integer $K_i>K_{i-1}$ such that $|Q_n(h_i)|\le 2^{-i}$ for **all** $n\ge K_i$, using (3). Proceed to the next width only after this choice.

For any fixed $n\ge2$, let $i$ be the first index with $n\le K_i$. Bumps after $i$ are missed, bumps before $i$ contribute at most $2^{-l}$ each at their respective indices $l$, and bump $i$ costs at most $V$. On the compressed grid of order $n_r$, every current bump contributes exactly $\lambda$, since it has just its own grid point in its supporting interval. All subsequent blocks lie below the first grid point after compression. Indeed the first left endpoint of block $r$ is less than $1/(\lambda n_r)$, and the next block lies below half that endpoint. The earlier blocks satisfy the absolute sum bound above. These facts hold for the same widths and orders, without a restriction on the size of later cutoffs.

## 4. Passing to homeomorphisms

For $t=(t_1,t_2,\ldots)\in\ell^\infty(\mathbb N;\mathbb R)$, let $d(r)=1+v_2(r)$ where $v_2$ counts factors of two. Every positive integer occurs infinitely often. Define
$$
H_t=\sum_{r\ge1}\frac{t_{d(r)}}{r}\sum_{i\text{ in block }r}h_i,\qquad H_t(0)=0.
$$
This is a continuous function smooth away from zero. The tail after block $R$ has supremum at most $\|t\|_\infty\|\eta\|_\infty/(R+1)$ by disjointness. Its finite block truncations are smooth, have zero integral and are Cauchy in the time-integrated oscillation norm. Their flows preserve radii. Outside disks shrinking to the center, all later flows agree with the truncation, while inside such a disk the displacement between any two images is bounded by its diameter, at every time. The same holds for inverses. Thus the limit is an isotopy of area-preserving homeomorphisms (also clear from the rotations on each circle) with common compact support, and its endpoint $B(t)$ belongs to $\mathrm{Hameo}$. Calabi vanishes by the generating integral, or by its defining limit on these approximations. Composition adds the rotation angles, so $B$ is a homomorphism. The compressed truncations have the same convergence properties with generator $SH_t$.

For each fixed $n$, (1) passes to both limits as follows. The maps and inverses converge uniformly, so $C^0$ continuity passes $f_{n-1}$ to the limit. Uniform convergence of the generators passes the finite sum $Q_n$, whose node values eventually stabilize for fixed $n$. Indeed $K_i\to\infty$ by strict increase. The supports of the finite truncations have positive distance from zero and their remaining tails lie in disks shrinking to zero by the successive halvings. Compression preserves both properties. The Hofer length of an autonomous difference is bounded by twice its uniform norm. For a prefix ending before the first $i$ with $n\le K_i$ use the small bounds on every term. For a prefix reaching or passing $i$ use the exceptional bound there and zero on the subsequent terms. No uniform continuity in $n$ is invoked. Section 3 gives
$$
|Q_n(H_t)|\le(1+V)\|t\|_\infty .
$$
In fact it tends to zero. For a fixed prefix use (3) termwise and for the tail use the same bound with the supremum of its remaining amplitudes, which tends to zero. Hence $B(t)\in N$. In contrast,
$$
\left|Q_{n_r}(SH_t)-\lambda r\,t_{d(r)}\right|\le\|t\|_\infty .        \tag{4}
$$
If $t_j\ne0$, let $r=2^{j-1}(2l+1)$ tend to infinity. The readings in (4) are unbounded in absolute value, so $D B(t)\notin N$. Equation (2) excludes $B(t)$ from $C$. Applied to differences this proves injectivity in the quotient. As $C$ is normal in $G$, it is a proper nontrivial normal subgroup of $N$. This proves the theorem.

The conclusion concerns abstract groups. It requires neither a closed commutator subgroup nor a topology on the embedded sequence group. The sampling hypothesis in the problem uses the fixed hemisphere. Requiring boundedness after every disk compression would define a different test.

## Appendix. An explicit choice of every cutoff

The existence choices in §3 can be removed. Convolve the indicator of $[-1/2,1/2]$ with three copies of the uniform probability density on $[-1/16,1/16]$ and then with any smooth probability bump supported in $(-1/16,1/16)$. The result $\chi$ is smooth, supported in $[-3/4,3/4]$ and one near zero. For $0\le j\le3$, $\|\chi^{(j)}\|_\infty\le16^j$, by differentiating $j$ distinct box densities, each with derivative of total variation 16 as a measure. Consequently $\eta=(s\chi)'$ satisfies $V\le576$ and $\|\eta''\|_1\le 2(3\cdot16^2+16^3)<10^4$.

Let $K_*$ be the last cutoff before block $r$. Use the following integers and widths in the given order.
$$
n_r=64r^2 K_*,\quad W_i=16 n_r^2 K_{i-1}^2,\quad
w_i=1/W_i,\quad K_i=10^4\,2^i W_i.
$$
Every support in that block lies above $1/n_r$ and below $1/(16K_*)$, since $1/n_r^2$ is already smaller than the margin at each end. In particular, from the second block on, the upper bound is less than half the preceding least left endpoint because $K_*$ exceeds the preceding grid order. Inductively the least earlier left endpoint occurs in the immediately preceding block, since each block lies strictly below all its predecessors. Spacing within a block more than suffices. For $2\le n\le K_{i-1}$ and $0\le l\le n$ the squared-distance factorization gives
$$
|c_{r,j}-l/n|
=\frac{|2j^2 n^2-l^2 n_r^2|}{n_r^2 n^2(c_{r,j}+l/n)}
\ge\frac{1}{2 n_r^2 K_{i-1}^2}>w_i .
$$
The integer numerator is nonzero by irrationality. Finally $\|(Sh_i)''\|_1=\|h_i''\|_1\le10^4 W_i$, so the same $2^{-i}$ tail estimate works for **both** grids once the order reaches $K_i$. Since $n_r>K_*$, this also verifies the preceding-block bound. This prescription prioritizes a simple certificate over the size of its integers.
