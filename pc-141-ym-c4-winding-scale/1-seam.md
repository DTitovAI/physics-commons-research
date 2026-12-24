# 1. A contribution that is invisible until a cut is restored

Take $G=SU(N)$ with $N=2$ or $3$ and the probability Haar Wilson weight $\exp(b\sum_p\operatorname{ReTr}U_p)$ on a three-dimensional lattice, counting each unoriented elementary square once. All times and lengths count lattice steps. The symbols F and P mean interval (free ends, including the faces on the boundary) and circle. Use an $x$ circle of length $L$, a free $y$ interval with $L$ edges, and time length $s$ with $L=2s$, $s\ge3$. Write $\Sigma$ for this spatial cylinder.

## The ordinary ratio as a projection error

On a time slice let $V(X)$ be its spatial Boltzmann factor and $a=\sqrt V$. The raw time transfer on the product Haar space has kernel
$$
a(X)a(Y)\exp\big(b\sum_e\operatorname{ReTr}(X_e Y_e^*)\big).
$$
Its restriction to the subspace of functions invariant under all vertex gauge transformations is $T$. When acting on the whole space extend $T$ by zero on the orthogonal complement. These transfers are positive semidefinite by the exponential power series in the real matrix inner product, compact and trace class by continuity and the integrable diagonal. The raw transfer commutes with the Haar gauge projection. Its strictly positive kernel gives a simple positive top eigenfunction, invariant under the symmetries of the kernel and therefore physical. Successive gauge changes along the time axis give $Z_F(t)=\langle a,T^t a\rangle$ and $Z_P(t)=\operatorname{Tr}T^t$. In the periodic case the residual seam integrates to the gauge projection.

Consider the mixed-boundary test of [issue 6601, part 1](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/1-test.md). With $K=T^{s/2}$ and $u=Ka/\|Ka\|$ define
$$
1+p=\frac{Z_F(s)Z_P(s)}{Z_F(2s)},\qquad
\delta=\frac{\|(1-uu^*)K\|_{\rm HS}^2}{\|K\|_{\rm HS}^2}
=1-\frac{\|K^2a\|^2}{\|Ka\|^2\operatorname{Tr}K^2}
=\frac p{1+p}.
$$
In particular $p\le1/25$ is equivalent to $\delta\le1/26$. Both the direction of the projection and its distance matter.

## What a strip decomposition measures

The real function $u$ is nonzero almost everywhere. For even $s$ it is strictly positive, and $u^2dX$ is the middle slice law in the free slab of length $s$. For odd $s\ge3$, $Ka$ is the raw transfer of a physical $L^2$ vector because $s/2>1$. The analytic kernel extends to local complex neighborhoods uniformly on the compact group for the integration variables. Its image is real analytic, and $Ka$ is nonzero by overlap with the top eigenfunction. The zero set of a nonzero real analytic function on this connected manifold has Haar measure zero. No pointwise positivity of a fractional power is needed.

Set $d\nu=u^2dX$ and view
$$
F(X)=K(X,\cdot)/u(X)
$$
as a random vector in the slice $L^2$ space. Its integrated squared norm is $\operatorname{Tr}T^s$, and its variance divided by this number is $\delta$. For any filtration of revealed links from the trivial to the full sigma field, the squared conditional expectation increments sum in expectation to this variance, by orthogonality. Dependence between links is allowed.

Reserve the set of $x$ edges crossing one transverse cut. Reveal the other edges in any strips, then reveal the entire cut. Denote the field just before that last reveal by $\mathcal A$. Multiplication of the cut edges by a generator of the center is a unitary slice symmetry $U$ of order $N$ preserving $a$, $u$, $T$ and $\nu$. Write $P_q$ for its character projections and put
$$
\theta_q=\frac{\operatorname{Tr}(P_q T^s)}{Z_P(s)},\qquad
\theta_{\ne0}=\sum_{q\ne0}\theta_q .
$$
The output of $\mathbb E_\nu(F\mid\mathcal A)$ is center invariant. Indeed the input symmetry fixes the revealed data, and simultaneous application to both variables preserves the kernel. Therefore
$$
\frac{\mathbb E_\nu\|F-\mathbb E_\nu(F\mid\mathcal A)\|^2}{\operatorname{Tr}T^s}
\ \ge\ \frac{\sum_{q\ne0}\|K P_q\|_{\rm HS}^2}{\operatorname{Tr}T^s}
=\theta_{\ne0}.
$$
This holds for the last cut as a group of edges. If those edges are revealed separately it bounds the sum of their increments. No assertion is made about a particular final edge.

The remaining task is quantitative. A low-energy charged vector alone need not occupy a positive fraction of a finite trace if there are many other states. Part 3 obtains a uniform lower bound on the fraction itself from a time correlation in the finite periodic measure.
