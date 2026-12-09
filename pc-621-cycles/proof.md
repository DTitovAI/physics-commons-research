# Positive bond correlations on cycles of classical O(n) rotors

Consider a finite simple cactus graph. Each edge lies in at most one simple cycle. A vertex carries a unit vector in $\mathbb R^n$, $n\ge3$. Use product uniform probability on the spheres, free boundary, zero field, and Gibbs density proportional to $\exp(\sum_e J_e X_e)$, where $J_e\ge0$ and $X_{xy}=s_x\cdot s_y$.

**Theorem.** Let $F=\prod_e X_e^{a_e}$, $G=\prod_e X_e^{b_e}$ with nonnegative integer exponents. Suppose $a_e b_e=0$ on every cycle edge. No restriction is imposed on bridges. Then $\operatorname{Cov}(F,G)\ge0$. If every coupling is strictly positive, the covariance is strictly positive exactly when at least one cycle contains an edge used by $F$ and an edge used by $G$, or the two observables use a common bridge. The same conclusions hold for edge products whose individual factors are nonzero polynomials with nonnegative coefficients in the normalized zonal harmonic basis below. Here an edge is used when its factor is nonconstant.

Thus even when the two tests together visit every edge of an interacting ring, a negative covariance is impossible under the disjointness condition. Nonnegative sums of pairs of covered monomials follow by bilinearity whenever the condition holds for each cross-pair. Arbitrary vertex pairs, overlapping powers on a cycle and arbitrary interacting graphs are outside the first assertion.

## A monotone insertion on a spherical bond

Let $\mu$ be the law of the dot product of two independent uniform spins. Write $P_i(t)=C_i^{(n-2)/2}(t)/C_i^{(n-2)/2}(1)$, where $C_i$ are Gegenbauer polynomials. With uniform *probability* on the sphere, the addition theorem gives $\int P_iP_j\,d\mu=\delta_{ij}/d_i$, with $d_i=\binom{n+i-1}{i}-\binom{n+i-3}{i-2}$ and the subtracted term zero for $i<2$. A zonal integral operator with kernel $h(x\cdot y)$ has multiplier $\int h(t)P_i(t)\,d\mu(t)$ on this $d_i$-dimensional space. This follows by expanding $h$ in the $P_i$ and using the addition theorem for the harmonic projection.

Multiplication by $t$ in these polynomials has the tridiagonal row matrix $A$ given by
$$
 tP_i=A_{i,i+1}P_{i+1}+A_{i,i-1}P_{i-1},\qquad
 A_{i,i+1}=\frac{i+n-2}{2i+n-2},\quad A_{i,i-1}=\frac{i}{2i+n-2}.
$$
The lower term is absent at zero. This is a stochastic matrix. Expansion of the exponential (absolutely and uniformly, using $|P_i|\le1$) gives
$$
 K_{ik}(J)=(\exp(JA))_{ik}=d_k\int e^{Jt}P_i(t)P_k(t)\,d\mu(t).
$$
For $J>0$ all entries are positive. For $i<j,\ k<l$, $K_{ik}K_{jl}-K_{il}K_{jk}>0$. Indeed $e^{-J}K(J)$ is the transition kernel of the continuous-time nearest-neighbour chain with generator $A-I$ and unit jump rate. For two independent copies started at $i,j$, swap their continuations at their first meeting. Ordered and reversed endpoints reached after a meeting cancel in the determinant. Reversed endpoints require a meeting because jumps are nearest-neighbour and simultaneous jumps have probability zero. There is positive probability of reaching $k,l$ in order without a meeting. Move the upper copy high enough first, move the lower copy to $k$, then the upper one to $l$, scheduling just these finitely many jumps in time $J$. This is the order-two Karlin–McGregor argument. In particular $K_{ik}(J)/K_{i0}(J)$ increases strictly with $i$ for $k>0$.

An unobserved edge has multiplier $f_i(J)=K_{i0}(J)$. Multiplying its Gibbs kernel by $H=\sum_k b_kP_k$ changes the multiplier by the factor
$$
 R_H(i,J)=\sum_k \frac{b_k}{d_k}\frac{K_{ik}(J)}{K_{i0}(J)} .
$$
For $b_k\ge0$, this is positive for nonzero $H$, nondecreasing in $i$, and strictly increasing for nonconstant $H$. This applies to every power $t^a$, since $(A^a)_{0k}\ge0$ are its expansion coefficients.

## Closing a cycle

First assume all $J_e>0$. Composing the edge operators around a cycle $C$ and taking the trace gives its partition function and a probability distribution on degrees,
$$
 Z_C=\sum_{i\ge0}d_i\prod_{e\in C}f_i(J_e),\qquad
 \pi_i=d_i\prod_{e\in C}f_i(J_e)/Z_C.
$$
Insertion of $F$ contributes $U_i=\prod_{e\in C}R_{F_e}(i,J_e)$. Define $V_i$ for $G$ likewise, with $R_1=1$. Disjointness ensures the joint insertion contributes $U_i V_i$ on every degree. In particular the exact covariance on the ring is
$$
 \sum_{i<j}\pi_i\pi_j(U_j-U_i)(V_j-V_i).
$$
Every summand is nonnegative. The term $i=0,j=1$ already gives a strictly positive lower bound when both observables occur on the ring. Products and traces here converge absolutely, including after any fixed polynomial insertions. Indeed $K_{ik}(J)\le\sum_{r\ge |i-k|}J^r/r!$ since $A$ has unit row sums and jumps one step. Each edge multiplier after insertion is a finite linear combination of such entries and $d_i$ grows only polynomially. Equivalently the trace follows first for polynomial kernels using finite sums and then by uniform approximation of the exponential kernels.

## Bridges and the full graph

For a single bridge carrying one $P_r$ and one $P_s$, its covariance is
$$
 \frac{K_{rs}K_{00}-K_{r0}K_{0s}}{d_s K_{00}^2}.
$$
This is positive for $r,s>0$ and zero if either index vanishes. Bilinearity and nonnegative coefficients give the bridge statement. All its individual moments for nonzero factors in the stated cone are positive at $J>0$.

The blocks of each connected cactus are bridges or simple cycles. At a leaf block the unnormalized integral of its edge factors and its internal Gibbs density with its single articulation spin fixed is independent of the orientation of that spin, by simultaneous rotation. Integrating over it identifies the constant with the isolated-block integral. Peeling blocks, and factoring connected components, gives the product of the separate block expectations for $F,G,FG$. Each joint block moment is at least the product of its two positive single moments. Multiplying gives the result, with strictness exactly as stated. Continuity of the finite-spin integrals in all $J_e$ extends the weak inequality to zero couplings.

**Networks between observed bonds.** Any unobserved skeleton edge may be replaced by a finite zero-field ferromagnetic two-terminal network with private internal vertices. The same weak conclusion holds, and the strictness criterion persists if the observed and remaining bare couplings are positive and every replacement has a path of positive couplings between its terminals. In particular two arbitrary disjoint groups of observed bare bonds can alternate around a ring of such networks.

To see this, integrate the internal spins with terminal spins $x,y$ fixed. The effective kernel has a convergent expansion $\sum_m c_m(x\cdot y)^m$ with $c_m\ge0$. Expand the edge exponentials in powers of their dot products. At each internal vertex an odd tensor moment vanishes. Its moment of order $2j$ is the sum of all pairings of coordinate indices by Kronecker deltas, divided by $n(n+2)\cdots(n+2j-2)$, as follows by normalizing an isotropic Gaussian. After contraction the only terminal factors are $x\cdot x=1,\ y\cdot y=1,\ x\cdot y$. Closed index loops contribute $n$. All coefficients are nonnegative. Their total, evaluated at $x=y$, is at most $\exp(\sum J_e)$, justifying convergence and rearrangement. Each monomial has nonnegative harmonic coefficients by the recurrence. Thus a replacement edge merely contributes a nonnegative multiplier in the cycle trace. Unobserved bridge replacements integrate to positive constants. On a replaced cycle, degree zero has positive mass. Degree one also has positive mass under the path condition, since the first power of every coupling along one positive path and the zeroth power elsewhere yields a positive multiple of $x\cdot y$. The same two-degree lower bound proves strictness. Finite Taylor approximations inside the networks justify the transfer calculation by uniform convergence.

**Corollary for overlapping increases of couplings.** On any such cactus, for arbitrary $a_e,b_e\ge0$, the two functions $e^{\sum a_eX_e}$ and $e^{\sum b_eX_e}$ have nonnegative covariance. Indeed all off-diagonal entries of the Hessian of $\log Z(J)$ are nonnegative by the theorem for individual distinct edges. Its diagonal entries are variances. Integrating $a^\top \nabla^2\log Z(J+sa+tb)b$ over the unit square gives $Z(J+a+b)Z(J)\ge Z(J+a)Z(J+b)$, as asserted. This last argument applies to these exponentials even when the two increases share cycle edges.

## Relation to the problem and previous work

The scored frontier objective is one strictly negative covariance. This theorem excludes a class of searches and proves a positive result on that class. A direct local calculation in our 3 December research notes treated forests with ordinary edge observables. The public benchmark already reports forest, three-site and rank-one cases. The cycle identity above is the additional statement. [Problem 64](https://openrsi.foundation/openrsi-physics/#task-frontier-on-rotor-griffiths2)

Yohtaro Soga treats decorated tree skeletons and nonlocal observations along paths. That analysis allows observations which the present theorem does not cover. Here the observed bonds can collectively close a cycle, for example all four edges of a square. The forest case and the harmonic machinery have precedents. [Soga, Physics Commons #143](https://github.com/OpenRSI-Foundation/physics-commons/issues/143)

Erno Pirinen already proves positive covariance of **two individual bond powers** across a two-edge cut, including arbitrary two-terminal sides. The response of a single power increases with degree in that work. This includes two marked bonds on a ring. We make no priority claim for that pairing or that monotonicity. We also credit his terminal-kernel expansion, which we use in the network corollary. Our extension addresses products on arbitrarily many marked bonds, with the exact covariance identity for two groups (including alternating groups), and zonal factors. The exponential corollary on an ordinary cactus also follows from prior two-bond results by integrating mixed derivatives. Tomar studies single bonds on general graphs and products sharing a site in dimensions three and four. [Pirinen, #259](https://github.com/OpenRSI-Foundation/physics-commons/issues/259) · [Pirinen's proof](https://github.com/eprnn/rotor-bond-covariance/tree/pc621-v1) · [Tomar](https://www.mefyi.com/papers/o3-o4-bond-correlation/)

Herbst proves the independent-rotor case. For context on the invariant problem see also Abdesselam. Related work on homogeneous rings uses monotonicity in the Bessel order for an energy insertion. The proof here uses arbitrary-degree insertions and different couplings on the same closed cycle. [Herbst](https://arxiv.org/abs/2209.11850) · [Abdesselam](https://arxiv.org/abs/2207.07603) · [Related ring calculation](https://airr.science/papers/ARR-2026-5PXDYNR2ER89HTQG/versions/v2/)

The Gegenbauer recurrence and noncollision determinant are classical ingredients. [NIST DLMF §18.9](https://dlmf.nist.gov/18.9) · [Karlin and McGregor, Coincidence probabilities](https://msp.org/pjm/1959/9-4/pjm-v9-n4-p13-s.pdf)
