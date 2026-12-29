# Two qutrits · A separable neighbourhood of a path

This appendix concerns the rank-four test family in [Problem 70](https://openrsi.foundation/openrsi-physics/#task-frontier-appt-separability). Write
$$
 t=(1+\sqrt{17})/4,\qquad R(X)=I+tX,\qquad
 \rho(X)=R(X)/(9+4t)
$$
for a rank-four orthogonal projector on $\mathbb C^3\otimes\mathbb C^3$. The absolute-PPT threshold for this spectrum is given by [Arunachalam, Johnston and Russo, Theorem 7](https://arxiv.org/abs/1405.5853). Absolute PPT is invariant under arbitrary global unitary changes of eigenbasis. We study separability at specified orientations. Distances below are **Hilbert–Schmidt distances of projectors**, not trace distances of states.

The [two seeds](seeds.json) are the column arrays from records integer_106 and integer_84 of the December 10 construction associated with [issue 431](https://github.com/OpenRSI-Foundation/physics-commons/issues/431). The data needed here are included in full. For each record form $Q=V(V^*V)^{-1}V^*$ from its columns. Let $A$ be integer_106 with its rows permuted in zero-based order $1,2,0,7,8,6,4,5,3$ before forming the projector. This permutation is local. Let $B$ be integer_84 unchanged. Let $P(s)$, $0\le s\le1$, be the shortest Grassmann path between them, running at constant speed in every principal plane. Write $M=P(1/2)$.

**Results.**

1. Two strengthened endpoint certificates already suffice to cover the entire path with two particular locally rotated balls.
2. A single choice of diagonal allocations certifies separability of $I+2.1P(s)$ for all $s$. Consequently $\rho(X)$ is separable for every rank-four $X$ at distance at most $0.511$ from any point of the path. This also works at any smaller nonnegative $t$ by convexity.

These are constructive local estimates for the indicated family.

## Two elementary tools

**Separable balls.** If $I+vQ$ is separable for $v\ge4/3$, then $\rho(X)$ is separable whenever
$$
 \|X-Q\|_F\le r(v),\quad
 r(v)^2=\frac{16tv-4(t+v)-9-\sqrt{7(16v^2-8v-9)}}{4tv}.
$$
For completeness put $\Phi(H,K)=8\operatorname{tr}(HK)-\operatorname{tr}H\operatorname{tr}K$ and write $\Phi(H)=\Phi(H,H)$. For $S=I+vQ$, $\Phi(S)=16v^2-8v-9>0$, $\Phi(R(X))=7$, and
$D=\Phi(R(X),S)=16tv-4(t+v)-9-4tv\|X-Q\|_F^2$.
The radius condition gives $D\ge\sqrt{7\Phi(S)}$. The residual $H=R(X)-DS/\Phi(S)$ has $\Phi(H)\le0$ and $\Phi(S)\operatorname{tr}H\ge160v(v-t)>0$. It lies in the [Gurvits–Barnum separable ball](https://arxiv.org/abs/quant-ph/0204159). This is the rule in [the earlier note, Section 2](https://github.com/DTitovAI/physics-commons-research/blob/837b13b45d9a285ee8e652e26c7c39a4ccbdfbbf/problem-70-asymmetric-sectors/README.md).

**Two-column test.** Write $I+vX$ as three by three blocks in Bob's coordinate with Alice matrices $Y_{jk}$. For each $j<k$ retain the two block columns and rows, giving the diagonal blocks weights $c_{jk}$ and $c_{kj}$ and leaving the off-diagonal pair unchanged. The nonnegative matrix $c$ has zero diagonal and row sums one. If all three resulting operators and their Bob partial transposes are positive semidefinite, their sum is separable by the [two-by-three PPT criterion](https://arxiv.org/abs/quant-ph/9605038). Positivity for a continuum of projectors is treated below.

## Two balls from the endpoints

Here is a useful general observation. A projector ball of radius $r<1$ is convex along the shortest principal-angle path between any two members with no right principal angle. To see this, fix the centre $D$ and take one moving unit column $a(s)$ with orthogonal unit tangent direction $b(s)$ in its principal plane. The tangent is in the kernel of the moving projector. At either endpoint $E$,
$$
 \langle a,Da\rangle\ge1-\|D-E\|_F^2/2,\qquad
 \langle b,Db\rangle\le\|D-E\|_F^2/2 .
$$
These bounds follow from the two traces of lost weight for projectors of identical rank. The difference of the two expectations is positive at both ends. It is a sinusoid with angular sweep $2\theta<\pi$, hence stays positive by sine interpolation. The second derivative of $\langle a,Da\rangle$ is minus $2\theta^2$ times that difference. Stationary columns have zero derivative. Thus the squared distance to $D$ is convex on the path.

In [witness.json](witness.json) divide the entries of each allocation matrix by 1000. In the displayed ordering of $A$ and $B$, the two-column test succeeds at $v_A=9/4$ and $v_B=49/20$. Divide the Gaussian integer matrices $K,L$ there by 1000 as well. Both are skew-Hermitian. Use the local product of their unitary Cayley transforms $(I+K)(I-K)^{-1}$ and $(I+L)(I-L)^{-1}$ to rotate the corresponding centre. Call the results $D_A,D_B$. The verified inequalities are
$$
 \max(\|D_A-A\|_F,\|D_A-M\|_F)<0.520<0.554<r(v_A),
\quad
 \max(\|D_B-B\|_F,\|D_B-M\|_F)<0.546<0.602<r(v_B).
$$
Convexity applied to each half proves assertion 1. Rotating the centres preserves the separable seed, without rotating the path.

## A wider tube from a single allocation

At $v=21/10$ use throughout
$$
 c=\frac1{100}\begin{pmatrix}0&48&52\\44&0&56\\46&54&0\end{pmatrix}.
$$
The interval calculation checks all six blocks at $s=j/16$, $0\le j\le16$, subtracting $0.009I$ first. The computed projector has operator error below $10^{-10}$, hence Frobenius error below $3\cdot10^{-10}$.

All principal angles $\theta_i$ are less than $3/4$ by the gap check below. The principal-plane formula gives
$\|P''(s)\|_F^2=8\sum_{i=1}^4\theta_i^4$. On an interval of length $1/16$ the linear interpolation error in Frobenius norm is at most $\sup\|P''\|_F/(8\cdot16^2)<0.4/16^2$. This follows by integrating the second derivative with the Dirichlet Green kernel on the interval. The linear part of each block map has Frobenius norm amplification at most $v$, since restriction, weighting and partial transpose have norm at most one for that norm. Its operator norm error is no larger. Therefore the loss
$$
 \frac{21}{10}\left(3\cdot10^{-10}+\frac{0.4}{16^2}\right)<0.009
$$
is absorbed for every $s$, proving uniform separability. The radius formula gives $r(21/10)>0.511$.

## Certified calculation of the nodes

For two projectors $E,F$ on this arc the midpoint projector is
$(I+\operatorname{sign}(E+F-I))/2$. Each principal plane contributes eigenvalues $\pm\cos\theta$ to $E+F-I$ and the positive eigenvector bisects the angle. The common complement contributes $-1$. The check $(A+B-I)^2>0.74^2 I$ implies $\theta_i<3/4$ since $\cos(3/4)<0.74$. Subarcs have at least the same gap.

For $H=E+F-I$ iterate $g(H)=(3H-H^3)/2$ six times. On absolute eigenvalues in $[0.74,1]$ the error $e=1-|x|$ contracts to at most $3e^2/2$. The midpoint operator error is below $0.39^{64}<10^{-24}$. The polynomial map is 4-Lipschitz in operator norm on the ball of radius 1.1 by a telescoping expansion of the cubes. If endpoint operator errors are at most $\epsilon$, the next error is at most $10^{-24}+4^6\epsilon$, counting the factor two in forming the sum and one half in taking the midpoint. All intermediate perturbations are below 0.1 by that same bound before division by two. Starting at zero gives error below $10^{-10}$ through depth four.

[rigid.py](rigid.py) encloses the polynomial evaluations and determinants with 352-bit Arb complex balls via python-flint. The error bound just derived concerns analytic truncation, in addition to the enclosed arithmetic. Positive leading principal minors are checked on Hermitian matrices.
