# I. Transfer estimates on a finite periodic lattice

We use the conventions of [the main statement](proof.md). Assume $N\ge5$ and $b$ sufficiently large. For a matrix let $|A|^2=\operatorname{Tr}(A^*A)/3$, with corresponding probability norm $\|A\|_2$. The **input** real coordinates of each complex link use the unnormalized Euclidean metric $\operatorname{ReTr}(A^*B)$. Write $D(m,n)=2(1-W(m,n))$. This is the mean squared difference of the transports along the two routes round the rectangle. We give details to keep control of the simultaneous size limit. The starting methods are [Yu #4733](https://github.com/OpenRSI-Foundation/physics-commons/issues/4733) and [Titov #6476](https://github.com/OpenRSI-Foundation/physics-commons/issues/6476).

## A cut in any one direction

On all the positive spatial links $X$ of a slice, with product Haar measure, put $J=MKM$, where $M$ multiplies by the exponential of half the spatial plaquette action in the density, and $K(X,Y)=\exp(b X\cdot Y)$. Let $\Pi$ be averaging over spatial vertex gauges. It commutes with $J$ since simultaneous gauge changes act orthogonally on the ambient link coordinates. The monomial expansion of $K$ is a sum of positive rank-one kernels with finite summed trace (integrate the diagonal), and polynomials are dense by separation of points. Thus $J$ is positive trace class and injective. Write $T=J\Pi$.

Gauge the time links to the identity except for one seam. Haar invariance on each slice removes the changes of variables. The seam inserts $\Pi$ and the partition function is $\mathcal Z=\operatorname{Tr}T^N$. For $0\le j\le N-1$ keep the seam in the complement of a marked segment. The joint kernel of its two ends is
$$
 J^j(X,Y)T^{N-j}(Y,X)/\mathcal Z
$$
with a delta kernel at $j=0$. In particular both marginals are the same. For a matrix field $F$ on one slice put $C_j(F,G)=\mathbb E\operatorname{Tr}(F(X_0)^*G(X_j))/3$ in this gauge, and $C_j(F)=C_j(F,F)$. With $J$ eigenpairs $(\psi_\gamma,t_\gamma)$ and invariant ones $(\phi_\nu,t_\nu)$ one obtains
$$
 C_j(F)=\frac1{3\mathcal Z}\sum_{u,v,\nu,\gamma}
 t_\nu^{N-j}t_\gamma^j
 |\langle\psi_\gamma,F_{uv}\phi_\nu\rangle|^2 .
$$
At zero use Parseval. For a straight spatial line $p_m$, $C_j(p_m)=W(m,j)$ by temporal gauge. Positivity is strict for this nonzero field. In any direction we have a positive moment representation in the lag with ratios $z=t_\gamma/t_\nu>0$. Ratios above one are allowed. The forms are positive semidefinite, $C_j(F)\le C_0(F)$ by ordinary Cauchy–Schwarz, and their diagonals are convex and log-convex (where nonzero). Since $1-z^j\le j(1-z)$,
$$
 \|F(X_j)-F(X_0)\|_2^2\le j\|F(X_1)-F(X_0)\|_2^2 . \tag{1}
$$
This uses neither lattice parity nor an infinite-time projection.

## One-step cost

For a bounded smooth real-coordinate function $G$ with matrix output let $F(X)=\mathbb E_\xi G(X+\xi/\sqrt b)$ with independent standard real Gaussian input. Then
$$
 \|F(X_1)-F(X_0)\|_2^2
 \le \mathbb E_X\operatorname{Var}_\xi G(X+\xi/\sqrt b)
 \le b^{-1}\mathbb E_{X,\xi}\sum_i|\partial_i G(X+\xi/\sqrt b)|^2. \tag{2}
$$
Variance uses the output metric. For the first inequality delete $K$ from the one-step density. What remains, $M(X)T^{N-1}(Y,X)M(Y)/\mathcal Z$, is positive semidefinite. For real scalar output take the Gaussian vectors
$$
 e_X(z)=e^{\sqrt b X\cdot z-b|X|_{\rm in}^2/2},
 \qquad v_X(z)=e_X(z)[G(z/\sqrt b-X)-F(X)].
$$
Completing the square gives $\langle v_X,v_Y\rangle$ equal to $K(X,Y)$ times the common-noise covariance of the two outputs minus $K(X,Y)(F(X)-F(Y))^2$. The mean of $z$ under the shifted Gaussian is $\sqrt b(X+Y)$. Integrate against the deleted kernel and bound covariance by the mean of the variances. Sum in orthonormal output components. The final inequality is Gaussian Poincaré, immediate from the Hermite expansion where the gradient weights every nonconstant squared coefficient by its degree.

We need exact averaging on simple paths and the correct tangent projection. Take a smooth compactly supported map $\rho$ on complex matrices equal near $SU(3)$ to the unitary polar factor divided by the principal cube root of its determinant. Multiply by an invariant cutoff between zero and one equal to one near the group, for instance a smooth function of $|A^*A-I|^2+|\det A-1|^2$ supported sufficiently close to zero. Extend by zero. This is a contraction in output operator norm, equivariant for left and right group actions and compatible with conjugation and adjoints. At $I$ its derivative takes the anti-Hermitian part and removes the trace. By equivariance at any group element this is orthogonal tangent projection.

For $U\in SU(3)$, $\mathbb E_\xi\rho(U+\xi/\sqrt b)=a_b U$ with $a_b$ real by the symmetries at $I$ and $a_b=1+O(1/b)$ by Taylor's formula. Use $\Phi=\rho/a_b$ and adjoints for reverse edges. A product along a path using every unoriented edge at most once has noise mean exactly the original transporter. For paths of length at most $B b$ each noisy product and each single-edge derivative are bounded by constants depending only on $B$, since $a_b^{-Bb}=O_B(1)$. For an average $f$ of such transports with usage probabilities $p_e$,
$$
 \|f(X_j)-f(X_0)\|_2^2\le C_B (j/b)\sum_e p_e^2. \tag{3}
$$
Indeed the derivative in each input coordinate is bounded by $C_Bp_e$. In particular a single link gives $D(1,1)\le C/b$. Applying (1) in both directions gives $D(m,n)\le Cmn/b$.

## Routing and a preliminary uniform bound

For $m,n<N/2$ we claim
$$
 D(m,n)\le C(m+n)/b,\qquad
 -\log W(m,n)\le C[(m+n)/b+mn/b^2]. \tag{4}
$$
For the first estimate it suffices to take $m,n\le b$ since $D\le4$. For a dyadic width $s$ with $2\ell_s<m$, $\ell_s=2(s-1)$, take labels $0\le u,v<s$ uniformly. Use slice coordinates $(x,y,z)$. For $k=1,2,4,\ldots,s/2$ start the stage at $(2(k-1),u\bmod k,v\bmod k)$. Move forward $2k$ steps in $x$, indexed $a=0,\ldots,2k-1$. Just before step $u\bmod k$ move $k$ units in $y$ if the bit of weight $k$ in $u$ is on. Just before step $k+(v\bmod k)$ do the same in $z$ with $v$. Continue on the middle straight lane to $(m-\ell_s,u,v)$ and return by the reversed reflection of the initial stages in $x=m/2$. Width one gives the original line. Paths are edge-simple and have length $m+2u+2v$.

On a stage each forward edge fixes both residues modulo $k$. A transverse edge fixes the changing residue by the forward layer and the other one by its transverse position. Thus $p_e\le k^{-2}$, and $\sum p_e^2\le4/k$ per stage since $\sum p_e\le4k$. The two ends have disjoint edges and the middle costs at most $m/s^2$. The total is $O(1+m/s^2)$.

Interchanging consecutive perpendicular runs of lengths $r,h$ costs $\sqrt{D(r,h)}$ in root mean square, by unitary invariance. Backtracks cancel. Sorting a prefix through successive dyadic stages into coordinate order needs a bounded number of interchanges per stage: merge the already sorted three runs with at most five new ones. Each run is $O(k)$, and the single-axis displacements in this monotone prefix are at most $\ell_s$ or $s-1$. By the area bound the sum of costs is $O(s/\sqrt b)$ per end. Reflect at the other end. After sorting into transverse moves first and forward moves last, the middle and both forward runs form one length $m$ segment. Moving it back to the axis costs two further swaps.

Take $s$ comparable to $m$ (largest dyadic at most $m/4$, or one for small $m$). Sorting and the two swaps cost $O(m/\sqrt b)$. Average, apply (3) at lag $n$ and pay for the changes at both ends of the lag by the triangle inequality. This gives $D(m,n)\le C(m^2+n)/b$. Now assume $m\ge n$ by interchange of axes. Repeat with $s$ comparable to $\sqrt m$ satisfying the same geometry. The end costs are $O(\sqrt{m/b})$, and for each last swap apply the just-proved bound with **short dimension first**, $D(h,m)\le C(h^2+m)/b$ for $h<s$. The usage sum remains bounded. This proves the first estimate.

For the second estimate cap both sides at $r=\lfloor cb\rfloor$ with $c>0$ a sufficiently small absolute constant. At the capped lengths $m',n'$ we have $W\ge1/2$ and $-\log W\le C(m'+n')/b$. Separate log-convexity from the zero side, where $W=1$, bounds the original negative logarithm by $mn/(m'n')$ times this. Expanding gives (4). The constants are uniform, including when $N$ itself is smaller than $2r$.

[II. Transverse averaging](2-lanes.md)
