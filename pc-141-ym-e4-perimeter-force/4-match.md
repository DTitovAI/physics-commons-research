# IV. Recover the straight rectangle and match the coefficient

## Lower bound

Work on the subsequence of [II](2-lanes.md) with fixed corrections as in [III](3-endpoints.md). Put
$$
 \gamma=\frac{c_F}2\sum_{\pm}\|j_\pm+k_\pm\|_{\ell^2}^2 .
$$
Equations (8) and (9) give $C_0(F)\to d>0$ and $\limsup b(1-C_1(F)/C_0(F))\le\gamma$. The moment representation in [I](1-transfer.md) gives
$$
 C_n(F)\ge C_0(F)\left(\frac{C_1(F)}{C_0(F)}\right)^n,
 \qquad \liminf C_n(F)\ge d\,e^{-\gamma y}. \tag{10}
$$

We show that $q=p-F$ loses all its correlation at lag $n$. For $j=\lfloor\epsilon b\rfloor$ with $0<\epsilon<y$, (1) and (9) give
$$
 |C_j(p,F)-\langle p,F\rangle|\le \|F(X_j)-F(X_0)\|_2
 \le O_{\rm corr}(\sqrt\epsilon)+o(1).
$$
Since $C_j(F)\le C_0(F)$, inequality (5) with $i=s$ and (8) give
$$
 0\le \limsup C_j(q)\le \epsilon/D+O_{\rm corr}(\sqrt\epsilon)
$$
with $1/D=0$ for infinite $D$. Choose $y<Y<D/2$. At $l=\lfloor Y b\rfloor$ the diagonal $C_l(q)$ is bounded by $C_0(q)=O(1)$. By log-convexity
$$
 C_n(q)\le C_j(q)^{(l-n)/(l-j)} C_l(q)^{(n-j)/(l-j)} .
$$
The first exponent stays bounded below as $\epsilon$ decreases. Take the limsup first, then send $\epsilon$ to zero. Thus $C_n(q)\to0$. Cauchy–Schwarz in the positive form at lag $n$ gives $W(m,n)-C_n(F)\to0$. Equality of norms at time zero would generally be false.

Optimizing over the fixed corrections in (10) gives $\liminf W(m,n)\ge d\,e^{-\kappa y}$ on the chosen subsequence. Since (6) gives $d\ge e^{-C_1 x}$, every original sequence satisfies
$$
 \liminf W(m,n)\ge e^{-C_1 x-\kappa y}. \tag{11}
$$
Indeed the extraction can start on any subsequence realizing the lower limit. Now apply **only (11)** with sides interchanged to the auxiliary rectangle $(m,\lfloor\epsilon b\rfloor)$. This gives liminf at least $e^{-C_1\epsilon-\kappa x}$. By (5) and (6) its limsup on the original extracted subsequence is at most $d+\epsilon/D$. Hence $d\ge e^{-\kappa x}$. Substitute this in (10) and optimize again. The resulting universal lower limit is $e^{-\kappa(x+y)}$.

## Local upper bound

Here a fixed-box version of the score estimate of [Kim #6377](https://github.com/OpenRSI-Foundation/physics-commons/issues/6377) and [Titov #6744, part 3](https://github.com/DTitovAI/physics-commons-research/blob/913d76aa61d363848f09b2c794050ea3eb408b42/pc-141-ym-c3-free-rectangles/3-upper.md) suffices. Fix an integer $k\ge2$. Along each side omit $2k$ edges at each end. For each remaining edge leave free the parallel links with the same longitudinal coordinate and transverse sites in the strict interior of the radius $k$ cube in the sup norm around it. All other links are conditioned upon. For sufficiently large $b$ the four sides have room, including on the complementary arcs. Distinct arrays share no plaquette. Parallel links of a plaquette have the same longitudinal coordinate, opposite sides are far apart, and the two margins exclude orthogonal interactions near corners. Thus the conditional law factors. Each array affects just its central factor in the traced product.

Write $V_i$ for one free array, with fixed boundary links. Fix frames using only the two transverse spanning trees in the adjacent slices and one fixed parallel boundary link joining them. These edges can all be set to identity. In these frames every link in the two-slice cube is within $C_k\delta$ of identity, where $\delta$ is the maximum plaquette chord distance to identity there. Indeed close each edge along the tree and fill the resulting fixed loop by squares of the box. Thus $\mathbb E\delta=O_k(b^{-1/2})$ by (3). The frames are fixed under the conditional differentiation.

Let $A$ denote the nearest-neighbor Dirichlet Laplacian on the cube interior, tensor $I_8$, and $P=A^{-1}$. Denote the scalar inverse diagonal at the center by $G_k$. With left multiplication generators $iH_a$ from III let $S$ be the vector of derivatives of the conditional log density. Integration by parts in Haar measure in each constant real direction gives
$$
 \mathbb E_* SS^\top\preceq b(A+C_k\mathbb E_*\delta\,I). \tag{12}
$$
In fact the covariance quadratic form equals the mean negative second derivative along the simultaneous left rotations. At identity each face containing free links gives $\operatorname{Tr}(H_i-H_j)^2$ after division by $b$, with boundary generators zero, and these faces run once over transverse edges touching the interior. Fixed-box smoothness and the preceding chord control bound the difference by $C_k\delta$ times the sum of the squared direction components. This proves (12), including configurations far from identity.

For a complex unit vector $v$ put $w=\mathbb E_*V_0 v$. Write $J$ for the mean derivative matrix of $V_0v$, with columns $iH_a w$ at the center and zero elsewhere. Then $\mathbb E_*[(V_0v-w)S^\top]=-J$. Expanding the nonnegative mean squared norm of $V_0v-w+b^{-1}JPS$ and using (12) gives
$$
 1-\|w\|^2\ge b^{-1}\left(\operatorname{Tr}(JPJ^*)-C_k\mathbb E_*\delta\,\operatorname{Tr}(JP^2J^*)\right).
$$
The first trace is $c_F G_k\|w\|^2$ and the second is bounded by $C_k$. Solving and taking square roots gives
$$
 \|\mathbb E_*V_0\|_{\rm op}
 \le 1-c_F G_k/(2b)+C_k(b^{-2}+b^{-1}\mathbb E_*\delta).
$$
The same holds for the adjoint. Bound the normalized trace by the product of the conditional operator norms. Each is at most 1, so telescoping against the constant factors $1-c_FG_k/(2b)$ costs at most the **sum** of the displayed nonnegative errors. The expectation of that sum is $o(1)$ at fixed $k$, since there are $2(m+n)-16k=O(b)$ tests. Thus $\limsup W(m,n)\le e^{-c_FG_k(x+y)}$.

Finally $G_k\uparrow G(0)$ by the killed-walk expansion. For example expand the inverse as $1/6$ times the sum of transition powers of simple random walk killed at the boundary. Closed-path terms increase to the unrestricted ones. Fourier summation with a radial factor tending to 1 gives the integral in the main statement by domination near the integrable quadratic singularity. This matches the lower bound and proves Theorem 1.

[Return to Corollary 2](proof.md) · [V. Long-time force](5-static.md)
