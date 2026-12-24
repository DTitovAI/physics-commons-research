# Two-section affinity and a finite-volume test for the scalar hypothesis

This supplement to the [main theorem](proof.md) uses raw partition functions throughout. The period here is in lattice steps. The letter $b$ in this file is an integer, independent of the physical buffer in the main theorem.

## 1. Finite regulator

Fix the spatial torus, faithful unitary realization of a compact group, normalized product Haar measure $\mu$ on spatial links, and Wilson coefficient $\beta\ge0$ multiplying $\operatorname{ReTr}U_p/m-1$ with $m$ the representation dimension. Put $W(x)$ equal to the product of the purely spatial plaquette weights at the slice $x$. Use $P$ for averaging the vertex gauge action. The full slice operator is
$$
 S=W^{1/2}P C P W^{1/2},\qquad
 C(x,y)=\prod_e \exp[\beta(\langle x_e,y_e\rangle-1)],
 \quad \langle u,v\rangle=\operatorname{ReTr}(u^*v)/m .
$$
Indeed a change of variables by the temporal link at each vertex gives one gauge average between successive slices, and $C$ commutes with simultaneous gauge transformations by trace invariance. Thus $PC=PCP$. The two factors $W^{1/2}$ recombine exactly once per slice. The nonzero spectrum is on the physical gauge-invariant space. Set $Z(b)=\operatorname{Tr}S^b$ for the *raw* integral, and $\Lambda>0$ the largest eigenvalue. The kernel is strictly positive. Its top eigenvector is positive and simple, by taking absolute values in the maximal Rayleigh quotient and excluding sign-changing maximizers. The eigenvector is gauge invariant.

For an exact positive factorization use independent standard Gaussians $z_e$ on the finite-dimensional real matrix space in the metric above. With Gaussian product law $\gamma$ define
$$
 H(x,z)=\prod_e\exp(\sqrt{\beta}\langle z_e,x_e\rangle-\beta),\qquad
 B=W^{1/2}PH .
$$
Since $|x_e|=1$, direct Gaussian integration gives $HH^*=C$. The square integral of $H$ is 1. Thus $B$ is Hilbert–Schmidt, $BB^*=S$, and both have nonnegative kernels. All trace formulas below are finite. This explicit factorization avoids assuming a pointwise positive kernel for an abstract square root of a positive operator.

## 2. Which two sections to compare

Let $2\le b<M$, where $M$ is the original period. Take the same action, spatial sides and coupling on the shorter periodic torus of length $b$. Define a probability density $p$ by
$$
 K=\begin{cases}
 S^n& b=2n,\\
 S^nB& b=2n+1 ,
 \end{cases}
 \qquad p(x,y)=K(x,y)^2/Z(b).
$$
For the even case $p$ is the joint density of two opposite spatial slices with respect to $\mu\otimes\mu$, by integration along the two arms. For the odd case use $\mu\otimes\gamma$, with the Gaussian section at the middle of the opposite step. Integrating that section restores exactly the original $S$ weight. Only the odd case uses an auxiliary variable. In both cases $KK^*=S^b$. Orientations of the two arms are opposite. Squaring a nonsymmetric transfer without the adjoint would change the measure.

For a density $u$ on the first section and $v$ on the second define affinity $\mathcal A(p,u v)=\int\sqrt{p\,u v}$. Let $A_b$ be its supremum over all such products and $\delta_b=\|p-p_Xp_Y\|_{\rm TV}$, with TV equal to half the $L^1$ distance. Then
$$
 \boxed{ A_b^2=\frac{\Lambda^b}{Z(b)}=:p_{0,b}. } \tag{1}
$$
In fact $K\ge0$ pointwise, so the supremum is the operator norm of $K/\sqrt{Z(b)}$. Taking absolute values of unit vectors loses nothing and each nonnegative unit vector is a square root of a probability density. Compactness gives attainment. Optimizing over the two *actual* marginals only need not attain the norm.

The inequalities $1-\mathcal A\le {\rm TV}\le\sqrt{1-\mathcal A^2}$ follow by pointwise comparison and Cauchy–Schwarz applied to the two square roots. Comparing both marginals to those of an optimizing product gives
$$
 1-\sqrt{p_{0,b}}\ \le\ \delta_b\ \le\ 3\sqrt{1-p_{0,b}}. \tag{2}
$$
If the joint law is within $\epsilon<1$ in TV of **any** product, (1) gives $p_{0,b}\ge(1-\epsilon)^2$ with no factor three.

## 3. Exact relation to the short-period input

Let $w_i=\Lambda_i^b/Z(b)$ be the probabilities including multiplicities. For $\theta=b/M$,
$$
 R(b,M)=\frac{Z(b)}{Z(M)^\theta}
         =\Big(\sum_i w_i^{1/\theta}\Big)^{-\theta},
 \qquad
 p_{0,b}^{-(1-\theta)}\le R(b,M)\le p_{0,b}^{-1}. \tag{3}
$$
Use $\sum_i w_i=1$ and the largest summand. For $b=\lfloor M/3\rfloor$, equations (1)–(3) prove the equivalence of
$$
 \lim_k\limsup_N R(b,M)=1,\qquad
 \lim_k\limsup_N(1-A_b^2)=0,\qquad
 \lim_k\limsup_N\delta_b=0. \tag{4}
$$
These implications hold for every group separately, even when the meshes at a fixed physical size have no limit for these scalar quantities. No passage from pointwise decay for individual functions to TV is used.

One-sided simplification for **ordinary** slices only. Let $b_-=2\lfloor M/6\rfloor$. Then $b_-\le b$, and the excited trace
$$
 r(u;y)=Z(u,y)/\Lambda(y)^u-1
       =\sum_{i>0}(\Lambda_i(y)/\Lambda(y))^u
$$
decreases with time at fixed spatial sides $y$. Consequently $R(b,M)-1\le r(b;y)\le r(b_-;y)$. Independence up to error $\epsilon$ from any product at $b_-$ gives the upper bound $(1-\epsilon)^{-2}-1$ on the last quantity. This implication suffices without any interpolation in $b$. Equivalence (4) uses the exact $b$. Replacing it by the next larger even length in a sufficient test is generally unsafe.

## 4. What the test can miss if restricted

Take on $d$ spins the tensor power of the symmetric Markov matrix with diagonal entries $(1+\eta)/2$ and off-diagonal entries $(1-\eta)/2$. At period $b=2n$, choose $0<\eta<1$ fixed and $d=\lfloor\eta^{-b}\rfloor$. On any fixed set of spins the two opposite slices approach independence. Yet $p_{0,b}=(1+\eta^b)^{-d}\to e^{-1}$, so (2) forbids independence of the full slices. This is a test of the logic for positive transfers, not a Wilson counterexample.

A distinct rounding test takes a positive symmetric matrix with eigenvalues $1,t,\ldots,t$ of dimension $d+1$, namely $tI+(1-t){\bf 1}{\bf 1}^{\!*}/(d+1)$, and $d=\lceil t^{-b}\rceil$. As $t\downarrow0$, $r(b)\to1$ whereas $r(b+1)\to0$. The example works with $b\to\infty$.

## 5. One fixed tolerance on a smaller four-torus

The change-of-side argument is adapted from [Huai-Ming Yu, §4, especially (8), (13) and (15)](https://raw.githubusercontent.com/hmyuuu/OP/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/PC-141-YM-E1/proof.md). Yu already controls the entire excited trace at certain periods, as well as the gap. Here we need that trace as early as $\lfloor M/3\rfloor$. We give a version with a factor of three at every step and a different starting measurement. No numerical optimum is claimed.

**Finite test.** Fix the group and the identical isotropic Wilson coefficient on all rectangles in this paragraph. Suppose that for one even $h\ge12$ the two opposite sections on
$$
                    h\times(18h)^3
$$
are within $1/8$ in TV of *some* product law. For every integer $M\ge18h$, with no divisibility assumption,
$$
 0\le R(\lfloor M/3\rfloor,M)-1
       \le \tfrac18\, 2^{-M/(54h)} . \tag{5}
$$
The spatial torus on the left is $M^3$. This is a deterministic test of probability laws. Agreement in a finite Monte Carlo sample does not certify TV on the full sections.

**Proof.** First, equation (1) gives
$r(h;(18h)^3)\le15/49$. At fixed transverse sides and $v\ge u$, monotonicity of sequence norms gives $r(v)\le r(u)^{v/u}$. Set $H=6h$. Thus
$r(H;(3H)^3)\le(15/49)^6<1/1024$.

Consider one step beginning at transverse side $s=3H$ with $r(H;s^3)\le r\le1/512$. Grow each of the three transverse sides to any length in $[s,3s]$, holding the designated time axis at $s$ for now. The free energy density $F(x)=\log Z(x)/\prod_i x_i$ decreases in every side by trace positivity and the sequence norm inequality in that direction. The original isotropic action is essential for permutation symmetry. Neither property is being applied to intermediate cut actions.

After $j$ changes put $v_j=\operatorname{vol}(x^j)/s$, let $y^j$ be the transverse triple, and define
$$
 d_j=H v_j[F(H,y^j)-F(s,y^j)]
     =\log(1+r_j)-\tfrac13\log(1+r(s;y^j)),
 \quad r_j=r(H;y^j).
$$
Thus $d_0\le r$ and $d_j\ge(2/3)\log(1+r_j)$. When moving the next side, $F(H,y^j)$ can only drop. The drop of $F(s,y^j)$ is at most $\log(1+r(s;y^j))/(s v_j)$, by expanding along the side being moved. It has the same transverse spectrum as the designated time axis since both sides are still $s$ before the move. As $v_{j+1}/v_j\le3$,
$$
              d_{j+1}\le3d_j+r_j^3 . \tag{6}
$$
For $0\le d\le1/8$ one has $e^{3d/2}-1\le2d$ by the geometric series bound. Hence whenever $d_j\le1/8$, $r_j\le2d_j$ and $d_{j+1}\le(25/8)d_j$. This induction is valid through $j=3$ since $(25/8)^3/512<1/8$. In particular $r_3\le64 r$.

If all three sides have tripled, replacing $H$ by $3H$ gives the next bound $r'\le(64r)^3$, or $512r'\le(512r)^3$. Iterate until $3H_j\le M<9H_j$ with $H_j=6h\,3^j$. Then $r(H_j;(3H_j)^3)\le2^{-3^j}/512$. Do the last transverse moves to $M$, possibly of zero length. Since $\lfloor M/3\rfloor\ge H_j$, the desired excited trace is at most $2^{-3^j}/8$. Inequality (3) above and $3^j>M/(54h)$ finish the proof.

**Continuum-scale consequence.** At every sufficiently large fixed $k$ and sufficiently fine mesh choose such an auxiliary $h=h_{Nk}$ at the coupling of the target lattice. If
$$
             \lim_{k\to\infty}\limsup_{N\to\infty} h_{Nk}/M_{Nk}=0, \tag{7}
$$
then (5) implies (1) of [the main theorem](proof.md). The choice of $h$ may vary with the mesh. Boundedness of $h a_N$ in physical units is not necessary. It could grow with the outer volume, so this implication does not require a fixed positive physical gap. This distinguishes the application here from a uniform physical gap estimate.

## 6. Direct four-dimensional check at small fixed coefficient

Here is an explicit regime in which the scalar hypothesis follows without any shorter-torus assumption. This is an application of the elementary single-site coupling argument for Dobrushin comparison. No novelty is claimed for high-temperature mixing.

Use the homogeneous measure, $M^3$ spatial sites, time length $2n=2\lfloor M/6\rfloor$, with all periods at least four. Set $\xi=18\beta<1$. Fix the entire spatial section at time zero to either of two configurations. For one unfixed link, changing one neighboring link changes the unnormalized log conditional density by at most $2\beta$ per common plaquette. Interpolate the two log weights linearly. The derivative of the probability of any event is a covariance of its indicator with the log-weight difference. By Cauchy–Schwarz the TV influence is bounded by $\beta$ per common plaquette. There are six incident plaquettes with three other links each.

Couple the two conditional measures, then repeatedly choose a uniform unfixed link and maximally couple its two conditional resamplings. Each marginal stays stationary. With $m_0$ unfixed links, the vector of mismatch probabilities satisfies
$$
 p^{t+1}\le (1-1/m_0)p^t+(D p^t+c)/m_0.
$$
Here $D$ is the matrix of influence bounds for distinct unfixed links and $c$ sums the bounds from fixed links. The inequality follows by changing neighbors one at a time. The row sums including $c$ are at most $\xi$. The linear part is a contraction in the maximum norm, hence $\limsup_t p^t\le\sum_{j\ge0}D^j c$. Each path from a link on the opposite section to a fixed link takes at least $n$ steps because a plaquette changes starting time by at most one. Thus each such mismatch has limsup at most $\xi^n/(1-\xi)$. A union bound over the opposite section controls the TV diameter of its conditional laws. Averaging over the first section gives
$$
 \delta_{2n}\le 3M^3\,\xi^n/(1-\xi).
$$
The even-length comparison in §3 now proves the scalar hypothesis uniformly on any fixed coefficient interval $0\le\beta\le\beta_*<1/18$, for every compact group in this normalization. This does not supply the matched word hypotheses on those lattices. The coefficient on the intended asymptotically free trajectory grows under refinement, outside this estimate.
