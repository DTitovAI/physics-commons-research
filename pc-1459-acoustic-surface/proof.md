# An acoustic lattice surface coefficient, including arbitrary joint cooling

## 1. Statement and formula

Consider the oscillator Hamiltonian with unit kinetic term and real translation-invariant scalar finite-range potential $K$ on $\mathbb Z^d$, $d\ge3$. Its even trigonometric symbol $k$ is positive off the origin and has positive definite Hessian there, with $k(0)=0$. This includes $k(p)=4\sum_i a_i\sin^2(p_i/2)$ for $a_i>0$. Use the infinite-volume centered Gaussian state with the ordinary spectral density, without a zero-mode atom. In vacuum-$I$ units set
$$
 w=\sqrt k,\quad c=\coth(\beta w/2),\quad V=\operatorname{diag}(X,P)=\operatorname{diag}(c/w,cw),\quad
 M=M_{\beta,t}=V+it\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad 0\le t<1.
$$
At $\beta=\infty$ take $c=1$. All Fourier integrals use normalized Haar measure. The position variance is finite even at positive temperature because $d>2$. Use restrictions of this state, not the Gibbs density of a finite periodic free zero mode.

Let $A=A_\ell=(\ell D)\cap\mathbb Z^d$ for a bounded closed convex body $D$ with interior. Define $I_\beta(A:A^c)$ in nats by exhausting the exterior by finite sets. Write $S_\ell=\ell^{d-1}$.

**Theorem.** For every $\beta_0>0$ there is a continuous strictly positive finite coefficient $C_\beta(D)$ on the compactified interval $[\beta_0,\infty]$ with
$$
 \lim_{\ell\to\infty}\sup_{\beta_0\le\beta\le\infty}
 \left|S_\ell^{-1} I_\beta(A:A^c)-C_\beta(D)\right|=0. \tag{1}
$$
In particular the coefficient is $C_\infty(D)+o(1)$ on cooling. The same leading vacuum term holds along **every** $\beta(\ell)\to\infty$. The theorem concerns a massless scalar branch. No claim about all quasi-free systems or the next term is made.

Here is a coefficient using bounded symbols. For $0<u\le1$ put
$$
 N=((M+uI)^{-1}+uI)^{-1},\qquad R=I-uN .
$$
Use $R_z=R_{x,x+z}$ for Fourier blocks. For a closed step sequence $z_1+\cdots+z_j=0$, let $W(n)$ be the width of $\{0,z_1,z_1+z_2,\ldots,\sum_i z_i\}$ in direction $n$. Then
$$
 C_\beta(D)=\tfrac12\lim_{u\downarrow0}\int_0^1
 \sum_{j\ge2}\frac1j
 \sum_{\sum z_i=0}\operatorname{Re}\operatorname{tr}(R_{z_1}\cdots R_{z_j})
 \int_{\partial D} W(n_x)\,dS_x\,dt. \tag{2}
$$
Take the sums by length. At fixed $u$ their length tail is geometrically controlled. The clipping limit in (2) is uniform in temperature on the stated interval.

The Gaussian determinant integral and closed-walk geometry follow [Commons #3969, pinned proof](https://github.com/xiaohuang-6/pc-1459-convex-entropy/blob/1dfe6bd2251bd5ff85f405542005a3607eb2d72b/proof.md). The unbounded covariance and the nonuniform positivity at the cold endpoint require other estimates. The main steps below are a surface estimate for two-sided spectral clipping and an integrable estimate near $t=1$.

## 2. Determinants and clipping

Subscripts on symbols denote compressions of their translation-invariant kernels. For a positive matrix on $A\cup B$ with off-diagonal block $H$, put
$$
 T=M_A^{-1/2} H M_B^{-1/2},\quad
 J=\log\det M_A+\log\det M_B-\log\det M_{A\cup B},\quad
 E=\operatorname{Tr}\left[M_A(M_{A\cup B}^{-1})_A-I\right].
$$
The Schur complement gives, for the singular values $s_i$ of $T$ padded with zeros to the row count,
$$
 e_i=s_i^2/(1-s_i^2),\quad E=\sum_i e_i,\quad J=\sum_i\log(1+e_i).
$$
Also $J=\log\det M_A+\log\det(M_{A\cup B}^{-1})_A$. For finite regions the quantum mutual information is $\frac12\int_0^1 J\,dt$. Indeed each symplectic eigenvalue $\nu\ge1$ contributes $1-\log2+\frac12\int_0^1\log(\nu^2-t^2)\,dt$ to the entropy, by direct integration. Apply Williamson congruence and cancel constants. See [Weedbrook et al.](https://arxiv.org/abs/1110.3234) for the Gaussian entropy convention.

With $A$ fixed and $B$ exhausting its complement, $(M_{A\cup B}^{-1})_A$ increases to $(M^{-1})_A$ where the latter means the Fourier compression of the pointwise inverse. In fact the quadratic form on a test polynomial $f$ supported in $A$ is the supremum of
$2\operatorname{Re}\int f^*g-\int g^*Mg$
over vector polynomials $g$ supported on the growing set. In the weighted norm these polynomials are dense. For example truncate $M^{-1}f$ by amplitude, then approximate the bounded truncations in $L^2(\operatorname{tr}M\,dp)$ by continuous functions and polynomials. The full optimum is finite by integrability of $M^{-1}$. This argument works for each symbol used below. Thus $E,J$ increase to
$$
 E_A(M)=\operatorname{Tr}[M_A(M^{-1})_A-I],\quad
 J_A(M)=\log\det M_A+\log\det (M^{-1})_A.
$$
Monotone convergence applies to the entropy integral. Both expressions are invariant under inversion of the symbol.

On adding $uI$ in finite volume, $T$ acquires a contraction on each side. Each ordered $s_i$ decreases weakly. Since $\log(1+x)$ is increasing and 1-Lipschitz on the positive axis, passage to the exhaustion yields
$$
 0\le J_A(M)-J_A(M+uI)\le E_A(M)-E_A(M+uI).
$$
Apply this also to $(M+uI)^{-1}$. Inversion invariance gives
$$
 0\le J_A(M)-J_A(N)\le E_A(M)-E_A(N). \tag{3}
$$
This compares surface quantities directly.

## 3. Fourier control and the trace budget

Constants below can depend on the potential, dimension, body and $\beta_0$. Dependence on $(1-t)^{-1}$ is at most a fixed power unless specified otherwise. Use $\langle z\rangle=1+|z|$. A symbol of order $a>-d$ here has derivatives bounded near zero by $C_j |p|^{a-j}$ through every fixed order $j$, with smooth bounds elsewhere. Its Fourier blocks are $O(\langle z\rangle^{-d-a})$. Indeed on a dyadic annulus of radius $r$ integration by parts gives $C_b r^{d+a}(1+r|z|)^{-b}$ with $b>d+a$, which sums as asserted. Constants may be subtracted for nonzero Fourier indices. A finite difference in a spatial argument increases the symbol order by one through its Fourier factor.

Write $a=X+u,\ b=P+u,\ h=ab-t^2$ and $g=1+u(a+b)+u^2h$. The symbol $Q=N^{-1}$ and $N$ have entries
$$
 Q=\frac1h\begin{pmatrix}b&-it\\it&a\end{pmatrix}+uI,\qquad
 N=\frac1g\begin{pmatrix}a+uh&it\\-it&b+uh\end{pmatrix}.
$$
The case $u=0$ gives $M^{-1},M$. Uniformly for $0\le u\le1$ and all the indicated temperatures the orders (ignoring the additive constant $uI$ in $Q$) are at least
$$
 Q:\begin{pmatrix}1&0\\0&-1\end{pmatrix},\qquad
 N:\begin{pmatrix}-2&0\\0&0\end{pmatrix}. \tag{4}
$$
To see this, $w\asymp |p|$ near zero with order one. For $x>0$, $|x^j\partial_x^j\coth x|\le C_j\coth x$ by the expansion at zero and exponential decay of the derivatives at infinity. Hence $a,b$ have relative derivative bounds $C_j|p|^{-j}$, and $ab\ge1$, $h\ge(1-t^2)ab$. The same relative bounds hold for $h,g$ up to powers of $(1-t)^{-1}$. Now $a\lesssim |p|^{-2}$, $b\lesssim1$, $1/a\lesssim |p|$, $1/b\lesssim |p|^{-1}$, and $(a+uh)/g\le a$, $(b+uh)/g\le b$. Differentiating the displayed ratios gives (4).

The identity $NQ=I$ gives the exact boundary formula
$$
 E_A(N)=-\sum_{x\in A,\,y\notin A}\operatorname{tr}(N_{y-x}Q_{x-y}). \tag{5}
$$
For the bulk convolution at zero, in each product one symbol factor is bounded and continuous away from zero and the other integrable. Smooth the bounded factor by a positive approximate identity with Fourier multipliers tending to one and bounded by one. Dominated convergence applies in momentum and in the series because each product of matching entries at $z\ne0$ is $O(\langle z\rangle^{-2d+1})$ by (4). This proves the identity even if an entry is not square integrable.

For $\ell\ge1$ the number of crossing pairs at displacement $z$ is at most $C S_\ell |z|_1$, by telescoping coordinate unit shifts and counting intervals on lines. Consequently
$$
 E_A(M)\le C S_\ell(1-t)^{-b_*},\qquad
 \lim_{u\downarrow0}\sup_{\ell\ge1,\ \beta\ge\beta_0}
 S_\ell^{-1}|E_A(M)-E_A(N)|=0 \quad (t<1). \tag{6}
$$
Here $b_*$ is a finite constant. Indeed $\sum_{z\ne0}|z|\langle z\rangle^{-2d+1}<\infty$ for $d>2$. At fixed $t$ all individual Fourier coefficients are continuous jointly in $(u,1/\beta)$ down to zero by the integrable symbol bounds. Compactness makes the convergence uniform. This proves (6) and explains the dimension restriction.

## 4. The entropy endpoint

The power in (6) need not be integrable. We prove instead
$$
 J_A(M)\le C S_\ell (1-t)^{-1/2}\left(1+|\log(1-t)|\right). \tag{7}
$$
First take a finite exterior $B$. In the matrix $H=M_{A,B}$ each order-$m$ spatial difference of a block at distance $r$ is bounded by $C_m(1+r)^{-d+2-m}$, independently of $t$ by (4) at $u=0$ or directly from $X,P$. We approximate **rows** of $H$ before applying the two normalization factors of $T$.

Let $W$ be a dyadic integer larger than a fixed dimensional constant. Keep unchanged the rows of lattice depth $\operatorname{dist}_\infty(x,A^c)<W$. For a dyadic depth layer $D'\le\operatorname{dist}_\infty(x,A^c)<2D'$ with $D'\ge W$, use grid cells of side $\lfloor\sqrt{D'}\rfloor$. There are at most $C S_\ell D'/(D')^{d/2}$ cells meeting the layer. Indeed all their sites lie inside $A$ within $3D'$ of the complement. The number of sites at depth $\le h$ is at most $C S_\ell h$ for $h\ge1$. To check this last fact, put an inball of radius $r_0\ell$ in $\ell D$. Contraction about its center by factor $1-\sqrt d(h+2)/(r_0\ell)$ leaves an inner body with an added ball of radius $\sqrt d(h+2)$ still inside $\ell D$. Count disjoint unit cubes about the shallow sites in the difference between an outer expansion by $\sqrt d$ and this inner body. The volume bound follows by homothety, or by the whole volume when $h$ is comparable to $\ell$ or larger.

Within each cell approximate the row dependence by a polynomial of degree $<12$ in each coordinate, separately for each column and matrix entry. The entrywise error at $(x,y)$ is bounded by
$$
 C(D')^6(1+|x-y|)^{-d+2-12}.
$$
For detail, use Newton forward interpolation from the low corner. In one coordinate the omitted remainder after degree 11 is bounded by $\binom h{12}$ times the largest twelfth difference up to offset $h$ (zero if $h<12$), by repeated summation. Apply the coordinate expansions in succession. Each retained difference of degree $i$ in an earlier coordinate brings a factor at most $C(D')^{i/2}$ and the extra difference improves decay by $i$ powers. All intermediate distances are comparable to $|x-y|\ge D'$ for $W$ large. Thus the bound holds for the tensor polynomial. Restrict its rows back to the layer.

The total rank of the approximant is at most $C S_\ell W$, since the deep-cell series $\sum_{D'\ge W}(D')^{1-d/2}$ is dyadic and converges. The error summed over absolute values of all entries is at most
$$
 C S_\ell \sum_{D'\ge W}D'\,(D')^6 (D')^{2-12}
 \le C S_\ell W^{-3}.
$$
The two whitening matrices need not have bounded operator norms. But for a coordinate vector on either side,
$\|M_A^{-1/2}e_x\|^2\le ((M^{-1})_A)_{xx}\le C/(1-t)$,
and likewise on $B$. This follows from inverse compression and $M\ge(1-t)V$ with integrable diagonal of $V^{-1}$. Each entry error is rank one after whitening and costs at most $C/(1-t)$ times its absolute value in trace norm. Thus after the first $C S_\ell W$ singular values of $T$, their sum is at most $C S_\ell W^{-3}/(1-t)$ by the trace-norm low-rank approximation inequality.

Take $W\asymp(1-t)^{-1/2}$, rounding upwards and respecting the minimum size. Include any additional singular values above $1/2$ with the first ones. The resulting count is at most $C S_\ell W$. Their contribution to $J$ is bounded by $m\log(1+E_A(M)/m)$ with $m=C S_\ell W$, by concavity and monotonicity in the count. Remaining terms satisfy $-\log(1-s^2)\le 2s$ and are bounded by twice the tail estimate. This proves (7) uniformly in $B$, hence in the exhaustion. It also bounds $J_A(N)$ by (3).

## 5. Surface asymptotics of the clipped determinant

At fixed $u>0$, $0\le R\le q I$, $q=(1+u^2)^{-1}<1$. Its blocks satisfy
$$
 \|R_z\|\le C_u\langle z\rangle^{-d-1} \tag{8}
$$
uniformly in $\beta$ and $0\le t<1$. To verify this, $R=(I+u(M+uI))^{-1}$. Divide numerator and denominator of its two-by-two inverse formula by $a$. The new denominator is $(1/a+u)(1+ub)-u^2t^2/a\ge u$. The function $1/a$ has order one and $b-(2/\beta+u)$ has order one uniformly. For the latter use boundedness of $\coth x-1/x$ and its scaled derivatives, and take $2/\infty=0$. Consequently $R$ minus its zero-momentum limit is order one. The Fourier estimate follows.

On a finite exhaustion write $U$ for the compression of $R$, $U_0$ for its two diagonal compressions together, and $F=U-U_0$. Expansion of the logarithm gives
$$
 J(N)=\sum_{j\ge2}\operatorname{Tr}(U^j-U_0^j)/j.
$$
The derivative of $\operatorname{Tr}(U_0+sF)^j$ vanishes at zero by block structure. Its second derivative on $[0,1]$ is bounded in absolute value by $j(j-1)q^{j-2}\|F\|_{\rm HS}^2$, by Hilbert-Schmidt Cauchy-Schwarz. By (8) and the crossing count, $\|F\|_{\rm HS}^2\le C_u S_\ell$. The normalized tail beyond length $m$ costs at most $C_u\sum_{j>m}(j-1)q^{j-2}$. This two-crossing estimate avoids an absolute first moment assumption on $R_z$.

At each length the difference counts closed walks touching both sides. The number of translates of one walk is at most $C S_\ell\sum_i |z_i|_1$. This domination is summable **with closure**. For fixed $j\ge2$ a majorant $b_z=C_u\langle z\rangle^{-d-1}$ has $b^{*(j-1)}_z\le C_{u,j}\langle z\rangle^{-d-1}$, by splitting a convolution at half the distance. Thus $\sum_z |z| b_z b^{*(j-1)}_{-z}$ is finite. First exhaust the exterior and then take the large-body limit.

For completeness the geometric limit used in [#3969](https://github.com/OpenRSI-Foundation/physics-commons/issues/3969) is as follows. For two vertices $v,v'$ the rescaled counting measure on translations with $x+v$ inside and $x+v'$ outside converges to $(n\cdot(v'-v))_+dS$. For a nonzero difference $kp$ with $p$ primitive and $k>0$, the projected lattice of parallel lines has covolume $1/|p|$ by completing $p$ to an integer basis. On compact subsets of the projection interior, the last $k$ lattice sites of each chord contribute for large $\ell$, at scaled positions tending to its upper endpoint. Convexity gives continuity there and the boundary strip of the projection has arbitrarily small scaled count. The projection Jacobian gives the stated density. For all vertices the crossing measure dominates every directed pair measure and is bounded by their sum. Its limiting density is at least the width. For any fixed ordering, crossing implies either the first vertex inside and last outside or an earlier outside followed by a later inside. Pass these inequalities to a subsequential limit for every ordering. At almost every boundary point order by increasing normal projection. All reverse-pair densities vanish, leaving the width as the upper bound. Hence the walk contributes precisely the inner surface integral of (2).

The geometric error for fixed steps is independent of temperature. The summable majorants and the length tail therefore give the clipped surface limit uniformly in $\beta$, with continuous coefficients in $1/\beta$ by dominated convergence. By (3) and (6) the normalized clipping loss tends to zero uniformly in size and temperature for fixed $t<1$. To integrate, first restrict to $t\le1-\delta$, where (6) is uniform by the same proof, then use (7) on the remaining interval. Thus the clipped coefficients are uniformly Cauchy and (1)–(2) follow.

Finally at $t=0$ the clipped symbol is nonconstant, since $w$ varies and $c/w$ decreases strictly in $w$. Choose a nonzero Fourier displacement with a nonzero block. It stays nonzero on a small interval of $t$. In finite volume $J(N)\ge\|T(N)\|_{\rm HS}^2\ge u^2\|N_{A,B}\|_{\rm HS}^2$ because $N\le I/u$. That displacement has strictly positive limiting crossing density for a convex body with interior. Exhaustion, integration and (3) give strict positivity for each temperature, including the vacuum.

## 6. Several zeros, including different orders

Equations (1) and (2) also hold for a nonnegative even trigonometric polynomial $k$ with a **finite nonempty** zero set $\{p_i\}$. Assume, in a neighbourhood of each zero, that
$$
 k(p_i+\xi)\asymp |\xi|^{2z_i},\qquad z_i\in\{1,2,\ldots\},\qquad 2Z<d,\quad Z=\max_i z_i.
$$
The acoustic case has $z_i=1$. Higher orders include powers of a lattice Laplacian in sufficiently high dimension. No arithmetic condition on the zero locations is needed.

Here are the changes to the proof.

* Localize smoothly to disjoint balls and the regular complement. Taylor's theorem for the polynomial gives derivative bounds $O(r^{2z_i-j})$ at order $j$ near $p_i$ with $r=|p-p_i|$. The order of $w$ is $z_i$. Integrability of both matrix symbols used in Section 2 follows from $d>2Z$.
* In (4) replace the orders $1,-1,-2$ locally by $z_i,-z_i,-2z_i$. Fourier decay of each localized piece is unchanged by a modulation of modulus one. Even multiplying estimates from **different** balls, the 11 product decays with exponent at least $2d-2Z+\min_i z_i$, the 22 product with exponent at least $2d-Z$, and the other products with exponent $2d$. All exceed $d+1$. The convolution argument, (5) and (6) follow.
* For each localized contribution to $H$ in Section 4 remove its row and column phases from translation by $p_i$ before taking differences. The resulting order-$j$ difference decays at least as $(1+|x-y|)^{-d+2Z-j}$. Use order $m_0=4Z+8$ instead of 12. The entrywise tail per dyadic depth $D'$ is bounded by $C S_\ell (D')^{1+2Z-m_0/2}=C S_\ell(D')^{-3}$. Restore the phases by diagonal multiplication, preserving rank and absolute errors. The finite sum only changes constants. This proves (7).
* Near each zero $1/a$ and $b-(2/\beta+u)$ are now of order $z_i$. Subtract the constant limit of $R$ on each ball using a smooth cutoff. The smooth pieces have rapid Fourier decay and the other pieces still give (8). For strict positivity $w$ is nonconstant as before.

This extension does not cover a continuum of soft modes or an infrared-divergent Gibbs covariance.
