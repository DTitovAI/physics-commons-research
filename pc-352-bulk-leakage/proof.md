# Bulk leakage and a fixed-rank obstruction for the bare PXP model

Denis Titov · Independent researcher · 20 December 2026 UTC

## 1. Statements

Take an even chain of $L=2M$ sites, with open or periodic ends, unit matrix element for every allowed flip and no adjacent excitations. Take the alternating root with the first site occupied. Let $B_n$ be the matrix of flips increasing the Hamming distance from $n$ to $n+1$. Write $H_+$ for their sum, $H=H_++H_+^\dagger$, and $f_n$ for the unit vector proportional to $H_+^n f_0$, with nonnegative entries.

**Theorem 1.** If $n/L\to\nu\in(0,1)$, then in both geometries
$$
 \lim\frac{\|B_n^\dagger f_{n+1}-\|B_nf_n\| f_n\|^2}{L}
   =\frac{u\,s^2}{2}>0 .
 \tag{1}
$$
Equations (4)–(6) below give $u,s^2$ from convergent sums at density $2\nu$ per two-site cell. This answers the question for open ends in [Qian's proposal 4132](https://github.com/OpenRSI-Foundation/physics-commons/issues/4132). It concerns a residual outside the forward chain, even when the projected chain is exactly solved.

**Theorem 2.** On the ring take *any* orthogonal projections $P_n$ within the Hamming shells. Given $0<\delta<1/2$, integer $q\ge1$ and $\alpha>0$, there is $c>0$ such that for all sufficiently large $L$, at each $\delta L\le n\le(1-\delta)L$ with
$\operatorname{rank}P_n\le q$ and $\|P_n f_n\|^2\ge\alpha$,
$$
 \|B_n P_n-P_{n+1}B_n\|_F^2\ge cL .
 \tag{2}
$$
There is no condition on the next projection. Complex amplitudes and broken spatial symmetries are allowed. For $P=\bigoplus P_j$ the sum of these interface losses over all interfaces equals $\|(I-P)HP\|_F^2$. Indeed the two orthogonal blocks at each interface are the forward and reverse escape terms, one written as an adjoint. Thus $\|(I-P)HP\|_F^2/(L+1)$ is bounded below by a positive multiple of $L$ whenever the hypotheses hold on a positive fraction of bulk shells. This includes every one-vector tower with the fixed 99 percent squared overlaps of the 24-site problem imposed at all lengths.

The second result uses the spectral distribution of $B_n^\dagger B_n$ in $f_n$. A leakage estimate just for $f_n$ would not imply (2). Neither theorem determines the fate of exact eigenstates or long-time revivals. In particular, squared leakage of order $L$ can be small compared with squared hoppings of order $L^2$.

## 2. One additional move

Label the initially occupied sites by $A_i$ and the next, empty sites by $C_i$. Write a configuration as a set of completed moves. $A_i$ deletes its excitation and $C_i$ creates one, requiring $A_i,A_{i+1}$ first. At the open right end $C_M$ needs only $A_M$. Every ideal in this order is a legal configuration, and conversely. All are reachable in their Hamming layer.

Let $a_X$ be the probability that a uniform ordering of the moves in $X$ respects the constraints. These are the coefficients of $H_+^n f_0/n!$ on layer $n$. Put
$$
 Z_{M,n}=\sum_{|X|=n}a_X^2,\qquad
 \mu_n(X)=a_X^2/Z_{M,n},\qquad
 R(X)=\sum_{Y:X\to Y} a_Y/a_X .
$$
Here the arrows are legal single additions. Then $(B_n^\dagger B_n f_n)(X)=(n+1)R(X) f_n(X)$, since the sum of predecessor coefficients at $Y$ is $(n+1)a_Y$. In particular,
$$
 \|B_n^\dagger f_{n+1}-\|B_nf_n\| f_n\|^2
 =\frac{Z_{M,n}}{Z_{M,n+1}}\operatorname{Var}_{\mu_n} R .
 \tag{3}
$$

We use the path weights of [Pandey and Bar Lev](https://arxiv.org/abs/2611.36263), deriving the formulas we need. Split at each missing $C$ bond. An ordinary tile is either a vacancy $0$ (one undeleted $A$), or a connected path $p\ge1$ of deleted $A$ sites with all $p-1$ intervening $C$ moves made. Write $(l_i,k_i,b_i)$ for length in cells, moves and probability. They are $(1,0,1)$ at $0$ and $(p,2p-1,b_p)$ on a path. Probabilities multiply across components. For independent uniform move times, conditional on deletion times $1-s_i$, each internal bond contributes $\min(s_i,s_{i+1})$. Thus
$$
 b_p=\langle 1,K^{p-1}1\rangle=2\sum_{m\ge0}\lambda_m^p,\qquad
 K(s,t)=\min(s,t),\quad \lambda_m=\frac4{\pi^2(2m+1)^2}.
$$
Indeed the kernel inverts $-d^2/ds^2$ with zero value at zero and zero derivative at one. The orthonormal half-integer sine basis has squared integrals $2\lambda_m$. In particular $b_1=1,b_2=1/3$ and $b_p=2\lambda_0^p(1+O(9^{-p}))$, uniformly by summing the tail relative to its first term.

Assign a reward to an ordered neighboring pair
$$
 g(i,j)=
 \begin{cases}
 1&i=0,\\
 0&i>0,\ j=0,\\
 b_{i+j}/(b_i b_j)&i,j>0 .
 \end{cases}
$$
The first case adds a deletion. In the last case a bond merges two paths. On the ring $R$ is the cyclic sum of rewards except possibly when there is at most one missing bond. Those exceptions have $n\ge 2M-1$ for $M\ge2$, outside the bulk. All insertion ratios are at most one by restriction of orders.

## 3. A computable variance at fixed density

Given $\eta=2\nu$, choose $u>0$ and $\rho>0$ so that
$$
 w_i=b_i^2\rho^{l_i}u^{k_i},\qquad
 \sum w_i=1,\qquad E k=\eta E l .
 \tag{4}
$$
Here $E$ uses independent tile indices $I,J,K'$ with law $w$. For any fixed $u$, the first sum increases from zero to infinity as $\rho$ increases to $(\lambda_0^2 u^2)^{-1}$. All moments converge exponentially at its root. Write $x=\log u$, $\psi(x)=-\log\rho$. Implicit differentiation gives $\psi'=Ek/El$ and $\psi''=E(k-\psi'l)^2/El>0$. As $u\downarrow0$ the vacancy dominates. For $u\to\infty$ every fixed tile weight vanishes by the radius bound, so $El\to\infty$ and $Ek/El\to2$ since $2l-k\le2$. This proves existence, uniqueness and continuity for all interior densities.

Define
$$
 m=E g(I,J)/E l,\quad V_i=k_i-\eta l_i,\quad
 Y_{ij}=g(i,j)-m l_i,\qquad
 \mathcal V(F)=E F_{IJ}^2+2E F_{IJ} F_{JK'}
 \tag{5}
$$
for centered real pair scores $F$. The answer uses
$$
 s^2=\frac{1}{E l}\min_{\gamma\in\mathbb R}
           \mathcal V\big(Y_{ij}-\gamma V_i\big).
 \tag{6}
$$
All sums are absolutely convergent. To see strict positivity, decompose a centered score into its two conditional means $a(i),b(j)$ and the remaining doubly centered $h(i,j)$. Orthogonality and independence give
$\mathcal V(F)=E(a(I)+b(I))^2+E h(I,J)^2$.
The mixed difference on indices $0,1$ equals
$g(0,0)-g(0,1)-g(1,0)+g(1,1)=1/3$, also for every score in (6). Thus $h$ cannot vanish. The coefficient of $\gamma^2$ is $E V^2>0$, and the minimum is strictly positive.

## 4. Coefficient extraction and boundary effects

Here is a derivation including the conditioning on the exact shell. Temporarily put $w_i(z,x)=b_i^2 z^{l_i}\exp(x k_i)$ and
$$
 (T v)_i=\sum_j w_j(z,x)e^{t g(i,j)} v_j .
$$
This acts analytically on bounded sequences near $|z|\le\rho$ at real $x$ and $t=0$, also for small complex perturbations. Uniform exponential tails of the weights and bounded rewards justify termwise differentiation. Use $W v=\sum_i w_i v_i$. We construct a generating function whose coefficient of $z^M e^{nx}$ is the sum of $a_X^2 e^{tR(X)}$ in the bulk.

* On the ring use
$$
 G_{\rm per}=\sum_i l_i w_i\,[(I-T)^{-1}v_i]_i,\qquad v_i(j)=e^{t g(j,i)}.
$$
Pick the tile containing the first cell, mark its offset in $l_i$ ways, and close the word back to this tile. This is a unique decomposition of each labelled configuration with a missing bond. The simplified reward for one tile and omission of a fully connected cycle do not affect bulk coefficients.
* For open ends there may be one special terminal tile $p\ge1$ with the last bond $C_M$ present. Its probability $d_p=\langle 1,K^{p-1}s\rangle$ includes the extra factor $s$ on the final site, so $0<d_p\le b_p$. Write $D_p=d_p^2 z^p e^{2px}$. An ordinary final tile has reward $e_0=1$ or $e_i=d_i/b_i$ for $i>0$. Immediately before a special tile the reward is $j_{0p}=1$ or $j_{ip}=d_{i+p}/(b_i d_p)$ for $i>0$. A special final tile contributes no further reward. All these ratios are bounded by one. Thus
$$
 G_{\rm op}=1+\sum_p D_p+W(I-T)^{-1}v,\qquad
 v(i)=e^{t e_i}+\sum_{p\ge1}D_p e^{t j_{ip}} .
$$
This includes the empty word and a lone special tile. Both generating functions first follow by geometric series for small $z$.

At $t=0$, $T=\mathbf1 W$ has rank one. The pole near $z=\rho$ is simple and continues as $z=e^{-\psi(x,t)}$, with $\psi(x,0)=\psi(x)$. In detail set $U=T-\mathbf1 W$. Then $\|U\|=O(|t|)$, and the inverse reduces by the rank-one formula to $(I-U)^{-1}$ and the scalar denominator $1-W(I-U)^{-1}\mathbf1$. Its derivative in $z$ is nonzero at the root. The coefficient of $(1-z e^{\psi(x,t)})^{-1}$ is analytic and strictly positive for real parameters close to $t=0$. At zero this follows directly from the displayed formulas and the positive derivative of $\sum w_i$.

For the second coefficient take $x+i\theta$ with real $x$. At $t=0$ a singularity with $|z|\le\rho$ requires all phases $l_i\arg z+k_i\theta$ to be zero modulo $2\pi$. The vacancy and single deletion force both phases to be zero separately. Hence away from any small angular neighborhood of zero there is a uniform larger disk of analyticity. Near zero, after subtracting the simple pole there is likewise a larger disk for the remainder. Indeed at the positive point the zero is isolated and simple, and on the remaining compact part the denominator is separated from zero. Both properties persist for sufficiently small real $t$ including the corresponding small real change of $x$. The larger radii can be taken relative to the new positive radius. This also gives uniformity for densities in compact interior intervals by a finite cover.

Let $\eta_M=n/M$ and choose the real saddle $x(t)$ by $\psi_x(x(t),t)=\eta_M$. The positive second derivative at zero gives an analytic saddle for small $t$. With $A$ the pole coefficient just described and $F(t)=\psi(x(t),t)-\eta_M x(t)$, the weighted shell sum is
$$
 \sum_{|X|=n}a_X^2 e^{tR(X)}
 =\frac{A(x(t),t)\exp(M F(t))}
        {\sqrt{2\pi M\psi_{xx}(x(t),t)}}(1+o(1)).
 \tag{7}
$$
Indeed Cauchy extraction of $z^M$ leaves the pole contribution with exponentially small remainder near zero, and the angular complement is exponentially smaller. In Fourier extraction of the move count the local exponent relative to its central value is
$M(-\psi_{xx}\theta^2/2+O(|\theta|^3))$ by the saddle condition. Its real part is at most $-c M\theta^2$ on a sufficiently small arc, so rescaling by $\sqrt M$ gives (7) by Gaussian integration. All errors are uniform for the indicated parameters.

To identify the derivatives of $F$, take a line $(x+\epsilon a,\epsilon b)$ through the solution at $t=0$, and write $\lambda,\xi$ for the first two derivatives of $\psi$ along it. At the continued pole $T$ has eigenvalue one and an analytic right eigenvector $v$ with $E v=1$ under the fixed initial law. For example, normalize $(I-U)^{-1}\mathbf1$. Differentiating $Tv=v$ at zero, the first derivative of the kernel is its original value times
$D_{ij}=a k_j+b g(i,j)-\lambda l_j$.
Averaging gives $E D_{IJ}=0$, hence $\lambda=a\eta_M+b m$ with (4)–(5) at $\eta_M$. Also $v'_i=E_J D_{iJ}$. Differentiating twice and averaging now gives
$$
 \xi E l=E D_{IJ}^2+2 E D_{IJ}D_{JK'} .
$$
Replacing the single-tile terms indexed by $j$ with the same terms indexed by $i$ preserves the last expression, by the conditional-mean decomposition in §3. Since $F'(0)=m$ and $F''(0)=\psi_{tt}-\psi_{xt}^2/\psi_{xx}$, minimizing this directional second derivative at $b=1$ over $a$ gives exactly (6).

Taking the ratio of (7) at $t=h/\sqrt M$ and zero proves convergence of the moment generating functions of $(R-Mm)/\sqrt M$ to $\exp(h^2s^2/2)$ for each fixed real $h$, with $m$ evaluated at $\eta_M$. This proves the Gaussian limit and convergence of second moments (bounds at opposite nonzero $h$ give uniform exponential tails). In particular $\operatorname{Var}R/M\to s^2$. At $t=0$, increasing $n$ by one changes the leading exponent by $-x(0)+o(1)$ since $\partial_\eta F(0)=-x(0)$. Thus $Z_{M,n}/Z_{M,n+1}\to u$. Equation (3) proves Theorem 1.

## 5. From a classical fluctuation to a spectral measure

Hereafter use the ring. Put $S=B_n^\dagger B_n/(n+1)$ and let $J$ be the isometry from $L^2(\mu_n)$ to the shell given by multiplication by $f_n$. Then
$$
 J^{-1} S J=R-D,\qquad
 Dv(X)=\sum_{Y\ne X}c(X,Y)(v(X)-v(Y)).
$$
A jump adds one move $i$ and deletes a different move $j$, with a legal intermediate and final ideal. Its rate is $c(X,Y)=a_Y/((n+1)a_X)$ since the intermediate set is the union. Detailed balance holds with $\mu_n$. We will use the following bounds for $n/L$ in a fixed compact interior interval:
$$
 \sup_X\sum_Y c(X,Y)=O(L),\quad
 |\Delta R|=O(1),\quad |\Delta(DR)|=O(1)
 \tag{8}
$$
where differences are along any one jump. Here and below $R$ in an operator expression denotes multiplication by the insertion score.

**Locality proof of (8).** Give the $L$ move positions their cyclic site distance. Let $h_i(X)$ be the ratio for adding move $i$, zero for a forbidden addition. This is zero or one for deletion of an initial excitation. For a bond it is determined by local eligibility and the two adjacent path lengths $p,q$ via $b_{p+q}/(b_p b_q)$. This ratio is bounded away from zero whenever allowed. If two legal configurations agree out to distance $d$ around $i$, their $h_i$ values differ by at most $C e^{-c d}$. In fact, each path length is then either determined or at least $d/2-O(1)$, and the factors $\lambda_0^p$ cancel, leaving the exponentially convergent corrections in §2. Enlarging $C$ covers bounded $d$. In applying this assertion to the original layer and its neighbors there are always at least two missing bonds for large $L$. For instance each deleted $A$ can support at most one performed bond on its right, so at most $(n+1)/2$ bonds have been performed.

Changing a pair of moves with support $E$ affects $h_i$ by at most $C e^{-c\,\mathrm{dist}(i,E)}$. Summing gives the bound on $\Delta R$. Index potential jumps by ordered pairs $F=(i,j)$, setting rates to zero if forbidden. Eligibility depends only on sites within a fixed distance of $F$. For a legal jump $X\mapsto X^F$,
$$
 (n+1)c_F(X)=h_i(X)/h_j(X^F).
$$
Thus $c_F\le C/L$, giving the first bound of (8). Under another jump with support $E$,
$|\Delta_E c_F|\le (C/L)\exp(-c\,\mathrm{dist}(E,F))$ by the same local estimate, including either jump becoming forbidden at bounded distance.

For $F$ allowed both before and after $E$ with disjoint supports, the four configurations give
$$
 |\Delta_E\Delta_F h_a|\le
 C\min(e^{-c\,\mathrm{dist}(a,E)},e^{-c\,\mathrm{dist}(a,F)}).
$$
This follows by pairing the four terms in either direction. For the pair after $F$ only agreement off $E$ is needed. The sum over $a$ is at most $C' e^{-c'\,\mathrm{dist}(E,F)}$ by bounding the minimum by the geometric mean and using summability of a possibly slower exponential. Consequently the change of the contribution of $F$ to $DR$ is bounded by $(C/L)e^{-c'\,\mathrm{dist}(E,F)}$. For intersecting or newly forbidden pairs the same bound follows from the crude rate and first-difference bounds. Finally $\sum_{i,j}\exp(-c'\,\mathrm{dist}(E,\{i,j\}))=O(L)$ since either endpoint can be the nearer one. This proves (8).

Detailed balance and (8) give
$$
 \|DR\|_2^2=\langle R,D(DR)\rangle_{\mu_n}
 =\tfrac12\sum_{X,Y}\mu_n(X)c(X,Y)
  (R(X)-R(Y))(DR(X)-DR(Y))=O(L).
$$
For $W=(R-Mm)/\sqrt M$, Taylor's inequality for the exponential shows $\|D e^{itW}\|_2=O_T(1)$ for $|t|\le T$. The linear term has norm at most $|t|\|DR\|_2/\sqrt M$ and the remainder is bounded by $t^2\sup_X\sum_Y c(X,Y)|R(X)-R(Y)|^2/(2M)$. Duhamel's formula comparing the two unitary evolutions on the constant vector now gives
$$
 \left\|e^{it(S-Mm I)/\sqrt M} f_n-J e^{itW}\right\|
 \le M^{-1/2}\int_0^{|t|}\|D e^{i\,\mathrm{sgn}(t)\,v W}\|_2\,dv
 =O_T(M^{-1/2}).
$$
Taking the inner product with $f_n$ and using §4 proves that the spectral measure of $(S-MmI)/\sqrt M$ in $f_n$ converges weakly to the same nondegenerate Gaussian.

## 6. A bounded number of optimized states cannot remove the loss

Suppose (2) fails along a sequence with left side $o(L)$. Extract a subsequence of densities converging inside the given compact interval. Put $E=B_nP_n-P_{n+1}B_n$. Since $\|B_n\|\le L$ by its row and column sums,
$$
 [S,P_n]=(B_n^\dagger E-E^\dagger B_n)/(n+1),\qquad
 \|[S,P_n]\|=o(\sqrt M).
$$
Write $A=(S-Mm I)/\sqrt M$. Diagonalize its compression to $\operatorname{ran}P_n$. Some unit eigenvector $v$ of that compression has $|\langle v,f_n\rangle|^2\ge\alpha/q$. For its compressed eigenvalue $\lambda$ we have $\|(A-\lambda)v\|\le\|[A,P_n]\|=o(1)$. For any fixed $\epsilon>0$ the spectral theorem yields
$$
 \sqrt{\alpha/q}
 \le \|\mathbf1_{[\lambda-\epsilon,\lambda+\epsilon]}(A) f_n\|
    +\|(A-\lambda)v\|/\epsilon .
$$
The limiting Gaussian has no atoms. Weak convergence to a continuous distribution implies uniform convergence of the distribution functions (partition a large compact interval into small probability intervals and use monotonicity, then bound both tails). Thus even the supremum over moving centers of the first term has arbitrarily small limsup as $\epsilon\downarrow0$. This is a contradiction. Compactness gives a single positive bound in (2), completing the proof.

The result leaves open growing local rank, vanishing forward overlap and subspaces mixing Hamming shells without such a decomposition. No uniform estimate near the endpoint densities is used.
