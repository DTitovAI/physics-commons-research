# An area law with regularity in one endpoint

This independent part uses the same physical hypotheses and notation as [proof.md](proof.md), with no smallness of the nearest-neighbor coupling. It builds on the nested variational filters of [OpenAI, Section 3.2](https://github.com/openai/math/tree/main/preprints/A-two-dimensional-area-law-from-a-global-spectral-gap-September-24-2026) and the one-sided replacement, pinning and information-variance argument of [Bo Chen for PC-3764, #999](https://github.com/OpenRSI-Foundation/physics-commons/issues/999). The change here is to take **both** factors collective, paying the trace norm of the crossing matrix. Neither factor has a uniform operator norm before clipping.

## 1. A trace norm criterion

Use the coefficient matrices from (4) of the main proof. For any two ordered disjoint intervals $U<V$ separated by at least $b$ intervening sites let
$$
 W_b=\sup_{n,U,V}\sum_{a,c}\|J^{ac}_{U,V}\|_1 ,
$$
where $\|\cdot\|_1$ is the sum of singular values, not the entrywise norm. If $W=W_0<\infty$ and $W_b\to0$, then **all interval entropies are bounded uniformly in $n$**.

For a real singular value decomposition the interaction between two blocks after centering is a sum of $\sigma X\otimes Y$, $\sigma\ge0$, with $\sum\sigma\le W_b$. Both factors are centered linear fields with unit Euclidean coefficients. In the original ground state their second moments are bounded, and $\langle X^2\mathbf1_{|X|>T}\rangle\le C e^{-cT}$ for $T\ge1$, likewise for $Y$, by (3).

For any prefix let $K$ be its Schmidt information as before. By (2),
$$
                     \operatorname{Var}K\le V_0=C W/\gamma .                \tag{9}
$$
Indeed the one-side terms have zero contribution by cyclicity and $[K,\rho_A]=0$. For a crossing product the absolute contribution to the half double commutator is at most
$\frac12\sum_{u,v}\sqrt{p_up_v}\log^2(p_u/p_v)|X_{uv}Y_{uv}|$. Bound the scalar weight by $C(p_u+p_v)$ and use row and column Cauchy–Schwarz to get $C\sqrt{\langle X^2\rangle\langle Y^2\rangle}$. Sum with the singular values. No uniform bound on either field's norm has been used.

## 2. Replacing the crossing terms

Take $m\ge2$ large and then $\ell$ large, both fixed independently of $n$. Fix a prefix $A$, followed by $m-1$ blocks of length $\ell$ and a nonempty final block. If there is insufficient space, purity bounds $S_A$ by $b_*=(m-1)\ell\log d$. Write $A_j$ for the first $j$ blocks together, $1\le j\le m$, with $A_1=A$.

Keep all within-block terms including the fields created by centering. For neighboring blocks spectrally clip each factor at $T=m^{1/4}$, writing $X',Y'$ for the clipped factors. For non-neighboring blocks take $X'=Y'=0$. Make the replacement, with identities implicit,
$$
           XY\quad\longmapsto\quad
           X'Y'+\tfrac12(X^2-X'^2)+\tfrac12(Y^2-Y'^2).                      \tag{10}
$$
The two factors commute because the blocks are disjoint. For scalars,
$2|xy-x'y'|\le (x^2-x'^2)+(y^2-y'^2)$: if both exceed the clipping level in magnitude use AM–GM on the absolute values, and if just one exceeds it use $2T\le|x|+T$ for that variable. Thus the change is positive and at most the sum of the two square losses. Both penalties live on single blocks.

After summing with the singular values, the new operator $G$ satisfies
$$
 G\ge H\ge0,\quad E=\min\operatorname{spec}G\le\langle G\rangle
       \le C(mW e^{-cT}+m^2 W_\ell).
$$
Each selected seam carries adjacent products of total norm cost at most $T^2 W$. Choose $m$ so that the first term including its constant and $4 T^2 W/m$ sum to at most $\gamma/128$, then choose $\ell$ so that the remaining term is at most $\gamma/128$. We need no gap for $G$.

## 3. The filter and the energy

For completeness here is the variational argument specialized to (10). Let $\psi$ be a normalized ground vector of $G$. With $D_j=\dim\mathcal H_{A_j}$ and $0<\delta<1/2$, maximize
$$
 N=\|P_m\psi\|,\qquad P_j=L_j\cdots L_1,\quad
 L_j\ge(\delta/D_j)^{1/m}I,\quad\operatorname{tr}_{A_j} L_j^m=1.
$$
The filters act on $A_j$ and need not commute. Compactness gives a maximum. Write $\phi=P_m\psi/N$ and $\sigma_j=\phi_{A_j}$.

At a maximum each $L_j$ commutes with $\sigma_j$. In their common eigenbasis,
$$
        l_u^m=\max\{\delta/D_j,c_j p_u\},\quad 1-\delta\le c_j\le1,           \tag{11}
$$
where $p_u$ are the eigenvalues of $\sigma_j$. To verify, descend from $m$. The derivative of $\log N$ in $L_j$ is the real expectation in $\phi$ of $\dot L_j L_j^{-1}$ conjugated by the later factors. Peel the latter off in descending order by cyclicity, using commutation with the already treated marginals and nesting. Unitary variations $[Y,L_j]$ with $Y$ skew-Hermitian give vanishing off-diagonal entries of $\sigma_j$ between different eigenspaces: the pair coefficient is $(l_v-l_u)(l_v^{-1}+l_u^{-1})$ times the real part of $Y_{uv}(\sigma_j)_{vu}$. In a joint basis vary $x_u=l_u^m$ on the simplex with a floor. The derivative is $\sum p_u\dot x_u/(m x_u)$. Ratios $p_u/x_u$ are equal on free coordinates and no larger on floor coordinates by allowed mass transfers. The free ratio must be positive, and normalization yields (11).

Telescope $\operatorname{Re}\langle\phi|P_j G P_j^{-1}|\phi\rangle$ from $P_0=I$ to $P_m$. The last value is $E$. At step $j$ all earlier conjugations of a term already inside $A_j$ stay inside, and the expectation does not change by (11). Terms entirely outside commute with all filters so far. A crossing term is between blocks $j,j+1$, so no previous filter has touched it. For such a product $X'Y'$ pair the reversed Schmidt indices of $\phi$ in the basis of (11). The real change has weights
$$
 \sqrt{p_up_v}\big[\cosh(\log(l_u/l_v))-1\big]
        \le (2/m)^2 (p_u+p_v)/2 .
$$
Only positive probabilities enter. Use $|\log(l_u/l_v)|\le|\log(p_u/p_v)|/m$ and the even power series for cosh. Row and column Cauchy–Schwarz now bound the absolute change by $4\|X'\|\|Y'\|/m^2$. Hence
$$
 \langle\phi|H|\phi\rangle\le E+4T^2 W/m\le\gamma/64 .
$$
The same bound holds for $\psi$. Their trace distances from the original pure state are at most $1/8$.

## 4. Extracting an entropy bound

Let $h=1+4\sqrt{V_0}$ and $S_j=S(\Omega_{A_j})$. By (9) the information is within $h$ of $S_j$ with probability at least $15/16$ in $\Omega$. The typical subspace on $A$ has rank at most $\exp(S_1+h)$ and probability at least $13/16$ in $\psi$. Thus $\psi_A$ has an eigenvalue $p\ge\frac12 e^{-S_1-h}$. Pin its unit eigenvector $u$ by the alternative filters with $m$th powers
$(1-\delta)Q_j/\operatorname{tr}Q_j+\delta I/D_j$ where $Q_j=|u\rangle\langle u|\otimes I_{A_j\setminus A}$. All preserve the pinned component and its complement. Since $\operatorname{rank}Q_j\le e^{b_*}$, optimality gives
$$
                   2\log N\ge -S_1-h-3\log2-2 b_* .
$$
On $A_m$ alone, Schatten Hölder yields
$\|P_m\|_1\le\prod_j(D_m/D_j)^{1/m}\le e^{b_*}$. The left singular projector of $P_m$ for singular values $>N/2$ has rank at most $2e^{b_*}/N$ and weight at least $3/4$ in $\phi$ by the complement operator norm bound. Its weight in $\Omega$ is at least $5/8$. By the typical estimate at $m$ its rank is therefore at least $\frac12 e^{S_m-h}$. Consequently $2\log N\le 2\log4+2 b_*-2 S_m+2 h$. Using $S_m\ge S_1-b_*$ gives $S_1\le6 b_*+3h+7\log2$. Purity and subadditivity finish the interval claim.

## 5. What regularity suffices?

Fix $\alpha>1$. On each dyadic cross-cut rectangle of side at most $R$ and distances comparable to $R$, assume that for some $0<\eta\le1$
$$
 |J_{ij}|\le C R^{-\alpha},\qquad
 |J_{ij}-J_{ij'}|\le C R^{-\alpha}(|j-j'|/R)^\eta .                        \tag{12}
$$
Either coordinate can be used on each rectangle, separately per type. Finite sums of such matrices multiplied on each side by arbitrary uniformly bounded diagonal matrices are also allowed. **It suffices that $\alpha+\eta>3/2$.** In particular exact power laws, bounded independent endpoint modulations of power laws, and finite combinations with fixed oscillatory phases obey an area law for every $\alpha>1$. An unrestricted matrix is allowed if $\alpha>3/2$.

To see the rectangle decomposition, count positive distances from a seam, giving coordinates $a,c\ge1$ with physical distance $a+c-1$. Partition by dyadic $R\le\max(a,c)<2R$. The two rectangles can be taken as $R\le a<2R,\ 1\le c<2R$ and $1\le a<R,\ R\le c<2R$, clipped to the intervals. Constant factors in side lengths in (12) are immaterial. For blocks separated by $b$ only $R\ge(b+1)/4$ occur.

Approximate a rectangle matrix by freezing columns on $k$ comparable consecutive subintervals, $k=1,2,4,\ldots$, stopping with exact columns. Rank is at most $k$, Frobenius error at most $C R^{1-\alpha}k^{-\eta}$. Successive differences have rank at most $3k$ and trace norm bounded by $C R^{1-\alpha} k^{1/2-\eta}$. Including the initial matrix and summing gives
$$
 C R^{1-\alpha}
 \begin{cases}
 1&\eta>1/2,\\
 \log(2R)&\eta=1/2,\\
 R^{1/2-\eta}&\eta<1/2.
 \end{cases}
$$
For no regularity use the rank times Frobenius estimate directly with square-root rank. Diagonal factors cost only their operator norms. The dyadic series converges with vanishing tails under the stated condition. This proves the criterion's applicability.

## 6. A limitation of this criterion

For $1<\alpha\le3/2$ and $0\le\eta\le3/2-\alpha$, choose the cross-seam squares $R\le a,c<2R$ at dyadic $R$, zero elsewhere, and on each put a real Sylvester Hadamard matrix of order $R$ times $R^{-\alpha-\eta}$. Even a unit step obeys (12), up to a constant, since the change is at most $2R^{-\alpha-\eta}$. The same estimate holds across square boundaries on comparable scales. These squares have disjoint row and column spaces in the coordinate basis. Each contributes exactly $R^{3/2-\alpha-\eta}$ to the trace norm. Uniform boundedness fails, including logarithmically at equality.

These coefficients are compatible with the physical hypotheses. Use an interaction proportional to the product of the two occupation projectors at the indicated sites and add unit occupation fields. A fixed sufficiently small prefactor bounds the incident absolute sum below $1/2$ by $\alpha>1$, so any nonempty occupation configuration costs at least half its particle count. Kac normalization only changes uniformly bounded factors here. The unique vacuum is gapped and has zero entropy. The example rules out a universal estimate of the indicated **coefficient trace norm** from just the rough power envelope. It is not a violation of an entropy area law.
