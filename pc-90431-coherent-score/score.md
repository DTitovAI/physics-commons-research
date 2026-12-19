# A logarithmic observable with uniformly small splitting errors

This is the operator part of the [proof](proof.md). All logarithms here are base two. Use the alternative sets $\mathcal B_s$ and their two relaxed product assumptions from the theorem. The error function is $g(s)=L s^\alpha$, $0\le\alpha<1/2$. Write $h_s(X)=\max_{\sigma\in\mathcal B_s}\operatorname{Tr}\sigma X$.

## 1. Supports and reference matrices

Let $S$ be the span of the supports in $\mathcal B_1$. It is nonzero and contains the null support by hypothesis. A finite convex combination $\beta\in\mathcal B_1$ is positive definite on $S$. Applying the upper product bound for $h$ to the projection off $S$ and identities shows that every alternative at size $m$ is supported on $S^{\otimes m}$. From now on identities are on this reduced space. The nulls are supported there too by ordinary marginal consistency. Tests may be extended by zero.

Iterate the lower product domination on a balanced binary tree, starting with $\beta$. This produces some alternative dominating $2^{-Cm}\beta^{\otimes m}$. The accumulated cost is bounded by $\sum_{l<\lceil\log_2 m\rceil} 2^l g(\lceil m/2^l\rceil)=O(m)$, omitting nonexistent splits. Iterating the upper product bound on identities likewise gives $h_m(I)\le 2^{Cm}$. Constants can change between displays.

Let $\mathcal T_m$ denote the permutation twirl. Its range, the commutant algebra, has form $\bigoplus_i M_{d_i}\otimes I_{e_i}$ by decomposition of a finite unitary representation into irreducibles. Its dimension $\sum_i d_i^2$ is at most $\binom{m+d^2-1}{d^2-1}$ by counting orbits of tensor products of one-site matrix units. Write $r_m=\sum_i d_i$, polynomially bounded. The actual trace of an invariant operator of reduced blocks $X_i$ is $\sum_i e_i\operatorname{Tr}X_i$.

* Let $\omega_m$ be the central density with blocks $I_{d_i}/(r_m e_i)$. Every invariant density $\gamma$ obeys $\gamma\le r_m\omega_m$, since each block has trace at most $1/e_i$.
* Let $b_m$ maximize $\sum_i\log\det b_i$ over invariant alternatives. Compactness and the full-support alternative after twirling ensure existence with positive blocks. The derivative toward any invariant $\sigma$ in the set gives $\sum_i\operatorname{Tr}(b_i^{-1}\sigma_i)\le r_m$. In particular $\sigma\le r_m b_m$.

Define
$$
 Z_m=\log\omega_m-\log b_m .
$$
These logarithms commute. We have
$$
 \|Z_m\|\le C m,\qquad h_m(2^{Z_m})\le r_m.                     \tag{1}
$$
Indeed $b_m\ge 2^{-Cm}\beta^{\otimes m}/r_m$, its trace is at most $2^{Cm}$ and $e_i\le d^m$. For the last bound twirl the input and use domination and $\operatorname{Tr}b_m 2^{Z_m}=1$.

## 2. Two-block domination and a norm estimate

For $s=j+k$ we have
$$
 b_s\ \le\ 2^{g(s)}(r_j r_k)^2 b_j\otimes b_k.                   \tag{2}
$$
Indeed $b_s$ belongs to the product of the two commutant algebras by invariance under both subgroups. For a unit vector $v$ in one reduced $j$-block $i$, use the positive test supported there with reduced matrix $b_{j,i}^{-1/2}|v\rangle\langle v| b_{j,i}^{-1/2}/e_{j,i}$. Its support function is at most $r_j$ by twirling and domination. Make the analogous test on a $k$-block. By the upper product bound every product diagonal entry of the reduced $b_s$ conjugated by $(b_j\otimes b_k)^{-1/2}$ is at most $2^{g(s)}r_j r_k$. Sum over one product basis per reduced block, a total of $r_j r_k$ entries. Positivity bounds the largest eigenvalue by this trace. No separability is assumed.

Put $e(s)=\log(2s)+g(s)$. Then
$$
 \|Z_s-\mathcal T_s(Z_j\otimes I+I\otimes Z_k)\|\le C e(s).       \tag{3}
$$
It suffices to test this invariant difference on all invariant densities $\gamma$, including twirls of its extremal eigenvectors. For any such density,
$$
 D(\gamma\|b_j\otimes b_k)
 =D(\gamma_j\|b_j)+D(\gamma_k\|b_k)+I(j:k)_\gamma .
$$
The mutual information is between zero and $2\log\binom{s+d^2-1}{d^2-1}$. Vectorization of $\sqrt\gamma$ gives a symmetric pure state after pairing corresponding sites, of local dimension at most $d^2$. Its first $j$ paired sites live on a symmetric subspace. Bound the entropy by log dimension, use purity, and trace out auxiliaries by data processing.

By (2) and operator monotonicity of log, $D(\gamma\|b_s)$ is at least the left side minus $g(s)+2\log(r_j r_k)$. Conversely, twirl the alternative dominating $2^{-g(s)} b_j\otimes b_k$. Its twirl is at most $r_s b_s$. Operator concavity of log and invariance of $\gamma$ give $D(\gamma\|b_s)\le D(\gamma\|b_j\otimes b_k)+g(s)+\log r_s$. Finally
$$
 \operatorname{Tr}\gamma Z_s=D(\gamma\|b_s)-D(\gamma\|\omega_s),
 \qquad 0\le D(\gamma\|\omega_s)\le\log r_s.
$$
Use the corresponding statements for the marginals to prove (3). These identities allow unnormalized second arguments.

## 3. Product rates

For any density $a$ on $S$, let $f_n(a)=\operatorname{Tr}a^{\otimes n} Z_n$. Uniformly,
$$
 |f_n(a)-n F(a)|\le C e(n),\qquad
 F(a)=\lim_n n^{-1}\min_{\sigma\in\mathcal B_n}D(a^{\otimes n}\|\sigma). \tag{4}
$$
To see this, (3) gives $|f_{j+k}-f_j-f_k|\le C e(j+k)$. The quantities $2^{-p} f_{2^p n}$ converge uniformly, with total error from $f_n$ at most $C\sum_{p\ge1}2^{-p}e(2^p n)=O(e(n))$. Their limit is additive in integer $n$ by the same defect bound, so equals $nF(a)$ for a continuous $F$. The product divergence minimum differs from $f_n$ by at most $O(\log r_n)$, by twirling a minimizer and using the two dominations in Section 1. This proves (4).

As in [Zhang, Section 2](https://yuxuanzhang1995.github.io/assets/pdf/agentic/generalized-quantum-equipartition-v1.pdf), $F$ is convex. For $a=p a_0+(1-p)a_1$ expand $a^{\otimes n}$ into words. A word of counts $j,k$ can use a permuted alternative dominating $2^{-g(n)}b_j\otimes b_k$ with appropriate group ordering. For an empty group use just $b_n$. Its divergence costs at most $jF(a_0)+kF(a_1)+O(e(n))$ by (4) and the bound on the reference divergences. Mix with the word weights. Joint convexity and division by $n$ give the assertion in the limit.

## 4. A balanced expansion

For $s>1$ denote the difference in (3) for $j=\lfloor s/2\rfloor$ by $\Delta_s$, and set $\Delta_1=Z_1$. On any balanced binary partition down to singletons,
$$
 Z_n=\sum_{v}\mathcal T_n(\Delta_{k_v}^{(v)}),                   \tag{5}
$$
where $k_v$ is the number of sites at node $v$ and identities on the complement are implicit. Indeed outer twirling absorbs all inner permutations. At depth $l$ there are at most $2^l$ nodes, of size at most $\lceil n/2^l\rceil$. Thus
$$
 \sum_v \sqrt{k_v}\|\Delta_{k_v}\|\le C n, \qquad
 \sum_l \sqrt{2^l}\max_{v\text{ at depth }l}\|\Delta_{k_v}\|\le C\sqrt n . \tag{6}
$$
Counting backwards from $\lceil\log_2 n\rceil$, both bounds use convergence of $\sum_{j\ge0}2^{-j/2}(j+2+2^{j\alpha})$. This is where the strict restriction on $\alpha$ enters.

Two consequences will be useful. For any unit vectors $u,v$ purifying one-site densities $a_u,a_v$,
$$
 |f_n(a_u)-f_n(a_v)|\le C n\|u-v\|.                            \tag{7}
$$
For each node the pure tensor trace distance (trace norm convention) is $2\sqrt{1-|\langle u,v\rangle|^{2k}}\le2\sqrt k\|u-v\|$. Use (5) and (6). Also,
$$
 \operatorname{Var}_{a^{\otimes n}} Z_n\le C n.                 \tag{8}
$$
At a fixed level before twirling, centered node terms on disjoint sets are orthogonal in the seminorm $\|X\|_a=(\operatorname{Tr}a^{\otimes n} X^\dagger X)^{1/2}$, by product structure. Twirling is contractive in this seminorm by invariance. Sum the resulting level bounds by the triangle inequality and use (6). Different levels need not commute.
