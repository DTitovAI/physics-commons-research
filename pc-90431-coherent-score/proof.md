# Square-root testing bounds with sub-square-root losses in tensor stability

Denis Titov · Independent researcher

[PC-90431](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90431) asks for a square-root error bound for generalized quantum equipartition. [Fang, Fawzi and Fawzi, Theorem 25 and discussion](https://arxiv.org/abs/2411.04035) obtained $O_\varepsilon(n^{2/3}\log n)$ and asked about this order. [Yuxuan Zhang, working paper of December 16, 2026](https://yuxuanzhang1995.github.io/assets/pdf/agentic/generalized-quantum-equipartition-v1.pdf) already states the square-root bound and a product-rate characterization under the question's assumptions. I use his supporting hyperplane and coherent occupation argument. The contribution here is a different test based on a multiscale logarithmic observable, a direct norm estimate for its coherent transform, and an extension to imperfect tensor stability of the alternatives. No priority for the original conclusion is claimed.

## 1. Statement

Use the question's finite dimension, nonempty compact convex permutation-invariant sets, normalized nulls $\mathcal A_n$, and positive, possibly unnormalized alternatives $\mathcal B_n$. Keep both null tensor assumptions. Write $h_n(X)=\max_{\sigma\in\mathcal B_n}\operatorname{Tr}\sigma X$. Let $S$ be the span of the supports in $\mathcal B_1$ and $T$ the analogous span for $\mathcal A_1$. Assume $T\subseteq S$. In place of the two alternative tensor assumptions, for all $j,k\ge1$, $s=j+k$, require the following with $g(s)=L s^\alpha$, $L\ge0$, $0\le\alpha<1/2$.

1. For each $\sigma_j,\sigma_k$ in the respective sets, some $\sigma_s\in\mathcal B_s$ dominates $2^{-g(s)}\sigma_j\otimes\sigma_k$ in positive order.
2. For positive tests, $h_s(X\otimes Y)\le 2^{g(s)} h_j(X)h_k(Y)$.

No further uniform lower support or growth assumption is needed. The original case has $L=0$ by the primal and polar assumptions (scale the tests, using continuity at zero). Its finite max-relative entropy implies the support inclusion. Ordinary null marginals belong to the appropriate null sets. Indeed the null polar condition gives the same upper product inequality with no loss, and the identity has null support function one. Positive tests separate density operators from a compact convex set of densities by shifting any Hermitian separator by a scalar.

**Theorem.** Write $D_n$ and $D_{H,n}^\varepsilon$ for the infima over pairs in the question, and use base-two information. Then
$$
 \lim_{n\to\infty}D_n/n=R=\min_{a\in\mathcal A_1}F(a),\qquad
 F(a)=\lim_n n^{-1}\min_{\sigma\in\mathcal B_n}D(a^{\otimes n}\|\sigma).
$$
There is a finite constant $C$ depending only on the families and loss parameters such that for all $n$ and $0<\varepsilon<1$,
$$
 nR-C\sqrt{n/\varepsilon}\ \le D_{H,n}^\varepsilon
       \le nR+C\sqrt{n/(1-\varepsilon)}.                     \tag{1}
$$
The lower bound uses one effect for all pairs at a given tolerance. The upper bound uses one pair for all tolerances. The dependence on tolerance is not claimed sharp.

The [operator estimates](score.md) construct a single permutation-invariant score $Z_n$ on $S^{\otimes n}$. In particular $h_n(2^{Z_n})\le r_n$ with $r_n$ polynomial, and its product expectation $f_n(a)$ differs uniformly from $nF(a)$ by $O(e(n))$, where $e(n)=\log(2n)+g(n)=O(\sqrt n)$. The function $F$ is continuous and convex, and the product variance of the score is $O(n)$.

## 2. A coherent norm estimate

Pair each physical site on $S$ with an auxiliary copy, and let $\mathcal K=S\otimes S'$ of dimension $q$. Let $\Pi_n$ project onto its symmetric tensor power of dimension $d_n=\binom{n+q-1}{q-1}$. Write $d_0=1$. The isometry
$$
 (V_n\psi)(u)=\sqrt{d_n}\langle u^{\otimes n}|\psi\rangle
$$
uses uniform probability measure on the complex unit sphere. The resolution $d_n\int |u^{\otimes n}\rangle\langle u^{\otimes n}|\,du=\Pi_n$ follows by unitary symmetry and trace, or by integrating the monomials in an occupation basis. All physical operators are lifted by auxiliary identities. The score preserves this symmetric space since it commutes with simultaneous permutations. Write $Z$ for its restriction. Put $a_u=\operatorname{Tr}_{S'}|u\rangle\langle u|$ and let $M$ multiply by $f_n(a_u)$. Then
$$
                    \|V_n Z-M V_n\|\le C\sqrt n.             \tag{2}
$$

To prove this consider the twirl of a single operator $A$ supported on $k$ physical sites, the first $k$ by symmetry. On paired symmetric vectors the twirl is the compression $\Pi_n(A\otimes I)\Pi_n$. Write $a(u)=\langle u^{\otimes k}|A|u^{\otimes k}\rangle$, suppressing auxiliary identities. For a unit symmetric $\psi$, set $\eta(u)=(I\otimes\langle u^{\otimes(n-k)}|)\psi$. The difference between the transformed operator applied to $\psi$ and $a(u)(V_n\psi)(u)$ equals
$$
 \sqrt{d_n}\langle u^{\otimes k}| A(I-|u^{\otimes k}\rangle\langle u^{\otimes k}|)\eta(u)\rangle .
$$
Its squared integral is at most
$$
 \|A\|^2 d_n\int(\|\eta(u)\|^2-|\langle u^{\otimes n}|\psi\rangle|^2)\,du
 =\|A\|^2(d_n/d_{n-k}-1).
$$
For $k\le n/2$ the ratio minus one is at most $C_q k/n$ by the binomial formula. For larger $k$ use the trivial norm bound $2\|A\|$ on the difference. Thus each error is at most $C_q\sqrt{k/n}\|A\|$. Sum over the balanced expansion (5) of [score.md](score.md), using its first bound in (6), to obtain (2).

## 3. One lower tail on the coherent sphere

Use an invariant null density $\rho$ and the symmetric purification $\psi=\operatorname{vec}\sqrt\rho$. Under probability $|V_n\psi(u)|^2du$ we claim
$$
             \|(nR-f_n(a_u))_+\|_{L^2}\le C\sqrt n.           \tag{3}
$$
First work on $T$ for the supporting observable. Following [Zhang, Sections 2 and 6.1](https://yuxuanzhang1995.github.io/assets/pdf/agentic/generalized-quantum-equipartition-v1.pdf), there is a Hermitian $H$ on $T$ with
$$
 \operatorname{Tr}Ha\ge0\quad (a\in\mathcal A_1),\qquad
 F(b)\ge R+\operatorname{Tr}Hb\quad(b\in\mathcal D(T)).
$$
Indeed weakly separate the epigraph over $\mathcal D(T)$ from $\mathcal A_1\times(-\infty,R)$ in trace-one affine space times the real axis. The epigraph has interior. A separator independent of height is impossible since a finite average in $\mathcal A_1$ has full rank on $T$. Normalize the height coefficient and absorb the resulting constant into $H$.

Extend $H$ by zero on $S\ominus T$. In a basis diagonalizing $H\otimes I$ and the projection onto $T\otimes S'$, let the eigenvalues of the former be $h_i$. The squared components $|u_i|^2$ have the following mixture law. Draw occupation numbers $N_i$ in $\psi$, then use a Dirichlet law of parameters $N_i+1$. Indeed integration over phases removes all cross terms between different occupations, leaving the uniform simplex density weighted by $\prod_i |u_i|^{2N_i}$. The occupation average $Y=\sum h_i N_i/n$ has the law of the empirical one-site measurement of $H$ on $\rho$. For any $s>0$ the null polar bound and Hoeffding's scalar bound on each one-site null yield
$$
 \mathbb E e^{-snY}\le
 \left(\sup_{a\in\mathcal A_1}\operatorname{Tr}a e^{-sH}\right)^n
 \le \exp(ns^2 w_H^2/8),
$$
where $w_H$ is the eigenvalue range including zero. Equivalently use zero extension of the positive test off $S$. Integrating the resulting Gaussian bound gives $\mathbb E (Y_-)^2\le C/n$, also immediate for zero range. Here and below $y_-=\max(0,-y)$. The Dirichlet conditional mean of $\operatorname{Tr}Ha_u$ differs from $Y$ by $O(1/n)$, and its conditional variance is at most $\|H\|^2/(n+q+1)$. Hence the negative part of this trace has second moment $O(1/n)$.

For nested supports take $v$ the normalized projection of $u$ onto $T\otimes S'$ (arbitrary on the null event of zero projection). Since occupations outside it vanish,
$$
 \mathbb E\|u-v\|^2\le 2\mathbb E\|(I-P_{T\otimes S'})u\|^2\le 2q/(n+q).
$$
Thus $(\operatorname{Tr}Ha_v)_-$ also has second moment $O(1/n)$ by the pure-state trace norm bound. Use the supporting inequality at $a_v$, the product-rate estimate (4) and the Lipschitz estimate (7) of [score.md](score.md) to get (3). The coherent direction itself need not have a marginal in the null set.

## 4. Transfer to a spectral test

Let $P=\{Z<nR-2t\}$ and $J=\{M\ge nR-t\}$ for $t>0$. The separated spectra give $\|J V_n P\|\le C\sqrt n/t$. Indeed $X=J V_n P$, viewed between the two spectral ranges, satisfies $M_J X-XZ_P=J(M V_n-V_n Z)P$. Integrate $e^{-s M_J}$ times the right side times $e^{s Z_P}$ over $s\ge0$. This recovers $X$ by differentiation and costs at most $\int_0^\infty e^{-st}ds=1/t$ times the norm in (2). Empty spectral ranges are harmless. Since $V_n$ is isometric,
$$
 \|P\psi\|\le\|P V_n^\dagger J\|+\|(I-J)V_n\psi\|\le C\sqrt n/t
$$
by (3). This step separates spectral ranges without assuming that a spectral projection of the null state commutes with the test.

The same squared bound holds for the low physical score probability on every null by twirling. The restriction to the paired symmetric subspace respects spectral projections because it is reducing. Choose $t=C'\sqrt{n/\varepsilon}$ with a sufficiently large constant. The physical effect accepting at $Z_n\ge nR-2t$ has null acceptance at least $1-\varepsilon$. Its alternative cost is at most $r_n 2^{-nR+2t}$ by score (1). This proves the first inequality of (1), absorbing $\log r_n$.

## 5. The divergence limit and the other tail

From (2)–(3), $\operatorname{Tr}\rho Z_n\ge nR-C\sqrt n$ for every invariant null, by comparing expectations in $\psi$ and $V_n\psi$. Twirl any pair simultaneously, decreasing relative entropy by joint convexity. Its twirled alternative is dominated by $r_n b_n$ by score Section 1. Thus $D_n\ge nR-C\sqrt n-\log r_n$ by log monotonicity and $D(\rho\|\omega_n)\ge0$ (use positive regularization for singular inputs). Conversely the product of a minimizing one-site null $a$ belongs to $\mathcal A_n$ and $D(a^{\otimes n}\|b_n)\le nR+O(e(n))$. This proves the asserted limit even with imperfect tensors.

For the upper testing bound use this same pair $\rho=a^{\otimes n}, b_n$. Its score mean is at most $nR+C e(n)$ with variance at most $C n$ by score (8). Put $p=1-\varepsilon$. Increase the constant in $z=nR+C'\sqrt{n/p}$ so that $P_0=\{Z_n\le z\}$ has $\operatorname{Tr}\rho(I-P_0)\le p/4$. Every feasible effect $Q$ satisfies
$$
 \sqrt p\le\|\sqrt Q\sqrt\rho\|_2
 \le \|\sqrt Q P_0\sqrt\rho\|_2+\sqrt{p/4},
$$
where the norm is Hilbert–Schmidt. Thus $\operatorname{Tr} Q P_0\rho P_0\ge p/4$. The invariant density $\rho$ is at most $r_n\omega_n$. The reference matrices commute, so $P_0\rho P_0\le r_n 2^z b_n$. This gives $D_{H,n}^\varepsilon\le z+\log(4r_n/p)$, implying (1). The argument does not require $\rho$ to commute with $P_0$.

The result gives an order bound. A sharp second-order coefficient, and the full range of permissible errors in the product assumptions, are left open.
