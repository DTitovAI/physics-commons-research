# Joint caps and the transition through the entropy index one

Use the notation and reductions of [Theorem A](sharp.md). In particular $t=|1-1/\alpha|$, $w=\min(g,v)$, $K=\min(d,g/w)$, $G=wK$.

**Theorem B.** Simultaneously for all indices, including the endpoints,
$$
 2w L_t(\log k)\ \le\ R_\alpha\ \le\
 \min\{G C_t,\ 2w L_t(\operatorname{arsinh}K)\},
 \qquad k=\lfloor\min(d/2,g/w)\rfloor .                                    \tag{3}
$$
A separate lower bound $w C_t$ holds throughout. For any sequence $K\to\infty$, $t\to0$,
$$
 R_\alpha=(1+o(1))\,2w L_t(\log K).
$$
In particular if $t\log K\to u<\infty$, the limiting ratio to $2w\log K$ is $\sinh(u)/u$, with value one at zero. The conclusion through $t\to0$ also covers $t\log K\to\infty$. At $t=0$ the additive uncertainty in (3) is $O(w)$. Below we resolve even the constant term for the registered choice $K=\log d$, $v=1$.

## 1. A strip with a real interval as its lower boundary image

Set $c_{ij}=2x_i x_j\operatorname{Im}M_{ij}/w$, $i<j$, and define the sine sum
$$
 Q(z)=\sum_{i<j} c_{ij}\sin(y_{ij}z).
$$
This uses the modular phases of the Schmidt compression as in [Han, Sec. 4](https://github.com/youn34756-ship-it/PC-005536/blob/d9a18cf167a6/PROOF.md). Crucially $Q(r)\in[-1,1]$ for real $r$. Indeed the Hermitian matrix $i\operatorname{Im} M=(M-\overline M)/2$ has norm at most $w$, and its expectation on the unit vector with entries $x_j e^{ir\log x_j}$ is $wQ(r)$. The two-direction budget (2) implies $|Q(z)|\le K$ throughout $0\le\operatorname{Im}z\le1$, since $|\sin(a+ib)|\le\cosh b$.

Let $T_m$ be the Chebyshev polynomial and $A=\operatorname{arsinh}K$. Then $|T_m(Q)|\le1$ on the real boundary and at most $\exp(mA)$ on the other boundary. Indeed the roots of $z^2-2Qz+1=0$ have moduli at most $K+\sqrt{1+K^2}$, and $T_m(Q)$ is the mean of their $m$th powers. The three-lines bound gives
$$
                     |T_m(Q(it))|\le \exp(mtA).
$$
For completeness apply the maximum principle on expanding rectangles to $T_m(Q(z))e^{imAz-\epsilon z^2}$, bounded by $e^\epsilon$ on the horizontal sides and vanishing uniformly on the distant vertical sides, then let $\epsilon\downarrow0$.

Write $Q(it)=i q$ with real $q$. For even $m$, $|T_m(iq)|=\cosh(m\operatorname{arsinh}|q|)$. Sending $m$ to infinity yields $|q|\le\sinh(tA)$, including the derivative bound at zero by division and passage to the limit for fixed $x$. Equation (1) proves (3)'s upper bound for the interior indices. At the two endpoints this is $2G$ directly by the norm proof. No logarithmic singularity is introduced as the index crosses one.

## 2. Lower bounds with a small support budget

Use Han's flagged swap (Sec. 6 of the same proof) with a phase. On both sides use a two-level flag and a $k$-level register, with another $k$-level local spectator. Take
$$
 V=iw(|11\rangle\langle00|-|00\rangle\langle11|)\otimes{\rm SWAP}_k .
$$
It has operator norm $w$ and spectral strength $wk$. On a product input the two sectors contribute at most $wk\sum_j\|a_j\|\|b_j\|$, by the swap rank bound. Equality holds on flag zero and a local maximally entangled pair per side. Denote this product input by $a$ and its swapped, both-flags-one image by $b$ (omit the phase). The latter has $k^2$ equal coefficients $1/k$ on locally disjoint flags from $a$.

For interior indices choose $\psi$ in their span so that the normalized powered Schmidt vector $x$ has one entry $1/\sqrt2$ and $k^2$ entries $1/(k\sqrt2)$. This is possible by taking coefficients proportional to $x_i^{1/\alpha}$. The compressed imaginary entries between the singleton and each of the $k^2$ entries have magnitude $w/k$ and equal sign, so (1) gives exactly $2wL_t(\log k)$. At one half take $a$ for rate $2wk$. At infinity use the equal-Schmidt state proportional to $a+kb$ with the direction of the rotation chosen to increase its singleton. The fractional increase is $wk$ and the absolute rate is $2wk$. A two-qubit example gives the other lower bound.

Since $\log k=\log K+O(1)$ and $A=\log K+O(1)$ as $K\to\infty$, the asserted joint limit follows by integrating $\partial_y\log L_t(y)=t\coth(ty)\le t+1/y$ for $y>0$, with the continuous interpretation at zero. This squeeze has no fixed-index uniformity assumption.

## 3. A ladder reaching the upper constant

**Theorem C.** For $K\to\infty$ and $\log d/\log K\to\infty$,
$$
          R_\alpha=(1+o(1))\,2wL_t(\log(2K))
$$
uniformly in $0\le t\le1$. At index one, if $\log d/(\log K)^{3/2}\to\infty$,
$$
                      R_1=2w\log(2K)+o(w).                              \tag{4}
$$
Thus $R_1(\log d,1,d)=2\log\log d+2\log 2+o(1)$. In this regime the factor of two inside the logarithm is significant.

Take $r=\lfloor K+\sqrt{K^2-1}\rfloor\ge2$ and levels $j=0,\ldots,m$ with $r^{2j}$ distinct labels at level $j$, requiring $\sum_j r^{2j}\le d$. On the matched subspace spanned by $|i,i\rangle$ define $u_j$ as the normalized uniform vector at level $j$. Take
$$
 V=\frac{iw}{2}\sum_{j<m}(|u_j\rangle\langle u_{j+1}|-|u_{j+1}\rangle\langle u_j|)
$$
and zero elsewhere. Its norm is at most $w$ by the shift bound. Its absolute column sums on the matched subspace are at most $w(r+1/r)/2\le G$. For any such matched-subspace matrix $B$ the spectral strength equals its largest absolute column sum. A basis input realizes the lower bound. For arbitrary local inputs $\sum_i |i\rangle a_i$ and $\sum_j |j\rangle b_j$, expand the output as $\sum_{\ell,i}B_{\ell i}|\ell,\ell\rangle a_i b_i$. The Schmidt sum is bounded by the sum of the term norms, giving the upper bound by $\sum_i\|a_i\|\|b_i\|\le1$. This also handles all spectators.

With equal $x$-mass on the levels, each level ratio is $r$ and (1) gives
$$
                R_\alpha\ge 2w\,\frac{m}{m+1}\,L_t(\log r).
$$
Use the previous endpoint examples when $t=1$. Choose the largest possible $m$. Under the first growth condition $m\to\infty$ and $\log r=\log(2K)+O(1/K)$. The derivative estimate in Section 2 makes the relative error uniform in $t$.

For the additive claim take $x$ equal to $a_j/r^j$ on each label in level $j$, where
$$
 a_j=\sqrt{2/(m+2)}\sin((j+1)\pi/(m+2)).
$$
All amplitudes are positive and $\sum_j a_j^2=1$. At index one the signed rate divided by $2w$, up to global sign, is
$$
 \sum_{j<m} a_j a_{j+1}\big(\log r+\log(a_j/a_{j+1})\big)
     =\cos(\pi/(m+2))\log r .
$$
This signed identity uses (1) without sorting, using oriented pairs and odd $L_0$. The logarithmic corrections cancel by reflection and the cosine follows from the path eigenvector equation. The second growth condition ensures $(\log K)/m^2\to0$, proving (4). With only $d$ comparable to $K$ the ladder need not fit. We make no assertion of a sharp constant there for fixed $0<t<1$.
