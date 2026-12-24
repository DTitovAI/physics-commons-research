# 1. What one purity can and cannot say

All traces are of a single fixed transfer. Its raw eigenvalues are $\lambda_0>\lambda_1\ge\cdots\ge0$. Write $S$ for the raw transfer, $T=S/\lambda_0$ for the normalized one, $z=\lambda_1/\lambda_0=e^{-m}>0$, $R_s=\operatorname{Tr} T^s-1$ and $Z(s)=\operatorname{Tr}S^s$. Time is an integer number of steps. In particular $m$ is in lattice units. Section 2 specifies the Wilson normalization and gives the regulator estimates used here.

## Why a fixed choice of replicas can fail

In [YM-E8, equation (10) and preceding test](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/517d3829001cbe3403d1948a1a56f2129c21dd94/pc-141-ym-e8-periodic-error/4-rate.md), let the base period be $M$, and let $p_i$ be the probabilities proportional to $(\lambda_i/\lambda_0)^M$. For $j\ge1$, renaming the power sums to avoid confusion with the excited traces, set $U_j=\sum p_i^{j+1}$, $Q_j=U_{j+1}/U_j$ and $D_j=U_j/Q_j^{j+1}-1$.

Keep a fixed $0<z<1$ and take one vacuum and $K$ excited levels with ratio $z$. Then
$$
 1+D_j=\frac{(1+K z^{M(j+1)})^{j+2}}{(1+K z^{M(j+2)})^{j+1}} .
$$
At fixed $M,j$ this is asymptotic to $K$ although $m$ is fixed. The same example has $P_n=Z(2n)/Z(n)^2\to0$ at each fixed $n$. The spectrum is realized by the strictly positive matrix $z I+(1-z)\mathbf 1\mathbf 1^*/(K+1)$. This example tests a spectral inference. It is not a Wilson counterexample.

## Two ends of an interval

For the probabilities at time $n$, let $p$ be their largest value and $P=P_n$ their purity. Put
$$
 G(P)=
 \begin{cases}
 \log\frac{1+\sqrt{2P-1}}{1-\sqrt{2P-1}}, &P>1/2,\\
 0,&P\le1/2.
 \end{cases}
$$
Since $P\le p$ and $P\le p^2+(1-p)^2$, the high-purity branch implies $R_n=(1-p)/p\le e^{-G(P)}$. Thus $m\ge G(P)/n$ as in [Huai-Ming Yu, section 3](https://raw.githubusercontent.com/hmyuuu/OP/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/PC-141-YM-E1/proof.md). In the other direction $P\ge p^2$ gives
$$
 R_n\ge P^{-1/2}-1\ge(\sqrt2-1)e^{-G(P)}.
$$
For $P\le1/2$ the last inequality is immediate. Otherwise put $u=e^{-G(P)}\in(0,1)$, so $P=(1+u^2)/(1+u)^2$. The concave function $(1+u)/\sqrt{1+u^2}$ on $[0,1]$ is at least the chord from 1 to $\sqrt2$.

If $\operatorname{Tr}T\le e^B$, then $R_n\le e^{B-(n-1)m}$. Consequently for $n\ge2$
$$
 \boxed{\quad \frac{G(P_n)}{n}\le m\le
 \frac{G(P_n)+B+\log(1+\sqrt2)}{n-1} .\quad} \tag{1}
$$
One can replace the numerator on the right by $B-\log(P_n^{-1/2}-1)$ for the sharper upper bound. If $m\le M_0$ independently, rearrangement gives
$$
 0\le m-\frac{G(P_n)}n\le\frac{B+\log(1+\sqrt2)+M_0}{n}. \tag{2}
$$
The upper bound on $m$ is an **upper** bound on an energy difference. It is used to bound the cost of extraction. It gives no lower bound on a physical gap.

## A nonnegative measurement of the small difference

There is also a version with no subtraction of nearly equal partition functions. Take $n$ even. On the physical slice use the symmetric nonnegative gauge-averaged kernel $K$ of $S^{n/2}$ with product Haar measure. Then
$$
 E_n=1-P_n=
 \frac{\int (K(x,y)K(x',y')-K(x,y')K(x',y))^2\,dx\,dy\,dx'\,dy'}
 {2 Z(n)^2} . \tag{3}
$$
Each square integrates to $Z(n)^2$ before combining the two terms. The cross integral is $\operatorname{Tr}[(K K^*)^2]=Z(2n)$. Equivalently the numerator integrates squared two-by-two minors. The affinity interpretation of $K$ in [my #6341](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/ba5938d7b70adecfe60c049269c734fa6e3a7fb9/pc-141-ym-e9-ordered-pairings/sections.md) addresses the largest weight. Here the sum of all minors retains the entire complement.

Since $P_n\le(1+R_n)^{-1}$ and $P_n\ge (1+R_n)^{-2}$,
$$
 \tfrac12 e^{-nm}\le E_n\le 2 e^{B-(n-1)m} .
$$
In particular $|-\log E_n/n-m|\le (B+M_0+\log 2)/n$. A certified multiplicative enclosure within factors $e^{\pm d}$ incurs at most $d/n$ additional error in this readout. This statement is about relative error on the integrated deficit. It does not assert that Monte Carlo sampling resolves rare events, that individual determinants are well conditioned, or that raw partition functions with fixed absolute precision suffice.

[Next, the Wilson trace bound](2-trace.md)
