# Lower bound including the lattice correction

All symbols are as in [proof.md](proof.md). Prefix differences start at index zero. Put $a_i=(A_i-A_{i-1})/4$, $P_i=A_i/4$, $f_i=F_i-F_{i-1}$, and $E_i=P_i-F_i\ge0$. We may assume $L_n(A)\le I+O(h)$, since [upper.md](upper.md) supplies such competitors. Use subsequences throughout when taking lower limits.

## 1. Exact identities

Choose $\bar d_i$ by inserting $2/(1+t)$ in the beta integral for $d_i$, whose density is proportional to $t^i(1-t)^{-1/2}$ on the unit interval. Then $\bar d_i+\bar d_{i+1}=2d_i$. Complete the squares:
$$
 s_n\sum_{i=0}^m d_i S_i^2
 =\sum_{i=0}^m K_i a_i+\mathcal R,\quad
 K_i=\frac{\bar d_i/d_i}{h(i+1/2)},\quad
 \mathcal R=\frac{s_n}{4}\sum_{i=0}^m\bar d_i(S_i+S_{i-1})^2+
 \frac{s_n}2\bar d_{m+1} S_m^2.
 \tag{7}
$$
In particular $K_i$ decreases, since the beta law shifts to the right. For $i\ge1$,
$$
 h K_i=1/i-1/(4i^2)+O(i^{-3}),\qquad
 i(1-i h K_i)\le \frac{i(i+3)}{(i+1/2)(4i+6)}<.30 .
 \tag{8}
$$
Indeed $2/(1+t)=1+(1-t)/2+O((1-t)^2)$ with nonnegative remainder and the first two beta moments of $1-t$ are $1/(2i+3)$ and $3/((2i+3)(2i+5))$. Also $h K_0\ge7/3$. Summation by parts gives
$$
 \sum K_i a_i=\sum K_i f_i+\sum_{i<m}(K_i-K_{i+1})E_i+K_m E_m .
 \tag{9}
$$

Use mesh lengths $\delta_i=h_{n-i}/(a_0\sqrt h)$, nodes $x_0=0$, $x_{i+1}=x_i+\delta_i$. Then
$$
 D_i-D_{i-1}=(U_{i+1}-U_i)^2/\delta_i,\qquad
 s_n d_{n-i}=\delta_i(1+O(1/n)).
 \tag{10}
$$
Uniformly up to $m$, by the gamma ratio asymptotic, $\delta_i/h=(1-i/n)^{-1/2}(1+O(1/n))$, and successive ratios differ from one by $O(1/n)$. Thus for $i h$ bounded, $x_i=i h+O(h^2)$ and $\delta_i=h+O(h^3)$.

## 2. The leading compactness needed at the next order

For clarity we give the compactness argument, building on Section 5 of [Zhang and Cui](https://github.com/DelicateNorman/separable-rank-wigner/blob/744c354240d364de39468bc56fcab23d65ce0cfb/proof.md). The bounds $P_i\le C(i+1)h$ follow from (7), and $D_i\le2F_i\le2P_i$. Interpolate $U$ linearly on (10). Its derivative is locally bounded in $L^2$. Pass to a locally uniform limit $u_0$ with weak derivative convergence, and let $T\to T_\infty$ along this subsequence, allowing infinity. Then $T_\infty\ge\int u_0'^2$.

The high loss on bounded intervals tends to $\int u_0^2$ there. The low loss dominates $\sum_i (K_i-K_{i+1})F_i$ with the terminal term understood as $K_m F_m$. On compact intervals inside $(0,\infty)$ the weights divided by $h$ converge uniformly to $1/x^2$ by (8). The pointwise lower limit of the corresponding prefix at $i=\lfloor x/h\rfloor$ is at least $\Phi(\int_0^x u_0'^2,T_\infty)$ by weak lower semicontinuity, first on shorter intervals. Fatou gives a total lower limit at least $J(u_0)\ge I$. Thus $u_0=u$, the unique minimizer, and $T_\infty=t<\infty$ by strict increase in the second argument wherever the first is positive. Extending just the interpolated derivatives by zero after the high mesh, they converge strongly in $L^2(0,\infty)$ by convergence of their full norms. Consequently
$$
 \max_i(D_i-D_{i-1})=o(1),\qquad
 f_i/h\longrightarrow Z^2
 \ \text{in local } L^1
 \tag{11}
$$
on the uniform cells $[ih,(i+1)h)$. The latter follows by the mean value formula for $\Phi$, uniform convergence of cumulative masses and (10). Changing back from the slightly varying mesh preserves local strong convergence by approximation by continuous functions.

## 3. Compare to a continuum competitor to accuracy $o(h)$

Choose an integer $J_n$ between $n/4$ and $n/3$ with $U_{J_n}^2=O(h^2)$. It exists by the high loss bound and there are order $h^{-3}$ choices. Retain nodes through $J_n$, use linear interpolation except on cell zero, and append a linear decline to zero in length one. On the first cell use
$$
 \tilde u(x)=1+(U_1-1)(x/\delta_0)^2 .
$$
This removes the singular derivative cost and adds $D_0/3$ to the first derivative mass. Here $D_0=O(h)$ and $|1-U_1|=O(h)$. By trapezoidal integration of the square on the mesh, using (10) and the sign of the interpolation error, the high loss dominates
$$
 \int \tilde u^2 - h/2 - O(h^2).
$$
In detail, interior nodal weights are $(\delta_{i-1}+\delta_i)/2$, there is the missing half of the first cell, and the last node has at least its required weight up to relative $O(1/n)$. The modification of the first cell and the appended tail cost $O(h^2)$.

For the derivative cost first keep the second argument of $\Phi$ fixed at $T$. In the first argument use zero mass through the first cell and then the true linear-cell increments for $1\le i<J_n$. Denote the resulting cumulative function by $B^0$, held constant afterwards. Restoring the quadratic cell costs at most $2D_0/\delta_0$, by the 1-Lipschitz bound and $\int_{\rm cell} \tilde u'^2/x=2D_0/\delta_0$. Restoring the appended derivative costs $O(h^2)$ or less. Increasing the terminal argument if necessary costs at most $C(D_0+h^2)$: its increase is at most $D_0/3+O(h^2)$, $T$ is bounded below and the integral with fixed $T$ is bounded. The latter bound follows from (7), (9) and $\sum K_i(D_i-D_{i-1})\le4\sum K_i f_i$, since $\partial_1\Phi\ge1/4$ for prefixes at most $T$. Use also $x_i\gtrsim ih$ for $i\ge1$. The integrated terminal derivative is bounded by this cost divided by $T$.

On a cell $i\ge1$ replace the increment density of $\Phi(B^0,T)$ by that computed with the original prefixes $D_{i-1}$, thus restoring $D_0$ in the argument. The resulting underestimate in the integral of $x^{-1}d\Phi$ is at most $C D_0$ by the same sum, since the relative change of $\partial_1\Phi$ is $O(D_0)$. All first-cell costs and errors of order $D_0$ are covered by $K_0 f_0$ for large $n$, because $f_0/D_0\to1$ when $D_0>0$ and $hK_0\ge7/3$.

For the remaining cells let $r_i$ be the average of $1/x$ weighted by $d\Phi$ on the linear cell with original prefixes. Ignore zero increments or use uniform weight there. In the coordinate $\sigma=(x-x_i)/\delta_i$ the normalized density is $1+o(1)$ uniformly by (11). We have $K_i\ge r_i$ for all $1\le i<J_n$ once $n$ is large. Indeed
$$
 r_i\le\frac{1+O(1/n)}{ih}
 \left(1-\frac1i\mathbb E\frac{\sigma}{1+\sigma/i}\right).
$$
The expectation is at least $1-\log2-o(1)>.30$. For indices with $i/n$ small enough the factor $1+O(1/n)$ is absorbed by this strict gap in (8). For the others, $x_i/(ih)$ exceeds one by a fixed amount by (10). On compact intervals away from zero and infinity,
$$
 (K_i-r_i)/h\longrightarrow 1/(4x^2)
$$
uniformly by the mean $1/2+o(1)$ and (8). Combining the estimates gives
$$
 L_n(A)\ge J(\tilde u)-h/2-O(h^2)
 +\sum_{1\le i<J_n}(K_i-r_i)f_i+\mathcal R+
 \sum_{i<m}(K_i-K_{i+1})E_i .
 \tag{12}
$$
The first sum divided by $h$ has lower limit at least $\frac14\int c$ by (11) and exhaustion. All three displayed remainders on the right are nonnegative and $O(h)$ since $J(\tilde u)\ge I$.

## 4. The full delay cost

For an interior compact interval, enlarging it slightly whenever finite shifts are used, (12) implies $\sum E_i=O(1)$. Also
$$
 \sum |a_{i+1}-a_i|=o(1),\qquad
 \sum |a_i-h Z(ih)^2|=o(1).
 \tag{13}
$$
For the first claim put $z_i=(-1)^i S_i$. On such an interval the weights $s_n\bar d_i$ and $a_0\sqrt h/h_i$ are bounded above and below, successive ratios of the latter are $1+O(h)$, $\sum z_i^2=O(1)$ and $\sum(z_i-z_{i-1})^2=O(h)$ by (7),(12). Apply Cauchy–Schwarz to differences of the squares of $z_i+z_{i-1}$. For the second claim compare sliding averages of $a_i$ and $f_i$ over any fixed $q$ consecutive indices. Their summed absolute difference is at most $2\sum E_i/q$ by telescoping. Use the first claim and (11) to remove averaging for fixed $q$, then let $q$ increase. This is why an instantaneous low packet placed solely at the mark would give the wrong coefficient.

Eventually each interior index $i$ has a preceding or current mark by (3), since $D_i$ has a strictly positive limit there. Let its block, beginning at that mark $l$, have length $k_i$ up to the next mark or the end of the high list. Fix an integer $R>0$. If $i-l\ge R$, then $P_{i-R}\ge F_i$ by (3), so $E_i$ dominates the sum of the last $R$ low increments through $i$. Otherwise put $r=i-l$ and $q=\min(k_i-1-r,R-r)$. Then $P_l\ge F_{i+q}$ and
$$
 E_i\ge \sum_{j=l+1}^{i}a_j+\sum_{j=i+1}^{i+q}f_j .
$$
Thus the lower bound is $hZ(ih)^2\min(k_i-1,R)$ up to errors summing to $o(1)$ on the compact interval by (11),(13). This uses both the low increments **after** each mark and the high increments **before** the next mark.

Under the budget there are at most $\lfloor1/h\rfloor$ marked blocks, so $\sum h/k_i\le1$ over any subset of their cells. Use $(K_i-K_{i+1})/h\to1/x^2$ on the interval. Adding $a\,h/k_i$ per cell and subtracting $a$ in total yields a lower limit for the last sum in (12) divided by $h$ of at least
$$
 \int_{\rm interval}\min\{g_a(c(x)),R c(x)\}\,dx-a .
$$
Send $R$ to infinity and exhaust the positive axis, then maximize over $a\ge0$. This gives $K$. Without the rank restriction just use nonnegativity. This proves the two lower bounds in (2).
