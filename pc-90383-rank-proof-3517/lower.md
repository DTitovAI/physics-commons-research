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

Use mesh lengths $\delta_i=h_{n-i}/(\gamma_*\sqrt h)$, nodes $x_0=0$, $x_{i+1}=x_i+\delta_i$. Then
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

### 4.1. Local estimates and (13)

Write $G=Z^2$ and $G_i=G(ih)$. Fix $J=[d,e]$ with $0<d<e<\infty$ and choose compact intervals $J_1,J_2\subset(0,\infty)$ with $J\subset\operatorname{int}J_1$ and $J_1\subset\operatorname{int}J_2$. Subscripts on sums such as $\sum_J$ indicate $ih\in J$. For any fixed number of index shifts all shifted indices from $J$ lie in $J_1$, and those from $J_1$ lie in $J_2$, once $n$ is large. They are strictly inside the high list since $mh\to\infty$.

Uniformly on $J_2$, subtraction in (8) gives
$$
 W_i^*:=\frac{K_i-K_{i+1}}h
 =h^{-2}\left(\frac1{i(i+1)}+O(i^{-3})\right)
 =(ih)^{-2}+O_{J_2}(h).
$$
This quantity is bounded above and below by positive constants. From (12) we obtain $\sum_{J_2} E_i\le C_{J_2}$ and $\mathcal R=O(h)$. The constant here is independent of any fixed averaging or truncation lengths chosen later.

We prove the two assertions on $J_1$,
$$
 \sum_{J_1}|a_{i+1}-a_i|=o(1),\qquad
 \sum_{J_1}|a_i-hG_i|=o(1). \tag{13}
$$
Set $z_i=(-1)^i S_i$, $V_i=z_i+z_{i-1}$ and $w_i=\gamma_*\sqrt h/(4h_i)$, where $\gamma_*=2\sqrt2/\pi$. Then $a_i=w_i V_i^2$. The gamma ratios and (8) show that $s_nd_i$, $s_n\bar d_i$, $w_i$ are bounded above and away from zero on $J_2$. Also $w_{i+1}/w_i=(i+1)/(i+1/2)=1+O_{J_2}(h)$. The low part of the bounded loss controls $\sum_{J_2} z_i^2=O(1)$. The first term of $\mathcal R$ in (7) controls $\sum_{J_2}(z_i-z_{i-1})^2=O(h)$. Hence on $J_1$ we have $\sum(V_{i+1}^2+V_i^2)=O(1)$ and $\sum(V_{i+1}-V_i)^2=O(h)$, the latter by adding two successive differences of $z$. Cauchy–Schwarz gives
$$
 \sum_{J_1}|a_{i+1}-a_i|
 \le C h\sum_{J_1} V_{i+1}^2+
 C\left(\sum_{J_1}(V_{i+1}-V_i)^2
         \sum_{J_1}(V_{i+1}+V_i)^2\right)^{1/2}
 =O(\sqrt h).
$$
The same estimate holds on any fixed enlargement of $J_1$ strictly inside $J_2$.

Take a modulus of continuity $\omega$ of $G$ on a slightly enlarged $J_2$. By (11),
$$
 \sum_{J_2}|f_i-hG_i|
 \le\sum_{J_2}\int_{ih}^{(i+1)h}|f_i/h-G(x)|\,dx
       +(|J_2|+2h)\omega(h)=o(1).
$$
For fixed $q\ge1$ define $M_q b_i=q^{-1}\sum_{p=0}^{q-1} b_{i+p}$. Telescoping and the first estimate in (13) on the enlargement give
$$
 \sum_{J_1}|a_i-M_q a_i|
 \le \frac{q-1}2\sum_{\text{enlargement}}|a_{j+1}-a_j|=o(1).
$$
Because $a_i-f_i=E_i-E_{i-1}$ and $E_i\ge0$,
$$
 \sum_{J_1}|M_q a_i-M_q f_i|
 \le q^{-1}\sum_{J_1}(E_{i+q-1}+E_{i-1})\le 2C_{J_2}/q.
$$
Finally $\sum_{J_1}|M_q f_i-hG_i|\le\sum_{J_2}|f_j-hG_j|+(|J_1|+2h)\omega(qh)$. First let $n\to\infty$ for each fixed $q$, then let $q\to\infty$. This proves (13).

### 4.2. Existence of a mark and a summable error

For every $i$ in $J$, $x_{i+1}\ge d/2$ for all sufficiently large $n$. For the linear interpolant $U^{(n)}$ from §2,
$$
 D_i=\int_0^{x_{i+1}} |(U^{(n)})'|^2
 \ge \int_0^{d/2}|(U^{(n)})'|^2\longrightarrow B(d/2)>0
$$
where the convergence refers to the lower bound, by strong $L^2$ convergence and $v>0$ on the positive axis. Thus $F_i\ge D_i/2$ has a uniform positive lower bound. If there were no mark through $i$, (3) would give $0=P_{-1}\ge F_i$. This proves the simultaneous existence of a mark at or before each such $i$.

Partition from the first mark onward into blocks starting at a mark and ending just before the next mark, or at $m$ for the last one. Use the actual block length $k_i$, including cells outside $J$. Write $l=l(i)$ and $r=i-l$. Fix an integer $R\ge1$.
If $r\ge R$, then $P_{i-R}\ge P_l\ge F_i$ by (3), so $E_i\ge\sum_{j=i-R+1}^i a_j$. Otherwise set $q'=\min(k_i-1-r,R-r)$. The last mark through $i+q'$ is still $l$. Applying (3) at that index gives
$$
 E_i=(P_i-P_l)+(P_l-F_{i+q'})+(F_{i+q'}-F_i)
 \ge \sum_{j=l+1}^{i}a_j+\sum_{j=i+1}^{i+q'} f_j .
$$
The two cases each provide exactly $\min(k_i-1,R)$ terms within distance $R$ of $i$. Empty sums are allowed. Replacing each term by $hG_i$ yields
$$
 E_i\ge hG_i\min(k_i-1,R)-e_{i,R},\qquad
 e_{i,R}=\sum_{j=i-R}^{i+R}(|a_j-hG_j|+|f_j-hG_j|)+Rh\,\omega(Rh).
$$
Every index in the double sum occurs at most $2R+1$ times. Consequently
$$
 \sum_J e_{i,R}\le (2R+1)\sum_{J_1}(|a_j-hG_j|+|f_j-hG_j|)
        +R(|J|+2h)\omega(Rh)=o(1)
$$
for fixed $R$. This bound also applies to blocks crossing either endpoint of $J$, regardless of their full lengths.

### 4.3. From lengths to the dual integral

Let $Q_n=h^{-1}\sum_{i<m}(K_i-K_{i+1})E_i$ and $c_i=c(ih)$. The weights are nonnegative globally. On $J$ the uniform estimate for $W_i^*$ and the error bound just proved imply
$$
 Q_n\ge\sum_J h c_i\min(k_i-1,R)-o(1).
$$
Indeed the total replacement error for the weights is bounded by $O_J(h) R\sum_J hG_i=o(1)$, and the other error is at most $\sup_J W_i^* \sum_J e_{i,R}$. Under the rank budget there are at most $\lfloor1/h\rfloor$ marks by (3). A full block of length $k$ contributes $k(h/k)=h$ to the length budget and a fragment contributes at most $h$. Thus $\sum_J h/k_i\le1$.

For every fixed scalar $a\ge0$ it follows that
$$
 \begin{aligned}
 Q_n &\ge \sum_J h\left[c_i\min(k_i-1,R)+a/k_i\right]-a-o(1)\\
     &\ge \sum_J h\min\{g_a(c_i),Rc_i\}-a-o(1).
 \end{aligned}
$$
The first line adds a nonpositive quantity in total. In the second line use the candidate $k_i$ in (1) when $k_i\le R+1$, and use the bound $Rc_i$ otherwise. The last summand is continuous as a function of $ih$ on $J$. In fact $c$ has a positive minimum there, and the competitor $k=1$ costs $a$, so only finitely many integers can be needed uniformly. Hence
$$
 \liminf_n Q_n\ge\int_J \min\{g_a(c(x)),Rc(x)\}\,dx-a .
$$
Increase $R$ to infinity and then exhaust $(0,\infty)$ by compact intervals. Both passages use monotone convergence of nonnegative integrands. The resulting inequality holds separately for every $a\ge0$, so its supremum gives $\liminf Q_n\ge K$. In the unrestricted case use $Q_n\ge0$. Together with (12) and the quarter-cell lower bound from §3 this proves both lower bounds in (2).
