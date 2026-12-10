# A rigorous upper bound for the four-qubit Dicke feedback benchmark

For the spin-two sector, target $m=0$, and parameters in Figure 3(d) of O’Connor, Ma and Genoni, the limsup of the long-time averaged ensemble fidelity is at most $1514375/1990022=0.7609840494\ldots$. The result also bounds any existing steady-state ensemble fidelity. The previous rigorous population bound in Eq. (53) was $625/799=0.7822277847\ldots$. The paper also gives a conjectural stochastic comparison. Our proof uses fluctuations produced by the measured noise in Eq. (54). The attainable optimum for this instance remains open. [Paper, Secs. IV–V and Fig. 3](https://arxiv.org/html/2503.19151v2) · [Physics Commons PC-2573](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2573)

## Model and conventions

Work in units of the maximum drive $\tilde u=1$. Then $\gamma=1/5$, $\kappa=2$, and the spin is $j=2$. Allow every predictable, possibly history-dependent drive $H=v_xJ_x+v_yJ_y$ with $v_x^2+v_y^2\le1$. The drift of the conditional density matrix is $-i[H,\rho]+\gamma\mathcal D[J_-]\rho+\kappa\mathcal D[J_z]\rho$, where $\mathcal D[L]\rho=L\rho L^\dagger-\{L^\dagger L,\rho\}/2$. Use the three independent innovations of Eq. (54), including homodyne measurement of $J_z$ and heterodyne monitoring of $J_-$. The $J_z$ noise of $p_m=\langle m|\rho|m\rangle$ is $2\sqrt{\kappa}(m-z)p_m\,dW_z$, with $z=\sum m p_m$. The argument permits mixed states in this sector and arbitrary initial conditions.

Use angle brackets for expectation under a limit of expected time occupation measures of $(\rho,v_x,v_y)$. Such limits exist along subsequences by compactness. For any bounded smooth test function of $\rho$, its mean drift in a limit is zero by the integrated Itô formula, since the endpoint difference divided by the time tends to zero. All quantities used below are bounded and continuous in state and applied control. We may select a subsequence attaining the limsup of the time averages. If the instantaneous ensemble fidelity converges, its Cesàro mean has the same limit.

## 1. The slack measures both a population mismatch and a fluctuating current

Set $P_m=\langle p_m\rangle$, $F=P_0$, and $h_m=\sqrt{(2-m)(3+m)}$. The downward drift current across the cut from $m+1$ to $m$ can be written
$$
 T_m=h_m(r_m p_{m+1}-d_m),\qquad r_m=\gamma h_m,\qquad
 |d_m|\le\sqrt{p_m p_{m+1}}.
$$
Indeed the Hamiltonian current has absolute value at most $2|H_{m,m+1}||\rho_{m+1,m}|$, and the damping current is $\gamma h_m^2p_{m+1}$. The drift of $p_m$ is $T_m-T_{m-1}$, with zero currents outside the ladder. Applying the occupation identity to the cumulative population through level $m$ gives $\langle T_m\rangle=0$ and $\langle d_m\rangle=r_m P_{m+1}$.

Write $\|f\|_2^2=\langle f^2\rangle$ for scalar random variables. Define $e_m=P_m-r_m^2P_{m+1}$. The following three estimates retain the slack of the population inequality.
$$
\begin{split}
\|\sqrt{p_m}-r_m\sqrt{p_{m+1}}\|_2^2&\le e_m,\\
\|p_m-r_m^2p_{m+1}\|_2^2&\le(1+r_m^2)e_m,\\
\|T_m\|_2^2&\le h_m^2 e_m.
\end{split} \tag{1}
$$
The first follows by replacing $\sqrt{p_m p_{m+1}}$ by its lower bound $d_m$ in the cross term. For the second, multiply the difference of square roots by their sum and use $(\sqrt{p_m}+r_m\sqrt{p_{m+1}})^2\le1+r_m^2$. For the third, expand the square and use $d_m^2\le p_m p_{m+1}$ to get
$$
 (r_m p_{m+1}-d_m)^2\le
 p_{m+1}(p_m-2r_m d_m+r_m^2p_{m+1})
 \le p_m-2r_m d_m+r_m^2p_{m+1}.
$$
The bracket is nonnegative. Its expectation is $e_m$.

Put $q=6/25$, $t=4/25$, $D=1+q(1+t)=799/625$. Introduce the instantaneous variables
$$
 X=p_{-1}-q p_0,\quad Y=p_{-2}-t p_{-1},\quad P=p_1+p_2
$$
and set $e=\langle X\rangle$, $d=\langle Y\rangle$, $u=\langle P\rangle$. All three means are nonnegative by (1) and positivity. Normalization gives
$$
 s=1-DF=(1+t)e+d+u. \tag{2}
$$
Dropping the slack $s$ recovers the published bound $F\le1/D$.

## 2. A drift estimate and an unavoidable diffusion

The drift of $X$ is $b_X=(1+q)T_{-1}-T_{-2}-qT_0$. Write $h=\sqrt6$. Besides (1), use $|T_0|\le h\sqrt{(1+q)p_1}$, which follows from $p_0+p_1\le1$. Consequently
$$
\begin{split}
 \|X\|_2&\le\sqrt{(1+q)e},\\
 \|b_X\|_2&\le(1+q)h\sqrt e+2\sqrt d+qh\sqrt{(1+q)u},\\
 \|X\|_2\|b_X\|_2&\le J s,\qquad J=82/25. \tag{3}
\end{split}
$$
For the last step set $v=(\sqrt{(1+t)e},\sqrt d,\sqrt u)$. The product of the two upper bounds is $A v_1^2+Bv_1v_2+Cv_1v_3$, with
$$
 A=\frac{h(1+q)^{3/2}}{1+t},\quad B=2\sqrt{\frac{1+q}{1+t}},
 \quad C=\frac{qh(1+q)}{\sqrt{1+t}}.
$$
Here $A\le729/250$, verified by squaring, and $J(J-729/250)-(B^2+C^2)/4=4726/453125>0$. Completing squares bounds this quadratic form by $J|v|^2$.

The coefficient of the $W_z$ innovation in $dX$ is exactly
$$
 \sigma_z=-2\sqrt{\kappa}\,(p_{-1}+zX).
$$
We claim $\langle p_{-1}+zX\rangle\ge qF-Ks$, with $K=123/100$. To see the cancellation, put
$$
 z_*=-q(1+2t)/D,\qquad c_x=1+2t+z_*(1+t),\qquad c_y=2+z_* .
$$
Substitution of the populations gives the pointwise identity
$$
 z=z_*-c_x X-c_yY+(1-z_*)p_1+(2-z_*)p_2.
$$
Both $c_x,c_y$ are positive. Since $X\ge-q$, and since $\|Y\|_2^2\le(1+t)d$ by (1), Cauchy–Schwarz gives
$$
 qF-\langle p_{-1}+zX\rangle
 \le a v_1^2+b v_1v_2+c v_3^2
$$
where
$$
 a=\frac{c_x(1+q)-(1+z_*)}{1+t},\qquad
 b=c_y\sqrt{1+q},\qquad c=q(2-z_*).
$$
The quadratic majorant by $K|v|^2$ follows from $K>0$,
$$
 K(K-a)-b^2/4=206458141/185136290000>0,\quad K-c=55173/79900>0 .
$$

## 3. Universal numerical upper bound

Apply the occupation identity to $X^2$. The independent noises add their squares, so $\langle\sigma_z^2\rangle\le-2\langle Xb_X\rangle$. Jensen's inequality and (3) now yield a necessary scalar inequality for every limiting occupation,
$$
 4\kappa(qF-Ks)_+^2\le2Js,\qquad s=1-DF. \tag{4}
$$
At $F_0=761/1000$, one has $s_0=16961/625000$, $qF_0-Ks_0=9328797/62500000>0$, and
$$
 (qF_0-Ks_0)^2-\frac{J s_0}{4}
 =\frac{101328467209}{3906250000000000}>0.
$$
Since $\kappa=2$, this contradicts (4). As $F$ increases from $F_0$ to $1/D$, the left-hand side of (4) increases and the right-hand side decreases. All $F\ge F_0$ are excluded. The positive rational margin also separates the feasible closed set from $F_0$.

## 4. The exact rational certificate

Tangenting the square in (4) at $b=3/20$ gives a rational bound directly. Indeed $(y_+)^2\ge 2by-b^2$ for all real $y$ and positive $b$. With $c=2J+16bK$ it follows that
$$
 F\le \frac{c+8b^2}{cD+16bq}=\frac{1514375}{1990022}.
$$
The improvement over the published bound exceeds 2.12 percentage points.

Here is how to encode the fluctuation proof in one polynomial identity. Let $C_m=\sum_{i\le m}p_i$ and $H_m=p_m-r_m^2 p_{m+1}+2\gamma T_m$. On the unit state sphere set $S_+=H_{-2}+(1+t)H_{-1}+p_1+p_2$, and let $V=p_{-1}+zX$. The mean of $S_+$ is $s$. The exact construction writes each of the following as a sum of squares with positive weights and, optionally, a factor from the control-disk constraint.
$$
 2Xb_X+2J S_+,\qquad V-q p_0+K S_++2\gamma(1+z_*)T_{-1}.
$$
For the first identity, complete squares in the three currents with penalties $J/2,9/16,2J/[6(1+q)]$ in increasing edge order. For the second, complete the mixed $XY$ term with $(21/29)(X-c_yY/(2(21/29)))^2$. The remaining terms come from edge-current determinants, population inequalities and normalization. These decompositions are generated by exact arithmetic.

Add the two expressions with weights $1,16b$, then add $8(V-b)^2$ and the squares of the two heterodyne noise coefficients of $X$. With $N=cD+16bq$, the storage polynomial is
$$
 P=-\frac{X^2+2\gamma c [C_{-2}+(1+t)C_{-1}]
                   +32b\gamma(1+z_*) C_{-1}}{N}.
$$
After division by $N$, the resulting squares equal $1514375/1990022-p_0-\mathcal A P$ on the sphere. There are 98 ordinary squares and 48 multiplied by $1-v_x^2-v_y^2$. The official checker independently expands the identity over the rationals. [Certificate builder](build_certificate.py) · [Certificate](submission/certificate.json) · [Official output](check_output.txt)
