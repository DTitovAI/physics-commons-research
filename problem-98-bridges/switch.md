# A finite estimate for observing both kinds of square

Keep the notation of [the localization estimates](locality.md). Put $a=1/72$, $d=57/31250$, $b=4/25$ and $\delta=911/500000$. On every allowed box at $(g,h)=(0.63,0.09)$ define $U=\min(P,W/2)$ by joint measurement of the triplet projectors. Then

$$
\langle K\rangle\ \ge\ \delta\mu-\frac{929}{1000}-\frac{51}{50}\langle U\rangle .
$$

In particular, if $\mu\ge510$ and $\langle K\rangle<0$, a **single** occupation measurement must have positive probability to show both a fully occupied planar square and a fully occupied vertical square. The mean threshold is sufficient. The argument places no upper cutoff on an individual occupation pattern. The cube-root estimate in [Section 2](locality.md) retains a stronger asymptotic coefficient on $\min(P,bW)$.

## Proof

Use a purified state if necessary and let $\psi_X$ be its component in the pattern $X$ of triplet dimers. Set $p_X=\Vert\psi_X\Vert^2$ and $y_X=W_X-2P_X$. For an integer $y$, let $(c_y,s_y)$ denote the following unit vector in the first quadrant. Use the [121 stored integers](switch.json) divided by $10^6$ as values of $t_y$ at $-64\le y\le56$, extended by 0 to the left and 1 to the right. Set

$$
(c_y,s_y)=\left(\frac{1-t_y^2}{1+t_y^2},\ \frac{2t_y}{1+t_y^2}\right),\qquad
q_y=d-\delta+(a-d)s_y^2>0.
$$

Apply $K\succeq dD-bW$ to the vector with components $c_{y_X}\psi_X$ and $K\succeq aD-P$ to the vector with components $s_{y_X}\psi_X$. Their summed lower bound is

$$
\sum_X p_X\left[(\delta+q_{y_X})D_X-P_X s_{y_X}^2-bW_X c_{y_X}^2\right].
$$

The only difference between their summed energy and the original energy is in the off-diagonal parts of directed planar triangles. Each transition joins $X$ to $Y=X\cup\{j\}$, where $j$ is the tip dimer and the source dimer is occupied in both patterns. Write $x=y_X$, $y=y_Y$ and $f=1-c_x c_y-s_x s_y$. For **one** such triangle the change in the real quadratic form is at most

$$
2\frac{g}{\sqrt 2} f\sqrt{p_Xp_Y}
\le \frac{q_x}{2}p_X+\frac{g^2 f^2}{q_x}p_Y.
$$

This uses the off-diagonal norm in [Section 2](locality.md). There are at most $2D_X$ outgoing triangles from occupied centres in $X$. Their first terms are paid for by $q_xD_Xp_X$.

For the second terms, fix $Y$ and remove one triplet at $j$. Write $n_P(j)$ and $n_W(j)$ for the numbers of occupied planar and vertical squares lost. Each occupied square has four distinct vertices even on the smallest permitted tori. Thus

$$
0\le n_P(j)\le4,\quad 0\le n_W(j)\le8,\qquad
\sum_{j\in Y} n_P(j)=4P_Y,\quad\sum_{j\in Y}n_W(j)=4W_Y .
$$

The step $y-x=n_W(j)-2n_P(j)$ is between $-8$ and $8$. A zero step costs nothing. Define

$$
m_\pm(y)=\max_{1\le k\le8}\frac{(1-c_y c_{y\mp k}-s_y s_{y\mp k})^2}{k q_{y\mp k}}.
$$

The sum of positive steps is at most $4W_Y$ and the sum of magnitudes of negative steps at most $8P_Y$. A tip dimer has only two incoming triangles. Including the original diagonal penalties, the total cost assigned to pattern $Y$ is at most $p_Y(A_y P_Y+B_y W_Y)$ where

$$
A_y=s_y^2+16g^2m_-(y),\qquad B_y=b c_y^2+8g^2m_+(y).
$$

By definition $P_Y=U_Y+(-y)_+/2$ and $W_Y=2U_Y+(y)_+$. The remaining claims are just

$$
A_y(-y)_+/2+B_y(y)_+\le929/1000,\qquad A_y+2B_y\le51/50 .
$$

[The rational verifier](occupation.py) evaluates both inequalities over all 137 integers from $-72$ through $64$, including 2192 one-sided comparisons. Outside that range the unit vector is constant on the full neighborhood of radius eight. The first left side is then zero, and the second is $1$ or $2b$. Summation proves the result. Neither monotonicity of the angles nor an optimizer guarantee is required.

## Smaller windows

Apply the estimate above to the state extended by singlets from a random window as in [Section 3](locality.md). Write $U_{\rm win}$ for the minimum of the planar count and half the vertical count inside it. With the window notation $m,\theta$ of that section, negative energy implies

$$
\frac{51}{50}\mathbb E\langle U_{\rm win}\rangle\ \ge\
(\delta-\theta)m-929/1000.
$$

For the widths $(2400,2400,1200)$ shortened to the available periods, $\theta\le 1/1200$. If $m\ge1050$, the mean of $U_{\rm win}$ exceeds $m/10000$. For 150 whole consecutive layers in a box of height $L_z\ge150$, use $\theta=3h/(2\cdot150)$ instead. A mean of **seven triplets per layer** over the entire box suffices for positive probability of both face types together in some such slab. When $L_z<150$, the whole-box criterion $\mu\ge510$ still applies.

Run `python -B occupation.py` to check the arithmetic, including both window constants.
