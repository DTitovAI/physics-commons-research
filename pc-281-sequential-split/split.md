# A causal split of a tilted spherical density

Denis Titov · Independent researcher · [PC-281](https://openrsi.foundation/openrsi-physics/#commons/p/PC-281)

All expectations below use normalized area on the unit sphere in three dimensions, with coordinate $X$. Define
$$
 L_u(X)=1+u\cdot X,\qquad
 w=91/200,\qquad \delta=w-1/3=73/600.
$$

**Refinement lemma.** Given any convex decomposition $u=\sum_i p_i u_i$ of a closed unit ball point into closed unit ball points, there are nonnegative probability densities $D_i$ with
$$
 \sum_i p_i D_i=L_u,\qquad \mathbb E X D_i=u_i/3+\delta(u_i-u).
                                                                         \tag{1}
$$
The common left side is specified independently of the decomposition.

It suffices to work with unit vectors, by splitting each nonunit child into unit vectors and averaging the resulting densities for that child. Discard zero-weight children. Start with $L_i=L_{u_i}$. For each pair put
$$
 A_{ij}=\frac{3-2u_i\cdot u_j}{3-2u_i\cdot u},\qquad
 \sum_j p_j A_{ij}=1 .
$$
We seek antisymmetric functions $g_{ij}=-g_{ji}$, zero on the diagonal, satisfying
$$
 -A_{ij}L_i\le g_{ij}\le A_{ji}L_j,\quad
 \mathbb E g_{ij}=0,\quad
 \mathbb E Xg_{ij}=\delta (u_i-u_j).                                      \tag{2}
$$
Then $D_i=L_i+\sum_j p_jg_{ij}$ works. Antisymmetry gives pointwise conservation and the directed budgets give positivity. Equal directions need no correction.

## 1. Resources for one pair

Relabel the pair so $a=A_{ij}\le b=A_{ji}$. Write
$$
 u_i=M+s e,\quad u_j=M-s e,\quad |e|=1,\quad M\perp e,\quad
 m=|M|=\sqrt{1-s^2},\quad 0<s\le1 .
$$
Set $N=1+4s^2$, $B=1/2-s/3$, $K=2s\delta$ and
$$
 r_0=\frac{b-a}{b+a},\qquad
 r_*=\max(0,5K/(NB)-1),\qquad r=\min(r_0,r_*),\qquad c=\frac{a}{1-r}.
$$
Use amounts $a'=c(1-r)=a$, $b'=c(1+r)\le b$. We claim
$$
                      c B(1-r^2)\ge K .                                 \tag{3}
$$
If $r=r_*$ the left side is $a B(1+r_*)\ge NB(1+r_*)/5\ge K$. If $r=r_0$, it is $2ab B/(a+b)= NB/(3-2M\cdot u)\ge NB/(3+2m)$. The scalar inequality needed here is
$$
                       NB\ge (3+2m)K.                                   \tag{4}
$$

## 2. Half-sphere exchange

Use coordinates $z=e\cdot X$ and $y=M\cdot X$. The variable $z$ has uniform law on $[-1,1]$. At fixed $z$, the orthogonal component of $X$ has mean zero and second moment $(1-z^2)I/2$ on the orthogonal plane. Start with
$$
 g(X)=
 \begin{cases}
   -a'(1+y+sz),&z<0,\\
    b'(1+y-sz),&z\ge0 .
 \end{cases}
$$
It obeys the two capacity bounds in (2). Its mean is $(b'-a')(1-s/2)/2$, perpendicular moment $(b'-a')M/6$, and axial moment $c B$. These formulas use only $L_i=1+y+sz$ and $L_j=1+y-sz$.

For $r=0$ these are the desired zero mass and transverse moment. For $r>0$ set
$$
 T=\frac{B}{(1-s/2)/2},\quad t=rT,\quad
 F=\frac{1-s/2}{t},\qquad G=\frac{2}{t(3-t^2)} .
$$
Subtract $(b'-a')(F+Gy)$ from $g$ on $0\le z\le t$. This removes precisely the preceding mass and transverse moment since $Ft=1-s/2$ and $G(t-t^3/3)=2/3$. It removes an axial moment $(b'-a')Ft^2/4=cr^2 B$. This last identity is the reason to choose width proportional to imbalance. The axial moment left is exactly the left side of (3).

For this correction it suffices that $0<t<1$ and
$$
 rF\ge m\,rG,\qquad rF+rst+m|1-rG|\le1.                               \tag{5}
$$
Indeed it is nonnegative by the first inequality. The spare room down to the lower capacity on this interval is $2c(1+y-rsz)$, and $r(F+Gy)\le1+y-rsz$ by the second. Thus the bounds survive. Multiply by $K/[cB(1-r^2)]\in[0,1]$ to obtain (2).

## 3. Checking the scalar inequalities

[check.py](check.py) uses integer square roots and rational arithmetic to verify (4) and the following implication on $0\le s\le1$,
$$
 5K>NB\ \Longrightarrow\ s\ge3/5,\quad r_*<1,\quad r_*T<1,\quad
 \text{(5) holds for every }0<r\le r_* .
$$
For clarity, on a closed subinterval $[l,h]$, $m$ is bounded above by rounding $\sqrt{1-l^2}$ up on a grid of spacing $10^{-12}$. The monotone bounds for $N,B,K$ use $l,h,h$, respectively, for the lower bound on $NB$ and upper bound on $K$. If $NB\ge5K$ throughout, no correction is used. Otherwise $p=5K_{\max}/(NB)_{\min,\mathrm{bound}}-1$ bounds $r_*$. The decreasing $T$ has limits $T_0=T(h)$ and $T_1=T(l)$. The enclosures are
$$
 \frac{1-h/2}{T_1}\le rF\le\frac{1-l/2}{T_0},\quad
 \frac{2}{3T_1}\le rG\le\frac{2}{T_0(3-p^2T_1^2)},\quad rst\le hp^2T_1 .
$$
Using the worse endpoint for the absolute value proves (5). Whenever the tests do not suffice on a box, the code checks both closed halves. It fails if depth 25 does not suffice. [The run](checks.txt) terminates at maximum depth 16 with 932 successful intervals. This covers arbitrarily close directions and includes the antipodal limit without dividing by $m$.
