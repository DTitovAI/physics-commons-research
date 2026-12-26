# Rectangular tiling rays with unbounded deviations from constant-speed drift

**Answer to PC-1603.** No. A single periodic tiling by four types of rectangles gives a set of positive area times angle measure of nonsingular unit-speed rays with all three properties below.

* Their planar closures have empty interior.
* They are unbounded.
* For every fixed vector $v$, the function $p(t)-tv$ is unbounded for $t\ge0$.

Here $t$ is physical time. These rays do stay in strips. This distinction matters for [the tiling billiards question in Albach et al., Question 1 in that section](https://arxiv.org/abs/2602.12896). The example answers the specific trichotomy in [PC-1603](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1603). It leaves open both the existence of a finite list of general behaviors and the version with geometric strip confinement as the escape alternative, as in [Hubert and Paris-Romaskevich, Definition 6](https://arxiv.org/abs/1804.00181).

## 1. A periodic grid and its fold

Set $r=1/2,\ s=1/4$. For $z=r,s$ let $D_z=1+2z$ and define
$$
 F_z(u)=
 \begin{cases}
 u&0\le u\le 1+z,\\
 2+2z-u&1+z\le u\le D_z,
 \end{cases}
 \qquad F_z(u+D_z)=F_z(u)+1.
$$
Draw vertical lines at the slope changes of $F_r$ and horizontal lines at those of $F_s$. This locally finite rectangular grid has periods $(2,0)$ and $(0,3/2)$. Its successive widths are $3/2,1/2$, and its heights $5/4,1/4$.

Write $X=F_r(x),\ Y=F_s(y)$. Start at
$$
 x_0\in(1/2,1),\qquad y_0\in(1/4,1),\qquad
 \dot p(0)=(1,m)/\sqrt{1+m^2},\qquad 1/2<m<3/4
$$
with irrational $m$. Put $h=y_0-mx_0$. The folded ray stays on $Y=mX+h$. Indeed at a vertical edge the physical $x$ velocity is unchanged while the $y$ velocity reverses, and the slope of $F_r$ changes sign. Thus both folded velocities reverse. Horizontal edges give the same conclusion. The speed in absolute $X$ units is $1/\sqrt{1+m^2}$.

Discard lines through any folded grid vertex. For each slope this removes only countably many lines of starting positions. Grazing is impossible since both velocity magnitudes are positive. The remaining set has positive product measure in one period cell, also in the angular coordinate $\arctan m$.

The closed set $F_s(y)-mF_r(x)=h$ contains the entire closure of the ray. It has empty interior since it cuts each tile interior in at most a line segment. Because $F_z(u)-u/D_z$ is bounded, the same closed set lies in a strip.

## 2. Counting the actual time along the escaping branch

Except at fold endpoints, a value of $F_z$ has three inverse branches on each $(i,i+z)$ for $i\in\mathbb Z$ and one elsewhere. In increasing order of physical position the branches are increasing, decreasing, increasing. Branches 1 and 2 meet at the upper end and 2 and 3 at the lower end. In folded $X$ units the two lists of triple intervals are
$$
 A_i=(i,i+r),\qquad
 B_j=((j-h)/m,(j+s-h)/m),\quad i,j\in\mathbb Z .
$$
Endpoints of different lists are distinct by vertex avoidance. Put $w=s/m$. We have $w<r$ and $r+w<1<1/m$. Hence each interval meets at most one of the other list. The union splits into isolated intervals or isolated overlapping pairs.

In the gaps the lift is unique. Following it in increasing $X$ into a group of folds, we now check that it exits on the right with increasing $X$. Measure the excess of total variation of $X$ over net displacement. An isolated interval of length $l$ gives two reversals and excess $2l$, since the folded coordinate goes back over the interval once.

For a pair write the intervals as $(a,b)$ and $(c,d)$, labeling the first to begin as the first coordinate for this calculation. At each change of branch the folded direction reverses. The sequences of folded turning values from the incoming branch are as follows.

| order | successive turning values | excess |
|---|---|---|
| $a<c<b<d$ | $b,a,d,c$ | $2(b-a)+2(d-c)$ |
| $a<c<d<b$ | $d,c,b,d,c,a,d,c$ | $2(b-a)+6(d-c)$ |

For the first row the branch pairs are $11,21,31,32,33$. For the second they are $11,12,13,23,22,21,31,32,33$. These follow by using the next available endpoint in the direction of travel on the current branches. In each case the final pair exits to the right. Other components, if present, are irrelevant to this lift. Only a $B$ can be contained in an $A$. Such containment therefore adds exactly $4w$ and four extra refractions to the sum for the separate intervals.

Start in the gap at $X=x_0$. Call a positive integer $N$ good if $\{y_0+mN\}>s$, where braces denote fractional part. Then $X=x_0+N$ is also in a gap. Equality to $s$ or $0$ at these auxiliary sections can be discarded for all $N$ at another null cost. Bad indices cannot be consecutive since $s<m<1-s$. There are infinitely many good sections. The preceding lift passes them in succession. Local finiteness of the interval lists and bounded speed give a nonsingular ray for all positive time.

Between the starting and a good ending section there are exactly $N$ complete $A$ intervals and $J_N=\lfloor y_0+mN\rfloor$ complete $B$ intervals. A $B_j$ lies in $A_i$ exactly when
$$
 mi+h<j<mi+h+\delta,\qquad \delta=mr-s=m/2-1/4.
$$
Thus the number of containments is
$$
 C_N=\sum_{i=1}^N {\bf1}_{(1-\delta,1)}(\{mi+h\}).
$$
The arrival time $T_N$, number of refractions $R_N$ and physical abscissa are exactly
$$
 \frac{T_N}{\sqrt{1+m^2}}=(1+2r)N+2wJ_N+4wC_N,\qquad
 R_N=2N+2J_N+4C_N,\qquad x(T_N)=x_0+2N.
$$
The last equality uses the unique inverse at the section. In particular the ray is unbounded.

## 3. A bounded error would force a forbidden rotation eigenvalue

Irrational rotation gives $C_N/N\to\delta$. We recall the short necessity argument for the interval bounded-remainder criterion ([Kesten, discussed by Grepstad and Lev](https://arxiv.org/abs/1404.0165)). Write $Rz=z+m\bmod1$ and $f={\bf1}_{(1-\delta,1)}-\delta$. If $C_N-N\delta$ were bounded by $D$ for all $N$, sums of $f$ on every finite block of this forward orbit would be bounded by $2D$. For each block length the sum is locally constant off finitely many points. By density this bound holds for almost every starting point simultaneously for all lengths.

Consequently $g(z)=\limsup_{n\to\infty}\sum_{k=0}^{n-1}f(R^kz)$ is bounded almost everywhere and $g(Rz)=g(z)-f(z)$ there. Then $e^{2\pi i g}$ is a nonzero rotation eigenfunction with eigenvalue $e^{2\pi i\delta}$. Taking any nonzero Fourier coefficient yields $\delta\in\mathbb Z+m\mathbb Z$. This is impossible since $m$ is irrational and $\delta=m/2-1/4$. The discrepancy is therefore unbounded, even along good indices, as each omitted term changes it by at most one and the omissions are isolated.

The times along good indices satisfy
$$
 T_N=\tau N+4w\sqrt{1+m^2}\,(C_N-N\delta)+O(1),\qquad
 \tau=\sqrt{1+m^2}\,(1+2r+2wm+4w\delta)>0.
$$
If $p(t)-tv$ were bounded, the abscissae at those times would force $v_x=2/\tau$ by division by $N$. Substituting this value forces $T_N-\tau N=O(1)$, contradicting the unbounded discrepancy. This proves the asserted negative answer. $\square$

The same obstruction applies to bounded error relative to a vector times the refraction count. Indeed $R_N$ has the analogous unbounded error with coefficient 4, and a point at a good section is within one tile diameter of the last refraction. This also distinguishes time tracking from geometric confinement when using the convention in [Jay, introduction](https://arxiv.org/abs/2603.25654).
