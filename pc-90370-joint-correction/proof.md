# A joint-amplitude correction for two independently driven Rydberg sites

Denis Titov · Independent researcher

For the [PC-90370 model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90370) let $M=\max(|u_1|,|u_2|)$ and $D=(|r_1|-|r_2|)^2$. I obtain the following necessary condition for exact CZ closure with arbitrary laser phases and arbitrary finite duration in the perfect-blockade model.

$$
 \int_0^T M(t)\left(c(t)-D(t)/5\right)\,dt
 \ \ge\ \frac{17768975945886394233851}{7036874417766400000000}
 \ >\ 2.52512. \tag{1}
$$

In particular $C=\int c\,dt>2.52512$. If $C<2.931287735220$, then $\int D\,dt<2.0308386761$. Indeed $0\le D\le |r_1|^2+|r_2|^2\le4c$ and $M\le1$. The yes/no comparison with the global floor remains open. The [ceiling argument](ceiling.md) locates a limitation of this method.

## 1. Dynamics and an endpoint-preserving correction

Set $h_i=-i u_i$. The single states $(g_i,r_i)$ and the joint state $(G,b_1,b_2)$ have unit norm. The ground amplitudes start at one, the excited amplitudes start and finish at zero, and $G(T)=-g_1(T)g_2(T)$. The equations are

$$
 2\dot g_i=-\bar h_i r_i,\quad 2\dot r_i=h_i g_i,\qquad
 2\dot G=-\sum_i\bar h_i b_i,\quad 2\dot b_i=h_i G.
$$

Write $p_i=|r_i|^2$, $d_i=|b_i|^2$, $s=p_1+p_2$, $y=d_1+d_2$, $w=\sqrt{p_1p_2}$ and $c=(s+y)/4$. Thus $D=s-2w$. Use the comparison overlap of [Zhang and Cui, Section 1](https://github.com/DelicateNorman/two-site-rydberg-exposure/blob/c146ce11fb09de385570f21e85a1a1302ea41467/proof.md) and the additional product $W$,

$$
 z=\bar Gg_1g_2+\bar b_1r_1g_2+\bar b_2g_1r_2,\quad
 q=\Re z,\qquad W=G r_1r_2\bar b_1\bar b_2 .
$$

Then $q$ moves from $1$ to $-1$ and $W$ vanishes at both ends. Cauchy–Schwarz gives $q^2\le1-w^2$. In sums below $j=3-i$. Direct differentiation gives

$$
 2\dot z=-r_1r_2\sum_i\bar h_i\bar b_j ,
$$
$$
 2\dot W=r_1r_2\sum_i\bar h_i\bar b_j(1-y-d_i)
       +G\bar b_1\bar b_2\sum_i h_i g_i r_j . \tag{2}
$$

The negative $d_i$ comes from differentiating $G$. The positive $1-y$ comes from the conjugate excited arms. The shared controls in the three equations are essential here.

Take $k=3/20$ and a bounded step function $H$ on $[0,1]$ constructed in Section 3. For $V=\int_0^q H(|v|)\,dv-k\Re W$, I prove $|\dot V|\le M(c-D/5)$. This integrates to (1) because the drop in $V$ is $2\int_0^1 H(v)\,dv$, irrespective of reversals of $q$.

## 2. Pointwise estimate including the imbalance cost

Write $H=H(|q|)$ for this calculation. All values exceed $1.13$. Thus $H+k(1-y-d_i)>0$. The coefficient sum from the first terms of (2) and the overlap derivative is

$$
 \sum_i\sqrt{d_j}\,[H+k(1-y-d_i)]
 =\sqrt{y+2l}\,[H+k(1-y)-kl],\qquad l=\sqrt{d_1d_2}.
$$

It increases up to $l=y/2$, since the derivative has the sign of $H+k(1-2y-3l)\ge H-5k/2$. The other sum uses $\sum_i |g_i r_j|\le\sqrt{2(s-2w^2)}$. Consequently

$$
 2|\dot V|\le M\left[
 w\sqrt{2y}\{H+k(1-3y/2)\}+
 \frac{ky}{2}\sqrt{2(1-y)(s-2w^2)}\right]. \tag{3}
$$

For $w>0$ and $y>0$ put $t=\sqrt y$, $R=s/(2w)\ge1$ and $z_0=1/w$. Subtract half the bracket in (3) from $c$. The difference equals $wt/\sqrt2$ times $F-H$, where

$$
 F=\frac{1}{\sqrt2}\left(\frac{R}{t}+\frac{t z_0}2
 -kt\sqrt{1-t^2}\sqrt{Rz_0-1}\right)+k(3t^2/2-1). \tag{4}
$$

Use constants $1\le Z\le z_0$ and $d\ge k$ satisfying $k(1+d^2)/(2d)\le409/800$. The elementary inequality

$$
 \sqrt{Rz_0-1}\le\frac{(1+d^2)R+z_0-2}{2d}
$$

follows by applying Cauchy–Schwarz to $(1,\sqrt{Rz_0-1})$ and $(1,d)$, followed by AM–GM. After substitution in (4) the coefficient of $z_0$ is nonnegative. In the parentheses the coefficient of $R$ is at least $b/t$, with

$$
 b=1-(409/800)(77/200),\qquad
 t^2\sqrt{1-t^2}\le 2/\sqrt{27}<77/200 .
$$

Set $A=(Z-1+d^2)/(2d)$ and $a=70710678/10^8<1/\sqrt2$. The parentheses after substitution at $R=1,z_0=Z$ are positive. In fact $Z/2- k A\sqrt{1-t^2}$ is nondecreasing in $Z$ and at $Z=1$ it is at least $(1-kd)/2$. Here $kd\le 3(13/2)/20<1$ by the explicit choice below. We have proved

$$
 F\ge f_{Z,d}(t)+ab(R-1)/t,\quad
 f_{Z,d}(t)=a\left(\frac1t+\frac{Zt}{2}-kA t\sqrt{1-t^2}\right)+k(3t^2/2-1).
$$

If $H\le f_{Z,d}$ on $(0,1]$, the reserved term gives
$wt(F-H)/\sqrt2\ge a\sqrt2\,b D/4\ge D/5$.
This proves the desired estimate. The bracket inequality extends continuously to $w=0$ or $y=0$ at fixed $H,Z,d$ by taking positive populations with $w\le1/Z$. The upper endpoint $Z$ is always finite. The primitive of the step function is Lipschitz. At its finitely many corners $\dot q=0$ almost everywhere on the corresponding level sets, so (3) suffices there as well.

## 3. Exact one-dimensional certificate

Use [check.py](check.py), with only rational operations and integer square roots. Take $N=4096$ and partition $[0,1]$ by $q_i=1-(1-i/N)^4$. On the cell starting at $q_i$ choose

$$
 Z=\min(101,\lfloor(1-q_i^2)^{-1/2}\rfloor_9),\quad
 d=\min(13/2,\max(k,\lfloor\sqrt{Z-1}\rfloor_9)).
$$

Subscript 9 means downward rounding to nine decimal places. The overlap constraint ensures $Z\le z_0$ throughout the cell. The code checks the bounds on $d$. Values at 1 use the last cell.

The function $f_{Z,d}$ is convex. In particular the second derivative of $-t\sqrt{1-t^2}$ is $t(3-2t^2)/(1-t^2)^{3/2}$. At any rational point $t_*=2v/(1+v^2)$ with $0<v<1$ both $t_*$ and $\sqrt{1-t_*^2}=(1-v^2)/(1+v^2)$ are rational. The minimum of the tangent line over $[0,1]$ is the smaller endpoint value. Round that number down to eight decimal places for $H$. Bisection on $v$ merely selects a good tangent. Its accuracy is immaterial to validity.

The [output](checks.txt) records the minimum slope and the exact sum $2\sum_i H_i(q_{i+1}-q_i)$. The final line with 4096 cells proves (1). Coarser partitions are reproducibility checks.
