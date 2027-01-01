# Excluding multiple braking intervals in the optimal upright pendulum drive

Denis Titov (DTitovAI), with OpenAI Codex. PC-91422.

## 1. Claim and inputs

**Theorem.** For every strictly feasible $(P,A)$ the minimum in [PC-91422](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91422) is unique up to time translation. The velocity is odd about the maximum of its positive periodic zero mode. Each half-period from that maximum consists of three nonempty intervals with $u'=-A$, $u'=A$, and $u=cxx'$ respectively, with $x$ the mode of maximum one, $c>0$, $cx^2<1$ and $0<u'<A$ on the last open interval. This is a computer-assisted proof. The finite inequalities in §§4 and 7 are certified by the accompanying check.py.

Here $u$ is mean zero, Lipschitz and periodic, $|u'|\le A$ a.e., the lowest periodic eigenvalue of $-\partial_t^2+1+u'$ is zero and $J=\int_0^P u^2$ is minimized. Strict feasibility means that a negative lowest eigenvalue is attainable under the velocity restrictions.

We build on the following fixed proofs.

* [Zhang and Cui, #14083](https://github.com/DelicateNorman/pendulum-acceleration-threshold/blob/62c7094b4106d57f34010008e21d032f66e17e6e/proof.md) give the variational framework and the result at large acceleration for fixed period. A minimizer exists, and any trial with nonpositive eigenvalue bounds its cost from above by scaling toward zero.
* [Xie, #15302](https://github.com/zqxie77/physics-commons/blob/0872291187b2cbcd11d75574accb3410dde6b58e/solutions/zqxie77/PC-91422/submission/proof.md), §§1–3, gives the threshold, triangular comparison and switching multiplier.
* [gitchw, #16029](https://github.com/gitchw/physics-commons-contributions/blob/b55ea79ff169249d2bb411ac5f2451897b501477/pc91422/proof.md), §§3–6, proves finite switching, symmetry given just one negative block and uniqueness of the matched branch. We use those results, including the outward coordinates and height ordering of §5.
* [Titov, #16743](https://github.com/DTitovAI/physics-commons-research/blob/0c983fd5bfabbc76fec9fd39abd92f997ffa5724/pc-91422/proof.md), §§2–3, gives the branch cost derivative and a comparison across periods. That proof handled all periods for sufficiently large $A$, with no effective uniform onset of that regime.

The new step is to rule out two or more negative blocks throughout the remaining range. First we bound the width of **every** peak and show that at least two have a long side. This suffices at small and moderate acceleration. At large acceleration we extend the cross-period comparison to a smaller oscillation threshold, then use a speed envelope in log height below that threshold.

Write
$$
 k=\sqrt{A-1},\quad h=\sqrt{A+1},\quad \delta=k/h,\quad
 \beta=A/(A+1),\qquad D(w)=\delta^{-1}\arctan(\tanh w/\delta).
$$
Strict feasibility is $A>1$, $P>4w_c/h$, where $w_c$ is the unique positive fixed point of $D$. In particular $w-D(w)\ge0$ for $w>0$ iff $w\ge w_c$. Define the speeds
$$
 T=\frac A k\arctan(1/k),\qquad c_0=Aw_c/h,\qquad M=\frac A k\arctan(h/k).
$$
Throughout, a negative block is a maximal interval with $u'=-A$ a.e., merging across isolated contacts. By the cited results, on a minimizer there are finitely many pieces. For the positive zero mode $z$ at the multiplier scale, $v=z'$, there is a periodic $S$ with
$$
 S'=u-zv,\qquad S u'=A|S|,\qquad
 v^2-z^2-u^2+2A|S|=-B.                                      \tag{1}
$$
The invariant follows by differentiation. Apart from saturation there are free arcs with $S=0$, $u=zv$, $0<u'<A$, $z^2<1$ and $h^2z^2+v^2\le A$ up to the endpoints. At least one negative block is necessary. If it is the only one, #16029 already gives the theorem.

## 2. A compulsory width for each peak

We first prove $B\le1$. Set $p=v/z$ and $q=p-u$. Both have zero mean, and $q'=1-p^2$. If $B>1$, then $|p|<1$ wherever $|u|<\sqrt B$ by (1), so $q$ strictly increases there. At either boundary speed $|p|\le1$, hence $q$ has sign opposite to $u$. The two boundary speeds cannot both occur. On a crossing from the lower to the upper, $q$ would have to go from positive to negative while increasing. At least one must occur by periodicity and mean zero. Reversing time and negating $u,v$ if needed, suppose only the upper occurs. All excursions below it end at negative $q$, hence have $q<0$. On $u\ge\sqrt B$ a zero of $q$ would have $q'<0$, precluding any upward crossing. This contradicts zero mean.

On a negative block $S\le0$ has zero ends and is negative somewhere (the cosine arc cannot have $S''$ identically zero). Thus somewhere
$$
 S''=k^2z^2-v^2-A>0.
$$
Consequently $k^2z^2+v^2>A$ throughout that block by conservation, excluding a direct free junction, and $z>1$ somewhere. There is a unique interior maximum $Z$. Indeed $v$ decreases strictly. If $v\le0$ throughout, the entry has $z>1$ and
$$
 z^2v^2-u^2=(z^2-1)(1+v^2)+1-B>0
$$
by (1) at the switch. This forces $S'>0$ there, impossible. Reverse time for the other end. In particular $Z^2>A/k^2$. Between consecutive peaks the intervening positive and free pieces form a strictly convex gap in $z$ between the two negative blocks, with a unique trough. There is at most one free piece in that gap, by the exclusion of a positive saturation between free pieces in #16029 §5.

Orient a negative block so the longer duration comes first, and measure time distance to the peak in units $1/A$. Call the two lengths $x\ge y>0$ in these units, and the oriented peak velocity $U$. The entry and exit velocities are $X=x+U$ and $-Y=U-y$. At distance $s$ put
$$
 f(s)=A\sin^2(ks/A)-1,\qquad F(s)^2=B+Z^2 f(s).
$$
By (1), $u^2\ge F(s)^2$ with equality at switches, where the squared expression is meant algebraically. Comparing the two sides at $s=y$ gives $(U+y)^2\ge(U-y)^2$, hence $U\ge0$. On $[y,x]$ the nonnegative square root $F$ exists and is concave. Indeed $kx/A<\pi/2$ and it is the increasing concave function $\sqrt{t^2-(Z^2-B)}$ of $t=\sqrt A Z\sin(ks/A)$. Hence at $a=(x+y)/2$,
$$
 F(a)\ge(X+Y)/2=a.
$$
If $f(a)\le0$ we get $F(a)^2\le 1+(A/k^2)f(a)\le1-A/k^2+a^2<a^2$. Therefore $x+y>2T$.

Writing sums over negative blocks, periodicity of $u$ and $u^3$, and $u'\le A$ off the blocks, give
$$
 P\ge \frac2A\sum (x+y),\qquad
 J\ge \frac{2}{3A}\sum (X^3+Y^3),\qquad
 J\le \frac{4M^3}{3A}.                                      \tag{2}
$$
Here $X^3+Y^3$ is invariant under reversal. For the upper bound use the symmetric triangle for $P\le4M/A$ (negative eigenvalue by the strict threshold). For larger periods use its core of period $4M/A$ and insert the extra time at zero speed on the positive-slope side. On the central interval $|t|\le M/A$ test with $\cos(kt)$, continued continuously on the complement by a multiple of $\cosh(h(t-P/2))$. The exterior potential is at most $h^2$. Integration by parts gives a negative form since $k\tan(kM/A)=h>h\tanh(h(P/2-M/A))$. Both trials have zero mean.

For $1<A\le17/10$, $2T^3>M^3$. Indeed in terms of $b=\arcsin(1/\sqrt A)$ the ratio $T/M$ is $b/(\pi/4+\arcsin(\sin^2 b)/2)$, increasing in $b$ since the denominator is at least $b$ and its derivative is less than one. The endpoint inequality is checked in the certificate. As $X+Y>2T$, the sum of their cubes exceeds $2T^3$ even for signed $Y$. Two blocks contradict (2).

## 3. Two distinct long sides

Suppose there are at least two negative blocks. Choose a smallest mode peak $Z_i$ and approach it from a neighboring trough so that the oriented velocity at the peak is nonnegative. Call the other peak facing that trough $Z_j\ge Z_i$. We show that **both** blocks have $x\ge c_0$ in the longer-side notation of §2.

On either approach the switch to negative acceleration has $v/z=h\tanh w$, $w>0$, the remaining time is $D(w)/h$ and the peak is $Z=B_0 G(w)$ where
$$
 G(w)^2=\cosh^2w+\delta^{-2}\sinh^2w .
$$
Here $B_0$ is the scale of the incoming hyperbolic cosine. The bound $|v|<hz$ follows by Riccati comparison starting at a mode extremum, in either direction.

If there is only positive saturation in the gap, the trough is its hyperbolic center. The scales agree so $w_i\le w_j$. In the orientation towards $i$ write $u=U_0+At$ from this center. Compare (1) at $t=\pm w_i/h$. The squared velocity is at least as large on the $j$ side, since $S=0$ on the $i$ side and $z^2,v^2$ agree. Thus $U_0\le0$. At peak $i$ we have
$$
 0\le U_0+(A/h)(w_i-D(w_i)),
$$
so $w_j\ge w_i\ge w_c$, which suffices by monotonicity of $D$.

If a free interval intervenes, both sides are ordinary in the terminology of #16029, by §2. Take separate outward orientations. Write $z=B_0\cosh(a+ht)$ from each free endpoint of height $e$ to the next switch, $w>a$. The switching moment $\int S'=0$ gives
$$
 N=2\int_0^1(1-t)\cosh(2a+2t(w-a))\,dt,\quad
 B_0^2=\beta/N,\quad e=B_0\cosh a,\quad
 s=\sinh(2a)/(2N),\qquad N\ge\cosh(2a).
$$
The outward peak velocity is $(A/h)(w-a+s-D(w))$. At fixed $Z$ the endpoint height decreases with $a\ge0$, and for negative $a$ exceeds the height for $a=0$ at the same $Z$, by #16029 §5. At fixed $a\ge0$ the height decreases with increasing $Z$, since both $Z$ and $N$ increase in $w$ and $Z$ tends to infinity. One may decrease a nonnegative $a$ to zero at fixed $Z$ by the same lemma.

If $a_i<0$, convexity on the free arc gives $a_j>0$, $e_j>e_i$. Yet
$e_j\le e(0,Z_j)\le e(0,Z_i)<e_i$. Hence $a_i\ge0$ and $s_i\le a_i$, so $w_i\ge w_c$. Also $e_j\le e_i$. Indeed if $e_j>e_i$ then $a_j>0$ and the free minimum lies on the free closure. There $B$ is the squared minimum, and $v^2=(z^2-B)/(1-z^2)$. Thus $|v|/z$ increases with height, giving $a_j>a_i$. But $e(a_i,Z_j)\le e_i$, contradicting height ordering. Along the free interval $z^2-v^2/h^2$ is an increasing function of height, even if the minimum is external. It is single valued by (1), with derivative in $z^2$ equal to $1-z''/(h^2z)>0$ in the interior, extended at a turning point. Therefore $B_{0,j}\le B_{0,i}$ and $w_j\ge w_i$. This proves the assertion.

## 4. Moderate caps

Let $17/10\le A\le18/5$. We show that each long block from §3 costs $X^3+Y^3>M^3$, contradicting (2). The interval certificate below verifies
$$
 1<T<c_0<M<2T,\qquad 2c_0^3>M^3.
$$
If $X\ge M$, use $Y>2T-X$ and monotonicity of $X^3+(2T-X)^3$ for $X\ge T$. Otherwise $c_0\le X<M$ and $Y>0$. Suppose
$$
 Y\le Y_*=(M^3-X^3)^{1/3},\qquad t=Y_*+X-c_0 .
$$
Then $t<c_0$ by convexity of cubes. The distance $s_*=Y_*+U$ lies between $y$ and $x$, since $s_*\le t<c_0\le x$. By concavity $F(s_*)\ge s_*-U=Y_*$, using the line $s-U$ at both ends. As $f(x)>0$, $B\le1$, $X>1$ and $f(s_*)/f(x)\le1$,
$$
 Y_*^2\le B+(X^2-B)\frac{f(s_*)}{f(x)}
 \le 1+(X^2-1)\max\left\{\frac{f(t)}{f(c_0)},\frac{f(t)}{f(M)}\right\}.       \tag{3}
$$
The routine finite covers the rectangle in $A$ and $q=(M-X)/(M-c_0)\in[0,1]$. It verifies that either $Y_*<2T-X$ or the last bound in (3) is strictly below $Y_*^2$. It brackets $w_c$ at the two endpoint values of $\delta$ by the opposite signs of $\delta\tan(\delta w)-\tanh w$ before the first pole. The root decreases with $\delta$ by monotonicity in that variable. The cube is evaluated as $q(M-c_0)(M^2+MX+X^2)$ and the root can be enclosed from zero. Using an upper endpoint for $t$ below $c_0$ is valid since $t\ge0$ and $f$ is increasing on $[0,M]$.

## 5. Comparing with another period

Now $A\ge18/5$. On the matched one-block branch, take $a>0$ and solve $w-a+s=D(w)$, with $N,B_0,e,s,Z$ as in §3. Define
$$
 r=h\tanh a\sqrt{1-e^2},\qquad b=e\sqrt{1-r^2},\qquad
 Q=2\left[\frac{D(w)+w-a}{h}+\int_0^{\operatorname{artanh} r}\sqrt{1-b^2\cosh^2 t}\,dt\right].
$$
By #16029 §6, the solution $w>a$ is unique, smooth and increasing, and on the branch up to $r=1$ the period $Q$ increases from $Q_c=4w_c/h$ to infinity, while the trough $b$ decreases to zero. At $a=0$ use $w=w_c$. Write $L(a)=\log(Z/b)$ and $L_c=L(0)$. Then $L$ is continuous and tends to infinity. The cost $C(Q)$ of the branch has derivative $b^2$ by #16743 §2, hence is strictly concave. This does not presume optimality.

Let $V(z)$, $U(z)$ be the rising mode speed and pivot velocity on this branch. We will use a test parameter $a_0>0$ from §7 with $r<1$, and $L_0=L(a_0)>L_c$. We first show that $R=U/V$ has $0\le R<1$ on every branch with $a\ge a_0$, using continuous values at the turning points. On the free part $R=z<1$. On the positive saturation,
$$
 R=\sqrt{\beta N}\frac{\sigma-w+D(w)}{\sinh\sigma},\qquad a\le\sigma\le w .
$$
At $w$ this is at most $\sqrt\beta$ since
$ND^2=\sinh^2w-\sinh^2a+\sinh^2(2a)/(4N)\le\sinh^2w$.
On the negative saturation the ratio is proportional to $\theta/\sin(k\theta)$ in remaining time, so is bounded by that switch value.

If $D(w)\le\tanh w$, the positive-saturation ratio is increasing, and this case persists as $w$ grows because $D/\tanh w$ decreases. Otherwise let $x-\tanh x=w-D(w)$, $0<x<w$. Maximizing over $\sigma$ yields the bound
$$
 R\le \frac{\sqrt\beta\sinh w}{D(w)\cosh x}.
$$
This upper bound is nonincreasing until $x=w$. Its log derivative is $\coth w-D'/D-(1-D')/\tanh x\le0$ since
$$
 D'=\frac{\operatorname{sech}^2w}{\delta^2+\tanh^2w}
 \le \frac{D(\tanh w-\tanh x)}{\tanh w\,(w-x)},\qquad D-\tanh x=w-x.
$$
Here we used $\arctan t\ge t/(1+t^2)$ and concavity of $\tanh$ on the positive axis. The certificate verifies the strict upper bound one at $a_0$ using a lower bound on $x$.

If the minimizer's log oscillation $\ell=\log(\max z/\min z)$ is at least $L_0$, choose $a\ge a_0$ with $L(a)=\ell$. Rescale the minimizer's mode to $g$ with range $[b,Z]$. Recall the comparison of #16743 §3. On the auxiliary rising half set $\Psi(z)=z^2+2S$ using its switching function. Then $\Psi'=2R$ and with $K=1-R^2>0$, (1) gives
$$
 z^2-A|z^2-\Psi(z)|=b^2+K V^2.
$$
Adding the zero quadratic form of $g$, integrating $u'\Psi(g)$ by parts and completing the square gives
$$
\begin{aligned}
 J&=\int_0^P[(u-R(g)g')^2+K(g)g'^2+g^2+u'(g^2-\Psi(g))]dt\\
 &\ge Pb^2+2\int_0^P K(g)V(g)|g'|dt\\
 &\ge Pb^2+4\int_b^Z K(z)V(z)dz=C(Q)+(P-Q)b^2\ge C(P).
\end{aligned}
$$
Use the two passages between extreme values, equality for the auxiliary branch, and concavity, respectively. A minimizer must have equality since the branch at $P$ is admissible. This forces $Q=P$, just one monotone passage each way, $|g'|=V(g)$ and $u=R(g)g'$. Each passage takes $Q/2$ by separation, so no wait remains. This proves the result for $\ell\ge L_0$.

## 6. A lower bound for small log oscillation

Suppose $\ell<L_0$ and there are at least two blocks. Then $P>8T/A$ by (2). Set $F=\log(z/\min z)$ so $F'=p$. Since $q'=1-p^2$,
$$
 \int p^2=P,\qquad J=\int(p-q)^2\ge P-2\int F(p^2-1).           \tag{4}
$$
Partition the circle into the monotone arms from §2. Orient each from trough to peak, using the absolute speed. Write $F=f_0+t$, $0\le t\le d$ on an arm. The bounds $-k^2 z\le z''\le h^2 z$ integrated from the two ends give
$$
 |p|\le V_d(t)=\min\{h\sqrt{1-\exp(-2t)},\ k\sqrt{\exp(2(d-t))-1}\}.
$$
Write $m=\max V_d^2$. For $0\le s<h^2$ let
$$
 l(s)=-\tfrac12\log(1-s/h^2),\qquad j(s)=\tfrac12\log(1+s/k^2).
$$
Then $l(m)+j(m)=d$, and $m$ increases with $d$. The certificate checks $m(L_0)<10/3$.

We need a signed estimate
$$
 \int_0^d(t-d/2)(V_d-1/V_d)\,dt\le0.                          \tag{5}
$$
Indeed, the superlevel at speed $p_0$ is the interval from $l(p_0^2)$ to $d-j(p_0^2)$. Subtract the constant value of $v-1/v$ at $v=\sqrt m$ and integrate its derivative in layers. Twice the left side is
$$
 \int_0^{\sqrt m}(1+1/p_0^2)(d-l-j)(l-j)\,dp_0,
 \quad l=l(p_0^2),\quad j=j(p_0^2).
$$
The interchange is absolutely integrable using sublevel sets, whose length is $O(p_0^2)$ near zero. Here
$$
 l-j=-\tfrac12\log(1+s(2-s)/(A^2-1)),\qquad
 d-l-j=\int_s^m\frac{A\,dx}{A^2-(x-1)^2},\qquad s=p_0^2.
$$
If $m\le2$ the sign follows immediately. For $2<m\le10/3$, divide the integrand by $m/(2A^3)$. On $s\le2$ it is at most $-(1+s)(2-s)(1-s/2)$ by $\log(1+z)\ge z/(1+z)$. On $s\ge2$ it is at most $3(1+s)(s-2)(1-3s/10)$ using the same logarithm inequality and $[1-(7/(3A))^2]^{-2}<3$. The first polynomial integrated in $p_0$ from zero to $\sqrt2$ gives less than $-1.9$, the second from $\sqrt2$ to $\sqrt{10/3}$ less than $0.41$, by direct integration. This proves (5).

Define
$$
 t_+=h^{-1}\operatorname{artanh}(\sqrt m/h),\quad
 t_-=k^{-1}\arctan(\sqrt m/k),\quad
 \tau=t_++t_-,\qquad M_d=A(t_+-t_-).
$$
Then $\int dt/V_d=\tau$ and $\int(V_d-1/V_d)dt=M_d$ over $[0,d]$, by integration on the two pieces (equivalently integrate the Riccati equation for the two saturated arcs). The actual arm time is at least $\tau$. Since $v-1/v$ increases and $F\ge0$, changing variable to height and using (5) bounds the arm contribution to $\int F(p^2-1)$ by $(f_0+d/2)M_d$.

The ratio $q_d=M_d/\tau$ increases in $d$ since the ratio of the derivatives of $t_+,t_-$ in $\sqrt m$ is $(k^2+m)/(h^2-m)$, strictly increasing. At $L_c$ the two times agree by critical matching. Thus any positive contribution requires $d>L_c$, so $f_0+d/2\le L_0-L_c/2$. Equation (4) gives
$$
 J/P\ge 1-(2L_0-L_c)\max(q_{L_0},0).                           \tag{6}
$$
A tangent at either $a=0$ or $a=a_0$ gives
$$
 J/P\le C(P)/P\le b^2+\frac{\max(C(Q)-b^2Q,0)}{8T/A}.           \tag{7}
$$
The right side of (6) strictly exceeds the last bound in (7) for the choices verified below. This excludes multiple blocks and finishes the analytic argument.

## 7. Specification and verification of the interval part

Run `python3 check.py` with python-flint 0.9.0. It has no input files. The test finite is specified in §4. For large, cover $\epsilon=1/A\in[0,5/18]$, using closed intervals, with $u_*=\sqrt\epsilon$, $H=\sqrt{1+\epsilon}$, $K=\sqrt{1-\epsilon}$, $d=K^2/H^2$. Here $d$ is the squared frequency ratio. Write
$$
 a_0=u_*Y,\quad w=u_* W,\quad D(w)=u_* D_*,\quad N=1+\epsilon N_1,
 \quad G=(a_0-s)/u_*^3,\quad D_*=W-\epsilon G.
$$
We can use any passing choice on each interval. The code takes $Y=61\epsilon^{3/2}/50$ if the left endpoint exceeds $1/13$, and $Y=1/25$ otherwise. Use $Y=0$ separately to bracket $W_c=w_c/u_*$. Singular formulas at zero below are evaluated after cancellation, always for the continuous limit.

For $C(t)=\cosh\sqrt t$, $S(t)=\sinh(\sqrt t)/\sqrt t$, denote the quotients $(C-1)/t,(S-1)/t$ by $C_1,S_1$. Use $V(t)=(1-\tanh(\sqrt t)/\sqrt t)/t$ and $T_+(t)=(\tan(\sqrt t)/\sqrt t-1)/t$. With $b_*=W-Y$,
$$
\begin{aligned}
 N_1={}&4Y^2 C_1(4\epsilon Y^2)S(\epsilon b_*^2)^2
 + b_*^2 S_1(\epsilon b_*^2)(S(\epsilon b_*^2)+1)\\
 &+8Y b_* S(4\epsilon Y^2)S_1(4\epsilon b_*^2),\\
 G={}&Y(N_1-4Y^2 S_1(4\epsilon Y^2))/(1+\epsilon N_1).
\end{aligned}
$$
These follow by expanding $N=[\sinh^2 w-\sinh^2 a_0-(w-a_0)\sinh(2a_0)]/(w-a_0)^2$. Bracket the unique match by opposite strict signs of
$$
 -2W/(1+\epsilon)-dG+d^2D_*^3T_+(\epsilon d D_*^2)+W^3V(\epsilon W^2),
$$
which is $(\delta\tan(\delta u_*D_*)-\tanh w)/u_*^3$. Endpoint tests enforce positive angles below the pole and $W>Y$. Opposite signs also bracket a root directly by comparing $u_*D_*$ with $D(w)$.

For §5 choose $X>0$ with $X^3 V(\epsilon X^2)<G$, so $u_*X<x$. The function $V$ decreases, as seen by writing $x-\tanh x=\int_0^x\tanh^2 v\,dv$ and using decreasing $\tanh v/v$. Thus the left endpoint in $\epsilon$ suffices for this inequality. Check
$$
 W\left(HX^2 C_1(\epsilon X^2)+1/(1+H)-W^2 S_1(\epsilon W^2)\right)
 -GH C(\epsilon X^2)>0 .
$$
This is $(H D_*\cosh(u_* X)-W S(\epsilon W^2))/\epsilon>0$, giving exactly the needed strict bound.

For the remaining tests write $E=e^2$, $E_1=(1-E)/\epsilon$, $R_1=r^2/\epsilon$. With $S_Y=S(\epsilon Y^2)$ and similarly for $C_Y,S_W$,
$$
 E_1=\frac{1+(1+\epsilon)N_1-Y^2 S_Y^2}{(1+\epsilon)(1+\epsilon N_1)},\qquad
 R_1=(1+\epsilon)Y^2(S_Y/C_Y)^2 E_1.
$$
Check $0<E<1$, $r^2<1$ for positive $\epsilon$ by positivity of $E,E_1$ and $\epsilon R_1<1$. Compute
$$
 z_* = \frac{(1+1/d)W^2 S_W^2-Y^2S_Y^2+C_Y^2R_1}{C_Y^2(1-\epsilon R_1)}
 =\frac{\exp(2L_0)-1}{\epsilon},\quad
 m=\frac{(1-\epsilon^2)z_*}{2+(1-\epsilon)\epsilon z_*}.
$$
Use $Y=0$ for the corresponding $L_c$. Variables L,Lc in the code are $L_0/\epsilon,L_c/\epsilon$. For the ratio $q_{L_0}$ the times $t_+,t_-$ are proportional to
$(1-\epsilon)\operatorname{artanh}(x_+)/x_+$ and $(1+\epsilon)\arctan(x_-)/x_-$ respectively, $x_\pm^2=\epsilon m/(1\pm\epsilon)$. Remove a factor $\epsilon$ from their difference, using the two divided remainders atrem, to include the factor $A$ in $q_{L_0}$.

Compare (6) and (7) after subtracting one and dividing by $\epsilon$. For the onset tangent use $Q_c=4\epsilon W_c/H$, $b_c^2=1/(H^2 S(\epsilon W_c^2)^2)$ and
$$
 C(Q_c)/Q_c=\frac{W_c^2}{3H^2}
 =\frac{2}{3((1-\epsilon)^2 T_+(\epsilon dW_c^2)+(1+\epsilon)^2 V(\epsilon W_c^2))}
$$
by the onset root equation. The last two divided remainders in values give the difference from one without cancellation.

When the left endpoint exceeds $19/100$, take the tangent at $a_0$ instead. With $F=\operatorname{artanh}(r)/r$, $s_*=Y-\epsilon G$, use
$$
 \frac Q\epsilon\ge 2\left(\frac{D_*+W-Y}{H}+F\sqrt{R_1 E_1}\right),\qquad
 \frac{C(Q)}\epsilon\le 2\left(\frac{2D_*^3-s_*^3}{3H^3}
 +\frac{F E^2R_1^{3/2}}{3\sqrt{E_1}}\right).
$$
The saturated terms are exact by integrating linear velocities. On the free part $z=b\cosh t$, physical time element $\sqrt{1-z^2}\,dt$, $0\le t\le t_0=\operatorname{artanh}r$. Bound $z\le e$, $b\sinh t\le er\,t/t_0$ by convexity, and integrate $z^2 b^2\sinh^2 t/\sqrt{1-z^2}$.

**Rounding and coverage.** All accepting tests are interval inequalities using Arb at 128 bits. Floating point in proposal affects only candidate endpoints. A failed acceptance test triggers subdivision or terminates with an exception. Reported pairs are counts of accepted leaves (inner rectangles for finite) and maximum outer bisection depths. Endpoint hulls in limits use monotonicity, from the integral representations of the inverse trigonometric ratios or their series. The two atrem functions equal integrals of $t^2/(1\mp s t^2)$ over $[0,1]$, so below $10^{-10}$ the given radius suffices. In values the series branch uses powers of signed argument $t$ (negative for the circular functions). The three coefficient sequences for $C_1,S_1$ and $[C/3-(C-S)/t]/t$ have absolute values bounded by $1/(2j+2)!$ at index $j$. Thus the 16-term tails for $|t|<3$ are bounded by $2\cdot3^{16}/34!<2^{-72}$. The third series divided by $C$ evaluates $(1/3-V)/t$ and its circular counterpart. The tests cover the entire parameter interval, including the limit at infinite acceleration. The proof asserts no result at the excluded threshold of strict feasibility.
