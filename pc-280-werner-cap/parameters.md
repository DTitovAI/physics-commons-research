# Uniform certificate for the cap and edge bounds

Use [the proof's notation](proof.md). The parameter rectangle is $0\le h\le1/3$, $0.533\le v\le0.623$, $k=1-(v-1/2)/b$. The actual visibility range is inside by monotonicity of $U$. The first margin of (7) equals
$$
 F=W(q)-3s S(q)/\pi-C(1-r)+\eta(k-s).                               \tag{8}
$$

## 1. Analytic boundary strip

For $0<h\le0.01$ choose $\eta=0$, $q=2h^2$, $f=0.8\sqrt h$. There exists a $t\in[0.15,0.31]$ with
$$
 \frac{S(t)-S(q)}{t-q}=\frac{v+h(1-t-q)}r .
$$
Indeed $S(0.15)/0.15<0.493$ and $S(0.31)/0.31>0.668$ by the series below. At the lower endpoint the left side is at most $0.493(0.15)/(0.15-0.0002)<0.50$. At the upper endpoint it is at least $0.668$ since $S$ is convex up to $1/2$. The right side stays between 0.533 and 0.634. This proves the first part of (5).

In (4), $T(1)\ge0$ since $1-t-q>0.689>v$. At $a=a_0$ write
$$
 T(a)=q[a(1-q)-v]+f(t-q)
 \left[a(1-t-q)-v+
 \frac{\sqrt{1-a^2}}{r}\frac{\sin(\pi f)}{\pi f}
 (v+h(1-t-q))\right].
$$
Here $2.99h\le a\le3h$. The product before the last parenthesis is at least
$(1-9h^2)(1-1.06h)\ge1-1.15h$. Thus the bracket is at least
$h[2.99(0.689)+0.988(0.689)-1.15(0.623)]>2h$.
It follows that $T(a_0)\ge-1.246h^2+0.8(0.149)2h^{3/2}>0$.

Use $r\ge0.9999$, $1-r=h^2/(1+r)$ and $S(q)\le(4/3)q^{3/2}$. Then $F/h^2\ge1.066-0.032-1.617/1.9999>0$ and $A\ge0.249$. For the second inequality of (7) it suffices that
$$
 0.9999\pi/2-v/(0.249+b/3)\ge 6(k-0.9999d).
$$
This is affine in $v$ and holds at both endpoints, checked rationally below. At $h=0$ take all four parameters zero. The first margin vanishes and the same slope bound applies.

## 2. Interior certificate

[tree.json](tree.json) is a finite certificate for $h$ from $1/100$ through $1/3$. The two root rectangles split at $1/4$, both over the full $v$ interval. Each internal triple consists of an axis (0 for $h$, 1 for $v$) and the two subtrees for the lower and upper closed halves. Each leaf is four integers giving $(q,t,f,\eta)$ in units of $10^{-7}$. The subdivision and the choices are suggestions. [check.py](check.py) verifies every leaf, using only integer and rational arithmetic. Run it with assertions enabled. The numerical proposal search is unnecessary for replay.

For a box $[H,J]\times[V,W_1]$ write $r_-,r_+$ for bounds on $r$ and $s_-$ for the corresponding lower bound on $s$. Let $k_-,k_+$ be obtained at $W_1,V$. Check (5) first at $V,H,r_+$ for the difference bound (the factor $1-t-q$ is nonnegative). For the fourth-site term use $W_1$ and both endpoints $3H-4H^3,1$, since $a_0$ is nondecreasing. Use the upper bound $k_+(1-H)-r_-\sqrt{1-k_+^2}$ on $D_4$. Let $c_-$ be a lower bound on $A+(b-\eta)/3$. For (7) check
$$
 3c_-s_-+q(V+H(1-q))+\eta k_-\ge C,
$$
and
$$
 (r_-\pi/2-(W_1-Hq)(1-q)/c_-)
 \left(1/2+\frac{6H^2}{\pi(1-2H^2)}\right)\ge3(k_+-s_-).
$$
The second test has positive right side, so the lower bound for the first factor is positive when it passes. The check disallows $\eta>0$ on any rectangle starting below $1/4$.

For $\pi$ use Machin's identity and alternating arctangent bounds. Square roots use integer square roots at scale $10^{14}$. Write $\sqrt{1-y}=1-\sum_{j\ge1}c_j y^j$, where $c_1=1/2$, $c_j/c_{j-1}=(2j-3)/(2j)$. The positive coefficients sum to one by taking $y$ up to one. Hence
$$
 S(q)=4q\sqrt q\left(\frac13-\sum_{j=1}^{24}\frac{c_jq^j}{2j+3}-E\right),
 \qquad 0\le E\le q^{25}/53.
$$
For the sine in (4) use the Taylor series through degree 27 at the lower argument and subtract the argument error by Lipschitz continuity. The omitted alternating tail is nonnegative on this range. The lower bound can also be clipped at zero. [Output](checks.txt) covers 215 closed rectangles and the arithmetic used in Section 1.
