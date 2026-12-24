# A modulus and argument comparison for generalized theta graphs

**Theorem.** Fix an integer $k\ge9$. Among graphs made of $k$ internally disjoint paths of positive integer lengths between two vertices, the maximum of $|q-1|$ over chromatic roots occurs precisely when all lengths are two. For that graph precisely one conjugate pair attains the maximum. This proves the remaining range of [PC-8516](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8516).

## 1. The equation

It suffices to consider $|q-1|>1$. Set $z=1/(q-1)=r e^{i\theta}$, taking $0\le\theta\le\pi$ by conjugation. For a path of length $s$ the two counts of internal colourings for fixed equal and fixed different terminal colours are respectively
$$
 A_s=\frac{(q-1)^s+(q-1)(-1)^s}{q},\qquad
 B_s=\frac{(q-1)^s-(-1)^s}{q}.
$$
These are entries of the $s$th power of the all-ones matrix minus the identity, first for integer $q$ and then by polynomial continuation. The chromatic polynomial is $q(\prod A_s+(q-1)\prod B_s)$, with products over the paths. None of the $B_s$ vanish here. A path of length one gives no root here since $A_1=0$. For $s\ge2$ use analytic logarithms based at zero:
$$
 F_s(z)=\log(1-(-z)^{s-1})-\log(1-(-z)^s),\qquad F_2=-\log(1-z)=u+iv .
$$
The root equation is $z\exp(\sum_s F_s)=-1$. Consequently
$$
 \sum_s\Re F_s=\log(1/r),\qquad
 \theta+\sum_s\Im F_s\in(2\mathbb Z+1)\pi. \tag{1}
$$
In particular every odd multiple must be considered.

## 2. A common sector

Put $R=3/10$, $c=11/20$, $T=\arccos c$, $b=\sin T$. Let $0<r\le R$. We use
$$
 u(r,\theta)=-\tfrac12\log(1-2r\cos\theta+r^2),\quad
 v_r=\frac{\sin\theta}{1-2r\cos\theta+r^2},\quad
 v_\theta=r u_r=\frac{r(\cos\theta-r)}{1-2r\cos\theta+r^2}.
$$
On $[0,T]$, $u$ increases strictly in $r$, $v$ increases strictly in $\theta$, and $v\ge r\sin\theta$. On $[0,\pi]$, $u$ decreases strictly in $\theta$.

For every $s\ge3$ two estimates suffice:
$$
 |F_s|\le\frac{r^2}{1-r^2}+\frac{r^3}{1-r^3}
 <\frac{71}{50}r^2 < u(r,T), \tag{2}
$$
$$
 |\Im F_s|\le r\sin\theta
 \left(\frac{2r}{1-r^2}+\frac{3r^2}{1-r^3}\right)\le r\sin\theta. \tag{3}
$$
For (2), use the log series. With $x=2cr-r^2\ge4r/5$, we have $u(r,T)\ge x/2+x^2/4\ge 2r/5+4r^2/25$. This exceeds $71r^2/50$ up to $R$. For (3), each log with exponent $j$ contributes at most $j r^j\sin\theta/(1-r^j)$ by $|\sin(m\theta)|\le m\sin\theta$. This bound decreases with $j\ge2$ because $r(j+1)/j<1$. Both rational coefficient bounds follow by putting $r=R$.

## 3. Locate a root with all paths of length two

For $0\le\theta\le T$ define $r(\theta)$ by
$$
 k u(r(\theta),\theta)=\log(1/r(\theta)).
$$
It exists uniquely in $(0,R)$. Indeed $(1-2Rc+R^2)^9=(19/25)^9<R^2$, and at zero the right hand side diverges. The solution is continuous and strictly increasing in $\theta$. Hence $g(\theta)=\theta+k v(r(\theta),\theta)$ increases strictly from zero.

We show $g(T)>\pi$. Write $a=r(T)$. Since $2c^2<1$, differentiation gives $u_r(r,T)\le c$. Thus $\log(1/a)\le cka$ and $ka>19/8$ (otherwise $\log(1/a)\ge\log(72/19)>209/160=c\cdot19/8$). Also
$$
 v(a,T)\ge b a(1+ca-a^2/3),
$$
by integrating $v_r\ge b(1+2cr-r^2)$. If $a\le1/5$, then $ka\ge\log(5)/c$. If $a>1/5$, the parenthesis is at least $1+c/5-1/75$. In both cases $T+k v(a,T)>\pi$, since
$$
 T>49/50,\quad b>167/200,\quad
 \frac{49}{50}+\frac{167}{200}
 \min\left\{\frac{8}{5c},\frac{19}{8}(1+c/5-1/75)\right\}>22/7>\pi.
$$
For completeness the lower bounds $\log(72/19)>209/160$ and $\log5>8/5$ follow by the first six terms of $2\sum_{j\ge0}t^{2j+1}/(2j+1)$ at $t=(x-1)/(x+1)$ for $\log x$. The cosine series through degree six at $49/50$ gives a lower bound greater than $c$. The bound on $b$ follows by squaring. The positive integral of $x^4(1-x)^4/(1+x^2)$ from 0 to 1 equals $22/7-\pi$.

Let $\theta_*$ be the unique point with $g(\theta_*)=\pi$, and $r_*=r(\theta_*)$. Then $z_*=r_*e^{i\theta_*}$ solves $z/(1-z)^k=-1$, giving the required attainable radius $1/r_*$.

## 4. Exclude every competitor

Suppose a root has $r\le r_*$. If $0\le\theta<\theta_*$, (3) gives
$$
 |\theta+\textstyle\sum_s\Im F_s|\le\theta+k v(r,\theta)<\pi ,
$$
contradicting (1). If $\theta\ge\theta_*$, every term has real part at most $u(r_*,\theta_*)$. For a length-two term first decrease the angle to $\theta_*$ and then increase $r$ to $r_*$. For a longer term use (2) at $T$, giving strict inequality. Thus
$$
 \log(1/r)\le k u(r_*,\theta_*)=\log(1/r_*)\le\log(1/r).
$$
All inequalities must be equalities. This forces every length to be two and $(r,\theta)=(r_*,\theta_*)$. Conjugation accounts for the other root. The argument covers unbounded path lengths without truncating the family.
