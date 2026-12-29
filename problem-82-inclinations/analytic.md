# A hand check for the two principal belts

This appendix proves (6) of [Theorem 1](proof.md) for $A=0$. Terminating decimals denote exact fractions.

| $\eta$ | $\delta$ | $K$ | $\lambda$ | $r$ | $x$ |
|---|---|---|---|---|---|
| $33/50$ | $17/33$ | $57/100$ | $9/10$ | $774/1000$ | $1/3$ |
| $2/3$ | $1/2$ | $53/100$ | $7/8$ | $81/100$ | $3/10$ |

The first choice of $\lambda$ is slightly below the computational choice. Only existence of a feasible coefficient is needed.

In (3) take $v=0$. All four terms are then bounded by $\sqrt{1+f^2}$. Consequently
$$
 J=\int_0^K(R-1)\,dt\le\frac{(1-c^2)K^3}{6(1-K^2)}.
$$
Since $B(K)\le u(K)$, this gives $S=K-1+B(K)+J\le\sqrt2-1+.046<1/2$. We have $\lambda(L-1)\le\delta$ and $\delta\ge1/2$, proving the first and third lines of (6).

For $c\ge K$ the remaining margin is at least
$$
 \delta(1-cK)-\lambda\left(K(1-c)+\frac{(1-c^2)K^3}{6(1-K^2)}\right)
 -(1-\lambda)(1-2c^2/3).
$$
It increases since $\lambda>\delta$. Its values at $c=K$ are $13906093/660000000$ and $877661/48000000$, respectively.

For $0\le c\le K$ the first three terms of (3) have maximum one, as $K<1/\sqrt2$. Set $t_0=1/(2+c)$. At $t=t_0$ use $v=t_0\le1/2$ to obtain one for the fourth term before minimizing. The same choice gives at most one at all smaller $t$. For $t_0\le t\le K$ take
$$
 v=\frac{1-ct-2t^2}{1+ct}.
$$
This decreases from $t_0$ and stays nonnegative by $3K^2<1$. In fact $1-v=2t(c+t)/(1+ct)$ and $1+v=2(1-t^2)/(1+ct)$, so the square root in (3) is $2t$. Thus
$$
 R(t)-1\le\frac{(1-c)((2+c)t-1)}{1+ct}.
$$
Replacing the denominator by $1+ct_0$ and integrating gives
$$
 J\le F(c)=\frac{(1-c)((2+c)K-1)^2}{4(1+c)} .
$$
Use $\sqrt{(1-c^2)(1-K^2)}\le[r+(1-c^2)(1-K^2)/r]/2$. A lower bound for the remaining margin is
$$
 G(c)=\delta(1-cK)-
 \lambda\left[K-1+\frac{r+(1-c^2)(1-K^2)/r}{2}+F(c)\right]
 -(1-\lambda)(1-2c^2/3).
$$
Differentiating gives $F''=-K^2/2+(1-K)^2/(1+c)^3$. Hence
$$
 G''\ge\lambda[(1-K^2)/r+K^2/2-(1-K)^2]+4(1-\lambda)/3.
$$
Here are the values by substitution.

| $\eta$ | $G(x)$ | $G'(x)$ | lower bound on $G''$ |
|---|---|---|---|
| $33/50$ | $532223/237600000$ | $-723077/316800000$ | $538877/600000$ |
| $2/3$ | $2917399/3744000000$ | $2526233/811200000$ | $1257233/1440000$ |

In both rows $G''>4/5$, $G(x)>7/10000$ and $|G'(x)|<1/250$. The minimum of the quadratic lower bound is at least $G(x)-5G'(x)^2/8>0$. This proves (6). An optional [rational check](audit.py) verifies the constants.
