# Changing the time window while the spatial rectangle grows

We use the geometric interpolation of Ursachi, Sections 2.1–2.2, adapted to two transverse dimensions. The estimates below concern the full positive trace. The inputs and literature comparison are in [the statement](proof.md) and [the comparison](5-comparison.md).

## Endpoint comparison

For a fixed section let $F(t)=\log Z(t)$, $v_i=\lambda_i/\lambda_0$ for $i>0$, $R_t=\sum_{i>0}v_i^t$. Thus $F(t)=t\log\lambda_0+\log(1+R_t)$. Use natural logarithms throughout. With $0<w<1$, $1\le m<L$, test

$$
F(m)-\frac{m}{L}F(L)\le B_w(m,L),\qquad
B_w(m,L)=\log(1+w^m)-\frac{m}{L}\log(1+w^L). \tag{1}
$$

This implies $R_m\le w^m$. In fact put $q=L/m>1$. If $P=R_m\ge1$, the normalized weights at $m$ are at most $1/2$. Their $q$-power sum is at most $2^{1-q}$, so the left side is at least $(1-1/q)\log 2$. For $P<1$ use $R_L\le P^q$. In both cases the conclusion follows by strict increase of $\log(1+P)-q^{-1}\log(1+P^q)$ on $[0,1]$, comparing with $P=w^m$. In particular each $v_i\le w$.

Here is one convexity proof of the endpoint extension. Set
$c^L=(1+R_L)/(1+w^L)$. Then $0<c\le1$ and $v_i\le cw$, since $R_L\le (cw)^L$. For $t\ge m$ consider

$$
\frac{1+R_t-c^t-(cw)^t}{(cw)^t}
=(cw)^{-t}-w^{-t}+\sum_{i>0}(v_i/(cw))^t-1.
$$

This is convex. Indeed the first difference has nonnegative second derivative, and the sum is a pointwise finite limit of convex sums. The expression is nonpositive at $m$ by (1) and zero at $L$. Hence it is nonpositive between these endpoints and nonnegative thereafter. Thus for any $m\le m'\le L\le L'$ with $m'<L'$,
$F(m')\le m'\log(c\lambda_0)+\log(1+w^{m'})$ and
$F(L')\ge L'\log(c\lambda_0)+\log(1+w^{L'})$. This proves (1) at the extended endpoints.

## Extending one matched side

Assume one transverse side has length $L$, while the other is arbitrary. Enlarge the matched side to $L+1=qL$. Using the transfer in that direction gives $F_{\rm new}(m)\le q F(m)$ by the power-sum inequality. Exchanging the time axis and the matched direction gives $F_{\rm new}(L)=F(qL)$. Consequently

$$
F_{\rm new}(m)-\frac mL F_{\rm new}(L)
\le q\log(1+w^m)-\frac mL\log(1+w^{qL}). \tag{2}
$$

The two recuts use exactly the same partition function, including its normalization. The long endpoint lower bound comes from the old section.

Write $g=-\log w$, $G=Lg$, $x=m/L$, $p=e^{-xG}$, $z=e^{-G}$. The right side of (2) is concave in $q$ with derivative at one equal to
$N=\log(1+p)+xGz/(1+z)$. Its excess over (1)'s right side is at most $N/L$.
The derivative of $B_w$ in $\log w$ is $m A$, where
$A=p/(1+p)-z/(1+z)>0$.
For $G\ge 5.25$ and $0.5415\le x\le0.544$, $A$ increases as $G$ decreases. Indeed
$x p/(1+p)^2>z/(1+z)^2$, since $z/p=e^{-(1-x)G}<1/10$ and $x/(1+p)^2>1/8$. Thus a decrease of $g$ by $b_x(G)/L^2$ suffices for (1) on the new section, where

$$
b_x(G)=\frac{N}{x A}=
\frac{(1+p)\log(1+p)/(xp)+G r}{1-r},\qquad
r=\frac{(1+p)e^{-(1-x)G}}{1+z}. \tag{3}
$$

We must stay in the indicated range during the step. We next give a bound that enforces this.

## A bound uniform in rounding and prior growth

Fix $h\ge400$ with $2s\ge h$, put $\alpha=68/125$, and use $m=\lfloor\alpha L\rfloor$. Then $x_-= \alpha-1/h\le x\le\alpha$. For a lower bound $G\ge y\ge 5.25$, put

$$
p_* = e^{-x_-y},\quad
r_* =\frac{(1+p_*)e^{-(1-\alpha)y}}{1+e^{-y}},\quad
B_h(y)=\frac{(1+p_*)\log(1+p_*)/(x_-p_*)+y r_*}{1-r_*}. \tag{4}
$$

Then $b_x(G)\le B_h(y)$. At fixed $G$ replace $x$ by its appropriate bound in each factor, using that $(1+p)\log(1+p)/p$ is increasing by $p>\log(1+p)$. For the resulting envelope $r_*(G)$ the negative log derivative is at least $1-\alpha-e^{-G}>1/G$. Thus both $r_*(G)$ and $G r_*(G)$ decrease. This proves (4) and monotonicity in $y$.

At a stage starting with $G_L=L g_L\ge u$ choose $y=u-3/h$ and check $B_h(y)<3$, $u-6/h\ge5.25$. Either one or two matched sides need to grow. Before each move $G\ge y$. During either move $G\ge u-6/h$. Use the same loss $B_h(y)/L^2$ per move. It is legitimate to take a larger loss within this range since $B_w$ increases in $\log w$. Finally extend the endpoints to $\lfloor\alpha(L+1)\rfloor,L+1$ at zero cost by the first lemma. The new short endpoint lies between the old endpoints. Hence we may retain

$$
g_{L+1}\ge g_L-\frac{2 B_h(u-3/h)}{L^2}. \tag{5}
$$

## Geometry and termination

Start with $L_0=2s$, both transverse sides equal to $L_0$, and short endpoint $s$. The seed inequality gives (1) with $g=u_0/L_0$ by the initial check of [the certificate](3-certificates.md). Move the short endpoint up to $\lfloor\alpha L_0\rfloor$ at zero cost. For a target $A,B\ge L_0$, the section at stage $L$ has lengths $\min(A,L),\min(B,L)$. Stop at $M=\max(A,B)$. Increase only the sides still below target. This includes odd sides and the case in which one never moves. A section with no moves already satisfies (1).

At the target, (1) gives a gap in lattice units at least $g_M$ and $R_t\le e^{-t g_M}$ for every integer $t\ge\lfloor\alpha M\rfloor$ by the power-sum inequality. [The next part](3-certificates.md) bounds $s g_M$ simultaneously for every stopping stage.
