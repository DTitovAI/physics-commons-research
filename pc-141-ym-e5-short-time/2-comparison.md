# YM-E5 · Part 2. One explicit comparison at each resolution

The first iteration proved that a particular variational rate encodes an edge. Here is a direct polynomial criterion. All coefficients are fixed before the physical data are seen. This part only requires a positive nonzero energy measure $d\lambda$ on $[0,\infty)$ with $F(t)=\int e^{-tE}d\lambda(E)$ finite for fixed $t>0$. Put $D=\inf\operatorname{supp}\lambda$. For the two choices of $F$ in [part 1](1-edge.md) the gap comparison is $m\le D\le 2m$ with the corresponding definition of $D$. The continuum phase and the Ward or charge hypotheses are still required to draw a conclusion about $m$.

## 1. Upper bounds at a fixed time window

Choose a proposed edge $d>0$ and duration $h>0$ in physical units. Write $T_n(\cos\theta)=\cos(n\theta)$ and define
$$
 \begin{aligned}
 P_n(x)&=T_n(2x-1),\qquad R_n(x)=P_n(x)^2=\frac{1+T_{2n}(2x-1)}2=\sum_{j=0}^{2n} b_{nj}x^j,\\
 Q_n(d)&=\sum_{j=0}^{2n} b_{nj}e^{dhj/n} F(t+hj/n)\\
       &=\int e^{-tE}R_n\!\left(e^{h(d-E)/n}\right)d\lambda(E).
 \end{aligned}                                                               \tag{1}
$$
$R_n(x)$ here denotes a polynomial local to this note. Every reading lies in the same interval $[t,t+2h]$. The last equality follows by finite expansion. There is no change of order of the physical limits. For every $n$, $Q_n(d)$ is nonnegative. We claim
$$
 \boxed{D\ge d\ \Longleftrightarrow\ Q_n(d)\le F(t)\text{ for arbitrarily large integers }n.}          \tag{2}
$$
When $D\ge d$ this holds for every $n$. In fact $0\le R_n(x)\le1$ on $[0,1]$, including $x=1$. When $E<d$ the polynomial instead has value
$$
 \cosh^2\!\left(n\,\operatorname{arcosh}(2e^{h(d-E)/n}-1)\right).
$$
Write $\mu_t=e^{-tE}\lambda/F(t)$. For $0<\eta\le d$,
$$
 \mu_t([0,d-\eta])\le
 \frac{Q_n(d)}{F(t)}\operatorname{sech}^2\!\left(n\,\operatorname{arcosh}(2e^{h\eta/n}-1)\right)
 \le 4\frac{Q_n(d)}{F(t)}e^{-4\sqrt{n h\eta}}.                                   \tag{3}
$$
The second inequality follows from $\operatorname{arcosh}(2e^y-1)=2\operatorname{arcosh}(e^{y/2})\ge2\sqrt y$, since $\cosh v\le e^{v^2/2}$. Thus (3) bounds the possible low weight at a single resolution. Along the sequence in (2) every fixed subinterval below $d$ loses all weight. This gives the reverse implication with no special assumption on atoms, including an atom exactly at $d$.

## 2. Quantitative separation and a relaxed criterion

For $n\to\infty$,
$$
 \boxed{\lim_{n\to\infty}\frac{\log(1+Q_n(d)/F(t))}{4\sqrt{nh}}
               =\sqrt{(d-D)_+}.}                                                 \tag{4}
$$
Above threshold the integrand is bounded by one after removing the fixed tilt. On the low side the largest value is at $D$, and $\operatorname{arcosh}(2e^y-1)=2\sqrt y+O(y^{3/2})$ at zero. This gives the upper bound. If $D<d$ then every interval $[D,D+\delta]$ with $0<\delta<d-D$ has strictly positive $\mu_t$ weight. Apply (3) with $\eta=d-D-\delta$ and send $\delta$ to zero after $n$ tends to infinity.

For the implication to a full gap in the next paragraph assume $m\le D\le 2m$ as in part 1. In particular it is sufficient to prove $Q_n(d)/F(t)\le e^{o(\sqrt n)}$ along any unbounded sequence. More generally, if the liminf on the left in (4) is bounded above by $\gamma<\sqrt d$, then
$$
                              m\ge (d-\gamma^2)/2 >0 .                            \tag{5}
$$
Even a fixed $d$ **larger** than the unknown edge works with the latter test. One does not need to guess a positive lower bound in advance. Identity (4) is an edge extraction formula different from the one in part 1. The unscaled time readings never have to reach late times.

## 3. Optimality within the chosen class

For any real polynomial $R$ of degree at most $2n$ with $0\le R(x)\le1$ on $[0,1]$, one has
$$
                            R(y)\le R_n(y)\quad(y>1).
$$
Indeed $B(z)=2R((z+1)/2)-1$ is bounded by one in modulus on $[-1,1]$. If $B(z_0)>T_{2n}(z_0)$ for $z_0>1$, multiply $B$ by $\alpha=T_{2n}(z_0)/B(z_0)\in(0,1)$. The difference $T_{2n}-\alpha B$ has a zero in each consecutive oscillation interval on $[-1,1]$ by strict alternation, plus the zero at $z_0$. This is impossible by its degree. The same proof works for $|P|^2$ with a complex polynomial $P$ of degree $n$, since it is a real polynomial on the real axis. Thus (3) uses the largest simultaneous response below the proposed edge in this class. It makes no claim of optimal statistical conditioning.

Shifted Chebyshev expansions of the transfer operator are established in lattice spectroscopy, for example in [Bailas, Hashimoto and Ishikawa](https://arxiv.org/abs/2001.11779). [Rubtsov](https://github.com/rgbeast/ym-e10/blob/ec5668bc8151bb25fd819328c6562914b4fa2aa6/phase.tex) previously used generalized eigenvalues over a short time interval. The object tested here is the single preassigned nonnegative polynomial with a moving energy threshold and its growth at shrinking mesh. We make no priority claim for the underlying polynomial extremal principle.

