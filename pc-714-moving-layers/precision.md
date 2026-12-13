# 9. An explicit precision obstruction with three matched orders

There is a simple way to see the instability, independent of the pressure estimates and the general lower-bound construction. This is a caution about **absolute errors in normalized raw moments**, not a universal precision lower bound for all encodings.

Fix $0<t_*\le T$, use the exact shear in [Section 6](centering.md) and take $a>0$ small enough for (1) and $a\le1/4$. Let $c=s/(Nt_*)$. For $N$ sufficiently large both of the following laws obey (1).

* Law $P$ gives $s=-1,1$ probability $1/2$ each.
* Law $Q$ gives $s=0$ probability $3/4$ and $s=-2,2$ probability $1/8$ each.

Their zeroth through third moments agree, including variance one. Therefore **all** initial velocity tensors through degree three, at arbitrary points, agree exactly. Each realization differs in $L^2$ from the same carrier by at most $2/(Nt_*)$. For every $p$ and product of $p$ real linear readings of $L^2$ operator norm at most one the difference of its expectations is bounded by
$$
 2\sum_{l=4}^p {p\choose l}a^{p-l} h^l
 \le 2 h^4 (1-a-h)^{-5},\qquad h=2/(Nt_*),\quad a+h\le1/2. \tag{28}
$$
Indeed expand each factor, cancel the first four powers of $s$ and dominate the rest by the sum over all degrees. The sum over degrees for a fixed $l$ is $h^l/(1-a)^{l+1}$. Summing $l\ge4$ gives $h^4/[(1-a)^4(1-a-h)]$. This proves a bound uniform even in the order and choice of unit readings.

For $0\le t\le t_*$ put $y=(t/t_*)\sin x$. By the explicit shear estimate preceding (22),
$$
 f(x,t;c)=e^{-\kappa t}\exp(-isy)+O_{L^2_x,t_*}(N^{-1})
$$
uniformly in $t,\kappa,s$. Here $\tau(t)=t+O_{t_*}(N^{-2})$ and the additional damping in $A$ is $O_{t_*}(N^{-2})$. The characteristic functions are
$$
 g_P(y)=\cos y,\quad g_Q(y)=3/4+\tfrac14\cos(2y),\quad
 g_Q(y)-g_P(y)=\tfrac12(1-\cos y)^2 . \tag{29}
$$
Since $g_P$ is strictly positive for $|y|\le1$, (21) implies a strictly positive limiting separation in the spatial mean of $\mathcal R_{22}(t_*)$. Specifically $P$ minus $Q$ is
$$
 \frac{a^2}2 e^{-2\kappa t_*}
 \int [g_Q(\sin x)^2-g_P(\sin x)^2]\,dx +O_{t_*}(N^{-1}).
$$
For the carrier energy, write the square of the spatial mean of $f$ as a double integral. The difference $Q$ minus $P$ in ball energy at radius $N$ is
$$
 \frac{a^2}4 e^{-2\kappa t}\iint
 (g_Q-g_P)\big((t/t_*)(\sin x-\sin x')\big)\,dx\,dx'
 +O_{t_*}(N^{-1}). \tag{30}
$$
The vertical components have equal expected energy. The leading difference is nonnegative throughout and strictly positive at $t_*$. It is at least $a^2e^{-2\kappa t_*}(1-\cos 1)^2/72$ there, by restricting to $\sin x\ge1/2$ and $\sin x'\le-1/2$, each of measure $1/3$. The weighted term in (25) contributes with the same sign to leading order because the carrier has weight $\kappa$, the other fast modes are outside and the slow energies agree exactly. Initial ball energies match. Thus the sharp-cut transfer gap also stays bounded away from zero.

For example, in an observation model with componentwise deterministic absolute errors, half the bound in (28) permits the same midpoint data for the two laws, even if all orders are supplied. Those midpoint data are consistent with the mixture law. One forecast then incurs at least half the output gap for one of the two experiments. This instability can occur for a tolerance of order $N^{-4}$, proportional to $\nu^2$ at fixed $\kappa$. This does not give a matching upper bound with noise. Relative errors, rescaled measurements of the small component, sampling and nonlinear summaries require different analyses. The exact equality of low moments and the output gap persist regardless of how those low moments are encoded.

