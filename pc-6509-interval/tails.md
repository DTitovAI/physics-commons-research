# From averaged control to an exponential tail

This is a strengthening of the [main proof](proof.md), with its notation and the same extracted stationary matching. It is useful because averaging log-concave laws need not preserve log-concavity. We give the missing uniformity argument for the interval ensemble.

Put $p=2-a$, $\theta=p/2\in(1/2,1)$. For $m=2^k<N$ and $m'=\min(2m,N)$ let $s_i(m')=\mathbb E S_i(m')$ be the mean span of the larger interval in (14). Each span is a positive linear functional of the gaps. The survival-function argument in §5 therefore applies and
$\mathbb E S_i(m')^p\le24^{p/2}s_i(m')^p$.
Taking $L^2$ in configurations only in (13)–(14) yields
$$
\sqrt{\beta\operatorname{Var} x_i}
\le (2aN^a)^{-1/2}
+B_a\sum_{m=2^k<N}\frac{s_i(m')^\theta}{m},
\qquad B_a=\frac{\sqrt2\,24^{p/4}}{\sqrt{a(1-a)}}.
$$

For each fixed $m$, averaging $|s_i(m')-(m'-1)|$ over labels costs at most $2m'N^{-1}\sum_{j=1}^{N-1}|\Delta_j-1|\to0$ by (11). On the other hand the average of $s_i(m')$ is at most $2m'$ for **all** scales since the total mean gap length is at most $N$. By concavity the label-mean remainder of the sum for $k\ge K$ is bounded by
$4^\theta\sum_{k\ge K}2^{-ka/2}$.
Thus for a uniform label the sum converges in probability to
$\sum_{k\ge0}(2^{k+1}-1)^\theta/2^k\le 2^\theta/(1-2^{-a/2})$.
The constant $C_a$ in (15) has slack, since $B_a^2 2^{2\theta}/(1-2^{-a/2})^2=C_a/2$. In particular the fraction of labels with variance greater than $C_a/\beta$ tends to zero at each fixed $a,\beta$.

Set $t=2\sqrt{C_a/\beta}$. At a remaining label, write $Y=x_i-b_i$ and $S(u)=\Pr(Y>u)$. Then $S(t)\le1/4$ and $S(-t)\ge3/4$ by Chebyshev. By log-concavity of $S$, successive ratios at spacing $2t$ from $-t$ on are at most $1/3$ until the support ends. Apply this also to $-Y$. After averaging and taking the subsequential limit, using the open-set inequality for the strict tail, we have
$$
\Pr\{|q_0|>(2k+1)t\}\le\tfrac12\,3^{-k},\qquad k=0,1,2,\ldots.
$$
In particular this coupling has finite transportation cost for every finite power. This conclusion concerns the stationary limits. The argument does not give the same bound at every individual label near a hard wall.

As a further consequence, the variance of the number of particles in an interval is bounded independently of its length. At an endpoint $y$, the number of indices whose matching segment crosses $y$ is at most $\sum_j\mathbf 1_{\{|q_j|\ge|j-U-y|\}}$. Given $U$, its $L^2$ norm is bounded by $\sum_j\Pr(|q_0|\ge|j-U-y|)^{1/2}$ by the triangle inequality. This is uniformly bounded by the exponential tail and unit lattice spacing. Use both endpoints and the fact that the shifted lattice count differs from the length by at most one. Endpoint conventions are immaterial since $U$ is independent and continuous.

[Pei](https://arxiv.org/pdf/2609.28503) obtains exponential tails and number variance control in the periodic model. The extra step here is uniformity outside a vanishing fraction of **interval** labels.
