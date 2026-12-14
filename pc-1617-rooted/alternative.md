# A qualitative proof of the upper bound using stationarity

This gives a second way to pass from local convergence to the missing upper bound in [PC-1617](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1617). It clarifies the difference between the hypotheses for the upper bound and those used to obtain an explicit rate in the [main argument](proof.md).

Suppose the limiting continuous field is stationary, its root is nonzero a.s., and the expected number of **global** nonzero components meeting a unit cube is finite. The prelimit full domains, measured in rescaled coordinates, have the uniform positive volume lower bound of §2. These assumptions suffice for the upper bound, without a regular-value hypothesis. The limit need not have a uniform volume floor.

## Unbounded components of finite volume

Take the half-open cubes $Q_i=i+[0,1)^d$, $i\in\mathbb Z^d$. For each unbounded component $D$ of finite volume send from $i$ to each cube $Q_j$ meeting $D$ the mass
$$
\frac{|D\cap Q_i|}{|D|}.
$$
Sum over such components to obtain $m(i,j)$. Open components form a countable family and the events are measurable by testing strict-sign connectivity with rational paths and using increasing sets of windows. A component contributes exactly one to each recipient, so the total received by the origin cube has finite expectation. Translation invariance and Tonelli give
$$
\mathbb E\sum_j m(0,j)=\sum_j\mathbb E m(-j,0)<\infty.
$$
Any such component meeting $Q_0$ has a positive intersection volume by openness and meets infinitely many cubes. It would force infinite outgoing mass. Thus a.s. no such component meets $Q_0$, and by countable translations none exists.

## The upper bound needs only one-sided continuity

For a nonzero root write $V_R$ for its open-ball component volume. At a zero root set $V_R=0$ here and extend $H_R=\min(M,1/V_R)$ by **$M$** there. This convention preserves the prelimit upper bound. Under uniform convergence every point connected to a nonzero root by a path of strict sign in the open ball remains connected for all sufficiently close fields, by compactness of the path. Fatou on the indicators yields lower semicontinuity of $V_R$ and hence upper semicontinuity of $H_R$. The portmanteau inequality now gives
$$
\limsup_n h_n^d\mathcal N(\phi_n)\le\mathbb E H_R(F).
$$

As $R$ increases the rooted components exhaust the full one. Every point in the latter is joined by a bounded path. By the preceding mass argument the limit charge is zero on every unbounded component, and at most $1/|D|$ on bounded components. Bounded convergence therefore gives the upper bound $\mathbb E W_*(0)$ of §4. The identification of $\mathbb E W_*(0)$ with the density of contained domains follows by integrating the **uncapped** bounded-domain charge with and without the containment condition, as in §4. Its expectation is finite by the unit-cube assumption and stationarity.

For the Gaussian wave a ball of fixed radius larger than the cube has finitely many contained domains by §2. Every other domain meeting the cube and reaching or extending past the ball's sphere uses a distinct sign patch there. The first estimate in (5) gives finite expected number of patches. This proves the required unit-cube assumption. Together with the lower bound of [Ingremeau, Corollary 6](https://arxiv.org/pdf/1712.03431#page=21) in the normalization of the question this gives the desired convergence. The main proof also derives the lower bound directly and proves the diameter estimate.
