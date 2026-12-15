# The four-phase limit and a test for escaping it

Denis Titov · Independent researcher

**Corollary.** In a sequence of strictly stable nonsynchronous equilibria, suppose the empirical phase measures converge, possibly after rotations, to any measure supported on at most four points. Then the limsup of the minimum-degree density is at most $D=0.692907706369586\ldots$. At equality the limit is a rotated square, with one mass $p/(3+p)$ and three masses $1/(3+p)$. Both conclusions follow from the [sharp estimate](outliers.md) once the following reduction is proved. No separation angles or lower bounds on the masses are stipulated.

## A finite circulation inequality

For an unordered edge let $t\in[0,\pi]$ be the shorter angular distance. Define
$$
 f(t)=\sin t-\tan(t/2),\qquad
 g(t)=(\pi/2-t)\sin t-\cos t(1-\cos t).
$$
For $0<t<\pi$ we have $f(t)=\cos t\tan(t/2)$ and $f(t)\sin t=\cos t(1-\cos t)$. The function $f$ is strictly concave there and its tangent at $\pi/2$ is $\pi/2-t$. In fact $f''=-\sin t-\tfrac12\sec^2(t/2)\tan(t/2)$. Thus $g\ge0$ on the closed interval with zeros only at $0,\pi/2$ and $g(\pi)=2$. Testing the cosine Laplacian on the sine and cosine phase vectors and adding gives
$$
 0\le \sum_{\rm edges}\cos t(1-\cos t).
$$
Consequently the normalized quantity
$$
 J_n=n^{-2}\sum_{\rm edges}(\pi/2-t)\sin t
 \quad\text{satisfies}\quad J_n\ge n^{-2}\sum_{\rm edges}g(t)\ge0. \tag{7}
$$
Orient edges of positive $\sin t$ in the direction of positive phase advance. Their nonnegative flows $\sin t$ form a circulation by equilibrium. Split this flow into directed simple cycles, removing the least flow along a cycle until nothing remains. For a cycle $C$ of length $k_C$ let $\lambda_C$ be its removed flow and $m_C\ge1$ its integral winding number. Since its advances sum to $2\pi m_C$,
$$
 J_n=\frac{\pi}{2n^2}\sum_C\lambda_C(k_C-4m_C). \tag{8}
$$
This holds for every decomposition. Angles zero and $\pi$ contribute no flow.

## Why at most four limiting phases force a square

For a finite limiting support, assign every phase to its nearest limiting point. The mean assignment distance tends to zero by weak convergence. Along a subsequence take limits of the number of edges divided by $n^2$ between each two groups. Summing equilibrium within each group gives exactly the circulation condition on the finite support with these edge masses and sines of limiting angular differences. Indeed the sine error after summation is bounded by the mean assignment error up to a constant. Terms within groups cancel. Both functions in (7) are continuous on $[0,\pi]$ and vanish at zero. Thus (7) passes to this weighted finite graph. Formula (8) applies to its flow with the same normalization already incorporated in the masses.

On at most four vertices every simple directed cycle has $k_C\le4m_C$. Hence the limiting $J_n$ is zero. If the limiting density is at least $D$, the following general argument forces concentration on a rotated square. The [outlier theorem](outliers.md) then gives the bound and the equality case. Passing to the subsequence attaining the limsup suffices. The construction cited in [proof.md](proof.md) shows sharpness.

## A necessary condition for any asymptotic improvement

Suppose the density stays bounded above one half by a fixed margin, meaning $\delta/n\ge 1/2+\beta$ for some $\beta>0$. Let $d_4(u,v)$ be the distance of the phase difference to $(\pi/2)\mathbb Z$. There is an absolute $c>0$ such that $g(t)\ge c\,d_4^2$. The ratio is positive away from the zeros of $g$, tends to infinity at zero and tends to one at $\pi/2$ by Taylor expansion. At $\pi$ the squared distance vanishes and $g$ stays positive. Each pair of vertices has at least $2\beta n$ common neighbors. For each common neighbor $z$,
$$
 d_4(u,v)^2\le 2d_4(u,z)^2+2d_4(v,z)^2.
$$
Average over such $z$ and over ordered pairs. Each ordered edge can occur for at most $n$ choices of the other vertex in each sum. Consequently
$$
 \min_\alpha n^{-1}\sum_u\operatorname{dist}(\theta_u-\alpha,(\pi/2)\mathbb Z)^2
 \le n^{-2}\sum_{u,v}d_4(u,v)^2\le 4J_n/(\beta c).
$$
The first inequality takes the center at a vertex. Conversely if the minimum tends to zero then $J_n\to0$ by continuity of the summand and its vanishing at all multiples of $\pi/2$. Thus the sharp bound applies exactly in the regime $J_n\to0$ at such densities.

In particular for each $\epsilon>0$ there are $c_\epsilon>0$ and $n_\epsilon$ such that any strictly stable nonsynchronous equilibrium at density at least $D+\epsilon$ and order at least $n_\epsilon$ must satisfy
$$
 n^{-2}\sum_{k_C>4m_C}\lambda_C(k_C-4m_C)\ge c_\epsilon
$$
in every cycle decomposition. Otherwise a sequence would have $J_n\to0$ by (7)–(8) and violate the theorem. The required cycles have length at least five. This is an asymptotic obstruction, with no numerical rate for $n_\epsilon$. A single long cycle is insufficient evidence of an improvement.

