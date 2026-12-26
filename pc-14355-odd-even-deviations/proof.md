# A closed deviation threshold with different odd and even rates

**PC-14355. Proposed full negative answer to the stated limit question.** There is a smooth finite-horizon Sinai table satisfying sparse recurrence, a Lipschitz observable $v$ and a number $\delta$ strictly between zero and the largest absolute deviation of an invariant average, for which, writing $h=h_*$,

$$
 \lim_{n\to\infty,\ n\ {\rm odd}} -n^{-1}\log p_n(\delta)=h-\log 4,\qquad
 \liminf_{n\to\infty,\ n\ {\rm even}} -n^{-1}\log p_n(\delta)>h-\log 4 .
$$

Every $p_n$ is positive. The entropy expression in the question equals $h-\log 4$ in this example. Thus no single rate exists in the stated generality.

The absolute deviation event has two sides. We put the lower threshold exactly at an extremal invariant average on a period-two subsystem with four choices at every collision. The opposite threshold is strictly attainable, but forces visits close to a separate period-two orbit. This distinction matters for a closed event.

## 1. Table and alternating subsystem

On the unit square torus start with disks of radii $2/5$ and $1/5$ at $(0,0)$ and $(1/2,1/2)$. They are disjoint. Irrational lines are dense. For a primitive integer direction $(p,q)$ with $p^2+q^2\ge2$, rows of lifts of the first center are spaced at most $1/\sqrt 2<4/5$ perpendicular to the direction, so every such line enters a disk interior. For horizontal and vertical lines the two projected open strips cover the transverse circle. The same assertions hold for forward rays. Compactness gives a uniform horizon. Adding the small disks below preserves this property.

The ball of radius $1/12$ about $(1/2,0)$ is free. Put ten extra disks inside it, with centers
$$
 (1/2,0)+s(i,i^2),\qquad i=0,\ldots,9,\qquad s=1/2000
$$
and common radius $s a$, $a=10^{-8}$. Use the lifted short segments in this ball. In units of $s$, distances between different centers are in $[1,82]$. Three distinct centers have nonzero integer doubled area, so the distance to the line through the other two is at least $1/82$. The convex hull of any two disks misses every other disk. Call the disks $0,\ldots,3$ group A and $4,\ldots,7$ group B. Keep 8 and 9 for the separate normal two-cycle $P$ on their line of centers.

We give details of the coding to avoid relying on a symbolic approximation. For any alternating sequence of labels in A and B, consider points $q_i$ in the prescribed closed disks, indexed now by time $i\in\mathbb Z$ and in the rescaled coordinates. At each index set $c_i$ equal to the prescribed center. With $N(z)=z/|z|$, the reflection condition on these short flights is

$$
 q_i=c_i+aN\big(N(q_{i-1}-q_i)+N(q_{i+1}-q_i)\big). \tag{1}
$$

The right side defines a contraction of the product of disks in the sup norm. Indeed each inner vector before normalization has length at least $1-2a$. For the center directions the sum of the two unit vectors has length at least $1/82^2$, by taking the determinant with one of them, or length 2 if the two neighboring labels coincide. Moving to the disks changes the sum by at most $8a/(1-2a)$. Thus its length exceeds $1/8000$. Using

$$
 |N(z)-N(w)|\le 2|z-w|/\min(|z|,|w|)
$$

twice shows that the Lipschitz constant, even with the central input included, is at most $16a\cdot8000/(1-2a)<1/2$. The bound also holds pointwise with just the maximum input error at the three indices. The fixed point is a real billiard trajectory. The normal bisects the two outward directions to the neighbors, having dot product half the length of their sum with each, uniformly positive. The segments leave and arrive on the exterior side of the supporting lines, and there is no intervening disk.

For two actual short segments of orbits with identical labels at times $0,\ldots,n-1$, (1) holds at interior times. Thus the positional discrepancy in rescaled units is at most

$$
 2a\,2^{-\min(i,n-1-i)} \tag{2}
$$

by iterating the three-index estimate inwards. The collision state consists of position and outgoing direction. Away from the last index it is a uniformly Lipschitz function of two consecutive positions on these branches, using the chosen short lift and the bounded incidence angles. At the last index use the finite diameter of collision space. Hence there is a finite constant $D\ge1$ bounding the sum of the state distances for every such pair in the regular short-flight neighborhoods used below, independently of $n$. Also the state distances go uniformly to zero with distance to the nearer end. Use the usual cylinder metric with a positive separation of components.

It follows from (2) that the map from two-sided alternating codes to collision states is continuous. It is injective since the orbit recovers its code. Its compact invariant image $K$ is conjugate to that shift, has entropy $\log 4$, and carries the probability $\nu$ choosing the phase uniformly and the four labels per step independently and uniformly within phase. Every allowed word of length $n$ has probability $4^{-n}/2$. The set $K$ is a positive distance from the one-step singularities in both directions. Every point has genuine local stable and unstable curves on both sides of the point. Indeed the branches extend smoothly on a fixed neighborhood of this compact orbit set and the invariant cones are uniformly hyperbolic, so the local stable manifold theorem on a compact hyperbolic set applies. This use needs no global smoothness across singularities.

## 2. Measure estimates

We use [Baladi and Demers, On the measure of maximal entropy for finite horizon Sinai billiard maps](https://arxiv.org/abs/1807.02330), Theorems 2.3, 2.4, 2.6 and Proposition 7.12, (7.25)–(7.26). First $h\ge h_\nu=\log 4>\log 2\ge s_0\log 2$, so the sparse recurrence hypothesis holds. Their maximal measure $\mu=\mu_0$ is ergodic and has full support and no atoms. In particular $\mu(K)=0$ since $K$ is a proper compact invariant subset. Also $\mu(P)=0$.

Use **backward** collision blocks ending at time 0. Invariance gives the same probabilities as forward blocks. Write $B_n(x,r)$ for closeness within $r$ at times $0,-1,\ldots,-(n-1)$, i.e. the length index in Proposition 7.12 is $n-1$. At sufficiently small fixed radii,

$$
 \mu(B_n(x,r))\le C e^{-nh} \quad\text{for all centers}. \tag{3}
$$

For $x\in K$ and sufficiently small $r$ there are positive constants giving

$$
 \mu(B_n(x,r))\ge c_x\exp(-nh-b n^p),\qquad 0<p<1. \tag{4}
$$

Indeed $K$ lies in the regular set used there and its backward iterates stay a uniform distance from the backward singularity set. Choose the admissible $\gamma>1$, $1/\gamma<p<1$ and a fixed positive avoidance exponent in that proposition. Absorb the shift by one in the constants. We will only use (4) on a positive $\nu$-mass subset, chosen below, so no uniform lower Gibbs assumption is involved.

## 3. A Lipschitz observable with a tunable upper threshold

Let $d(x)=\operatorname{dist}(x,K)$. Choose $r_0>0$ so small that the tube $U=\{d<2r_0\}$ is disjoint from $P$, lies on the eight indicated components, and consecutive visits within a run in $U$ alternate between A and B by the short branches. This follows by compactness, regularity, and separation of the finitely many one-step labels and lifts on $K$. Also choose $\mu(U)<1/6$. On these components write $\sigma=-1$ in A and $+1$ in B. Take $0<\lambda$ with $\lambda D<1/2$ and $2\lambda r_0<1/2$. Define $v_0$ by

* $v_0=\sigma+\lambda d$ for $d\le r_0$,
* linear interpolation in $d$ from $\sigma+\lambda r_0$ at $r_0$ to 2 at $2r_0$,
* $v_0=2$ outside $U$.

Thus $v_0\ge\sigma$ in $U$, with equality only on $K$, and $3/2<m_0=\int v_0\,d\mu\le2$. Also $\int v_0\,d\nu=0$.

Fix a small radius for (3). Choose a finite generating partition with $M$ sets of smaller diameter such that each point of $P$ is interior to one atom. Indeed the finite continuity coding in [Climenhaga and Day, §1.4, Proposition 1.2 and Corollary 1.3](https://arxiv.org/abs/2604.25881) is injective. Refine its partition by first isolating small neighborhoods of the two regular points within their atoms, then cutting the remainder using a finite small-diameter cover. The refinement still generates. Choose two open balls $V$ (their union) about the two points of $P$, each within one of these small atoms, disjoint from $U$, with $\mu(V)<1/8$. Take a Lipschitz function $0\le\chi\le1$ supported inside $V$ and equal to 1 on $P$, and set $q=\int\chi\,d\mu$. Choose $0<\epsilon<1/4$ so small that

$$
 b_\epsilon=\log 2+H_2(\epsilon)+\epsilon\log M<\log 4,
 \qquad H_2(t)=-t\log t-(1-t)\log(1-t).
$$

Set

$$
 L=\frac{2m_0-2}{1-\epsilon-2q}>0,\quad v=v_0+L\chi,\quad
 m=\int v\,d\mu=m_0+qL,\quad \delta=m .
$$

This is a Lipschitz observable. Its closed deviation event is the union of averages $\le0$ and averages $\ge2m=2+(1-\epsilon)L$. The two-cycle average is $2+L>2m$. Thus $\delta$ is strictly below an attainable absolute deviation, and $\delta>0$. Each upper event has positive probability by regularity of the two-cycle and full support.

## 4. The two exponential estimates

**Upper side.** If the average is at least $2m$, at most $\epsilon n$ times can be outside $V$, because $v\le2$ there and $v\le2+L$ everywhere. Code each time in $V$ by one of its two balls and each exceptional time by one of the $M$ cover elements. The number of possible records is at most

$$
 \sum_{j\le\epsilon n}\binom{n}{j}2^{n-j}M^j \le \exp(n b_\epsilon),
$$

by the usual binomial entropy bound. Any nonempty record fits in one backward ball from (3) centered at a representative. Hence the upper probability is at most $C\exp[-n(h-b_\epsilon)]$.

**Lower side, exclusions.** If $j$ times are outside $U$, their cost is at least $2j$. Each of at most $j+1$ alternating runs in $U$ costs at least $-1$. For $j\ge1$ the sum is at least $j-1$, with equality at zero possible only if a visited state belongs to $K$, a null event. With no interruptions an even length costs at least zero and equality again has probability zero. Thus for even $n$ only the upper event contributes.

**Lower side, odd upper bound.** Up to null sets this side requires a single alternating run. There are at most $2\cdot4^n$ disk words. Each word can be covered by a bounded number of balls from (3), independent of $n$. Indeed by (2) outside a fixed number $l$ of indices at each end the state diameters are smaller than the radius. At the ends record the cover elements as well, with at most $M^{2l}$ choices. Hence the lower probability is at most $C' e^{-n(h-\log 4)}$.

**Lower side, odd lower bound.** Let $x\in K$ have current label A. At any sufficiently small fixed radius $r<r_0$, each state of an orbit in $B_n(x,r)$ lies in the inner tube with the corresponding label. For odd $n$ the signs sum to $-1$. Comparing the orbit to that of $x$ by (2), the total added cost is at most $\lambda D<1/2$. Every such backward ball is contained in the lower event.

On a subset $F$ of these centers of positive $\nu$-mass we may take a common small radius, common $c>0$ and finite $b$ in (4). To see this, use radii tending to zero below the component separation divided by three, $c=1/k$, $b=k$ for positive integers $k$, and require (4) for every $n\ge2$. These countably many measurable sets cover the phase by (4), since ball masses are measurable by integration. At length $n$ at least $2\nu(F)4^n$ distinct backward words meet $F$. Choose one center per word. The balls are disjoint since the words differ on some collision component. Summing (4) bounds the lower probability from below by

$$
 2\nu(F)c\,4^n\exp(-nh-b n^p).
$$

This proves the stated odd limit and the even lower limit at least $h-b_\epsilon>h-\log 4$.

## 5. Entropy comparison and scope

For every invariant probability $\xi$ the run estimate gives

$$
 \int v\,d\xi \ \ge\ \xi(U^c)-1/n
$$

for every $n$. Thus lower-side qualifying measures are supported a.e. on uninterrupted alternating runs. Invariance then gives equal phase probabilities and forces $v=\sigma$ a.e. if the mean is at most zero. They are carried by $K$, and the largest entropy there is $\log 4$.

For the upper side one must also allow nonergodic mixtures. Here is a direct entropy bound accounting for them. For $\int v\,d\xi\ge2m$ one has $\xi(V^c)\le\epsilon$. The one-step partition entropy is at most $H_2(\epsilon)+\log 2+\epsilon\log M$ by first recording membership in $V$ and then the atom. This bounds the metric entropy by $b_\epsilon$. Thus the proposed variational expression equals the odd rate, even allowing mixtures.

This counterexample concerns the two-sided **at least** formulation of PC-14355. The lower endpoint of invariant averages is hit exactly, while the upper deviation is strictly feasible. No general large-deviation principle for open sets or theorem for thresholds strictly interior on both sides is refuted. [Demers, ICM 2022, §5(3)](https://faculty.fairfield.edu/mdemers/research/2022.02.22.Demers_ICM.pdf) asks more broadly about estimates. The particular equality tested here is from the problem card.
