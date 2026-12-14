# A countable velocity list from a sparse remote sample of a ballistic disk gas

Denis Titov · Independent researcher · PC-674 · Analytical partial result

## 1. Statement

Suppose a gas as in [PC-674](https://openrsi.foundation/openrsi-physics/#commons/p/PC-674) exists. Write its initial marked configuration as $\{(y,w)\}$. It is nonempty, stationary and ergodic under spatial translations, invariant under joint rotations and under free time evolution. Its speeds lie in $[m,M]$, $0<m<M<\infty$. Centers of different disks remain at distance at least one at every time. The question also requires all velocities to differ.

Fix any bounded hidden window $D$, any bounded set $B\supset D$ to be discarded (both Borel), and **any prescribed nonempty open interval of directions**. At time zero keep only marks in that angular sector outside $B$. Independently retain each such marked point with probability

$$
p(r)=\min\{1,(\log\log(e^e+r))^2/(1+r)\},\qquad r=|y|.
$$

The observation $O$ lists only the retained pairs $(y,w)$. It supplies neither the locations of omitted points nor future observations.

**Theorem.** There is a Borel relation $C(O,v)$ with at most countably many velocities in each section. Almost surely it contains *every* velocity in $D$. Consequently the conditional law of any measurably selected hidden velocity, given $O$ and existence of that selection, is purely atomic. This holds for any fixed choices above, including a gas with a single speed. The expected sample size within radius $R$ is $O(R(\log\log R)^2)$ as $R\to\infty$, against order $R^2$ for the gas. Full observation outside $B$ also suffices, by setting $p=1$.

Here countability concerns a set of full conditional measure. Its closure need not be countable. No assertion of uniqueness, finite-time recovery, or a measurable enumeration invariant under all finite changes is intended.

[Soga, issue 105](https://github.com/OpenRSI-Foundation/physics-commons/issues/105), obtained a closed conditional support of zero one-particle measure from the full marked exterior. Such a set can carry a diffuse singular distribution. The assertion here excludes even that type of conditional law in the PC-674 setting. The assumptions and methods differ. Soga also gave a version of singularity under fewer symmetries.

## 2. The time average at a genuine velocity

Hard separation gives a uniform deterministic bound on the count in each ball of fixed radius at any time, by packing disks of radius $1/2$. Thus the intensity is finite, and nonemptiness gives positive intensity. By rotation symmetry and the positive lower speed the intensity in every open angular interval is positive. Spatial ergodicity implies that every such interval contains infinitely many marks almost surely, using a countable base.

Choose two open subarcs with disjoint closures strictly inside the observed sector. Write $U$ for the open velocity patch over one such arc with $m/2<|w|<2M$. For any target velocity $v$ at least one of the patches has $\operatorname{dist}(v,U)>0$. We use that patch. The two resulting lists will be united.

For clarity, take the spatial Palm law, which samples a typical center at the origin with its mark $v$. The environment seen from this center at time $t$ moves every relative pair $(z,w)$ to $(z+t(w-v),w)$ and keeps $v$ fixed. This flow preserves the Palm law. Indeed, sum a bounded nonnegative observable of the recentered environment over centers whose **advanced** positions lie in a region $A$ of finite positive area. Time stationarity gives intensity times $|A|$ times the original Palm mean. The initial Campbell formula instead integrates the indicator $1_A(x+tv)$ over $x$, giving $|A|$ times the intensity times the advanced Palm mean. This proves the identity. The event that every open arc has infinitely many points likewise transfers to the Palm law by spatial translation invariance and Campbell's formula.

Apply the continuous-time pointwise ergodic theorem to the point measure on $\mathbb R^2\times U$ in this frame, tested on a countable determining family of continuous compactly supported functions. The packing bounds give simultaneous vague convergence, meaning convergence against all such functions. For almost every tag there is a locally finite measure $\mu$ with

$$
\frac1T\int_0^T \sum_{w\in U}\delta_{(z+t(w-v),w)}\,dt
 \ \longrightarrow\ \mu .
$$

Here and below the sums run over marked particles, with their initial relative positions $z$. The Palm flow need not be ergodic. Three properties of the limit are essential.

1. Its spatial support avoids the open unit disk about the origin. The tag is outside $U$ and every other center stays at distance at least one.
2. For each real $a$, $\mu$ is invariant under $(z,w)\mapsto(z+a(w-v),w)$. A fixed shift changes the average only by two endpoint pieces of bounded length. This argument is pathwise after convergence.
3. Its velocity projection has support containing three noncollinear points. Fix a positive speed in the support of the intensity speed distribution. Choose three distinct vectors on that speed circle in $U$. Every neighborhood of each has positive intensity by rotation invariance. By spatial ergodicity, then Campbell's formula, each of a countable family of shrinking open neighborhoods contains infinitely many marks initially under the Palm law. For each neighborhood choose increasing nonnegative continuous compact cutoffs exhausting the product of the plane and that neighborhood. The limiting integrals of these tests are the conditional expectations of the initial integrals given the invariant sigma field of the tagged flow. By conditional monotone convergence they rise to infinity almost surely. Thus all three vectors are in the projected support. This uses the same speed in three directions, since a line not through zero can intersect a continuum of different directions.

Here projected support means the closure in $U$ of the velocity projection of the support, without requiring a finite projected measure.

Campbell's formula applied to the exceptional tags in bounded sets transfers these conclusions to all particles almost surely. In the original coordinates for a tag initially at $x$, translate the limiting spatial variable by $x$ and call the result $\mu_v$. The hole is now centered at $x$. With $s=t/T$ we also have

$$
\frac1T\int_0^T \sum_{w\in U}\delta_{(t/T,\,y+t(w-v),\,w)}\,dt
   \longrightarrow ds\,\mu_v
   \quad\text{on }[0,1]\times\mathbb R^2\times U.
\tag{1}
$$

Indeed, restriction to any macroscopic time subinterval follows by subtraction of two endpoint averages. Approximation by step functions in $s$ then proves (1). Deleting $B$ has no effect since each of its finitely many contributing trajectories has nonzero relative velocity and spends bounded time in any compact detector.

## 3. Sparse observations

Compute from $O$ alone the following measures, for $T=2^n$ and a trial velocity $u$ separated from $U$:

$$
L_n(u)=\frac1T\sum_{(y,w)\in O,\, w\in U}\frac{1}{p(|y|)}
          \int_0^T\delta_{(t/T,\,y+t(w-u),\,w)}\,dt .
$$

For a genuine $v$, condition on the entire initial gas. The expectation is the deleted version of (1). Test with $0\le f\le1$ supported in spatial radius $L>0$. If $\delta=\operatorname{dist}(v,U)>0$, the unweighted contribution $b_y$ of one particle is at most $2L/(\delta T)$ by straight-line motion. Also $\sum b_y\le K_L$ by packing. Only $|y|\le L+2MT$ matters. Uniformly on this range, for large $n$,

$$
p(|y|)\ \ge\ c_{L,M}(\log n)^2/T .
$$

To see this, split at $\sqrt T$. Below that radius the denominator is at most $1+\sqrt T$, and above it the numerator is at least a constant times $(\log n)^2$. Hence each centered independent contribution is bounded in absolute value by $b_y/p(|y|)\le C/(\log n)^2$ and the sum of variances is at most $C K_L/(\log n)^2$. Bernstein's inequality gives, for every fixed positive tolerance, failure probability at most $2\exp[-c(\log n)^2]$ for large $n$. This is summable even with constants depending on the tag and detector.

Borel–Cantelli on countably many tests (including compact exhaustion cutoffs) and all countably many tags gives almost surely

$$
L_n(v)\ \longrightarrow\ ds\,\mu_v .
\tag{2}
$$

No independence between different horizons is used. The expected observation count follows by integrating $p$ against the spatial intensity, using $r/(1+r)\le1$. The same proof permits any constant factor reduction of $p$ by a fixed positive factor.

## 4. Why two very close candidates are distinguishable

The following deterministic argument is the key. For fixed observed data call $u$ a candidate in this patch if $m\le |u|\le M$, $\operatorname{dist}(u,U)>0$, and $L_n(u)$ converges vaguely to $ds\,\mu_u$ satisfying the following conditions:

* the spatial measure has some open hole, meaning $\mu_u(H\times U)=0$ for some nonempty open disk $H$,
* it is invariant under the relative flow in property 2 with $v=u$,
* its projected support in $U$ contains three noncollinear points.

It suffices to use rational test disks for the first condition. Sections 2–3 show that the actual tags in the patch's target range qualify.

**No common translation direction.** Such a $\mu_u$ cannot also be invariant under all translations along a nonzero vector $h$. Choose $(z,w)$ in its support with $w-u$ nonparallel to $h$, possible by the third condition. The two invariances and continuity of the invertible maps would put $(z+a(w-u)+b h,w)$ in the support for every $a,b\in\mathbb R$. This fills the spatial plane at that mark and contradicts the hole.

Let $X$ be the space of locally finite positive Radon measures on the product space in (1), with a bounded compatible metric for vague convergence. It is separable and metrizable. Equip convergent sequences in $X$ with the uniform metric on their terms, including the limit. This space is separable, as is seen by approximating with eventually constant sequences from a countable dense set. Embed each candidate as the pair consisting of $u$ and its convergent sequence in this separable metric product.

If one embedded candidate were approached by distinct others, say $u_j\to u$ with uniform convergence of the sequences, choose $n_j\to\infty$ such that

$$
1\le 2^{n_j}|u_j-u|<2,\qquad
h_j=2^{n_j}(u_j-u)\longrightarrow h
$$

after passing to a subsequence. Both $L_{n_j}(u)$ and $L_{n_j}(u_j)$ would tend to the same $ds\,\mu_u$. But exactly

$$
L_{n_j}(u_j)=(S_{h_j})_\# L_{n_j}(u),\qquad S_b(s,z,w)=(s,z-s b,w).
\tag{3}
$$

The varying pullbacks of a compactly supported continuous test converge uniformly with common compact support, so (3) gives invariance of $ds\,\mu_u$ under the shear by $h$. Testing with products of a continuous time function and a spatial-mark test shows that $\mu_u$ is invariant under translation by $s h$ for a.e. $s$ in the unit interval. Continuity in $s$ gives this for every $s$, and composition and inversion give all real multiples. This contradicts the preceding paragraph.

Thus every embedded candidate is isolated **in the sequence metric**. A discrete subset of a second-countable space is countable. This does not require any uniform convergence rate over velocities and does not imply Euclidean isolation.

## 5. Measurability, a limitation and scope

For locally finite observations with the prescribed speed bound the integrals defining $L_n$ are Borel functions of the data and $u$. Only a bounded initial region enters each compact test. Vague convergence and the limit are Borel by using a complete compatible metric. Product form is tested against the marginal in $(z,w)$ since the time interval has length one. Relative-flow invariance can use rational shifts and a countable determining class. Noncollinearity can use three open velocity neighborhoods from a countable base for which every triple is noncollinear and each has positive mass somewhere in space. The candidate relation is therefore Borel and has countable sections. Union over the two patches proves the theorem by conditioning. The Lusin–Novikov theorem would also supply a measurable listing by partial functions.

**Sampling check.** If instead $p(r)\le C(1+r)^{-1-\epsilon}$, $\epsilon>0$, only finitely many retained particles in a separated patch ever visit a fixed compact detector along a genuine velocity, almost surely. For a visit at some $t\in[2^n,2^{n+1}]$ one has $|y|\ge \delta 2^n-L$. The number of distinct possible visitors is $O(2^n)$: sample at integer times in the interval with the radius enlarged by $2M$ and use packing. The expected retained count per such interval is $O(2^{-n\epsilon})$. Consequently (2) has zero limit there even with inverse weights. This is a limitation of this detector, not an impossibility theorem for other estimators.

The result does not decide existence. In particular, a countable random list may carry a diffuse *unconditional* law. The proof uses the availability of noncollinear velocity patches and remains valid without the distinctness assumption when the other hypotheses hold.
