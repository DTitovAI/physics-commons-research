# Finite directional lists in the marked tail of a ballistic disk gas

Denis Titov · Independent researcher · [PC-674](https://openrsi.foundation/openrsi-physics/#commons/p/PC-674)

## 1. Necessary conditions

Assume the gas of [Benjamini, Shamov and Weiss](https://arxiv.org/abs/2605.23575v2) exists, with the conventions of PC-674. The random initial configuration $\Xi$ consists of pairs $(x,v)$ in the plane times velocity space. Each pair moves to $(x+tv,v)$, with $m\le |v|\le M$ and $m>0$. Positions of distinct particles stay at least one apart at all times. All velocity **vectors** are distinct almost surely. The law is stationary in space and time, isotropic and ergodic under spatial translations.

Consider any **atom of the speed law**, that is, a fixed speed $s$ with positive intensity $\lambda_s$ of particles having $|v|=s$. Other speeds can have any distribution. Call the restriction to this circle $\Xi_s$. Its intensity measure is
$$
      d\Lambda_s(x,v)=\lambda_s\,dx\,d\nu_s(v),
$$
where $\nu_s$ is uniform probability on the velocity circle $V_s$. This follows from translations and rotations. Packing makes the intensity finite. In the single-speed case nonemptiness makes it positive.

Let $\mathcal T$ be the intersection over integers $R\ge1$ of the completed sigma fields of the marked configuration outside the initial ball $B(0,R)$. The following are necessary conditions.

1. For every bounded Borel $f$ of bounded spatial support,
$$
 \operatorname{Var}\sum_{(x,v)\in\Xi_s} f(x,v)
            \ \le\ 2\int |f|^2\,d\Lambda_s.                     \tag{1}
$$
2. For each bounded window there is a $\mathcal T$-measurable **finite** list of finite expected size containing all its speed-$s$ velocities. The list can even use just the tail of $\Xi_s$. In particular that tail is nontrivial. The conditional mark law at an occupied small window, restricted to speed $s$, is supported on a finite set. A single distant annular observation gives a bounded expected number of intervals of width $O(1/R)$ containing the possible directions at resolution $1/R$. Section 3 gives a matching order for the probability of an empty test strip.
3. In two samples drawn independently conditionally on $\mathcal T$, any speed-$s$ trajectory in one and **any** differently moving trajectory in the other stay at distance at least one at all times, almost surely. One may instead use the tail of $\Xi_s$ if testing only cross pairs both of speed $s$.

Thus a law with trivial marked tail cannot have even one atom of its speed distribution. This is a partial result. Spatial ergodicity does not imply tail triviality. No exclusion of all possible single-speed laws, or construction of a gas, follows.

[Soga, #105](https://github.com/OpenRSI-Foundation/physics-commons/issues/105) proved exterior singularity and a two-window lower bound. [My #962](https://github.com/OpenRSI-Foundation/physics-commons/issues/962) proved countable lists, even with sparse sector sampling, allowing general speeds. Neither replacing a countable list by a list of bounded expected size nor passing to an intersection of completed sigma fields follows just by taking the observation radius to infinity in those conclusions. Here the additional hypothesis for the observed population is the speed atom. The new lists use full marked observations at that speed.

## 2. Bounding variance by spectral multiplicity

For $a\in\mathbb R^2,t\in\mathbb R$ use the measure-preserving action sending $(x,v)$ to $(x+tv-a,v)$. On mean-zero $L^2$ take its joint spectral resolution with multiplier $\exp(i(k\cdot a+\omega t))$. This uses the spectral theorem for a strongly continuous unitary representation of an abelian group. The action on configurations is continuous in the vague topology under the velocity bound. Bounded continuous functionals are dense in $L^2$, giving strong continuity. Spatial ergodicity removes the whole set $k=0$ on this subspace.

Suppose $f$ vanishes off a closed arc $J$ of $V_s$ in the mark variable. The centered linear statistic has spectral support in
$$
             \{(k,\omega):\omega+k\cdot v=0
                                \text{ for some }v\in J\}.     \tag{2}
$$
To see this, integrate its translates against a Schwartz function $\psi(a,t)$ whose transform with the positive exponential convention is supported off (2). The mean term vanishes. For a fixed point with $v\in J$ the integral of $f(x+tv-a,v)$ vanishes: in the variable $b=a-tv$, the function $\int\psi(b+tv,t)\,dt$ has spatial transform $\widehat\psi(k,-k\cdot v)=0$. Interchange with the point sum is justified by the uniform packing bound on translates of the spatial support at every time. Smooth compact frequency cutoffs in the open complement prove (2).

First take $f$ supported on finitely many disjoint closed arcs with positive gaps between them, as a sum of its restrictions $f_j$. At $k\ne0$ a line intersects a circle in at most two points. Thus the spectral supports of the centered statistics overlap at most twice. Partition frequency space according to which supports occur. On each part apply $\|u+v\|^2\le2(\|u\|^2+\|v\|^2)$ to the spectral projections, and add by orthogonality. Hence
$$
 \operatorname{Var}\sum_{\Xi_s} f
 \ \le\ 2\sum_j \operatorname{Var}\sum_{\Xi_s} f_j
 \ \le\ 2\mathbb E\sum_j\left|\sum_{\Xi_s} f_j\right|^2 .       \tag{3}
$$
The same holds for a finite half-open arc partition by shrinking to closed subarcs and passing to the limit. Endpoints have zero intensity, and the bounded count gives $L^2$ convergence.

Now let the mesh tend to zero. In the bounded spatial support there are finitely many particles. Their velocities are distinct, so eventually no two belong to one arc. The last sum inside the expectation then equals $\sum_{\Xi_s}|f|^2$. Dominated convergence and the intensity formula prove (1). This step uses distinctness in a bounded window only and requires no uniform angular separation. The proof would break down on replacing a circle by an annulus, since (2) then has no analogous twofold bound.

## 3. What one annulus reveals

Fix a trial velocity $u\in V_s$ and $0<b<1$. Count speed-$s$ particles $(y,w)$ with
$$
 |w-u|\ge s,\qquad
 y=\tau(u-w)+z\,e^\perp(u-w),\qquad
            T\le\tau\le2T,\quad |z|<b .                         \tag{4}
$$
Here $e^\perp(d)$ is a unit normal to a nonzero vector $d$. Denote the count by $N_T(u,b)$. The strip is in the annulus $sT\le |y|\le4sT+b$. At time $\tau$ the trajectory is within $b$ of $\tau u$. Its mean is
$$
  m_T=2bT\lambda_s\int_{|w-u|\ge s}|w-u|\,d\nu_s(w)
      = (4\sqrt3/\pi)\, b\,s\,\lambda_s T.                      \tag{5}
$$
Indeed the area at fixed $w$ is $2bT|w-u|$ and the allowed relative angles range from $\pi/3$ to $5\pi/3$. From (1) and Chebyshev,
$$
               \Pr(N_T(u,b)=0)\le 2/m_T.                       \tag{6}
$$
For the converse choose $a,c>0$ with $2a<1$ and $a+2c+b<1$. A true disk starting within $a$ of the origin with velocity of arc distance at most $c/T$ from $u$ would forbid every point in (4), by the triangle inequality at time $\tau$. It cannot itself be counted there for large $T$. The probability of such a disk equals its expected number, since the window fits at most one. Thus for all sufficiently large $T$,
$$
               \Pr(N_T(u,b)=0)\ge\lambda_s a^2 c/(sT).         \tag{7}
$$
In particular (6) has sharp order. No spatial independence was assumed.

Use an equally spaced grid of $\lceil\pi s T/c\rceil$ directions on $V_s$. Every velocity is within arc distance $c/T$ of one grid point. Retain a grid point precisely when (4) is empty, and report its arc of radius $c/T$. Every true velocity at speed $s$ in the initial $a$-window is covered, and (6) bounds the expected number of reported arcs by
$$
         \frac{2\lceil\pi s T/c\rceil}{(4\sqrt3/\pi)b s\lambda_s T}. \tag{8}
$$
Translation gives the same assertion for any fixed window center.

## 4. Uniform control after erasing any bounded region

For a center $q$ and clearance $0<d<1$ define
$$
 K_R(q,d)=\{v\in V_s:\ |y+t(w-v)-q|\ge d
            \text{ for every }(y,w)\in\Xi,\ |y|>R,\ t\ge0\}.
$$
One may also test only $(y,w)\in\Xi_s$. In either version these are compact random sets increasing in $R$. Use rational times by continuity. For measurability, enumerate the countable exterior by bounded shells and spatial coordinates. For any fixed compact subset of $V_s$, intersection with the constraints is nonempty iff every finite subsystem is feasible on that compact set. Feasibility of a finite subsystem follows measurably by maximizing the minimum of continuous margins over a countable dense subset of the compact set. For testing open subsets of the circle take a countable exhaustion by compact sets.

Choose $b,c>0$ such that $b+2c<d$. With the detector (4) translated by $q$, every member of $K_R(q,d)$ is covered by the retained arcs whenever $sT>|q|+R$. Indeed a counted particle at a neighboring grid velocity would pass within $b+2c$ of the trial line. If $K_R$ has $k$ distinct elements, all sufficiently fine covers must have at least $k$ arcs. By Fatou along integer $T$ and (8),
$$
 \mathbb E\,\#K_R(q,d)\le
              \frac{\pi^2}{2\sqrt3\, b c\,\lambda_s}.           \tag{9}
$$
This holds for every $R$, with the same constant. It is essential to take the fine-mesh limit at each fixed $R$ before enlarging the hole in the data.

By monotone convergence $K_\infty(q,d)=\bigcup_{R=1}^\infty K_R(q,d)$ is finite almost surely with the same expectation bound. It equals the union starting from **any** later integer and is thus measurable in the corresponding completed tail, including as a finite list ordered by angle. For example one can test hits on a countable base of arcs by these unions and recover each point of the finite set by shrinking arcs. A disk initially within $1-d$ of $q$ has velocity in this list if its speed is $s$, since its own starting point can be excluded and the other disks stay at least one away. Finitely many such windows cover any bounded region.

If the speed-$s$ marked tail were trivial its finite lists would be deterministic almost surely. This contradicts positive intensity with diffuse directions in a small disk. More quantitatively, conditioning on occupancy by a speed-$s$ particle in a disk of radius $a<1/2$ and using $d<1-a$, the index of its velocity given the list has entropy at most
$$
 \log\left(\frac{\pi^2}{2\sqrt3\,bc\,\lambda_s^2\pi a^2}\right)
$$
in nats, by (9), the occupancy probability $\lambda_s\pi a^2$ and Jensen. In particular, under this occupancy conditioning the joint law of the list and velocity is singular with respect to the product of its marginals. The velocity has a diffuse marginal and belongs to the finite list almost surely.

## 5. A constraint on independent redraws over the tail

Take the coupling obtained by drawing $\Xi^1,\Xi^2$ independently from the same conditional law given $\mathcal T$. The marked configuration space is standard Borel, and one may use a countably generated representative of the tail modulo null sets by separability of $L^2$. The coupling is invariant under simultaneous translations and free evolution. Indeed the tail is preserved as a sigma field by each of these invertible maps, since they move positions a uniformly bounded distance at each fixed time and shift. Conditional expectation onto it commutes with the action. Expectations of products in the coupling are integrals of products of those conditional expectations.

Almost surely the samples have the same $K_\infty(q,d)$ simultaneously at all rational centers and rational $0<d<1$, using the tests against all marks. Fix a speed-$s$ tag $(x,v)$ in the first and a rational $0<\ell<1$. Choose rational $q,d$ with
$$
                  \ell+|q-x|<d<1-|q-x| .
$$
The tag puts $v$ in the common list. In the second sample all but finitely many trajectories therefore stay at least $\ell$ away from this tag for every positive time. Of the remaining finitely many, each one with $w\ne v$ eventually leaves this neighborhood forever. This last assertion uses a separate exit time per trajectory, without a gap between distinct velocities.

To pass from eventual separation to separation at every time, take the spatial Palm law of the coupling at a first-sample speed-$s$ tag. The preceding eventual assertion passes to this law by stationarity and the intensity formula applied to bad tags in bounded windows. It is invariant under advancing both samples and recentering on the advanced tag. Indeed summing a tagged test over tags whose advanced positions are in a unit-area window gives $\lambda_s$ times its original Palm expectation by stationarity. In the initial Campbell integral the spatial variable occurs in the window indicator at $x+tv$. Its integral is one at every $v$, giving $\lambda_s$ times the moving-frame Palm expectation. This is the tagged-flow argument of [#962](https://github.com/OpenRSI-Foundation/physics-commons/issues/962) on the coupled system.

The indicator of an unequal-velocity visitor from the second sample within distance $\ell$ of the tag thus has constant expectation in time, yet tends to zero almost surely. Its expectation is zero. Apply this to all rational times, including negative times by invariance, and to rational $\ell<1$. Continuity of every pair distance and Campbell's formula give the stated separation for every tag and all real times. Using the speed-$s$ tail and speed-$s$ tests throughout proves the restricted version.

Equal velocities across the two samples cannot be excluded by this argument. In particular an unchanged trajectory may occur in both. Sharing the same finite list also does not imply choosing the same entry. This is a restriction on conditional resampling, not a uniqueness theorem.
