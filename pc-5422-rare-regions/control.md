# Rare air regions in the canonical hard-sphere control

Denis Titov · Independent researcher

## 1. Statement and model

Use the flat three-torus of side $L$, in fixed microscopic units. Sample $N$ labeled centers with constant joint density on the set with minimum torus distance $\ge d>0$, where
$$
 N/L^3\longrightarrow \rho,\qquad 0<\rho<\sqrt{2}/d^3.
$$
Thus these are fixed-count equilibrium hard spheres. The upper restriction allows a face-centered cubic packing with a little clearance at a density strictly above $\rho$. No fluid phase, mixing rate or ensemble equivalence is assumed. The result concerns the uniform canonical measure, including its rare events. It does not identify a glass preparation protocol with that measure.

Periodically extend the seeds, form the Delaunay tetrahedra and join centroids of face-neighbor tetrahedra by straight bonds, as in [Liew et al., Sec. II](https://www.eng.yale.edu/caolab/papers/PRA11c.pdf). Give the bonds a fixed positive radius, with the material contained in their closed tubes, including endpoints. Use a bounded scalar dielectric $\varepsilon\ge1$ with air value one outside those tubes, permeability and vacuum speed one. The statements allow any fixed finite contrast. Generic local tetrahedra are nondegenerate almost surely. Periodic degeneracies from very large empty balls will be excluded on the high probability event used below.

**Theorem.** With probability tending to one there is a ball of air of radius at least $c(\log L)^{1/3}$, with $c>0$ independent of $L$. In particular for **every** Bloch phase the distance of each fixed positive angular frequency to the positive transverse spectrum is at most
$$
 \frac{\pi\sqrt{2/3}}{c(\log L)^{1/3}}
 \tag{1}
$$
for all sufficiently large $L$ on this event. The statement is simultaneous on any compact subinterval of $(0,\infty)$. No fixed common open gap survives in probability. Along any sequence tending to infinity, even without independence, the event of an eventual fixed positive-width gap has probability zero (use rational subintervals and the one-size bounds). This last assertion does not require an almost sure rate.

The conclusion also holds after rescaling each sample to a fixed **network vertex** density and using a fixed rod radius in those coordinates. The number $T$ of tetrahedra per cell is at least $N$ on the generic event, since each seed is incident to at least four tetrahedra and each tetrahedron has four vertices. Thus the scale factor $(T/(\rho_v L^3))^{1/3}$ for target density $\rho_v>0$ is bounded below. In the original units the required tube radius is at most a fixed constant. The air radius grows at least as stated in terms of the original side. The logarithmic rate also holds in terms of the new side because the number of possible tetrahedra is polynomial in $N$ on the event below. If the filling fraction tends to a prescribed value in this ensemble, the conclusion holds jointly with that convergence. Conditioning on a sequence of atypical filling fractions, or adjusting the graph by a relaxation that destroys the rare regions, requires a separate argument.

## 2. A uniform upper bound on the chance of a void

For all sufficiently large $L$, any given ball of radius $r$ sufficiently large and $r<L/5$ satisfies
$$
 \Pr(\text{no center in the ball})\le \exp(-c_0r^3).               \tag{2}
$$
Here and below constants can depend on the fixed densities and $d$. To see this, let $Z_k$ be the admissible volume of $k$ centers divided by $k!$ in the same torus and put $V=L^3$. For $j>0$,
$$
 Z_{N+j}/Z_N\le V^j N!/(N+j)!\le (2/\rho)^j .
$$
Place $m\ge c_1r^3$ disjoint small balls of common fixed volume $v>0$ inside the test ball, at mutual surface distances and distances from its exterior greater than $d$. Into a configuration with that void insert one center in each of any $j$ chosen small balls. The original configuration and the chosen subset are recoverable by deleting all centers in the test ball. Hence
$$
 Z_N\Pr(\text{void})\binom mj v^j\le Z_{N+j}.
$$
This uses unlabeled volume. In labeled coordinates the choices of inserted labels and their permutations cancel the factorial change. Take $j=\lfloor\theta m\rfloor$ with $0<\theta<\min(1/2,\rho v/4)$. Since $\binom mj\ge(m/j)^j$, (2) follows. In particular for a sufficiently large fixed $A$, with probability tending to one the *whole torus* has seed covering radius at most $A(\log L)^{1/3}$. Use (2) on a unit mesh with radius reduced by two and a union bound. Every Delaunay circumradius then obeys the same upper bound.

## 3. A planted sparse core without changing the count

We give details because an empty seed ball alone need not be empty of rods. Our construction controls long Delaunay bonds approaching from outside and allows strongly correlated hard spheres.

Partition the torus into $J^3$ equal cubes of side $h=L/J\sim b(\log L)^{1/3}$ by taking $J=\lfloor L/(b(\log L)^{1/3})\rfloor$. The constant $b>0$ will be small. Call a cube eligible when it contains between $M$ and $\rho' h^3$ centers, with $\rho<\rho'<\sqrt2/d^3$. We choose a fixed $M$ below. A fixed positive fraction obeys the upper bound by total count. For any fixed $M$, place $M$ disjoint balls of radius $c_M h$ inside each cube. A count below $M$ implies a void in at least one of them. By (2) and Markov's inequality the fraction below $M$ tends to zero in probability. Thus with high probability at least $\eta J^3$ cubes are eligible for some $\eta>0$.

Here is a conditional event in one eligible cube, centered at $o$. Choose a small constant $\alpha<1/8$ such that the complement of $B(o,\alpha h)$ in the cube can accommodate density $\rho'$ per *whole* cube with fixed clearance. This is possible by using a slightly diluted face-centered cubic lattice of density $\rho''>\rho'$ with $\rho''(1-4\pi\alpha^3/3)>\rho'$. Set $\delta=\alpha/100$. Choose a fixed integer $q$ with $\sqrt3/q<\delta/4$ and set $M=q^3$. Require:

1. One center in a small fixed-radius ball at each of the $q^3$ grid subcube centers. These form a $\delta h$-net of the cube.
2. All remaining centers in distinct small balls about fixed lattice sites outside $B(o,\alpha h)$, with all the little balls lying outside that core. Choose sites with clearance from the grid balls and cube walls.

In both steps the little balls have a common volume $v_0>0$ small enough that every placement obeys the hard core even for arbitrary exterior admissible data. The number of available lattice sites is at least $\rho''(1-4\pi\alpha^3/3)h^3-O(h^2)-O(M)$. Indeed only a bounded-width boundary layer and fixed-radius neighborhoods of the $M$ grid sites need be discarded. Use a prescribed subset for each count. For any eligible count $k$, the conditional probability given that count and exterior is at least
$$
 k! (v_0/h^3)^k\ge \exp(-C_0 h^3).                             \tag{3}
$$
The numerator counts all bijections to the little balls. The denominator bounds the volume of allowed placements from above. Use $k!\ge(k/e)^k$ and boundedness below of $x\log(v_0 x/e)$ on $0\le x\le\rho'$. Crucially $C_0$ is independent of $b$ and of the size of the exterior region tested next. Choose $b$ so small that $C_0 b^3<2$.

## 4. Simultaneous control of the surroundings

Choose a fixed $K\ge 1$ so large that $Kh>A(\log L)^{1/3}$ eventually. Call a cube surrounded if *every other cube* within center distance $20Kh$ has a $\delta h$-net of seeds. The expected fraction of cubes failing this is $o(1)$ by (2). Indeed use one ball of radius $h/(4q)$ within each grid subcube of each neighbor, and a union bound over a fixed number depending on $K,q$. No independence was used.

Color the cube centers deterministically with a bounded number $D=D(K)$ of colors so that centers of a common color have pairwise torus distance greater than $50Kh$. A greedy coloring works by bounded degree. Reveal only counts and select a color with most eligible cubes. Reveal the configuration in every other color. Whether a selected cube is surrounded is now known. With probability tending to one at least $\eta J^3/(2D)$ selected cubes are both eligible and surrounded. Indeed with high probability the total number of failures in the whole partition is below this number by Markov's inequality. This counting argument bounds the probability of an event measurable in the revealed data. It imposes no extra conditioning on unrevealed positions.

Given the revealed data, positions in the selected cubes are independent under the canonical law: their counts are fixed, their mutual distances exceed $d$, and the remaining hard constraints factor by cube. One may also condition on the label sets. The probability that none of the indicated cubes realizes (3) is bounded by
$$
 \exp\left[-\frac{\eta J^3}{2D}\exp(-C_0 h^3)\right]=o(1).
$$
Intersect the resulting success event with the global covering bound from Section 2 by a union bound **after** this step. In particular we have not conditioned (3) on a global covering event.

## 5. From seeds to material and spectrum

In the successful cube there are at most $M$ seeds in the core. Every point of $B(o,15Kh)$ is within $\delta h$ of a seed by the nets. All Delaunay radii are at most $Kh$. Use local lifts to Euclidean space, valid since $Kh=o(L)$. Suppose a centroid segment meets $B(o,\alpha h/2)$. Its two tetrahedra have circumradii $r_1,r_2$ and a common vertex. Hence the segment length is at most $2r_1+2r_2\le4Kh$, and both circumcenters are within $\alpha h/2+5Kh$ of $o$. Their empty circumballs and the nets imply $r_i\le\delta h$. Repeating the length estimate, the segment endpoints are within $\alpha h/2+4\delta h$ and all tetrahedron vertices within $\alpha h/2+6\delta h<\alpha h$ of $o$. Thus at most $F=\binom M4^2$ such segments occur, each of length at most $4\delta h$. This intentionally loose bound is independent of $L$.

Choose a fixed $0<\gamma<\alpha/16$ so small that
$$
 F\left(4\pi\delta(2\gamma)^2+\tfrac{4\pi}3(2\gamma)^3\right)
   <\tfrac{4\pi}3(\alpha/4)^3 .
$$
The $2\gamma h$-tubes about these segments cannot cover $B(o,\alpha h/4)$. Other segments cannot reach this ball with that thickening. At an uncovered point the ball of radius $\gamma h$ is air once the physical rod radius is less than $\gamma h$. This proves the material assertion. Formula (1) follows from the supported vacuum test in [maxwell.md](maxwell.md).

These constants are asymptotic. The bound makes **no** prediction that a typical experimental cell of side ten spacings already contains the required rare region.
