# The stable endpoint of an ordered exponential interaction

This proves Theorem B of [the main note](proof.md) independently of the planar Gaussian comparison. We allow $d=2,3$. All configurations are free. The conclusion at zero integral concerns actual local limits at arbitrary positions, including exceptionally chosen particles.

## 1. Binding and finite configurations

A bounded-below continuous radial potential on $(0,\infty)$ tending to zero through strictly negative values has minimizers for every count under either of the following additional hypotheses. At zero it tends to positive infinity, or it has a finite continuous extension with strictly negative right derivative. Assume $C^1$ regularity away from zero. In the finite-core case first allow coincidences. Induct on the count. For every split into smaller clusters their attained minima give a strictly better combined trial than their sum by placing the clusters at large finite separations. From any minimizing sequence extract a subsequence with all mutual distances convergent in the extended half-line. If some diverge, the groups at bounded mutual distance contradict strict binding. Otherwise translate one particle to the origin and use compactness. In the singular case collisions are excluded by energy. In the bounded case moving one particle at a multiple site by either sign of a small vector has a strictly negative mean first-order cost from its coincident partners, while the mean first variation of every other distance contribution vanishes. Thus a minimizing configuration is simple. This also proves the finite-attainment statement in Theorem A, since sufficiently small (2) preserves the core property. In (2) bounded second derivative gives a continuous one-sided derivative at zero.

For the sums in (1), positive coefficients occur at faster decay rates. Therefore $\sum c_j\lambda_j>0$, $V'(0)<0$, and the slowest negative term dominates at large distances. The ratio of positive to absolute negative contributions in $-V'(r)$ decreases strictly from above one to zero. Hence there is a single attractive minimum.

## 2. Stability and the limiting energy

Write $V(x)=V(|x|)$ and use $\widehat V(k)=\int e^{-ik\cdot x}V(x)\,dx$. The exponential transform, obtained for instance from the Gaussian integral in §2 of the main note, gives
$$
 \widehat V(k)=C_d\sum_j\frac{c_j}{\lambda_j^d}
 (1+|k|^2/\lambda_j^2)^{-(d+1)/2},
 \qquad C_d=|\mathbb S^{d-1}|\Gamma(d).
$$
For $k\ne0$ the last factor is strictly increasing in the rate. With the ordering of signs, if $I_d\ge0$ then $\widehat V(k)>0$ away from zero. Since the transform is integrable, for $\rho_X=\sum_{x\in X}\delta_x$,
$$
 2E_V(X)+N V(0)=(2\pi)^{-d}\int \widehat V(k)|\widehat\rho_X(k)|^2\,dk.           \tag{1}
$$
This gives stability, with strict positivity of (1) for each nonempty finite set. If $I_d<0$, first take the spacing $h$ of a cubic lattice small and then a large finite patch. Riemann summation gives $h^d\sum_{z\in\mathbb Z^d}V(hz)\to C_d I_d<0$. At fixed $h$, patch energy per particle tends to the half sum omitting zero, by absolute summability. No linear lower bound can hold.

At $I_d=0$ use instead
$$
 \sum_z V(hz)=h^{-d}\sum_{n\ne0}\widehat V(2\pi n/h)=O(h).
$$
Poisson summation here follows by periodizing the continuous exponentially decaying function. Its sampled Fourier coefficients are absolutely summable by the $O(|k|^{-d-1})$ bound, so the Fourier series represents the periodization. For each fixed $h$ one can realize the patch limit for every large count by starting with the smallest enclosing cubic grid of sufficient count and deleting excess boundary particles. There are $O(N^{1-1/d})$ deletions, each with absolute interaction bounded by a constant depending only on $h$. Taking $N$ large and then $h$ small proves the energy claim.

In the remainder assume $I_d=0$. The energy limit alone would not exclude a crystalline island selected at exceptional centers.

## 3. Tightness of the external interaction at any proposed limit

Suppose that for a sequence of exact minimizers $X_n$ translated arbitrarily, $|X_n|\to\infty$, the counting measures converge vaguely to a nonempty counting measure $Y$ with uniformly bounded unit-ball counts. For each fixed radius $R$ and fixed center $y$ the limsup of the counts in $B_R(y)$ is bounded by $C_R$ independent of $y$, by using a continuous cutoff in a slightly larger ball. The index at which the bound applies may depend on $y$. Each limit atom, with multiplicity, is approached by that many particles by testing disjoint small balls with atom-free boundary.

Put $\lambda=\lambda_1$. The radial Laplacian $L(r)=V''(r)+(d-1)V'(r)/r$ tends to $-\infty$ at zero, is bounded above, and is at most $-c e^{-\lambda r}$ for sufficiently large $r$. The last inequality also holds for $V$ with possibly different constants. At each particle $x_i$ of a finite minimizer the Hessian trace in its own variables gives
$$
 \sum_{j\ne i} L(|x_i-x_j|)\ge0.
$$
Apply this to a sequence of particles approaching any one limit atom. All positive contributions come from a fixed-radius ball and have uniformly bounded total in the limsup. Thus no two such particles can approach distances below a fixed separation $\sigma>0$ in the limit, and their sums of $e^{-\lambda|x_i-x_j|}$ are bounded in the limsup. The constants are independent of the chosen atom. In particular $Y$ is simple and separated.

Fix one such tagged sequence. Its potential from the other particles is bounded below by $-C$ since $|V(r)|\le C' e^{-\lambda r}$. Moving the tagged particle to any fixed $y$ cannot decrease the energy, with coincidences allowed by continuity. The new potential is also bounded below by $-C$, whereas its near part is bounded above using $C_R$. The negative tail thus gives
$$
 \limsup_n \sum_{x\in X_n} e^{-\lambda|x-y|}\le C_*
$$
for each fixed $y$, with the same constant for all such centers. Including the tagged particle costs at most one.

Use a finite net of unit directions $v$ such that each unit direction has scalar product at least $4/5$ with one of them. If $|x|\ge4R$ and $v$ is chosen for $x/|x|$, squaring gives $|x-Rv|\le |x|-R/2$. Apply the last estimate at the finitely many fixed points $Rv$ and sum. For each $R>0$,
$$
 \limsup_n\sum_{x\in X_n,\ |x|\ge4R}e^{-\lambda |x|}\le C'_*e^{-\lambda R/2}.     \tag{2}
$$
Consequently interactions with bounded sets have tight tails. This passage is important because a bound at just the tagged particle would permit mass escaping to infinity with nonvanishing interaction.

## 4. Two contradictions by finite replacement

If $Y$ is finite, follow all its particles in $X_n$. Their original cross energy with the remainder tends to zero by (2) and local convergence. For each large $n$ rigidly relocate the selected cluster next to the nonempty remainder. From sufficiently far away translate it until the first time the minimum cross distance equals a fixed $R_0$ beyond which $V$ is strictly negative, including at $R_0$. This gives cross energy at most $V(R_0)<0$ with no internal change, a contradiction.

Otherwise $Y$ is infinite. Any finite subset can be replaced by any other fixed set of the same count without decreasing its internal plus cross energy. To see this follow the corresponding particles of $X_n$, make the proposed replacement there, and pass to the limit on balls with atom-free boundaries, then use (2). No subtraction of two infinite total energies is involved.

For every finite subset $A$ of $Y$ there is a uniform gain over the diagonal bound,
$$
 E_V(A)\ge(-V(0)/2+\kappa)|A|,\qquad\kappa>0.                              \tag{3}
$$
Indeed choose a nonnegative smooth radial frequency bump supported on $1<|k|<2$ with inverse transform $g$ normalized by $g(0)=1$. The function $g$ decreases rapidly in absolute value in the sense of Schwartz bounds. Uniform separation and shell counting give $\sum_{y\in Y,\,y\ne x}|g(K(x-y))|\le 1/2$ for all $x\in Y$ when $K$ is sufficiently large. Fix this $K$. On the compact annulus the strictly positive transform of $V$ dominates a positive multiple $c$ of $K^{-d}\widehat g(k/K)$, and the comparison holds everywhere since the latter is zero elsewhere. Apply (1) to get (3) with $\kappa=c/4$.

Write $n(L)=|Y\cap B_L|$. For fixed $R$ one can choose arbitrarily large $L$ with $n(L+R)-n(L-R)$ arbitrarily small relative to $n(L)$. Otherwise iteration at increments $2R$ forces exponential growth, contradicting the polynomial count bound. Choose $R\to\infty$, $L>4R$ accordingly, with the relative difference tending to zero. For $A=Y\cap B_L$ the original cross energy has magnitude $o(|A|)$: use the uniform per-site absolute bound near the boundary and the uniformly small exponential tail for interior sites, both from separation.

Choose a fixed spacing $h>0$ small enough that the cubic patch limit is below $-V(0)/2+\kappa/3$ and that a patch of $n(L)$ sites fits in $B_{L/2}$ for all large $L$. This is possible since $n(L)\le C L^d$. By §2 the new internal energy per site is eventually below $-V(0)/2+\kappa/2$. All external interactions are nonpositive because of the buffer. This contradicts the finite replacement inequality. Thus $Y$ cannot exist.

Every locally finite counting measure with a full-rank lattice of periods has uniformly bounded unit-ball counts by compactness of a lattice cell. Hence the exclusion has exactly the strength needed even for a multi-site crystal. It says nothing about limits of unbounded local density or about limits after changing length scales.

For Morse the factor $I_d=\alpha^{-d}(2^{-d}e^{2\alpha}-2e^\alpha)$ gives the endpoints stated in the main note. For context on stability and high density see [D'Orsogna et al.](https://www.math.ucla.edu/~bertozzi/papers/swarm5.pdf) and [Sütő](https://arxiv.org/abs/1004.5260). The stability threshold or the diagonal Fourier lower bound is not the novelty claimed here. It is the exclusion of every nonzero translation-bounded local limit for these exact free minimizers.

