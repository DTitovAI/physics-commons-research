# A continuum Bose crystal with a vanishing, nonsummable tail

Denis Titov · Independent researcher · [Physics Commons PC-6143](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6143)

## 1. Claim and setting

Take $N$ identical spinless bosons on the circle of length $N$, with shortest circular distance $r$, and take the local limit on the line. Write $d(t)=\operatorname{dist}(t,\mathbb Z)$, $w=1/5$, $a=w/2$, $b=3/4$. Let $\chi$ equal one up to $6/5$, decrease linearly to zero at $3/2$, and vanish thereafter. Choose **one fixed radial pair potential**
$$
 V(r)=
 \begin{cases}
 +\infty & r<b,\\
 J\chi(r)(r-1)^2+D(d(r)-w)_+^2/(1+r)&r\ge b ,
 \end{cases}\qquad J,D>0. \tag{1}
$$
The core is Dirichlet. The tail is finite and tends to zero but is **not integrable**. There is no neutralizing background, scaling by the volume, or external array of cells in (1). Stability holds with constant zero. The chosen length scale and the tuning of the density to one are essential here.

Use $\kappa=\hbar^2/(2m)>0$. The finite Hamiltonian is
$$
 -\kappa\sum_i\partial_i^2+\sum_{i<j}V(r_{ij})+\lambda\sum_i h(x_i),
 \qquad h(x)=(d(x)-a)_+^2. \tag{2}
$$
First take $N\to\infty$ through integers at each fixed $\lambda>0$, then $\lambda\downarrow0$. The pin is bounded and has a flat bottom. The limit is a thermodynamic ground state in the sense of the question, obtained from normalized finite-volume ground states with ordered removal. We also check its bulk energy and stability under finite number-preserving local changes.

**Theorem.** At zero field the only classical minimizers for all sufficiently large $N$ are unit-spaced arrays up to translation. For every $\kappa>0$ the ordered quantum limit exists locally in trace norm. It is pure, has density one and has exactly $\mathbb Z$ as common period group of all the reduced kernels. Even the one-body density has exactly these periods. With $\lambda=0$ from the outset the finite-volume bosonic ground states instead converge to the uniform mixture of translates. The energy per particle in both limits is the same.

This proves an existence statement under the freedom to choose a stable radial interaction. It makes no assertion about summable forces, charged particles, arbitrary interactions, or the separate Gaussian $E_8$ milestone.

**Classical check.** The unit array has zero energy. A gap smaller than one costs strictly positive energy and the $N$ cyclic gaps sum to $N$. At positive pin the minimizing shifts satisfy $d(x)\le a$. No boundary particles are used.

## 2. A reference energy and compactness

Put $I=(-a,a)$. On $L^2(I^l)$ with Dirichlet walls let
$$
 H_l=-\kappa\sum_{i=1}^l\partial_i^2+J\sum_{i=1}^{l-1}(q_i-q_{i+1})^2,
 \qquad e=\lim_l E_l/l,\quad E_l=\inf H_l. \tag{3}
$$
Dropping or adding one link gives $0\le E_{l+k}-E_l-E_k\le J w^2$ by the variational principle. Thus the finite limit exists. The cyclic version has the same limit. We prove in [the chain lemma](chain.md) that there is only one integer-shift invariant locally normal chain state of mean energy $e$, that it is pure, and that its one-site law has full support in $\bar I$. Its proof uses only (3).

As a trial space in (2) put one particle in each $i+I$, taking the cyclic chain wave function, extending by zero and symmetrizing over the $N!$ disjoint assignments with factor $1/\sqrt{N!}$. The nearest gaps belong to $[1-w,1+w]$, all non-neighbors are at least $2-w$ apart and every distance has $d(r)\le w$, including across the cut. The pin vanishes. This gives the upper bound $E_N+Jw^2$ on the continuum ground energy for every $\lambda\ge0$.

The bosonic ground state is unique and positive in the allowed interior. Indeed the unordered hard-rod domain on the circle is connected, by interpolating cyclic gaps with sum $N$ and rotating, and the remaining finite-volume potential is bounded. Equivalently use the positivity improving Dirichlet heat kernel on this quotient. Hence the state is invariant under integer translations, or all translations at zero pin.

Use the local bosonic Fock density matrix in any fixed interval, obtained by tracing out its complement. There is a deterministic occupation cap $1+\lfloor L/b\rfloor$ on an interval of length $L$. The expected sum of local gradient squares times $\kappa$ on each unit cell is bounded by the energy per particle by integer invariance. On a fixed union of cells this bounds the local **Neumann** kinetic form. Indeed restriction to the inside variables followed by integration in the outside variables gives the gradient integrals there, with no derivative across the cut. The Neumann sum on the finitely many allowed sectors has compact resolvent. Cutting off its spectrum at $R$ loses trace at most $C/R$ and changes the matrix by $O(R^{-1/2})$ in trace norm by Cauchy-Schwarz on the off-diagonal blocks. Diagonal extraction over increasing integer boxes gives consistent local trace-norm limits $\omega$, still invariant, with expected count one per unit cell. These limits are locally normal and their position laws define point processes. The cap and exclusion pass to them. No fixed boundary point has positive occupation probability.

Let $T$ denote the local kinetic form per unit cell of the limit and $U$ half the expected interaction from particles in that cell to all other particles on the line. Put $F$ equal to the expected pin observable in the cell, without its coupling. Then along the chosen subsequence
$$
 T+U+\lambda F\ \le\ \liminf E^{\rm cont}_{N,\lambda}/N\ \le\ e. \tag{4}
$$
For $T$ use spectral truncation of the Neumann form. For $U$ truncate to a fixed range and bounded values, use trace-norm convergence and then monotone convergence. Distances within that range agree with those on the line in a centered lift for large $N$. Each omitted contribution is nonnegative. The estimate needs no continuity theorem for long-range Hamiltonians.

## 3. The interaction forces a common arc

Almost surely any two positions satisfy $d(x-y)\le w$. Otherwise there are two fixed unit cells (possibly the same) and two small rational intervals of marks modulo one with mutual circular distance at least $w+\delta$ for some $\delta>0$, both occupied in the respective cells with positive probability. Translate the first cell to cell zero. By the pointwise ergodic theorem, on almost every occurrence the same joint event repeats on the positive integer translates with strictly positive asymptotic frequency. This uses that the invariant conditional probability of an event is positive almost everywhere on it. Pair the first point with the second point of each such distant copy. Their contribution to the cell energy dominates a positive constant times the harmonic sum over a positive-density set, infinite by partial summation. This contradicts (4). A countable union suffices.

All occupied marks now lie in one closed arc of length at most $w$. To see this, lift relative to one mark in $[-w,w]$. Differences have magnitude at most $2w<1-w$, so are at most $w$. Use the midpoint $z$ modulo one of the shortest covering arc of their closure, with the singleton convention. The configuration is nonempty almost surely as shown just below. The shortest arc is unique since the complementary large gap is unique. By recurrence applied to every rational neighborhood in every cell, the closure of the marks is unchanged by deleting any bounded interval, almost surely. Thus $z$ is a measurable tail variable invariant under integer translations. On an empty configuration provisionally use $z=0$.

In the slots $i+z+\bar I$ there is at most one particle by the core. Choose $0\le z<1$. Among indices $0,\ldots,l-1$ the number occupied differs from the count on $[0,l)$ by a bounded number at the ends. Its expectation is therefore $l+O(1)$. Every slot has the same vacancy probability by integer stationarity. It must be zero, which also eliminates the empty case. These arguments use stationarity, without assuming ergodicity.

## 4. Conditioning the full state and selecting the phase

Here it matters that $z$ can be read arbitrarily far out. For a bounded region $B$ and local operator $A$ on it, use the positive operator-valued measure on the exterior positions obtained by inserting their position projections on disjoint bounded subsets outside $B$. More explicitly, for $A\ge0$ these are consistent finite measures of mass $\omega(A)$, bounded by $\|A\|$ times the position law. Extend over a countable exhaustion, then evaluate on $\{z\in C\}$ using the exterior formula for $z$. The resulting positive functional of $A$ is dominated by the normal marginal on $B$, hence normal. Radon-Nikodym derivatives of its entries in a countable basis give positive matrices of trace one almost everywhere for the law of $z$ (sum their nonnegative diagonals by monotone convergence). They give conditional states $\omega_z$. Consistency follows by reading $z$ beyond the larger box. Use countably many nested boxes and matrix units to take a common exceptional null set. The same construction gives integer stationarity almost surely. It recovers the ordinary conditional position law on diagonal tests. This argument does not measure inside $B$ or discard its off-diagonal entries.

Conditional states have one particle in every slot, vacuum elsewhere. This follows first for every fixed large box from the conditional position law and positivity, then by restriction to the slots it contains. After translation by $-z$ this is exactly the tensor product representation with one $L^2(I)$ per site, allowing entangled states. Local energies are affine under this disintegration, by bounded truncation of the nonnegative local forms. In particular, the kinetic energy per period conditional on $z$ equals the one-site Dirichlet kinetic energy. To spell this out, restrict a slightly larger box across both ends of a slot. Finite kinetic energy and zero probability in the open gaps force zero Sobolev trace at the slot ends by zero extension in each particle coordinate. The gradient measure of an integer-stationary state integrates equally over any half-open unit interval. The same period identity applies to the measure charging each particle half its pair energies. Thus the cut may be moved separately in each conditional state. This avoids using a Neumann wall as a physical wall.

In each conditional state the only interactions left are the links in (3). Its mean energy is at least $e$, by applying the open-chain variational bound on arbitrarily many consecutive slots. Consequently (4) is equality, the conditional mean energy is $e$ almost surely and $\lambda F=0$. The chain lemma identifies **every** conditional state with the same pure state, shifted by $z$. Its one-particle intensity has closed support exactly
$$
 z+\mathbb Z+[-a,a]. \tag{5}
$$
At positive pin, (5) and $F=0$ force $z=0$ modulo one. At zero pin, translation invariance and covariance of the shortest-arc midpoint force the Haar law on the phase circle. This proves uniqueness of all subsequential local limits in either case. At positive pin the limit is independent of $\lambda$, so removing it preserves the pure phase. A convex decomposition of this continuum phase would have the same occupation and vacuum constraints on both components by positivity. It would induce a decomposition on the slot algebra, which is impossible. Conversely the slot marginals determine all local Fock marginals by embedding whole slots with vacuum gaps and restricting. This proves purity even against decompositions without translation symmetry.

For an additional local stability check, in the pure phase the marks approach both ends of $I$ arbitrarily far out, by full support and spatial ergodicity as proved in the chain lemma. Any compactly supported, number-preserving change leaving finite expected incident energy must keep its particles inside those same slots. Otherwise pair them with the positive-frequency exterior marks at incompatible distance, as in Section 3. A mark compatible with the whole of $\bar I$ belongs to $\bar I$ since $3w<1$. Enclose the change by whole slots. The core and particle count then force one per slot. For deterministic local quantum operations preserving the count, a strict energy reduction in that block, including the two crossing links, could be repeated on disjoint translates with at least one untouched site between blocks. Each local expectation on a changed block and its incident links agrees with the single-operation value, since operations elsewhere preserve trace. Averaging the translates of this periodic arrangement would give an invariant chain state below $e$. This argument is for local operations without conditioning on successful outcomes.

## 5. All reduced kernels

For a normalized ground wave function $\Psi_N$, use exactly
$$
 \gamma_N^{(k)}(X;Y)=\frac{N!}{(N-k)!}
 \int\Psi_N(X,Z)\overline{\Psi_N(Y,Z)}\,dZ .
$$
On a bounded box the local Fock marginal has finitely many sectors. Apply partial trace to each $l$-particle block with multiplier $l!/(l-k)!$ for $l\ge k$ and sum. This is a bounded map in trace norm by the occupation cap and gives the displayed local restriction by binomial counting. Thus all these local operators converge, including their off-diagonals. Their simultaneous bra and ket translations by any integer agree by invariance of the full limiting state. Conversely translation of the one-body operator transports its position measure, and (5) has exactly integer periods. The common group is therefore the full-rank discrete lattice $\mathbb Z$ on the line. The order of limits is indispensable for this conclusion.

## 6. Small kinetic coefficient

The construction also controls the spacing as $\hbar$ tends to zero. Use in each slot the first normalized Dirichlet mode of $(-u,u)$ extended by zero, for $0<u<a$. The product trial gives
$$
 J\,\mathbb E(q_{i+1}-q_i)^2\le e\le \kappa\pi^2/(4u^2)+4Ju^2 .
$$
Choosing $u=(\kappa/J)^{1/4}$ for sufficiently small $\kappa$ makes the right side tend to zero. On any fixed set of slots, all displacement differences then vanish in probability by telescoping. Every subsequent classical position limit is supported on unit arrays. This observation makes no claim about a uniform spectral gap or about the distribution of the remaining overall shift.
