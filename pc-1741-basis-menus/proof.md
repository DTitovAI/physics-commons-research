# Optimal visibility for finite menus of bases

Denis Titov · Independent researcher · PC-1741

## 1. Tradeoff

A basis is used as a rank-one projective measurement on $\mathbb C^d$. After choosing a basis in a fixed menu, the simulator may classically relabel its outcome. The random choice is common to **all** outputs of the target. Let $\eta_d(m)$ be the optimal universal visibility in the [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1741), allowing repetitions to fill the budget. Put
$$
s=d(d-1)/2,\qquad q=2s,\qquad
A_d=\frac{d!\prod_{j=1}^{d-1} j!}{s!},\qquad
V_d=\frac{\pi^s}{d!\prod_{j=1}^{d-1}j!}.
$$

**Theorem.** For every $d\ge3$:

1. $\eta_d(m)=0$ exactly for $m\le d$. For every finite $m$ the optimum is attained and is a real algebraic number. Section 2 gives a terminating exact rule for the value and an optimal menu, and a certificate for a specified algebraic menu. For $d=3$ the target optimization in the certificate reduces to ordinary semidefinite tests. Section 5.1 also gives explicit additive brackets for every finite budget using only a finite search with linear programs. At the first positive budget Section 3 gives a smaller formula.
2. For every integer $N\ge1$,
$$
\begin{aligned}
1-\eta_d(m)&\ \ge\ \frac{1}{d-1}\min\{1,(mA_d)^{-1/s}\},\\
1-\eta_d(m)&\ \le\ \frac{qd\pi^2}{16N^2}\quad
             \text{if } m\ge [4N(N+1)]^s.                               \tag{1}
\end{aligned}
$$
The second bound comes with an explicit menu of plane rotations. In particular $1-\eta_d(m)=\Theta_d(m^{-2/q})$.
3. There is a positive finite number $\nu_d$, given by a computable simultaneous covering problem in $\mathbb R^q$ in Section 6, such that
$$
\lim_{m\to\infty}m^{2/q}(1-\eta_d(m))=(V_d\nu_d)^{2/q}.                  \tag{2}
$$
The characterization includes converging upper and lower bounds for this constant with a stopping rule. It does not require knowing the optimal Euclidean ball covering density.

For **qutrits** the first positive budget is four, and for any $m$ the loss is at least $(16m)^{-1/3}$. The explicit construction with $[4N(N+1)]^3$ bases has loss at most $9\pi^2/(8N^2)$. The exact leading constant in the $m^{-1/3}$ law is $(\pi^3\nu_3/12)^{1/3}$. The constructions prioritize rigor over menu size. The algebraic procedures below can have very high cost.

## 2. Finite values and certificates

A flag $P$ denotes an ordered tuple of orthogonal rank-one projections summing to $I$. When labels do not matter we use the corresponding unordered flag. Write $W=(W_1,\ldots,W_d)$ for a Hermitian tuple with $\sum_i W_i=0$. Set
$$
\begin{aligned}
g(W,P,f)&=\sum_j\operatorname{Tr}(W_{f(j)}P_j),\\
h(W)&=\max_P g(W,P,\mathrm{id}),\\
R(W)&=\max_{P,f}g(W,P,f),\qquad
R_{\mathcal B}(W)=\max_{P\in\mathcal B,f}g(W,P,f),
\end{aligned}
$$
where $f$ runs over all functions $[d]\to[d]$. The simulator's set is the convex hull of these deterministic relabelings, since each stochastic relabeling is a mixture of deterministic ones. Subtracting the same matrix from every witness coordinate shifts all support values equally on tuples summing to $I$. In this gauge the uniform output $I/d$ per label has value zero. By convex separation the exact condition at visibility $\eta$ is
$$
R_{\mathcal B}(W)\ge\eta h(W)\qquad\text{for every } W.                  \tag{3}
$$
Both supports are nonnegative by averaging cyclic label shifts. Once certified, simulation of any one target is a linear feasibility problem in convex weights on at most $m d^d$ tuples.

### 2.1. A rule with just a univariate root choice at the end

For input integers $d,m$, create $m$ arrays of $d$ complex column vectors and a further target array. Use pairs of real coordinates, with orthonormality given by real and imaginary parts of all inner products. Use free real Hermitian coordinates for $W_1,\ldots,W_{d-1}$, and set $W_d=-\sum_{i<d}W_i$. Construct the bad-set formula
$$
\exists P,W:\quad P\text{ orthonormal},\quad
\sum_i\operatorname{Tr}(W_i^2)=1,\quad
g(W,B_b,f)-z\,g(W,P,\mathrm{id})<0
\quad\text{for all }b,f.                                                \tag{4}
$$
Here $B_b$ denotes the $b$-th array's projectors. The final conjunction is a literal finite list of $m d^d$ polynomial inequalities of degree at most four. The unit constraint on $W$ is harmless by homogeneity. Eliminate the target and witness variables by real quantifier elimination, negate, intersect with the menu orthonormality equations and $0\le z\le1$, then eliminate the menu variables. This is an algorithm using rational polynomial operations, for example sign-invariant cylindrical algebraic decomposition with quantifier evaluation. Isolate the real roots in $[0,1]$ of the nonzero nonconstant resulting univariate polynomials and adjoin 0 and 1. Return the **largest** listed number passing the resulting Boolean sign formula. A sample point of the feasible menu fiber over this number gives algebraic optimal bases.

Indeed (4) is precisely strict failure of (3). The feasible pairs of menu and visibility form a compact set by (3), since it is an intersection of closed conditions on a compact product. Its projection is a closed interval from zero, by extra randomization of the output. A nontrivial interior endpoint must be a zero of one of the sign polynomials. This proves the rule even at ties and degenerate menus. It uses no quantification over response functions on a continuum.

### 2.2. A shorter all-target certificate

If the real span of the menu's projectors is not all Hermitian matrices, a positive visibility is impossible: the depolarized rank-one effects span that whole space. Otherwise $R_{\mathcal B}(W)>0$ for $W\ne0$. Indeed if zero, every deterministic value vanishes by cyclic averaging. Changing just one label on one column then forces all $W_i-W_j$ orthogonal to the span. Hence
$$
\mathcal P_{\mathcal B}=\{W:\ \sum_iW_i=0,\quad g(W,B_b,f)\le1\ \forall b,f\}
$$
is a bounded polytope. Enumerate its vertices by full-rank active sets in $(d-1)d^2$ dimensions. With $H=\max_{W\text{ vertex}}h(W)$, the menu's exact visibility is $\min(1,1/H)$, by convexity of $h$ and positive homogeneity. $H>0$ by testing a nonconstant target. Each $h(W)$ can be computed algebraically with one target array. A certificate can list the vertices with their supporting bounds and the active-set enumeration.

For $d=3$, use the characterization in [Oszmaniec et al., supplementary Lemma 7](https://arxiv.org/abs/1609.06139). The convex hull of ordered flags is exactly the positive triples $E_i$ with sum $I$ and each trace one. To see this directly, an extreme tuple with a rank-one member has that member a projection. The other two live in its two-dimensional complement, where a trace-one effect and its complement are extreme only for projections. If all ranks are at least two, the traceless Hermitian variations on their supports have total dimension at least nine. Their sums lie in dimension eight, giving a nonzero two-sided perturbation, a contradiction. Thus for each vertex it suffices to supply a Hermitian $Y$ and real $t_i$ with
$$
Y+t_i I\succeq W_i,\qquad
\eta(\operatorname{Tr}Y+\sum_i t_i)\le1.                                \tag{5}
$$
These are the dual constraints for maximizing the support on those triples. The primal has a strictly feasible uniform triple, and the dual is feasible for large scalar $Y$, so strong duality and dual attainment give necessity too. This simplification is only asserted for qutrits.

## 3. Onset of positive visibility

Each basis adds at most $d-1$ independent traceless matrices, so $m\le d$ cannot span. For $m=d+1$, take the computational basis and the following $d$ bases, $b=0,\ldots,d-1$. Multiply row $j=0,\ldots,d-1$ of the unitary Fourier matrix by $\xi^{b j^2}$, where $\xi$ is a primitive root of unity of order $2d^2+1$. Fourier recombination of their columns' projectors isolates each cyclic displacement $r=1,\ldots,d-1$. At displacement $r$ the coefficient matrix over $b,j$ is Vandermonde in the nodes
$$
\xi^{j^2-((j-r)\bmod d)^2}.
$$
Within each wrap branch the exponents are strictly monotone, the two branches have opposite signs, and the order prevents aliasing. The matrices thus span over the complex numbers, which for Hermitian generators implies full real Hermitian span. Section 2.2 gives positive visibility.

There is a direct formula at this budget. In any spanning menu of $d+1$ bases write
$$
P-I/d=\sum_{b,j} c_{bj}(P)B_{bj},\qquad
\sum_j c_{bj}(P)=0,\qquad c_{bj}(P)=\operatorname{Tr}(G_{bj}P),
$$
where $B_{bj}$ is projector $j$ of basis $b$. The coefficients are unique by dimension and the dual matrices can be chosen traceless. The exact visibility of the menu is
$$
\min\left(1,\ \frac1{d\max_{j_1,\ldots,j_{d+1}}
      \lambda_{\max}(-\sum_b G_{b j_b})}\right).                         \tag{6}
$$

Indeed write the coefficients routing projector $B_{bj}$ to output $i$ as $\eta c_{bj}(P_i)+v_{bi}$. This form is necessary by the direct sum on traceless parts. We need $\sum_b v_{bi}=1/d$ and $v_{bi}\ge-\eta\min_j c_{bj}(P_i)$. These are sufficient since $\sum_i c_{bj}(P_i)=0$, so the row sums over $i$ are a common basis probability $\sum_i v_{bi}$ independent of $j$, and these probabilities sum to one. Maximizing the resulting single-ray demand over $P$ gives (6), since every ray extends to a basis. For four mutually unbiased qutrit bases $G_{bj}=B_{bj}-I/3$, giving at least $1/4$. In the computational and three quadratic Fourier bases with entries $3^{-1/2}\exp(2\pi i(bj^2+kj)/3)$, the computational vector 0 and the three columns $k=0$ are all orthogonal to $(0,1,-1)$. Equality therefore holds **for this menu**. The same number for the hull of individual rays is known from [Porto et al., Appendix B, Eq. (28)](https://arxiv.org/abs/2506.03045). Here the coefficients additionally justify simultaneous simulation under a single draw of the basis. We do not equate this menu's visibility with the optimum over all menus without further optimization.

## 4. A necessary covering and the lower bound in (1)

Test (3) at a target $P$ by $W_i=(P_i-I/d)/(d-1)$. Then $R=h=1$. If $\eta=1-\delta$ succeeds, some menu basis $B$ and map $f$ satisfy
$$
\sum_j (1-\operatorname{Tr}(P_{f(j)} B_j))\le(d-1)\delta=:\tau.          \tag{7}
$$
If $\tau<1$ the map must be a permutation: each group with a common output contributes at most one to the sum of overlaps. This also localizes the unordered basis, with matched individual projector distances bounded by $\sqrt{2\tau}$ in Frobenius norm.

Take a Haar random ordered target basis and fix a menu basis and permutation. Conditional on the preceding columns, column $i$ is uniform in a complex subspace of dimension $d-i+1$. The squared projection onto a fixed unit vector is distributed as the squared projection onto its normalized restriction times a factor at most one. Thus for $i<d$ the conditional probability that its error is at most $t\in[0,1]$ is at most $t^{d-i}$, by the complex-sphere coordinate law (normalize independent complex Gaussians, whose squared lengths are independent exponentials). By successive conditional quantile coupling, the first $d-1$ errors dominate independent variables with distribution functions $t^{d-i}$. Discard the last error. Integrating their product densities over the sum simplex gives probability at most
$$
\tau^s\prod_{j=1}^{d-1} j! /s!.
$$
This integral follows by successive integer beta integrals. The union over $m d!$ choices must have probability one. Combining with the case $\tau\ge1$ proves the first inequality in (1).

## 5. Explicit menus and the upper bound in (1)

QR elimination by complex two-coordinate rotations parameterizes all ordered flags by a fixed product of $s$ rotations and irrelevant final column phases. For concreteness, in each column successively eliminate the entries below the diagonal from bottom to top using adjacent row pairs, and use the inverse factors in the resulting expression for the original unitary. The rotations have the two-by-two form
$$
\begin{pmatrix}
\cos\theta&-e^{-i\varphi}\sin\theta\\ e^{i\varphi}\sin\theta&\cos\theta
\end{pmatrix}.
$$
Their inverses are included by shifting $\varphi$ by $\pi$. For each rotation use
$$
\theta=j\pi/(2N),\quad 0\le j\le N,\qquad
\varphi=j\pi/(2N),\quad 0\le j<4N.
$$
All products together cost at most $[4N(N+1)]^s$ bases and their entries are algebraic.

Normalize a nonzero witness to $R(W)=1$. As before this is possible by varying one ray's label. Every $g(W,P,f)$ lies in $[-(d-1),1]$ by the cyclic shift argument. As a function of any single angle, with all others fixed, it is a trigonometric polynomial of degree at most two, even when evaluated beyond the grid range. Such a function $b$ satisfies
$$
b''(t)=b(t+\pi/2)+b(t-\pi/2)-\tfrac32 b(t)-\tfrac12 b(t+\pi),
$$
by checking the five frequencies. Thus $|b''|\le 2d$. Linear interpolation over a mesh gap $u$ errs by at most $2d\,u^2/8$ (the endpoint chord error). Multilinear interpolation costs at most the sum of the coordinate errors, since the weights are nonnegative and sum to one in each coordinate. At a maximizing flag and relabeling for $R$, a grid value is at least $1-qd\pi^2/(16N^2)$. Equations (3) and $0\le h\le R$ prove the desired bound, trivially so if the guarantee is negative. This is an all-target support certificate. Interpolation is applied to the witness values, and does not assume that independently approximated rank-one effects assemble to a measurement.

### 5.1. An alternative finite algorithm requiring just linear programs on a grid

Let $\mathcal G_N$ be the grid just constructed. Define $a_N(m)$ by enumerating its submenus of at most $m$ elements. For each submenu and each **grid** target maximize the visibility in $[0,1]$ by linear programming over convex weights on deterministic relabelings. Take the minimum over grid targets, then the maximum over submenus. Entries are real algebraic after separating real and imaginary parts. The following interval holds for every budget, even if the maximizing submenu changes with $N$:
$
\max(0,1-qd\pi^2/(16N^2))\,a_N(m)
\ \le\ \eta_d(m)\ \le\
\min(1,a_N(m)+d^2q\pi/(4N)).                                             \tag{5a}
$
For the lower bound perform the all-target simulation by the grid and substitute the best submenu's simulations for the grid bases. Depolarization of the input projectors, $B_j\mapsto a B_j+(1-a)I/d$, is the same linear trace-preserving map on all effects. It commutes with mixtures and relabelings and multiplies the visibilities, even if individual maps are many-to-one.

For the upper bound round the $q$ angles of each optimal basis to the nearest grid points with circular distance for phases. The operator norm change of its chosen frame is at most $u=q\pi/(4N)$ since each rotation has derivative of operator norm at most one in each parameter. Use frames with final column phases removed. The trace norm change of each ray projector is at most $2u$ by the rank-one difference expansion.

The error must be controlled relative to $h$, even when scalar label biases are large. All **ordered** scores lie in $[-(d-1)h,h]$ by cyclic shifts. For any pair $i,j$, put unit eigenvectors of the top and bottom eigenvalues of $W_i-W_j$ in those columns of a flag and compare with its swap. The eigenvalue spread is at most $dh$. The scalar case is immediate. By centering, $W_i$ is the average of $W_i-W_j$ over $j$, so its spread is also at most $dh$. Subtract the midpoint of each spectral interval just when taking the difference of the two menu scores with the same assignment. The scalar shifts cancel and each remaining operator has norm at most $dh/2$. Thus even with repeated labels the change in score is at most $d^2uh$. This argument includes $h=0$. By (3) the rounded optimal menu loses at most $d^2u$ in visibility, and its grid-only score cannot be smaller than its all-target score. This proves (5a).

For any rational tolerance choose $N$ making $qd\pi^2/(16N^2)+d^2q\pi/(4N)$ smaller than that tolerance, for instance by replacing $\pi$ by $22/7$. Linear feasibility certificates for the winners and upper bounds for each enumerated competitor can be checked by finite algebraic arithmetic. The lower endpoint comes with a specific submenu. This is a finite termination guarantee with potentially prohibitive enumeration cost.

## 6. The simultaneous Euclidean covering constant

We give the leading coefficient because matching exponents alone need not settle a sharp menu tradeoff. The allowed classical maps matter in specifying the family of quadratic forms.

### 6.1. Local losses

Let $E$ be the coordinate flag and identify $x\in\mathbb R^q$ with a zero-diagonal anti-Hermitian matrix $X$ via the real and imaginary parts of the strictly upper entries. Give it squared norm $|x|^2=\sum_{i<j}|X_{ij}|^2$. Write
$$
E(x)_i=e^X E_i e^{-X},\qquad
\mathcal N=\{W:\ \sum W_i=0,\ R(W)=g(W,E,\mathrm{id})=1\}.
$$
The normalization $R=1$ is compact. For example the difference between two assignments changing only one column bounds $|\langle v,(W_i-W_j)v\rangle|\le d$ for any unit $v$, whence $\|W_i\|_{\rm op}\le d$ by centering. The set $\mathcal N$ is compact, convex and semialgebraic by its polynomial descriptions with unitary quantifiers. For $W\in\mathcal N$ set
$$
Q_W(x)=-\tfrac12\sum_i\operatorname{Tr}\big(W_i[X,[X,E_i]]\big).
$$
It is positive semidefinite by the maximum at zero. The linear derivative vanishes and the local loss is $Q_W(x)+O_d(|x|^3)$ uniformly. The same expansion with constant term $h(W)$ in place of one applies whenever $E$ maximizes the ordered objective and $R(W)=1$. The special $W_i^*=(E_i-I/d)/(d-1)$ gives
$$
Q_*(x)=\frac{2}{d-1}|x|^2=:\kappa |x|^2
$$
by expanding the diagonal return probabilities. The forms are uniformly bounded above by $4d^2 |x|^2$, for instance by $\|[X,[X,E_i]]\|_1\le4\|X\|_{\rm op}^2$ and $\|X\|_{\rm op}^2\le 2|x|^2$. Here the subscript 1 is trace norm. Changes of phases and ordering of the frame preserve the family up to the corresponding orthogonal coordinate change.

### 6.2. Finite computations bracketing a density

For rational $0<\lambda<1$ define the compact family
$$
\mathcal Q_\lambda=\{(1-\lambda)Q_W+\lambda Q_*: W\in\mathcal N\}.
$$
All forms dominate $\lambda\kappa |x|^2$. For $L>0$ let $b_\lambda(L)$ be the **least number of centers** in $\mathbb R^q$ such that for every $x\in[0,L]^q$ and every $Q\in\mathcal Q_\lambda$ there is a center $z$ with $Q(z-x)\le1$. The center can depend on both $Q$ and $x$ but the list is common. Centers may be restricted to the cube expanded in each direction by $R_\lambda=(\lambda\kappa)^{-1/2}$. A sufficiently fine ordinary grid works by the uniform upper bound. At rational $L$ one can compute the integer exactly by testing successively longer lists by real quantifier elimination. The forms use matrix commutators only, with no matrix exponential needed in this decision.

Let $\nu_\lambda$ be the infimum number per unit volume in periodic coverings of all of $\mathbb R^q$ for this same requirement, using cubic periods and finite motifs. We have
$$
\frac{b_\lambda(L)}{(L+2R_\lambda)^q}\le\nu_\lambda
\le\frac{b_\lambda(L)}{L^q}.                                             \tag{8}
$$
For the upper bound repeat a cube solution, including its exterior centers, by translations. For the lower bound translate a cube at random over a period. Its expanded cube contains on average the density times its expanded volume and its centers suffice for the inner cube. In particular $b_\lambda(L)/L^q\to\nu_\lambda$. These numbers are bounded above by a common grid density and away from zero by the volume estimate for $Q_*$.

The families expand as $\lambda\downarrow0$, by convexity. Define $\nu_d=\lim_{\lambda\downarrow0}\nu_\lambda$. For $0<\mu<\lambda$, a covering for $\mathcal Q_\lambda$ compressed in length by $\sqrt{(1-\lambda)/(1-\mu)}$ works for $\mathcal Q_\mu$, by comparing the coefficients on $Q_W,Q_*$. Therefore
$$
\nu_\lambda\le\nu_d\le(1-\lambda)^{-q/2}\nu_\lambda.                       \tag{9}
$$
Equations (8)–(9) provide arbitrarily narrow certified relative brackets by first choosing small $\lambda$, then large $L$. This regularization avoids assuming that all supporting losses are strictly curved.

## 7. Transfer of the density to the measurement problem

### 7.1. Space and local covering count

Let $\mathcal F$ be the compact manifold of **unordered** orthogonal decompositions into complex lines. The local chart at a point with frame $U$ is $x\mapsto U E(x) U^*$ modulo ordering. Its derivative is invertible because diagonal phases are the only infinitesimal stabilizer before removing them. The chart is injective on a fixed small ball, independent of the center by unitary invariance. The norm of Section 6.1 induces an invariant Riemannian metric. Its total volume is $V_d$. Here is the normalization check. On ordered flags the first line ranges over $\mathbb{CP}^{d-1}$ with tangent norm given just by the entries involving the first column. This is the unit-sphere quotient metric, and the orthogonal remaining coordinates carry the same flag metric in dimension $d-1$. Consequently the volume element factors into base and fiber elements (use orthonormal horizontal lifts and a vertical orthonormal basis). The base volume is the unit sphere volume $2\pi^d/(d-1)!$ divided by the circle length $2\pi$. Multiply recursively and divide by $d!$ for the free permutations.

For fixed $\lambda$ let $N_\lambda(r)$ be the minimum size of a menu having the following local property. For each target point and each $Q\in\mathcal Q_\lambda$ in a frame there, a menu point is in its small chart at coordinate $x$ with $Q(x)\le r^2$. The family invariance makes this independent of the chosen representative. We claim
$$
\lim_{r\downarrow0}r^q N_\lambda(r)=V_d\nu_\lambda .                    \tag{10}
$$

We detail the local comparison because a single round covering bound would discard the dependence on $W$. Given $\alpha>0$ small, choose finitely many small charts, centered as above, in each with smooth frame choice $Ue^{X(y)}$ at chart coordinate $y$. On a sufficiently small box, distances for **every** form compare as
$$
(1-\alpha)\sqrt{Q(z-y)}
\le \sqrt{Q(x_y(z))}
\le (1+\alpha)\sqrt{Q(z-y)},                                            \tag{11}
$$
where $x_y(z)$ denotes the centered chart coordinate of point $z$ at point $y$ in those frames. Indeed $x_y(y)=0$, its derivative with respect to $z$ at $y=z=0$ is identity, and the derivative is continuous. Thus the error vector is at most $o(1)|z-y|$ as the patch shrinks. Use the uniform upper and strictly positive lower bounds for $\mathcal Q_\lambda$ and the triangle inequality for its square roots. The volume density is between $1-\alpha$ and $1+\alpha$ as well. These estimates hold in slightly enlarged patches.

For precision about the partition, cover by finitely many open coordinate boxes with closures inside such patches. Assign overlapping points to the first box containing them. The resulting pieces have boundaries of volume zero, since they are contained in finite unions of smooth box faces. In each patch use fine ordinary coordinate cubes. Outer cubes covering each piece have total coordinate volume, summed over patches, at most $(V_d+\alpha)/(1-\alpha)$ for sufficiently small mesh. One may also choose finitely many inner cubes with total coordinate volume at least $(V_d-\alpha)/(1+\alpha)$ and positive pairwise separation by shrinking their closures slightly. These choices are made before $r$ tends to zero.

For the upper bound cover each outer cube of side $l$ by a scaled Euclidean solution with count $b_\lambda(l(1+\alpha)/r)$. The useful centers extend only $O_\lambda(r)$ beyond that cube, so they are in the enlarged patch. Equation (11) gives coverage. For the lower bound, centers serving points of an inner cube are within $O_\lambda(r)$ in the manifold metric, by coercivity and the uniform chart bound. For sufficiently small $r$ their neighborhoods for different inner cubes are disjoint. Equation (11) forces at least $b_\lambda(l(1-\alpha)/r)$ centers per cube. Applying (8), adding the volumes and sending $\alpha$ to zero proves (10).

### 7.2. Necessary and sufficient comparisons

Let $M(\delta)$ be the least number of bases giving visibility $1-\delta$. Fix $\lambda>0$ as above and $0<\alpha<1$.

**Necessity.** For any target rotate into its frame and fix $W\in\mathcal N$. Test (3) on $(1-\lambda)W+\lambda W^*$. Its ordered and relabeled supports are both one. Some menu point and assignment have loss at most $\delta$. Both component losses are nonnegative, so the loss for $W^*$ is at most $\delta/\lambda$. Equation (7) forces a permutation and closeness $O_\lambda(\sqrt\delta)$ in the matched chart for small $\delta$. Indeed the Frobenius distances of the matched projectors are of this order, and the embedded chart has a smooth local inverse. Thus the assignment permits the ordered expansion at the chosen target with quadratic term $(1-\lambda)Q_W+\lambda Q_*$. The uniform cubic error is $O_\lambda(\delta^{3/2})$. We get
$$
N_\lambda(\sqrt{(1+\alpha)\delta})\le M(\delta)
$$
for sufficiently small $\delta$.

**Sufficiency.** Take a local covering of radius $r=\sqrt{(1-\lambda)(1-\alpha)\delta}$. For every witness with $R(W)=1$ its best relabeled value in this menu is at least $1-C_d r^2$. Indeed use the local covering for $Q_*$ at a relabeled maximizer of $R$ and keep that assignment in the matched ordering. Its first derivative is zero and the Taylor bound is uniform by compactness, with the finite relabelings allowed. If $h(W)\le1-C_d r^2$ we are done.

Otherwise rotate into an ordered maximizing frame for $h(W)$. In these coordinates $W$ is within $o(1)$ of some $W_0\in\mathcal N$, uniformly as $\delta\to0$: a contrary sequence would have a limit with $R=g(\cdot,E,\mathrm{id})=1$ by compactness. For $(1-\lambda)Q_{W_0}+\lambda Q_*$ the cover gives a point at $|x|=O_\lambda(r)$ and
$$
Q_{W_0}(x)\le r^2/(1-\lambda)=(1-\alpha)\delta.
$$
The actual loss from $h(W)$ for this ordered point is at most $(1-\alpha)\delta+o_\lambda(\delta)$ by continuity of the quadratic coefficients and the cubic bound. This is at most $\delta h(W)$ for sufficiently small $\delta$, since $h(W)\to1$ uniformly in this case. Thus (3) holds for every witness and
$$
M(\delta)\le N_\lambda(\sqrt{(1-\lambda)(1-\alpha)\delta}).
$$

Use (10) in these inequalities and send first $\delta\downarrow0$, then $\alpha\downarrow0$, then $\lambda\downarrow0$. This yields $\delta^{q/2}M(\delta)\to V_d\nu_d$. Monotonicity and attainment give $M(\delta)\le m$ exactly when $1-\eta_d(m)\le\delta$. Sandwiching with constants just above and just below $V_d\nu_d$ proves (2), including repeated values of the optimum. No claim of a simple closed form or efficient evaluation for this density is required.
