# 1. The collision operator and a finite-strip theorem

Denis Titov · Independent researcher · AI-assisted research draft · PC-3129

Fix $d\ge2$, $0<\xi<2$. Write $\gamma=2-\xi$ and $\beta=d-\gamma>0$. We use the exact homogeneous, incompressible inertial operator with zero molecular diffusivity. The mathematical expansions below are finite-order asymptotics, with no expansion in the roughness $\xi$. They are not statements of convergence of infinite series.

For $n$ points remove translations, using their centered Euclidean subspace of dimension $m=d(n-1)$. A linear choice of relative coordinates only changes constant volume factors. In a convenient normalization put
$$
 D(x)=|x|^\xi\big((d-1+\xi)I-\xi\hat x\hat x^T\big),\quad D(0)=0,
 \quad L=\sum_{i<j}D(x_i-x_j):\partial_i\partial_j
       =-\operatorname{div}(A\nabla).
$$
The last identity follows from columnwise divergence freedom. The positive form on centered momenta is
$$
 E_x(p)=-\sum_{i<j}p_i^T D(x_i-x_j)p_j
 =c_{d,\xi}\int_{\mathbb R^d}
   \big|\Pi_{k^\perp}\sum_i e^{ik\cdot x_i}p_i\big|^2
   |k|^{-d-\xi}\,dk .\tag{1}
$$
Indeed the increment tensor obtained from $1-\cos(k\cdot x)$ in this integral is finite, isotropic, solenoidal and homogeneous of degree $\xi$, which fixes the ratio of its two coefficients. Its trace fixes a positive normalization. Zero total momentum removes the constant term. Use conjugates for complex vectors. We also allow any finite orthogonal product of these centered spaces, with the **sum** of the block operators. Then $m$ denotes total dimension and collision planes are taken within blocks only. All the following statements apply to these products.

## 1.1. Energy compactness, including the collision sets

Let $\rho(x)$ be the distance to the union of collision planes. For constants depending only on the blocks and the parameters,
$$
 c\rho(x)^\xi I\le A(x)\le C |x|^\xi I. \tag{2}
$$
For the lower bound in one block, (1) and Cauchy–Schwarz give the sampling inequality
$$
 \left|\sum_i p_i\cdot V(x_i)\right|\le C E_x(p)^{1/2}
       \|V\|_{\dot H^{(d+\xi)/2}}
 \tag{3}
$$
for any smooth compactly supported divergence-free $V$. Test at a single point with a solenoidal bump equal to a chosen unit vector $e$ there, supported in a ball of radius a fixed fraction of $\rho$. One such bump at unit scale is the row divergence of a cutoff times $(e_i x_j-e_j x_i)/(d-1)$. The norm scales as $\rho^{-\xi/2}$. Sum the resulting finite number of estimates. The upper bound follows from the formula for $D$. The same arguments work on an annulus or after rotation and fixed linear coordinate changes.

Complete compactly supported smooth functions in the form norm (energy plus $L^2$) and use the Friedrichs realization. Removing all collision planes from the smooth core gives the same closure. A cutoff near a single pair at distance $b$ costs $O(b^{d+\xi-2})$ in energy on bounded sets: the normal quadratic form is $O(b^\xi)$, the gradient is $O(1/b)$, and the tube has volume $O(b^d)$. Multiply finitely many cutoffs and use the form triangle inequality. This choice of domain excludes independent sources on a collision set.

Here is a useful elementary Sobolev bound:
$$
 \|v\|_{2m/(m-\gamma)}^2\le C\int \nabla\bar v\cdot A\nabla v. \tag{4}
$$
For each $x$ choose a set of directions on the unit sphere of measure at least a fixed positive constant so that for every such $\omega$,
$\rho(x+t\omega)\ge ct$ for all $t>0$. For each collision plane discard directions with very small normal projection or with projected direction in a small cap around the negative direction of the projected $x$ (when nonzero). Normal codimension is $d\ge2$, so the discarded measure for the finite union can be made uniformly small. The elementary law of cosines gives the claim. Integrate a compactly supported function back from infinity along these rays and average. By (2) the pointwise bound is the Riesz potential of order $1-\xi/2=\gamma/2$ of $|A^{1/2}\nabla v|$ times a constant. The fractional integration theorem gives (4). No regularity of the direction selection in $x$ is needed.

On compact subsets the form ball is compact in $L^2$: use a cutoff, (4) and small volume to discard an arbitrarily thin collision tube, then ordinary Rellich compactness off that tube. On the unit sphere $S$ set $V$ to be the completion of smooth functions with norm
$$
 \|f\|_V^2=\|f\|_2^2+\|A(\theta)^{1/2}\nabla_S f\|_2^2 .
$$
Multiplying by a radial cutoff in an annulus gives compactness of $V\hookrightarrow L^2(S)$ by the preceding result. This argument avoids combining uniform ellipticity estimates across nested collisions.

## 1.2. Mellin pencil

Let $r=|x|$, $t=\log r$, $\theta=x/r$, $b=m-\gamma>0$, and $D_z=\nabla_S+z\theta$. The operator $r^\gamma L$ on the cylinder has symbol $P(z)$ given by
$$
 \langle P(z)f,g\rangle=
 \int_S A(\theta)D_z f\cdot\overline{D_{-b-\bar z}g}\,d\theta .
 \tag{5}
$$
This follows by testing in polar coordinates with the form weight $e^{bt}dt$. In particular $L(r^z f)=r^{z-\gamma}P(z)f$ in the distributional sense. Duals use the anti-linear test argument. We do not assume all poles simple or real.

**Finite-strip theorem.** $P(z)^{-1}:V^*\to V$ exists meromorphically on the entire plane. Each finite real strip $a\le\Re z\le a'$ contains finitely many poles, with finite-rank principal parts. Poles pair under $z\mapsto-b-\bar z$. This also holds in the invariant subspaces of orthogonal and permutation symmetries commuting with $L$. Use only permutations preserving the block structure, and take the corresponding contragredient action on external variables if present.

For the proof set $z_0=-b/2+i\tau$. Then the form is the square norm
$Q_\tau(f)=\|A^{1/2}D_{z_0}f\|_2^2$. It dominates
$$
 c\int_S \rho(\theta)^\xi
  (|\nabla_S f|^2+(b^2/4+\tau^2)|f|^2).
$$
At fixed $\tau$, $Q_\tau$ controls $\|f\|_2^2$ by contradiction: a unit sequence with energy tending to zero is bounded in $V$ by the triangle inequality and compact in $L^2$. Its limit vanishes off the collisions. Thus the energy is equivalent to the $V$ norm for fixed $\tau$, and Lax–Milgram applies. The difference $P(z)-P(-b/2)$ is compact $V\to V^*$ since each term factors through the compact inclusion or its adjoint. Analytic Fredholm theory and (5) prove meromorphy, finite ranks and the reflection relation.

A stronger radial estimate supplies uniform control for large $|\tau|$. Namely
$$
 |\theta\cdot p|\le C\sqrt{E_\theta(p)} . \tag{6}
$$
To see this, interpolate the velocities $V(x_i)=x_i$ up to an overall translation on each block, for any centered configuration of norm one, using a divergence-free field of bounded norm in (3). Start with all points in one cluster. At a cluster with at least two distinct sites let $h$ be the least threshold for which edges of length $\le h$ connect it. The components using lengths $<h$ are its children. Different children have distance at least $h$ and points outside the parent are at distance at least $h$ as well. The diameter of the parent is at most $(n-1)h$. Give each cluster a representative point. To pass from a parent velocity to a child velocity, add a solenoidal field that is the constant difference of their representatives on all sites of the child and zero on all other sites. In units of $h$ about the child representative use the antisymmetric potential above with a cutoff equal to one near its sites, supported within distance $1/3$ of their union. One may use one minus the product of complementary bump functions. The scaled support is bounded and every fixed derivative of the cutoff is uniformly bounded, since there are at most $n$ sites. The cost in (3) is $O(h^{1-\xi/2})$ after multiplying by the size of the translation. The tree has finitely many nodes bounded in terms of $n$, all thresholds are bounded, and velocities telescope to the desired ones relative to the root representative. Identical sites can be treated as a single site. Apply (3) separately to each block and sum. This proves (6), even though an affine dilation on a whole open set would violate incompressibility.

Since $\theta\cdot D_{z_0}f=z_0 f$, it follows using also the triangle inequality and boundedness of $A$ that
$$
 Q_\tau(f)\asymp\|f\|_V^2+\tau^2\|f\|_2^2=:\|f\|_{V_\tau}^2. \tag{7}
$$
For $z=z_0+s$ with real $s$ bounded the difference of forms in (5) is bounded on $V_\tau$ by $C_s/(1+|\tau|)$. Indeed every new term has at least one undifferentiated factor. A Neumann series now gives a uniform bound for $P(z)^{-1}:V_\tau^*\to V_\tau$ at high imaginary part, locally uniform for real parts in any bounded interval. The compact remainder of the strip has only finitely many poles. The same norm estimate holds along any entire pole-free vertical line with a line-dependent constant. This proves the theorem.

## 1.3. Expansion and the remainder norm

Let $\mathcal E$ be the completion of compactly supported smooth functions on the cylinder with squared norm
$$
 \int_{\mathbb R}(\|U(t)\|_V^2+\|\partial_t U(t)\|_2^2)\,dt .
$$
Set $\mathcal E_a=e^{at}\mathcal E$, $\mathcal Y_a=e^{at}\mathcal E^*$. On each pole-free line, $P(\partial_t):\mathcal E_a\to\mathcal Y_a$ is an isomorphism by (7) and Plancherel. Its inverse is denoted $R_a$. On bounded log annuli the energy norm is equivalent to the local form norm with $L^2$ included. This follows from (6) applied to $\nabla_S U+\theta\partial_t U$, then the triangle inequality. The equivalence also holds in the original variables on a fixed physical annulus.

For $a<a'$ both regular, $F\in\mathcal Y_a\cap\mathcal Y_{a'}$, one has
$$
 (R_a-R_{a'})F=-\sum_{a<\Re z_j<a'}
 \operatorname{Res}_{z=z_j}\big[e^{zt}P(z)^{-1}\widehat F(z)\big],
 \quad\widehat F(z)=\int e^{-zt}F(t)\,dt . \tag{8}
$$
The sign uses upward vertical lines. For smooth data of compact log support this is contour translation, justified by (7) and rapid Fourier decay. For general data, localize by a smooth bounded-overlap partition into unit log intervals, truncate and approximate by smooth data. The squared localized dual norms are summable on each line, by duality and bounded synthesis of localized energy functions. Conversely summable squared localized dual norms control the global norm by Cauchy–Schwarz and bounded analysis of energy functions. Smooth compact data are dense in the dual by the dense Hilbert triple and cutoff approximation. On an interior compact substrip the exponentially decaying weights from the two ends then imply absolute convergence of the localized transforms in $V^*$, including any fixed number of $z$ derivatives. This proves (8) in local energy. All assertions extend to extra smooth parameters in local Sobolev norms by differentiation, or to Hilbert-valued parameter spaces by tensoring the estimate.

A homogeneous mode is exactly $r^z f$ with $f\in\ker P(z)$ in $V$. For a polynomial in $\log r$ the rule is $P(z+\partial_t)$ on that polynomial. The logarithmic chains are equivalently the principal parts annihilated modulo holomorphic terms by $P(z)$. For an inhomogeneous term $r^\lambda\sum_{j=0}^k t^j f_j$ with $f_j\in V^*$ a particular polynomial times $r^\lambda$ is obtained by taking the residue at $z=\lambda$ of
$$
 e^{zt} P(z)^{-1}\sum_{j=0}^k \frac{j!\,f_j}{(z-\lambda)^{j+1}} .
$$
This prescription works at resonances. It determines a particular solution, leaving homogeneous coefficients to be fixed by the solution. Cutting off a finite list of such terms and applying (8) to the remainder proves finite-order expansions with the remainder in the target weighted space. Commutators with log cutoffs are compactly supported in $t$ and bounded from local energy to its dual.

## 1.4. Bounded harmonic functions and the zero channel

We spell out two useful regularity facts. On a pair of nested fixed Euclidean balls, a solution harmonic in the larger one satisfies an interior supremum bound by its $L^2$ norm. To verify this, test the equation against a cutoff squared times $u|u|^{p-2}$ for a real solution with $p\ge2$ (truncate the power first and pass by monotone convergence). Cauchy–Schwarz in the positive form gives
$$
 \int |A^{1/2}\nabla(\eta |u|^{p/2})|^2
 \le C p^2 \sup_{\operatorname{supp}\eta}\|A\|\int |\nabla\eta|^2 |u|^p .
$$
One may use a linear continuation of the power $|u|^{p/2}$ past the truncation level and the primitive of its squared derivative for the test. The product estimate follows since the primitive divided by the derivative is bounded by a constant times that continued power. Use (4), iterate $p\mapsto pm/(m-\gamma)$ with geometrically shrinking gaps and use $\sum j/p_j<\infty$. For a gap $s\le1$ the bound costs at most $Cs^{-m/\gamma}$. Interpolation on a second sequence of nested balls gives the local $L^1$ to supremum estimate as well: use $\|u\|_2\le(\|u\|_1\|u\|_\infty)^{1/2}$ and absorb a fixed factor less than $2^{-2m/\gamma}$ at each doubling of inverse gap. These arguments apply to nonnegative subsolutions and the positive and negative parts.

A bounded entire harmonic function is constant. Here are details for the possible degeneracy at the center. On the unit ball with a harmonic function normalized to $0\le u\le1$, at least half the half-radius ball has $u\le1/2$, after replacing $u$ by $1-u$ if needed. Put $v=1-u+\delta$, $0<\delta<1/4$. Testing with a cutoff squared divided by $v$ yields
$\int_{B_{3/4}}|A^{1/2}\nabla\log v|^2\le C$ uniformly. On $B_{1/2}$ this implies a uniform $L^2$ bound for $\log v$. For completeness the following direct argument avoids a boundary Poincaré assumption. For a smooth function $g$ on $B_{3/4}$, integrate on rays from $x\in B_{1/2}$ as in (4), stopping at lengths between $1/16$ and $1/8$. The endpoints have $\rho\ge c/16$, bounded integration density and lie in $B_{5/8}$. This compact region away from the collision set is covered by finitely many balls joined by finite chains inside $B_{3/4}$ avoiding the planes (codimension at least two). Ordinary Poincaré on these balls bounds the endpoint $L^2$ norm of $g-c_g$ by the weighted gradient norm in $B_{3/4}$ for a common reference average $c_g$. The ray integral has the same bound by (4)'s potential estimate. The estimate passes to the form closure. For $g=\log v$, the positive-measure set where $1/2\le v\le 5/4$ bounds the reference constant.

It follows that $|\{u>1-\delta\}\cap B_{1/2}|\le C/|\log(2\delta)|^2$. The local supremum estimate on $(u-1+\delta)_+$ now gives $u\le 1-\delta/2$ on $B_{1/4}$ for a sufficiently small fixed $\delta$. This reduces oscillation by a uniform factor. Rescale about the origin using homogeneity and iterate inward from arbitrarily large balls. This proves the Liouville assertion.

In particular, finite-energy angular modes of real degree zero (including purely imaginary exponents, without log factors) give only the constant. Indeed they have finite energy through the origin by summing $O(r^{m-\gamma})$ on dyadic annuli, and extend weakly there by cutoff, with the cutoff energy tending to zero. The supremum estimate and homogeneity of the modulus imply global boundedness. More generally a bounded solution on the small-scale end cannot have growing log polynomials on the line $\Re z=0$, or terms with negative real degree, in a finite-order expansion with a positive remainder weight. To see this, pair with angular tests and take squared averages on unit log intervals. Distinct imaginary frequencies have a positive definite Gram matrix on a fixed interval. At the smallest real part and highest log order their leading coefficients therefore cannot cancel uniformly. The same test gives uniqueness of every finite list up to the specified weight.

