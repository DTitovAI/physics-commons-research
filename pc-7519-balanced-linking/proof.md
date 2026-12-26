# Balancing random returns to define helicity in the presence of rest points

## 1. Domain and result

Let $\phi$ be a continuous volume-preserving real flow on a closed oriented smooth three-manifold $M$ with volume $\mu$. Let $V$ be the volume of the nonfixed set. If $V=0$ assign zero. Otherwise let $P$ be normalized volume there and $K(x)$ the closure of the whole orbit of $x$. We impose
$$
                 P^2\{(x,y): x\in K(y)\}=0. \tag{1}
$$
Equivalently $P(K(y))=0$ for almost every moving $y$, by Fubini. Any fixed points in these closures are ignored. The closures need **not** be disjoint. Assume zero mass flow (Edtmair and Seyfaddini [1], Definition 8.20). No vector field or regularity of the rest set is assumed.

**Result.** There is an intrinsic normalized random linking formula (5) on this class wherever the joint limit below exists almost surely and is integrable. Both these domain tests and the value are invariant under volume- and orientation-preserving conjugacy. The domain contains **every smooth exact flow satisfying (1)**, and the answer there is $\int\alpha\wedge d\alpha$ for $d\alpha=i_X\mu$. The construction includes nonsmooth flows, and works when individual trajectories have nonzero asymptotic homology. One can assign zero on failure of either test within (1) to make a real invariant on that entire class. This optional convention has no continuity or uniqueness claim. It is unnecessary for smooth agreement or the examples below.

The restriction (1) excludes, for instance, ergodicity on a moving region of positive volume. This is a partial answer. We do not assert a Calabi rule, uniqueness, or any general obstruction to an extension outside (1). For comparison, [1, Theorem 1.3] handles fixed-point-free flows with null flow lines via a different construction. Our normalization is that of the question.

## 2. A centered random dependence

Use real homology. Write $v(x)\in H_1(M)$ for the asymptotic cycle per unit time. Explicitly pair with each integral cohomology basis circle map by lifting its displacement along the orbit from time zero to $t$, and dividing by $t$. The almost sure limit follows from Birkhoff for the time-one transformation applied to the continuous unit displacement. The residual fraction of a time unit contributes a bounded amount before division. Changing representatives adds bounded endpoint differences. Thus $v$ is bounded, measurable and natural under conjugacy. Fixed points contribute zero, so zero mass flow says $E_P v=0$.

Let $r$ be the dimension of the essential linear span of $v$ and choose coordinates on that span. For a red sample $x_0,\ldots,x_r$ of independent law $P$ put
$$
 a_i=(-1)^i\det[v(x_0),\ldots,\widehat{v(x_i)},\ldots,v(x_r)],\quad
 A=\sum_i a_i,\quad w_i=Aa_i,\quad D=E[a_0^2]>0 . \tag{2}
$$
Use empty determinant one at $r=0$. Positivity follows by successively drawing independent columns outside each current proper subspace with positive probability. We have
$$
                \sum_i w_i v(x_i)=0,\qquad E[w_i\mid x_i]=D. \tag{3}
$$
Indeed the first is cofactor expansion. In $a_i a_j$, $i\ne j$, the variable $v(x_j)$ occurs linearly only in $a_i$ and is independent and centered. The square term is independent of $x_i$. Take an independent blue copy $y_j,w'_j$.

## 3. Intrinsic finite linking numbers

Write $K_R=\bigcup_i K(x_i)$ and $K_B=\bigcup_j K(y_j)$. Almost surely every red orbit avoids the whole closed blue set and conversely, by (1) and invariance. For a large integer $n$ let every sampled point follow its own orbit for a duration $t_i=n+o(n)$ ending at a point tending to its start. Use independent durations on the blue side as well. Such simultaneous choices exist almost surely. For a countable base the integer visits to every neighborhood of the starting point have positive limiting frequency almost surely. Indeed the invariant conditional expectation of a set indicator is positive almost everywhere on that set. Hence each fixed neighborhood has a visit in $[n,(1+\delta)n]$ eventually for each fixed $\delta>0$. Diagonalize over the finitely many points and decreasing neighborhoods.

Close each red arc by a path in a shrinking ball about its start, writing $C_i$ for the resulting continuous loop. Define
$$
              R_n=\sum_i w_i C_i/n,\qquad B_n=\sum_j w'_j C'_j/n.
$$
For large $n$ the main cycles are disjoint across colors. Caps near red starts miss the blue compact set and vice versa, and opposite caps are separated. Different choices inside sufficiently small balls are homotopic there. By (3), $[R_n]\to 0$ and $[B_n]\to0$, since the circle maps lift on the small balls with bounded displacement there. This does **not** give null homology at finite $n$.

Choose a finite library of oriented tame loops in $M\setminus K_B$ giving a basis of the image of $H_1(M\setminus K_B)\to H_1(M)$, and similarly a blue library in $M\setminus K_R$. Choose them disjoint between colors. Here tame loops may be taken smoothly embedded, or images of such loops by ambient homeomorphisms. Existence follows by representing finitely many classes in the open sets by smooth loops and general position in dimension three. If a representing cycle has several components one can select basis elements from the individual loops. The image spaces contain $[R_n]$ and $[B_n]$ respectively for large $n$. Subtract the linear combinations of the fixed loops with these coordinates to get null cycles $\bar R_n,\bar B_n$. All correction coefficients are $o(1)$. The libraries miss opposite main cycles for sufficiently large $n$ by compactness. Use ordinary real linking
$$
                         Z_n=\operatorname{lk}(\bar R_n,\bar B_n). \tag{4}
$$
For continuous disjoint finite chains this is intersection with a bounding chain after arbitrarily close approximation in separated neighborhoods. Real null homology of both sides makes the choice immaterial. Equivalently this is the topological linking pairing using the orientation class. It is bilinear on null cycles and invariant under oriented homeomorphisms.

**Independence of libraries.** First change only red, keeping both choices disjoint from the fixed blue library. The difference is an $o(1)$ linear combination of a fixed finite basis of null cycles supported in the union of the two red libraries, using the kernel of their homology matrix. Each such cycle $F$ has bounded pairing with $\bar B_n$. Indeed linking with a fixed bounding chain for $F$ defines a degree-one real cohomology class on the complement of its support, by intersection. Restrict to a compact smooth neighborhood of $K_B$ there. On this neighborhood write the class as a finite real combination of integral circle classes. The lifted displacement of each circle map along any unit subarc in $K_B$ is bounded uniformly, by compactness and continuity of the flow. A small closing cap adds bounded displacement. Thus the unnormalized main loops cost $O(n)$ each, and the fixed blue library costs only fixed constants. The choice of bounding chain cancels for the total null cycle. This proves the assertion. The same reasoning applies to blue.

For two pairs of libraries, an intermediate blue library avoiding both red choices exists. To see this, in the open set for blue approximate each representing loop by a continuous loop missing the finite collection of tame red loops. Avoidance of each is open dense in the uniform topology on maps of the circle, by straightening that one tame loop by an ambient homeomorphism and using smooth general position, then transporting back. Finite intersections are dense. One can then approximate by a smooth embedding remaining in the open complement and in the original homotopy class. This allows the preceding one-color changes in succession.

## 4. Limit and invariance

Take the joint limit $Z$ of (4) over all $n\to\infty$, all durations with $t_i/n\to1$ and endpoints tending to the respective starts, and all shrinking caps. Use the same rules for blue. This means the same finite limit along every such sequence, including subsequences. The preceding estimates hold along every sequence. In particular possible values, or failure of a limit, are unaffected by the fixed auxiliary libraries. For the class in §1 set
$$
                     \mathcal H=\frac{V^2 E[Z]}{(r+1)^2D^2}. \tag{5}
$$

For clarity the tests are measurable. Distances to orbit closures are infima over rational times. For the libraries use a countable family of smooth embedded loops dense for uniform approximation (e.g. a countable dense subset of the space of smooth embeddings with the uniform metric). Its members avoiding a given compact set span the required image by approximation and homotopy in the open complement. Avoidance is a positive distance test, computed using rational orbit times. The maximal rank is a countable test and one can choose the first eligible bases with opposite colors disjoint. For the joint Cauchy test take $n\ge m$, relative errors and endpoint distances less than $1/m$, and short geodesic caps. Rational durations suffice. Indeed in a sufficiently small open neighborhood of any eligible tuple the corresponding loops vary by homotopy through disjoint opposite colors, including the fixed libraries. Their homology and linking for fixed weights are unchanged. The weights enter by finite-dimensional bilinear pairing on the null subspaces. More explicitly, for each list of homology columns choose bases of their relation spaces and use linking on the corresponding combinations, locally constant for these fixed relations. Discard tuples failing separation. Eventually all close returns meet it. Oscillations over these countable tails test the joint limit.

A coordinate change multiplies all minors by the same determinant, each weight and $D$ by its square. This cancels in (5). Under conjugacy, compact closures, tame libraries, lifts of circle maps and shrinking caps transport, with the same times. The laws, limits and the normalized mean therefore transport as stated.

## 5. Smooth agreement

Use the linking double form $L$ from Kotschick and Vogel [2, Proposition 1]. It computes linking of disjoint null cycles and is bounded by $C\,\mathrm{dist}^{-2}$ off the diagonal. For a smooth field the function $F(x,y)=L(X(x),X(y))$ belongs to $L^1(P^2)$. For almost every independent pair,
$$
 n^{-2}\int_0^n\int_0^n F(\phi_s x,\phi_t y)\,ds\,dt\ \longrightarrow\ F_*(x,y)
$$
with $F_*$ integrable and $E F_*=E F$. Here one can apply the pointwise ergodic theorem for integer squares to the integral over a unit time square, separately for both signs. To recall the $L^1$ argument, forward square averages for the two commuting probability-preserving shifts have a weak $(1,1)$ maximal bound by the discrete square covering lemma. For a finite array and bounded radii select disjoint bad squares in decreasing size. Their triple enlargements cover the bad starting sites, and their total area is at most total absolute mass divided by the threshold. Apply this on an orbit grid of side $N$ padded by the maximal radius, integrate and send $N$ to infinity, then remove the radius bound. On invariant functions and bounded differences in either coordinate there is pointwise and $L^1$ convergence by telescoping. Their span is dense in $L^1$ since any bounded annihilator is invariant under both shifts and hence zero by testing invariant functions. Approximation and the maximal bound give the assertion, with convergence of the means by $L^1$ contraction. Squeezing each nonnegative integral between the two integer squares bracketing the shorter and longer durations proves the same joint limit for $n+o(n)$ durations after division by $n^2$.

This holds simultaneously for all finitely many cross pairs. Choose smooth library curves and short geodesic caps. Caps and opposite main orbits are uniformly separated for a fixed sample, by (1) and compactness. The libraries also have positive distance from opposite closures. Thus each normalized cap costs $O(1/n)$ against the opposite normalized main arcs, whose lengths are bounded. Each library correction costs $o(1)$. The linking formula now gives
$$
                     Z=\sum_{i,j} w_i w'_j F_*(x_i,y_j).
$$
No uniform estimate on reciprocal separation of different samples is necessary. The right side is integrable since the weights are bounded. Conditioning on the two indicated sample points and using (3) gives $\mathcal H=V^2 E F$. The field vanishes on the fixed set, and integrating $L$ against $d\alpha$ gives $\alpha$ modulo a closed form by [2, Eq. (4)]. Thus this is exactly $\int_M\alpha\wedge d\alpha$.

## 6. Tests of scope

* On the round $S^3$ run each positively oriented Hopf circle at signed speed $f$ turns per unit time, for any continuous function on the base, possibly with a large zero set. This defines a continuous volume-preserving flow by fiber rotation. Distinct fibers have linking $+1$ with the Hopf orientation. There is no homology correction and the normalized winding tends to $f$ for a returning segment. Formula (5) gives $(\int f\,d\mu)^2$, including for nonsmooth $f$ and cancellations of opposite rotations.
* On the unit flat three-torus take $X=(g(z),h(z),0)$ with smooth mean-zero components. Individual asymptotic cycles are $(g,h,0)$, which can span a plane. Each orbit stays at a fixed height so (1) holds. A periodic primitive is $H(z)\,dx-G(z)\,dy$ with $G'=g,\ H'=h$. For $g=\cos(2\pi z)$, $h=\sin(2\pi z)$ the helicity is $-1/(2\pi)$, although the mean asymptotic cycle is zero. Multiplying the two components by a smooth bump repeated with period $1/2$ introduces fixed slabs while retaining zero mean and rank two.
* To include a flow with no classical generator, conjugate the Hopf example in a regular constant-speed patch by a compactly supported volume homeomorphism not differentiable along one trajectory. In volume coordinates with the trajectory a horizontal line use a planar twist about a center off the line at radius $r_0$ from it, choosing the line **not tangent** at the designated point. The rotation angle is $|r-r_0|$ times cutoffs in radius and the third coordinate equal to one there and zero near the cylinder boundary and axis. This preserves volume and orientation in polar coordinates. The two one-sided velocities differ by a nonzero angular vector. The value is unchanged by §4.

## Sources

1. O. Edtmair and S. Seyfaddini, [A universal extension of helicity to topological flows](https://arxiv.org/abs/2508.10609), Theorem 1.3, Remark 1.7 and Definition 8.20. See also [Symplectic Weyl Laws](https://arxiv.org/abs/2512.05454), §4.4.
2. D. Kotschick and T. Vogel, [Linking numbers of measured foliations](https://arxiv.org/abs/math/0111209), Proposition 1. Only the linking kernel and primitive identity are used.
3. S. Schwartzman, [Asymptotic cycles](https://coloquiooleis.wordpress.com/wp-content/uploads/2012/05/schwartzman.pdf), for the rotation-class background.
