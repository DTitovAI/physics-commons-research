# 2. Local limits and domination of phase laws

Use Theorem 1 with a chosen sequence of periodic regulators. A local test means a prescription for a quotient-link observable on every regulator, including its smearing, subtractions, mixing and units. Its representatives must have the stated supports. Constants, sums and products of mutually separated tests are allowed. Reflections refer to **the actual reflected lattice representatives**, including any signs on tensor components.

## Theorem 2. One clustering limit

Let $\omega$ be the untwisted limit on a family of tests. For each desired $F$ assume convergence also for the separated products on the right of (2) in Part 1. Take reflection planes at finite physical distances $r_1,r_2,r_3$ outside the test, approximated by site planes. First take the mesh to zero at fixed sufficiently large physical period, then let the period grow along the chosen refinement. Require the following cluster property in that limit. Sending $r_3$, then $r_2$, then $r_1$ to infinity separates each remaining reflected pair into its two means. It suffices that the resulting expectation of $R(F-\omega(F))$ tends to zero.

Then the normalized flat sum has the same limit on $F$, without a separate convergence assumption for that sum.

**Proof.** In Part 1, (2), set $u=\omega(F)$. The left side is independent of all three cut positions. For each fixed triple, take iterated upper limits of that side in the stated physical order. The right side is bounded by $q^{6/8}$ times the eighth root of the corresponding untwisted limit. Now take the three separations in the indicated order, starting with the outermost reflection. The right side tends to zero. The argument applies also if the inner flat limit has several accumulation values, in the sense of these iterated upper limits. It supplies no uniqueness at a fixed period. For point observables obtained from smearings, perform any final point limits only afterwards. There was no lattice product of eight fields at the same point.

This hypothesis is ordinary clustering for the specified separated tests. For example, when a reflected pair in the limit has the form $\langle v,e^{-sH_i}v\rangle$ for a fixed finite-norm vector in the rotated reconstruction, $H_i\ge0$ and $\ker H_i=\mathbb C\Omega$, the limit as $s\to\infty$ is $|\langle\Omega,v\rangle|^2$ by the spectral theorem. No positive lower edge is needed. Apply this at each stage to a fixed inner product of fields. For general smearings one must check the rotated representation and convergence of the approximating reflections.

## Theorem 3. A mixed untwisted limit

Here the input can be a mixture. The output need not select the same phase. Assume the following explicit conditions on an observable family closed under the finite operations just used, with cut positions on a countable unbounded grid. Work on a countable list and its complex linear span. The family includes 1. Write $\omega_x$ for its phase values and $v_F(x)=\omega_x(F)$ on a probability space $(X,\nu)$.

* Untwisted limiting values are $\int v_F\,d\nu$, including on finite reflected products for fixed cuts. The chosen regulator limits exist in the indicated order or along a common diagonal realizing them.
* The span of the $v_F$ is dense in $L^{64}(\nu)$. All its members belong to that space. Assume for each $F$ that $v_{R F}\to |v_F|^8$ in $L^8(\nu)$ as the cuts recede successively. It suffices to have an approximating sequence of triples for each $F$. This is a moment condition on **phase expectations** of separated products. It does not require eighth moments of a point field at coincident points.
* Pass to any simultaneous accumulation functional $\ell$ of the flat tests on the same refinement. One can extract it on the countable list by diagonal selection since (1) with fixed cuts bounds each coordinate. When needed pass further so $c\to c_*\in[1,q^6]$.

Then there exists a probability density $h$ such that

$$
 \ell(F)=\int h v_F\,d\nu,\qquad 0\le h\le c_* \le q^6
 \quad \nu\text{-almost everywhere}.                                \tag{5}
$$

**Proof.** First use the outer two terms of (1) in Part 1 and then take the indicated cluster limits. This gives $|\ell(F)|\le c_*^{1/8}\|v_F\|_8$. Thus $\ell$ is well defined on the phase functions, including across all their linear relations. Since $L^{64}$ is dense in $L^8$ on a probability space, by density and Lebesgue duality it is integration against some initially complex $h\in L^{8/7}$. Next use the middle inequality of (1) before clustering,

$$
 0\le\int h\,v_{RF}\,d\nu\le c_*\int v_{RF}\,d\nu .
$$

The assumed $L^8$ convergence and Hölder give this inequality with $|v_F|^8$ in place of $v_{RF}$. For each measurable $A$, approximate its indicator in $L^{64}$ by $v_{F_j}$. Their absolute eighth powers converge to the indicator in $L^8$, by
$$
 \||f|^8-|g|^8\|_8\le 8(\|f\|_{64}+\|g\|_{64})^7\|f-g\|_{64}.
$$
Thus $0\le\int_A h\,d\nu\le c_*\nu(A)$, including reality, for every $A$. Since $\ell(1)=1$, (5) follows. The high exponent here ensures that the last pairing is justified. Density in $L^8$ alone would not justify that step.

One sufficient setting is a compact metrizable phase space with continuous coordinates separating points, including conjugates, in which products of finitely many prescribed phase coordinates are uniform limits of phase expectations of mutually separating translates. Then the uniform closure contains the unital algebra they generate, which is dense by Stone–Weierstrass. For the reflected cluster assumption it suffices to have successive pointwise clustering with conjugate reflection and adequate uniform bounds at each separation step, by dominated convergence. These regularity conditions are hypotheses.

## What (5) identifies

In the compact setting $\operatorname{supp}(h\nu)\subseteq\operatorname{supp}\nu$. The representing measure is unique on this coordinate space by uniform density. A phase property expressed by closed inequalities on continuous coordinates and true almost everywhere for $\nu$ extends to its support. For example, for each of a countable total list of word vectors use the centered diagonal semigroup bounds at rational times with a common positive exponent. They pass to every label in the smaller support. The Hilbert-space implication is detailed in [Part 4](4-wilson.md). This does not identify a phase with a prescribed label outside the smaller support or supply missing local fields. A nonzero vector must still be checked at the chosen label.

There is a useful extra conclusion if the phase indicators can be approximated by **pointwise nonnegative lattice** tests. Precisely, for each $A$ suppose such tests $F_j$ have $v_{F_j}\to{\bf1}_A$ in $L^8$. For fixed $j$, retaining just the untwisted summand gives $\mu_f(F_j)\ge c q^{-6}\mu_0(F_j)$. Pass first to the regulator limits and then to $j\to\infty$ to obtain $h\ge c_*q^{-6}$. This extra condition gives equal supports in the compact setting. It is not automatic for renormalized fields. A reflected square is not generally pointwise nonnegative.
