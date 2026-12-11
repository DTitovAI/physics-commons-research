# Nine and ten charges on a sphere

Write \(E=\sum_{i<j}(2-2x_i\cdot x_j)^{-1/2}\) for points on the unit sphere. Among all configurations admitting **any rotation of order at least three**, the classical nine- and ten-point candidates are the unique minimizers for their respective numbers of charges. We also give an unrestricted local theorem and global energy bounds.

* Among **all** nine-point sets invariant under rotation by \(120^\circ\) about some axis, the tricapped triangular prism uniquely minimizes \(E\).
* Among **all** ten-point sets invariant under rotation by \(90^\circ\) about some axis, the bicapped square antiprism uniquely minimizes \(E\).
* Section 6 excludes every other possible rotation order of at least three above the matching candidate's energy. Any competing configuration of equal or lower energy, up to congruence, could have only half-turns as its nonidentity rotational symmetries, or no rotational symmetry at all.
* Each candidate is also a strict local minimum under **arbitrary** displacements, modulo rotations. Section 5 gives radii and a quadratic lower bound. Separate official certificates in [submission/proof.json](submission/proof.json) give unrestricted global energy bounds.

All uniqueness statements identify rotations, reflections and permutations. The configurations and their numerical energies are classical. Published preprints claiming unrestricted computer-assisted proofs predate this attempt. We use our own certificates and direct orbit analysis. The benchmark asks for independently generated certificates in its own format. [Problem 28](https://openrsi.foundation/openrsi-physics/#task-thomson-optimality) · [Full benchmark catalogue](https://openrsi.foundation/openrsi-physics/data/tasks.json) · [Erber and Hockney](https://doi.org/10.1088/0305-4470/24/23/008)

## 1. Interaction between regular rings

A regular \(m\)-point ring at latitude \(\theta\) has height \(z=\sin\theta\), radius \(r=\cos\theta\), and phase \(\phi\) modulo \(2\pi/m\). For two rings, write \(a=2(1-z_i z_j)\), \(b=2r_i r_j>0\), \(\delta=\phi_i-\phi_j\). The cross energy is
\[
F(\eta)=m\sum_{k=0}^{m-1}[a-b\cos(\delta+2\pi k/m)]^{-1/2},
\qquad \eta=\cos(m\delta).
\]
It is strictly increasing and strictly convex as a function of \(\eta\), wherever the rings do not collide. To prove this, use \(x^{-1/2}=\pi^{-1}\int_0^\infty t^{-1/2}(x+t)^{-1}dt\). The logarithmic derivative of the factorization of \(T_m(q)-\eta\), with \(q=(a+t)/b>1\), gives
\[
\sum_k\frac1{q-\cos(\delta+2\pi k/m)}
=\frac{mU_{m-1}(q)}{T_m(q)-\eta}.
\]
The numerator is positive. This last expression is strictly increasing and convex in \(\eta\). Integration proves the assertion, with endpoint statements by limits. When the heights differ its first two derivatives are continuous even at \(\eta=\pm1\). Thus the minimum cross energy for two free rings occurs at the staggered phase \(\delta=\pi/m\) modulo \(2\pi/m\). The same proof with density \(\sin(\pi s/2)t^{-s/2}/\pi\) treats the potential \(|x-y|^{-s}\) for \(0<s<2\). The resolvent itself covers \(s=2\).

## 2. Ten points with fourfold symmetry

A nonpolar orbit has size four. Ten distinct points must therefore consist of the two poles and two square rings. Their heights and the relative phase are free, even when the two rings lie at the same height. Put \(\alpha=(\theta_1+\theta_2)/2,\ \beta=(\theta_1-\theta_2)/2\). For any azimuthal difference with cosine \(c\), a cross-ring squared distance equals
\[
2[(1-c)\cos^2\alpha+(1+c)\sin^2\beta].
\]
Replacing \(\alpha\) by zero weakly increases every cross distance. The within-ring energy is \(K_4(\sec\theta_1+\sec\theta_2)\), \(K_4=1+2\sqrt2\). At fixed \(\beta\) it has its unique minimum at \(\alpha=0\) by strict convexity and evenness. The two pole interactions for each ring point are the sum of \(\tfrac12\csc(\pi/4-\theta/2)\) and \(\tfrac12\csc(\pi/4+\theta/2)\), also an even strictly convex function of latitude. This proves opposite heights. Section 1 gives the staggered phase \(\pi/4\).

Write \(v=\cos\beta\). The resulting energy is
\[
E_{10}(v)=\tfrac12+
\frac{2(1+2\sqrt2)}v+\frac{8\sqrt{1+v}}v+
\sum_{\pm}\frac8{\sqrt{4-(2\pm\sqrt2)v^2}},\qquad 0<v\le1 .
\]
Each term is convex, and the \(1/v\) term is strictly convex. For the pole term the first derivative of \(\sqrt{1+v}/v\) is \(-(2+v)/(2v^2\sqrt{1+v})\), which is increasing by differentiation. The certified derivative signs in Section 4 give a unique interior minimum. The centering and staggering argument also works for two regular \(m\)-gons with the poles, for any \(m\ge2\).

## 3. Nine points with threefold symmetry

Each nonpolar orbit has three elements. Since there can be at most two fixed poles, nine points consist of three regular triangles and no poles. Order the three heights \(z_1\le z_2\le z_3\); arbitrary relative phases and equal heights are allowed at this stage. Write \(r_i=(1-z_i^2)^{1/2}\).

**Height enclosure.** Minimize each pair of rings separately over its phase to get the lower bound
\[
L(z)=\sqrt3\sum_i r_i^{-1}+
\sum_{i<j}\left(\frac6{\sqrt{2-2z_i z_j-r_i r_j}}
                  +\frac3{\sqrt{2-2z_i z_j+2r_i r_j}}\right).
\]
These three pairwise optima need not be simultaneously attainable. An exact subdivision of \([-1,1]^3\) proves that \(E\le25.759987\) implies
\[
(z_1,z_2,z_3)\ \in\ B=
[-99,-77]/128\ \times\ [-15,15]/128\ \times\ [77,99]/128.
\]
The feasible symmetric point in Section 4 has energy below this cutoff. To reproduce the exclusion, bisect the longest height interval until the order is impossible, the box is in \(B\), or the lower bound exceeds the cutoff. The smallest radius is attained at the largest absolute height, and the largest radius at the height closest to zero. Use these extrema and the smallest corner product for \(z_i z_j\) to bound the two squared distances from above. All enclosures are outward on the grid \(2^{-40}\) with integer square roots. [Complete verifier](three_rings.py)

**Phase locking.** In \(B\), let \(A=F'_{12}(-1)\), \(B'=F'_{23}(-1)\) and \(C=F'_{13}(1)\), with the functions from Section 1 for these heights. We verify throughout the box that \(A,B'>0\) and \(C(A+B')<AB'\). To compute the endpoint derivatives, put \(t=z_i z_j+r_i r_j c\), \(f(t)=(2-2t)^{-1/2}\). For staggered triangles the slope is
\[
\frac13\sum_{c\in\{1/2,1/2,-1\}}
\big[f''(t)(r_i r_j)^2(1-c^2)-f'(t)r_i r_j c\big].
\]
For aligned triangles use \(c\in\{1,-1/2,-1/2\}\) and the opposite overall sign. This follows by differentiating the energy twice with respect to the physical relative phase at \(\cos(3\delta)=\pm1\).

Measure the phases of rings 1 and 3 relative to their staggered positions with respect to ring 2, multiplying the deviations by three to obtain \(s,t\). Convexity and the endpoint slopes bound the energy increment relative to both adjacent pairs staggered and the outer pair aligned, from below by
\[
A(1-\cos s)+B'(1-\cos t)-C(1-\cos(s-t)).
\]
Apply the triangle inequality to \(e^{is}-e^{it}\), followed by weighted Cauchy–Schwarz. It gives \(1-\cos(s-t)\le(1/A+1/B')[A(1-\cos s)+B'(1-\cos t)]\). Thus the locked phases are the unique minimizer for the given heights.

**Heights after phase locking.** Write the energy with these phases as \(\sqrt3\sum_i r_i^{-1}+\sum_{i<j,c}m_c f(z_i z_j+c r_i r_j)\). The multiplicities are six and three for the repeated and single cosines, respectively. For an individual pair put \(u=z_i z_j+c r_i r_j\). Its derivatives include
\[
u_i=z_j-cz_i r_j/r_i,\quad u_{ii}=-cr_j/r_i^3,\quad
u_{ij}=1+cz_i z_j/(r_i r_j).
\]
The verifier encloses \(f''u_i u_j+f'u_{ij}\), with the corresponding diagonal formula, and the single-ring second derivatives \(\sqrt3(1+2z_i^2)/r_i^5\). On each of 284 closed boxes covering \(B\), it proves both the slope inequality and positive definiteness of the three-dimensional height Hessian minus the identity by its leading principal minors. The first subdivision has 356 terminal boxes excluded by order, 104178 by energy, and 2423 contained in \(B\).

The box \(B\) is convex and invariant under \((z_1,z_2,z_3)\mapsto(-z_3,-z_2,-z_1)\). The locked energy is invariant under the same map and strictly convex on \(B\), hence its unique minimizer has \(z_2=0\) and \(z_3=-z_1\). Existence follows from compactness of the finite-energy sublevel, since collisions have infinite energy. This proves the reflection symmetry from threefold rotation alone.

## 4. Critical parameters

At the nine-point minimum let \(v=\sqrt{1-z_3^2}\). Its energy specializes to
\[
E_9(v)=\sqrt3(1+2/v)+\frac3{\sqrt{4-4v^2}}+
\frac6{\sqrt{4-v^2}}+\frac{12}{\sqrt{2-v}}+\frac6{\sqrt{2+2v}}.
\]
It is strictly convex on \(0<v<1\), by direct differentiation of the summands. Both \(E'_9\) and \(E'_{10}\) have opposite signs at \(1/4\) and \(99/100\). Rational bisection with outward square-root intervals gives the following enclosures. [Reproduce the scalar checks](rings.py)

| Charges | Positive ring height | Energy |
|---|---|---|
| 9 | [0.70364839580413, 0.70364839580414] | [25.75998653126983, 25.75998653126984] |
| 10 | [0.42268742404398, 0.42268742404399] | [32.71694946014758, 32.71694946014759] |

## 5. A positive Hessian in all directions modulo rotations

At either optimizer \(x\), the tangential force on every point vanishes. Vertical reflection planes through the ring points eliminate azimuthal components. For nine points, horizontal reflection fixes the equatorial vertices and eliminates their vertical forces. For ten, fourfold rotation fixes the poles and eliminates their tangential forces. Reflection (combined for ten with the \(45^\circ\) rotation) exchanges the remaining two rings. Their remaining force component vanishes by stationarity of the single latitude.

Rotate to fix the first ring point \(x_0\), and fix the meridian of the next point \(x_1\). These two points are nonparallel, so this is a smooth local gauge. At \(x_1\) allow just the unit tangent toward \(x_0\). At every other free point allow an orthonormal pair of tangent vectors. Put these tangent columns in \(Q_i\) and use the chart \(y_i=\sqrt{1-|w_i|^2}\,x_i+Q_i w_i\). Its dimension is \(2N-3\).

The Hessian of \(E(y(w))\) exceeds \(I/125\) everywhere in the closed cube \(\|w\|_\infty\le1/5000\) for nine charges, and \(\|w\|_\infty\le1/8000\) for ten. In particular, throughout each such cube \(E(y(w))-E(x)\ge \|w\|_2^2/250\), including nonsymmetric perturbations. This proves strict local isolation in the full configuration space modulo rotations.

For the check, write \(a_i=\sqrt{1-|w_i|^2}\). The first derivatives of \(y_i\) are its frame columns minus \(w_{ik}x_i/a_i\). The second derivatives are \(-(\delta_{kl}/a_i+w_{ik}w_{il}/a_i^3)x_i\). Applying the ordinary product and chain rules to \(f(y_i\cdot y_j)\) gives interval enclosures for every Hessian entry over the whole cube. For a symmetric rational center matrix \(M\), the maximum absolute row-sum error \(R\) bounds the spectral norm of the deviation. Fraction-free elimination proves all leading principal minors of \(M-(R+1/125)I\) strictly positive, rounding the shift upward. The computation uses only integer and rational arithmetic. [Full-chart verifier](basin.py)

## 6. All remaining rotation orders of at least three

A rotation of order \(m\ge3\) has orbits of size \(m\) off its axis and at most two fixed points on the unit sphere. Thus \(N=qm+s\), where \(q\ge1\) and \(s\in\{0,1,2\}\). An infinite-order rotation cannot preserve a finite set with more than two points. Apart from the respective orders treated in Sections 2–3, the entire list is

| Charges | Two or more rings | One ring |
|---|---|---|
| 9 | 4 with one pole | 7, 8, 9 |
| 10 | 3 with one pole, 5 with no poles | 8, 9, 10 |

All configurations in these remaining classes have energy greater than 25.761599 for nine points and greater than 32.721370 for ten. Here are the details of the rational verification. [Complete verifier](other_orders.py)

For two rings their minimizing phase is staggered for every choice of heights by Section 1. In the three-ring, one-pole case use the locked reference phases of Section 3 even where locking need not minimize the energy. The inequality from weighted Cauchy–Schwarz gives the following unconditional lower bound for those heights, with endpoint slopes as in Section 3:

\[
E\ \ge\ E_{\rm locked}
-2\max\left(0,C-\frac{AB'}{A+B'}\right).
\]

In all nondegenerate boxes the adjacent slopes are positive. The verifier may conservatively replace either one by zero. Lower endpoints for them and an upper endpoint for \(C\) produce a valid penalty since the harmonic factor is increasing in each argument.

The search covers all ordered ring heights by bisecting \([-1,1]^q\). In each box it first uses the energy with each pair independently staggered. If needed it takes the larger of two lower bounds on the locked energy, one from direct interval evaluation and the other from the energy at the midpoint minus the sum of the interval derivative magnitudes times the coordinate radii. The pole term is \(m(2-2z_i)^{-1/2}\) for each ring in a one-pole configuration. A box containing a singularity that is still unresolved is subdivided. The fixed-point grid has scale \(2^{-40}\). For \((N,m)=(9,4),(10,3),(10,5)\) the terminal counts (ordering, coarse bound, refined bound) are respectively \((8,54,327),(500,1395,4894),(7,54,37)\).

For one ring the internal energy is at least \(K_m=(m/2)\sum_{k=1}^{m-1}(2\sin(\pi k/m))^{-1}\). One pole adds at least \(m/2\). Two poles together with their mutual interaction add at least \(m\sqrt2+1/2\), by convexity and reflection about the equator. Rational upper bounds for the sines use \(3.14<\pi<22/7\), reflection to \([0,\pi/2]\), and the alternating Taylor polynomial through degree five. These estimates exceed the thresholds in every one-ring case.

## 7. Unrestricted certificate

We reused our own December 3 rational point configurations and the two very-large-inner-product exclusion pieces. We searched for new three-point positive-semidefinite matrices on Gram-feasible triples, rounded their square-root factors to rational numbers, and formed Gram products before verification. Complementary two-point and three-point cuts exclude ranges of extreme inner products. Only the official interval replay determines the reported energy bounds. The sampled optimization by itself carries no proof. The output of the official program and the exact submitted JSON are kept alongside this note. The program checks the unrestricted bounds. Sections 1–6 have their separate proofs and verifiers.

The final official local replay returned L1 and 12.972674 points. For nine points it bounded the energy below by 25.757499999996, and for ten by 32.710799999970. The widths between the lower bound and the rational candidate's upper bound are below 0.002487 and 0.006150. Our earlier widths were 0.059311 and 0.054988 rounded upwards. The new certificate also leaves only 1.6773% and 1.3359% of the two-parameter area searched by the checker. These percentages describe the two extreme pairwise inner products, not the volume of the full configuration space. Both localization and uniqueness flags in the official output are false.

This procedure uses the general Cohn–Woo method and the benchmark specification. No certificate, code, numerical proof data or argument from the nine- or ten-point proof deposits is used. [Cohn and Woo](https://arxiv.org/abs/1103.0485) · [Work log and comparison with our December 3 run](log.md) · [Official local replay](check_output.txt)
