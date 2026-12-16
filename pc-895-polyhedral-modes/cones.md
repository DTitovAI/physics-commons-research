# Counting isolated boundary eigenvalues by local walks

Denis Titov · Independent researcher

## 1. Which count and which protection?

Fix $k\ge1$. In the $k$ open coordinates use a bounded finite-range translation-invariant hopping matrix on $\ell^2(\mathbb Z^k;\mathbb C^N)$, read off from its matrix Laurent polynomial. The coefficients may be complex, nonreciprocal and completely noncommuting. In dimension $d\ge k$, Fourier transform the $d-k$ uncut directions and work at a specified parallel momentum. Suppress that parameter. Use the plain open cut, deleting hoppings outside the sample. Let $P$ be any full-dimensional bounded convex polytope with integral vertices. The sample is $D_L=LP\cap\mathbb Z^k$ at positive integer $L$. Rational vertices work on the subsequence clearing denominators.

For each nonempty face $F$, including $P$, define $C_F$ by keeping the inequalities of **all** facets containing $F$ and translating their right sides to zero. More precisely, in an irredundant presentation $a_i\cdot x\le b_i$ put
$$
 C_F=\{x\in\mathbb Z^k:\ a_i\cdot x\le0\text{ whenever } F\subseteq\{a_i\cdot x=b_i\}\}.
$$
One gets the whole lattice for $P$, a half-space for a facet, and a pointed cone at each vertex $v$. Let $H_L,H_F$ denote the corresponding compressions. These infinite models are defined directly from the same bulk coefficients. At no point is there a fit to open-sample eigenvalues.

Use a positively oriented circle $\Gamma$ of center $z_0$ and radius $r>0$, with open interior $U$. Count eigenvalues in $U$ **with algebraic multiplicity**. Protection means there is a fixed $\epsilon>0$ such that for all sufficiently large samples **every** additive perturbation of operator norm below $\epsilon$ leaves the contour free of eigenvalues. In particular the count cannot change. This is strong protection of a spectral island. It allows arbitrary complex perturbations including nonlocal ones. Existence of an unstructured stability radius does not require physically implementing those perturbations. Weakening the test to local perturbations changes its necessity, see [examples.md](examples.md). Motion within $U$ is allowed.

### Theorem 1

The following conditions are equivalent.

1. The contour is protected in the above sense and the enclosed count stays bounded as $L$ grows.
2. For every nonvertex $F$ (including $P$), $H_F$ has no spectrum in $\overline U$. For every vertex $v$, $H_v$ has no spectrum on $\Gamma$.

Under these conditions let
$$
 \Pi_X=\frac1{2\pi i}\int_\Gamma(z-H_X)^{-1}\,dz,\qquad m_v=\operatorname{rank}\Pi_v.
$$
Each $m_v$ is finite. For all sufficiently large $L$ the exact count is $\sum_v m_v$. The spectral subspace and the adjoint spectral subspace localize exponentially near the set of vertices. After identifying the separate vertex neighborhoods with their cones, the projectors and the enclosed parts $H_X\Pi_X$ converge in operator norm exponentially in $L$. In particular the cluster near each distinct enclosed cone eigenvalue has its correct total multiplicity and exponentially small displacement, even for defective eigenvalues. We do not assign individual split eigenvectors to one vertex when different vertices are resonant.

The $m_v$ are homotopy invariants on the indicated open set of symbols, with fixed cut and contour. A norm-continuous change preserving the gaps changes each Riesz projector continuously, hence leaves its rank constant. They count modes of codimension $k$ in the stated geometry, per parallel momentum. For instance use $k=1$ for a slab, $k=2$ for a prism periodic along its axis, $k=d$ for a fully open sample. The assertion is pointwise in momentum and uniform on compact sets satisfying the gaps, by continuity and compactness. This is a relative invariant of a bulk symbol with a specified termination and spectral window. It is not an invariant under changes of termination or loss of the vertex contour gap.

We also prove the result for any fixed polynomial in the compressed shifts, their adjoints and bounded internal matrices, evaluated **after** the cut. This includes the squared singular-value operators below. Its matrix entries near a face need not be the compression of the same full-lattice polynomial. Use the same word formula on each domain. Write $b\ge1$ for an integer bounding total sup propagation of a word, including all intermediate steps, and $M$ for a strict bound on $\|z-H_X\|$ from the sum of coefficient norms and $|z|$. Products and adjoints can always be expanded into finitely many words.

## 2. Local geometry and lower norms

Use the sup metric. Normalize the facet normals to $\|a_i\|_1=1$. A window of radius $s$ centered at an occupied site $x$, including its halo for any steps being tested, has the following properties.

* In $D_L$ only facets with slack $Lb_i-a_i\cdot x\le s$ can affect the window. There is $c_0>0$ such that for $s\le c_0 L$ they have a common face $F$. Indeed for a subset with empty intersection in $P$ the minimum over $P$ of their maximum slack is strictly positive. Take less than the minimum of these finitely many positive numbers. Use $P$ itself for the empty subset of selected facets. Translation by $-Lv$ for any vertex $v$ of $F$ then identifies the window with one in $C_F$. Additional facets containing $F$ but not selected do not affect it.
* If $F$ is a vertex then $\|x-Lv\|_\infty\le B s$ for a constant $B$ independent of the site and scale. No independence of the selected normals is required, even at a nonsimple vertex. At $v$, in the real tangent cone, the only vector $y$ with $a_i\cdot y=0$ for all selected $i$ is zero. Any nonzero such vector would give a segment of the common face. Thus the maximum of $-a_i\cdot y$ over the selection has a strictly positive minimum on the unit sup sphere in that cone. Its reciprocal works. Take the maximum over all vertex selections.
* In $C_v$ the same argument applies to the incident inequalities at any scale $s$. If $\|x\|_\infty>B s$, the window agrees with a nonvertex model. Any additional inequality containing the selected common face is incident at $v$. Finally, for some $\rho>0$ the entire neighborhood of sup radius $\rho L$ of $Lv$ agrees with $C_v$ by the positive slack of all nonincident facets. Decrease $\rho$ so that these neighborhoods are disjoint with room to spare.

Here and below the constants can be found by finite rational linear programs for rational polytope data.

Write $\nu(A)=\inf_{\|u\|=1}\|Au\|$. Invertibility with inverse norm at most $1/g$ is equivalent to both $\nu(A),\nu(A^*)\ge g>0$. For $A=z-H_X$ let $\nu_m$ be the infimum restricted to vectors supported in some translate of the lattice cube of side $m$, with the **entire** image retained. If $T$ is the sum of word coefficient norms, then
$$
 \nu_m(A)-T\sqrt{2kb/m}\le \nu(A)\le\nu_m(A).                      \tag{1}
$$
Indeed multiply a unit vector by each translated cube indicator times $m^{-k/2}$, denoted by $f_j$. Their squares sum to identity. For a single partial translation the squared differences of the multipliers summed over $j$ are bounded by the relative symmetric difference of the cubes, at most $2kb/m$. A word acts at its net displacement with some sites deleted, so the direct-sum norm of the commutators applied to the vector is at most its coefficient norm times $\sqrt{2kb/m}$. Sum over words and use the triangle inequality on $Af_j u=f_j Au+[A,f_j]u$. This proves (1), including for adjoints.

It follows that the finite matrices are uniformly invertible on $\Gamma$ for large $L$ exactly when **all** face models are invertible there. In one direction take a common inverse bound by compactness. Choose a fixed $m$ with error in (1) less than half the common gap. Center a window at one occupied support point of each cube and take radius $m+b$. Each local lower bound passes to $D_L$ by the geometry. In the other direction any fixed finite patch of $C_F$ occurs eventually in $D_L$ by centering at an integer point deep along $LF$. For example distribute $L$ as evenly as possible among the vertices of $F$ and sum those vertices with these integer weights. Incident facets have zero slack there and all other slacks tend to infinity. Pass both lower bounds to finitely supported vectors and use density. Finally the uniform finite inverse bound is precisely contour protection, by the least singular value and a rank-one perturbation at a minimizing vector.

## 3. Necessity and gluing

Now suppose all the contour gaps hold and take a uniform lower bound $g>0$ including the large finite samples. For $A=z-H_X$ use
$$
 Q_m(A)=M^{-2}\sum_{j=0}^{m-1}(I-A^*A/M^2)^j A^*,\qquad
 \|Q_m(A)-A^{-1}\|\le q^m/g,\qquad q=1-g^2/M^2<1.                 \tag{2}
$$
This follows by multiplying on the right by $A$. The radius used in computing a column or row is at most $2mb$. Integrating (2) around the contour gives a walk approximation to $\Pi_X$ with error at most $r q^m/g$ in operator norm. Inserting $z$ in the integrand gives $H_X\Pi_X$ with the extra factor $|z_0|+r$. Although the approximant is not holomorphic, the uniform contour error bound suffices.

In particular finite compressions of these projectors to any fixed set of rows and columns of a face model are limits of corresponding submatrices of the finite projectors. First fix $m$, use patch agreement for large $L$, then let $m$ grow. If the finite ranks stay bounded by $J$, every finite minor of order $J+1$ vanishes also in the limit, hence each $\Pi_F$ has rank at most $J$. For nonvertex $F$, a nonzero lattice translation along $F$ commutes with $H_F$ and the projector. It has no nonzero finite-dimensional invariant subspace in $\ell^2$, since translates of any vector tend weakly to zero and keep its norm. Thus $\Pi_F=0$. By the Riesz spectral decomposition this means the spectrum in $U$ is empty. This proves necessity, including the case of a contour enclosing a filled spectral region of a nonnormal model.

Conversely suppose condition 2 holds. At a site $x$ of $C_v$ of distance $D$ from the origin, take $m$ proportional to $D$ with $2mb B<D$, increasing $B$ to at least one. The entire approximating column in (2) agrees with one in a nonvertex model. The exact integrated column of that model is zero, so the column of $\Pi_v$ has norm at most $2r q^m/g$. The same holds for rows, for $H_v\Pi_v$, and on $D_L$ using $D$ equal to distance to the nearest vertex and $2mb\le c_0 L$. Since $D\le L\,\mathrm{diam}(P)$ one may still take $m$ proportional to $D$. Increasing the prefactor for bounded distances, every such row and column norm is $O(e^{-aD})$ for some $a>0$. There are at most polynomially many sites per distance shell, uniformly in $L$. Summing these norms shows trace-class tails and in particular finite rank of the cone idempotents.

Assign each site to a nearest vertex, breaking ties arbitrarily, translate by $-Lv$ and thus isometrically embed the finite space by $J_L$ into the direct sum of vertex spaces. Write $P_*=\bigoplus_v\Pi_v$ and $K_*=\bigoplus_v H_v\Pi_v$. Then, for some $a'>0$,
$$
 \|J_L\Pi_L J_L^*-P_*\|_1+
 \|J_L H_L\Pi_L J_L^*-K_*\|_1=O(e^{-a'L}),                       \tag{3}
$$
where the norm is trace norm. Indeed for all input sites of distance at most $\rho L/4$ from a vertex, take $m$ proportional to $L$ with $2mb<\rho L/4$. The approximating columns agree including their output neighborhoods. Summing the exponentially small errors over these columns costs only a polynomial factor. All remaining columns in both spaces, including missing sites of the cones, have an exponentially small total by the preceding tail bound. The trace norm is bounded by the sum of column norms in an orthonormal basis.

Taking traces gives exponentially close integers, hence exact equality for large $L$. The tail bounds applied to the idempotents and their adjoints give the stated localization of their ranges. On $\operatorname{ran}P_*$ the map $S_L=J_L\Pi_L J_L^*|_{\operatorname{ran}P_*}$ differs from inclusion by exponentially little, hence is an isomorphism onto the finite spectral subspace with bounded inverse. Intertwining via $S_L$ gives a matrix differing from $K_*|_{\operatorname{ran}P_*}$ by $O(e^{-a'L})$, since multiplication of $S_L$ on the left by the embedded operator gives the restriction of $J_L H_L\Pi_L J_L^*$. Small circles about the distinct eigenvalues preserve ranks. Applying the minimal polynomial of the fixed matrix to the perturbed one gives norm $O(e^{-a'L})$. Its roots thus bound the displacements by $O(e^{-a'L/h})$ for maximum Jordan size $h$. This finishes Theorem 1.

## 4. A terminating integer test on the promised domain

Take algebraic input coefficients, center and radius, at a fixed algebraic Bloch phase if applicable. The following procedure involves only finite tests, with no a priori gap supplied.

1. Certify the gaps in condition 2. For each $m$, the local lower norms in (1) are minima over finitely many patterns. To enumerate them, mark the occupancy of every lattice point in the cube and its $b$-halo. Realizability by translation is integer linear feasibility in the translation coordinates, with a finite disjunction for each absent point. Ignore empty supports. Form the rectangular matrices from the supported columns, including the entire image in the halo. Compute the least singular norms, counting a kernel as zero, also for the adjoint windows. For different $z$ the lower norms are 1-Lipschitz. Use successive finer finite nets of the required compact disks or circles with algebraic points and certified mesh radius. Increase $m$ and refine until all minima minus mesh and (1) errors are strictly positive. Under the promise of the gaps this terminates. Take a common positive lower bound $g$ for the cones on the circle.
2. Compute the local integer at $v$ using walks in $C_v$. For any $R\ge 4bB$ sum over sites with $\|x\|_\infty\le R$ the internal trace of the diagonal blocks of the contour integral of $Q_m$ with factor $1/(2\pi i)$. The result is algebraic, obtained by Laurent coefficient extraction after substituting $z=z_0+r w$, $\bar z=\bar z_0+r/w$, $dz=r\,dw$ on the unit circle. No infinite-dimensional inverse is used. The inside error is at most $N(2R+1)^k r q^m/g$.
3. The remaining absolute trace error is at most
$$
 \frac{2Nr}{g}\sum_{j>R}(2j+1)^k q^{\lfloor j/(4bB)\rfloor}.
$$
This is the column estimate from Section 3. Use an integer $B$ rounded up and group into blocks of length $4bB$ to bound the tail by polynomial-geometric sums. Choose $R$, then $m$, making the combined error less than $1/3$. Round the real part to the nearest integer. This is $m_v$ exactly.

This test is potentially expensive. Failure to certify at finite search depth is inconclusive. It requires no supplied non-Bloch parametrization, spectral-density extrapolation or diagonalizability. Its input consists of the bulk Laurent coefficients, the specified geometry and the window.
