# Ten Thomson charges with an antipodal pair

Let \(E(X)=\sum_{i<j}|x_i-x_j|^{-1}\) for ten points on the unit sphere in \(\mathbb R^3\). Let \(P\) be the bicapped square antiprism at its energy-minimizing height and put \(E_*=E(P)\).

**Theorem 1.** Among all ten-charge configurations containing an antipodal pair, \(P\) is the unique global minimizer up to orthogonal transformations and relabelling. The other eight points are free on the sphere. Their two heights, equal populations, regular squares and relative \(45^\circ\) angle all follow from energy minimization.

**Theorem 2.** Let \(X\) be an unrestricted global minimizer. If some pair \(a,b\) in \(X\) satisfies \(|a+b|\le1/10000\), then \(X\) is congruent to \(P\). The proof applies to any stationary configuration with \(E(X)\le E_*\). The norm is the Euclidean norm for unit radius. This hypothesis allows an angular departure from a diameter of \(2\arcsin(1/20000)\), approximately \(0.00573^\circ\).

**Unrestricted energy certificate.** For ten charges the included benchmark certificate gives
\[
 32.7158800000 \ \le\ E_{\min}\ <\ 32.716949460148.
\]
In any configuration below the feasible benchmark upper bound the smallest pairwise inner product is at most \(-0.95\), the largest at most \(0.52\). Our earlier certificate gave \(32.710799999970\), \(-0.86\) and \(0.59\), respectively. The remaining gap is below \(0.001070\), down from \(0.006150\). The nine-charge part of the certificate is inherited unchanged. Establishing that every unrestricted ten-charge minimizer meets the hypothesis of Theorem 2 would suffice to prove unrestricted uniqueness for ten. The nine-charge case would be a further requirement for the entire benchmark task. [Benchmark](https://openrsi.foundation/openrsi-physics/#task-thomson-optimality) · [Previous submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/620) · [Certificate](submission/proof.json) · [Official local output](check_output.txt)

## 1. A lower bound that measures distance from the antiprism

Choose an antipodal pair as poles. For each other point write \(z_i\) for its height, \(r_i=\sqrt{1-z_i^2}\), and \(\phi_i\) for its azimuth. Put
\[
 f(t)=(2-2t)^{-1/2},\quad V(z)=f(z)+f(-z),\quad
 c_{ij}=\cos(\phi_i-\phi_j),\quad t_{ij}=z_i z_j+r_i r_jc_{ij}.
\]
Any configuration of energy at most \(E_*\) has maximum pairwise inner product at most \(0.59\). In fact the attached unrestricted exclusions give \(0.52\). The excluded regions have lower energy bounds above \(32.71696\), strictly larger than our independent feasible upper bound \(32.716949460148\). With antipodal poles the inner products with those poles include both \(z_i\) and \(-z_i\). The inequality below holds on the larger band \(|z_i|\le3/5\).

Take the exact rationals \(h,g\) in the [coefficient file](axial-kernel.json). Here \(h=0.422687424043986\ldots\) approximates the optimal height and \(\eta=1/100\). Define
\[
 D(z)=(z^2-h^2)^2,\qquad B(c)=(1+c)c^2(c^2-\tfrac12)^2 .
\]
We prove an inequality for every pair of free points in the band,
\[
 f(t_{ij})+\frac{V(z_i)+V(z_j)}7
 \ \ge\ g+\eta[D(z_i)+D(z_j)+B(c_{ij})]
      +H_{ij}+\frac{H_{ii}+H_{jj}}{14}.                 \tag{1}
\]
Here \(H_{ij}\) abbreviates \(H(z_i,z_j,c_{ij})\) and \(H_{ii}=H(z_i,z_i,1)\). Its positive-semidefinite structure is explicit. With \(m=59/100\), use the first-kind Chebyshev polynomials \(T_j\). For \(0\le k\le6,\ q=0,1\), ordinarily \(p_{kq}(z)\) consists of every \(T_j(z/m)\) with \(0\le j\le3,\ j\equiv q\pmod2\). In the two blocks \((k,q)=(0,0),(4,1)\), use just \(j=q\) and multiply the entry by \((z^2-h^2)/m^2\). The fourteen rational matrices \(F_{kq}\) in the coefficient file appear in lexicographic order. Set
\[
 H(z,w,c)=\sum_{k,q} T_k(c)\,p_{kq}(z)^\top F_{kq}p_{kq}(w).
\]
Each block has positive first diagonal entry and the two-by-two blocks have positive determinant. Because \(T_k(c_{ij})=\cos(k(\phi_i-\phi_j))\), summing \(H_{ij}\) over all ordered pairs yields the sum of the Gram forms in the cosine and sine moments of the eight vectors \(p_{kq}(z_i)\). This sum is nonnegative. Summing (1) over the 28 unordered pairs supplies one half of the diagonal sum in addition to the cross terms, so
\[
 E\ \ge\ \tfrac12+28g+
       7\eta\sum_i D(z_i)+\eta\sum_{i<j}B(c_{ij}).        \tag{2}
\]

To compare (2) with an attainable energy, write \(v=\sqrt{1-z^2}\) for the radius of two staggered opposite square rings at heights \(\pm z\). Directly counting pairs gives
\[
 E_{10}(v)=\tfrac12+
 \frac{2(1+2\sqrt2)}v+\frac{8\sqrt{1+v}}v+
 \sum_{\pm}\frac8{\sqrt{4-(2\pm\sqrt2)v^2}} .
\]
Define \(v_0=\lfloor10^{45}\sqrt{1-h^2}\rfloor/10^{45}\). Rational outward bounds for the square roots give \(E_*\le E_{10}(v_0)<\frac12+28g+3\cdot10^{-21}\). The last error is many orders smaller than the local uniqueness neighborhood. Convexity of the scalar energy and derivative bisection give \(|h-h_*|<10^{-14}\) for the minimizer's exact height \(h_*\). [Scalar verification](rings.py) · [Margin and geometry checks](audit.py)

## 2. Exact certificate of the pair inequality

Write \(z=2x/(1+x^2)\) and \(w=2y/(1+y^2)\). Then \(r=(1-x^2)/(1+x^2)\), \(V(z)=\sqrt{2(1+x^2)}/(1-x^2)\), and the latitude band corresponds to \(|x|,|y|\le1/3\). Reflection across the equator changes both signs and preserves (1). It suffices to check the box \(0\le x\le1/3,\ |y|\le1/3,\ -1\le c\le1\).

For \(u=x^2\), use
\[
 \sqrt{1+u}\ \ge\ \sqrt{1+u_0}
    +\frac{u-u_0}{2\sqrt{1+u_0}}-\frac{(u-u_0)^2}{8}.
\]
The second derivative is bounded below by \(-1/4\) on the nonnegative axis. The program chooses a specified rational \(u_0\) near the target value and rounds each expanded coefficient of \(\sqrt2\) times this quadratic down. Each monomial \(1,u,u^2\) is nonnegative. Dividing the resulting polynomial by \(1-u\) gives \(V_{\rm lo}(x)\le V(z)\). All square-root endpoints come from integer square roots.

Let \(K\) denote the right-hand side of (1) minus \((V_{\rm lo}(x)+V_{\rm lo}(y))/7\), and \(d(x)=(1+x^2)^6(1-x^2)>0\). Then \(A=d(x)d(y)K\) is a rational polynomial in \(x,y,c\). Put
\[
 b=(1+x^2)(1+y^2),\qquad L=b-4xy-(1-x^2)(1-y^2)c .
\]
Since \(1-t=L/b\), it suffices to prove
\[
 b\,d(x)^2d(y)^2-2L\,A^2\ \ge\ 0.                       \tag{3}
\]
Away from collisions (3) implies \(f(t)\ge |K|\). A collision has infinite Coulomb energy.

The exact rational expansion has degrees at most \((34,34,15)\). Conversion to tensor-product Bernstein coefficients is exact before rounding each initial coefficient down to a multiple of \(2^{-100}\). For a monomial \(s^i\) on \([a,b']\), its \(k\)-th degree-\(n\) Bernstein coefficient is
\[
 \sum_{j\le\min(i,k)}{i\choose j}\frac{{k\choose j}}{{n\choose j}}
                 a^{i-j}(b'-a)^j .
\]
Midpoint de Casteljau subdivision uses the floor of each integer average, maintaining lower coefficients on both children. A box passes when all its lower coefficients are nonnegative, since the Bernstein basis is nonnegative and sums to one. Cycling through the three axes covered the whole rectangle in 1,072 terminal boxes at maximum depth 99. The C++ implementation checks the initial magnitude bound \(2^{124}\), so all intermediate sums fit in signed 128-bit integers. A second implementation uses Python arbitrary-precision integers. Both take their initial coefficients from the same rational construction. Eight direct rational evaluations also check the cleared polynomial against the original unexpanded Gram formula. [Construction](bernstein_input.py) · [C++ replay](subdivide.cpp) · [Python replay](replay_boxes.py) · [Direct checks](audit.py)

## 3. Turning the near-equality bound into exact uniqueness

Suppose a configuration with antipodal poles has all its pairwise inner products at most \(0.60\) and set \(\delta=E-(1/2+28g)\). By (2), \(\sum D\le\delta/(7\eta)\) and \(\sum B\le\delta/\eta\). In the cases below \(\delta<3\cdot10^{-21}+33(2\cdot10^{-6})^2\). Thus all absolute heights are between \(0.42\) and \(0.43\).

Choose as longitude origin a vertex whose incident sum of \(B\) is at most one quarter of the total, using the average over all eight vertices. For any angular separation \(\theta\),
\[
 \sin^2(4\theta)=64(1-\cos\theta)B(\cos\theta).
\]
Consequently its angular distance to the nearest multiple of \(\pi/4\) is at most \((\pi/8)\sqrt{128 B(\cos\theta)}\). This follows from \(\sin s\ge 2s/\pi\) on \([0,\pi/2]\). Applying the bound to separations from the origin assigns a slot on a regular octagon to each vertex. The [rational checks](audit.py) bound each angular discrepancy by \(0.000511\) radians even at the larger \(\delta\) above. If two vertices shared a slot, their relative cosine would exceed \(0.9\), where \(B(c)\ge1.9(0.9)^2((0.9)^2-1/2)^2>\delta/\eta\). Hence all slots occur once. Consecutive vertices have relative cosine greater than \(0.70\). If their heights had the same sign, their full inner product would exceed \(0.42^2+0.90^2(0.70)>0.60\). The height signs therefore alternate.

For an explicit distance estimate put \(a_0=\sqrt{\delta/(7\eta)}\) and \(z_0=\sqrt{h^2-a_0}\). Dividing \(|z_i^2-h^2|\) by \(|z_i|+h\) bounds the Euclidean norm of the eight height errors from \(h_*\) by \(a_0/(h+z_0)+\sqrt8\,|h-h_*|\). Passing from height to latitude costs a factor at most \(5/4\) on this band. Our choice of origin bounds the norm of the eight angular errors by \((\pi/8)\sqrt{32\delta/\eta}\). Adding these bounds controls the Euclidean norm of the chord displacements of the entire labelled configuration from one common orientation of \(P\). Reflection and relabelling identify the two possible height parities.

For \(E\le E_*\), take \(\delta\le3\cdot10^{-21}\). The strict local result below gives uniqueness. The same procedure with the larger \(\delta\) applies to the projected configuration in Section 4.

**Rotation-balanced local neighborhood.** Write \(p_i\) for the vertices of \(P\), choose orthonormal tangent columns \(Q_i\), and use coordinates \(y_i=\sqrt{1-|w_i|^2}\,p_i+Q_iw_i\) for all ten points. Let \(Aw=\sum_i p_i\times Q_i w_i\). A rotation minimizing the sum of squared chord displacements exists by compactness. Differentiation over the rotation group yields \(\sum_i p_i\times y_i=0\), hence \(Aw=0\). If the original norm of the ten chord displacements is less than \(1/3000\), this aligned representation lies in the positive chart and has \(\|w\|_\infty<1/3000\).

The gradient at \(P\) is zero by its symmetries and the scalar height stationarity. On the entire twenty-coordinate cube of that radius the interval Hessian satisfies \(\nabla^2 E(w)+A^\top A>I/100\). To reproduce, differentiate each \(f(y_i\cdot y_j)\) twice by the chain rule. Enclose derivatives over the whole cube with outward rational intervals, add Gram entries of the cross products, and take a rational symmetric midpoint matrix. Its largest absolute row-sum error bounds the spectral norm. All leading principal minors of the midpoint after subtraction of that error and \(I/100\) are positive by integer elimination. The measured row-error upper bound is \(0.08410017\). Along the segment \(t w\) in the slice \(Aw=0\), Taylor's theorem gives \(E(y)-E_*\ge\|w\|_2^2/200\), with equality of energies only for \(w=0\). This proves Theorem 1. [Interval Hessian](basin.py) · [Rotation-balanced test](slice_basin.py)

## 4. A positive-width result for unrestricted minimizers

Let \(X\) be a stationary configuration with \(E(X)\le E_*\). Every global minimizer meets these conditions. Choose the pair \(a,b\) in Theorem 2, let \(u=|a+b|/2\), and replace them by the two poles \(\pm(a-b)/|a-b|\), with the sign chosen to match \(a\). Call the result \(Y\). First consider \(u\le1/520000\). The two moved points each travel a chord distance \(e\) with
\[
 e^2=\frac{2u^2}{1+\sqrt{1-u^2}},\qquad e<2\cdot10^{-6}.
\]
Originally all inner products were at most \(0.59\). Thus they are below \(0.60\) after this displacement, and all initial pair distances exceed \(0.90\).

Write \(\xi_i=y_i-x_i\). The ambient energy gradient at a stationary point on the sphere is
\(\nabla_i E=-\frac12(\sum_{j\ne i}|x_i-x_j|^{-1})x_i\). Since \(x_i\cdot\xi_i=-|\xi_i|^2/2\), the total linear increment is at most \(\frac{9}{2(0.90)}e^2\). Along the straight chords each pair distance is at least \(0.90-2e\) and the ambient Hessian of \(1/|s|\) has largest eigenvalue \(2/|s|^3\). Also
\(\sum_{i<j}|\xi_i-\xi_j|^2=10\sum_i|\xi_i|^2-|\sum_i\xi_i|^2\le20e^2\).
Taylor's theorem therefore yields
\[
 E(Y)\ \le\ E(X)+\left[\frac9{2(0.90)}+\frac{20}{(0.90-2e)^3}\right]e^2
       \ <\ E_*+33(2\cdot10^{-6})^2 .
\]
Apply Section 3 to \(Y\), then add \(\sqrt2 e\) for the two displacements back to \(X\). The norm of the ten resulting chord errors is below \(0.000322369<1/3000\). Local uniqueness in the rotation-balanced slice proves the claim for \(u\le1/520000\). [Exact numerical inequalities](audit.py)

### Extending the angular tolerance by measuring the tilt energy

Assume \(1/520000\le u\le1/20000\) and put \(v=1-\sqrt{1-u^2}\). The preceding chord Taylor estimate with the actual \(e\) gives \(\delta_Y=E(Y)-(1/2+28g)\le33.001u^2\), using the positive lower cutoff on \(u\) to absorb \(3\cdot10^{-21}\). Throughout this interval equation (2) gives
\[
 \sum_i (z_i^2-h^2)^2\le33.001u^2/(7\eta),\qquad
 \sum_{i<j} B(c_{ij})\le33.001u^2/\eta .
\]
Apply the same octagon-slot argument with these bounds. Sharing a slot would give \(c>0.9\). Two consecutive vertices of the same height sign would have \(c>0.67\) and inner product above \(0.60\). Both are excluded. The half-angle parameter for every absolute height is in \([0.2205,0.223]\). Same-height-sign pairs have relative cosines in \([-0.03,0.03]\) or \([-1,-0.999]\), opposite-height-sign pairs in \([0.677,0.738]\) or its negative. Here and below all endpoint comparisons, angle-error budgets and rounding directions are checked with rational intervals. [Tilt verifier](tilt_bound.py)

Use a second rational kernel with the same \(h,g\), the same block basis and \(\eta=0\) in (1). Polar reflection makes the first height positive. The sign of the second height then selects its interval, so these four rectangles suffice for the inequality. The four exact Bernstein replays respectively take 1,242, 151, 20,706 and 2,500 terminal boxes. Keep the cosine moment \(S=\sum_i p_{1,0}(z_i)\cos\phi_i\) in (2), with the azimuth measured from the horizontal displacement of the poles. All other Gram terms are nonnegative, hence
\[
 E(Y)\ge\tfrac12+28g+\tfrac12 S^\top F_{1,0}S.
\]
[Second kernel](tilted-kernel.json) · [Rectangle and constant verifier](tilt_bound.py)

In these coordinates the two original poles are \((u,0,\pm\sqrt{1-u^2})\). For a free vertex put \(s=z^2,\ r=\sqrt{1-s}\), and \(c=\cos\phi\). Its inner products with the poles shift from \(\pm z\) to \(\pm z+urc\mp vz\). The linear increment of the two interactions is \(uL(s)c-vJ(|z|)\), where
\[
 L(s)=r[f'(z)+f'(-z)]=\frac{(2-r)\sqrt{1+r}}{2r^2},
 \qquad J(z)=z[f'(z)-f'(-z)] .
\]
Use the rational vector \(b\) from the second coefficient file and approximate \(L(s)\) by \(b^\top p_{1,0}(z)=b_0+b_1(2s/m^2-1)\). At \(s=h^2\) the value and derivative errors are enclosed explicitly. Uniform interval evaluation of \(L''(s)/2\) on the height band above bounds the Taylor remainder by a constant times \((s-h^2)^2\). The sum of absolute interpolation errors, multiplied by \(u\), is less than \(0.04240u^2\). Completing the square gives
\[
 \tfrac12 S^\top F_{1,0}S+u b^\top S
 \ \ge\ -\tfrac12 u^2 b^\top F_{1,0}^{-1}b
 \ >\ -2.86266u^2 .
\]

For clarity, the remaining cap energy estimate can be verified directly. Write \(U=1/20000,\ C=1/(1+\sqrt{1-U^2})\), so \(v\le Cu^2\), and let \(z_-,z_+\) enclose all absolute heights. The two Taylor curvatures \(f''\) are bounded below by \(P=f''(z_- - U-CU^2)\) and \(M=f''(-z_+-U-CU^2)\) after ordering the poles. The squared terms from the two Taylor increments contribute at least
\[
 \tfrac12 u^2(1-z_+^2)(P+M)\sum_i\cos^2\phi_i
       -8u^3 C z_+(P+M).
\]
Each cosine square has angular Lipschitz constant one. Their sum in an exact regular octagon is four in every orientation. In the actual configuration it is at least \(4-\sqrt8(\pi/8)\sqrt{32\delta_Y/\eta}\), by the optimal-anchor estimate. Combine this with the pole-pair gain \(1/(2\sqrt{1-u^2})-1/2\ge u^2/4\) and the linear term \(-8Cu^2J(z_+)\). The resulting lower bound exceeds \(2.98943u^2\), in addition to the first harmonic \(u\sum_i L(s_i)\cos\phi_i\).

After the square completion, interpolation error, and the original offset \(3\cdot10^{-21}\), these estimates yield \(E(X)-E_*>0.0843u^2\), contradicting \(E(X)\le E_*\). This excludes the entire shell and finishes Theorem 2. The proof still requires a way to force some pair into the stated angular tolerance to obtain unrestricted uniqueness for ten charges.

### Local energy response with eight freely relaxing charges

The leading coefficient can also be computed at the antiprism itself. Displace the two poles to \((u,0,\pm\sqrt{1-u^2})\). Near \(P\), for a chosen horizontal orientation of the reference squares, minimize over the ring coordinates after fixing one azimuthal coordinate as the rotation gauge. The resulting local branch has
\[
 E_{\mathrm{loc}}(u)=E_*+\gamma u^2+O(|u|^3),\qquad
 0.27423998760<\gamma\le0.27423998761 .
\]
The quadratic coefficient is the same for every horizontal tilt direction. To see this, take the full tangent Hessian at \(P\) and restrict both polar tangents to the same horizontal displacement. The infinitesimal rotation about the pole axis lies in the kernel and has a nonzero first azimuthal coordinate. Minimizing the quadratic form over all ring tangents is therefore equivalent to fixing that coordinate to zero. The resulting quadratic form in the two horizontal tilt components inherits the quarter-turn symmetry of the antiprism and is a scalar multiple of the squared norm. Releasing the choice of square orientation amounts to minimizing the reduced energy over the direction of the tilt. The Taylor remainder is uniform on this circle, so the leading coefficient also holds after minimization over orientation.

For the horizontal unit direction let \(G\) be the remaining 15-by-15 ring Hessian, \(b\) its vector of mixed derivatives with the common tilt, and \(c\) the corresponding unrelaxed second derivative. The exact interval test verifies \(G>0\). The implicit function theorem gives a smooth local branch of minimizing ring coordinates, with derivative \(-G^{-1}b\). Consequently \(2\gamma=c-b^\top G^{-1}b\). To enclose it, bound the symmetric augmented matrix with blocks \(G,b,c-2s\) above and below by rational matrices. At the lower stated \(s\) the lower matrix is positive definite. At the upper \(s\) even the upper matrix fails positive definiteness. Both tests use integer leading minors. This is a local response coefficient and its computation does not enlarge the angular interval certified above. [Exact coefficient verifier](tilt_response.py)

## 5. An independent energy penalty for unequal ring populations

With two antipodal poles and the other eight points on two arbitrary latitudes, we obtain explicit lower bounds even with unconstrained azimuths. Splits \(0+8,1+7,2+6,3+5\) have energies above \(34.25,33.37,32.92,32.75\), respectively.

For the latitudes \(\theta_1,\theta_2\), put \(\alpha=(\theta_1+\theta_2)/2,\ \beta=(\theta_1-\theta_2)/2,\ q=\sin^2\beta\). Let \(t\) be squared chord distance between two azimuths on the unit circle. Then a cross-ring squared chord is \(t\cos^2\alpha+(4-t)q\le t+(4-t)q\). Put \(F(t)=t^{-1/2}\), \(K_q(t)=[t+(4-t)q]^{-1/2}\), and denote the regular \(s\)-gon energy under \(K\) by \(J_s(K)\), taking it to be zero for \(s=0,1\). Both \(K_q\) and \(F-K_q\) are completely monotone on \((0,4]\). In each alternating derivative of \(K_q\) the factor \((1-q)^j\) is at most one and its denominator is at least the one for \(F\). Regular polygons minimize these potentials on the circle by the sharp-configuration theorem. Apply it to the combined eight azimuths for \(K_q\), and on each ring for the remainder \(F-K_q+(\sec\theta_i-1)F\). Coincident azimuths on distinct latitudes follow by continuity when \(q>0\). [Cohn and Kumar](https://arxiv.org/abs/math/0607446)

For ring counts \(k,l\) this gives the angular lower bound
\[
 \sec\theta_1 J_k(F)+\sec\theta_2 J_l(F)+J_8(K_q)-J_k(K_q)-J_l(K_q).
\]
Add the pole-pair energy \(1/2\) and the \(kV(\sin\theta_1)+lV(\sin\theta_2)\) terms. For \(k,l>0\), interval subdivision uses \(x_i=\tan(\theta_i/2)\) and \(q=(x_1-x_2)^2/[(1+x_1^2)(1+x_2^2)]\). If some \(|x_i|>31/32\), the closest pole interaction exceeds \(32/\sqrt 2\), while each of the other 44 pair interactions is at least \(1/2\). In the remaining domain integer arithmetic with outward rounding to multiples of \(2^{-44}\) proves the three thresholds with 11,900, 29,035 and 20,615 terminal rectangles. For the \(0+8\) split the lower bound is minimized at zero latitude. [Independent verifier](latitude_counts.py)

## 6. Scope of the benchmark comparison

The official-format file reuses our nine-point certificate and our ten-point candidate from [submission 620](https://github.com/OpenRSI-Foundation/physics-commons/issues/620). For ten points it adds four new three-point SDP pieces. After exclusion and coverage the program returns the box \([-1,-0.95]\times[0.4,0.52]\) for the smallest and largest inner products. Its area fraction is 0.0030131. The most distant pair of every minimizer has angular separation at least \(\arccos(-0.95)=161.8051\ldots^\circ\). The global lower bound, unrestricted uniqueness and local interval proofs have different tests. The official program gives L1 for the energy and two-parameter exclusions. Sections 1–5 use the public, standalone certificates in these materials. The classical candidate and earlier claims of unrestricted proofs are cited in the official task. [Reproduction](README.md) · [Three-point energy bounds](https://arxiv.org/abs/1103.0485)
