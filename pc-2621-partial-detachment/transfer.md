# From horizontal roots to matrix-valued nonnormal surface branches

The following analytical extension uses the boundary and hopping blocks. It permits noncommuting matrices and no reflection test. [The explicit star calculation](bands.md) also resolves the exceptional values where the regular-arc hypotheses below need not hold. The one-dimensional transfer ingredients have precedents listed in [review.md](review.md).

## Data and regular regions

Take $n\ge1$ independent open horizontal matrices $C_i$ of the form (7)'s $C$, each of size $N_i=3m_i$. The vertical length $M$ and all $N_i$ are proportional to $N$. Allow arbitrary $b\times b$ matrices $A,B,D,L,R$ polynomial in these commuting variables, with complex scalar coefficients. Use the nearest-row equation
$$
       A v_{j+1}+ B v_j+D v_{j-1}=zv_j,\qquad
       v_0=L v_1,\quad v_{M+1}=R v_M.                         \tag{12}
$$
All terms are fixed finite polynomials in the original open shifts. Thus these are fixed-range samples, with end modifications $DL,AR$. At each horizontal tuple $\xi$ replace $C_i$ by $\xi_i$. This is exact by horizontal diagonalization, regardless of the conditioning of the eigenvectors. Assume $A,D$ invertible at the labels under consideration. All claims below apply on compact regular parameter patches, with the specified conditions uniform up to their boundaries. The horizontal measure is the product of the three equally weighted uniform-angle laws in (8).

For each such tuple and energy set
$$
 T=\begin{pmatrix}A^{-1}(zI-B)&-A^{-1}D\\ I&0\end{pmatrix},\quad
 J=\binom{I}{L},\quad K=(I,-R),\quad W=\bigwedge^b T,
 \quad a=\bigwedge^b J,\quad l=\bigwedge^b K.
$$
Order the $2b$ transfer roots by increasing modulus. Off the middle equality $|\beta_b|=|\beta_{b+1}|$, the product $\Lambda$ of the $b$ largest roots is a simple isolated eigenvalue of $W$, even with internal Jordan collisions within the two groups. Let $\Pi$ be its spectral projection and $d=l\Pi a$. Use any analytic continuation inside a gap patch. We require that $d$ not vanish identically in an energy component used for isolated zeros. For a gap patch with a given contour require $d$ nonzero on the contour, and the middle separation throughout its closed interior. No diagonalizability of $T$ is required here.

### Isolated surface law

In such a window the exact eventual number of vertical levels per tuple is the number of zeros of $d$ inside, with multiplicity. A cluster of multiplicity $k$ about an isolated zero has energy error $O(q^{M/k})$, for some $q<1$, locally for a fixed label or uniformly under a common order-$k$ lower estimate. The normalized number of such levels divided by $\prod N_i$ on a Jordan-measurable horizontal patch tends to the integral of the zero count in the patch with the stated horizontal measure. The same assertion holds for continuous test functions of the level energies. Thus a patch of positive measure with a positive count produces order $N^n$ levels in dimension $n+1$. Their limiting loci on such an open patch are the closures of the zero images, with limits taken from inside the patch.

Indeed,
$$
                 \det(KT^M J)=lW^M a
                         =\Lambda^M(d+O(q^M)).                 \tag{13}
$$
The first equality is exterior algebra. The determinant on the left is $\det(z-H_{\rm vert})/(\det A)^M$: eliminate $v_2,\ldots,v_{M+1}$ successively using $A$ and the end equations, or use the resulting constant determinant factors and the leading coefficient. This keeps algebraic multiplicities. The error in (13) follows from integrating the resolvent of $W/\Lambda$ on an intermediate circle around the remaining eigenvalues. Its constant can be bounded by the resolvent supremum times the two boundary norms. A strict uniform modulus gap gives a common choice by compactness. The argument principle, or Rouché on small isolating disks, gives the counts, displacements and continuity of the multisets. A finite patch cover and the angular brackets give the Riemann sums, also when some roots coincide.

For localization choose $\varrho$ strictly between the two middle moduli. Let $Q_-,Q_+$ be the two transfer subspace projections below and above $\varrho$. For $w_j=\varrho^{-j}(v_{j+1},v_j)^t$ with block-column notation,
$$
   w_j=(T/\varrho)^j Q_- w_0+
             (T/\varrho)^{-(M-j)}Q_+ w_M .                   \tag{14}
$$
Both terms decay exponentially from their respective ends by contour bounds. The exact end amplitudes are obtained from the null space of $KT^M J$ at the actual level, with $w_0=Jv_1$. A left column follows from the adjoint chain at $\bar z$, interchanging the forward and reverse adjoints, with end modifications $(DL)^*,(AR)^*$ factored using the invertible new couplings. Its middle roots are reciprocal conjugates and its gauge is reciprocal. Multiplying back by $\varrho^j$ and the horizontal profiles gives physical profiles. The two ends need not separate into two individual eigenvectors at a resonance. These statements on eigenvectors do not count a Jordan chain as independent waves.

The projection in $d$ is the top exterior line of $Q_+$. Its contraction vanishes exactly if the left boundary space intersects $\operatorname{ran}Q_-$ nontrivially, or the right boundary annihilates some nonzero vector in $\operatorname{ran}Q_+$. This gives the two half-space tests in the balanced representation. Neither test equates a small singular value to an eigenvalue.

### Regular leading arcs and contact

At a regular middle equality assume there are exactly two distinct simple dominant eigenvalues $\Lambda_1,\Lambda_2$ of $W$, separated in modulus from the rest. Suppose $d_i=l\Pi_i a\ne0$ and $\partial_z h\ne0$ for $h=\log(\Lambda_1/\Lambda_2)$ on a local chart. Then the leading spectrum there fills $\Re h=0$. On a compact subarc with $h$ injective the vertical count per tuple in a thin chart with that imaginary range is
$$
                 \frac M{2\pi} |\Delta\Im h| + O(1).
$$
To see this, divide by $\Lambda_2^M$. Shrink the chart to obtain $d_1 e^{Mh}+d_2+O(q^M)$ with all remaining terms exponentially small and $d_i$ bounded away from zero. Zeros must satisfy $|\Re h|=O(1/M)$. In the $h$ chart the two-term equation is $Mh-\log(-d_2/d_1)=2\pi i j$. In an interior rectangle each mesh point has one nearby solution by contraction for large $M$ (the logarithm and its derivative are bounded). On circles of radius $M^{-2}$ about those solutions the two-term residual is bounded below by a constant times $M^{-1}$. Outside these circles in the narrow strip the same bound follows from the distance to $2\pi i\mathbb Z$ in the transformed variable and the bounded derivative of the logarithm. Rouché gives the claimed count up to endpoints. Thus on patches of positive horizontal measure the regular bulk counts scale as $N^{n+1}$. An isolated level attached to a regular horizontal patch contributes one factor of $M$ fewer.

At fixed external parameter compute the distance at equal horizontal label between the two loci, keeping endpoint limits. For a global separation minimize over two independent labels. When the loci in a compact region are exhausted by closures of the above patches and any separately checked degeneracies, a vanishing distance gives the contact set. For algebraic hopping parameters these sets can be described by real polynomial tests: take the three radial segments as horizontal domain, express eigenvalues and moduli by real and imaginary parts, select separated invariant subspaces by commuting projections with the required spectra, and take closures by the quantified neighborhood condition. The projection for a simple wedge eigenvalue is also the adjugate divided by the derivative of the characteristic polynomial there. Projections of semialgebraic sets allow elimination of the auxiliary variables. For a threshold as a function of a parameter take the closure of the detached family **including** that parameter before comparing at a disappearing branch. Distinguish contact from a disappearing outlier of some other type. These statements require verification of exhaustion. A persistent multiple maximum or an identically cancelled leading coefficient cannot be handled just by drawing the equimodular set.

One can add several independent normal chains of form (12) by Kronecker sums on separate orbital factors, sharing the same horizontal tuple. The levels add with algebraic multiplicity by triangularization. Replacing $c$ regular bulk choices by isolated roots removes $c$ factors of size $N$, even when projected images overlap. The gap between the resulting sums must be checked afresh. [The higher-codimension example](gauge.md) shows one isolation condition. This procedure requires simultaneous reduction in the horizontal directions. The separate finite-walk theorem in [proof.md](proof.md) does not.
