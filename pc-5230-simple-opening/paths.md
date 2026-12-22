# A free path with two hopping ranges

This lemma is used only to show that certain finite-dimensional discriminants do not vanish identically. There is no boundary potential.

Let $R$ be the superdiagonal shift on $d$ sites. Use the family

$$
 J_d=aR+\bar a R^*+bR^2+\bar b (R^*)^2.
$$

Take the real and imaginary parts of $a,b$ as four real parameters. For polynomial arguments we complexify these four coordinates. In particular the bars in the formula describe the real slice.

**Lemma.** For $0<h<d$ the characteristic polynomial of the additive $h$-fermion lift of $J_d$ (sum of the single-site operators on the exterior power) is irreducible over the complex rational function field of the parameters. In particular it is generically separable.

## 1. All real degeneracies with nonzero second hopping

For $d=2$ the eigenvalues are the two branches of the square root of $a_{\rm re}^2+a_{\rm im}^2$, giving the assertion directly. Take $d\ge3$. Write $D=d+2$ and
$$
 f(z)=az+\bar a z^{-1}+bz^2+\bar b z^{-2}.
$$
At real parameters with $b\ne0$, the fourth-order recurrence for energy $E$ has four independent initial values. Impose two successive zeros at indices $0,1$ and two at $D,D+1$. The physical interval is $2,\ldots,D-1$. Thus every eigenspace has dimension at most two.

For a double eigenvalue the two pairs of evaluation functionals have the same span, since each pair is independent and their kernels coincide. Identify the dual space of the recurrence solutions with
$$
 \mathbb C[z]/(z^2(f(z)-E)).
$$
Evaluation at $j$ corresponds to $z^j$, by the recurrence and freedom of four consecutive initial values. Hence $z^D,z^{D+1}$ belong to the span of $1,z$. Multiplying the first by $z$ shows that $z^D$ is a constant there. The constant is nonzero since the quartic has nonzero constant term. Consequently its four roots are distinct and have the same $D$th power. Their product has modulus one, so all have modulus one.

For each choice of four distinct $D$th roots, only an overall rotation of the roots and a real scaling of the symbol minus $E$ are free. Indeed the roots fix the quartic up to scale, with the phase of that scale determined modulo sign by reality on the circle. Thus the real degeneracy set away from $b=0$ is contained in a finite union of sets of dimension at most two in four parameters. It is possible to join any two simple points with $b\ne0$ by a real path of simple points avoiding $b=0$. For instance the union of rays from either endpoint through these sets and the plane $b=0$ has measure zero, so choose an intermediate point off those rays. Along these paths real increasing ranks identify the branches.

## 2. A doublet at each adjacent rank

For $0\le r\le d-2$ use the real trigonometric polynomial

$$
 g(\theta)=\prod_{j\in\{0,1,2,r+3\}}\sin\big((\theta-2\pi j/D)/2\big).
$$

Its constant term merely shifts energies and its second harmonic is nonzero. On the $D$ equally spaced angles there are four zeros and exactly $r$ negative values, at indices $3,\dots,r+2$. Take the circulant with these eigenvalues in the Fourier basis and delete coordinates $0,1$. This gives the path matrix of the symbol, since no wrap of range at most two joins retained coordinates across the cut.

The restriction has two zero modes, $r$ negative and $d-2-r$ positive modes. In fact the four null Fourier modes can correct the two deleted coordinates of any vector in the nonzero-mode space, with a two-dimensional freedom. This follows from the independence of any two columns $(1,z_j)^t$ at distinct roots. The corrected subspace has the original nonzero quadratic form and the remaining two null directions lie in its radical. We have achieved a collision at ranks $r+1,r+2$.

For $r=0$ no other pair collides there. The four consecutive roots uniquely maximize the modulus of the sum of four distinct vertices of a rotated regular $D$-gon, up to rotation. Project onto the direction of the sum and choose the four largest projections. They are consecutive, including either choice in a tie at the ends, and their sum has maximal possible modulus only when aligned with the projection. This maximum is nonzero for $D\ge5$. A second doublet would have the same sum by the cubic and leading coefficients of the quartic, independently of energy. The nonzero sum fixes the rotated consecutive set itself and hence the energy.

## 3. A complex loop exchanges the two branches

At each such collision, a first variation restricted to the doublet, modulo scalars, has real rank two. To see this, use the four Fourier modes above. The two equations on their coefficients come from the columns $(1,z_j)^t$. Phase each column by $e^{-i\theta_j/2}$ and take the sum and difference of the rows with constant factors. The constraints are then real with columns $(\cos(\theta_j/2),\sin(\theta_j/2))^t$. Use a real orthonormal basis of the kernel. Its four coordinate rows are pairwise independent, since a vector with two coordinates zero is killed by the other two independent constraints.

Variations of a real trigonometric polynomial of degree two, including constants, can prescribe arbitrary values at the four angles. This follows from the Vandermonde matrix on complexification. The compressed variation on the kernel therefore spans the real symmetric matrices of size two. Indeed rank-one forms of three distinct real lines span this space, as a nonzero homogeneous quadratic cannot vanish on three different lines. Removing constants still spans the two traceless directions.

Choose a generic real two-plane of perturbations through the collision. The two nearby eigenvalues form an analytic quadratic factor in its complexified coordinates, by separation from the rest of the spectrum (equivalently by the local spectral projection). Its discriminant has positive definite real quadratic leading term, the squared splitting of the compressed first variation. For coordinates $s,t$, take small real $s\ne0$ and write $t=su$. Dividing the discriminant by $s^2$ gives at $s=0$ a quadratic in $u$ with two simple nonreal roots. Each persists for small $s$. A loop about one such simple zero exchanges the designated pair. Use a real simple starting point close by and avoid all other discriminant zeros along the connecting arcs. One can choose the plane generically for all simultaneous doublets. The same compression argument applies to a rotated grid by using the corresponding twisted circulant. Alternatively only the designated pair needs simple branching, since every other cluster contains at most two eigenvalues and the line can be chosen to contain a real simple point.

Transport the loop back to a common simple real base along the paths in Section 1. It gives a permutation that swaps $r+1,r+2$ and at most swaps other disjoint adjacent pairs. At $r=0$ we have the single transposition $(1,2)$. Inductively, if the group contains the full symmetric group on ranks $1,\ldots,j$, conjugate $(j-1,j)$ by the loop swapping $j,j+1$. Its image joins a rank in $1,\ldots,j-1$ to $j+1$, giving the full group through $j+1$. This proves full symmetric monodromy. It does not require isolated crossings at every rank.

## 4. Exterior powers

The roots of the additive lift are the sums over $h$-subsets of the one-body branches. No two different subsets have identically equal sums. Otherwise exchange two indices having different coefficients in the difference by monodromy and subtract the two identities. This forces equal one-body branches. Since the symmetric group acts transitively on the subsets, a monic polynomial factor selecting some of their sums must select all or none. Equivalently one may continue the one-body branches in that factor and apply the analytic identity theorem. This proves the lemma, including the absence of repeated generic roots.

The conclusion also holds for a monic characteristic polynomial in more parameters that specializes to this one. A factorization over the rational function field gives monic factors over the polynomial ring by integrality, and specialization preserves their degrees.
