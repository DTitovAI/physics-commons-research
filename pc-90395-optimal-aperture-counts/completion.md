# Simultaneous completion by a connected subcomplex

## A general lemma

Let $H_p$ be the compact body of $p$ complex coefficients $a_0,\ldots,a_{p-1}$ for which the lower triangular Toeplitz matrix $A$ with that first column is contractive. Define its cost by
$$
 j(A)=\operatorname{rank}(I-A^*A),\qquad 0\le j(A)\le p .
$$
On a product of finitely many such bodies, **any continuous odd system of $2Q$ real equations has a zero of total cost at most $Q$**. Here odd means that simultaneous negation of every coefficient negates the map to $\mathbb R^{2Q}$. Different sizes are allowed. Zero-size factors can be discarded. This conclusion concerns existence, without a claim about numerical conditioning.

### Coordinates retaining the cost

There is an odd homeomorphism from the ordinary closed unit ball in $\mathbb C^p$ onto $H_p$. Under this homeomorphism the sublevel set of cost $\le j$ for $0\le j<p$ is the sphere $S^{2j+1}$ in the first $j+1$ complex coordinates. Cost at most $p$ allows the whole ball.

To verify it, let the first coordinate be $a$. For $|a|=1$ the column norm forces $A=aI$, of cost zero. For $|a|<1$ set
$$
 V=(A-aI)(I-\bar a A)^{-1},\qquad
 A=(aI+V)(I+\bar a V)^{-1}.
$$
These are triangular Toeplitz, $V$ strictly lower triangular. Such a $V$ is just a size $p-1$ triangular Toeplitz matrix $B$ in rows $2,\ldots,p$ and columns $1,\ldots,p-1$, with zeros elsewhere. The identity
$$
 (I+\bar a V)^*(I-A^*A)(I+\bar a V)=(1-|a|^2)(I-V^*V)
$$
proves equivalence of contractivity and $j(A)=1+j(B)$. Use the remaining ball coordinates divided by $\sqrt{1-|a|^2}$ to produce $B$ recursively, ending at size zero. This gives a continuous bijection, including at $|a|=1$ since the first column tail then tends to zero by contractivity. Compactness gives a homeomorphism. The recursion is odd under simultaneous negation, and the rank recursion proves the sphere assertion, even when some preceding coordinates vanish.

### Connectivity and the zero

Give each ball a finite CW structure by constructing its boundary from $S^1$ through the nested coordinate spheres $S^3,S^5,\ldots,S^{2p-1}$ and attaching the interior cell at the end. One may insert the intermediate real coordinate spheres and attach two hemispheres at each step. The cells first available at cost $j<p$ have dimensions $2j$ and $2j+1$ (two hemispheres in each relevant dimension starting from two vertices), and the interior has dimension $2p$. In the product CW structure the union $X_Q$ of points of total cost at most $Q$ is a subcomplex. Every excluded cell has dimension at least $2Q+2$.

The full product is contractible. Thus $X_Q$ is $2Q$-connected. For example a sphere map of dimension at most $2Q$ can first be made cellular in this subcomplex, extended over the ball in the product and made cellular relative to its boundary. The extension has dimension at most $2Q+1$, so stays in $X_Q$. This uses ordinary cellular approximation, as in [Hatcher, Algebraic Topology, Theorem 4.8](https://math.uchicago.edu/~farb/algtop2023/Hatcher.pdf#page=179). The antipodal action preserves $X_Q$. An odd map from $S^{2Q}$ to $X_Q$ exists: start with opposite values on $S^0$, extend over one hemisphere of the next dimension by connectivity, and reflect on the other. Continue up to $2Q$. Composition with the proposed equations has a zero by the [Borsuk–Ulam theorem](https://www.cs.princeton.edu/courses/archive/spr05/cos598B/lec13.pdf). For $Q=0$ choose any point of cost zero. This proves the lemma.

## Application to the fixed rings

Use the [reduction and notation](proof.md), $D=2L+1,\ f=D-2n+3,\ p=D+1-f=2n-2$. A ring has zero moments through $f-1$. Since $2f>D$, its circle moment matrix through $D$ reduces, after a permutation, to an identity of size $D+1-2p$ and a block with diagonal blocks $I_p$ and off-diagonal blocks $A,A^*$, with first column of $A$ given by the moments $c_f,\ldots,c_D$. Indeed use the first $p$ and last $p$ indices, starting at zero. Thus positivity is equivalent to $A\in H_p$, and by Schur complement its rank is
$$
 D+1-p+j(A)=f+j(A).
$$
A normalized positive semidefinite Toeplitz matrix is realizable on exactly its rank many points of the circle. Represent it by vectors indexed $0,\ldots,D$. The partial shift on the first $D$ vectors is an isometry onto the span of the last $D$, by Toeplitz symmetry. Extend to a unitary in their joint span and take the spectral measure of the initial vector with the appropriate phase convention. The span is cyclic, so the nonzero weights are positive and the support size equals the rank. These moment facts are also used in [Zhang and Cui, Section 8](https://github.com/DelicateNorman/planar-acoustic-aperture/blob/432466de17ca0b3786eceee0d918da5500eff75c/proof.md).

All remaining complex moment equations are linear homogeneous in the columns, hence odd in ball coordinates. There are
$$
 Q=\sum_{m=f}^D \big(1+\lfloor(D-m)/2\rfloor\big)=2\sum_{h=1}^{n-1}h=n(n-1)
$$
complex equations. The lemma supplies a joint realization costing at most $Q$. The optional center costs $e$ separately. This proves
$$
 M_L\le e+nf+Q=e+n(2L+2)-n(n-1).
$$
For $n=1$ all moments through $D$ vanish and the same bound follows from a regular $(D+1)$-gon and the prescribed center if any. No continuous choice of the atoms themselves was used, only continuous moment coordinates. The completed array is fixed before the low-frequency limit.
