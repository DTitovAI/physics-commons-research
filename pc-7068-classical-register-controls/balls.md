# Unequal-dimensional ball systems have no continuous reversible interaction

**Denis Titov, Independent researcher.** Supplement to the [classical–quantum classification](proof.md). Jacob Damböck previously submitted a stronger theorem for unequal balls, covering disconnected joint groups as well. We supply this alternative argument for the connected case for comparison and credit the earlier result. [Prior submission #425](https://github.com/OpenRSI-Foundation/physics-commons/issues/425) · [Pinned earlier proof](https://github.com/misterjac/physics-commons-pc7068/blob/d198e0b490655b5eaaa050c8d07135ef91ba3427/proof.md)

## Statement

Let two normalized state spaces be closed Euclidean balls in real dimensions \(p,q\ge2\), with all local effects. Let compact connected local groups \(H_A,H_B\) act transitively on their respective pure-state spheres. Assume local tomography and an admissible compact connected joint matrix group \(G\) containing the local product group, as in the public problem. If \(p\ne q\), every element of \(G\) acts as a product of rotations. In particular it preserves every product as a product, including products of mixed states. The theorem allows different local transitive groups and makes no assumption that the composite contains all positive tensors.

This is the unequal-ball milestone described in the [public catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json). The original article treats two systems of the same type and explicitly asks about unequal dimensions in its discussion. We use its first-order positivity method and its classification of sphere-transitive local representations. The argument below uses paired generator components and a Lie bracket to handle the exceptional mixed pairs. The full catalogue problem also permits general convex state spaces and discrete joint groups. [Masanes, Müller, Pérez-García and Augusiak](https://arxiv.org/abs/1111.4060) · [Vienna problem 42](https://oqp.iqoqi.oeaw.ac.at/reversible-dynamics-on-composite-systems)

## 1. The admissible tangent space

Write \(A=\mathbb R^p,B=\mathbb R^q,E_A=\mathbb R\oplus A\) and similarly \(E_B\). Let \(\hat a=(1,a)\), \(u=(1,0)\). Normalized local reversibles preserve the ball centre and act orthogonally. For \(\|a\|=1\), \(\widehat{-a}^{\,t}/2\) is a valid effect annihilating \(\hat a\). For \(X\in\mathfrak g\), differentiate the probability of the product of this effect and any effect on \(B\), on the orbit of \(\hat a\otimes\hat b\) under \(\exp(tX)\). It is nonnegative for both signs of \(t\) and vanishes at zero. Since the states and effects on \(B\) each span, this gives
\[
  (\widehat{-a}^{\,t}\otimes I)X(\hat a\otimes I)=0 .
\]
There is an identical constraint with the two factors exchanged. On one factor, a matrix \(M=\left(\begin{smallmatrix}c&r^t\\s&D\end{smallmatrix}\right)\) satisfies \(\widehat{-a}^{\,t}M\hat a=0\) for every unit \(a\) exactly when \(r=s\) and \((D+D^t)/2=cI\). This follows by replacing \(a\) by \(-a\) and then polarizing the quadratic identity. Define
\[
 R_S=\begin{pmatrix}0&0\\0&S\end{pmatrix},\quad S^t=-S,\qquad
 T_x=\begin{pmatrix}0&x^t\\x&0\end{pmatrix}.
\]
The one-factor subspace is \(\mathcal D_A=\mathbb RI\oplus R_{\mathfrak{so}(A)}\oplus T_A\). Applying the first identity to matrix coefficients on \(B\) puts \(X\) in \(\mathcal D_A\otimes\mathrm{End}(E_B)\), and the second puts it in \(\mathrm{End}(E_A)\otimes\mathcal D_B\). Their intersection is \(\mathcal D_A\otimes\mathcal D_B\), by taking linear complements. Normalization \((u^t\otimes u^t)X=0\) removes \(I\otimes I,I\otimes T,T\otimes I,T\otimes T\) separately. The five surviving terms are
\[
 R_S\otimes I+I\otimes R_T+C+U+V,\qquad
 C\in R_{\mathfrak{so}(A)}\otimes R_{\mathfrak{so}(B)},\quad
 U\in R_{\mathfrak{so}(A)}\otimes T_B,\quad V\in T_A\otimes R_{\mathfrak{so}(B)} .
\]

## 2. The two interaction components must occur together

If \(V=0\) for a particular \(X\), the \(B\)-marginal evolves autonomously by \(e^{tT}\). For an initial pure \(b\) it stays pure. A state with a pure \(B\)-marginal is a product here: conditioning on an \(A\)-effect and its complement gives two unnormalized positive \(B\)-vectors summing to the pure marginal. Positivity follows by testing all local \(B\)-effects. Both vectors therefore belong to the same extreme ray. Testing a spanning set of \(A\)-effects determines the joint state by local tomography.

Write \(U=\sum_j R_{S_j}\otimes T_{e_j}\) in an orthonormal basis of \(B\). Differentiate the tensor product of the evolved marginals at the initial state \(\hat a\otimes\hat b\). On the correlation block, after cancelling the two local rotations, the identity is
\[
 C(a\otimes b)+\sum_j S_j a\otimes e_j
   =\Big(\sum_j b_jS_j a\Big)\otimes b .
\]
The right side is even in \(b\), so \(C(a\otimes b)=0\) by comparing \(b\) and \(-b\). These tensors span. For each \(j\), take unit \(b\perp e_j\) and contract with \(e_j\) to get \(S_j a=0\) for every \(a\). Thus \(V=0\) implies \(U=C=0\); exchanging factors gives the reverse implication. Let \(\mathfrak l\) be the subspace of elements of \(\mathfrak g\) consisting only of the two local rotations. The two projections induce **injective** maps of \(H_A\times H_B\)-modules
\[
  W=\mathfrak g/\mathfrak l\ \lhook\joinrel\longrightarrow\ 
  \Lambda^2 A\otimes B,\qquad W\ \lhook\joinrel\longrightarrow\ A\otimes\Lambda^2 B .
\]
Here skew matrices are identified with two-forms using the Euclidean metrics. Sphere transitivity makes \(A,B\) real irreducibles. A nonzero \(W\), restricted to \(H_A\), would contain a copy of \(A\) in \(\Lambda^2A\), by the two injections and compact complete reducibility. The equivalent statement holds on \(B\).

## 3. Only three representations survive the first test

Use the classification of effective compact connected linear groups transitive on a sphere, in Table I and Appendix A of [Masanes et al.](https://arxiv.org/pdf/1111.4060). If a group contains \(-I\), it has no nonzero intertwiner from \(A\) to \(\Lambda^2 A\), since the central element has opposite actions. This removes the unitary, compact symplectic and symplectic product groups, the real spin representations of \(\mathrm{Spin}(7)\) and \(\mathrm{Spin}(9)\), and \(\mathrm{SU}(k)\) for even \(k\). For \(\mathrm{SO}(d)\), changing the signs of two axes preserves an invariant rank-three tensor. The set of indices occurring an odd number of times in a nonvanishing coordinate must therefore be either empty or all the indices. Three occurrences have odd total parity, so for \(d\ge2\) this requires \(d=3\). For \(\mathrm{SU}(k)\) with odd \(k\ge5\), central scalar weights on the complexification of the real standard space are \(1,-1\) modulo \(k\); on its second exterior power they lie in \(\{0,2,-2\}\). These sets are disjoint. Thus only the following possibilities need further consideration:

| group | real dimension | representation |
| --- | --- | --- |
| \(\mathrm{SO}(3)\) | 3 | real standard |
| \(\mathrm{SU}(3)\) | 6 | underlying real space of the complex standard |
| \(G_2\) | 7 | imaginary octonions |

For a pair of unequal survivors, name the factors so that \(A\) is either the 3-dimensional standard or the 7-dimensional \(G_2\) representation, and \(q=\dim B>3\). The ordered dimension pairs are then \((3,6),(3,7),(7,6)\). For either choice of \(A\), its real commutant is \(\mathbb R\) and it occurs exactly once in \(\Lambda^2A\). A generator for the intertwiner is \(x\mapsto L_x\), with \(L_x a=x\times a\), satisfying \(L_xx=0\) and
\[
 L_x^2=xx^t-\|x\|^2I .
\]
For \(p=3\) these are the ordinary vector product identities. For \(p=7\), the imaginary octonion cross product has these identities by alternativity, and \(\Lambda^2\mathbf7=\mathbf7\oplus\mathbf{14}\) as real irreducibles. The real commutant is scalar, also because a real irreducible of odd dimension cannot have complex or quaternionic commutant. [Baez on octonions](https://arxiv.org/abs/math/0105155) · [Karigiannis, Section 2](https://arxiv.org/abs/math/0702077)

## 4. A Lie bracket rules out each mixed exceptional pair

Suppose \(W\ne0\). Its \(A\)-type in the first injection must be the type \(A\) alone by the second injection. Its image there is therefore contained in \(L_A\otimes B\). The real product module \(A\otimes B\) is irreducible: its equivariant endomorphisms are \(\mathrm{End}_{H_A}(A)\otimes\mathrm{End}_{H_B}(B)=\mathrm{End}_{H_B}(B)\), a division algebra. An invariant proper subspace would have an equivariant projection. Thus the first image is all of \(L_A\otimes B\).

Choose an equivariant lift from this image to \(\mathfrak g\) by taking an invariant complement to \(\mathfrak l\). The local components of this lift vanish because each is trivial under one local factor, whereas neither \(A\) nor \(B\) contains a fixed vector. Its \(V\) component must on a simple tensor take the form \(T_x\otimes R_{K_y}\), for an equivariant linear map \(K:B\to\mathfrak{so}(B)\), using the scalar commutant on \(A\).

To remove \(C\), average the Euclidean inner product on the joint space over compact \(G\). Its restriction is block scalar for the four inequivalent irreducible local modules \(\mathbf1,A,B,A\otimes B\). This follows by the spectral theorem on each module and the absence of intertwiners between distinct modules. Hence the correlation-to-correlation diagonal block of each element of \(\mathfrak g\) is Euclidean skew. The restriction of \(C\) to that block is symmetric, as a sum of products of two skew matrices on different factors. The local rotations are skew and \(U,V\) have zero such block. Thus \(C=0\). We have proved that \(\mathfrak g\) contains, for **every** \(x\in A,y\in B\),
\[
 X(x,y)=R_{L_x}\otimes T_y+T_x\otimes R_{K_y}.
\]

The bilinear product \(y*z=K_yz\) on \(B\) is alternating. For \(B=\mathbf7\), this is again the unique cross product intertwiner up to scalar. For \(B=\mathbb C^3\) as a real \(\mathrm{SU}(3)\)-module, the stabilizer \(\mathrm{SU}(2)\) of a unit vector \(y\) fixes precisely the real span of \(y,iy\). Hence \(K_y y=c y+d iy\) there, with the same real \(c,d\) on the entire unit sphere by equivariance and transitivity. The left side is even under \(y\mapsto-y\) and the right side is odd. This proves \(K_yy=0\), and polarization gives alternation.

Fix any unit \(x\), abbreviate \(X(x,y)=X_y\) and put \(P=\operatorname{diag}(0,I-xx^t)\). The mixed products \(R_{L_x}T_x,T_xR_{L_x}\) vanish, \(R_{L_x}^2=-P\), and \(T_x^2=I-P\). Multiplication gives
\[
 [X_y,X_z]=I\otimes R_{[K_y,K_z]}
 -P\otimes R_{[K_y,K_z]+yz^t-zy^t}.
\]
Since \(P\notin\mathcal D_A\) and the bracket belongs to \(\mathcal D_A\otimes\mathcal D_B\), applying the quotient by \(\mathcal D_A\) on the first factor forces
\[
 [K_y,K_z]=zy^t-yz^t. \tag{1}
\]
Applied to \(w\), the right side of (1) sums to zero cyclically in \(y,z,w\). By alternation, the corresponding cyclic sum of its left side is twice \(y*(z*w)+z*(w*y)+w*(y*z)\). The Jacobi identity follows and gives \([K_y,K_z]=K_{y*z}\). In (1) the right sides for pairs of basis vectors span all of \(\mathfrak{so}(q)\), whereas \(K_{y*z}\) always belongs to a space of dimension at most \(q\). Consequently \(q(q-1)/2\le q\), contrary to \(q>3\).

It follows that \(W=0\). Every Lie algebra element is therefore a sum of two local skew rotations. A connected matrix Lie group is generated by exponentials of its Lie algebra; each such exponential is a product of rotations. This proves the assertion. Equal ball dimensions would require a different last step: on two 3-dimensional balls the ordinary cross product does satisfy (1), consistent with reversible two-qubit interactions.

## Verification and extent

The [Lean lemmas](NoInteraction.lean) check the step from the cyclic commutator to the adjoint representation, and the numerical dimension obstruction. The [finite checks](verify.py) exercise the tangent identities, the exceptional cross products and the three-dimensional control. The published catalogue describes a Lean milestone. This submission supplies a written proof of that mathematical statement, requests mathematical review, and makes no official checker-score claim.
