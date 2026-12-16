# Counting at a prescribed power

Use the evolution, hypotheses and notation of [bulk.md](bulk.md). We prove the two assertions below. All compactness claims concern infinite chains. An end created by numerical truncation could contribute the opposite index.

## 1. Pump theorem

For every $0\le r\le R$ the normalized stationary equation (2), modulo global phase, has an integer count
$$
                     \nu(r)=J(A_+)-J(A_-).                         \tag{5}
$$
At a regular power, meaning that the derivative in the setting and normalized ray variables is invertible at every zero, this is the sum of the signs specified below. In particular there are at least $|\nu|$ distinct setting-ray pairs. At singular powers nonzero count still forces existence. If $\nu\ne0$, a compact connected set of solutions reaches from zero power to $R^2$ in the space of settings, rays and powers. The claim includes preservation of existence under deformations keeping the hypotheses and the integer. It does not select a unique branch or guarantee a solution at every chosen setting.

### Equation as a section

Use the Hilbert manifold of unit vectors modulo phase, with the usual charts choosing the phase of the inner product with a reference unit vector to be positive real. The horizontal tangent at a representative $u$ is $u^\perp$ for the complex inner product. With real scalar product $\operatorname{Re}\langle\cdot,\cdot\rangle$, the value in (2) lies in
$$
                          Y_u=(iu)^{\perp_{\mathbb R}}
$$
by (1). Both input and output rotate by the same phase, so this is a section over the product of the circle and projective space. A local output trivialization uses projection along the **fixed** $iu_0$ onto $Y_{u_0}$, invertible on $Y_u$ near $u_0$.

At a zero the real derivative $L$ maps $\mathbb R\oplus u^\perp$ to $Y_u$. Stabilize by one real identity on both sides and identify the spaces by
$$
       (a,v,b)\longmapsto (a+ib)u+v,\qquad
       (y,b)\longmapsto y+ibu.
$$
Here $a$ is measured in the oriented circle coordinate. The result differs from the complex linear $A_\theta$ by a compact real operator. The derivative $DN(ru)$ is compact because its band coefficients tend to zero at infinity, and all other changes, including the setting column, have finite rank. Thus the index is zero.

Orient this derivative by the complex orientation at $A_\theta$ continued along the straight compact perturbation to the stabilized operator. More explicitly the determinant line is the top real exterior power of the kernel times the dual of that of the cokernel. For a complex operator both factors have their complex orientations. The complex orientation varies continuously, as seen by stabilizing locally with a finite complex space surjecting onto the cokernel and using its preimage. The affine space of compact real perturbations is contractible, so continuation along it is independent of path. Appending the real identity leaves kernel and cokernel unchanged. Changing phase conjugates the operator by complex-linear scalar unitaries on source and target and preserves the construction. Positive reparametrizations act by a positive real scaling connected to the identity. At an invertible zero compare this orientation with the canonical generator for zero kernel and cokernel. This defines the sign. For determinant line conventions see [Zinger](https://arxiv.org/abs/1304.6368).

### Regularization and homotopy argument

Here are details of the integer construction to cover degeneracies and avoid an assumption of transversality of the physical equation. For fixed $r$, or for a compact interval of parameters, the compactness lemma gives compact zeros and convergence up to subsequences for any sequence with residual tending to zero. In a chart at each zero take finitely many smooth local sections spanning its vertical cokernel. One can use vectors constant in the output trivialization, multiplied by smooth real cutoffs supported in the chart. Extend them by zero. The inverse projection above only adds a multiple of the fixed $iu_0$. Thus these sections have finite-rank derivative in representative coordinates, including phase corrections. Take a finite collection covering the compact zero set, and add their linear combination with small real coefficients $s\in\mathbb R^d$. The sections can be taken bounded.

At a perturbed zero, in a unit representative, the derivative in horizontal directions plus the added real identity still differs from $A_\theta$ by a compact operator. The moving hyperplane introduces no extra term when the **total** section vanishes. The same orientation construction is continuous on this family. Adding the columns for $s$ and the interval variable with their standard orientations orients the extended problem. Equivalently, on overlapping charts these orientations agree by the exact sequence for adding finite-dimensional domain variables.

The full derivative including the $s$ columns is onto near the unperturbed zeros, also for the endpoint restrictions. By the implicit function theorem the extended zero set there is finite dimensional with boundary over the interval endpoints. The parts for all sufficiently small closed coefficient balls are compact. Indeed each original zero has a smaller relative neighborhood in this manifold with compact closure. Use finitely many of them. Any escaping zeros for coefficients tending to zero would have unperturbed residual tending to zero and hence converge along a subsequence into this union. This proves the assertion, without claiming that every bounded residual set is compact.

Finite-dimensional Sard applied to the projection onto coefficients, including the endpoint problems, gives arbitrary small regular choices. At a fixed parameter count the resulting finite set with signs. For the interval, regular fibers are compact oriented one-manifolds. Their signed endpoint sums agree with the interval oriented from first to last. This follows locally by splitting off the oriented parameter column at regular endpoints. To compare different regularizations take their union as perturbation directions and join the two small coefficient vectors by a path in the small ball, with a further arbitrarily small generic adjustment in the interior. Equivalently perturb the segment by a constant small vector times a smooth function positive in its interior and zero at the ends. The vertical derivative is already onto at its regular ends. The same finite-dimensional argument proves equality of counts. One may first shrink the coefficient neighborhoods for the union, since regular choices within each original small ball have a common count by this argument. Thus the count is defined even for nonisolated zeros and is invariant in the homotopies used here. It vanishes if there are no zeros. The same construction applies in an open subset containing a compact isolated part of the zero set if there are no zeros on its relative boundary.

### Computation and connectedness

At $r=0$ a simple eigenvalue crossing with unit eigenvector $u$ gives a single ray. On $u^\perp$ the derivative block is a complex isomorphism. The remaining real diagonal entries in the stabilization are $\langle u,\dot A u\rangle$ and $1$, so the sign is that of the eigenvalue slope. Off-diagonal columns can be homotoped to zero without losing invertibility. The count is spectral flow.

For a degenerate linear loop the same calculation follows by a homotopy adding compact self-adjoint operators with simple transverse zeros at its end. To spell this out, subdivide into finitely many arcs on which a small interval $[-b,b]$ around zero has endpoints outside the spectrum and finite-dimensional smooth spectral subspace. At each subdivision vertex shift its zero eigenspace slightly by a finite-rank bump to make the vertex and its neighborhood invertible. Take these perturbations small enough for the chosen spectral windows. Inside each remaining arc trivialize its new finite spectral subspace in a smooth orthonormal frame. Add a constant Hermitian matrix in this frame times a smooth cutoff positive on the remaining compact region, zero near the already invertible vertices. Small generic matrices give transverse simple crossings by finite-dimensional transversality. Indeed the smooth stratum with kernel dimension $j$ has real codimension $j^2$ by the Schur complement on the kernel. The matrix parameter spans all directions wherever the cutoff is positive. The perturbations extend by zero, have compact images on bounded sets jointly with the parameter, and linear interpolation preserves Fredholmness. The homogeneous linear count is therefore the spectral flow of the original loop. Formula (4) of [bulk.md](bulk.md) and continuation in $r$ give (5).

For the connected-set assertion let $Z$ be the compact zero set over $[0,R]$. If no component meets both faces, separate it into two relatively clopen compact parts, one containing the first face and missing the other. Indeed in a compact metric space the intersection of clopen neighborhoods of a point is its component. To see connectedness of that intersection, if it split into two compact parts, take disjoint open neighborhoods of them. Finitely many clopen neighborhoods have intersection inside their union by compactness, and the side containing the point would then give a smaller clopen neighborhood, a contradiction. Now separate each first-face point from the compact last face by a finite intersection, then use a finite union to cover the first face. Thicken the first part in the ambient product avoiding the second with no boundary zeros. Its restricted count is $\nu$ on the first face and zero on the other, impossible. Connectedness alone does not imply a graph over power.

## 2. Static chiral theorem

Use a fixed array split into sublattices $a,b$ with the same cell spaces as the two cut bulks, without extra unpaired core degrees of freedom. Take
$$
 A=\begin{pmatrix}0&D^*\\ D&0\end{pmatrix},\qquad
 F(a,0)=(0,Da+N_b(a)).
$$
Use the bulk exclusion only on this sublattice. Define
$$
             m=\operatorname{ind}D
              =\operatorname{ind}(QD_+Q)-\operatorname{ind}(QD_-Q),       \tag{6}
$$
where compressions act between the cut sublattices. The formula follows from the finite-rank cuts and invertible full blocks, as before. If $m>0$, at every prescribed power in $(0,R^2]$ there exist **at least $m$ mutually orthogonal normalized rays** supported on $a$. If $m<0$ interchange the sublattices, assuming the corresponding restriction and exclusion on $b$. Protection requires preserving the relevant restriction. Arbitrary superpositions of the modes need not solve the equation.

Indeed prescribe any $m-1$ bounded complex linear constraints $L$ into $\mathbb C^{m-1}$, and solve
$$
          (Du+N_b(ru)/r,\ Lu)=0,\qquad\|u\|=1,\quad u\ {\rm mod}\ U(1).
$$
The value bundle rotates with the representative. At a zero the derivative on the complex horizontal hyperplane is a compact real perturbation of $(D,L)|_{u^\perp}$, a complex Fredholm operator of index $m-(m-1)-1=0$. Use the same complex continuation orientation. The compactness and finite-parameter argument applies directly with no circle variable or stabilizing line. At zero amplitude $(D,L)$ has complex index one. Add a finite-rank complex perturbation mapping a complement of one kernel line in the kernel isomorphically onto the cokernel. At its end the operator is onto with just one kernel line. The derivative on the horizontal space is a complex isomorphism, giving count $+1$. The homotopy uses only compact linear terms. Hence a solution exists at each power even with the constraints. Prescribe orthogonality to the previously obtained modes, filling any unused constraint slots with zero. Induction gives the assertion. The connected-set argument also works for any **fixed** constraints.

For periodic square blocks this gives minus the winding of $\det D_+(k)$ plus the winding on the left. Indeed one can homotope each invertible matrix loop to $\operatorname{diag}(e^{ink},1,\ldots,1)$ with $n$ the determinant winding, by polar decomposition and simple connectivity of the special unitary group. Continuous symbols have compact cut commutator by uniform trigonometric approximation, so the compressed operators remain Fredholm. The right shift has index $-1$ on the right half-chain in our convention. The result concerns the persistence of this linear integer as an existence obstruction in the nonlinear equation. It does not classify intensity-induced phases after the bulk exclusion fails.
