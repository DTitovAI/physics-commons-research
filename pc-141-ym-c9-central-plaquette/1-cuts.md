# 1. Reflection cuts and a four-edge lower bound

Use the conventions of [the theorem](proof.md). Put
$$
 J(U)=\left(\frac{U-U^\dagger}{2i}\right)_0,\quad
 F(U)=\sqrt b\,J(U),\quad
 (A,B)=\tfrac18\mathbb E\operatorname{Tr}(AB).
$$
The subscript removes the trace. Write $B_a$, $1\le a\le8$, for a real trace-orthonormal basis of traceless Hermitian matrices. By conjugation invariance and trace, $\sum B_a^2=(8/3)I$. Denote $v=(F,F)$, $\mu=\mathbb E P$ for the plaquette being measured. The matrix norm is Frobenius. All probability norms below are taken in the given finite box.

## Free cubes

Interchange coordinates $i,j$ by $\theta$. The two sides of the plane $x_i=x_j$ are isometric. Condition on the links in the plane. Links with just one endpoint on the plane belong to their own side. The only squares having vertices strictly on both sides have directions $i,j$ and equal base coordinates $x_i=x_j$. Indeed the difference coordinate can change by two on a unit square only in these directions. The other weights are either fixed or come in reflected pairs within the two sides.

Each crossing has two paths $X,Y$ from the lower diagonal vertex to the upper one, first in $i$ or first in $j$. Its weight is
$$
 K(X,Y)=\exp(b\,\operatorname{ReTr}XY^\dagger)
        =e^{3b}\exp(-b|X-Y|^2/2).
$$
Identify a complex matrix with its 18 real entries. The last Gaussian is the inner product of the unit vectors
$\phi_X(z)=(2b/\pi)^{18/4}\exp(-b|z-X|^2)$ in real $L^2$. Thus the reflection form, even after deleting any chosen crossing factors, is positive. Explicitly, integrate the tensor product of the remaining features times a test on the first side against the single-side weights and Haar measure. Pair two such integrals by an inner product and integrate the fixed data with their weight. Restoring all constant factors and dividing by the full partition function gives the normalized form when all features are present. No independence of different paths within a side is used.

## Periodic boxes

Do **not** use the diagonal cut on a torus. Use one plaquette direction as time. Set temporal links equal to one along open lines away from a seam by multiplying frames along those lines. Conditional on the temporal links the spatial changes preserve Haar measure. The remaining products at the seam are independent Haar matrices at spatial sites before weighting. Integrating them gives the orthogonal projection $\Pi$ averaging spatial gauge transformations.

For spatial link configurations $x,y$ let $V$ be the one-slice spatial weight. Write
$$
 T(x,y)=V(x)^{1/2}\prod_e K(x_e,y_e)V(y)^{1/2}.
$$
This is a continuous positive operator by the features above, commuting with $\Pi$ by simultaneous gauge invariance. The ring partition function is $\operatorname{Tr}(\Pi T^M)$, with $M$ its time length. Place the seam away from slices 0 and 1. Their weight after integrating the rest is
$T(x,y)(T^{M-1}\Pi)(y,x)$. The second kernel is positive semidefinite (operator positivity and continuity, or a square root factorization). Hence removing the selected factor $K(x_e,y_e)$ from the first leaves a positive form. The measured holonomy is conjugate to $x_ey_e^\dagger$ or its inverse.

We also need site reflection in time for a probe on an interval of slices $0,\ldots,l$ with $2l<M$. Use temporal gauge on $[-l,l]$ with a common frame at zero. The two paths have identical weights from slice zero, with endpoints joined by the positive kernel $T^{M-2l}\Pi$. Integrating yields a nonnegative reflected product for any real one-arm test, also for a vector by summing components. This argument works for odd and even $M$.

## Moment and derivative bounds

In either deleted form use
$$
 K(X,Y)e^{u\cdot(X-Y)}
   =e^{3b+|u|^2/(2b)}\langle\phi_X,\phi_{Y+u/b}\rangle .
$$
In the two diagonal terms of Cauchy–Schwarz both features are shifted equally or both unshifted. Each restores the original kernel after multiplying by $e^{3b}$. Thus the normalized exponential moment is at most $\exp(|u|^2/(2b))$. Coordinate tails imply, for every fixed finite $q\ge1$,
$$
 \|I-U_p\|_{L^q}\le C_q b^{-1/2},\qquad
 \|F_p\|_{L^q}\le C_q. \tag{1}
$$
This applies to every periodic plaquette and every free plaquette with equal base coordinates in its two directions. In particular it covers all faces of $[0,1]^4$. In a neighborhood of the identity write $U=e^{iH}$ with $H$ traceless Hermitian. Then $|J(U)|^2=|I-U|^2+O(|I-U|^4)$ by the sine series. Compactness extends the error inequality globally. Since $|I-U|^2=6(1-P)$,
$$
 \mu=1-\frac{4v}{3b}+O(b^{-2}). \tag{2}
$$

For a selected crossing, left-rotate just its first feature argument by $e^{itB_a/\sqrt b}$, then differentiate at zero to form the vector $W_p^a$ in the normalized reflection space. No other factor is changed. All derivatives under these integrals are legitimate by compactness and smooth Gaussian translation in $L^2$. Pairing equal rotations on opposite sides gives a kernel depending on the difference of the two parameters by cyclicity of trace. Its mixed derivative divided by the kernel is
$$
 \operatorname{ReTr}(B_a^2U_p)-(\operatorname{Tr}B_a F_p)^2.
$$
Use the direct sum over colors with inner product divided by eight. Consequently
$$
 \|W_p\|^2=\mu-v,\qquad v\le\mu. \tag{3}
$$
All these derivative formulas allow conjugating the crossing loop to a common root by links on the fixed plane, by conjugating the generators accordingly.

## A lower bound from Haar integration

For a simple oriented square let $L_1,\ldots,L_4$ denote the directed links, including inverses as needed. Put $G_j=L_1\cdots L_{j-1}$. For a fixed generator $B=B_a$ use the Haar-divergence-free vector field $V_B L_j=iG_j^\dagger B G_jL_j$ and zero on the remaining links. Each coefficient is independent of its own link. Also $V_B G_j=i(j-1)BG_j$ so the coefficients are constant along the flow. In particular $V_B U=4iBU$.

Let $S=\sum_q\operatorname{ReTr}U_q$ and $D=-\sqrt b\,V_B S$. Integration by parts gives
$$
 \mathbb E D^2=-\mathbb E V_B^2S\le16+4\cdot5=36,
 \quad
 \mathbb E[D\operatorname{Tr}(BF)]=4\mathbb E\operatorname{ReTr}B^2U.
$$
Indeed the central term costs at most 16. Every other touched square contains a single varied edge and costs at most one, since $|\operatorname{Tr}(B^2Q)|\le1$ for unitary $Q$. Distinct adjacent edges determine just one elementary square. Cauchy–Schwarz and averaging over colors yield
$$
                   v\ge \tfrac49\mu^2. \tag{4}
$$
This last argument needs neither pressure nor a reflection plane.
