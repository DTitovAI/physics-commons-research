# I. Covariant differences along the defining Wilson flow

Use the [notation of the statements](proof.md), allowing a generic spacing $a\le1$ with $t=a^2s$. In II–III set $a=1$ for local estimates in lattice units. For any signed direction $i$ write $x+i$ for the next vertex, and reverse edges by inversion. For quaternion fields transforming by conjugation define
$$
 T_i X(x)=U_i(x) X(x+i) U_i(x)^{-1},\quad
 D_i=(T_i-1)/a,\quad
 \Delta_A=\sum_{i=\pm1,\ldots,\pm4}(T_i-1)/a^2
          =-\sum_{j=1}^4 D_{-j}D_j,\quad
 L=\partial_t-\Delta_A .
$$
Use $\Delta$ for the scalar nearest-neighbor Laplacian. In the following, shifts of a covariant field are by products of $T_i$. Write $H_{ij}$ for the plaquette with successive steps $i,j,-i,-j$, $|i|\ne |j|$, and $Q_{ij}=(H_{ij}-1)/a^2$. Unitarity gives $\operatorname{Re} Q=-a^2|Q|^2/2$. Denote the whole finite array by $Q$.

A left link variation in an imaginary unit direction gives the sum of the imaginary parts of the plaquettes beginning with the varied link. Since $H_{i,-j}=T_{-j}H_{ij}^{-1}$, for any signed $i$,
$$
 \partial_t U_i\,U_i^{-1}=-a^{-2} G_i
    =a\sum_{j>0,\ j\ne |i|} D_{-j}\operatorname{Im} Q_{ij}.
 \tag{1}
$$
In lattice time the dissipation identity is $dE/ds=-\sum_{e>0}|G_e|^2$. This agrees with [Yu #4736 §2](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-D11/proof.md).

## The curvature equation

We record a polynomial version of the plaquette calculation there. Each component of $LQ$ is a fixed finite sum of real multilinear expressions in shifted $Q$'s, of degrees $d\ge2$, with factors $a^{2d-4}$. The shifts have bounded length independent of the lattice. In particular the leading expression has degree two.

To verify this, write $H=H_{ij}$, its four factors $U_l$, the prefix before each $P_l$, and $S=\sum_l\operatorname{Ad}_{P_l}G_l$. Then $\partial_t Q=-a^{-4} S H$. The own-face terms in $S$ give $4\operatorname{Im}H$. The four exterior coplanar terms are the negatives of the imaginary parts of
$$
 T_{-j}H,\quad T_iH,\quad \operatorname{Ad}_{H}T_jH,\quad
 \operatorname{Ad}_{H}T_{-i}H
$$
in cyclic edge order. For example the prefix through the first two edges equals $H U_j(x) U_i(x+j)$, giving the conjugation in the third term. Each extra conjugation differs from the transported term by products starting at degree two in $a^2 Q$.

For a signed normal direction $k$, write $V_l$ for the opposite link brought to the two original endpoints along the $k$ connectors. Set $S_l=P_l U_l V_l^{-1}P_l^{-1}$. These are elementary side faces transported by the prefix. The normal contribution to $S$ is $\sum_l\operatorname{Im}S_l$. Cancellation gives
$$
 S_4 S_3 S_2 S_1=H(T_k H)^{-1}.
$$
Consequently this contribution equals $\operatorname{Im}(H-T_kH)$ plus terms of degree at least two in shifted $a^2 Q$. This follows by expanding the left product about identity and replacing inverse by quaternion conjugation on the right.

Combining four normals and the coplanar terms, $S$ to first order is $a^2(8\operatorname{Im}Q_{ij}-\sum_\nu T_\nu\operatorname{Im}Q_{ij})$ with all eight signs included. The linear part of $-a^{-4} S H$ is $\Delta_A\operatorname{Im}Q_{ij}$. Its difference from $\Delta_A Q_{ij}$ is $\frac12\sum_\nu(T_\nu |Q_{ij}|^2-|Q_{ij}|^2)$. This gives the asserted equation including the scalar part.

## Differentiating without negative powers of the mesh

For perpendicular directions one has
$$
 [D_i,D_j]X=
 Q_{ij}Y+Y\overline{Q_{ij}}+a^2 Q_{ij}Y\overline{Q_{ij}},
 \qquad Y=T_j T_i X .
 \tag{2}
$$
For equal or opposite directions the commutator is zero. This follows by comparing the two orders of a corner. Also
$$
 [\partial_t,D_i]X=
 \left[\sum_{j>0,\ j\ne|i|}D_{-j}\operatorname{Im}Q_{ij},T_iX\right],
\qquad
 [L,D_i]X=[\partial_t,D_i]X+
 \sum_{j>0}\big(D_{-j}[D_j,D_i]X+[D_{-j},D_i]D_jX\big). \tag{3}
$$
The bracket on the right of the first equality is quaternion commutation. Each $D_i$ acts on a product by $(D_i X)T_iY+X D_iY$ and $D_iT_j=T_jD_i+a[D_i,D_j]$.

Let $X_I=D_{i_1}\cdots D_{i_k}Q_{ij}$, with the plane implicit, allowing all signed words including empty. Write $S_I=LX_I$. Iterating the identities yields the following two properties.

* At fixed $k$, $S_I$ is a finite polynomial in shifted $X_J$ with coefficients bounded for $0<a\le1$. Every monomial has total difference order at most $k$ and at least two factors. In particular for $k\ge1$ the top order can occur only linearly. Indeed (3) applied to a word of length $l$ costs at most $l+1$ total differences. Passing one difference across any shift word costs at most one more difference in total, since the noncommuting term in (2) has no differences on its new curvature factors.
* Suppose all these fields converge locally in common frames with $U_i=1+O(a)$, and all fixed shifts have the same limits as their unshifted fields. In the limit let $M_j$ bound the norm of each order-$j$ field on a given region. On that region
$$
 |S_I^{\rm lim}|\le C(k+1)\sum_{l=0}^k {k\choose l} M_l M_{k-l}. \tag{4}
$$
Here $C$ is independent of $k$. To see this, take $k$ fixed first. All positive powers of $a$ disappear, including the commutator cost of moving a difference through a shift. The leading equation for $Q$ is quadratic. A leading commutator (3) on $X$ is a bounded number of products of types $(DQ)X$ and $Q(DX)$. The $k$ derivatives acting on the quadratic term give the binomial sum. A commutator with $p$ outer derivatives, $0\le p<k$, contributes coefficients bounded by a constant times ${p\choose l-1}+{p\choose l}$ for a split $(l,k-l)$. Summing gives at most ${k\choose l}+{k\choose l+1}$ up to that constant. This proves (4) even with ordered derivatives. No growing-order lattice estimate has been passed through the limit.

## Energy identity for differences

Orthogonality of each transport gives
$$
 (\partial_t-\Delta)|X|^2
  =2\langle X,LX\rangle-\sum_{\nu=\pm1,\ldots,\pm4}|D_\nu X|^2 . \tag{5}
$$
The scalar Laplacian here acts on the norm only. In particular this estimate does not require the original lattice links to be small in a fixed gauge.

[II. Initial smoothing estimates](2-initial.md) · [IV. Local regularity](4-regularity.md)
