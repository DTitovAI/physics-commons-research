# What a point gap alone counts

Use the notation and word conventions of [cones.md](cones.md). Fix $\lambda\in\mathbb C$, put $A_X=H_X-\lambda I$, and assume only
$$
  A_F\text{ is invertible for every nonvertex }F.                 \tag{4}
$$
Let $g>0$ be a common lower bound for these models and adjoints. In particular this is stronger than a full-space Bloch point gap alone.

## Theorem 2

Each $A_v$ is Fredholm. Write
$$
 h_v=\dim\ker A_v,\quad h'_v=\dim\ker A_v^*,\quad i_v=h_v-h'_v .
$$
Exactly $\sum_v h_v=\sum_v h'_v$ singular values of $A_L$ tend to zero, exponentially or identically. The others stay uniformly positive. The right and left small-singular-value projectors converge, separately, to the direct sums of the corresponding kernel projectors in the sense of (3). The protected signed integers $i_v$ sum to zero. There are at least $\sum_v |i_v|/2$ collapsing singular values. Each $i_v$ can be computed by a terminating finite procedure under (4), for the algebraic data of Theorem 1.

### Proof

First take $m$ large enough that the error of (1) is below $g/2$. For a vector on $C_v$ supported sufficiently far from its tip, every cube localization of the vector is supported on a patch of a nonvertex model, including the propagation halo. The commutator proof of (1) gives $\|A_v u\|\ge (g/2)\|u\|$ there. The same holds for $A_v^*$. In particular, with
$$
 B_X=A_X^* A_X,\qquad D'_X=A_X A_X^* ,
$$
the spectral subspaces of $B_v,D'_v$ in $[0,g^2/8]$ are finite dimensional. Otherwise a nonzero vector there could be chosen vanishing on the excluded finite set, contradicting the estimate. Thus zero is absent or isolated with finite multiplicity for both products. The positive spectrum is bounded away from zero and the range is closed. This proves Fredholmness. The index is locally constant as long as (4) holds, by Fredholm stability.

Choose $0<\tau<g^2/8$ below the lowest positive spectral points in these finitely many corner products. For the two word polynomials evaluated on each cut, Theorem 1 applies to the circle $|z|=\tau$. Indeed the proper products have lower bound $g^2$, and every corner has the required contour gap. The ranks obtained are precisely $h_v,h'_v$. On each finite square matrix the two products have identical spectra, with multiplicities. Theorem 1 gives all the projector and count claims. The product eigenvalues inside the circle are exponentially close to zero, so the singular values are also exponentially small. The equality of the two counts gives $\sum i_v=0$ and the lower bound follows by summing the positive parts. The individual unsigned kernel dimensions can change under a perturbation preserving (4), for instance when a cancelling pair moves off zero.

For computation of $i_v$ the smallness condition relative to *positive corner eigenvalues* can be dropped. Certify $g$ by (1), then try rational $\tau\in(0,g^2/8)$ in parallel using the two tests in Section 4 of [cones.md](cones.md). Some contours must succeed, since only finitely many positive eigenvalues in that interval are excluded. The two finite-rank projections can then include positive spectral points as well. At any such point $s$, the map $A_v$ gives an isomorphism of the eigenspaces of $B_v,D'_v$ with inverse $A_v^*/s$. Subtracting the two computed ranks cancels every such contribution and returns the exact index. This procedure does not claim to decide exact zero of an arbitrarily small unprotected eigenvalue.

### Scope

A nonzero $i_v$ forces noninvertibility of $H_v-z$ throughout the connected open nonvertex-gap region containing $\lambda$. The index is locally constant on that region. Hence Theorem 1 cannot be used to infer an isolated eigenvalue island enclosing $\lambda$ within that same region. There is a quantitative example where the finite spectra actually miss an entire fixed neighborhood of $\lambda$ even under uniformly small finite-range perturbations. See [examples.md](examples.md).

This is consistent with the singular-value approach of [Sirker](https://arxiv.org/abs/2602.13916) and the quarter-plane index theorem of [Hayashi](https://doi.org/10.1007/s00220-022-04600-w). The signed count and its distinction from a finite eigenvalue count are essential.
