# Convergent expansion from matching two circles

We treat the two-peak profile $Q_d$ of [proof.md](proof.md). The only changes to the two sectors occur at distances at most $d$ from their vertices. In scaled coordinates about either vertex, divided by $d$, the new boundary is the graph
$$ y=-|x|-(1-2|x|)_+.$$
Keep the region above it on the lower lip and below it on the upper lip. At radii greater than one each region is the original sector.

### Circle operators

On a sector of angle $\pi/\nu$, $\nu=2/3$ or $2$, expand zero-side traces in $\sin(j\nu\theta)$, $j\ge1$. Use the Hilbert norm squared $\frac{\pi}{2}\sum j|v_j|^2$ and direct sum over the two circles. This is precisely the minimum energy inside the corresponding ordinary sectors by separation. The same norm results for decaying extensions to infinite exterior sectors. Finite mode sums are dense. All operators below are for homogeneous boundary data.

For the two scaled interiors cut at radius 2 let $L$ be the Dirichlet-to-Neumann form in this inner product, with outward normal. It is a bounded nonnegative self-adjoint operator. Indeed the minimum Dirichlet integral defines the quadratic form, and one can extend each trace to zero in a fixed outer collar of the sector, using the annular mode profiles. The extra factors $\coth(j\nu\log(r_{\rm out}/r_{\rm in}))$ are uniformly bounded. The minimizer exists by the zero-trace variational principle on the Lipschitz pieces. Similarly define $L_o$ for the original exterior remaining after cutting out sectors of radius $\rho=4/5$, with all physical boundaries zero. Use disjoint collars between $\rho$ and 1. In particular the divergent nonhomogeneous end data play no role in these operators.

Write incoming and outgoing components on a circle of radius $r_*$ as coefficients of $(r/r_*)^{j\nu}$ and $(r/r_*)^{-j\nu}$, respectively, each multiplying its sine. The trace is their sum. The radial flux pairing in the increasing direction is their difference in the above metric since $j\nu\int_0^{\pi/\nu}\sin^2(j\nu\theta)d\theta=\pi j/2$. Thus the interior maps incoming to outgoing by
$$S=(I+L)^{-1}(I-L),$$
and the homogeneous exterior maps outgoing to incoming by $T=(I+L_o)^{-1}(I-L_o)$. The exterior normal reverses direction. Both maps are self-adjoint contractions. $S$ is block diagonal by lip and preserves the parity of $j$ by reflection. The exterior can couple the lips.

Let $a$ denote the vector of original regular coefficients on $\rho$, that is $a_j\rho^{j\kappa}$ below and $b_j\rho^{2j}$ above. Write $b$ for the vector of outgoing coefficients at $\rho$ for the changed solution. Its incoming vector there is $a+Tb$ by subtraction. Put $\epsilon=d^{2/3}$ and $E_{jj}=(2d/\rho)^{j\nu}$ on each lip. Propagating to radius $2d$ and back gives
$$ b=M(a+Tb),\qquad M=E S E,\qquad b=\sum_{k\ge0}(MT)^k M a. \tag{2}$$
This also constructs the solution. The matched traces and opposite normal fluxes on both circles give weak harmonicity by gluing. In the annuli the two radial series converge in energy by propagation of the respective traces. Uniqueness follows by the homogeneous energy principle.

For complex $\epsilon$ with $|\epsilon|<(\rho/2)^{2/3}$, use powers $j,3j$ of $(2/\rho)^{2/3}\epsilon$ in $E$. The series converges locally uniformly in operator norm by contraction, and is analytic, as can also be seen by cutting off the exponentially small diagonal tail on smaller disks. By parity $M$ is even in $\epsilon$. The energy difference is exactly
$$ D(P)-D(Q_d)=2\langle a,b\rangle=\pi\sum_{\text{lips},j} j\,a_{{\rm lip},j}b_{{\rm lip},j}, \tag{3}$$
using the radius-$\rho$ vectors in the last expression. To check the sign, apply Green's identity to the original and changed solutions on the common exterior, in the order $u\partial_n u_d-u_d\partial_n u$. At the left end the integral is $D(Q_d)-D(P)$ since the data are one. The current-difference formula follows by integrating each energy by parts with common left-corner cutoffs, where the difference of solutions is $O(r^2)$ with gradient $O(r)$ and the individual gradients are $O(1/r)$. This is also the argument of the [preceding certificate](https://github.com/DTitovAI/physics-commons-research/blob/68fb081d0e2f89c0a8eb2f36fc43165e92ae7d93/pc-90397-local-shielding/certificate.md). The zero sides give nothing. On the two arcs the normal points to decreasing radius, so the regular terms cancel and the outgoing terms give $2\langle a,b\rangle$. For complex continuation use the bilinear pairing with the fixed real $a$.

### First terms

For the lower scaled region extending to infinity, let $h_{jk}$ denote the coefficient of $r^{-k\kappa}\sin(k\kappa\theta)$ in the harmonic zero-side response with incident mode $r^{j\kappa}\sin(j\kappa\theta)$ and decaying remainder. These are the matrix entries of $S$ with radius factors removed, namely $S_{kj}=2^{-(j+k)\kappa}h_{jk}$. Hence $k h_{jk}=j h_{kj}$. Let $C$ be the first regular coefficient in the original exterior response to a lower singular mode of coefficient one at the vertex, with all other singular coefficients and all physical data zero. Thus $T_{11}=\rho^{2\kappa}C$ in the lower block.

In (2)–(3) the upper block starts at order $\epsilon^6$. The lower block at order two consists only of $(1,1)$. At order four there are $(1,3),(3,1),(2,2)$ and the return $MTM$ through mode one. Cancelling the radius factors gives
$$ U=\pi a_1^2 h_{11},\qquad
 V=\pi\big(2a_2^2 h_{22}+2a_1a_3 h_{31}+a_1^2 h_{11}^2 C\big).$$
The remainder is $O(\epsilon^6)=O(d^4)$ by the convergent even expansion. The values of these coefficients are derived in [coefficients.md](coefficients.md).
