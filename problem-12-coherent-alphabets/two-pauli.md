# The rank-three two-Pauli channel

Use the notation and inputs (2) of [the main proof](proof.md). The following additional argument is needed because two different one-site environment planes in dimension three intersect in a line.

**Theorem C.** Throughout the closed TP interval let $U_i$ be any fixed finite list of distinct product signals of the same length $b$, repeated $n$ times. Write a purification as in section 2 of the main proof, allowing all the coefficients and references to vary with $n$. For mixed inputs put $d_*=\max_{i,j} d_{ij}>0$ on the active labels. Each of the following conditions suffices for strictly negative coherent information eventually.

1. For some $\eta_n>0$ with $\log(1/\eta_n)=o(n)$, every pair of active labels satisfies $d_{ij}\ge\eta_n d_*$ for $i\ne j$. This includes diagonal mixtures with arbitrarily small nonzero probabilities and arbitrary fixed reference configurations having pairwise distinct rays. Even $d_*$ may tend to zero without a lower bound.
2. At each site of the block the letters all belong to a common orthonormal basis with Bloch axis in the original $XZ$ plane, allowing the basis to depend on the site. Here the sign holds **uniformly over every mixed state of the span**, with no condition on the references. In particular this covers any fixed list of binary words with arbitrary coherent encoding.

A one-label input is pure. Neither hypothesis is needed in the [earlier two-label theorem](https://github.com/DTitovAI/physics-commons-research/blob/b959218bede88915edb11c3defb2879c46493d40/problem-12-coherent-repetition/span.md). This note leaves open unrestricted TP lists with at least three labels when references can coalesce at very different rates.

## 1. A receiver sector with a positive lower bound

Use the first $L=2k$ repeated blocks, projecting each corresponding pair of receiver qubits, site by site, onto the unit antisymmetric vector. Let $P$ be the product of these projections, tensored with the identity on the remaining blocks. Every $X_{ij}$ commutes with $P$: two identical factors commute with the swap. Thus $A$ and $M$ are block diagonal in the success and remaining receiver sectors. The functional $Q$ of (3) adds exactly across these sectors, without additional normalization.

To see the support separation on success, polar-normalize each one-site amplitude map to an isometry $T_i=V_i C_i^{-1/2}$ using the corresponding one-letter data. On two copies, contracting its domain with the unit singlet gives the unit exterior product of the columns of $T_i$, times $\det(C_i^{1/2})$ for the original map. The absolute inner product of two such unit exterior vectors is $|\det(T_i^\dagger T_j)|$. This is strictly below one for distinct letters: the two planes are distinct. In fact the TP range is an invertible linear image of the symmetric products $\bar u_i\odot x$, as $x$ varies, since $I,X,Z$ span the complex symmetric $2$ by $2$ matrices and the three weights are positive. Two distinct linear factors give different spaces of divisible quadratic polynomials. The range on success is therefore a fixed tag line tensored with the remaining range. Taking $k$ sufficiently large, independent of $n,p_i,r_i$, gives off-diagonal row sums at most $1/8$ on success for the whole list.

Use superscripts $+$ and $-$ for the two restrictions. Write $N=bn$. On success each $C_i^+$ identifies with the remaining receiver product state times $p_i$ and a fixed positive factor $\alpha_i$, the product of the first $L$ blocks' one-site determinants taken once per pair. Put $\alpha=\min_i\alpha_i>0$. The estimate (6) on that sector yields, for every pair,
$$
 \bar I_{S^+}\ \ge\ \frac{\alpha}{16}d_{ij}^2 w_{ij}\exp(-\sqrt{2000D_{ij}}).
$$
Indeed the binary testing cost on the remaining blocks is at least that on the whole block by ignoring the first blocks. The extra success factors can only reduce the lower bound by a factor $\alpha$. This reasoning does not require the transformed $X_{ij}^+$ to come from a trace-preserving channel. Also $\bar J_{S^+}\le\bar J_S$ by block diagonality. By (4) and (7) we have
$$
 Q(A^+)\ge\frac{\alpha}{256}d_{ij}^2 w_{ij}\exp(-\sqrt{2000D_{ij}})
 -3m^2 F_N\sum_{a\ne c}d_{ac}^2 W_{E,ac}(s_{ac}). \tag{9}
$$

## 2. A loss estimate for the other sector

Consider any measurement of the full environment predicting a label $k$. Use the transpose measurement if the amplitudes are represented in conjugated coordinates. Define its reference loss
$$
 e=\sum_{ik}p_i\,d_{ik}^2\,\Pr(k|E_i).
$$
Then, for all sufficiently large $n$,
$$
 Q(A^-)\ \ge\ -m(6+9m L_N)e,\qquad L_N=2+\log(1+2\cdot10^N). \tag{10}
$$

Here is a proof that avoids any logarithm of a prior or reference distance. The pairwise physical overlaps are exponentially small in $n$, so $1/2\le Z\le2$ eventually, uniformly in the coefficients. Work on the remaining receiver sector, writing $Y=A^-$, $H=M^-$, so $H\ge10^{-N} I/2$. Refine the environment measurement into rank-one outcomes $a$, with reported label $k(a)$. This gives vectors $\psi_a$ with $Y=\sum_a\psi_a\psi_a^\dagger$. Project each onto the reported reference ray and its orthogonal complement:
$$
 \psi_a=g_a+f_a,\qquad g_a=(P_{k(a)}\otimes I)\psi_a,\qquad
 \xi=\sum_a\|f_a\|^2\le m e .
$$
Indeed each $\psi_a$ is a sum of at most $m$ terms with reference vectors $r_i$. The squared norm of the residual sum is at most $m$ times the sum of the individual squared residuals. Receiver projection can only decrease the individual norms.

Let $g,f$ collect these columns, $G=gg^\dagger$, $F=ff^\dagger$ and $D=\sum_a P_{k(a)}\otimes\operatorname{Tr}_R f_a f_a^\dagger$. Then
$$
 U=G+D,\qquad \operatorname{Tr}_R U=H,\qquad
 Y-U=gf^\dagger+fg^\dagger+F-D .
$$
The partial traces of the cross terms vanish. As a sum of reference projectors tensored with positive terms, $0\le U\le I_R\otimes H$. Set $T=I-\mathcal L_H(U)$, so $0\le T\le I$ and $Q(U)=\operatorname{Tr}TU\ge0$. The cross terms each have trace against $T$ bounded in modulus by $\sqrt{Q(U)\xi}$. Hence, writing $\|W\|_{\mathcal L}^2=\operatorname{Tr}W^\dagger\mathcal L_H(W)$,
$$
 Q(Y)= Q(U)+2\operatorname{Tr}T(Y-U)-\|Y-U\|_{\mathcal L}^2
 \ge -6\xi-\|Y-U\|_{\mathcal L}^2 .
$$
Here $x^2-4x\sqrt{\xi}\ge-4\xi$ and $\operatorname{Tr}TD\le\xi$.

A positive matrix $W$ on reference and receiver obeys $W\le m I_R\otimes\operatorname{Tr}_R W$: pinch in a reference basis and apply Cauchy–Schwarz to the at most $m$ components. Thus $F\le m I_R\otimes H$, and $G,D\le I_R\otimes H$. We have $\|F\|_{\mathcal L}^2\le m\xi$, $\|D\|_{\mathcal L}^2\le\xi$. For the cross term $gf^\dagger$, its integrand in this norm is at most $\operatorname{Tr} F R_H$ for $0<t<1$ since $g^\dagger R_H g\le I$, with resolvents extended to the reference. For $t\ge1$ it is at most $2\xi/t^2$ since $\operatorname{Tr}G\le2$. The floor on $H$ gives $\|gf^\dagger\|_{\mathcal L}^2\le L_N\xi$, also for its adjoint. Finally $\|Y-U\|_{\mathcal L}^2\le4(2L_N+m+1)\xi\le9m L_N\xi$ for $m\ge2$. This proves (10).
## 3. Obtaining the loss estimates

In both cases it suffices to construct a measurement with
$$
 e\le K_n\sum_{i\ne j} d_{ij}^2 W_{E,ij}(s_{ij}),\qquad \log K_n=o(n). \tag{11}
$$
Indeed choose the pair maximizing $d_{ij}^2 w_{ij}$ in (9). Its value is positive. Relative to it the positive term costs at worst a constant times $\exp(-\sqrt{2000bn})$ whereas the losses from (9) and (10) are at most $\exp(-\gamma n+o(n))$ for some $\gamma>0$, by (2) and finiteness of the distinct fixed list. This proves the strict sign uniformly under the stated conditions.

### Case 1. Comparable reference distances

Use the square-root measurement on the unprojected environment. Let $G=[X_{ij}]$, the Gram matrix of the horizontal concatenation of the $V_i$, and $D=\operatorname{diag}(C_i)$. The unweighted-by-distance error, with priors included, is
$\sum_{i\ne j}\|(\sqrt G)_{ij}\|_F^2$.
Indeed polar-decompose the concatenation as $W\sqrt G$ and take measurement effects $W P_j^{\rm label} W^\dagger$, completing off the range arbitrarily.

Write $H_s=(1-s)D+sG$ for $0\le s<1$, and $\mathcal J_H(Y)=HY+YH$. Differentiation of the square root in an eigenbasis gives
$$
 \|\partial_s\sqrt{H_s}\|_F^2
 \le\langle G-D,\mathcal J_{H_s}^{-1}(G-D)\rangle
 \le(1-s)^{-1}\langle G-D,\mathcal J_D^{-1}(G-D)\rangle .
$$
The first inequality uses $(\sqrt{x}+\sqrt{y})^2\ge x+y$ and the second uses order of the positive operators on Hilbert–Schmidt space. Integrate the norm and use continuity at one. The error is bounded by
$$
 \|\sqrt G-\sqrt D\|_F^2\le4\sum_{i\ne j}W_{E,ij}(s_{ij}).
$$
Indeed each denominator $x+y$ for eigenvalues of $C_i,C_j$ is at least $x^{1-s_{ij}}y^{s_{ij}}$ and the polar identity in section 4 of the main proof applies. Multiplying by $d_*^2$ proves (11) with $K_n=4/\eta_n^2$.

### Case 2. Binary basis letters, with arbitrary reference degeneracies

TP is covariant under rotations about the original $Y$ axis, so align each local basis with the computational one, with a common environment unitary at that site. Measure the environment flag distinguishing $X$ errors from $I,Z$. For any basis label the classical flag pattern has the same product law, with flip probability $q$. The conditional state is a pure product. Flipped sites carry no letter information, and the other sites have the two possible normalized vectors
$$
 (\sqrt{1-2q},\ \pm\sqrt q)/\sqrt{1-q}
$$
of overlap $r=(1-3q)/(1-q)\in[0,1)$. Different flag patterns are orthogonal blocks of each state because different receiver strings are orthogonal for a fixed input. Consequently if $z_i$ are the conditional unit vectors, averaging $p_i^s p_j^{1-s}|\langle z_i,z_j\rangle|^2$ over flags gives $W_{E,ij}(s)$, including at endpoints.

For a fixed pattern group identical surviving strings and keep one representative of largest prior in each group, breaking ties consistently. The correlation matrix of the distinct representative vectors is at least $cI$ with $c=(1-r)^{m-1}$. To see this, select at most $m-1$ coordinates distinguishing all representatives, adding a coordinate each time it increases the number of classes. On these sites the matrix is a principal submatrix of a tensor power of the binary correlation matrix. The remaining sites act by entrywise multiplication by another correlation matrix, preserving the lower bound by the Schur product theorem.

Use the square-root measurement for the representatives with their original priors. Their weighted Gram matrix $G$ satisfies $G\ge cD$ with $D=\operatorname{diag}(p_i)$ on representatives. Let $P$ be block diagonal with blocks $P_i$ on these labels and extend $G$ by the reference identity. The total reference loss on representatives is
$$
 \sum_{i,j} d_{ij}^2 |(\sqrt G)_{ij}|^2
 =\tfrac12\|[P,\sqrt G]\|_F^2
 \le \tfrac12\langle[P,G],\mathcal J_G^{-1}[P,G]\rangle
 \le c^{-1}\sum_{i\ne j}d_{ij}^2
       \frac{p_i p_j|\langle z_i,z_j\rangle|^2}{p_i+p_j}.
$$
The commutator inequality follows by the same square-root denominators as above. The last fraction is at most $p_i^{s_{ij}}p_j^{1-s_{ij}}|\langle z_i,z_j\rangle|^2$.

For an omitted label $i$ with representative $a$, the outcome probabilities agree. Use $d_{ik}^2\le2d_{ia}^2+2d_{ak}^2$ and $p_i\le p_a$. The extra direct cost $2p_i d_{ia}^2$ is at most $2d_{ia}^2 p_i^{s_{ia}}p_a^{1-s_{ia}}|\langle z_i,z_a\rangle|^2$ since the overlap is one. The second term charges at most twice the representative's loss. Sum and average over all patterns to obtain (11) with $K_n=2+2m/c$.

This completes the two restricted TP assertions. In particular the derivation never assumes that a general composite quantum hypothesis test attains the worst binary exponent.
