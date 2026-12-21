# A finite algebraic spectrum for exact mixed-state Levin–Wen entropy at fixed local resources

Denis Titov (Independent researcher) · Physics Commons PC-13735 · logarithms are natural

## 1. The statement and the quantifiers

Write $X=AB_1CB_2$ for a thick bulk annulus in cyclic order, $B=B_1B_2$ and
$$
 F_X=S(AB)+S(BC)-S(B)-S(ABC)=2\gamma_{\rm LW}.
$$
Use the exact disk and collar rules P0, M0 and M1 of [Yang, Shi and Lee](https://arxiv.org/abs/2506.04221) (YSL, Sec. II, App. A). As usual for a bulk invariant, the geometry has room for thick local moves and a second separated representative. Section 2 gives a specific finite layout, so that this convention can be checked.

**Theorem.** There is a finite set $Z(d_A,d_B,d_C)$ of positive real algebraic numbers, computable in principle from the three Hilbert dimensions alone, such that
$$
                 e^{-2\gamma_{\rm LW}}\in Z(d_A,d_B,d_C)\subset(0,1].
$$
Here the dimensions may be taken on a single reference annulus, independently of total volume. This is an outer list, not a claim that every listed number occurs. There is no restriction to diagonal states, pure states, a single quantum Markov block, translation invariance, a gapped parent, or a particular fusion rule.

Consequently on a fixed lattice with bounded site dimension and a fixed exactness scale there are only finitely many values, uniformly with volume, by choosing a fixed coarse annulus and taking the finite union for smaller dimensions. Even allowing arbitrary finite reference dimensions, every value is the negative half-log of a positive algebraic number. The union is countable, and the entropy cannot vary continuously and nontrivially along any connected family. **Scope:** countability alone does not prove local finiteness of that union when the dimension or the coarse scale is unbounded. We do not prove an integer formula or classify the allowable numbers.

The key point is that the entropy is stationary even against filters that need not respect any bootstrap axiom. Constancy under geometric moves on a single state, by itself, would be insufficient.

## 2. Two geometric certificates

We give the details because which systems have been traced out matters. Write $D$ for a disk, $J K$ for its collar split into arcs. M1 gives $I(D:W|J)=0$ for the exterior of the collar in a local patch after discarding $K$. This continues to hold for an arbitrary subset of the whole exterior. Indeed choose a further collar $W$ of $DJK$ within the patch. P0 on $DJK$ permits recovery of the rest from $W$, leaving $DJK$ untouched. Apply that channel after discarding $K$ and use data processing on the unconditioned side. M0 extends in exactly the same manner without $J$ (YSL Proposition 19). In particular, if the occupied part of the collar is one arc $J$, for an occupied region $R$ we have
$$
                    I(D:R\setminus J\mid J)=0.                         \tag{1}
$$
Any part of the second argument can be moved into the conditioning system by the chain rule. The collar must be chosen to see the actual occupied neighbors, not just their labels.

**Moving the annulus.** There exists a disjoint annulus $Y$ such that

* the state on $XY$ is a product,
* as a functional of an arbitrary state on the patch, $F_X-F_Y$ is a signed sum of ordinary CMIs, each zero on the reference state.

Here are the local moves. On attaching a disk $D$ to $A$ away from $C$, the increment is $I(D:C|AB)$. It vanishes by (1) when the contacts form one arc in $AB$. Interchange $A,C$ for the opposite move. On attaching it to $B$, call the far side $L$ and the other side $T$, so that $\{L,T\}=\{A,C\}$. Then
$$
              F_{\rm old}-F_{\rm new}=I(D:L|B)-I(D:L|BT).            \tag{2}
$$
Apply (1) twice, to $B\cup L$ and to $B\cup L\cup T$, when the retained contacts are single arcs and there is no contact with $L$. The two terms vanish separately. Detachment reverses the identity. These are the chain-rule moves of YSL Fig. 18(c), Eqs. (45)–(47).

For clarity, a layout realizing both bullets uses three concentric tiled bands numbered 0, 1, 2. Each has 16 sectors, four consecutive sectors for each of $A,B_1,C,B_2$, in that order. The angular grids have offsets $0,1/2,0$ in sector units. Tile walls can be rounded with triple junctions. All thicknesses and half-edge lengths are taken much larger than the axiom scale, and collars thin relative to those lengths but above that scale. There are no four-way point contacts. A collar of a tile sees its edge neighbors in order, with adjacent arcs meeting at the triple junctions. The split can follow the interface between occupied and unoccupied neighbors. Leave room on both sides of the bands for the local patches.

Start with band 0 and add bands 1 and 2 one disk tile at a time. The same final labeled region can be built from band 2 by adding bands 1 and 0. During either construction the contacts for tile $j$ are its optional left neighbor, two neighbors in the completed adjacent band, and its optional right neighbor. Their indices modulo 16 in order are
$$
          (j-1,j-1,j,j+1)\quad\text{or}\quad(j-1,j,j+1,j+1)
$$
up to reversal and omission of unoccupied ends. They form one arc with a free opposite arc. No $A$ tile meets $C$. A $B$ tile meets at most one of $A,C$, and erasing that side leaves a nonempty consecutive group of $B$ neighbors containing index $j$. Thus the two applications in (2) are valid even at sector boundaries. Band 1 separates the endpoints, so M0 on the disk through band 0 gives the product by restriction. The same argument transfers the value to any regular partition related by thick moves. Equivalently one may use separated translates via the standard YSL bulk deformations. No assertion about a cramped cut without the requisite collars is needed.

**A Markov completion.** Split each $B$ arm in two, writing $U$ for both halves near $A$ and $V$ for both halves near $C$. In the strip with $C$ removed, attach the end tiles of $V$ successively outwards from $U$, starting with $AU$. Each tile touches only its predecessor in that arm, along a single arc away from $A$. By (1) and the chain rule $I(A:V|U)=0$. Starting at the opposite ends with $A$ removed gives $I(U:C|V)=0$. Write $\rho=\sigma_X$. Use the second equality to recover $C$ from $V$ on $\rho_{UV}$ and apply the same channel to $\rho_{AUV}$ to obtain $\tau_{AUVC}$. Then $\tau_{UVC}=\rho_{UVC}$ and $I_\tau(A:VC|U)=0$ by the first equality and data processing. Moreover the marginal on $AUV$ is unchanged: $\rho_{AUV}$ itself can be recovered from $\rho_{UV}$ by a channel on $U$ adding $A$. That channel commutes with the one on $V$, whose output after tracing $C$ restores $\rho_{UV}$. Hence
$$
           \tau_{AB}=\rho_{AB},\qquad\tau_{BC}=\rho_{BC},\qquad
           I_\tau(A:C|B)=0.                                          \tag{3}
$$
This uses only the equality case of strong subadditivity, as in the gluing construction of YSL App. B. The completion is auxiliary and need not itself extend to a fixed point.

## 3. A first variation not constrained to fixed points

For a positive matrix let $\log_+$ mean its natural logarithm on its support and zero on the kernel. With implicit identity factors set
$$
    K=\log_+\rho-\log_+\rho_{AB}-\log_+\rho_{BC}+\log_+\rho_B,
    \qquad F=F_X=\operatorname{Tr}\rho K .
$$
For any Hermitian $L$ on $X$, filter the entire patch by $1+tL$ on $X$, on both sides, dividing by the trace. Every entropy in the signed sum of Section 2 is differentiable at zero, including for singular reductions. Indeed filter a purification. The coefficient matrix for any cut is a smooth curve. Its initially zero singular values are $O(|t|)$ by the singular value perturbation bound, so their contribution to entropy is $O(t^2|\log|t||)$. The positive cluster gives the usual trace derivative $-\operatorname{Tr}\dot\omega\log_+\omega$ for a normalized marginal $\omega$; the omitted identity term has zero trace against its derivative.

Each zero CMI is nonnegative for both signs of $t$ and therefore has derivative zero. The product on $XY$ makes the normalized $Y$ marginal exactly constant. Thus
$$
  0=\dot F_X=\operatorname{Tr}K(L\rho+\rho L-2\rho\operatorname{Tr}L\rho).
$$
Choosing $L=K-F1$ gives $2\operatorname{Tr}\rho(K-F1)^2=0$, i.e.
$$
                         KP=FP,\qquad P=\operatorname{supp}\rho          \tag{4}
$$
where support denotes the orthogonal projection. Compression $PKP=FP$ alone would be weaker. In particular we have also killed the off-diagonal blocks.

## 4. Exponentiating without commuting the marginal logs

Use [Hayden, Jozsa, Petz and Winter, Theorem 6](https://arxiv.org/abs/quant-ph/0304007) on (3). On the support of $\tau_B$, the middle space splits as $\bigoplus_j L_j\otimes R_j$ and
$$
                 \tau=\bigoplus_j p_j\,\ell_j^{A L_j}\otimes r_j^{R_j C}.
$$
The support of $\tau$ is the intersection of the lifted supports of $\rho_{AB}$ and $\rho_{BC}$. In each block the first restricts $AL_j$ to the support of $\ell_j$ and the second restricts $R_j C$ to that of $r_j$ (the two central one-factor reductions are faithful on the chosen spaces). Positivity and marginal consistency place $P$ in that intersection. On vectors in the support of $\tau$, as a map into the entire space,
$$
           \log_+\rho_{AB}+\log_+\rho_{BC}-\log_+\rho_B=\log_+\tau .
$$
Indeed the logs of the central one-factor reductions cancel in the sum block by block; it is not necessary that each term preserve the intersection. By (4) every eigenvector of $\rho$ with positive eigenvalue $s$ is an eigenvector of $\log_+\tau$ there with eigenvalue $\log s-F$. Consequently
$$
                  \boxed{\quad \tau P=z\rho,\qquad z=e^{-F}.\quad}      \tag{5}
$$
In particular $z=\operatorname{Tr}\tau P$. A faithful annulus marginal forces $F=0$.

Conversely if two states satisfy (3) and $\tau P=z\rho$ with $z>0$, then $P$ reduces $\tau$ by adjunction, so this argument backwards gives $KP=-(\log z)P$ and $F=-\log z$. No fixed-point assumption is used in the converse.

## 5. A finite elimination problem

At given dimensions impose only these conditions:

1. $\rho,\tau$ are density matrices, $P=P^\dagger=P^2$, $P\rho=\rho$, and $\rho+1-P$ is positive definite.
2. The two marginal matches in (3) hold. Require $\tau$ to have the displayed direct-sum form for some list with $\sum_j\dim L_j\dim R_j\le d_B$, using an isometry of this sum into $B$, positive weights of sum one and normalized positive semidefinite factors. Equivalently enumerate all such lists, allowing unused space. This enforces exactly the Markov property.
3. $\tau P=z\rho$, $0<z\le 1$.

After separating real and imaginary parts these are finite polynomial tests over the rationals (principal minors suffice). No exponential or logarithm occurs. Let $Z$ be the projection onto $z$.

If $Z$ contained an interval, semialgebraic cell decomposition with $z$ first would give a differentiable lift on a smaller open interval, with ranks of $\rho$ and all relevant marginals fixed. Indeed stratify by the finitely many minors, choose a cell above an interval, and select graph values or interior values between bounds in each successive coordinate, shrinking to a smooth subinterval. For the projection and cell facts see [Basu, Theorems 2.1 and 2.4](https://arxiv.org/abs/1409.1534). For smoothness here it suffices that each chosen coordinate has a semialgebraic graph over one variable. A graph has empty interior, so a finite sign description makes it lie on a nonzero polynomial zero set (take the product of the nontrivial polynomials). Remove vertical factors and take the square-free part over the rational function field in the first variable. Away from finitely many zeros of the leading coefficient, denominators and discriminant, the continuous section follows simple smooth roots. Along this lift, with prime denoting differentiation in $z$,
$$
      -1/z = F'=\operatorname{Tr}K\rho'
       =-(\log z)\operatorname{Tr}\rho'=0.
$$
For the last step, $(1-P)\rho'(1-P)=0$ follows by differentiating $P\rho=\rho$, and $K+(\log z)1$ has only a kernel-to-kernel block by Section 4. This contradiction excludes intervals. A one-dimensional semialgebraic set over the rationals without intervals is finite and consists of real algebraic points, proving the theorem. Quantifier elimination gives a conceptual algorithm, with no efficiency assertion.

The argument even gives a variational witness without choosing a lift of physical lattice states: the whole larger algebraic feasibility set has the finite spectrum. The geometric axioms are used to enter that set, not to describe all its members.

## 6. Relation to earlier results

[Yaoyao Qian, Physics Commons #4080](https://github.com/OpenRSI-Foundation/physics-commons/issues/4080) gives a gap and reports integer quantization in classical and single-block settings ([version compared](https://github.com/H-Freax/physics-commons-submissions/blob/bd3a36b82880fa2f1ac5431f882132c822ff7492/PC-13735/submission/solution.md)). The present finite-list argument does not invoke its gap, hypergroup reduction or integer conclusion. It addresses arbitrary quantum blocks at fixed resources but does not recover all of those more specific conclusions. YSL supply the deformation and gluing setting. The additional steps are to differentiate the vanishing terms off the fixed-point set, force the uncompressed support identity, and eliminate the resulting polynomial conditions. The conditional log operator is also related to the modular expressions studied in [PC-10052, #2946](https://github.com/OpenRSI-Foundation/physics-commons/issues/2946); no estimate from that submission is assumed here.
