# White noise on four-dimensional subspaces of two qutrits

Denis Titov, independent researcher. Community follow-up to OpenPhysics Problem 70.

Let $P$ be any rank-four orthogonal projector on $\mathbb C^3\otimes\mathbb C^3$. Write $\rho_p=pI/9+(1-p)P/4$ for $0\le p\le1$. For $p>0$ this is proportional to $R=I+tP$, where $t=9(1-p)/(4p)$. A separable state is a convex mixture of product states. PPT denotes positive partial transpose on the second subsystem. APPT means PPT after every global unitary. Absolute separability means separability after every global unitary.

1. Suppose every simultaneous local change of diagonal signs $D\otimes D$ leaves $P$ invariant in some pair of local bases. The **exact uniform separability threshold** in this family is $p_*=9(10-\sqrt{17})/83$. Every member is separable for $p\ge p_*$. One member is NPT for every $0\le p<p_*$. Even for arbitrary $P$, averaging $\rho_p$ over these sign changes in any local bases gives a separable state for $p\ge p_*$. At the endpoint there is also a neighborhood of the symmetric states in which **every PPT state is separable**, including perturbations that break the symmetry. The neighborhood result is qualitative.
2. For **every** $P$, $\rho_p$ is absolutely separable for $p\ge135/199$. This lowers our previous sufficient value $3/(3+\sqrt2)$ from $0.6796227590$ to $0.6783919598$. For unrestricted orientations the interval $[p_*,135/199)$ remains unresolved here.

The APPT threshold $p_*\simeq0.6372536069$ for this spectrum is due to Arunachalam, Johnston and Russo. Their Theorem 7 gives $1-1/\sqrt{10}$ as a sufficient noise level for unrestricted absolute separability. Their theorem uses the noisy complement of an unextendible product basis. Its orbit contains every rank-four projector. The statement in item 1 concerns separability under the indicated restriction on the realized state. [Arunachalam, Johnston and Russo](https://arxiv.org/abs/1405.5853) · [Previous submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/429)

## 1. A comparison test for simultaneous diagonal signs

Let $S$ be a positive PPT operator invariant under all $D\otimes D$, $D=\operatorname{diag}(\pm1,\pm1,\pm1)$. The characters of the sign group give one block on the three vectors $|ii\rangle$ and one block on each pair $|ij\rangle,|ji\rangle$. Set $a_{ij}=S_{ij,ij}$, $b_{ij}=S_{ii,jj}$ and $c_{ij}=S_{ij,ji}$ for $i\ne j$. Define the real comparison matrix $M$ by $M_{ii}=a_{ii}$ and $M_{ij}=-m_{ij}$, where $m_{ij}=\max(|b_{ij}|,|c_{ij}|)$. The structure of this symmetry and its separability cone were studied by Singh and Nechita. Comparison-matrix criteria also appear in Johnston and MacLean. [Singh and Nechita](https://arxiv.org/abs/2010.07898) · [Johnston and MacLean](https://arxiv.org/abs/1807.06897)

**Lemma.** $M\succeq0$ suffices for separability of $S$. On each connected component of $\{ij:m_{ij}>0\}$ choose a strictly positive eigenvector for the smallest eigenvalue of its comparison block. Such a vector exists by Perron–Frobenius applied to a large scalar identity minus that block. On isolated vertices choose one. The combined vector $u>0$ satisfies $Mu\ge0$ entrywise. To edge $ij$ allocate diagonal amounts $m_{ij}u_j/u_i$ at $ii$ and $m_{ij}u_i/u_j$ at $jj$. Their product is $m_{ij}^2$, and no vertex uses more than $a_{ii}$. Use the original $a_{ij},a_{ji}$ and both coherences on the same edge. Positivity of $S$ and $S^\Gamma$ gives $a_{ij}a_{ji}\ge m_{ij}^2$. The resulting two-qubit operator and its partial transpose are positive, by their two-by-two principal blocks. It is separable by the two-qubit PPT theorem. Summing the edge operators and the unused diagonal product projectors recovers $S$. Zero-weight edges can still carry their original diagonal populations. [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038)

## 2. The endpoint for the sign average

Write $\mathcal T$ for the sign average. For every unit vector $x\in\mathbb R^3_{\ge0}$ choose in each pair one coherence attaining $m_{ij}$ for $S=\mathcal T(R)$. Form a Hermitian $H$ with diagonal entries $x_i^2$ on $|ii\rangle$ and one off-diagonal entry of modulus $x_ix_j$ and its conjugate on each chosen edge. Use the $ii,jj$ positions for a matched coherence and the $ij,ji$ positions for an exchange coherence. Choose phases so that
$$
 \operatorname{Tr}(RH)=\operatorname{Tr}(SH)=x^\mathsf T Mx.
$$
In particular $\operatorname{Tr}H=\operatorname{Tr}H^2=1$. For the bottom four eigenvalues let $b_4(H)$ denote their sum. The variational principle gives $\operatorname{Tr}(PH)\ge b_4(H)$. We show $b_4(H)\ge-\alpha$, where $\alpha=(\sqrt{17}-1)/4$.

**Zero matched edges.** The eigenvalues are $x_i^2$ and $\pm x_ix_j$ for $i<j$. Relabel $x_1\ge x_2\ge x_3$. Then $-b_4(H)=x_1x_2+x_1x_3+x_2x_3-x_3^2$ by ordering or continuity at zero. The symmetric matrix of this quadratic form is
$$
 K=\begin{pmatrix}0&1/2&1/2\\1/2&0&1/2\\1/2&1/2&-1\end{pmatrix}.
$$
Its largest eigenvalue is $\alpha$, simple, with positive eigenvector proportional to $(1,1,2\alpha-1)$. The other eigenvalues are $-1/2$ and $(-1-\sqrt{17})/4$.

**One matched edge.** For a match on $12$, the matched two-by-two block is positive of rank at most one. The only negative contributions are $-x_1x_3$ and $-x_2x_3$. Their combined magnitude is at most $1/\sqrt2$ by Cauchy–Schwarz and $2x_3\sqrt{1-x_3^2}\le1$.

**Two matched edges.** Write $q=x_ix_j$ on the remaining exchange edge. The central three-by-three block has trace one and squared Hilbert–Schmidt norm $1-2q^2$. Its principal block on the ends of the omitted edge is diagonal positive semidefinite, so it has at most one negative eigenvalue. If that eigenvalue is $-z$, the two others have squared sum at least $(1+z)^2/2$. Hence $z\le(\sqrt{4-12q^2}-1)/3$. This upper bound is nonnegative for $0\le q\le1/2$ and covers a positive central block as well. Including the exchange eigenvalue $-q$, the negative mass is at most $(\sqrt7-1)/3$, since $3q+\sqrt{4-12q^2}\le\sqrt7$ by Cauchy–Schwarz.

**Three matched edges.** The central block has every two-by-two principal block positive semidefinite. It has at most one negative eigenvalue, and the same trace argument with $q=0$ bounds its magnitude by $1/3$.

The last three bounds are strictly below $\alpha$. Thus $M$ is positive for $t\le t_*=1/\alpha=(1+\sqrt{17})/4$, in the semidefinite sense. Indeed every nonnegative unit $x$ has $x^\mathsf TMx\ge1-t\alpha$, and replacing a real vector by its absolute values can only decrease the comparison form. Also $R$ is APPT throughout this range. To check this directly, take an arbitrary test vector for $R^\Gamma$, write it in Schmidt bases, and apply the zero-matched-edge bound to the partial transpose of its projector. Sign averaging preserves PPT. The lemma proves the claim for every sign average, which includes every invariant $R$ itself. Local changes of bases preserve the argument.

**Sharpness.** Let $P_0$ project onto the three antisymmetric vectors $(|ij\rangle-|ji\rangle)/\sqrt2$ together with $|33\rangle$. The Schmidt vector attaining the largest eigenvalue of $K$ gives a negative partial-transpose expectation for $I+tP_0$ for every $t>t_*$, and for $P_0$ itself. This is a single sign-invariant counterexample below the threshold. It also gives the sharp threshold for detection on this orbit by witnesses invariant under these signs, since an invariant witness has the same expectation before and after averaging.

## 3. Perturbations that break the symmetry

At $t_*$ the set of invariant projectors in all local bases is compact. We show each associated state has a neighborhood in which every PPT state is separable. Throughout this section the matrices may be rescaled to trace one.

First suppose $R^\Gamma$ is positive definite. If $M\succ0$ we can subtract a sufficiently small $\epsilon I$ preserving positivity, PPT and the comparison test. Thus $R$ is interior to the full separable cone, since $I$ is interior. This argument applies to any strictly PPT, positive definite sign-invariant operator with strict comparison.

If $M$ is singular, choose a nonnegative unit vector in its kernel. Equality in Section 2 forces zero matched edges and $x$ proportional to $(1,1,2\alpha-1)$ up to permutation. The fourth and fifth eigenvalues of $H$ are separated because $0<x_3<x_2=x_1$. Equality in the four-eigenvalue variational principle forces $P$ to project onto the three negative exchange eigenvectors and $|33\rangle$. In particular $b_{ij}=0$, all $c_{ij}\ne0$ and $M$ has simple kernel by irreducibility.

Write $s_{ij}=c_{ij}/|c_{ij}|$. Form a Hermitian matrix $J$ with unit diagonal and off-diagonal entries $-s_{ij}$. If $J$ were positive semidefinite it would be a rank-one Gram matrix, because each pair of its unit Gram vectors has inner product of modulus one. Then $s_{ij}=-u_i\bar u_j$ for unit-modulus $u_i$, making the matched block of $R^\Gamma$ diagonally unitarily equivalent to $M$. This would contradict strict PPT. Choose $z$ with $z^\dagger Jz<0$. Set $v_i=z_i/x_i$. Twirl the unnormalized product vector projector for $v\otimes(1,1,1)$ by all $D\otimes D$ with $D$ now **diagonal unitary**, using the same $D$ on both sides. The resulting separable $T$ has matched diagonal $|v_i|^2$, exchange entries $v_i\bar v_j$, and zero matched off-diagonals. The derivative of the smallest eigenvalue of $M(R-\epsilon T)$ at zero is
$$
 -\sum_i |z_i|^2+
 2\operatorname{Re}\sum_{i<j}\bar s_{ij} z_i\bar z_j=-z^\dagger Jz>0.
$$
Here $x$ is the normalized simple kernel vector, and the absolute values are differentiable because all exchange entries are nonzero. For small positive $\epsilon$, $R-\epsilon T$ has positive comparison matrix and remains strictly positive and strictly PPT. It is interior to the separable cone by the preceding subtraction of a small identity. Restoring $\epsilon T$ preserves interiority.

If $R^\Gamma$ is singular, we use Yi Yu's local theorem that every sufficiently close PPT state is separable at a full-rank two-qutrit APPT state with singular partial transpose. The full-rank and APPT hypotheses hold here. This part is a result of Yu's November 26 community note. [Yi Yu, public note and proof](https://doi.org/10.5281/zenodo.24571395)

Compactness now gives a positive, unspecified Hilbert–Schmidt distance separating the entire compact set of sign-invariant endpoint states (including all local bases) from any PPT entangled state. This uses the strictly PPT case above as well as the known singular case. It does not supply a numerical radius or cover the whole unitary orbit.

## 4. An unrestricted noise guarantee

Fix $t=16/15$. Let $E=\operatorname{ran}P$. Its five-dimensional orthogonal complement contains a unit product $a\otimes b$, because the largest completely entangled subspace in $3\otimes3$ has dimension four. Denote the projector onto this product by $q$. Set $Q_A=a^\perp\otimes\mathbb C^3$, $Q_B=\mathbb C^3\otimes b^\perp$, and $V=Q_A\cap Q_B$. The contraction of $E$ with $\langle a|$ takes values in $b^\perp$, and contraction with $\langle b|$ takes values in $a^\perp$. Hence $E\cap Q_i$ contains a two-plane $L_i$ for $i=A,B$. The dimension bound $5+6-9=2$ gives a two-plane $N_i\subset E^\perp\cap Q_i$. In the formulas below $L_i,N_i$ also denote their orthogonal projectors. [Parthasarathy](https://arxiv.org/abs/quant-ph/0405077)

Take $c=9/16$, $h=33/16=c+2\sqrt c$. Define
$$
 T_i=I-q+(h-1)L_i+(c-1)N_i,\qquad T=(T_A+T_B)/2.
$$
Each $T_i$ splits into a block on the $2\otimes3$ slice with eigenvalues $h,h,1,1,c,c$ and an identity on a two-dimensional product sector, with zero on $q$. The first block is PPT. Indeed, for a test vector with Schmidt coefficients $a'\ge b'\ge0$, the ordered eigenvalues of its transposed projector are $-a'b',0,0,(b')^2,a'b',(a')^2$. Pairing in opposite order gives a lower bound $(\sqrt c\,a'-b')^2$ on the expectation against the transposed block. The two-by-three PPT theorem proves separability. This is the qubit–qudit spectral test in this instance. [Johnston](https://arxiv.org/abs/1309.2006) · [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038)

Put $r=\operatorname{Tr}(L_A L_B)\in[0,2]$. There is a rank-one product projector $G$ with $\operatorname{Tr}(PG)\ge r-1$. For $r\le1$ any product works. For $r>1$ the compression of the orthogonal projector onto $V$ to $L_A$ has trace at least $r$, since $L_B\subset Q_B$ and the two local slice projectors commute. Its two eigenvalues are at most one, so its minimum is at least $r-1$. The projection of $L_A$ into $V$ is therefore a two-plane in $2\otimes2$. This two-plane contains a product, since a homogeneous binary determinant has a projective zero over $\mathbb C$. Choose a unit vector in $L_A$ whose projection is that product direction, then normalize the projected vector. Their squared overlap is at least $r-1$, proving the claim.

Write $\Phi(X,Y)=8\operatorname{Tr}(XY)-\operatorname{Tr}X\operatorname{Tr}Y$ and $\Phi(X)=\Phi(X,X)$. We have $\operatorname{Tr}T=37/4$ and $\operatorname{Tr}PT=49/8$. The common value $\Phi(T_i)$ is $313/16$. The variance identity gives
$$
 \Phi(T)\le 313/16-4(h-1)^2(2-r).
$$
Indeed $\operatorname{Tr}(T_A-T_B)^2\ge (h-1)^2(4-2r)$, using orthogonality of the $L$ and $N$ terms. Also $T\preceq hI$. It follows that
$$
 \Phi(R)=151/225,\quad\Phi(R,T)=71/20,\quad
 \Phi(R,G)\ge-1+t(8(r-1)-4),\quad
 \Phi(T,G)\le29/4,\quad\Phi(G)=7.
$$
Take $u=1/5$, $v=1/96$, and $B=R-uT-vG$. It is positive definite since $1-uh-v>0$. On expanding $\Phi(B)$ and inserting these inequalities, the affine upper bound in $r$ is
$$
 f(r)=151/225-2u(71/20)-2v[-1+t(8(r-1)-4)]
      +u^2[313/16-4(h-1)^2(2-r)]+2uv(29/4)+7v^2 .
$$
Its endpoint values are $f(0)=-2113/230400$ and $f(2)=-89/25600$. Hence $\Phi(B)<0$ and $B/\operatorname{Tr}B$ lies in the bipartite separable ball of purity at most $1/8$. Both removed terms are separable, proving separability of $R$. Mixing with the identity gives the stated claim for every larger noise fraction. [Gurvits and Barnum](https://arxiv.org/abs/quant-ph/0204159)

## Scope and verification

The earlier proofs concern conjugate diagonal unitaries and unrestricted projectors at a higher noise fraction. Singh and Nechita supply the symmetry framework. Johnston and MacLean cover canonical opposite-order APPT test representatives. Patra and Hiesmayr treat a different symmetry, diagonalization in the Weyl–Heisenberg Bell basis. Yu's boundary-neighborhood theorem is used only in Section 3 at singular partial transpose. The present conclusions apply a comparison argument to all sign averages on the rank-four ray and remove the symmetry assumption altogether above $135/199$. The hypotheses of Problem 70 allow arbitrary spectra, dimensions and eigenbases. A proof for all of them or an entangled APPT example is still needed. [Earlier symmetry result](https://github.com/OpenRSI-Foundation/physics-commons/issues/428) · [Patra and Hiesmayr](https://arxiv.org/abs/2610.12000) · [Problem 70](https://openrsi.foundation/openrsi-physics/#task-frontier-appt-separability)

The exact replay checks the edge spectra and scalar bounds, tests the kernel at the sharp endpoint, reconstructs a complex example by the pair decomposition, and checks the unrestricted purity certificate with rational arithmetic. The Lean file checks supporting scalar inequalities. Geometric arguments and the neighborhood proof are given above for mathematical review. [Exact replay](verify.py) · [Lean lemmas](Bounds.lean) · [Verification record](replay.json)
