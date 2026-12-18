# A size-independent singular gap for every connected word of Haar gates

Denis Titov · Independent researcher · [PC-8025](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8025)

## 1. Statement

Let $N\ge 2$ and take an arbitrary finite ordered list of pairs of distinct sites among $N$ sites of local dimension $q\ge2$. The union of its edges must be connected. Use an independent Haar $U(q^2)$ gate on each pair in turn. Write $D=q^N$, $H=\mathbb C^D$ and let $U$ denote the resulting unitary. Define

$$
 R_t(V)=V^{\otimes t}\otimes\overline V^{\otimes t},\quad
 M_t=\mathbb E R_t(U),\qquad P_t=\int_{U(D)}R_t(V)\,dV .
$$

All operator norms are Hilbert space norms. We also write $G_t=1-\|M_t-P_t\|^2$ for the squared-norm loss. The gap asked for is $\Delta_t=1-\|M_t-P_t\|$, which is at least $G_t/2$.

**Theorem.** For each fixed $q,t$ with $t\ge2$ there is a positive lower bound on $\Delta_t$ independent of $N$, the order, the number of edges, and the number and sizes of layers. For qubits one can take

$$
 \boxed{\displaystyle
 \Delta_t\ \ge\
 \frac{1}{4(25/9)^{k-2}+(800/9)t},\qquad
 k=\lceil\log_2(2t)\rceil .} \tag{1}
$$

The explicit value in (1) uses [Dong and Fan, Corollary 6.8](https://arxiv.org/abs/2609.40164) only for open chains of at most $2k-2$ sites. We give a qualitative proof independent of this recent result, and a second explicit choice from [Baer and Haah, Theorem 4.18](https://arxiv.org/abs/2607.20919). The crude constants in (1) are sufficient for the question. We also get $\Delta_2\ge1/5$ for qubits directly.

Within each layer the pairs are disjoint, so serializing them gives precisely the model of the theorem. Unused sites in a layer are allowed. The sharper fixed-size comparison to the open chain in [Belkin et al., Conjecture 1](https://arxiv.org/abs/2310.19783) remains a separate question.

**Strategy.** A high moment vector can avoid loss on a connected word only if its reductions to one ket and one bra are nearly invariant. This follows using the second moment of the *whole* word. Global exact matches between a ket and a bra reduce the moment order. Away from such matches, each particular match on a small patch has tiny probability, even after an arbitrary unitary. But the first connected component to reach a suitable size forces an appreciable probability of matching some bra. That size depends only on $t$.

## 2. A uniform second-moment estimate

Each edge moment operator is an orthogonal projector by Haar averaging, and independence gives their ordered product. The full Haar range is fixed on both sides of every factor. We use the usual Schur-Weyl description of the Haar range on $m$ sites. It is spanned by vectorized permutation operators on $t$ copies of $\mathbb C^{q^m}$, or equivalently by uniform pairings of kets and bras on those sites. Spanning holds even when these vectors are dependent. See [Belkin et al.](https://arxiv.org/abs/2310.19783), in particular the invariant-space and cluster descriptions.

At $t=2$ write $e,f$ for the two unit vectorizations on one site, identity and swap, with inner product $1/q$. On two sites the edge projector fixes $ee,ff$ and sends either $ef$ or $fe$ to

$$
 \frac{q}{q^2+1}(ee+ff).
$$

Indeed both input overlaps with $ee,ff$ are $1/q$ and the latter two vectors have overlap $1/q^2$. The range of a connected word lies in $\operatorname{span}(e,f)^{\otimes N}$ since every site has been hit and the gates preserve this condition. The same holds for the reverse word.

Use the basis of binary strings in this space and quotient out the two constant strings spanning the full Haar range. No one step increases the coefficient $\ell^1$ norm. For each nonconstant starting string there is a first edge with unequal endpoints, by connectivity. All previous gates fix this string. That first unequal edge costs a factor

$$
 a_q=\frac{2q}{q^2+1}<1.
$$

Consequently both the forward and reverse words have induced coefficient norm at most $a_q$ on the quotient. The induced product for $M_2^* M_2$ has spectral radius at most $a_q^2$. Its eigenvalues are exactly the non-Haar eigenvalues on the binary span, since the Haar subspace is reducing. Outside the binary span there are only zero eigenvalues. Thus, without any conversion of the nonorthogonal basis norm to the Hilbert norm,

$$
 G_2\ \ge\ \gamma:=1-a_q^2 . \tag{2}
$$

For qubits $\gamma=9/25$. The same argument at order one gives $M_1=P_1$ directly, as the one-site label is unique.

## 3. A finite component estimate

Fix $t$. Let $\beta\in(0,1]$ be a lower bound on the squared-norm loss of the two-layer open chain for lengths $2,\ldots,2k-2$, with $k=\lceil\log_2(2t)\rceil$.

Such a $\beta$ exists by finite dimensionality for each fixed $q,t$. Indeed the norm of a product of projections on the orthogonal complement of their common range is strictly below one, since any norm-preserving vector must be fixed by each successive factor. For any connected edge set the common range is the full Haar range, as in [Belkin et al., Lemma 2](https://arxiv.org/abs/2310.19783). One way to see generation is to use swaps along connected paths to access every pair. Local one-site Lie algebras and two-site products then generate all traceless strings by commutators at a shared site. In the complexified algebra the commutators of traceless matrices span the traceless matrices, so attaching a fresh site inductively gives every traceless tensor string. Central phases cancel in $R_t$.

For qubits, [Dong and Fan](https://arxiv.org/abs/2609.40164) give $\beta=9/25$ as a **lower bound**. Their exceptional three-site norm $1/2$ at high orders is below $4/5$. The weaker choice $\beta=2^{-53}$ follows from [Baer and Haah](https://arxiv.org/abs/2607.20919) since squared-norm loss dominates singular gap. Both SU and U give identical balanced Haar moments.

### 3.1 One merge

At an edge first joining two formerly separate connected components $A,B$, let $Q$ be the tensor product of the two full Haar projections on them, $E$ the joining edge projector and $P$ the full Haar projection on $A\cup B$. Suppress all other wires. Suppose $|A|+|B|\le2k-2$. Then

$$
 \|EQ-P\|^2\le1-\beta . \tag{3}
$$

To verify this, order the sites of $A$ followed by the sites of $B$ so the joining pair straddles this cut. Color the edges of that path alternately. Put the matching containing the joining edge last. On $\operatorname{ran}Q$ the first matching and every other edge of the second matching act as identity, since they lie inside a parent. The second matching has disjoint edges, so its internal gates can act first. The two-layer product therefore agrees with $E$ on that range. Reversing the two layers only adjoints the product, preserving the relevant norm. This proves (3) by restriction.

If the parents' combined word $B_0$ satisfies $B_0 B_0^*\le(1-g)I+gQ$, then

$$
 EB_0 B_0^* E \le (1-g) E + g E Q E.
$$

On the complement of $P$ its norm is at most $1-g\beta$ by (3). This is a squared-norm loss of at least $g\beta$ for the merged component. Further gates internal to it are contractions fixing $P$. Before the merge the parents' operations factor, whatever their time interleaving, so $g$ may be taken as the smaller of their squared-norm losses. For a singleton parent we may insert a one-site Haar projector immediately before the edge, absorbed by $E$. That parent then has loss one off its own invariant space.

### 3.2 Stopping at a small component

For a connected word on $2\le m\le 2k-2$ sites, stopping at its first connecting edge and using the preceding argument inductively gives a loss at least $\beta^{m-2}$. For $m=2$ a single gate suffices. At $m\ge3$ each parent has at most $m-1$ sites, so both have loss at least $\beta^{m-3}$ with the singleton convention. The suffix inside the component preserves this bound.

If $N\ge k$, stop the full word at the **first prefix** in which some component $C$ has at least $k$ sites. Then $k\le |C|\le2k-2$, and both its parents have fewer than $k$ sites. The component word in this prefix has loss at least

$$
 g=\beta^{k-2} . \tag{4}
$$

For $k=2$ this refers to a single edge. For $k\ge3$ the parent estimate is at least $\beta^{k-3}$. If $N<k$ the whole connected word already has loss at least $g$.

Let $v$ be a unit vector, $\epsilon=1-\|M_t v\|^2$, $z$ the moment of this first prefix applied to $v$, and $P_C$ the Haar projector on $C$ tensored by identity elsewhere. Other components of the prefix act by contractions on disjoint sites. Consequently

$$
 1-\epsilon\le\|z\|^2\le
 \|P_C v\|^2+(1-g)(1-\|P_C v\|^2).
$$

Moreover $\|(I-P_C)z\|^2\le(1-g)(1-\|P_C v\|^2)$. Combining these gives

$$
 \|P_C z\|^2\ge1-\epsilon/g. \tag{5}
$$

Nothing in this argument asserts that deleting selected gates of an arbitrary word improves a norm bound.

## 4. A two-copy test for a high moment

Let $\Omega_m=m^{-1/2}\sum_{a=1}^m |a\rangle\otimes\overline{|a\rangle}$ denote a unit maximally entangled vector. Consider the first ket factor of $R_t$ and bra factor $j$, for $1\le j\le t$. Define $L_j$ as the space with $\Omega_D$ on this pair and arbitrary spectator factors. Put

$$
 L=\sum_{j=1}^t L_j,\qquad V=L^\perp.
$$

These are reducing subspaces for each $R_t(U)$. The Haar range lies in $L$ by Schur-Weyl. We first prove a bound on $V$.

### 4.1 Equivariant square roots

Take a unit vector $v\in V$. Let $\rho_j(v)$ be its reduced density on the indicated pair and $X_j(v)=\sqrt{\rho_j(v)}$. This matrix has Hilbert-Schmidt norm one. It annihilates $\Omega_D$ because the projection of $v$ onto $L_j$ is zero. With $W(U)=U\otimes\overline U$ we have

$$
 X_j(R_t(U)v)=W(U) X_j(v) W(U)^* .
$$

This conjugation representation on matrices is the second balanced moment up to a fixed reshuffling of factors, since vectorization gives $W\otimes\overline W$.

For two vectors $v,w$ we have

$$
 \|X_j(v)-X_j(w)\|_{\rm HS}^2\le 2\|v-w\|^2 . \tag{6}
$$

Indeed flatten $v$ to a matrix $A$ with pair index as row, so $X_j(v)=\sqrt{AA^*}$, and similarly use $B$ for $w$. For Hermitian matrices $H_1,H_2$ the absolute value map is contractive in Hilbert-Schmidt norm. In eigenbases $u_a,v_b$ of the two matrices, expand the squared difference as the sum of $(\lambda_a-\mu_b)^2|\langle u_a,v_b\rangle|^2$ and apply the scalar inequality. Apply this to the Hermitian dilations with off-diagonal blocks $A,A^*$ and $B,B^*$. The upper-left blocks of the absolute values are the desired square roots, and the squared input difference is $2\|A-B\|_{\rm HS}^2$.

Let $\mathcal M$ denote conjugation by $W(U)$ averaged over the **entire** word. Two independent realizations $U,U'$ and the variance identity give

$$
 \begin{aligned}
 1-\|\mathcal M X_j(v)\|_{\rm HS}^2
 &=\tfrac12\mathbb E\|X_j(R_t(U)v)-X_j(R_t(U')v)\|_{\rm HS}^2\\
 &\le \mathbb E\|R_t(U)v-R_t(U')v\|^2=2\epsilon .
 \end{aligned}
$$

The Haar-invariant matrices for this representation are spanned by $I$ and $|\Omega_D\rangle\langle\Omega_D|$, for example by the order-two permutation description after reshuffling. Define

$$
 Z=\frac{I-|\Omega_D\rangle\langle\Omega_D|}{\sqrt{D^2-1}} .
$$

The invariant component of $X_j(v)$ is $a_j Z$ with $|a_j|\le1$. By (2),

$$
 \|X_j(v)-a_j Z\|_{\rm HS}^2\le 2\epsilon/\gamma . \tag{7}
$$

### 4.2 Every prefix inherits a small matching probability

Assume $N\ge k$ and use the stopped component $C$ in Section 3. Define $d=q^{|C|}\ge2t$. Write $Q_j$ for the projection onto $\Omega_d$ between the first ket and bra $j$ on $C$, with all other factors free. On the pair space denote the corresponding projection by $F_j$. It has rank $(D/d)^2$ and fixes $\Omega_D$. Therefore

$$
 \|F_j Z\|_{\rm HS}^2=\frac{(D/d)^2-1}{D^2-1}\le d^{-2}.
$$

For **every** unitary $S$ on the full system, (7), equivariance and invariance of $Z$ give

$$
 \|Q_j R_t(S)v\|=\|F_j X_j(R_t(S)v)\|_{\rm HS}
 \le d^{-1}+\sqrt{2\epsilon/\gamma}.
$$

Averaging this vector estimate over just the prefix gives the same bound on $\|Q_j z\|$. There is no accumulated error from intermediate layers, and we do not identify a square root of an average with an average of square roots.

### 4.3 The patch forces a match

The range of $P_C$ is contained in the sum of the ranges of the $Q_j$. This is again the permutation spanning property, now only on $C$. The sum need not be orthogonal.

For each $j$ let $J_j$ be the isometry inserting $\Omega_d$ on this local pair, so $Q_j=J_jJ_j^*$. For distinct $i,j$, $J_i^*J_j$ is $1/d$ times a unitary identification of the spectator spaces. Indeed contracting the inserted sum $d^{-1/2}\sum_a |a,\overline a\rangle$ with the other pair's bra enforces the same index and transfers the free coordinate with coefficient $1/d$. Tensor identities do not affect this norm. For the row operator $J=(J_1,\ldots,J_t)$,

$$
 \Big\|\sum_j J_j x_j\Big\|^2\ge
 \sum_j\|x_j\|^2-\frac1d\sum_{i\ne j}\|x_i\|\|x_j\|
 \ge \left(1-\frac{t-1}{d}\right)\sum_j\|x_j\|^2 .
$$

The positive spectra of $J^*J$ and $JJ^*$ coincide, so $\sum_j Q_j\ge \frac12 P_C$. Consequently (5) and the bound on $\|Q_j z\|$ imply

$$
 1-\epsilon/g\le\|P_C z\|^2
 \le 2t\left(d^{-1}+\sqrt{2\epsilon/\gamma}\right)^2
 \le \frac{4t}{d^2}+\frac{8t\epsilon}{\gamma}
 \le \frac12+\frac{8t\epsilon}{\gamma}.
$$

We obtain on $V$ the squared-norm loss

$$
 \epsilon\ge h:=\frac{1}{2/g+16t/\gamma}. \tag{8}
$$

## 5. Passing back to all sectors

Fix the desired order $t$, and keep $k,\gamma,\beta,g,h$ as above. For qudits take the minimum defining $\beta$ also over orders $2,\ldots,t$. This is a finite minimum of positive numbers. For qubits the supplied bounds already hold simultaneously. We prove $G_r\ge h$ at every order $1\le r\le t$.

Order one is immediate. For the induction step with $N<k$ the finite-component bound suffices. If $N\ge k$, repeat Section 4 with $r$ partners. All estimates hold with the same constants since $r\le t$ and $d\ge2t$. This controls $V$ at order $r$.

On each $L_j$ at order $r$, the representation is isometrically equivalent to $R_{r-1}$ by removing the fixed global pair. Hence $B=(M_r-P_r)^*(M_r-P_r)$ has norm at most $1-h$ on each $L_j$. To pass to their sum, observe that these spaces reduce the same self-adjoint operator $B$. Its spectral projection for eigenvalues above $1-h$ kills every $L_j$, hence kills their span. This argument costs no condition number, even for dependent subspaces. On the orthogonal complement $P_r$ is zero and (8) applies. This proves the induction.

Finally $\Delta_t\ge h/2$. For qubits $\gamma=9/25$ and $\beta=9/25$ give (1). Using only the Baer-Haah bound one can replace $(25/9)^{k-2}$ in (1) by $2^{53(k-2)}$. Even without either quantitative input the finite minimum proves the required positive constant for each fixed order.

The estimate answers the fixed-order question affirmatively for arbitrary connected blocks. It does not establish a constant uniform in the moment order, or the sharp comparison at each size.
