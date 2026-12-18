# A sharp memory tradeoff for Majorana cross-correlations under a stabilizer support condition

## 1. Result and model

The accuracy in [PC-90300](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90300) is $1/8$, simultaneously for all the observables with probability at least $2/3$. Use $n$ fermionic modes on each side. The observables are
$$
 C_{ij,uv}=(i_{\rm c}a_i a_j)\otimes(i_{\rm c} b_u b_v),\qquad
 i<j,\quad u<v,\quad i_{\rm c}^2=-1,
$$
with $2n$ Majorana generators per side. Take their standard Pauli representation. This just fixes the calibrated basis for our restriction, since on each $2^n$-dimensional system the specified Majoranas are unitarily equivalent to the standard generators. E.g., the ordered monomials are a full orthogonal matrix basis with fixed multiplication table, so matching them defines a matrix-algebra isomorphism. Let $k$ be the allowed number of **qubits** of persistent memory, so its dimension is at most $2^k$. The classical record and adaptivity are unrestricted.

A branch is a single Kraus operator $M$ of the current instrument, from entering memory and fresh data to outgoing memory. Refine classical results by Kraus indices if necessary. A **source support** of $M$ is a subspace $Q$ of the fresh data with $M=M(I\otimes\Pi_Q)$. The minimal one is spanned by the adjoints of the data rows of $M$ as both memory indices vary. We impose the following condition for a parameter $h$.

> At every history there is a Kraus refinement in which each nonzero branch has a source support contained in a Pauli stabilizer code of dimension at most $2^h$. The code may depend on the history and on the branch.

A stabilizer code here is the simultaneous specified eigenspace of independent commuting Pauli operators. We allow arbitrary operations within the stated supports. The condition is on the instrument, with no promise on the unknown input or on the state of the memory.

**Theorem 1.** For $n\ge 8$, every such protocol has worst-case copy count
$$
 N=\Omega\left(\frac{n^4\log n}{n^2+h^4}\right).
 \tag{1}
$$
The condition with $h=2k+b$ holds for adaptive stabilizer circuits with up to $b$ extra Pauli rotations per round. More generally, charge one unit apiece for an extra Pauli rotation or a freshly supplied arbitrary ancillary qubit, with a joint $b'$-qubit resource charged $b'$ units.

**Theorem 2.** For $0\le k\le 2n$, the optimal worst-case copy count in the adaptive Clifford model, allowing an additional budget $b\le c(\sqrt n+k)$ as above for fixed $c$, is
$$
 \Theta_c\left(\frac{n^4\log n}{n^2+k^4}\right). \tag{2}
$$
The same order holds for the larger class with the support condition at $h=2k+b$. The upper bound uses no extra rotations. In particular $K=n^3$ means $k=O(\log n)$, and the sharp order in these classes is $\Theta(n^2\log n)$. Even $O(\sqrt n)$ memory qubits permit no order-of-growth gain in that range of instruments.

**Scope.** The unrestricted question is open in this work. A polynomial-dimensional register can realize a branch with no small stabilizer support. Section 7 gives an explicit obstruction. Section 8 supplies a different estimate for arbitrary instruments, with a cost for noncommuting memory states. All logarithms of probabilities are natural.

## 2. Comparison states and terminal information

We use the deletion graph of [Tao and Shen, Section 6, Lemma 6.1 and proof of Theorem 2.8](https://arxiv.org/abs/2612.21355). Set $q=\lfloor n/2\rfloor$, $r=n-q$, $\theta=3/8$. A base $U$ consists of $q$ signed cross words on disjoint Majorana positions on each side. For signs $z_e=\pm1$ take
$$
 \rho_U=2^{-2n}\prod_{e\in U}(I+\theta z_e C_e).
$$
An extension $V$ adds one more word $g$ on free positions with sign $z$. There are $m=[r(2r-1)]^2$ possible unsigned extensions per base. Each extension has $q+1$ base neighbours. The words commute, all the states are strictly positive, and distinct products have distinct monomial supports. Nonempty products are traceless. Products of two or more selected terms are outside the target list. Thus the target means are exactly the signed $\theta$ on the chosen support and zero elsewhere. Thresholding absolute estimates at $\theta/2$ and taking signs identifies the entire label on the simultaneous success event.

Let $P_U,P_V$ be the final classical laws, including the estimate. Under $P_U$, the event of declaring $U$ has probability at least $2/3$, while under a common extension the probabilities $a_{UV}$ of declaring its different bases sum to at most $1/3$. Data processing to this event gives $D(P_U\|P_V)\ge (2/3)\log(1/a_{UV})-H_2(2/3)$ using binary entropy in nats. Averaging by convexity at each extension yields
$$
 \mathbb E_{U\sim V}D(P_U\|P_V)\ \ge\ \tfrac23\log(q+1). \tag{3}
$$
Edges are uniform. Constant stopping budgets may be padded by discarding fresh copies. This operation has a rank-one stabilizer refinement on the discarded input.

## 3. A branchwise count of visible extensions

At a fixed history define the branch map on the memory by $\mathcal N^U_a(L)=M_a(L\otimes\rho_U)M_a^\dagger$, and similarly for $V$. Call $g$ visible on branch $a$ if the two maps differ. Visibility is independent of the new sign. If visible, the compression to the supporting code of $\rho_U C_g$ is nonzero, by inserting the support projector on both sides. Expanding the product for $\rho_U$, for some subset $J_g\subseteq U$ the word
$$
 D_g=C_g\prod_{e\in J_g} C_e \tag{4}
$$
has nonzero code compression. Such a Pauli must commute with all checks, since anticommuting with one takes the whole code into the opposite eigenspace.

Ignore Pauli phases. The binary commutation form on the normalizer of the checks has rank at most $2h$. Indeed if the space of checks is $S$ of dimension $2n-h'$ on $2n$ qubits, then $S^\perp/S$ has dimension $2h'\le2h$. The commutation matrix of all the $D_g$ thus has binary rank at most $2h$. Since all extra factors in (4) commute with one another and with every free word, the **same** rank bound holds for the $C_g$. For even monomials the commutation bit is the parity of the intersection of their Majorana labels, adding the two sides modulo two. We have reduced the problem to four-subsets on $L=4r$ positions. Arbitrary interference and signs in the occupied part of the source have been allowed.

**Counting lemma.** For any family of distinct four-subsets whose intersection-parity matrix has binary rank at most $2h$, the cardinality is at most
$$
 B(L,h)=1+L+\binom L2 + uL+\binom u2\lfloor L/2\rfloor+\binom u3+\binom u4,
 \qquad u=\min(L,8h). \tag{5}
$$
Choose at most $2h$ words whose rows span the intersection matrix, and let $F$ be the union of those words. Then $|F|\le u$. Two words with the same trace on $F$ have identical entries against every spanning row, so their columns coincide. Since a word has even self-intersection, those two words intersect evenly. Fix a trace of size $j$ and consider the distinct tails outside $F$.

- $j=0$. Different four-subsets have intersection 0 or 2. For each tail $T$, the polynomial $z_T(z_T-2)$ with $z_T=\sum_{i\in T}x_i$ vanishes on the other incidence vectors and is 8 on its own. Multilinearising on zero-one inputs bounds the count by the dimension $1+L+\binom L2$.
- $j=1$. Different triples intersect in exactly one position. Their real incidence Gram matrix is twice the identity plus the all-ones matrix, hence there are at most $L$.
- $j=2$. Distinct pairs are disjoint, giving at most $\lfloor L/2\rfloor$.
- $j=3,4$. At most one tail is possible per trace. Two different singleton tails would give odd total intersection.

Summing proves (5). In particular $B(L,h)=O(L^2+h^4)$ by $Lh^2\le(L^2+h^4)/2$ and the elementary lower powers. The count is per branch and base. Taking the union over outcomes would lose the estimate.

## 4. From visibility to information with persistent memory

Here we specialize the matrix-logarithm argument of Tao and Shen, Theorem 6.2. We give details because the visible set may change at every outcome. For an arbitrary strictly positive recorded output test $T=\bigoplus_a T_a$, let $T_a=\sum_i t_{ai}P_{ai}$. Put $E_{ai}=(\mathcal N^U_a)^*P_{ai}$ and $F_{ai}=(\mathcal N^V_a)^*P_{ai}$. Both families sum to identity. The source comparison gives
$$
 (1-\theta)E_{ai}\preceq F_{ai}\preceq(1+\theta)E_{ai}.
$$
On the common support put $R_{ai}=E_{ai}^{-1/2}F_{ai}E_{ai}^{-1/2}$. Omit null terms. Operator Jensen for $-\log$ with weights $E_{ai}^{1/2}$ mapping into these supports gives
$$
 (\mathcal N^U)^*(\log T)-\log((\mathcal N^V)^*T)
 \preceq -\sum_{ai} E_{ai}^{1/2}(\log R_{ai}) E_{ai}^{1/2}.
$$
Indeed the arguments are $t_{ai}R_{ai}$ and the scalar logarithms cancel. For $|x|\le\theta$,
$-\log(1+x)\le-x+x^2/[2(1-\theta)]$ by integration. The linear terms sum to zero. The quadratic term vanishes on invisible branches and is bounded using $\|R_{ai}-I\|\le\theta$ elsewhere. Thus
$$
 (\mathcal N^U)^*\log T-\log((\mathcal N^V)^*T)
 \preceq c_\theta\sum_{a:\,g\ {\rm visible}} E_a,\qquad
 c_\theta=\frac{\theta^2}{2(1-\theta)},\quad E_a=(\mathcal N^U_a)^*I. \tag{6}
$$
The test may depend on $g,z$. The $E_a$ on the right do not. At fixed $U$ and history, averaging over its extensions gives at most $c_\theta\min(1,B(L,h)/m) I$, since $\sum_a E_a=I$.

For clarity, take a positive bounded terminal scalar function $f$ bounded away from zero, set the terminal test to $fI$, and pull it back recursively with the **extension** maps. Trace (6) at the entering subnormalised **base** register. Summing over histories and times telescopes to $\mathbb E_U\log f-\operatorname{Tr}(A_0\log T_0)$, with $A_0$ the common initial register. Scalar Jensen gives $\operatorname{Tr}(A_0\log T_0)\le\log\mathbb E_V f$. The final readout can be included in the last round, since left composition cannot enlarge a prior source support. The variational formula for classical relative entropy now gives, after choosing the terminal function separately on each edge,
$$
 \mathbb E_{U\sim V}D(P_U\|P_V)\le
 N c_\theta\min(1,B(L,h)/m). \tag{7}
$$
For measurable outcome spaces the same proof uses a measurable Kraus refinement satisfying the condition, with density taken against a common scalar measure at each history and sums over branches replaced by integrals. Such a dominating measure for a finite-dimensional instrument is the trace of its Choi measure. Jensen follows by the unital compression into the direct integral, or simple-function approximation for the positive arguments with spectra bounded away from zero. All sources are mutually comparable over finite depth. The terminal event version can also use functions constant on the event and its complement.

Equations (3) and (7) prove (1). More generally, without imposing a worst-case $h$, the lower bound (3) applies to the sum over rounds of $c_\theta$ times the mean fraction of visible extensions, weighting branches and histories by their base probabilities. In particular a small collection of exceptional rounds can be charged at their actual weight.

## 5. Why the support condition holds for the stated circuits

Feed halves of maximally entangled pairs into the fresh input and the old memory ports of one Kraus branch, keeping all reference halves. This constructs its Choi vector. Refine discards into computational-basis bra outcomes. With stabilizer ancillas, Clifford gates and postselected Pauli measurements, the nonzero vector is a stabilizer vector. The same assertion with a deficit of at most $b$ independent Pauli stabilizers holds with the extra resources of Theorem 1.

In detail, begin with a full set of stabilizers on all Bell pairs and stabilizer ancillas. Adding an arbitrary joint state on $b'$ pure ancillary qubits incurs deficit at most $b'$ (a mixed preparation can be refined into a pure ensemble). A Clifford conjugates the checks. A rotation about any Hermitian Pauli preserves the subgroup commuting with that Pauli, of codimension at most one. A Pauli measurement retains the commuting subgroup and, if a check was lost, adds the measured signed Pauli as an independent check. Dropping qubits in specified computational basis states removes at most one check per dropped qubit by taking products with the known single-qubit checks. All statements are branchwise, allowing feed-forward.

Let the old reference and new memory together have $p\le2k$ qubits. The Choi vector has at least $2n+p-b$ independent checks. Imposing trivial restriction to the $p$ nonsource qubits costs at most $2p$ binary dimensions. At least $2n-p-b$ independent checks remain on the fresh reference alone. Transposing back (complex conjugating the code) gives a source support with $h\le p+b$. This proof allows arbitrary encoded states in the entering register and unlimited stabilizer workspace within a round. Operations on just the incoming memory before the circuit or on the outgoing memory after it can even be arbitrary, by composing their Kraus factors without enlarging the data row span, provided the interface sizes are respected.

## 6. Matching upper bound

A one-factorization of the complete graph on each side gives $(2n-1)^2$ pairs of matchings. All cross terms in one such pair commute and can be measured by Clifford operations. Repeating $O(\log n)$ times per pair and applying Hoeffding and a union bound gives $O(n^2\log n)$ with no retained qubits, as in [Tao and Shen, Proposition 9.3](https://arxiv.org/abs/2611.05792).

For $k\ge4$ group the $2n$ global fermionic modes into groups of at most $\lfloor k/4\rfloor$ modes by filling groups consecutively. Use every union of one to four groups, so each union has at most $k$ modes and there are $O((n/k)^4)$ unions for $k\le2n$. With the usual global convention the Majoranas on the second system have a parity string on the first, which cancels in each pair. Thus every target is a signed global quartic word, using at most four modes. Permute each selected union to the front by fermionic swaps (ordinary swaps times controlled signs, both Clifford). Its target words now act only on the initial qubits. Discard the rest. The reduced state on the union is arbitrary and fresh copies of it remain independent.

On this state use [King, Gosset, Kothari and Babbush, Lemma 9 and Theorem 10](https://arxiv.org/abs/2404.19211) at fixed accuracy for degree four. More explicitly, Bell measurements on pairs of copies give the squares of all requested means as expectations of products $P\otimes P$. Store just the first reduced copy until the second arrives. Estimate the squares within $1/512$ and retain words with estimated square at least $1/128$. Dropped words have absolute mean below $1/8$. Every retained mean has squared magnitude at least $3/512$ on the good event. Pairwise anticommuting reflections have sum of squared means at most one, by squaring the linear combination with their means as coefficients. The anticommutation graph of the retained words therefore has bounded clique number. The cited fractional coloring lemma for fixed fermionic degree supplies a distribution of commuting sets covering every retained word with constant probability. Independent draws and one-copy joint Clifford measurements estimate the signed means within $1/8$. On a bad preliminary event the protocol can abort if the bounded coloring requirement fails. No bound on classical computation is needed.

There are polynomially many words and unions. For each stage and union $O(\log n)$ trials suffice by concentration and a union bound over all estimates, including the cover counts. The worst-case budget stays fixed. For $k<4$ use the matching protocol. Taking the cheaper method proves (2), since $\min(n^2,n^4/k^4)$ for $k>0$ is within a factor two of $n^4/(n^2+k^4)$.

## 7. Why support counting alone cannot settle the unrestricted question

Fix one comparison base and use its $r$ free modes on each side, discarding the occupied modes after putting them first. The state on the free factors is maximally mixed at the base. Each extension inserts a free quartic term. In the occupation basis take the subspace $Q$ spanned by the vacuum and every two-particle vector confined to either side. Its dimension is $d=1+2\binom r2\le n^3$. A quadratic word toggles two modes if its generators are on different modes, and otherwise acts diagonally. For any cross word start with the toggled modes on the first side occupied and the second side empty. The output has just the toggled modes on the second side occupied, up to phase. Both vectors lie in $Q$. Hence
$$
 \|\Pi_Q C_g\Pi_Q\|=1\quad\text{for every free }g.
$$

Let $J$ identify $Q$ with the output memory, vanishing on $Q^\perp$. With free Hilbert dimension $D=2^{2r}$ use every phase-free Pauli $P$ and Kraus operator $JP/\sqrt{dD}$. They are complete by the Pauli twirl. Every branch has relative perturbation norm $\theta$ for every $g$ because Pauli conjugation preserves each word up to sign. Thus even a count weighted by squared **largest** relative perturbation cannot suffice in general. This is a legal one-round instrument at the requested dimension, chosen for a fixed base. It does not give a fast learner on unknown states. The number of directions on which the norm is attained still matters.


## 8. A different bound for arbitrary operations

Here the source-support condition is dropped. Put $K$ for the memory dimension. For each directed edge $U\to V$, round and prior classical history, let $A,B$ be the normalised memory states for $U,V$ at that history. They have the same support by strict source comparability. On that support define the nonnegative penalty
$$
 \Delta(A,B)=-\operatorname{Tr} A\log(A^{-1/2}BA^{-1/2})-D(A\|B).
$$
Write $\mathcal E$ for the sum over rounds of its expectation over uniform edges and base histories. With $p=\max(2,\lceil\log(K^2)\rceil)$ and $L=4r$, one has
$$
 \boxed{\quad \tfrac23\log(q+1)
 \ \le\ \mathcal E + N c_\theta\frac{e^2(4e p L)^2}{24m}.\quad} \tag{8}
$$
Thus for $K=n^3$, if $\mathcal E\le\frac13\log(q+1)$, then $N=\Omega(n^2/\log n)$. This includes input memories commuting on each comparison at each history. Conversely, a protocol with $o(n^2/\log n)$ copies must incur a cumulative penalty of order at least $\log n$. This is a necessary condition only.

### 8.1. Testing the two memory states through the same purification

Write $\mathcal N_0,\mathcal N_1$ for the two one-round channels including the new record. Let $J_i$ be the state obtained by applying $\mathcal N_i$ to the memory half of the same normalised purification $(\sqrt A\otimes I)\sum_s |s,s\rangle$. Then
$$
 D(\mathcal N_0(A)\|\mathcal N_1(B))-D(A\|B)
 \le D(J_0\|J_1)+\Delta(A,B). \tag{9}
$$
Indeed diagonalise $A^{-1/2}BA^{-1/2}$ with eigenpairs $(d_i,u_i)$. The same pure states $v_i=\sqrt A u_i/\sqrt{a_i}$, $a_i=\langle u_i,A u_i\rangle$, with weights $a_i$ and $a_id_i$, prepare $A$ and $B$ respectively. The classical relative entropy of the weights is $-\sum_i a_i\log d_i$, which dominates the input quantum relative entropy by data processing, proving nonnegativity. It equals it in the commuting case.

Flag the outputs on $v_i$ with the common label $i$ and these respective weights. Discarding the flag bounds the first divergence on the left of (9) by that classical cost plus $\sum_i a_i D(\mathcal N_0(v_iv_i^\dagger)\|\mathcal N_1(v_iv_i^\dagger))$. Measuring the reference of both $J$ states in the conjugate $u_i$ basis gives this latter sum as the divergence of the measured states, so it is bounded by $D(J_0\|J_1)$. Although the basis depends on the extension, the purification before measurement depends only on the base history.

For classical-quantum records the entropy is the record divergence plus the base-weighted conditional memory divergence. Applying (9) conditionally therefore telescopes from a common initial state, and the terminal classical divergence is bounded by the sum of the two charges. The same disintegration holds for density fields of finite-dimensional registers over a common measure.

### 8.2. The joint charge has a symmetric rank bound

Permuting Majorana positions puts the occupied modes first. On the remaining $r$ modes on each side the fresh state is $I/D$ versus $(I+\theta z G)/D$, $D=2^{2r}$, with $G$ ranging uniformly over the $m$ free cross words. Even pairs cancel any prefix parity. The common occupied state and the memory purification are fixed inputs. Refine the resulting channel on the free data into single Kraus blocks $T_a$ with output dimension at most $K^2$, accounting for both the reference and the new memory. Forgetting the extra index only decreases divergence. In one block put
$$
 S=T_aT_a^\dagger/D,\qquad X=T_a zG T_a^\dagger/D.
$$
On its support $-S\preceq X\preceq S$. The contribution to the divergence, with the linear trace correction added, is
$$
 \operatorname{Tr}S(\log S-\log(S+\theta X))+\theta\operatorname{Tr}X
 =\int_0^\theta t\operatorname{Tr}X\,\mathcal L_{S+tX}(X)\,dt
 \le c_\theta\operatorname{Tr}X\,\mathcal L_S(X).
$$
Here $\mathcal L_H$ is the derivative of the matrix log at $H$. The identity follows by differentiation and $\mathcal L_H(H)=I$. In the resolvent formula $\mathcal L_H(X)=\int_0^\infty (H+sI)^{-1}X(H+sI)^{-1}ds$, the corresponding quadratic form decreases when $H$ increases. Indeed in vectorised form each kernel is the tensor product of a positive resolvent with its transpose, and tensoring preserves the two positive order comparisons. Use $S+tX\succeq(1-t)S$ and scaling to obtain the displayed bound. Linear trace corrections cancel across the blocks.

As in [Tao and Shen, Eq. (28)](https://arxiv.org/abs/2612.21355), diagonalising $S$ gives the coefficient $s_i s_j(\log s_i-\log s_j)/(s_i-s_j)\le\sqrt{s_i s_j}$ on the squared entries of $G$ in the right singular basis, with equality for coincident eigenvalues. The inequality is the logarithmic-mean bound, equivalently $|x|\le|\sinh x|$. Thus the last quadratic form is at most
$$
 (\operatorname{Tr}S)\operatorname{Tr}(VGVG),\qquad
 V=\sqrt{T_a^\dagger T_a}/\sqrt{\operatorname{Tr}(T_a^\dagger T_a)}.
$$
$V$ is positive, of rank at most $K^2$ and Hilbert–Schmidt norm one. Zero blocks can be dropped. The block masses sum to one and are independent of $G$.

### 8.3. Evaluating the symmetric charge

For completeness we give a generating-function version of the scalar moment argument of [Tao and Shen, Section 9 and Appendix A](https://arxiv.org/abs/2611.05792), using [Leone and Bittel, Lemma 4](https://arxiv.org/abs/2607.29670). Denote the free global Majoranas by $c_i$, $1\le i\le L$, and the self-adjoint Hilbert–Schmidt map $\mathcal A=\sum_i\mathrm{Ad}_{c_i}$. Every cross conjugation occurs 24 times among the distinct-index words in $\mathcal A^4$. All other conjugations have nonnegative pairing with positive $V$. Consequently
$$
 24\sum_G\operatorname{Tr}(VGVG)
 \le\langle V,\mathcal A^4 V\rangle\le
 \langle V,\mathcal A^{2p} V\rangle^{2/p}.
$$
The last step is the scalar power-mean inequality for the spectral measure at the unit vector $V$.

For a pure state $\rho$ let $A_j$ be the sum of squared expectations of Hermitian Majorana words of degree $j$. The conjugations commute and square to identity. Expanding the even exponential gives
$$
 \langle\rho,\cosh(s\mathcal A)\rho\rangle
 =(\cosh s)^L\sum_j A_{2j}(\tanh s)^{2j}
 \le (\cosh 2s)^{L/2}\le \exp(Ls^2).
$$
For the first inequality, the even-word generating polynomial at $v^2$ is the expectation in $\rho\otimes\rho$ of the real Hermitian part of $\prod_i(I+i_{\rm c}v c_i\otimes c_i)$. This follows from the even-word phase squared $(-1)^j$. The norm of each factor is $\sqrt{1+v^2}$, giving $(1+v^2)^{L/2}$. Take $v=\tanh s$. This argument does not require a parity restriction. The nonnegative term of degree $2p$ at $s^2=p/L$ gives
$\langle\rho,\mathcal A^{2p}\rho\rangle\le(2p)!(eL/p)^p\le(4epL)^p$.

Decompose $V$ into its eigenprojectors of rank one. By the triangle inequality for $\|\mathcal A^p V\|_2$ the corresponding moment is at most $(\operatorname{Tr} V)^2(4epL)^p\le K^2(4epL)^p$. Since $(K^2)^{2/p}\le e^2$, averaging over the $m$ labels gives the coefficient in (8). Combining (9), (3) and the conditional chain rule proves (8).

This route accounts for the distribution of singular values overlooked by a visibility count. Two losses remain for unrestricted instruments. The extra term in (9) can accumulate, and the scalar moment estimate costs two logarithms before using (3). Neither loss is discarded in the stated result.


## 9. Why the entropy penalty cannot simply be deleted from (9)

The following test uses just one memory qubit. Fix a particular base-extension pair with positive sign, and measure the added word on two successive copies. Its outcome $s=\pm1$ has mean zero at the base and $\theta$ at the extension. In round one prepare $A+s(B-A)/\theta$ and forget the sign, where
$$
 A=(I+a Z)/2,\qquad B=(I+a X)/2,\qquad a=1/5
$$
with the usual single-qubit Pauli matrices. Both preparations are states, since the larger squared Bloch length is $(8^2+11^2)/15^2<1$. The two resulting memory states are exactly $A,B$.

In round two use the new sign to apply the real rotation
$$
 R_s=\begin{pmatrix}c&-s d\\s d&c\end{pmatrix},\qquad
 c=\cos u,\quad d=\sin u,
$$
again forgetting the sign. Write $C=\cos(2u)$ and $S=\sin(2u)$. The respective output Bloch vectors are $a C\,\mathbf z$ and $a(C\,\mathbf x-\theta S\,\mathbf z)$. For Bloch vectors $v,w$ of lengths $x,y<1$, $y>0$, diagonalising the qubit logarithm gives
$$
 D(v\|w)=\tfrac12\log[(1-x^2)/(1-y^2)]+x\,\operatorname{atanh} x
 -(v\cdot w)\operatorname{atanh}(y)/y .
$$
At zero the lengths of both outputs have zero derivative, whereas the dot product has derivative $-2a^2\theta$. Thus the one-step increase over $D(A\|B)$ has right derivative $2a\theta\,\operatorname{atanh}(a)>0$.

In contrast, for the common purification of $A$, the identity and the real skew rotation generator applied to the memory give two orthonormal vectors, since the generator has zero mean in $A$. In their basis $J_0=\mathrm{diag}(c^2,d^2)$ and $J_1$ differs only by off-diagonal entries $\theta cd$. The log derivative bound in Section 8.2 gives
$$
 D(J_0\|J_1)\le 2c_\theta c^2d^2\frac{\log c^2-\log d^2}{c^2-d^2}
 =O(u^2|\log u|).
$$
Consequently no fixed multiple of the joint charge alone controls the single-edge drift. This example uses permitted operations independent of the unknown state, specified for one hard pair. It leaves open a bound that amortises the loss over histories or labels.
