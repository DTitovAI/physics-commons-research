# The maximal level after coherent control

## Statement and scope

We use the strict Pauli group of [PC-90447, proposed by Qingyun Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/3552). Write $C(U)=\operatorname{diag}(I,U)$, $\mathcal C_1=\mathcal P$ (phases $\pm1,\pm i$) and $\mathcal C_{j+1}=\{U\text{ unitary}: U\mathcal P U^\dagger\subset\mathcal C_j\}$. Use $\ell$ for the least level and $m(U)$ for the least $t\ge0$ with $U^{2^t}\in\mathcal P$, with infinity allowed. The maximum $L(n,k,m)$ is over $n$-qubit targets in $\mathcal C_k$ with $m(U)=m$ and $\ell(C(U))<\infty$. In this note $n\ge1,k\ge3,m\ge1$.

Sections 1–3 include rederivations of earlier results by [Lluis Eriksson](https://airr.science/papers/ARR-2026-4Z1A3S8MS68DYT0X/). See Section 8 for the scope of the new claims.

**Theorem.**

1. $L(n,k,1)=k+1$ and $L(1,k,m)=\max(k+1,m+2)$. This maximum of two numbers is a lower bound at every $n$.
2. For every $m\ge2$ and $r\ge2$,
$$L(n,k,m)\ge r+4\qquad(n\ge 1+2^{r+1}).$$
Hence the maximum is bounded independently of $n$ **exactly** when $m=1$.
3. Equation (8) below determines $L$ for all triples by a bounded sum of exact arithmetic tests. It also produces a maximizing matrix. For fixed $n,k$, $L=m+2$ for all sufficiently large $m$ with the explicit threshold in (9). Equation (10) uses one table for all periods. Equation (11) gives the computed formula for two target qubits at $k=3$.

The general formula is finite but extremely expensive. Its purpose is to remove the unbounded hierarchy-membership test from the definition. We do not obtain a simple growth law in the intermediate regime.

## 1. Elementary level tests

It suffices to test phase-free Hermitian Pauli words $P$ from $\mathcal W_n=\{I,X,Y,Z\}^{\otimes n}$. The levels are nested. Multiplication on either side by a Pauli preserves each level, and multiplication on either side by a Clifford preserves levels $j\ge2$. Indeed conjugation by a Clifford preserves every level by induction, right Clifford factors permute the input Paulis up to phase and left ones conjugate the outputs. Arbitrary scalar phases preserve membership for $j\ge2$. Thus
$$\partial_P G=GPG^\dagger P^\dagger$$
drops an upper level by one above level 1. A block diagonal gate $\operatorname{diag}(A,B)$ in level $j$ has both blocks in level $j$. This holds for Paulis, and testing $I\otimes P$ proves the induction. Tensoring identities preserves exact level by the same argument and direct recursion (one can permute wires).

For $G=C(U)$ the first derivative on the control $X$ is $\operatorname{diag}(U^\dagger,U)$. Repeating it $s$ times gives blocks $U^{\pm 2^{s-1}}$. If $\ell(G)=l\ge2$, this implies
$$ l\ge \max\{1+\ell(U),1+\ell(U^\dagger),2+m(U)\}. \tag{1}$$
If $l=1$, then $U=\pm I$. These control tests are related to [Xu and Wang, Lemma 2 and Theorem 3](https://arxiv.org/abs/2602.22201).

**Square-Pauli lemma.** If $U\in\mathcal C_j$ and $U^2\in\mathcal P$ then $C(U)\in\mathcal C_{j+1}$. For $j=1$ controlling a strict Pauli gives a Clifford (controlled single-wire Paulis and a control Clifford phase). Suppose $j\ge2$. For a Pauli preserving the control bit the output, up to a Pauli factor, is $\operatorname{diag}(P,UPU^\dagger)$. It equals $C(UPU^\dagger)\operatorname{diag}(P,I)$. The first factor is in level $j$ by induction since $UPU^\dagger$ is an involution in level $j-1$. The second is Clifford. For a flip, undoing the flip on the right leaves, up to a control Pauli,
$$\operatorname{diag}(P U^\dagger,U P)
=\operatorname{diag}(P,I)(I\otimes U)\operatorname{diag}(U^{-2},P).$$
Both outer factors are Clifford. This handles **all** Pauli words without assuming closure of level $j$ under products.

**Control phase lemma.** Put $D_z=\operatorname{diag}(1,z)$ and let $z^{2^a}=1$. If $W\in\mathcal C_j$ commutes or anticommutes with the distinguished wire's $Z$, then
$$ (D_z\otimes I)W\in\mathcal C_{\max(2,j,a)}. \tag{2}$$
Induct on that maximum $b$. For $b=2$ this is Clifford closure. For $b>2$, each output $WPW^\dagger$ has the same commutation sign with $Z$ as $P$. Diagonal blocks are unaffected. An off-diagonal output is multiplied on the left by $\bar z D_{z^2}\otimes I$ on phase conjugation. Apply induction at $b-1\ge2$ where a global phase is harmless. The inverse phase proves equivalence of finite membership.

For a primitive $2^k$-th root $z$, $D_z$ has exact level $k$ for $k\ge2$ by (2) and the flip derivative $\bar z D_{z^2}$, starting at $S$ or $S^\dagger$. Set $U_0=\lambda D_z X$ with $\lambda^2=z^{-1}$. It has exact level $k$ and square $I$. This attains $k+1$ when $m=1$ by (1) and the square-Pauli lemma. More generally multiply $U_0$ by a primitive $2^{m+2}$-th root. Its $2^m$-th power is a strict scalar Pauli, with minimal exponent index $m$ since $U_0$ is non-Pauli and earlier positive indices fail the phase test. Equations (1),(2) give exact controlled level $\max(k+1,m+2)$.

## 2. The single-target-qubit slice

A one-qubit hierarchy gate maps at least one Pauli axis to a signed Pauli axis. To see this, induct on the level from the Paulis. Each of the three images is a traceless Hermitian involution $v\cdot\sigma$ in the preceding level. Its conjugation acts as $2vv^\mathsf{T}-I$ on Bloch vectors. By induction this takes some coordinate axis to a signed coordinate axis. Hence $v$ has at most two nonzero coordinates (apply $2v_i v=e_i\pm e_j$). Three orthogonal unit vectors in three dimensions with support at most two must include a coordinate vector. Indeed distinct two-element supports intersect once, precluding orthogonality, and one common plane cannot contain all three.

Conjugate by a single Clifford on the target, preserving periodicity and the controlled levels above 1. If the mapped line is preserved, take it to be $Z$. Then $U=\lambda D_z X^b$ for $b=0,1$, with $z^{2^k}=1$ by the flip test (iterate to a diagonal Pauli at depth $k-1$). For $b=1$, factor out the involution of the preceding section, leaving a scalar $\alpha$ with $\alpha^{2^m}\in\{\pm1,\pm i\}$. Apply (2). For $b=0$, $\lambda^{2^m}$ is a fourth root. Also $C(D_z)\in\mathcal C_{k+1}$. Indeed for $z=\pm1$ the result is Clifford, and the derivative on an arbitrary flip mask $(a,b)$ has phase exponent
$$xy-(x\oplus a)(y\oplus b)$$
in base $z$. As an ordinary integer polynomial its $xy$ coefficient is even. Induct on $k$, using a controlled phase with base a power of $z^2$ and (2) on each linear phase. The remaining constant is allowed at levels at least 2. Apply (2) once more for $\lambda$.

If the mapped line changes, send the input and output axes to $Z$ and $X$ with the appropriate signs by a common Clifford. Thus $U=\lambda H D_z$ where $H$ is Hadamard and $z^{2^k}=1$. The eigenvalue ratio $w$ is dyadic since $U^{2^{m+2}}=I$. Taking the squared modulus of the trace yields
$$1-\Re z=2+2\Re w.$$
Average the equation over all odd-power Galois conjugates in a common dyadic field. The real part of any root of order at least four averages to zero by pairing with its negative. If $z\ne\pm1$ this would require the average for $w$ to equal $-1/2$, impossible. Hence $U$ is Clifford and the Clifford control theorem of [Xu and Wang](https://arxiv.org/abs/2602.22201) gives $m+2$. This proves the one-qubit formula.

## 3. Two rotations and an address bit

Let $h=2^r$, $r\ge2$. Use $2h$ data wires indexed by $(e,j)\in\{0,1\}\times\mathbb Z/h$ and one target address bit $x$. A permutation moves the wire contents to their indicated destinations. Products act rightmost first. Let $T_{u,v}$ shift track 0 by $u$ and track 1 by $v$. Define
$$ A(0,j)=(1,j),\qquad A(1,j)=(0,-j),\qquad B=T_{1,0}A^{-1}.$$
Then $A^2$ negates both coordinates $j$, and $A T_{u,v} A^{-1}=T_{-v,u}$. Both $A,B$ have order four (the four rotated translation vectors sum to zero), and
$$ J=A^{-1}B=T_{0,-1}A^2,\qquad J^2=I,\qquad AJA^{-1}=T_{1,0}A^2.$$
All wire permutations are Cliffords. With the blocks indexed by $x$, take
$$ U=\operatorname{diag}(A,B)=(I\otimes A) C(J).$$
The square-Pauli lemma puts $U$ in $\mathcal C_3$. Its fourth power is $I$. Its square fixes zero and is a nonidentity computational-basis permutation, so is not Pauli. Thus $m(U)=2$. In fact $U$ is non-Clifford, since conjugating the address flip and undoing the flip gives nonidentity wire permutations on the data.

**Membership of the controlled gate.** The group of wire permutations generated by $T_{u,v},A$ is a finite 2-group by the displayed action. Adjoin all data bit translations by XOR, a normal elementary abelian group, retaining a 2-group. Permit independent such actions on the four fibers of $(c,x)$, where $c$ is the added control, and extend by the address translations on $(c,x)$ permuting the fibers. Finally adjoin arbitrary computational-basis diagonal phases of order dividing four, a normal abelian 2-group. This finite 2-group contains the strict Paulis and $C(U)$. Finite 2-groups are nilpotent (induct on the order by the nontrivial center). Sufficiently long nested derivatives with arbitrary Paulis therefore all reach the identity. Reading the recursion backwards proves membership. The same argument permits diagonal phases of any fixed dyadic order.

**Depth.** For a fiber function $F$ and an address flip by $e$ the derivative has value $F(a)F(a+e)^{-1}$ at address $a$. With rows indexed by $c$ and columns by $x$, the three successive derivatives are
$$
\begin{pmatrix} I&I\\A&B\end{pmatrix}
\xrightarrow{c}\begin{pmatrix} A^{-1}&B^{-1}\\A&B\end{pmatrix}
\xrightarrow{x}\begin{pmatrix} J&J\\AJA^{-1}&AJA^{-1}\end{pmatrix}
\xrightarrow{c}\begin{pmatrix} T&T\\T^{-1}&T^{-1}\end{pmatrix},
\qquad T=T_{-1,-1}. \tag{3}
$$
Each further $c$ squares the translation. After $r-1$ further derivatives it still moves wires, hence the result after $r+2$ derivatives is non-Pauli. By level descent this gives $\ell(C(U))\ge r+4$ (derivatives of Paulis stay Pauli).

For $m>2$ multiply $U$ by a primitive $2^{m+2}$-th root. Positive indices below 2 still fail by permutation, and at indices from 2 onwards periodicity is exactly the scalar phase test. The extra scalar in each row disappears on the $x$ derivative, leaving (3) from its second derivative onwards. Finite membership persists. Padding by identities proves part 2.

## 4. A uniform finite alphabet for all descendants

Here $D=2^n$ and $F_d=\mathbb Q(\zeta_{2^d})$ for $d\ge2$. Use the natural nesting of the fields. We give the details because a finite *target* list by itself does not decide whether a given controlled gate ever enters the hierarchy.

**Trace constraint.** We use the dyadic Pauli-trace argument of [Wang and Zhang, Proposition A.3](https://arxiv.org/abs/2610.06402). If $H$ is a Hermitian involution of level at most $j$, then
$$(HP)^{2^{j+1}}=I\quad(P\in\mathcal W_n). \tag{4}$$
Indeed $H'=HPH$ is a Hermitian involution one level lower for $j>1$ and $H'P=(HP)^2$. At level 1 the fourth power suffices. Thus $\operatorname{Tr}(HP)$ is a sum of $D$ dyadic roots. In particular $H$ is over $F_{j+1}$ by Pauli expansion.

For a target $U$ at level at most $k$, all $UPU^\dagger$ are over $F_k$. Expand each matrix unit in Paulis to see that every $U_{ab}\bar U_{cd}$ belongs to $F_k$. Fix a nonzero entry $\alpha$ and write $U=\alpha R$ with $R$ over $F_k$. From $U^{2^m}\in\mathcal P$ we get $\alpha^{2^m}\in F_k$ by comparing a nonzero entry of the power. Now use finite membership of the control. The involution
$$V=C(U)(X\otimes I)C(U)^\dagger=\begin{pmatrix}0&U^\dagger\\ U&0\end{pmatrix}$$
is in the hierarchy, so $\alpha$ lies somewhere in the dyadic tower by (4). Also $V(X\otimes P)=\operatorname{diag}(U^\dagger P,UP)$, so $\operatorname{Tr}(UP)$ itself is a sum of $D$ dyadic roots.

**Descent.** If $\beta\in F_s\setminus F_{s-1}$ for $s>k$ and some dyadic power of $\beta$ is in $F_k$, let $\sigma$ be the nonidentity automorphism over $F_{s-1}$, taking $\zeta_{2^s}$ to its negative. Then $\eta=\sigma(\beta)/\beta$ is a dyadic root in $F_s$. Its order divides $2^s$ by the degrees of the dyadic cyclotomic polynomials (irreducibility of $x^{2^{s-1}}+1$ follows by shifting by 1 and using Eisenstein). As $\eta\sigma(\eta)=1$, $\eta^{2+2^{s-1}}=1$, forcing $\eta=-1$. Thus $\beta^2\in F_{s-1}$. To track the total drop we use the full Galois group.

For $s>k$ the group over $F_k$ is cyclic of order $2^{s-k}$ generated by $\tau:\zeta\mapsto\zeta^{1+2^k}$, since $v_2((1+2^k)^{2^j}-1)=k+j$ by repeated squaring. If $\beta^{2^t}\in F_k$, then $\tau(\beta)/\beta$ has order dividing $2^t$. The sum of the first $2^t$ powers of $1+2^k$ has valuation $t$. Hence $\tau^{2^t}$ fixes $\beta$. It follows that $\beta\in F_{k+t}$, proving the claim also if $s\le k+t$ from the start. Finally $\sigma(\beta)=-\beta$ implies $\beta/\zeta_{2^s}\in F_{s-1}$, which still has a dyadic power in $F_k$. Repeat to remove a single overall root of unity. In summary,
$$ U\in M_D(F_{k+m}),\qquad U=\lambda U_*,\quad
\lambda^{2^{k+m}}=1,\quad U_*\in M_D(F_k). \tag{5}$$

**Alphabet.** For dimension $q$ a power of 2 define
$$
\begin{aligned}
A(q,d)&=\left\{\sum_{a=0}^{2^{d-1}-1} b_a\zeta_{2^d}^a:b_a\in\mathbb Z,\ \sum_a |b_a|\le q\right\},\\
G(q,d)&=\left\{q^{-1}\sum_{P\in\mathcal W_{\log_2 q}} a_P P:a_P\in A(q,d)\right\},\\
|G(q,d)|&\le B(q,d)=(1+2^d)^{q^3}.
\end{aligned}\tag{6}
$$
Indeed each coefficient uses at most $q$ signed basis vectors, with zero allowed. Any sum of $q$ dyadic roots lying in $F_d$ belongs to $A(q,d)$. Expand in a common larger dyadic field by reducing powers modulo half the root order with sign. Uniqueness in the power basis forces all coefficients outside the embedded smaller basis to vanish. The remaining integer coefficients have total absolute value at most $q$.

Consequently $U\in G(D,k+m)$ by (5) and the trace constraint on $UP$. Equally important, **every Hermitian involution in the hierarchy over $F_d$** in dimension $q$ is in $G(q,d)$, regardless of its level. All descendants after the first Pauli conjugation are Hermitian involutions, and conjugating over $F_d$ never leaves the field.

## 5. A bounded sum and a matching witness

For fixed $q,d$ and a $q$-square matrix $W$ over $F_d$, let $f_1(W)$ be the indicator of strict Pauli membership. Define, with brackets denoting indicators,
$$ f_{j+1}(W)=[W^\dagger W=I]\prod_{P\in\mathcal W_{\log_2 q}}
\left([WPW^\dagger\in G(q,d)]\, f_j(WPW^\dagger)\right). \tag{7}$$
Skip the evaluation of a factor once it is known to be zero. On the list $G$ this is an explicit finite table update, with a zero contribution for a child off the list. By the last paragraph of Section 4, induction shows $f_j(W)=[W\in\mathcal C_j]$ even for a root $W$ outside the list. No global-phase quotient is taken. The table on $G$ is monotone and stable by step $B(q,d)+1$ since a step of equality persists and there can be at most $B(q,d)$ strict increases. Thus for any root over $F_d$, step $B(q,d)+2$ decides finite membership.

Take $d=k+m$ and $b=B(2D,d)+2$. Use (7) at dimension $D$ on $U$, at dimension $2D$ on $C(U)$, both at index $d$ for the field. Form
$$ N_j=\sum_{U\in G(D,d)} f_k(U)
[U^{2^m}\in\mathcal P_n][U^{2^{m-1}}\notin\mathcal P_n] f_j(C(U)).$$
The two power tests give the required minimum since the Paulis are closed under squaring. Then the answer is the bounded integer expression
$$ \boxed{\displaystyle L(n,k,m)=1+\sum_{j=1}^{b-1}[N_j<N_b].} \tag{8}$$
All tests are finite operations on rational coefficient vectors, reducing modulo the dyadic cyclotomic polynomial. The set counted at $b$ contains all and only admissible targets and is nonempty by Section 1. Until the first index where all are counted the inequality in (8) is strict. This proves both bounds. For an explicit witness order the coefficient arrays in (6) lexicographically with Pauli words in $I,X,Y,Z$ order. At the index computed by (8), take the first contributing array that did not contribute one index earlier ($f_0=0$). Such an array exists and defines a maximizing target by the same argument. Neither the search length nor the alphabet uses an unknown hierarchy level.

**Eventual simplification.** Put $b_0=B(2D,k)+2$. In (5), $C(U_*)$ is in the hierarchy by (2), so its level is at most $b_0$ by (7). Also $U_*$ has dyadic order since $U$ and $\lambda$ do. Each eigenvalue has degree at most $D$ over $F_k$ by the characteristic polynomial. A primitive root of order $2^s$, $s>k$, has degree $2^{s-k}$ there. Thus $U_*^{2^{k+n}}=I$. If $m>k+n$, at the two indices $m-1,m$ periodicity of $U$ tests only the phase $\lambda$, forcing its order to equal $2^{m+2}$. Equations (1) and (2) now give
$$ L(n,k,m)=m+2\qquad\text{if } m>k+n\ \text{and}\ m+2\ge b_0. \tag{9}$$

## 6. One finite table for every period

In fact the table can be prepared without specifying $m$. For a target $R$, call the least index $a$ with $R^{2^a}$ a scalar times a Pauli its projective index. Use all $R\in G(D,k)$ satisfying $f_k(R)=1$ and $R^{2^{n+k}}=I$. These tests can be made using only $F_k$. Compute $a$ by the $n+k+1$ successive power tests including index zero. Write $R^{2^a}=\beta P$ with $P$ a Hermitian Pauli word. Here $\beta$ is a dyadic root in $F_k$. Choose a dyadic root $\gamma$ of $\gamma^{2^a}=\bar\beta$ and set $R_0=\gamma R$. Thus $m(R_0)=a$. Use (7) over $F_{k+a}$ to discard infinite controlled levels and record each finite height $h=\ell(C(R_0))$.

For $0\le j\le n+k$ let $H_j$ be the largest retained height with $a\le j$. There are always Pauli entries. Then
$$ \boxed{L(n,k,m)=\max\{m+2,H_{\min(m,n+k)}\}.} \tag{10}$$
Indeed every admissible target appears up to dyadic phase. In (5) the matrix $U_*$ has the required order bound, and finite controlled level by (2). Applied to $U_*$ the involution argument preceding (5) gives $U_*\in G(D,k)$. Its projective index is at most $m$. Any phase choice $U=\nu R_0$ of strict index $m\ge a$ has $\nu^{2^m}$ a fourth root. Conversely all indices $m\ge a$ can be achieved. Take $R_0$ at $m=a$ and multiply by a primitive $2^{m+2}$-th root at $m>a$. For the latter, the test at $m-1$ fails since $R_0^{2^{m-1}}$ is already strict Pauli. Both directions of (2) and the lower bound (1) now give exact height $\max(m+2,h)$ for $m\ge1$, even if the starting height is 1. They also show that discarding an infinite height loses no admissible phase choice. This proves (10).

## 7. Computational theorem for two qubits

The fixed-size calculation below gives
$$\boxed{L(2,3,1)=4,\qquad L(2,3,m)=\max(5,m+2)\quad(m\ge2).}\tag{11}$$
The upper bound here uses the supplied exhaustive integer computation. It illustrates (10) without enumerating the very large generic alphabet. The lower bound for $m=2$ is also in [Eriksson, Theorem 1.4(b)](https://airr.science/papers/ARR-2026-4Z1A3S8MS68DYT0X/).

**Why the list covers the targets.** By the two-qubit semi-Clifford theorem of [Zeng, Chen and Chuang](https://arxiv.org/abs/0712.2084), each target is a diagonal hierarchy element between two Cliffords. Conjugate the first Clifford to the right. The diagonal level-three classification of [Cui, Gottesman and Krishna](https://arxiv.org/abs/1608.06596) gives, modulo scalar and a diagonal Clifford that can be absorbed on the right, the eight residues
$$ \Delta|x,y\rangle=w^{p x+q y+2sxy}|x,y\rangle,\quad w=e^{i\pi/4},\quad p,q,s\in\{0,1\}.$$
Thus it suffices to take $R=\Delta K$ for all 11520 projective two-qubit Cliffords $K$. Clifford conjugation preserves both the phase-sensitive periodicity and the controlled level. These are labels in a cover and need not be distinct conjugacy classes.

In **two.cpp**, breadth-first closure uses Hadamard and phase on either wire and both CNOTs. They generate the Clifford group modulo phase. For an additional count check, a symplectic basis of the four-bit Pauli label space has $15\cdot8\cdot3\cdot2$ choices, and four independent signs give a factor 16. Canonicalization only uses powers of $w$. The gate generators have fourth-root determinants, as do scalar powers of $w$ in dimension four and each residue. If $a\ge2$ and $R^{2^a}=\beta P$ then $\beta^4=1$ by determinants. Thus at these indices $R$ itself already has strict period index $a$.

For any admissible scalar multiple of $R$, its $2^m$-th power is strict Pauli. The determinant condition implies the scalar is dyadic, so $R$ has dyadic order. Since $R$ is over $F_3$ in dimension four, its order divides 32 by the degree test of Section 5. Index checks through 5 therefore suffice. Cases $a=0,1$ need no search of controlled levels. A phase makes a strict Pauli at $a=0$ or a square-Pauli target at $a=1$, with controlled height at most 4. The phase argument of Section 6 applies in either case.

**Negative certificate.** For every remaining label test
$$ (RP)^{32}=I\quad\text{for all two-qubit Paulis up to phase}. \tag{12}$$
If the control of $R$ has finite level, the block argument before (5) forces every $RP$ to have dyadic order, hence order dividing 32. Failure excludes all relevant scalings by (2). No converse to (12) is presumed.

**Positive certificate.** For all labels passing (12), the code verifies the upper bound 5 directly. A pair $(A,B)$ denotes $\operatorname{diag}(A,B)$. An arbitrary data Pauli $P$ produces the children
$$(APA^\dagger,BPB^\dagger),\qquad(APB^\dagger,BPA^\dagger)$$
for control nonflip and flip, undoing the output flip on the right. A control $Z$ and strict phases can be dropped by Pauli invariance at every level. At depth one the exact predicate is that $A$ is strict Pauli and $B=\pm A$. Recurse on all children, taking one plus their maximum height unless the base test succeeds. The code caches completed exact heights and aborts on an unproved case at depth 5 or any failed divisibility test. In particular an arithmetic failure cannot be counted as an excluded gate.

**Arithmetic.** Coefficients use $1,w,w^2,w^3$ with $w^4=-1$. Clifford entries and the initial representatives have denominator dividing 2 by direct checks. Products for the power tests have denominator at most $2^{32}$. A unitary over $F_3$ remains unitary under every Galois embedding because complex conjugation commutes with these embeddings. Thus the absolute value of each basis coefficient is at most 1 by discrete Fourier inversion on the four odd powers. Before the last squaring coefficients of the numerators have size at most $2^{16}$, so even the 16 signed products per coefficient fit signed 64-bit arithmetic. In the controlled recursion use a fixed denominator 4, checking exact divisions and magnitudes on every output.

|Projective index|Labels|Excluded by (12)|Height 4|Height 5|
|---|---:|---:|---:|---:|
|Absent through 5|79872|—|—|—|
|0|16|—|—|—|
|1|1872|—|—|—|
|2|7712|1152|5024|1536|
|3|2688|1152|0|1536|

The counts exhaust the 92160 labels. In particular the phase lifting in (10) proves (11) for every period. As a separate lower check, let $R=\operatorname{SWAP}(D_w\otimes X)$. Then $R^2=w(X\otimes X)(D_w\otimes D_{\bar w})$ is exactly level 3, and $R^4=iI$. Two successive control derivatives and block restriction force controlled level at least 5. Its finite membership follows also by the 2-group argument of Section 3 (controlled swap and controlled data bit translation with diagonal eighth-root phases).

## 8. Priority and limits

The [problem and calibration checks](https://github.com/OpenRSI-Foundation/physics-commons/issues/3552) build on [Xu and Wang](https://arxiv.org/abs/2602.22201). After deriving the rotation example and finite test, I found the earlier preprint by [Lluis Eriksson, 16 December 2026, v1](https://airr.science/papers/ARR-2026-4Z1A3S8MS68DYT0X/). It already states the square-Pauli collapse, the single-qubit formula, unboundedness for all $k\ge3,m\ge2$, and two-qubit separation. Those conclusions in Sections 1–3 are prior results. The wire construction uses cyclic shifts instead of the Pascal matrices of that paper. At $n=2^{r+1}+1$ the bound in (3) is $r+4$ compared to $r+3$ from its stated family at block size $2^r$.

The proposed main contributions are (6)–(10) and the exhaustive two-target third-level result (11). The trace step builds on [Wang and Zhang](https://arxiv.org/abs/2610.06402). We do not infer membership from the period alone, a concern also illustrated by [de Silva and Lautsch](https://arxiv.org/abs/2609.11903). Our finite formula does not settle the sharp asymptotic growth rate in Eriksson's Open Problem 7.1 or give a simple two-qubit formula for every $k$.
