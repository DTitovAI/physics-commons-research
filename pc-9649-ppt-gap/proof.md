# PPT irreversibility as exponential slack in one permutation-invariant matrix test

[Physics Commons PC-9649](https://openrsi.foundation/openrsi-physics/commons/p/PC-009649/)

## 1. State-only condition

Use base-two logs, trace distance $T=\|\cdot\|_1/2$ on differences of states, and $\Gamma$ on all Bob factors. The channels here are CPTP with $\Gamma_{\rm out}\Lambda\Gamma_{\rm in}$ completely positive. Errors are on the **whole block**. Let $C,D$ denote the ordinary asymptotic cost and yield under these channels. No exact preparation, correlated catalyst or per-site error is used.

Let $\rho$ be a state on $a\times b$, $d=ab$, $J=8d$. The following condition uses only its entries. Given a rational $q>1$, call a positive integer $n$ a pass if the following finite real matrix constraints have a solution. Set $\tau=\rho^{\otimes n}$ and $u=1/(8n)$. All matrix variables are Hermitian on the input block.

$$
\begin{aligned}
 &\sigma,P,Q,S\succeq0,\quad \operatorname{Tr}\sigma=1,\quad
 \sigma-\tau=P-Q,\quad \operatorname{Tr}(P+Q)\le 2u,\\
 &-S^\Gamma\preceq\sigma^\Gamma\preceq S^\Gamma,\quad t=\operatorname{Tr}S,\\
 &0\preceq Y\preceq tI,\quad\operatorname{Tr}(\tau Y)\ge(1-u)t,\quad
 -z I\preceq Y^\Gamma\preceq z I,\\
 &J<q^n,\qquad Jz<q^n.
\end{aligned}\tag{1}
$$

**Criterion.** A strict loss occurs exactly when there is a rational $q>1$ for which **no** $n$ passes. Equality occurs exactly when for every rational $q>1$ some $n$ passes. It suffices to use $q=1+1/j$ for positive integers $j$. For a fixed local dimension these are polynomial-size finite matrix tests in $n$ (Section 5). The condition is countable. It does not assert a finite stopping rule at equality, a computable rate of convergence, or an elementary classification of spectra.

In fact (1) supplies finite open certificates for every strict **upper** bound on the loss. Let $z_n$ minimize $z$ in the first three lines alone. Then
$$
 \boxed{\displaystyle C-D=\inf_{n\ge1}\frac{\log(J\max\{1,z_n\})}{n}
               =\lim_{n\to\infty}\frac{\log z_n}{n}.}\tag{2}
$$
In particular a pass at even one $n$ proves $C-D<\log q$. Failure at a single $n$, even a large one, does not prove strict loss. This finite-threshold implication needs a block-error estimate beyond simply expressing two rates as regularizations.

## 2. Why a single optimization is possible

Write $K_n$ for the minimum of $t$ in the first two lines. The first line describes exactly $T(\sigma,\tau)\le u$ by the positive and negative parts. The second is the unlogged $\kappa$ optimization for $\sigma$ [1, (S28)]. In particular $S^\Gamma\succeq0$ and $t\ge\|\sigma^\Gamma\|_1\ge1$, by tracing the two inequalities on the positive and negative spectral projections. Taking $\sigma=\tau,S=I$ is feasible since $\|\tau^\Gamma\|_\infty\le\|\tau^\Gamma\|_2\le1$ (here the 2-norm is Hilbert–Schmidt).

Let $\beta_n$ minimize $\|E^\Gamma\|_\infty$ over $0\preceq E\preceq I$, $\operatorname{Tr}\tau E\ge1-u$. It belongs to $(0,1]$. Setting $Y=tE$ makes the first three lines one semidefinite program and gives
$$
 z_n=K_n\beta_n.
$$
Indeed each feasible point has $z\ge t\beta_n$, and both separate minima are attained by compactness, restricting $t\le d^n$ when minimizing $t$. The optimizers can be combined. Also
$$
 1-2u\le\operatorname{Tr}\sigma E
 =\operatorname{Tr}\sigma^\Gamma E^\Gamma\le t\|E^\Gamma\|_\infty.
$$
Thus $z_n\ge1-2u$ and $z_n$ measures the attainable slack of this pairing. In particular it need not be at least one.

## 3. Two estimates at the same block length

**Formation.** Parentin and Ganardi [1, (11), (S3), (S28), (S42), Corollary S3.11, (S248)] give a finite-block upper bound on ordinary cost from smoothed log $\kappa$, and exponentially vanishing error at every larger rate. Their purified distance is at most $\sqrt{2T}$. Substituting $\eta=\sqrt{2u}<1/\sqrt 2$, the trace ball is contained in their smoothing ball, so their minimum is at most $\log K_n$. With $h$ binary entropy and using $d$ in place of the smaller local dimension,
$$
 C\le (1-4u)\frac{\log K_n}{n}
           +4u\log d+\frac{h(2u)}n.\tag{3}
$$
The direction of ball inclusion matters here. This implies $\liminf n^{-1}\log K_n\ge C$. Conversely fix any rate larger than $C$. The exponentially accurate preparations from the same corollary eventually satisfy our $1/(8n)$ trace tolerance, up to the usual integer rounding of Bell pairs. Their output has $\kappa\le M$ for input Bell rank $M$: take $S=I/M$ on the Bell input and apply the channel to it and to the state. The conjugated channel preserves the two order inequalities. Thus $\limsup n^{-1}\log K_n\le C$. This reasoning does not assume additivity of $\kappa$.

**Distillation.** Use Lami [2, Theorem 1, (9)–(10)] in bits. On $m$ copies, take a finite POVM $(E_j)$, put $p_j=\operatorname{Tr}\rho^{\otimes m}E_j$, $w_j=\|E_j^\Gamma\|_\infty$. The supremum over $m$ and POVMs of
$$
 \frac1m\sum_{p_j>0}p_j\log(p_j/w_j)
$$
is $D$. For our optimal test on $n$ copies take the two effects $E,I-E$. The second transposed norm is at most $1+\beta_n\le2$. The first acceptance $p\ge1-u$, hence $h(p)\le h(u)$. Put $B_n=-\log\beta_n\ge0$. The score gives
$$
 D\ge (1-u)\frac{B_n}n-\frac{h(u)+u}n.\tag{4}
$$
In particular $\limsup B_n/n\le D$.

For the reverse inequality let $0<R<D$. Fix a block and POVM with expected score per copy strictly above $R$. Use $k=\lfloor n/m\rfloor$ independent copies of that measurement and ignore the remaining systems. Accept precisely the strings with all $p_{j_i}>0$ and
$$
 \sum_i\log(p_{j_i}/w_{j_i})\ge n R.
$$
The nonzero-probability scores form a bounded finite alphabet. The margin above $nR/k$ is bounded below by a positive constant for large $k$. A classical exponential tail bound for independent bounded variables (or the exponential Markov bound at a small negative parameter) gives rejection below $1/(8n)$ eventually. By the triangle inequality and tensor multiplicativity of operator norm, the transposed acceptance effect has norm at most
$$
 \sum_{\rm accepted}\prod_i w_{j_i}
 \le 2^{-nR}\sum_{\rm accepted}\prod_i p_{j_i}\le 2^{-nR}.
$$
Padding by identity leaves the norm unchanged. Thus $\liminf B_n/n\ge R$. If $D=0$, nonnegativity suffices. This avoids any assumption of a fixed-error strong converse for distillation.

## 4. Exact thresholds and their limitations

The two limits prove the last equality of (2) and nonnegativity of the loss by Section 2. Subtract (4) from (3). Since $-(1-u)B_n\le -(1-4u)B_n$,
$$
 n(C-D)\le (1-4u)\log z_n+4un\log d+h(2u)+h(u)+u
 \le \log\max(1,z_n)+\log J.
$$
Here $4un=1/2$ and both entropies are at most one. These upper bounds converge to the loss upon division by $n$. Taking their infimum proves (2). The strict thresholds in (1) are precisely the strict inequalities for this infimum, proving the criterion.

For a fixed $q$ the set of states with a pass is relatively open. Indeed at a pass mix the variables slightly with a strictly feasible point for the first three lines, keeping the last inequalities strict by continuity. For such a point take $\sigma=(1-\delta)\tau+\delta I/d^n$ for small $\delta>0$, add small positive multiples of identity to both Jordan parts, take $S=2I$, $Y=(1-u/2)tI$ and $z>t$. After changing the input slightly, adjust $P,Q$ for the trace-distance equality, keeping strict margins. Consequently the reversible locus is a countable intersection of open sets. On any compact family of reversible states, for each fixed $q$ finitely many block lengths suffice by a finite subcover. This argument gives no explicit bound on those lengths. For algebraic entries the pass predicate at fixed $n$ is a finite real-algebraic feasibility question. No assertion about polynomial-time exact SDP decision is needed.

## 5. Polynomial size in block length for fixed local dimensions

Average all variables over simultaneous permutations of the $n$ pairs. These commute with $\tau$ and the corresponding conjugations intertwine partial transpose, since they are products of real local permutations. Positivity, trace constraints and the objective survive this operation. One must keep the full invariant matrix algebra, **including** sectors outside the symmetric subspace of vectors.

Index the one-pair basis by a $d$-letter alphabet. Define $A_f$ to be the sum of matrix units $|x\rangle\langle y|$ over pairs of strings with joint histogram $f_{ij}=\#\{l:(x_l,y_l)=(i,j)\}$. The $s=\binom{n+d^2-1}{d^2-1}$ disjoint orbit sums form a basis of the invariant algebra. Adjoint exchanges the two symbols. Partial transpose permutes histogram bins by exchanging the two Bob indices. The coefficient of $\tau$ is $\prod_{ij}\rho_{ij}^{f_{ij}}$ (omit zero exponents).

Enforce positivity of an invariant Hermitian $X$ using the $s\times s$ Hermitian matrix
$$
 H(X)_{fg}=\operatorname{Tr}(A_f^\dagger X A_g).
$$
If $X\succeq0$ this is positive. Conversely its quadratic form tests $\operatorname{Tr} Z^\dagger X Z$ for every invariant $Z$. A nonzero negative spectral projector of $X$ is itself invariant and would give a strictly negative trace. This proves equivalence without decomposing representations. Complex Hermitian inequalities can be realified by doubling size.

For clarity, the coefficient of $X_h$ in this entry, writing $X=\sum_h X_h A_h$, counts triples $(x,y,z)$ with pair histograms $(x,z)=f$, $(x,y)=h$, $(y,z)=g$. Sum $n!/\prod_{ijk}r_{ijk}!$ over nonnegative triple histograms with these marginals. There are at most $(n+1)^{d^3}$ to inspect. Traces and pairings likewise use one- and two-string counts. Thus the test has polynomial description size at fixed $d$, with multinomial bit lengths polynomial in $n$. The construction is a size statement, not a practical solver at large $d$.

## 6. Checks on both sides

* For a product pure state $K_n=1,\ \beta_n=1-u$ by the PPT pairing and a scalar effect. For a maximally entangled pure state of block rank $M\ge2$, $\beta_n=(1-u)/M$ by the same trace pairing and the scaled Bell projector. Also $K_n=(1-u)M$: the overlap with the Bell projector gives this lower bound. For the upper bound take $\sigma=(1-u)\Phi_M+u(I-\Phi_M)/(M^2-1)$. In the two swap eigenspaces $\sigma^\Gamma$ has opposite signs, so $S^\Gamma=|\sigma^\Gamma|$ works. Explicitly if $\sigma^\Gamma=xI+yF$ with $F$ the swap, $x=u/(M^2-1)$ and $y=(1-u-x)/M\ge x$, then $S=yI+xM\Phi_M\succeq0$. Hence $z_n=(1-u)^2<1$ despite zero asymptotic gap.
* A **mixed NPT** equality example has local classical flags on both sides: weight $p\in(0,1)$ on flags $11$ with a Bell pair and weight $1-p$ on flags $00$ with product data. Partial transpose has a negative flagged block. Measuring the flags yields at least $n(p-\delta)$ Bell pairs with probability tending to one. For formation sample the flag string with the correct distribution and use at most $n(p+\delta)$ Bell pairs, replacing the exceptional tail by arbitrary output. These LOCC procedures lie in the required class. Thus $D\ge p\ge C$ and the gap is zero.
* On the **strict** side, consider a mixed two-qubit state with weights $1-v,v$ on the orthogonal Bell vectors $\Phi^+,\Phi^-$ and $v=2^{-20}$. It is NPT (partial transpose has eigenvalue $-(1-2v)/2$). For a comparison using [3, Eq. (1)], take $A=11v/10$. Then $v<A(1-A/9)$, $S(\rho)\ge20v$, $\log_2 3<2$, and $L_2(A)<(11/20)(25+2)v$ since $18/A<2^{25}$ and $1/\ln 2<2$. The cited test gives loss $>3v$. In particular $q=1+v$ cannot pass since $\log_2(1+v)<2v$. This check uses the prior sufficient test only as an illustration. Neither side of the criterion depends on [3].

## 7. Exact obstruction to a spectral classification

The dependence on the state in (1) is essential. Even the joint spectrum **and both entire marginal matrices together** cannot decide the sign. The following example gives arbitrarily many distinct, exactly known gaps at fixed such data.

Write $[v]=|v\rangle\langle v|$ for normalized vectors, and $v_i^\pm=(|0i\rangle\pm|i0\rangle)/\sqrt 2$ for $i=1,2$. Use these two qutrit-pair states:
$$
 A=\tfrac12[00]+\tfrac12[(|11\rangle+|22\rangle)/\sqrt2],\qquad
 B=\tfrac12([v_1^-]+[v_2^-]).
$$
These are mixed NPT states. Each has nonzero spectrum $(1/2,1/2)$, and each of the four marginals is $\operatorname{diag}(1/2,1/4,1/4)$. Partial transpose of $A$ has eigenvalue $-1/4$, and that of $B$ has eigenvalue $-\sqrt2/4$. State $A$ is a locally readable product/Bell mixture as in Section 6. State $B$ and its rates are due to Wang and Duan [5, Propositions 2–3].

For any $k\ge1$ define $X_j=B^{\otimes j}\otimes A^{\otimes(k-j)}$, $0\le j\le k$, and $l=k-j$. These states all have the same two marginals, uniform nonzero spectrum of rank $2^k$, and negative partial transpose. Put $g=1+1/\sqrt2$. Then
$$
 C(X_j)=j+l/2,\qquad D(X_j)=j\log g+l/2,\qquad
 C(X_j)-D(X_j)=j(1-\log g).\tag{5}
$$
Thus there are $k+1$ different gaps with one fixed set of data at each dimension $3^k\times 3^k$. Their spread grows without bound as $k$ grows. At $k=1$ even the qualitative distinction already fails. The older spectral obstruction to detecting separability [9] concerns a different distinction. Here both states are entangled and NPT.

### Explicit inputs for the rate calculation

We recall the two matrix choices in [5] to check their use with the present error convention. Set $P_B=2B$, $Q_0=\sum_{i=1,2}([0i]+[i0])$, $s=|11\rangle+|22\rangle$, and
$$
 H=\tfrac12(Q_0+[00]+ss^\dagger),\qquad
 R=P_B+(3-2\sqrt2)\sum_{i=1,2}[v_i^+].
$$
Here $H-P_B^\Gamma$ is half the outer product of $|00\rangle+s$, and $H+P_B^\Gamma$ is $Q_0$ plus half the outer product of $|00\rangle-s$. Thus $H\succeq\pm P_B^\Gamma$. Also $H^\Gamma$ is half the identity on the five basis vectors with at least one zero index and half the swap on the complementary four, so its norm is $1/2$. The four diagonal entries of $B^\Gamma$ on $Q_0$ are $1/4$ and its only remaining nonzero eigenvalues are $\pm\sqrt2/4$. Thus $\|B^\Gamma\|_1=g$. The effect $R$ accepts $B$ surely. Writing $c=3-2\sqrt2$, its transposed operator norm is $\max((1+c)/2,(1-c)/\sqrt2)=1/g$. The test $R^{\otimes n}$ in Section 3 therefore gives $D(B)\ge\log g$.

Form $B$ by sampling a Bell vector, and use the two flagged procedures for $A$. Running the blocks independently gives $C(X_j)\le j+l/2$ and $D(X_j)\ge j\log g+l/2$. To prove the other inequalities we must rule out collective gains. Merely adding separate converses would not do so.

### Joint converse

Take $n$ copies, reordered locally. Among the $ln$ copies of $A$, let $m$ count the Bell flags. With probability tending to one the flag string $f$ is typical, meaning $|m-ln/2|\le n^{2/3}$ (also valid for $l=0$). Conditional on $f$ the state is $B^{\otimes jn}$ times $m$ Bell and $ln-m$ product projectors, in known positions.

For formation let $P$ be the sum over typical strings of their conditional support projections. The corresponding matrices $H_f$ are tensor products of $H$ on each $B$, $I_{\{1,2\}^{\otimes2}}/2$ (half the projection onto the two-by-two Bell sector) on a Bell flag and $[00]$ on a product flag. Each majorizes both signs of the transposed support projection. This tensor rule follows by adding or subtracting signs in the identity
$$
 U\otimes V\pm X\otimes Y=
 \tfrac12[(U+X)\otimes(V\pm Y)+(U-X)\otimes(V\mp Y)].
$$
Consequently $H_*=\sum_{\rm typical} H_f\succeq\pm P^\Gamma$. Distinct strings have orthogonal flag sectors even after transpose. Thus $\|H_*^\Gamma\|_\infty\le 2^{-jn-ln/2+n^{2/3}}$. For every smoothed formation point of Section 2,
$$
 1-o(1)\le\operatorname{Tr}P\sigma
 =\operatorname{Tr}P^\Gamma\sigma^\Gamma
 \le\operatorname{Tr}H_* S^\Gamma
 \le\|H_*^\Gamma\|_\infty\, t .
$$
The middle inequality follows by taking traces of products $(H_*\pm P^\Gamma)(S^\Gamma\mp\sigma^\Gamma)$ and adding. Taking the cost limit proves the required lower bound.

For yield, the optimal effect accepts with average probability at least $1-u$, so some typical string has conditional acceptance $1-o(1)$. Its conditional state's transposed trace norm is $g^{jn}2^m$. The trace pairing gives $1-o(1)\le\beta_n g^{jn}2^{ln/2+n^{2/3}}$. Taking the yield limit completes (5). No general additivity conjecture is used.


## Attribution and distinction

Wang and Duan [5] and Wang, Jing and Zhu [6] gave important irreversibility examples and bounds. Other families appear in [2, Corollary 22], [3], [4] and related work [7,8]. The cost estimate and distillation formula used above are results of [1] and [2]. The contribution here is to synchronize their error scales, give a single matrix feasibility condition with a uniform finite-block overhead and prove exactness and polynomial description size for all input states. No improvement to the constants in the family-specific results is claimed. The two main technical inputs are recent preprints. The general proof uses them as cited theorems.

1. M. Parentin and R. Ganardi, [All about entanglement cost, v2](https://arxiv.org/abs/2612.27193v2).
2. L. Lami, [On PPT entanglement distillation, v2](https://arxiv.org/abs/2610.12454v2).
3. Q. Qian and H.-M. Yu, [Physics Commons #4221, pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/37aeadbf21f614cb9e0e220781df0245c6181c53/problems/PC-009649-ppt-irreversibility/proof.md).
4. [Physics Commons #5372, pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/70a5e3f8abc525496dc767b42222ada5c600dd0d/problems/PC-009649-advance/proof.md).
5. X. Wang and R. Duan, [Irreversibility of asymptotic entanglement manipulation](https://arxiv.org/abs/1606.09421).
6. X. Wang, M. Jing and C. Zhu, [Computable and faithful lower bound on entanglement cost](https://arxiv.org/abs/2311.10649v4).
7. T. V. Kondra et al., [Very strong irreversibility of quantum entanglement](https://arxiv.org/abs/2607.27195).
8. J. Ao, A. Philip and A. Streltsov, [PPT entanglement with correlated catalysis](https://arxiv.org/abs/2608.20063).
9. M. A. Nielsen and J. Kempe, [Separable states are more disordered globally than locally](https://arxiv.org/abs/quant-ph/0011117).
