# Strict local loss for minimum-error discrimination without repetition

Denis Titov · [PC-91725](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91725)

**Theorem.** Let $N\ge3$, $2\le k\le N$ and $0<s<1$. Draw an injection $f:[k]\to[N]$ uniformly and send $\Psi_f=\bigotimes_{i=1}^k\psi_{f(i)}$, where the unit vectors in $\mathbb C^N$ have pairwise inner products $s$ off the diagonal. For guessing all of $f$ with minimum error,
$$
P_{\rm local}\ \le\ \max_{\rm SEP}P\ <\ P_{\rm joint}.
$$
Here SEP allows every POVM with fully separable effects, and the first quantity takes the supremum over the finite-round LOCC protocols in the question. The gap need not be uniform in the parameters.

This answers the [problem proposed by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/17990) and proves the minimum-error inequality (48) of [Murshid, Gupta, Russo and Bandyopadhyay, Conjecture 14](https://arxiv.org/pdf/2506.20560#page=15). Their Theorem 1 treats $(3,2)$. [Murshid, Gupta and Bandyopadhyay](https://arxiv.org/abs/2612.40653) address unambiguous discrimination and leave this minimum-error part open in their discussion. We use the optimal measurement on the signal span, then test what a separable extension to the entire tensor product would require. When all letters occur, one repeated-letter test word will be decisive.

## 1. What equality would impose

Use inner products linear in the second argument. Write $\mathcal I$ for the injections, $L=|\mathcal I|$ and $D$ for Hamming distance. Also write $\Psi_q$ for an arbitrary word, with repetitions allowed. The single-letter Gram matrix is $(1-s)I+s\mathbf 1\mathbf 1^*$, hence the letters form a basis. All words form a tensor product basis. Let $A$ have columns $\Psi_f$ for $f\in\mathcal I$, and set
$$
G=A^*A=(s^{D(f,g)})_{f,g\in\mathcal I},\qquad C=G^{1/2},\qquad U=AC^{-1},\qquad \mu_f=U e_f .
$$
Then $C$ is real symmetric positive definite, and $U$ is an isometry onto the signal span $\mathcal S$. Both $G$ and $C$ are invariant under position permutations and simultaneous relabellings of the alphabet. These actions are implemented on the original space by permuting tensor factors and by applying the same letter permutation unitary to each factor. Such a unitary exists since the one-letter Gram matrix is invariant. The actions carry $\mu_f$ to the corresponding $\mu_{f'}$ without any phase. In particular $C_{ff}=c>0$ is constant.

For any POVM $M_f$, write $B_f=U^*M_fU$. The positive semidefinite inequality
$$
cC-Ce_fe_f^*C\succeq0
$$
is Cauchy–Schwarz for $C$, with kernel exactly $\mathbb C e_f$. Pairing with $B_f$ and summing gives $LP\le c\,\mathrm{tr}(C)=Lc^2$. The projectors onto the $\mu_f$, extended by any POVM on $\mathcal S^\perp$, attain this value. Equality forces every $B_f$ to be supported on its respective kernel and hence $B_f=e_fe_f^*$ by completeness. Since $0\le M_f\le I$, this implies in the **full** space
$$
 M_f\mu_f=\mu_f,\qquad M_f\mu_g=0\quad(g\ne f). \tag{1}
$$

Suppose there is an optimum with separable effects. Each $M_f$ is a finite sum of $|v\rangle\langle v|$ with $v$ product, weights absorbed. Indeed the convex hull of normalized product projectors is compact in finite dimensions, with finite decompositions by Carathéodory. From (1), each summand has $v\perp\mu_g$ for $g\ne f$. Call it active when $\langle v,\mu_f\rangle\ne0$. There is at least one active summand. Since $A=UC$,
$$
 \langle v,\Psi_g\rangle=\langle v,\mu_f\rangle C_{fg},\qquad
 \mu_f=\sum_{v\ \mathrm{active}} v\,\langle v,\mu_f\rangle. \tag{2}
$$

For every active $v=\bigotimes_i v_i$, define
$$
 z_{i,b}=\frac{\langle v_i,\psi_b\rangle}{\langle v_i,\psi_{f(i)}\rangle}.
$$
The denominator is nonzero by (2) at $g=f$. The array can depend on the summand. All such arrays satisfy
$$
 z_{i,f(i)}=1,\qquad
 \prod_i z_{i,g(i)}=C_{fg}/c\quad(g\in\mathcal I). \tag{3}
$$

## 2. At least one spare letter

Assume $k<N$. In (3), replacing one entry of $f$ by any unused letter $b$ determines $z_{i,b}$. By symmetry the value is common to all $f,i,b$ with $b$ unused. It cannot vanish. Otherwise (3) would make $C$ block diagonal by image set, and $C^2=G$ has strictly positive entries even between different sets.

Fix one unused letter $b$. For $j\ne i$, use the injection obtained by moving position $j$ to $b$ and position $i$ to $f(j)$. Equation (3) now determines $z_{i,f(j)}$ by division by $z_{j,b}$. Thus every normalized overlap in each position is fixed. The letters are a basis, so all active products for this outcome are parallel. By the second identity of (2), $\mu_f$ itself is product.

Expand its individual factors in the **original letter basis**. The supports of distinct factors must be disjoint, since a repeated letter in two supports would give a nonzero repeated-word coefficient, impossible in $\mathcal S$. The symmetry fixing $f$ includes every position permutation compensated by the corresponding permutation of its used letters, fixing unused letters pointwise. It preserves $\mu_f$, so the supports have equal sizes and any unused letter in one would occur in all. Since $k\ge2$, none occurs. The $k$ nonempty disjoint supports within $k$ letters are therefore singletons.

This would make each $\mu_f$ proportional to a signal word. No two such words are orthogonal. This contradicts $U^*U=I$.

## 3. All letters used

Now $k=N$. Index the rows of each active array by $a=f(i)$, and write $z_{ab}$ for its entry in column $b$. A transposition in (3) gives $z_{ab}z_{ba}=A_2$ for any distinct letters. A three-cycle gives $z_{ab}z_{bd}z_{da}=A_3$ for any three distinct letters. These are real constants independent of the summand, letters and $f$, by the symmetry of $C$.

In fact $A_2\ne0$. There must be a nonzero off-diagonal entry of $C$, since $C^2=G$. In its row the permutation of labels producing that entry and its inverse yield the same nonzero value in (3), since they have the same cycle type. More explicitly the stabilizer of $f$ acts by conjugation on $g\circ f^{-1}$. Along any moved edge both orientations therefore have nonzero entries in the same active array. This proves the assertion.

Every off-diagonal factor is now nonzero. Multiplying a three-cycle by its reverse gives $A_3^2=A_2^3$. Thus the real number $t=A_3/A_2$ is nonzero, $t^2=A_2$, $t^3=A_3$, and $|t|<1$ by positive definiteness of the two-by-two principal minors of $C$. No choice of sign for $t$ is assumed.

Set $u_1=1$, $u_b=z_{1b}/t$ for $b\ne1$. The two-cycle identities and the three-cycles through 1 give
$$
 z_{ab}=t\,u_b/u_a\quad(a\ne b),\qquad
 C_{fg}=c\,t^{D(f,g)}. \tag{4}
$$
The second identity follows by cancellation of all $u$ factors on permutations. The $u$'s themselves can be complex and can vary with the active summand.

### A test outside the signal span

For any word $q$, let $m_b(q)$ be its letter counts. From (4) the ratio of product overlaps is
$$
 \frac{\langle v,\Psi_q\rangle}{\langle v,\Psi_f\rangle}
 =t^{D(f,q)}\prod_b u_b^{m_b(q)-1}.
$$
Taking the inner product in (2) with $\Psi_q$ gives
$$
 \langle\mu_f,\Psi_q\rangle
 =c\,t^{D(f,q)}
 \sum_{v\ \mathrm{active}}|\langle v,\mu_f\rangle|^2
 \prod_b u_b(v)^{m_b(q)-1}. \tag{5}
$$
For fixed $f$, after division by $c\,t^{D(f,q)}$ only the counts of $q$ matter. For fixed counts the quotient is also independent of $f$: permuting positions carries any permutation $f$ to any other and preserves both counts and Hamming distance when applied to both words. This argument uses the covariance of $\mu_f$ and requires no covariance of a particular separable decomposition.

Take $q=(x,\ldots,x,y)$ with $x\ne y$. For $z\ne0$ let $w_z$ on permutations take the values $z,z^{-1},1$ according as the last letter is $x,y,$ or another letter. Direct counting gives $z^{D(f,q)}=z^{N-1}w_z(f)$. By (5) and $A^*=CU^*$,
$$
 s^{N-1}w_s=A^*\Psi_q=C U^*\Psi_q=\gamma Cw_t \tag{6}
$$
for a common scalar $\gamma$, necessarily nonzero.

For a fixed permutation $f$ sum $C_{fg}$ over $g$ with prescribed last letter $b$. This sum is one constant for $b=f(N)$ and another for $b\ne f(N)$, by simultaneous relabelling and permutations of the first $N-1$ positions. Hence on functions of the last letter $C$ acts as $\alpha I+\beta\mathbf 1\mathbf 1^*$ with $\alpha>0$ by positive definiteness on contrasts. Comparing the values at $x$ and $y$ after subtracting the value at a **third** letter in (6) yields
$$
 -s=\frac{s-1}{s^{-1}-1}
 =\frac{t-1}{t^{-1}-1}=-t .
$$
So $t=s$. Equation (4) gives $C=cG=cC^2$, forcing $C=c^{-1}I$ by invertibility. This contradicts the nonzero off-diagonal entries of $G$. This finishes the full-permutation case.

## 4. Strictness for the supremum

The set of separable POVMs with these $L$ guesses is compact. Each effect is positive, bounded by $I$ and belongs to the closed cone over the compact trace-one separable set. The sum constraint is closed. Thus the continuous success probability has a maximum there. Both cases exclude equality to $c^2$, so this maximum is strictly smaller. Every finite-round protocol using only local operations and classical messages with no shared entanglement has separable effects: refined branches have product Kraus operators, and coarse-graining sums the corresponding product effects. Integrals and limits of such effects remain in the same closed cone. Consequently the strict bound survives an unrestricted supremum over round counts.

The extra word in §3 is only a test of a linear operator identity. Its prior probability is zero throughout. The proof uses a third letter for $k=N$ and nonzero overlap strictly below one. It asserts no strict gap at $s=0,1$ or for $k=1$. The [algebra checks](check.py) are supplementary.
## 5. Why the outside-word test matters

Here is a check on a possible shortcut in §3. For $N=k=3$ there actually exists an admissible $s$ at which **every row** of $C$ is a product when restricted to permutations. Indeed put $T(t)_{fg}=t^{D(f,g)}$ on the six permutations. The diagonal, transposition and three-cycle entries of $T(t)^2$ are respectively
$$
 d_0=1+3t^4+2t^6,\qquad a_2=2t^2+4t^5,\qquad a_3=2t^3+3t^4+t^6
$$
by summing over the six intermediate permutations. The polynomial $a_2^3-d_0a_3^2$ is positive at $1/3$ and negative at $2/5$, as can be checked by direct substitution. At an intermediate root choose $s=\sqrt{a_2/d_0}$. The matrix $T(t)$ is positive definite since it too is a signal Gram matrix. Hence $0<a_2<d_0$ by strict Cauchy–Schwarz on its distinct rows. We have $T(t)^2/d_0=G(s)$, and its positive square root is $T(t)/\sqrt{d_0}$. Each row then has a product extension of its overlaps, for instance using local normalized overlaps 1 on the matching letter and $t$ elsewhere. These local linear functionals exist since the letters form a basis. The obstruction is the requirement (1) on the effects of a single measurement. Testing only individual row factorizations would miss this case.
