# Eliminating the unknown decomposition range

Use the data of [the spectral test](proof.md). The argument has three parts. Local eigenvalues have to be flat. A discrete difference reduces the operator problem to one unknown boundary matrix. Longer boundaries can be shortened using the row spaces and a mixed transfer matrix. Every equality of local operators below is on the entire local space unless an input tensor is displayed.

## 1. Flattening and averaging

Let a term $c$ on $m$ cells have each rung as eigenvector on one ring of length at least $2m+2b$. A translated copy on a second block has exactly the same action on the generating vector, since each rung is invariant under cell translation. Choose the two separating arcs of length at least $b$. Each arc can realize any constant matrix by identity padding. Write $X=cA^{[m]}$. Equality of the actions says, for all local words $v,w$ and matrices $M,N$,
$$
 \operatorname{tr}(X_v M A_w N)=\operatorname{tr}(A_v M X_w N).
$$
Taking matrix units for $M,N$ gives $X\otimes A^{[m]}=A^{[m]}\otimes X$ as arrays of all physical and virtual entries. Thus $X=c_0(z) A^{[m]}$. The scalar is polynomial by contracting the identity row. It is constant because it belongs to the finite spectrum of $c$ at every $z$. This works even without Hermiticity. Hence all local summands act by constants, and the total energy must have zero spacing.

Subtract $\lambda I$ from $h$ and write the new density as $h_0$. We seek a sum of local annihilators. If a decomposition exists on sufficiently large rings at some fixed width, subtract the individual scalars, pad terms to one length $m+1\ge r$ and average over translations. More explicitly, shift each term back to a common origin, sum and divide by the ring length. This yields a density $d$ with $d A^{[m+1]}=0$. Its translated sum equals that of $h_0$. We may take the ring longer than twice the width and the exterior arcs required above.

A density with zero translated sum on such a ring is $B\otimes I-I\otimes B$ for a width-$m$ operator $B$. Indeed expand in a Hermitian product basis of identity and traceless matrices. For each word with both ends nonidentity, the coefficients of all its padded placements must sum to zero. The long external identity gap determines its core uniquely up to translation. Consecutive-placement differences span this kernel and the scalar coefficient is zero. The construction preserves Hermiticity for real expansion coefficients.

It follows that for some $m\ge\max(1,r-1)$
$$
 Y A^{[m+1-r]}=X_m A-A X_m,\qquad
 Y=h_0 A^{[r]},\qquad X_m=B A^{[m]}. \tag{B}
$$
Conversely a solution gives the density $h_0\otimes I^{\otimes(m+1-r)}-B\otimes I+I\otimes B$. It annihilates locally and the difference telescopes on every sufficiently long ring. Add back the scalar separately. Thus (B) is sufficient even for a uniform decomposition. Its equations are linear in the unknown operator and density. Right padding a solution with another cell is always possible.

## 2. Two tests for an array to be a local action

An array $X_j$ on $j$ cells is $B A^{[j]}$ for a physical operator precisely when every row is in $R_j$. Denote this by the row condition. With Hermiticity imposed we need in addition the vanishing of
$$
 \Delta_j(y,z)=\sum_{|w|=j}
   \left(\overline{A_w}(y)\otimes X_j^w(z)
       -\overline{X_j^w}(y)\otimes A_w(z)\right).
$$
Bars conjugate coefficients and $y,z$ are independent. Indeed view physical column vectors as indexed by the two virtual indices and a power of $z$. The row condition makes the prescription on these columns well-defined, respecting all linear dependencies. After reshuffling the four virtual indices, the polynomial identity says that this map is Hermitian in pairings on the span. Extend by the adjoint off-diagonal block and a zero complementary diagonal block. The row condition cannot simply be omitted.

For a right padding $X_{j+1}=X_j A$,
$$
 \Delta_{j+1}=\Delta_j T,\qquad T(y,z)=\sum_s\overline{A^s}(y)\otimes A^s(z).
$$
Over the field of rational functions the kernels of right multiplication on row vectors by successive powers of $T$ stabilize by exponent $D^2$. Use $q=D^2$, or the first stabilizing exponent found by ranks. In particular $q=0$ if $\det T$ is not identically zero.

## 3. Stripping a long solution

Write $a$ for the physical row giving $I$. In (B), if $m\ge r$, rearrange
$$
 A X_m=(X_m-Y A^{[m-r]}) A .
$$
Contract the first site with $a$. This gives $X_m=X_{m-1} A$ with polynomial coefficients. Substitute back and cancel the last $A$ by contracting with $a$ on the right. We obtain the same equation at width $m-1$, provisionally without the row or Gram conditions. Repeat to any $j\ge\max(1,r-1)$. The identity $X_m=X_j A^{[m-j]}$ implies $\deg X_j\le ej$ by appending the row giving $z^eG$ repeatedly and using invertibility of $G$. It also gives for every row $F$ of $X_j$, with $p=m-j$,
$$
 F\in R_{j+p},\qquad z^{ep} F G^p\in R_{j+p}. \tag{C}
$$
The first follows from identity padding, the second from the top row.

Let $j_0\ge1$ be a computable bound such that (C) implies $F\in R_j$ whenever $j\ge j_0$ and $\deg F\le ej$. The next section constructs it. Put
$$
 j=\max(j_0,r-1).
$$
If any solution of (B) exists, extend it if necessary to $m\ge j+q$. Strip to $j$. Its rows pass by (C), so all further right paddings pass the row test. Also $\Delta_j T^{m-j}=0$ forces $\Delta_j T^q=0$. The extension to $j+q$ therefore passes both tests. This proves the algorithm:

* For Hermitian local terms solve (B) just at $m=j+q$ with Hermitian $B$.
* Without that requirement solve at $m=j$ with arbitrary $B$.

Failure is a certificate that **every** uniformly bounded range fails, including width choices made after the interaction is known.

## 4. Computing the row threshold

The following elementary graded module construction is included for families beyond the [example](aklt.md). Use the graded vector space $P=\bigoplus_{j\ge0}\operatorname{Mat}_D(\mathbb C[z]_{\le ej})$. On it let $u,v$ each raise the grade by one, by sending $F$ respectively to $F$ and $z^e F G$. These operations commute. Over $\mathbb C[u,v]$ this is a finite **free** module. Use matrix units in grade zero, and $z^s$ times matrix units in grade one for $1\le s<e$. Indeed any exponent is uniquely $s+ek$ for $0\le s<e$, the power of $u$ then follows from the grade, and right multiplication by $G^k$ is invertible.

The submodule $R=\bigoplus R_j$ is generated from the identity at grade zero by closing under left multiplication by each physical letter, which commutes with the two right operations. Both right operations append allowed physical rows. Begin with the polynomial submodule spanned by the identity. Repeatedly add all left-letter multiples of the current finite generators until membership tests add nothing. The chain terminates by Noetherianity. The resulting module is exactly $R$ by generation of all words.

Use a homogeneous Gröbner basis of this submodule with a graded module monomial order. Concretely, division subtracts leading monomial multiples in the same free component. Adjoin reduced S-pairs of same-component leading terms until none remain. Each nonzero remainder increases the leading monomial module, so this terminates by the ascending chain condition on monomial modules. The usual division criterion follows by cancelling a largest repeated leading monomial of a representation with a same-component S-pair. These are standard polynomial module algorithms. All generators and reductions can be kept homogeneous in the stated shifted grading.

Let $M$ be the maximum individual exponent of $u$ or $v$ among the leading monomials (include zero). We may take $j_0=2M+2$. Indeed (C) means $u^p F,v^p F\in R$. If the normal remainder of $F$ is nonzero with leading monomial $u^a v^c$ in one component, this monomial is outside the leading submodule, but its products by $u^p$ and $v^p$ are inside. A generator dividing the first must have $u$ exponent strictly above $a$. A generator dividing the second must have $v$ exponent strictly above $c$. Thus $a,c<M$. Including the possible degree-one shift, the grade is strictly below $j_0$. This contradiction proves the desired implication. Direct row analysis can be much sharper.
