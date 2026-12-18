# Deterministic six-letter supports and an effective elimination procedure for the binary triangle

Denis Titov · Independent researcher · [Physics Commons PC-11107](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11107)

## 1. Scope of the partial result

**Partial result.** The explicit closed-form boundary characterization requested in PC-11107 remains open. Section 2 shows that six values per independent source suffice even when all response tables are deterministic. This leaves at most 15 continuous parameters per fixed table triple. Sections 3 and 4 give an effective but impractical quantifier-elimination construction. The determinant coefficients and sign-word filter in (1)–(9) specify how to generate a test. We have not extracted the boundary polynomials of the full seven-dimensional set.

There are three independent sources $\alpha,\beta,\gamma$ and binary outputs $A,B,C$. A party sees the two sources other than the corresponding Greek letter. A stochastic response can use private randomness. The input to the test is just $p=(p_{abc})\in\mathbb R^8$, in lexicographic order on the two signs.

**Algorithmic statement.** The following finite elimination procedure generates a membership test using integer polynomials in $p$. In schematic form it is
$$
\boxed{\displaystyle
 \bigvee_{T\in\{0,1\}^{108}}\ 
 \bigwedge_{\sigma\in\mathcal B_T}\
 \bigvee_{j\in J_\sigma} \big[f_{T,\sigma,j}(p)\ge 0\big].}                 \tag{1}
$$
Each inequality is an atom. To write it as a union of basic closed sets, index the union by $T$ and a choice $j(\sigma)\in J_\sigma$ for every $\sigma\in\mathcal B_T$. Intersect the chosen inequalities. Empty conjunctions are true. Exactly the triangle-local distributions pass, including boundary points. There is no permutation restriction.

The formulas use finite sums, products, coefficient extraction, determinants and signs of **integer indices** to specify the family. No real feasibility test is used to decide which polynomials to include. Section 3 alone gives a smaller sign test when strict signs are allowed. Section 4 is essential for (1). The formulas are large even in determinant form. They do not provide a practical enumeration of low-degree Bell inequalities.

## 2. The finite charts

**Deterministic six-letter lemma.** It suffices to use deterministic responses and at most six letters per source simultaneously.

Start with a finite stochastic model using the cardinality bound in the statement, proved in [Rosset, Gisin and Wolfe, Proposition 3](https://arxiv.org/abs/1709.00707). Each party can presample a deterministic response table from a finite private seed by taking the product law of its responses over the possible input pairs. Append each seed to one incident source, cyclically, and let the other receiver ignore it. This preserves source independence. Remove unused letters. Holding the other laws and all tables fixed, each conditional output distribution given $\alpha=i$ has the same marginal of $A$. The affine dimension is at most six. Ordinary affine dependence lets one keep at most seven letters. Repeat for the other two sources.

Here is the step from seven to six **with all tables still deterministic**. Minimize total support over these finite deterministic realizations with all three sizes at most seven. Suppose $\alpha$ has size seven. Its seven conditional columns must be affinely independent, since a dependence allows shifting the positive weights at fixed output until one vanishes. They therefore form an affine basis of the flat defined by normalization and the marginal of $A$.

Move the other two laws $v,w$ continuously while preserving
$$
 \Pr(A=+)=v^{\mathsf T}D w,\qquad D_{jk}=\mathbf 1_{\{A(j,k)=+\}} .
$$
There is such a path to the boundary of their present supports, unless one already has support one. Indeed, if either size is at least three, vary that law alone on a line of zero mass and zero change in this marginal. If both sizes are two, the level equation in the open unit square is $a+bs+ct+dst=0$. When $d=0$ use a line (or any line for a constant equation). Otherwise $(ds+c)(dt+b)=bc-ad$. A zero right hand side gives lines. For a nonzero one, follow the graph on its current side of the pole until the square boundary. A finite interior endpoint is impossible by continuity away from the pole, and the second coordinate is unbounded at the pole.

Along the path the conditional columns remain in the same affine flat. As long as they stay independent, their barycentric coordinates for the **fixed input** $p$ depend continuously on the path. Follow these weights until one first reaches zero, the columns lose independence, or the path ends. At rank loss take a limiting subsequence in the closed simplex and use an affine dependence to delete a letter if needed. At the path endpoint a letter of the other sources is deleted. These possibilities contradict minimality. Finally, if $\beta$ was already constant, $C$ is constant conditional on $\alpha$, and $A$ has a fixed marginal. Thus each column satisfies $\Pr(A=+,C=+)=\Pr(A=+)\Pr(C=+)$, an additional linear constraint for a nonconstant $A$ since the first factor is fixed. If $A$ is constant the affine dimension is at most three already. The case of constant $\gamma$ uses $B$. This excludes seven for each source. The proof does not assert six is minimal.

Pad with zero weights. For each of the $2^{108}$ triples $T=(A,B,C)$ of binary $6\times6$ tables, use $x=(u,v,w)\in\mathbb R^{18}$ in three six-component blocks. Define
$$
 Y_{abc}(x)=\sum_{i,j,k=1}^6
 1_{\{(A(j,k),B(k,i),C(i,j))=(a,b,c)\}}\,u_i^2v_j^2w_k^2,
 \qquad L(x)=\sum_{b\in\{u,v,w\}}(\|b\|^2-1)^2,                 \tag{2}
$$
where the sum runs once over each block. Set $F=F_p=L+\sum_{abc}(Y_{abc}-p_{abc})^2$. This is coercive, nonnegative and of degree at most 12 in $x$. The chart $K_T=Y(\{L=0\})$ is compact and lies in the probability simplex. It has 15 continuous input parameters. Exactly its points give minimum zero. All uses of auxiliary variables below are for coefficient definitions or proofs.

## 3. Generating the sign tests for a chart

Here is a common finite matrix formula. For $G(x)$ of degree at most $d$ in $n$ variables and a symbol $v_0$, take the monomials $x^e$, $0\le e_i<d$ in lexicographic order. Define $M_i=M_i(G,d,v_0)$ as follows. In column $e$ start with $x_i x^e$ and use
$$
   x_j^d\longmapsto -v_0^{-1}\partial_j G                    \tag{3}
$$
at the first eligible index in each monomial. For an explicit matrix power, on all monomials of degree at most $B=n(d-1)+1$ let $U$ perform this one substitution or fix an ineligible monomial. Use the rows indexed by the basis in column $x_i x^e$ of $U^B$. Every effective step drops total degree. These are the multiplication matrices in the quotient by $\partial_jG+v_0x_j^d$, whose leading monomials are relatively prime in graded lexicographic order. Directly, the only alternative reductions of a monomial at distinct indices $j,k$ can both proceed to the product of the two substituted expressions times the residual monomial. Induction on degree gives a unique remainder and the multiples of the relations reduce to zero. This works after every specialization with $v_0\ne0$.

Use $n=18$, $G=F$, $d=13$, $v_0=z^2$ and $N=13^{18}$. For $\ell=1,2$ form
$$
 H_{\ell,e f}=\operatorname{Tr}\!\left[
 M^{e+f}(zI-F(M))^\ell\right],\qquad
 D_\ell(z,\lambda)=\det(\lambda I-H_\ell).                    \tag{4}
$$
Use exactly the following list $P_i(p)$, indexed by $i=(\ell,k,r)$:
$$
 P_{\ell,k,r}=[\lambda^k z^r]D_\ell,\quad
 0\le k\le N,\quad -197906N\le r\le197906N.                   \tag{5}
$$
The Laurent range suffices. A multiplication matrix uses at most 217 substitutions on a path, costing at most 434 inverse powers of $z$. A trace entry involves at most $2\cdot18\cdot12+24=456$ matrix factors and at most two additional positive powers of $z$. All coefficients are integral polynomials in the eight inputs.

**Index filter.** Run through all words $\sigma\in\{-1,0,1\}^{|P|}$. For each $(\ell,k)$ take $b_{\ell k}$ to be the first nonzero letter in order of increasing $r$, or zero if there is none. Write $V$ for the number of sign changes after removing zeros, in order of decreasing $k$. Set
$$
 s_\ell=V((b_{\ell k})_k)-V(((-1)^k b_{\ell k})_k),\qquad
 \mathcal B_T=\{\sigma:s_1+s_2\le0\}.                         \tag{6}
$$
All words, including unrealizable ones, are filtered by this integer rule.

**Why the filter works.** Fix any real $p$. For sufficiently small real $z>0$ the coefficient signs in (4) are exactly the first nonzero signs in (5). Both matrices are real symmetric. Descartes' variations give the exact positive root count for a real-rooted polynomial because after removal of the zero roots the two variations for $\lambda$ and $-\lambda$ add to at most the degree (check adjacent nonzero powers), while Descartes bounds the two counts from above. Thus $s_\ell$ is the signature.

For clarity, the trace-form rule here counts **distinct** real common zeros, even for a nonreduced algebra. Over $\mathbb C$ the commuting multiplication matrices decompose into simultaneous generalized eigenspaces. Their tuples of eigenvalues are solutions of the relations, and evaluation at each solution is a joint left eigenvector. On each summand, triangularization makes the trace of multiplication by $g$ equal to the dimension times $g$ at the tuple. Consequently the trace form is a sum of weighted evaluation forms. Evaluation onto the distinct points is surjective by polynomial interpolation, with conjugate values paired over $\mathbb R$. A real point contributes the sign of its weight, a nonreal pair contributes either a zero form or one of each sign, and the evaluation kernel contributes only zeros. Taking weights $z-F$ and $(z-F)^2$ shows $s_1+s_2$ is twice the number of distinct real critical solutions with $F<z$.

If $p\in K_T$, minimize $F+z^2\sum_i x_i^{14}/14$ on real space. Comparison with one zero of $F$ gives $F=O(z^2)<z$ at the minimizer for all sufficiently small positive $z$. It satisfies precisely the relations used above. If $p\notin K_T$, the attained minimum of $F$ is strictly positive, excluding such solutions. Thus $p\in K_T$ exactly when the actual sign word is outside $\mathcal B_T$. The variable $z$ has disappeared from the sign test.

## 4. Converting the algorithmic test to weak inequalities

It would be unsafe to weaken the strict signs of all passing words. Even an unrealized sign word such as $(+,+)$ for $(r,-r)$ has a nonempty weak relaxation. Here the closed conversion is done separately **on each compact chart**. It also handles sign patterns that are never realized.

Fix $\sigma\in\mathcal B_T$. Put $I=\{i:\sigma_i\ne0\}$, $g_i=\sigma_iP_i$ for $i\in I$, and
$$
 R=\prod_{i\in I} g_i,\qquad Z=\sum_{i\notin I} P_i^2,\qquad
 K=1+\|R\|_1 .                                                \tag{7}
$$
The coefficient norm is the sum of absolute values of integer coefficients in the indicated indeterminates. Empty products are one. For $p\in K_T$, $|R(p)|<K$ since the coordinates are in $[0,1]$.

Add one real slack variable $s$, put $X=(x,s)$, and take $n=19$ in (3). Use indeterminates $t,v_0,\lambda$, independent of $p$. In the following formulas $P_i$ are evaluated on the fixed table map $Y(x)$. Construct
$$
 \begin{aligned}
 G_t(X)&=L(x)+Z(Y(x))+(R(Y(x))-t-s^2)^2,\\
 d&=2\deg_X G_t+1,\qquad M_i'=M_i(G_t,d,v_0),\\
 C(t,v_0,\lambda)&=\det(\lambda I-G_t(M')),\\
 H&=2+\|C\|_1,\qquad D=\max(2,\deg_t C).
 \end{aligned}                                               \tag{8}
$$
Here $\deg_X$ is total degree in $X$ with polynomial coefficients in $t$. Use Laurent coefficients in $v_0$ for the norm. These are explicit **integer constants** for each $T,\sigma$. No data-dependent degree choice is involved. If desired, every degree in (8) may be replaced by an upper bound, keeping $d$ odd and strictly greater than $\deg_X G_t$. The determinant in (8) has order $d^{19}$. The polynomials generated for (1) have indices $J_\sigma=I\cup\{*\}$ and are
$$
 \boxed{ f_{T,\sigma,i}=-g_i\quad(i\in I),\qquad
 f_{T,\sigma,*}=2H(4HK)^D Z-R^D. }                           \tag{9}
$$
Thus the generated test uses only weak polynomial inequalities in the probabilities.

### Separation estimate

Suppose $p=Y(x_0)$ with $L(x_0)=0$ and $g_i(p)>0$ for all $i\in I$. Take $t=R(p)/(4HK)$, so $0<t\le 1/(4H)$. Minimize $G_t$ on the nonempty closed region
$$
 \Omega=\{X:g_i(Y(x))\ge0\ \text{for all }i\in I\}.
$$
An attained minimum $\mu$ exists by coercivity. Indeed $L$ bounds $x$ on every sublevel set, then the last square bounds $s$. The minimum is positive. A zero would have $L=0$, all the equality conditions $Z=0$ and $R=t+s^2>0$, putting a point of this chart in the rejected pattern in contradiction with §3. On the boundary of $\Omega$ at least one $g_i(Y)$ vanishes and $G_t\ge (t+s^2)^2\ge t^2$. If $I$ is empty there is no boundary.

We claim $\mu\ge t^D/(2H)$. This holds if $\mu\ge t^2$. Otherwise for every sufficiently small $v_0>0$ a minimizer of
$$
 G_t+\frac{v_0}{d+1}\sum_i X_i^{d+1}
$$
on $\Omega$ is interior, by comparison with any minimizer of $G_t$. Its **unperturbed** value $\lambda_{v_0}$ tends to $\mu$ by this same comparison and nonnegativity of the perturbation. Its gradient equations are (3). Evaluation at that point shows $C(t,v_0,\lambda_{v_0})=0$.

Take the coefficient $C_0(t,\lambda)$ of the lowest power of $v_0$ in the Laurent polynomial $C$ before specializing $t$. It is nonzero since $C$ is monic in $\lambda$. Dividing by that power and taking the limit gives $C_0(t,\mu)=0$. Write $C_0=\sum_j c_j(t)\lambda^j$, with $j_0$ the least index of a nonzero polynomial. Its first nonzero coefficient in $t$ is an integer of absolute value at least one. For $0<t\le1/(4H)$ the sum of higher terms, after factoring out the initial power, is bounded by $Ht\le1/4$. In particular
$$
 |c_{j_0}(t)|\ge t^D/2.
$$
This avoids any specialization assumption. Since $0<\mu<t^2<1$, division of the root equation by $\mu^{j_0}$ bounds the left side by $H\mu$, proving the claim.

Now choose $s_0=\sqrt{R(p)-t}$. The slack is real and $G_t(x_0,s_0)=Z(p)$. Hence $Z(p)\ge t^D/(2H)$, exactly the last inequality in (9). The slack permits the use of the small scale selected **after** computing $H$, without changing that constant.

### Both directions and size

A point in $K_T$ passes every clause for $T$, by either a nonpositive $g_i$ or the estimate just proved. Conversely, for a point outside $K_T$, use its actual word $\sigma$. It belongs to $\mathcal B_T$ by §3, and all $g_i$ are positive with $Z=0$. Thus all alternatives (9) in this clause fail. This includes the empty-product convention. Taking the union over tables proves the algorithmic statement. Substitution of the inverse binary moment transform and clearing positive denominators yields the correlator version.

The cost is substantial. Even the first determinant has order $13^{18}=112455406951957393129$. There are at most $2^{108}$ table charts before symmetries and the weak-sign conversion is larger still. For the first determinant the independent coordinate sign flips preserve $F$ and the critical ideal. A trace entry between different exponent parities vanishes by changing the sign of one coordinate. One may multiply the characteristic polynomials of the parity blocks, each of order at most $7^{18}$. None of these sizes is claimed efficient. In addition, the sign-word loop has $3^{|P|}$ candidate words per table and (8) uses a determinant of order $d^{19}$ for a discarded word. The procedure is impractical. An explicit description of the actual boundary remains open. The accompanying calculations exercise smaller instances and degenerate cases.

## 5. An exact small support move

For a check on the distinction between moving the laws and pruning a fixed convex hull, use binary bits $j,k$ for $\beta,\gamma$, with success probabilities $b,c$. Let $A=jk$ in bit notation. Give $\alpha$ seven equiprobable letters labeled by the masks $0,1,2,4,8,5,10$. For each mask let $B$ be bit $k$ and $C$ bit $2+j$ of the mask, numbered from bit zero at the least significant end.

At $b=c=1/2$ the seven conditional columns have rank seven. The output in order $000,001,\ldots,111$ is
$$
 (10,5,5,1,4,1,1,1)/28.
$$
Move to $b=(9+\sqrt{17})/16$, $c=1/(4b)$, and give the seven masks weights $(2,0,1,0,1,2,1)/7$. Substitution using $8b^2-9b+2=0$ gives the same eight probabilities with five letters. The code verifies this identity exactly. Deleting a column with the original two laws fixed would fail by the rank calculation.
