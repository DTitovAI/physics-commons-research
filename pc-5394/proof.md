# Three-dimensional faces containing the parity ray of the three-variable Shannon cone

Denis Titov · Independent researcher · assisted by OpenAI Codex

[PC-5394](https://openrsi.foundation/openrsi-physics/commons/p/PC-005394/) · Partial result for the three-dimensional faces containing the parity ray in §§6–8. A general explicit characterization of the entropic boundary remains open. All entropies and logarithms below are in bits, except $\ln$.

[Scope comparison suggested in review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10630#issuecomment-8134302634)

The main results are the face tests in §§6–8. For instance, on the face in §7, (9) bounds the number of integer size pairs for a given input, and (11) gives the exact threshold when the parity coefficient is between zero and one bit. A finite list of size pairs can still require exact real comparisons. In §8 the list of rectangles can be infinite.

## 1. Status of the general reformulation

To see the limitation of §§3–5, use the reviewer's comparison $D_N(h)=\min_{p\ \mathrm{on}\ [N]^3}\max_J |H_J(p)-h_J|$. Continuity on the compact simplex makes the minimum attainable. Padding alphabets gives the exact equivalence between finite entropicity and $D_N(h)=0$ for some $N$. Simplex grids with the continuity bound in §7 approximate each minimum with vanishing known error. Differences of successive grid minima therefore give a series representation as well. A countable union with exact comparisons alone need not identify which finite support or which equality to test. The analytic presentation here is a reformulation. We make no general completeness claim for it.

Given the seven entries of $h$, the tests below use only those entries, integer indices and specified real functions. In the general test a term of the union has the form

$$
  k\in I,\qquad D_J\in Q,\qquad
  t\ \ge\ \max_i \bigl(f_i(k,D_J)-D_i\bigr).                 \tag{1}
$$

Here $t$ is one of the six nonnegative coefficients defined below and $D_i$ are differences from it. The $f_i$ are analytic on the box, with geometrically converging formulas. A second kind of term uses $k=c=c'$ for two specified computable constants in place of the interval and omits $k$ as a function argument. The boxes have rational endpoints. On the boundary at most **five** real arguments occur in any function. Section 4 gives a uniform rule to print the terms using finite strings and rational certificates, independently of $h$. There are no free real parameters, unspecified extrema or distribution-feasibility predicates in (1).

In particular, selecting a term gives **all** heights above and including its threshold. No closure of this union is taken. This is an explicit set description with exact real comparisons. It gives neither a finite decision procedure on arbitrary real input nor an a priori size bound for all the indices. Sections 6–8 give simpler tests for every type of three-dimensional face containing the parity ray, including one with a finite list of scalar comparisons. These sections can be read without the general construction.

### Coordinates and first tests

Set $h_\emptyset=0$. For distinct $i,j,l$ in $\{1,2,3\}$ put

$$
 s_i=h_{123}-h_{jl},\quad p_{ij}=h_i+h_j-h_{ij},\quad
 k=h_{12}+h_{13}+h_{23}-h_1-h_2-h_3-h_{123}.
$$

Thus $s_i=H(i\mid jl)$, $p_{ij}=I(i;j)$ and $p_{ij}+k=I(i;j\mid l)$ on entropy vectors. The boundary inputs are exactly those satisfying all nine inequalities $s_i,p_{ij},p_{ij}+k\ge0$ with some equality. Write $r_J(K)=1_{J\cap K\ne\emptyset}$ and $u(K)=\min(2,|K|)$. By substitution,

$$
 h=k u+\sum_i s_i r_i + \sum_{i<j}p_{ij}r_{ij},
 \qquad u=r_{12}+r_{13}+r_{23}-r_{123}.                    \tag{2}
$$

Any nonnegative real multiple of $r_J$ can be added by appending the same independent finite variable to the coordinates in $J$. An alphabet large enough and interpolation between a point mass and the uniform law give any required entropy. Independent products add all seven entries.

* For $k\le0$, use coefficients $s_i,p_{ij}+k,-k$ on $r_i,r_{ij},r_{123}$ respectively. Accept.
* For $k=\log n$, $n$ a positive integer, use two independent uniform residues and their sum modulo $n$, then apply (2). Accept.
* If $k>0$ and all three $p_{ij}>0$, accept. With probability $q$ run the uniform construction of size $n$ and otherwise use a constant, including the branch flag in each variable. This gives $s_i=0$, $p_{ij}=h_2(q)$ and parity coefficient $q\log n-h_2(q)$, where $h_2$ is binary entropy. For large $n$ there is a root of $q\log n-h_2(q)=k$ between $0$ and $(k+1)/\log n$. The flag cost then fits all three budgets.
* If $k>0$ and all $s_i,p_{ij}$ are zero, accept exactly for the integer-log case above. In fact, the same test suffices when only $s_1$ is allowed to be positive, up to relabeling. The variables are pairwise independent and, for each supported value of $X_1$, the last two are functions of one another by a bijection preserving probabilities. Independence of $X_2,X_3$ puts every pair in some such bijection. Thus every mass on either side is the same and $H(X_2)=k=\log n$.

For every remaining input use (1). Section 2 also describes which $k$ occur at all. The shortcuts do not alter the general test.

## 2. The direction in which to take thresholds

For $k>0$ let $F$ be the set of strictly positive entries among $(s_1,s_2,s_3,p_{12},p_{13},p_{23})$, in that order. Put $m=|F|$. On the boundary $m\le5$ since all three conditional mutual informations are positive. For $m>0$, write the entries in $F$ as $B_1,\ldots,B_m$, and set

$$
 t=B_1,\qquad D_i=B_i-t,\quad D_1=0 .
$$

Use the corresponding capital letters $K,B_i$ also as functions of a table. Call a finite table allowed if every coefficient outside $F$ among the six is zero. Its entries in $F$ may be zero too. A table with $K=k$ yields precisely the following sufficient test, by adding independent increments along the rays in $F$,

$$
              t\ \ge\ \max_i(B_i-D_i).                        \tag{3}
$$

The union of these tests is necessary since a realizing table gives equality. The problem is to eliminate the table, including at equality. The main theorem below does this.

Here is the domain in $k$ for which some height exists, for **every** finite offset vector $(D_2,\ldots,D_m)$. Once a table exists, take the height sufficiently large.

1. If some pair coefficient is allowed, every $k>0$ occurs. For $p_{12}$ let $X_1$ be uniform on residues modulo $n$, $X_3$ independent of entropy $k\le\log n$ on the same group, and $X_2=X_1+X_3$. The only extra coefficient is $p_{12}=\log n-k$.
2. If only singletons are allowed and all three are available, again every $k>0$ occurs. Take $X_1,X_2$ independent uniform and $X_3=X_1+X_2+Z$ modulo $n$, with independent $Z$ of entropy $\log n-k$. All pairs are independent and each $s_i=\log n-k$.
3. With exactly two singletons and no pair, the possible $k$ are exactly the positive entropies of finite rational probability vectors (Section 6). With at most one singleton and no pair they are exactly the logarithms of integers, meaning $\log n$ for $n\ge2$.

Thus the infimum height, when finite, is a nonincreasing 1-Lipschitz function of the offsets in the sup norm. Indeed all functions in (3) for a fixed $k$ have both properties, and the same family of tables applies at every offset. If a threshold at the infimum is missing from the union, the infimum itself must be excluded.

## 3. The threshold theorem

**Theorem.** For each $F$ with $1\le m\le5$, the following list, generated as in Section 4, characterizes all boundary inputs with this pattern and $k>0$. Accept if and only if at least one term passes.

* **Interval term.** For $J\subseteq\{2,\ldots,m\}$ take $y=(k,D_J)$ in an open rational box $Q'$ and test $t\ge\max_i(f_i(y)-D_i)$.
* **Constant term.** Take $y=D_J$ in an open rational box $Q'$, require $k=c=c'$, and test the same inequality. The box in zero variables contains the empty tuple.

All quantities printed for a term are obtained from its finite index. The exact constant tests may be undecidable by rounded computation. No decision about their truth is used in generating the list.

The reason differences suffice is that, for a single finite support, one can move to a lowest common height at the prescribed differences. At a singular minimum the parametrization has to be changed before discarding the height coordinate. Section 5 proves that these changes can always be made using the elementary expressions in the generator.

## 4. How to generate (1)

This section specifies the list without using any target vector. Enumerate finite strings by length, including rational data, polynomials and certificates. Ignore strings failing the indicated finite checks. A zero-dimensional matrix or box uses the empty convention.

### 4.1. Support and expressions

Take a finite nonempty set of distinct triples of positive integers. Use $n$ atom probabilities $x$ as coordinates on the open simplex of this support of size $n+1$, the last atom having mass $1-\sum x_i$. For every marginal use only the labels present. Its nonzero masses $L$ are affine sums of atoms. Compute entropies as sums of $-L\log L$. All functions $K,B_i$ and $E_i=B_i-B_1$ below are given by (2) on this simplex.

For a forbidden singleton require that no two triples agree on the other two labels and differ on that singleton. For a forbidden pair require independence, expressed by the list $P$ of all polynomial equations
$\Pr(a,b)-\Pr(a)\Pr(b)=0$ for their marginal labels, including absent joint cells. These conditions are equivalent to the prescribed zeros by the equality cases of conditional entropy and mutual information.

Use the ring of rational polynomials in $x$, $1/\ln 2$, and $L^{-1},\log L$ for each positive mass just described, including full atoms. This ring of analytic expressions is closed under partial differentiation. For instance $\partial\log L=(\partial L)L^{-1}/\ln 2$. Expressions have finite descriptions even if two expressions happen to evaluate to the same function.

### 4.2. A box and an inverse series

Choose a list $g$ of $a$ expressions from the ring. Its first $b$ entries, $0\le b\le a$, must be rational polynomials in $x$ alone. Choose the ordered list $W$ to consist of $K$ followed by selected $E_j$ for an interval term, or just selected $E_j$ for a constant term. Write $r=|W|$, $d=a+r\le n$. Choose $d$ of the coordinates as $z$, freezing the rest at arbitrary rational values $w$. Write

$$
  V(z)=(g,W)(z,w), \qquad b(y)=(0_a,y).
$$

Here $b(y)$ denotes the right hand side, distinct from the integer $b$. Choose a closed rational cube $C$ of radius $R>0$ in the sup norm, with center $z_0$, an invertible rational $d\times d$ matrix $A$, and a bounded nonempty open rational box $Q'$ of dimension $r$. Include only choices with the following certificates.

1. The entire cube with $w$ fixed lies in the open simplex. On that cube the first $b$ equations $g_i=0$ imply all of $P$. This is a rational polynomial implication, decided by real closed field quantifier elimination. In particular, no logarithms enter this check.
2. Rational interval bounds certify, using the induced maximum row-sum norm,
   $$
     \sup_C\|I-A\,DV\|_\infty<1/2,\qquad
     \sup_{\overline{Q'}}\|A(V(z_0)-b(y))\|_\infty<R/4.         \tag{4}
   $$
   Allow finite rational subdivisions and any finite working precision. Use rational arithmetic on intervals and bound $\ln x$ at positive rational endpoints by truncating $2\sum_{j\ge0}v^{2j+1}/(2j+1)$ with $v=(x-1)/(x+1)$. After $j=N-1$ the absolute tail is at most $2|v|^{2N+1}/((2N+1)(1-v^2))$. Division uses intervals excluding zero. Such bounds eventually certify strict inequalities on compact boxes where all denominators are bounded away from zero, by continuity and subdivision.

The functions printed for (1) are the following series, given by one recurrence for their terms. Let
$$
 z_{l+1}=z_l-A(V(z_l)-b(y)),\quad
 \mathcal S_{U}(y)=U(z_0,w)+\sum_{l=0}^\infty
       \big[U(z_{l+1},w)-U(z_l,w)\big],\qquad f_i=\mathcal S_{B_i}.       \tag{5}
$$

The iteration takes $C$ into its interior by (4), with contraction factor at most $1/2$. The unique limit $z(y)$ solves $V(z)=b(y)$ and lies within $R/2$ of the center. After evaluation through $z_l$ the tail of (5) is bounded by $M_U R 2^{-l}$ for any certified upper bound $M_U$ on the sum of absolute $z$-partials of $U$ on $C$. These bounds follow from the same interval operations. The series converges absolutely. Invertibility of $DV$ and the analytic inverse function theorem show that each sum is analytic locally at every point of the box, including its closure. The index contains the instructions for computing the functions, with no equation left to solve for an unknown parameter.

### 4.3. Constant terms

Here $K$ is absent from $W$. We give a finite recipe for two constants. It ensures that a term can pass only if $\mathcal S_{K}$ is identically equal to the input $k$ on its box. In particular, no oracle for identities of logarithmic expressions is needed in the list generator.

Adjoin $(\det DV)^{-1}$ to the expression ring in the unfrozen variables (after fixing $w$). Work **formally** in the polynomial ring over the rationals in the finitely many symbols, with no relations required among them. Partial derivations on the symbols are given by the chain rule, including $\partial(D^{-1})=-D^{-2}\partial D$ for $D=\det DV$. Define derivations
$$
 T_j=\sum_{\ell=1}^d ((DV)^{-1})_{\ell,a+j}\,\partial_{z_\ell},
 \qquad 1\le j\le r,
$$
using the adjugate formula. After evaluation on $z(y)$ these implement differentiation with respect to $y_j$. The formal derivations need not commute.

Form the finite lists of all words of lengths $1$ through $N$ in the $T_j$ applied to $K$. Stop when every word of length $N+1$ belongs to the ideal generated by this list. This halts by the Hilbert basis theorem applied to the ascending ideals. Each membership can be checked by polynomial ideal algorithms, or one can enumerate $N$ and rational polynomial representations of all required memberships together. The ideal is then stable under all the $T_j$ by the product rule, so contains every longer word. Write $\mathcal W$ for the final list, empty if $r=0$. At the rational center $y_*$ of $Q'$ set

$$
 c=\mathcal S_{K}(y_*),\qquad
 c'=c+\sum_{U\in\mathcal W}\mathcal S_{U}(y_*)^2.                \tag{6}
$$

All sums used for (6) have the bounds in (5), since the determinant never vanishes on $C$. If $c=c'$, every positive-order derivative of $\mathcal S_{K}$ vanishes at $y_*$. Analyticity and connectedness imply constancy. Conversely constancy implies $c=c'$. This finite construction of constants is independent of the target.

**Soundness.** At any passing term the table at the limit in (5) is allowed and has $K=k$, by inversion or (6). The inequality in (1) supplies exactly the nonnegative increments in (3). In particular no rank check, optimization claim or genericity assumption on a printed term is needed for soundness.

## 5. Why the list covers every attainable height

We prove completeness including singular minima. Only local analytic facts are needed. All choices made using an unknown realizing point in this section serve to prove coverage by the already specified list.

**Local reduction.** Let $x^*$ be a point of the open simplex satisfying $P$. There is a list $g$ as in Section 4 vanishing at $x^*$ with independent differentials there, whose common zero manifold $M$ near $x^*$ has these properties.

* The polynomial prefix of $g$ alone implies $P$ locally.
* Each of $K$, $F_0=(K,E_2,\ldots,E_m)$ and $F_1=(F_0,B_1)$ has constant rank on $M$ near $x^*$.

To prove this start with no equations. Given the current independent list, take a nonzero pivot minor of its derivative at $x^*$. There are analytic tangent vector fields along its zero manifold, spanning the tangent spaces nearby and with coefficients in the expression ring. For each free coordinate take the derivative in that coordinate times the pivot determinant, adding pivot components by the adjugate to annihilate every differential of the list. With polynomial equations these fields have polynomial coefficients.

If an analytic expression $U$ vanishes at $x^*$ but is not the zero germ on the current manifold, some word in the tangent fields applied to $U$ is nonzero there. Indeed in the free local coordinates these fields are coordinate derivatives times the nonvanishing pivot determinant. Take the first nonzero order of the Taylor expansion in those coordinates. A word of that length has nonzero value, since terms involving lower derivatives vanish. The word with the last differentiation omitted gives a new equation vanishing at $x^*$ with nonzero tangential differential. Adjoin this equation. This includes the case where $U$ itself has nonzero tangential differential.

First do this with any member of $P$ not yet zero as a germ. This stage stays polynomial. When it ends the polynomial implications hold on a neighborhood, since $P$ is finite. For the remaining stage consider all three maps listed above after **every** extension. If a map $U_0$ has rank $q$ on the current manifold at $x^*$ but fails to have locally constant rank there, some minor of order $a+q+1$ of the stacked derivative of $(g,U_0)$ vanishes at $x^*$ and is a nonzero germ on the manifold. Here $a$ is the current number of equations. This follows because the stacked rank is $a$ plus the restricted rank, and a nonzero minor persists nearby. Apply the same step to that minor. All such expressions remain in the ring. Each extension decreases the dimension by one. At dimension zero the required properties hold automatically. This proves the reduction.

**A minimum on one alphabet.** Suppose $h$ is entropic. Use the closed probability simplex on one realizing support and impose $K=k$, all $E_i=D_i$, and the zero coefficients outside $F$. These are closed conditions by continuity at mass zero. Minimize $B_1$ on this nonempty compact set. Retain only positive atoms at a minimizer $x^*$. Its smaller support still meets the support rule, and its open simplex permits the preceding reduction. Write $t_0=B_1(x^*)\le t$.

On the resulting manifold the fiber of $F_0$ is locally smooth by constant rank. The differential of $B_1$ annihilates its tangent space at $x^*$ because $x^*$ minimizes $B_1$ there. Consequently the restricted ranks of $F_1$ and $F_0$ agree at $x^*$ and throughout a neighborhood. Let this rank be $r$. Choose $r$ independent rows $W$ from $F_0$ on $M$, including $K$ if its restricted differential is nonzero. If that differential is zero, $K$ is locally constant on $M$ by the separate rank condition for $K$.

The map $W$ is a submersion there. In its local product coordinates every other component of $F_1$ has zero derivative in all fiber directions, by rank equality. Shrink to a product neighborhood with connected fiber slices. Now $F_1$ depends only on $W$ on this neighborhood of $M$. In particular it takes exactly the value $(k,D_2,\ldots,D_m,t_0)$ whenever $W=W(x^*)$ there.

**Rational freezing and certification.** Choose $d=a+r$ pivot columns of the derivative of $(g,W)$ at $x^*$. The implicit function theorem solves for these coordinates as a function of the remaining coordinates and the values of $W$, with $g=0$. Freeze the remaining coordinates at rational $w$ sufficiently close to their original values. At $y=W(x^*)$ the solution stays in the neighborhood just obtained and thus preserves **all** of $F_1$, even if $t_0$ is an isolated attainable height on that support.

Choose a rational approximate inverse $A$ sufficiently close to the inverse derivative at this solution. Take a small cube around the solution within the neighborhood, moving the center to a rational point as close as necessary relative to the radius. Continuity first gives the strict derivative bound in (4), then proximity of the center gives the residual bound there at $y$. Choose a rational box containing $y$ small enough to keep this bound on its closure. The polynomial implication holds throughout the cube for the prefix equations by local reduction. The finite checks in Section 4 therefore succeed. In the case of constant $K$ shrink so that the inverse image stays where $K=k$. Both constants in (6) equal $k$. This reasoning also covers the empty pivot set by taking just a nearby rational point in the product neighborhood.

At the specified argument the printed $f_i$ equal $t_0+D_i$. Hence (1) passes. The use of compactness here was confined to the support of a single realizing table. In particular, a sequence escaping to ever larger alphabets supplies no spurious endpoint. This completes the proof of the general theorem.

## 6. Short tests on two three-dimensional faces

With the parity coefficient positive and two more coefficients allowed, permutation of the variables leaves four types. We give direct tests for the closed faces, allowing the two coefficients to vanish. In the rest of the proof take $k>0$.

### 6.1. Two private coefficients, $k u+s_1r_1+s_2r_2$

Generate corners by the following purely rational operations.

* List finite rectangles colored by positive integers, using each listed color at least once. Write $M_c$ for the zero-one matrix of color $c$.
* On the row simplex form the polytope of $v$ for which each $v^\top M_c$ is constant across columns. On the column simplex form the polytope of $w$ for which each $M_c w$ is constant across rows. Skip empty polytopes. List their vertices by solving full-rank rational linear systems.
* For each pair of vertices write $a_c=v^\top M_c w$. Print the corner
  $$
       \big(H(a),\,H(v)-H(a),\,H(w)-H(a)\big).                \tag{7}
  $$

Accept exactly if the first coordinate of some corner equals $k$ and the last two are at most $s_1,s_2$, respectively. Every number printed is a rational linear combination of logarithms of positive integers. For example, if $a_i=n_i/N$ then $N H(a)=N\log N-\sum_{n_i>0}n_i\log n_i$.

**Proof.** Pairwise independence and $H(3\mid12)=0$ give a coloring of the product of the first two supports by the third label. Pairwise independence requires the displayed row and column conditions. For **any** row and column solutions, the scalar $v^\top M_c w$ equals the common value from each side, so $a$ is fixed for the whole product of polytopes. This is the two-source rationality phenomenon of Kopp and Wiltshire-Gordon [5]. Minimize the two input entropies separately at vertices, possible by concavity. The input entropies were $k+s_1,k+s_2$. Conversely draw the two vertex laws independently and read the color. Even when some rows or columns have zero mass the conditions imply pairwise independence. Each private coefficient is the corresponding input entropy minus the color entropy. Fill both deficits independently as in (2).

Every rational probability vector $a$ occurs as a color law using two uniform residues modulo a common denominator and grouping their sum into color classes of the prescribed sizes. For instance $(1/2,1/4,1/4)$ gives $k=3/2$ and $s_1=s_2=1/2$. In contrast $k=\log\pi$ is impossible for any such budgets, since (7) requires some positive integral power of $2^k$ to be rational.

### 6.2. An incident pair, $k u+s_1r_1+p_{12}r_{12}$

Accept exactly if
$$
                       k+p_{12}\ge\log\lceil 2^k\rceil.          \tag{8}
$$
This follows already from the support bound attributed to Ho, Chan and Grant in [2, Theorem 4] and the two-dimensional construction. Here $X_3$ has entropy $k$ and is a function of $(X_1,X_2)$ independent of each input separately. If its alphabet has size $n$, fix a label of $X_2$. In the $X_1$ alphabet the sets which give each of the $n$ colors with that label are disjoint. Each has marginal mass at least the probability of that label of $X_2$, by conditioning on the color and using both independences. So each label has mass at most $1/n$, giving $k+p_{12}=H(X_2)\ge\log n$. Conversely use the cyclic construction of Section 2 with $n=\lceil 2^k\rceil$ and add the remaining coefficients.

## 7. An opposite pair, $k u+s_1r_1+p_{23}r_{23}$

Here **only finitely many integer pairs need be tested for a given input**. Define $L=k+s_1$ and $B=k+p_{23}$. First accept if $[k,B]$ contains the logarithm of a positive integer. Otherwise list the pairs of positive integers $m,n$ with
$$
 m<2^k,\qquad 2^B<n,\qquad
 \log n \ \le\ B\,\frac{L-\log m}{k-\log m}.                 \tag{9}
$$
For each pair let $p$ be the unique solution in $(0,n/(m+n))$ of
$$
       h_2(p)+(1-p)\log m+p\log n=B.                         \tag{10}
$$
It is the inverse of a strictly increasing function on this interval and can also be defined by ordinary bisection. For integers $j\ge0$ list all arrays of $mn$ nonnegative integers of sum $2^j$, divide each by $2^j$, and keep the arrays of entropy at most $L$. Let $A_j$ be the largest value of
$$
                 (1-p)H(\text{row sums})+pH(\text{column sums})
$$
on this finite list. Define $A=A_0+\sum_{j\ge0}(A_{j+1}-A_j)$, with the explicit error estimate below. Accept exactly if **some** listed pair gives $A\ge k$. In particular for $0<k<1$ only $m=1$ is possible and the entire series may be replaced by $p\min(L,\log n)$.

**Proof of necessity.** Write $X,Y,Z$ for the three variables. $X$ is independent of each of $Y,Z$ and $H(X)=L$. Given any supported $X=x$, $Y$ and $Z$ determine one another, so their laws agree up to a relabeling, as in [2, Theorem 6]. Fix one matching. Every other matching is a permutation within each class of labels of equal mass. Write $n_j$ for a class size, $w_j$ for its probability and $q_j$ for the mean, over its labels $y$, of the entropy of the image of $y$ under the random permutation. Then
$$
 B=H(Y)=H(w)+\sum_jw_j\log n_j,\quad
 k=H(Z\mid Y)=\sum_jw_jq_j,\quad q_j\le\min(L,\log n_j).
$$
Keep the permutations and law of $X$ fixed. Over weights with sum one and the same average $k$, the concave expression for $B$ can only decrease in passing to a minimizing vertex. The vertex uses at most two classes by the two linear constraints. Classes can continue to be labeled separately if their new per-label masses coincide.

A single class would put $\log n_j$ in $[k,B]$. Failing that test, two classes have $q_{\rm lo}<k<q_{\rm hi}$. The high class has size $n>2^B$. The low one has size $m<2^k$, since the average log size is at most $B$ and the interval contains no integer logarithm. With $v$ the high weight,
$$
 \frac{k-\log m}{L-\log m}\le v,\qquad v\log n\le B.
$$
This proves (9). The left side of (10) increases up to $n/(m+n)$ and then decreases to $\log n>B$. Hence the permitted $v$ satisfy $v\le p$.

Choose in each class a label maximizing its image entropy. Their two images $U,V$ are jointly functions of $X$, of entropy at most $L$ together. Their weighted marginal entropy at $v$ is at least $k$. Replacing $v$ by $p$ only increases this expression since $H(U)\le\log m<k<H(V)$. The series gives the exact maximum over such joint laws by the grid argument below.

**Proof of sufficiency.** If $[k,B]$ contains $\log n$, take $Y$ uniform on the cyclic group of size $n$, independently shift by a variable $X$ of entropy $k$, and set $Z=Y+X$. The remaining coefficients can be filled independently. Otherwise take a maximizing joint law of $U,V$ on $m$ by $n$, which exists by compactness. If the weighted marginal entropy exceeds $k$, interpolate the joint law to a point mass in a most probable cell. Joint entropy cannot increase along that path, since the new vector majorizes the old one. The weighted expression is continuous and ends at zero, so stop at equality.

Use $X=(U,V)$. Independently choose $Y$ uniform within one of two disjoint cyclic groups of sizes $m,n$ with class probabilities $1-p,p$. Define $Z$ by shifting within that class by $U$ or $V$ respectively. It has the same law as $Y$ even conditional on $X$. Then $H(Z\mid Y)=k$, $H(Y)=B$, $H(X)\le L$ and the two permutations are invertible given $X$. These are precisely the prescribed coefficients except for a possible shortage in $s_1$, which is filled independently. For $m=1$ the largest attainable marginal entropy on the second group is $\min(L,\log n)$, proving the shortcut.

**Closed threshold below one bit.** For $0<k<1$ put
$$
 \mathcal N_L=\{\max(2,\lfloor2^L\rfloor),\,\max(2,\lceil2^L\rceil)\},
 \qquad v_n=\frac{k}{\min(L,\log n)} .
$$
The exact least $B$ at the specified $k,L$ is
$$
 B_{\min}=\min\Big(\{1\}\ \cup\
     \{h_2(v_n)+v_n\log n:\ n\in\mathcal N_L,\ v_n<1/2\}\Big).       \tag{11}
$$
Indeed $B=1$ is attainable by the first test. To do better the small class must have size one. A weight $v\ge1/2$ for the large class costs at least one bit by concavity and the values at $1/2$ and $1$. Below $1/2$ the cost is increasing in $v$. The least feasible weight is $v_n$, attained by a shift of entropy $\min(L,\log n)$. For $\log n\le L$ the cost at $v_n$ is $k+h_2(k/\log n)$, decreasing as $n$ grows on the eligible range. For $\log n\ge L$ the weight is fixed and the cost increases. The two integers displayed therefore suffice. For instance $k=1/8,L=1$ gives exactly $B_{\min}=h_2(1/8)+1/8$.

**Grid argument.** For a law on $d$ entries round every entry except one largest downward to multiples of $2^{-j}$ and give that largest entry the remainder. This moves mass only to a largest cell, so entropy does not increase. Total variation is at most $(d-1)2^{-j}$. For $\delta\le1/2$ define $\omega_d(\delta)=h_2(\delta)+\delta\log d$. Two laws on at most $d$ entries at total variation at most $\delta$ differ in entropy by at most $\omega_d(\delta)$. Couple them by matching the common mass. Given one outcome, specify whether the other differs and in that event specify its label. Apply this conditional entropy bound in both directions. Marginalization cannot increase total variation. Thus
$$
       0\le A-A_j\le\omega_{mn}((mn-1)2^{-j})
$$
once the argument is at most $1/2$. Indeed the grids are nested and rounding a continuous maximizer gives this bound on the deficit. The same proof applies with $L$ exactly attained.

## 8. Two pair coefficients, $k u+p_{12}r_{12}+p_{13}r_{13}$

Put $L=k+p_{12}$ and $B=k+p_{13}$. For each pair of positive integers $m,n$ enumerate the finite list of $m$ by $n$ rectangles with labels in $\{1,\ldots,mn\}$, without repetitions within any row or within any column. For each rectangle $R$ form the following numbers.

At level $j$ take all two lists of nonnegative integers of lengths $m,n$, each summing to $2^j$. Normalize them by $2^j$ to give $v,w$. Keep $H(v)\le L,\ H(w)\le B$. Sum the products $v_a w_b$ by label $R_{ab}$, obtaining the list $z$. Let $C_j$ be the largest
$$
                       H(v)+H(w)-H(z)
$$
over the retained integer lists. Accept exactly when some rectangle has
$$
                   C_0+\sum_{j\ge0}(C_{j+1}-C_j)\ge k.           \tag{12}
$$
For $\delta=(m+n-2)2^{-j}\le1/2$ the tail from $C_j$ is at most $3\omega_{mn}(\delta)$.

**Proof.** $X_2,X_3$ are independent and $X_1$ is a function of them. Both inversions must be possible with the other label given, exactly the row and column conditions. The quantity being maximized for the input laws before discretization is $I(X_2;X_3\mid X_1)$, hence $k$. For fixed $R$ the series equals the continuous maximum with the two entropy caps. Indeed round each maximizing marginal as in Section 7. The product changes in total variation by at most the sum of the two changes, and reading a label cannot increase this distance. This gives the displayed tail bound, also proving necessity.

For sufficiency interpolate the first maximizing marginal to a most probable atom, leaving the second fixed. Its entropy stays under the cap. The expression ends at zero by row injectivity, so continuity gives equality at $k$. The resulting pair coefficients are $H(v)-k$ and $H(w)-k$ by (2). Append independent increments to reach the two prescribed coefficients. The maximum for each fixed rectangle is attained. Replacing the disjunction over rectangles by a comparison with their supremum would require a separate attainment argument.

## 9. Relationship to earlier work

1. L. Csirmaz, [Exploring the entropic region](https://arxiv.org/abs/2509.12439), Problem 1, asks about the boundary for three and more variables. Our partial result in §§6–8 concerns three-dimensional faces of the three-variable cone.
2. H. Tiwari and S. Thakor, [On Characterization of Entropic Vectors at the Boundary of Almost Entropic Cones](https://arxiv.org/abs/2005.10526), Sections II–III, give the face taxonomy used in Sections 6–8, earlier results of Matúš, Chen–Yeung and Ho–Chan–Grant, and additional bounds including the equal-laws constraint. We use their notation only for the ray labels, with $u$ the parity ray.
3. K. He and Q. Chen, [Entropy Functions on Two-Dimensional Faces of Polymatroid Region Spanned by a Matroid and a Rank-One Matroid](https://arxiv.org/abs/2602.03363).
4. K. He and Q. Chen, [Entropy Functions on Two-Dimensional Matroidal Faces of the Polymatroidal Region](https://arxiv.org/abs/2612.38333). The two-dimensional integer-log and rounding tests here are background. Section 7 studies the joint private and opposite-pair budgets on one three-dimensional face.
5. G. S. Kopp and J. D. Wiltshire-Gordon, [Robust Coin Flipping](https://arxiv.org/pdf/1009.4188), Proposition 8 and Corollary 9. Apply the two-source argument to each color event in Section 6.1. The entropy-budget part of (7) uses simultaneous color constraints and two independent vertex minimizations.
6. S. Basu, [Algorithms in Real Algebraic Geometry: A Survey](https://arxiv.org/abs/1409.1534), for effective real quantifier elimination on the polynomial prefix in Section 4.2. No elimination theorem for unrestricted logarithms or exponentials is assumed.

The general charts of §§3–5 require exact comparisons and have no proved rule for selecting the relevant indices. We retain them as a reformulation only. The partial claim concerns §§6–8, in particular the finite list of integer pairs in (9) and the explicit threshold in (11).
