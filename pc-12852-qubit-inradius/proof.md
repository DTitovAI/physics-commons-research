# The four-qubit inradius, uniform bounds, and a finite algebraic radius rule

Denis Titov · Independent researcher · [PC-12852](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12852)

## 1. Results

Write $D=2^N$, $s_N=1/(D r_N^2)$. Thus the sharp purity parameter is $A_N=D/(1+s_N)$. I obtain

$$
\boxed{\quad 7\le s_3<38/5,\qquad s_4=21,\qquad
\frac{3^N+2+(-1)^N}{4}\le s_N\le 21\cdot 3^{N-4}\quad(N\ge4).\quad} \tag{1}
$$

In particular $r_4=1/\sqrt{336}$ and $A_4=8/11$. All extremal supporting functionals for four qubits have just the constant and the full correlation layer. For $N\ge4$ the ratio of the upper to lower radius bounds is at most $\sqrt{28/27}$. The comparison is with Hildebrand's lower radius bound, corresponding to $s_N\le(17/2)3^{N-3}$, and his examples giving the left endpoints. The new guaranteed radius for $N\ge4$ is larger by a factor $\sqrt{17/14}$.

Section 7 also specifies $s_N$ for **each** $N$ as a real algebraic number by polynomial generation and a terminating root selection rule. It uses contact equations with no remaining positivity oracle. The rule is expensive. I have not evaluated its selected roots for $N=3$ or $N\ge5$. The upper bound for $s_N$ in (1) is strict for every $N\ge5$ by §6. The elementary formula for four qubits in (1) is independent of that procedure.

## 2. Reduction and the physical boundary

Let $\sigma_0=I_2$ and let $\sigma_1,\sigma_2,\sigma_3$ be Pauli matrices. In a tensor product write $\sigma_J$ for a Pauli string. Use coordinates $c_J(H)=\operatorname{Tr}(H\sigma_J)$, so $\|c(H)\|^2=D\operatorname{Tr}(H^2)$ on Hermitian matrices. A trace-one product of pure states has coordinates $(1,p(x))$ where $x_i\in S^2$ and $p$ consists of all nonconstant monomials using at most one coordinate at each site. Let $K$ be the convex hull of these $p(x)$. The fully separable body is exactly $K$ in the nonconstant coordinates. It contains the signed coordinate vectors, by averaging local sign choices at fixed axes with a prescribed parity on a specified nonempty subset, independently randomizing the other sites.

Consider forms
$$
 f(x)=1+z\cdot p(x)\ge0\quad(x_i\in S^2),\qquad S=\|z\|^2 .
$$
They are nonnegative on products of closed balls as well. The possible $z$ form a compact body by the signed coordinate test. A nonnegative form of constant zero is identically zero by averaging. Thus separation and Euclidean duality give the squared inradius of $K$ as $1/\max S$. In state units the radius is smaller by $\sqrt D$. This reduction is related to the Lorentz-cone formulation in [Hildebrand, §§2–3](https://arxiv.org/abs/quant-ph/0601201).

For clarity, the restriction to *physical* perturbations does not enlarge this radius. The trace-one positivity inradius squared is $1/[D(D-1)]$, by Cauchy–Schwarz on eigenvalues. We always have $\max S\ge D-1$ from a rank-one state as a functional. In case of strict inequality one can go just past a nearest support plane while remaining positive. In case of equality use the partial transpose $H$ of a maximally entangled two-qubit pure state tensored with pure states at the other sites. It has trace and squared Hilbert–Schmidt norm one, is nonnegative on products, and has largest eigenvalue $1/2$. Then $(I-H)/(D-1)$ is positive definite and lies on its support plane. A small additional displacement along the outward normal is physical and violates that plane. Consequently $s_N=\max S$. Adding $1/D$ to $r_N^2$ gives the stated conversion to purity.

Here is a direct check of the example side of (1). Regard the $x_i$ as unit imaginary quaternions. Take $1$ plus one component of $x_1\cdots x_N$, scalar for even $N$ and one prescribed imaginary component for odd $N$. The product has unit norm, so this is admissible. Ignoring signs, basis products give a walk on four symbols moving to any other symbol. Starting at the scalar symbol the counts are $(3^N+3(-1)^N)/4$ there and $(3^N-(-1)^N)/4$ at each other symbol. These count the squared coefficients. This is the orthogonal-design bound of [Hildebrand, Lemma 3.6 and Corollaries 3.8–3.9](https://arxiv.org/abs/quant-ph/0702040).

## 3. A width inequality for two sites

Write a two-site form by its constant, two local vectors and a $3\times3$ correlation matrix. Denote the full coefficient norm by $|\cdot|$. If $F,G$ are nonnegative forms with constants $u,v$, let $M$ be the correlation matrix of $F-G$. Then
$$
 |F|^2\le4u^2,\qquad
 |F-G|^2-\sigma_{\min}(M)^2\le4(u^2+v^2). \tag{2}
$$

Indeed the matrices having these coefficients are nonnegative on products since the form is four times the product expectation. By the [two-qubit PPT theorem, Theorem 3](https://arxiv.org/abs/quant-ph/9605038) and cone duality each is a sum of a positive matrix and a partial transpose of a positive matrix. The sum cone is closed since bounded trace bounds both positive pieces. Dividing out the trace gives a convex combination of pure projectors and their partial transposes. This proves the first inequality. For the second, fix any unit row direction $\ell$ and subtract $\|\ell^t M\|^2$ from the squared norm. What remains is a squared projection norm, convex in the pair. It suffices to treat two pure generators scaled to traces $u,v$. With the same transpose choice the full norm already works by nonnegative overlap. The zero-trace cases are immediate.

In the opposite case exchange the two forms if necessary. Write the generators as $P,Q^\Gamma$ where $P,Q$ are positive rank one and $\Gamma$ transposes the first qubit. Local changes of basis preserve the two types, so take $\ell$ to be the diagonal Pauli direction. We need
$$
 \|\ell^t M\|^2+8\operatorname{Tr}(P Q^\Gamma)\ge0 .
$$
Write the pure vectors as block columns $(u_0,u_1)$ and $(v_0,v_1)$. Let $a,b,e,f$ be the unnormalized three-component Bloch vectors of their four diagonal blocks in that order, of lengths $p,q,s,t$ equal to the block traces. Put $U^2=pt+a\cdot f$, $V^2=qs+b\cdot e$ with $U,V\ge0$. The row is $a-b-e+f$. The overlap is at least
$$
 (ps+a\cdot e+qt+b\cdot f)/2-UV
$$
because the cross term has magnitude at most $2|u_0^* v_1||u_1^* v_0|=UV$. Expanding the required left side now gives a lower bound
$$
 (p-t)^2+(q-s)^2+4ps+4qt+2(U-V)^2
 -2\big[(a-f)\cdot(b-e)+2UV\big].
$$
The bracket is at most $(p+t)(q+s)$ by Cauchy–Schwarz in four dimensions, since $\|a-f\|^2+2U^2=(p+t)^2$ and likewise for the other vector. This leaves $(p-t-q+s)^2+2(U-V)^2\ge0$. Minimizing the discarded row over $\ell$ proves (2). Convexity was used **before** choosing the minimizing row.

## 4. Three-site slices and first variation

For any chosen site write the whole coefficient tensor as $F_0+\sum x_k F_k$. These are forms on the remaining sites. Set $F_z=\sum z_k F_k$ in this slice notation, $a$ the vector of constants of $F_k$, $q=\|a\|\le1$, $P=|F_0|^2-1$, and use a prime to remove a form's constant. For a unit $z$ put $c=a\cdot z$. The two conditional forms $F_0\pm F_z$ have constants $1\pm c$.

With three sites, the determinant of the correlation matrix of $F_z$ is odd in $z$. Choose a unit zero $z_1$ by continuity, then another zero $z_2$ on its perpendicular circle. Complete the basis by $z_3$. Apply (2) to half the opposite forms for the first two directions. For the last use the first inequality in (2) and average the two squared norms. This gives
$$
 |F_{z_j}|^2\le2(1+c_j^2)\quad(j=1,2),\qquad
 |F_0|^2+|F_{z_3}|^2\le4(1+c_3^2).
$$
Adding yields, **at every site and for every such form**,
$$
 S\le7+2q^2+2c_3^2\le7+4q^2. \tag{3}
$$
In particular $S\le7$ if even one local coefficient vector of the *functional* vanishes. The quaternion construction attains seven. This condition concerns witnesses.

We also need a necessary condition at a global maximizer for any number of sites. Apply the boost mixing the constant coordinate and direction $z$ by the matrix with diagonal $\cosh t$ and off-diagonal $\sinh t$, leaving the other directions fixed. It preserves the forward Lorentz cone $\{(r,x):r\ge\|x\|\}$ and thus positivity of the form. Renormalize by the new constant $\cosh t+c\sinh t$. Differentiating the full squared length at zero gives
$$
 4\langle F_0,F_z\rangle=2(1+S)c,\qquad
 \langle F_0',F_z'\rangle=(S-1)c/2. \tag{4}
$$
When $b$ bounds the nonconstant squared length on one fewer sites, the conditional forms have $|F_0'\pm F_z'|^2\le b(1\pm c)^2$. Put $\delta=S-1-2b$. Comparing the two signs using (4), and summing over a basis with $|c_j|=q/\sqrt3$, gives
$$
 P+|F_z'|^2\le b(1+c^2)-|\delta c|,\qquad
 S+2P\le 3b+(b+1)q^2-\sqrt3|\delta|q. \tag{5}
$$
Here $\sum_j |F_{z_j}'|^2=S-P-q^2$, accounting for the extra one multiplying $q^2$. Also $|F_z'|\le\sqrt b$ by the triangle inequality on the half-difference, whence
$$
 P\ge (S-1)^2 q^2/(4b) \tag{6}
$$
by (4) along $a$ if $q>0$.

Suppose a three-site maximizer has $S\ge38/5$. Now $b=3$, $\delta=S-7\ge3/5$. At the third direction in (3) improve the averaged bound by subtracting $\delta|c_3|$, using (5). Maximizing the resulting convex quadratic over $|c_3|\in[0,q]$ gives
$$
 3/5\le\delta\le\max(2q^2,4q^2-(3/5)q).
$$
Hence $q>7/15$. Along $a$, (4) and (5) imply
$$
 (33q/10)^2\le P(L-P),\qquad
 L=3+3q^2-3q/5,\qquad P\le R=7/10+2q^2-q/2 ,
$$
where $\sqrt3(3/5)>1$ was used in the last bound. Since $L-2R=8/5+2q/5-q^2>0$, the right-hand side is at most $R(L-R)$. But
$$
 (33q/10)^2-R(L-R)=-2q^4+7q^3/10+277q^2/50+61q/50-161/100
$$
is $28777/202500$ at $7/15$ and increasing up to one (use $q^3\le q$ in its derivative). This proves the strict three-site upper bound.

## 5. Four sites

Take a maximizer, so $S\ge21$. With $b=38/5$ we have $\delta\ge24/5$. Equations (5)–(6) at each site imply
$$
 (500/19-43/5)q^2+8q\le9/5 .
$$
At $1/6$ the left side exceeds the right by $29/1140$. Hence every local length is below $1/6$.

Write $A,B,C,E$ for the squared lengths of the four successive nonconstant layers. Thus $A<1/9$. Write $a_i$ for the one-site vector, $B_{ij}$ for the squared norm of the pair tensor $T_{ij}$, and $P_i$ for $P$ at site $i$. Apply the **nonextremal** bound (3) to the two conditional forms at $i$, using site $j\ne i$ on the remaining triple. For constant $h$ and unnormalized local vector $v$ the bound is $7h^2+4\|v\|^2$, including $h=0$. Average the two signs, then sum over three orthogonal directions. As the conditional local vectors at $j$ are $a_j\pm T_{ij}^t z$, we get
$$
 S+2P_i\le21+8\|a_i\|^2+12\|a_j\|^2+4B_{ij}.
$$
Average $j$ over the other three choices and sum $i$. Each pair is counted twice as an ordered pair, and $\sum_iP_i=3A+2B+C$. Thus
$$
 4(S-21)+\tfrac43 B+2C\le14A. \tag{7}
$$

We show $A=0$. Insert $a_i$ by linearity in (4), sum over $i$ and separate the adjacent layers. The result satisfies
$$
 10 A\le\tfrac{S-1}{2}A
 \le \sqrt{3/2}\, A\sqrt B+\sqrt{3ABC}+\sqrt{7AC}. \tag{8}
$$
Here are the three estimates.

* Each pair term occurs twice. Apply Cauchy–Schwarz to $2\sum_{i<j}a_i^t T_{ij}a_j$ and use $\sum_{i<j}\|a_i\|^2\|a_j\|^2\le3A^2/8$.
* For a pair $J$, the tensor paired against $T_J$ is $\sum_{i\notin J}T_{J\cup\{i\}}[a_i]$, with contraction at $i$. Its squared norm is at most $A\sum_{i\notin J}\|T_{J\cup\{i\}}\|^2$. Each triple occurs three times.
* The full tensor on any four unit vectors has absolute value at most one. Indeed extract its coefficient by averaging the nonnegative form times the product of four random signs, with mean form value one. Fixing a unit vector at any site therefore gives a trilinear contraction of squared norm at most seven by (3) applied to one plus this trilinear form. Contracting instead with $a_i$ and summing squared norms costs at most $7A$. Pair against the complementary triples.

If $A>0$, put $x=B/A$, $y=C/A$. Equation (7) gives $2x/3+y\le7$. Dividing (8) by $A$ would give
$$
 10\le\sqrt{x/6}+\sqrt{xy/3}+\sqrt{7y}.
$$
For $x\le2$ the three terms are at most $\sqrt{1/3},\sqrt{14/3},7$. For $2\le x\le4$ they are at most $\sqrt{2/3},\sqrt{49/8},\sqrt{119/3}$. For $x\ge4$ use $\sqrt{7/4},\sqrt{49/8},\sqrt{91/3}$. The product bound follows by completing the square in $x(7-2x/3)$. Each sum is strictly below ten. Thus $A=0$ and (7) proves $S=21$, $B=C=0$. This extends the known fourfold real tensor norm calculation to **all** four-qubit supporting functionals.

## 6. Uniform estimate

If $b\ge3$ bounds $s_{N-1}$, assume $S=s_N>3b$. Then (6) implies $2P\ge(b+1)q^2$ since $(3b-1)^2\ge 2b(b+1)$. This contradicts (5). Starting at four sites proves (1). In particular the general recurrence is standard in substance. The change is in its starting value.

**Strictness above four.** Suppose $s_5=63$. With $b=21$, (5) and (6) force $q=P=0$ for every site, since $(3b-1)^2>2b(b+1)$. Thus all nonconstant coefficients are on the top layer. For every unit vector $z$ at the last site the contracted four-tensor $T_z$ has squared norm 21. Indeed it is at most 21 and the three bounds must all be equalities in any orthonormal basis containing $z$.

By [Hildebrand, Theorem A.4 and (4)](https://arxiv.org/abs/quant-ph/0702040) each such tensor is obtained by independent orthogonal transformations and a permutation of the four factors from
$$
 T_{abcd}=\delta_{ab}\delta_{cd}-\delta_{ac}\delta_{bd}+\delta_{ad}\delta_{bc}.
$$
Contract three copies of a tensor $L$ against four alternating symbols,
$$
 J(L)=\sum_{i,j,k\in\{1,2,3\}^4} L_iL_jL_k\prod_{a=1}^4\varepsilon_{i_a j_a k_a}.
$$
It is invariant under permutations of the four sites and transforms by the product of the local determinants. For the displayed $T$ it equals 72. One direct count expands in the three pairing tensors. The contraction on three equal pairings is 36, on two equal and one different it is 12, and on three distinct pairings it is 6. These follow by summing the six possible permutations in each alternating symbol, also checked by exact enumeration in the script. With signs $+,-,+$ the sum is $36+72-36$. Thus $J(T_z)$ cannot vanish. But it is an odd continuous function of $z$ on the connected sphere, a contradiction. The recurrence propagates strictness to every subsequent $N$.

## 7. An exact algebraic specification for arbitrary N

The following additional rule needs neither a guess for the extremal tensor nor a general quantified separability decision. It isolates one root from a polynomial specified by $N$. Its size is a major limitation. The analytic estimates above can be used without this rule.

Let $d=4^N-1$. Use unknowns $z\in\mathbb R^d$, $d$ tuples $x^{(j)}$ of $N$ three-vectors, $d$ weights $\alpha_j$, scalars $\mu_{ij}$, and $t$. Generate the rational polynomial ideal of the following equations, **without** inequalities. Dots here are bilinear, also in complexification.
$$
\begin{split}
 x_i^{(j)}\cdot x_i^{(j)}&=1,\qquad 1+z\cdot p(x^{(j)})=0,\\
 \nabla_{x_i}(z\cdot p)(x^{(j)})&=\mu_{ij}x_i^{(j)},\\
 z&=-\sum_{j=1}^d\alpha_j p(x^{(j)}),\qquad t=z\cdot z .
\end{split} \tag{9}
$$
Use lexicographic elimination, keeping $t$ last. Take the square-free part $H_N$ of the monic generator of the intersection with $\mathbb Q[t]$ (equivalently, take the gcd of nonzero univariate members of a lex Gröbner basis).

**Why the desired value occurs.** For a maximizing $z$, the point $-z/S$ belongs to $K$ since its norm is the inradius. It lies in the supporting face $z\cdot p=-1$. By convexity and Carathéodory within this hyperplane it is a mixture of at most $d$ contact products. Multiplying by $S$ gives the weights. Pad by repetitions with zero weights. Each contact minimizes the form on a product of spheres, giving the displayed tangential conditions.

**Why the eliminant is nonzero.** On any irreducible complex component of (9), work in its function field. Differentiate the unit constraints and the contact equations over $\mathbb C$. The gradient equations imply $z\cdot dp(x^{(j)})=0$, hence $p(x^{(j)})\cdot dz=0$ for each $j$. Thus $dt=2z\cdot dz=0$. A nonconstant $t$ would be transcendental over $\mathbb C$ and could be included in a transcendence basis. Differentiation in that coordinate extends over the remaining finite algebraic extension by separability in characteristic zero, a contradiction. There are finitely many components. A nonzero univariate polynomial therefore vanishes on the variety, and a power belongs to the ideal by the Nullstellensatz. Existence descends to rational coefficients by linear algebra on any finite-degree representation of that power (normalize its leading coefficient). No assumption of isolated configurations or nonsingular multipliers is used.

**Selecting the right root.** For $h=2,4,8,\ldots$ take the grid $u\in[-1,1]^2\cap h^{-1}\mathbb Z^2$. Use the rational sphere points
$$
 (2u_1,2u_2,\pm(1-\|u\|^2))/(1+\|u\|^2).
$$
Form all rows $p$ from $N$ such grid points. Enumerate all invertible $d$-row submatrices $R$ and keep $v=-R^{-1}{\bf1}$ whenever every row satisfies $1+p\cdot v\ge0$. Let $V_h$ be the largest $v\cdot v$ retained. Return the unique real root of $H_N$ in the closed interval
$$
 \boxed{\ [ (1-h^{-2})^{2N} V_h,\ V_h ]\ } \tag{10}
$$
as soon as the distinct-root count there is one. Exact real root isolation or Sturm counting including endpoints suffices.

Indeed the axes occur in the grid, so the test polytope is bounded by the signed coordinate argument, contains a neighborhood of zero, and the listed vertices suffice to maximize squared norm. Each sphere point has parameters in the unit disk for one choice of sign. The distance between two sphere images of the same chart is $2\|u-v\|/\sqrt{(1+\|u\|^2)(1+\|v\|^2)}$. Rounding gives distance at most $\sqrt2/h$. The grid hull thus contains the ball of radius $c=1-h^{-2}$ by support functions. Scaling each layer $k$ of a retained vertex by $c^k$ gives a feasible continuous witness by multilinearity. This proves (10) encloses $s_N$. As $V_h\le d$ and $H_N$ has finitely many roots including $s_N$, the procedure terminates. In particular the instruction does not select the largest stationary root, which could come from a nonpositive functional.

This determines an algebraic value for each finite input. An elementary sequence identifying all those roots, or a feasible general evaluation scheme at large $N$, remains open here.
