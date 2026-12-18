# Dyadic five-party contractions with matrix slopes and a sheet bound for arbitrary perfect tensors

Denis Titov · Independent researcher · PC-90331

## 1. Statements

Use the convention of [PC-90331](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90331). The conjugate tensor at $r$ has edges to ordinary tensors at $r+e_i$ for $i=0,\ldots,4$, where $e_0=0$ on $(\mathbb Z/n)^4$. Write $N=n^4$, $\delta=[n\equiv 2\bmod 3]$, $L=2n^2-\delta$ and $E=2N-L$. The state has norm one and every two parties have maximally mixed joint state.

**Theorem 1 (additive supports).** At every $n=2^h\ge 2$,
$$
 |Z_n|\le d^{-E}
$$
for every phased additive array, including all its local unitary images. In detail, on any finite abelian group $V$ of order $d$ choose three automorphisms $T_i$ with all $T_i-T_j$ invertible for $i\ne j$. The amplitudes have arbitrary phases and modulus $1/d$ on
$$
 (x,y,x+T_1 y,x+T_2 y,x+T_3 y),\quad x,y\in V,
$$
and vanish elsewhere. The slopes need not commute. This includes every coset support in a product of finite abelian groups with all pair projections bijective and equal-modulus amplitudes. Indeed use the first two coordinates as parameters after removing a translation. On each other coordinate the two component homomorphisms are isomorphisms, so an output relabelling makes the first one the identity. Any two symbols fix the word, and tracing three symbols kills all off-diagonal terms. Hence these are AME states. Local unitaries cancel along each leg against their conjugates.

For $V=\mathbb F_2^s$ normalize $T_1=I$ by changing the $y$ coordinate and put $r=\operatorname{rank}(T_2T_3+T_3T_2)$. For $n\ge4$ we obtain the strictness estimate
$$
 |Z_n|\le d^{-E}2^{-r(2n^2-10n+13-\delta)}. \tag{1}
$$
For constant phases, equality in the original bound holds exactly when the normalized slopes commute, at each dyadic $n\ge4$. For arbitrary phases commuting is necessary at those indices, with sufficiency only asserted here for constant phases.

**Theorem 2 (no support restriction).** For every complex AME state on five $d$-level systems and every integer $n\ge2$,
$$
 |Z_n|\le d^{-(2n^4-3n^2+4n-3)} . \tag{2}
$$
At $n=8$ the exponent is 8029 instead of 8004 in the finite certificate of Zhang and Cui [1]. The target is 8065. At $n=4$ use their stronger sharp certificate 480. For every dyadic $n\ge8$ (2) improves the general exponent in [1]. We also prove optimality among all orders by whole sheets for the norm product in §5. The full question for arbitrary AME states remains open.

The starting translation equations, the scalar field example, the degree-three obstruction for binary matrix slopes at index 4, and the local contraction estimate are from [1]. We extend the high-degree bound to noncommuting slopes by a polynomial recursion, propagate the obstruction in degree, and give an explicit order by two-dimensional sheets. No tensor entries are assumed nonnegative in either theorem.

## 2. Compatibility equations

Take $x,y$ to be alphabet-valued fields on the ordinary sites, and let $\tau_i f(a)=f(a+e_i)$. At each conjugate site the first two legs force the inputs $x,\tau_1 y$. The remaining edges impose
$$
 (\tau_{i+1}-1)x=T_i(\tau_1-\tau_{i+1})y,\quad i=1,2,3. \tag{3}
$$
Each solution contributes a term of modulus $d^{-2N}$, with identical positive terms for constant phases. It suffices to bound the number of solutions by $d^L$.

## 3. Binary alphabet spaces

We first work on $\mathbb F_2^s$. Use the homogeneous ring
$$
 R=\mathbb F_2[v,u_1,u_2,u_3]/(v^n,u_1^n,u_2^n,u_3^n)
$$
with $v=\tau_1+1$ and $u_i=\tau_{i+1}+1$. This is the translation algebra since the generators are nilpotent of order at most $n$ by Frobenius and the monomial count is $N$. Equivalently, apply the operators to the coordinate functional at the origin. The shifted functionals span every coordinate. Grade the coordinate functionals using this monomial basis.

We count dimensions in the **dual of the quotient by the equations**. At homogeneous degree $j$, assign column vectors $X_\alpha,Y_\alpha\in\mathbb F_2^s$ to monomials $u^\alpha v^{j-|\alpha|}$. Indices outside the permitted exponents $0,\ldots,n-1$ give zero. Each vector records the values on all the component functionals. A compatible assignment annihilates all multiples of the relations (3). The degree $j$ condition reads
$$
 X_{\alpha+e_i}=T_i(Y_{\alpha+e_i}+Y_\alpha),\quad |\alpha|\le j-1, \tag{4}
$$
where here $e_i$ is a three-coordinate multi-index. The multiplier is $u^\alpha v^{j-1-|\alpha|}$. The two sides vanish if the multiplier itself is zero. Thus the $X$ values are forced except possibly $X_0$ for $j<n$. Two ways of using (4) give
$$
 Y_{\alpha+e_i+e_l}=C_{il}Y_{\alpha+e_i}+C_{li}Y_{\alpha+e_l},
 \qquad C_{il}=(T_i+T_l)^{-1}T_l,\quad |\alpha|\le j-2 . \tag{5}
$$
This reduces total $u$-degree. In particular all mixed terms are determined by values on the axes. For $j<n$ we obtain at most $(3j+2)s$ dimensions. Ambiguities may only decrease this count.

### A high-degree reduction without commutation

Fix $j=n+b$ with $b\ge0$, fix an axis $i$ and denote the other two by $l,m$. For $q,w\ge0$ with $q+w\le b$ form
$$
 F_{qw}(z)=\sum_{p=0}^{n}Y_{p e_i+q e_l+w e_m}z^p.
$$
The coefficient of $z^n$ vanishes by truncation and that of $z^{n-1}$ vanishes by (4) with $u_i^{n-1}u_l^qu_m^wv^{b-q-w}$ as multiplier. This also holds for a zero multiplier. Each polynomial has degree at most $n-2$. Equation (5) gives, for $q+w<b$,
$$
 F_{qw}=M_l(z)F_{q+1,w}=M_m(z)F_{q,w+1},
 \qquad M_a(z)=I+(1+z)T_a^{-1}T_i . \tag{6}
$$
Indeed the coefficient equation is
$T_lY_{p,q,w}=(T_i+T_l)Y_{p,q+1,w}+T_iY_{p-1,q+1,w}$
for $p\ge1$ in the chosen coordinate order. Both constant terms vanish because $q+w+1\le b$, and the missing top terms vanish as just proved. Thus these are polynomial identities. $F_{00}$ is divisible by $z^{b+1}$ by truncation of $v$. Since $M_l(0),M_m(0)$ are invertible, this divisibility passes to every descendant.

Here is the reduction that avoids interchanging any matrix factors. In a triangular family of depth $b$ satisfying (6), all polynomials take the same value at $z=1$. On the triangle of depth $b-1$ define
$$
 G_{qw}=(F_{q+1,w}+F_{q,w+1})/(1+z).
$$
It is polynomial, satisfies the same recursions by linearity, and keeps any common power of $z$ as a factor. Each child has degree at most the parent's degree minus one because the leading coefficient of each $M_a$ is invertible. Hence the new degree bound drops by two. The new root determines the original root. In fact
$$
 M_l G_{00}=(T_l^{-1}+T_m^{-1})T_i F_{0,1}
$$
by (6). The constant matrix on the right is invertible, and $F_{00}=M_m F_{0,1}$. All descendants are determined by a root since each $M_a$ is injective on polynomial vectors.

Iterating $b$ times leaves degree at most $n-2-2b$ and divisibility by $z^{b+1}$. In particular the original root is determined by just the **first**
$\ell_b=(n-2-3b)_+$ allowed coefficients, starting at $p=b+1$. Indeed if those vanish, divisibility by $z^{b+1+\ell_b}$ propagates through the entire reduction and forces the final root to be zero. If $b=0$, the degree bound and divisibility give this directly. No uniqueness of mixed reductions is required beyond their validity on compatible assignments.

With three axes we obtain at most $3s\ell_b$ dimensions at degree $n+b$. Now
$$
 \sum_{j=0}^{n-1}(3j+2)+3\sum_{b\ge0}(n-2-3b)_+=2n^2-\delta.
$$
The second sum without the factor 3 is $a(3a+1)/2$ for $n=3a+1$ and $3a(a+1)/2$ for $n=3a+2$. These exhaust powers of two. This proves the binary bound.

### Quantitative strictness

Take $n\ge4$. Reduce $Y_{e_i+e_l+e_m}$ in two ways, first on $(i,l)$ or first on $(i,m)$, then reduce each remaining pair. The resulting relation on the three first-height values has coefficient
$$
 C_{il} C_{im}+C_{im} C_{il}
$$
at $Y_{e_i}$. Its rank is $r$ for each $i$. In fact $C_{il}=(I+T_l^{-1}T_i)^{-1}$. Adding the identity preserves a commutator, and inversion of one argument preserves its rank by multiplication on the two sides by its inverse. For $i=1$ this proves the assertion directly. For $i\ne1$ one other index has slope $I$, and $[P,QP]=[P,Q]P$ gives the assertion. This is the dual version of the degree-three comparison in [1, §7].

For $2\le p\le j-2$ with $p<n$, translate this comparison by $(p-1)e_i$, using the corresponding power $v^{j-p-2}$. Its leading coefficient at $Y_{pe_i}$ has the same rank. The two other terms are mixed and reduce by (5) to heights at most $p-1$. Thus at each such retained height the three axes each lose at least $r$ dimensions conditionally on earlier heights. For height one, whenever retained and $j\ge3$, use just one joint relation of rank at least $r$. These are upper bounds on the dimension of compatible assignments, so further restrictions cannot invalidate the subtraction.

For $3\le j<n$ this subtracts at least $r(1+3(j-3))$. At $j=n$ it subtracts $r(1+3(\ell_0-1))$. At $j=n+b$ with $b\ge1$ it subtracts $3r\ell_b$, because all retained heights are at least two and at most $n-2\le j-2$. The total in units of $r$ is
$$
 \frac{(n-3)(3n-10)}2+3\sum_{b\ge0}\ell_b-2
 =2n^2-10n+13-\delta .
$$
It is positive from $n=4$ onward. This gives (1), in particular the coefficient 5 at $n=4$ from [1] and 60 at $n=8$.

### Commuting slopes attain the bound for constant phases

We give the lower dimension bound to cover commuting matrices that are not diagonalizable. Work on the quotient of coordinate functionals, so put $S_i=T_i^T$ acting on functional columns $h$. The relation is $u_i X(h)=(u_i+v)Y(S_i h)$. Over the commutative algebra generated by $I,S_i$, take formal variables $a,c$ and substitute
$$
 X(h)\mapsto a h,\quad Y(h)\mapsto c h,\quad
 v\mapsto \prod_i(aI+c S_i),\quad
 u_i\mapsto c S_i\prod_{l\ne i}(aI+c S_l).
$$
These substitutions respect the relations. The four cubics span all binary cubics over the algebra. Evaluation at $(a,c)=(S_i,I)$ singles out the $i$th $u$ cubic with an invertible value. Evaluation at $(I,0)$ singles out the $v$ cubic. Inverses of units here lie in the algebra by the finite-dimensional inverse polynomial identity. Thus the square evaluation product is invertible, which over a commutative ring implies invertibility of the coefficient matrix.

Consequently in degree $j$ the image before truncation spans all vector-valued forms of degree $3j+1$. Split monomials into $j$ cubic factors and a linear one, and absorb any algebra coefficient into $h$. This gives $(3j+2)s$ dimensions. Imposing the four $n$th powers removes in the image at degree $n+b$ just the vector monomials with $a$-exponent in the intervals $[kn,kn+3b+1]$ for $k=0,1,2,3$. Indeed the four powers span $a^{3n},a^{2n}c^n,a^nc^{2n},c^{3n}$ over the algebra since entrywise Frobenius of the coefficient matrix **over this commutative algebra** preserves invertibility. No Frobenius automorphism of a nonreduced ring is needed. The surviving dimension is $3s\ell_b$, giving the required lower bound by surjection and thus equality.

## 4. Odd characteristic and finite abelian groups

On $\mathbb F_p^s$ for odd $p$, extend scalars to a splitting field for $z^n-1$. This preserves dimension, and translations diagonalize simultaneously since $p\nmid n$. A character with eigenvalues $(a,b_1,b_2,b_3)$, all $n$th roots of unity, imposes
$$
 (b_i-1)X=(a-b_i)T_iY.
$$
For $a=1$ the all-ones choice of the $b_i$ gives $2s$ dimensions. Exactly one different entry gives $s$ dimensions per choice, and at least two give zero by invertible differences. Total contribution is $(3n-1)s$.

For fixed $a\ne1$, if any $b_i=1$ then $Y=0$ and only the all-ones triple can contribute, giving $s$ dimensions. Otherwise put $c_i=(a-b_i)/(b_i-1)$, an injective function of $b_i$ for fixed $a$. Then $X=c_i T_iY$. Fix $b_1$. If $c_1=0$, nonzero $Y$ requires $b_2=b_3=a$, giving $s$ dimensions. Otherwise every nonzero admissible $Y$ is a common eigenvector of $T_2^{-1}T_1,T_3^{-1}T_1$ at eigenvalues $c_2/c_1,c_3/c_1$. The sum of dimensions over all pairs is at most $s$. Group first by the first eigenvalue and then by the second within each group, using directness of distinct eigenspaces at each step. This needs no diagonalization of the slopes. Thus at most $ns$ dimensions occur for each $a\ne1$, and in total at most
$$
 (n^2+2n-1)s\le Ls .
$$
The inequality uses $(n-1)^2\ge\delta$.

For any finite abelian $V$, take the primary subgroups and filter each $p$-part by its successive multiples by $p$. All slopes and their differences induce isomorphisms on every nonzero factor. For a characteristic subgroup in this filtration, projection of the solution group of (3) lands in the solution group on the quotient, with kernel the solutions on the subgroup. Thus the counts multiply as upper bounds, with vector space factors handled above. This proves Theorem 1.

## 5. A contraction order for all complex tensors

At a vertex with $j$ earlier neighbors use the tensor as a map from those legs to its remaining legs. Its operator norm is $d^{-\min(j,5-j)/2}$ by the AME condition, including $j=0,5$. Intermediate frontiers carry the usual Hilbert norm. At each step this map is tensored with identities up to reordering the wires. Starting and ending with scalars gives the exponent $2N-(D_-+D_+)/2$, where
$$
 D_-=\sum (2-j)_+,\qquad D_+=\sum(j-3)_+ .
$$
This is the order lemma of [1, §4].

Fix the first two coordinates $(x,y)$ to obtain a sheet and order the sheets lexicographically using $0,\ldots,n-1$. In a sheet denote ordinary and conjugate vertices by $A(u,v),B(u,v)$. Internal neighbors of $B(u,v)$ are $A(u,v),A(u+1,v),A(u,v+1)$, with cyclic coordinates. The numbers of earlier external neighbors of $A,B$ respectively are
$$
 a=[x>0]+[y>0],\qquad b=[x=n-1]+[y=n-1] .
$$
Use the following internal orders.

* **Path.** In row $v$ from 0 through $n-1$, run through $u=-v,-v+1,\ldots,-v+n-1$ cyclically, processing $A(u,v)$ then $B(u,v)$. Consecutive sites are adjacent, including the change of row. The first and last vertices have internal incoming counts 0 and 3. Every other count is 1 or 2. At $(a,b)=(0,0)$ this costs $(D_-,D_+)=(n^2+1,0)$ since there are $3n^2$ internal edges and exactly one count of 3. At $(2,2)$ the costs are reversed, and at $(1,1)$ they are $(1,1)$.
* **Rows.** For $(a,b)=(1,0)$ use increasing $v$, all $A$ before all $B$ in each row. Only the first row of $A$ has total count 1. The other $A$ have 2, the $B$ have 2 or 3. This costs $(n,0)$. For $(2,1)$ reverse this row order and exchange colors while negating both internal coordinates. That exchange with negation preserves adjacency and changes the external counts to the required complements after reversal. The cost is $(0,n)$.
* **Colors.** For $(2,0)$ put all $A$ before all $B$, giving counts 2 and 3.

There is one sheet of each extreme type, two mixed corners $(1,1)$, $2(n-2)$ of each row type, and $(n-2)^2$ color sheets. Consequently
$$
 D_-=D_+=n^2+1+2+2(n-2)n=3n^2-4n+3 .
$$
This proves (2). It does not imply the target at $n\ge8$. In particular the argument for Theorem 1 counts support equations that an arbitrary complex tensor need not furnish.

## 6. Optimality among orders by whole sheets

For dyadic $n$, (2) is the best exponent obtainable by the individual-vertex norm product in §5 if every sheet in the specified partition must be contiguous. This allows **any** permutation of sheets and any internal orders. By permuting the four spatial coordinates it covers the analogous partitions fixing any two coordinates.

First consider the internal cost. For a sheet with $a=b=0$, the sum of the internal incoming degrees is $3n^2$ and the last vertex has incoming degree 3. Thus $D_-\ge n^2+1$. For $a=b=1$, the first and last vertices force a cost of at least one on each side. Reversal handles $a=b=2$.

For $(a,b)=(1,0)$, introduce an auxiliary linear system **only to lower-bound the order cost**. Put one scalar in $\mathbb F_4$ at each $A$ and require at each $B(u,v)$
$$
 f(u,v+1)=\omega f(u,v)+(1+\omega)f(u+1,v),\qquad
 \omega^2+\omega+1=0 .
$$
Every initial row extends uniquely. Indeed the row map $\omega I+(1+\omega)S$ with $S$ cyclic satisfies $(\omega I+(1+\omega)S)^n=I$ by Frobenius. The solution space therefore has dimension $n$. Process any order and reveal the value at an $A$ vertex and the three participating values at a $B$ constraint. An $A$ with an earlier neighboring constraint is already determined. Otherwise it costs one symbol, exactly its lower deficit since $a=1$. A $B$ with $h$ earlier $A$ neighbors costs at most $(2-h)_+$ symbols, since any two determine the third. These are bounds on the number of choices at each step, including if some later values have already been fixed. Thus $4^n\le4^{D_-}$ on this sheet. Color exchange with coordinate negation and order reversal handle all sheets with $a+b=1$ or 3, with cost at least $n$ in the appropriate direction.

Now order the vertices of the outer square torus, one per sheet. Each has four incident edges, counting parallel edges at $n=2$. Let $j=a+b$ be the number of earlier incident edges, $q$ the number of vertices with $j=0$ or $4$, $M$ the count with $(a,b)=(1,1)$ and
$$
 p=\sum(2-j)_+=\sum(j-2)_+ .
$$
The equality follows by counting edges. Clearly $q\ge2$. There is a minimum on each row and each column, so $p+M\ge2n$. In detail, a vertex with $j=0$ accounts for two directional minima, one with $j=1$ for one, and a vertex with $j=2$ can contribute only if its earlier edges are opposite on one axis, in which case it is counted in $M$.

We also have $p\ge2(n-1)$. For each connected component of the already exposed outer vertices sum the sizes of its two coordinate projections, each capped at $n-1$. Sum this potential over components. Adding a vertex increases the potential by at most $(2-j)_+$:

* For zero or one earlier edge the increase is at most two or one.
* With earlier neighbors on both axes the new vertex introduces neither coordinate to the union of the incident components. The capped sizes are subadditive.
* Otherwise there are two earlier edges along one axis, say horizontal. If they reach distinct components the vertical projections overlap in at least the current row, saving at least one even under capping. This pays for a possible new column. If they reach one component, its horizontal projection is connected in the cycle and contains both adjacent columns. If the current column is absent, the projection already contains all $n-1$ other columns. This includes $n=2$ by the cap. There is no increase.

At completion the potential is $2(n-1)$, proving the claim. The number of vertices with $j=1$ or 3 is $2p-2q$. Hence every such order obeys
$$
 D_-+D_+\ge (n^2+1)q+n(2p-2q)+2M
 =(n-1)^2q+2(n-1)p+2(p+M)
 \ge6n^2-8n+6 .
$$
The order in §5 attains equality. For $n\ge4$ dyadic the gap in the exponent to $E$ is $(n-1)(n-3)+\delta>0$. Improving the order bound requires interleaving sheets or changing the method. This does not preclude a sharper inequality for the contraction itself.

## Reference and attribution

[1] X. Zhang and Z. Cui, [Five-party perfect tensors at dyadic replica indices, pinned source](https://github.com/DelicateNorman/dyadic-perfect-tensors/blob/f39ce2b9912f7ddd835384e3baa3f63ffddd88cb/proof.md), §§2–7, accompanying [problem proposal #3053](https://github.com/OpenRSI-Foundation/physics-commons/issues/3053). Their field construction supplies simultaneous sharp examples. Their degree-four computation for two binary matrices is stronger at that index than the bound alone. The order certificate at index 4 in that source is used only for comparison.
