# A finite transverse normal form for every labelled AME(4,d)

Denis Titov · [PC-9335](https://openrsi.foundation/openrsi-physics/commons/p/PC-009335/)

## 1. Classification

Use real and imaginary coordinates in lexicographic word order, real first. Define
$$
r=2d^4,\quad k=4d^2-3,\quad L^2=1+k(r-k),\quad C^2=1+4d,\quad Q=4d C^2 L^2 .
$$
The following are explicit parameters, equations and finite identifications for every $d\ge3$. The last step turns them into unique representatives. The costs are large.

* A label consists of $k$ increasing distinct coordinate indices $I$ and a vector $b\in\{-Q,\ldots,Q\}^k$. Set those coordinates of $x$ equal to $b/Q$. The other $r-k$ numbers are real parameters in $[-1,1]$.
* For each of the three pair partitions form the $d^2$ by $d^2$ flattening $M$ of $x$ and impose $d^2MM^*=1$ (the identity matrix).
* Form a real matrix $D(x)$ with columns $ix$ and, on each of the four sites separately, the action on $x$ of
$$
 i(E_{aa}-E_{dd})\ (a<d),\qquad E_{ab}-E_{ba},\quad i(E_{ab}+E_{ba})\ (a<b).
$$
Use one-based matrix indices here. Require $\det D(x)_I\ne0$, where the subscript takes rows. These quadratic equations and a single open condition, after insertion of the frozen coordinates, define the whole parameter domain of this label.
* Apply the finite substitution rule in §3 to $x$ for each label. Two records coincide in the quotient exactly when the second record occurs on this list from the first. Take the least record on the list, ordering first by $\sum|b_j|$, then lexicographically by $I,b$ and the free parameters. Its tensor is the canonical representative. Equivalently keep just the records equal to their own least record.

In particular the test uses ordinary univariate real roots, arithmetic and order comparisons. It contains no minimization over a continuous group, unresolved LU-equivalence oracle or invariant-ring generation step. As usual a test on arbitrary reals presupposes exact real operations. On real algebraic inputs all operations can be made with algebraic numbers.

For $d=4$, choose 61 of 512 slots, insert multiples of $1/7483264$ and use 451 real slots with the stated three size-16 matrix tests. For $d=6$, choose 141 of 2592, insert multiples of $1/207355200$ and use 2451 real slots with three size-36 tests. Slot counts precede the quadratic constraints. They are not dimensions of the quotient.

**Theorem.** These parameters exhaust the labelled orbits, and the normal form agrees precisely on LU-equivalent tensors. There are at most
$$
 {r\choose k}(2Q+1)^k\,3^{4d^2}(d+1)^3 5^k
$$
records per orbit before taking the minimum. Grouping by a label, at most $3^{4d^2}(d+1)^3 5^k$ substitutions per label survive filtering. Neither statement requires generic coefficients or trivial stabilizer.

## 2. Why the fixed grid reaches every orbit

Only a common phase and four special unitary actions are needed. For $a=(s,H_1,\ldots,H_4)$ with $H_j$ traceless Hermitian use
$$
 |a|^2=s^2+\sum_j\operatorname{tr}(H_j^2)/d,\qquad
 A(a)=i(s\,1+\sum_j H_j^{(j)}).
$$
The superscript places the operator in slot $j$. The one- and two-site densities of every tensor passing the flattening equations are scalar, including the complementary pairs by squareness. Expanding the norm, all cross terms vanish. Hence
$$
 \|A(a)x\|=|a|,\qquad \|A(a)\|_{\rm op}\le C|a|.
$$
In particular the orbit derivative has **exactly** $k$ orthonormal real columns $B$ in an orthonormal generator basis, including the phase column. $D$ differs only by an invertible change of columns. A finite symmetry cannot spoil this fact.

Choose $I$ of maximum absolute minor of $B$. Each entry of $B_{\bar I} B_I^{-1}$ is bounded by one by row replacement. Since $B$ is isometric,
$$
 \|B_I^{-1}\|=\|B B_I^{-1}\|\le \sqrt{1+k(r-k)}=L.
$$
For $F(a)=(\exp(A(a))x)_I$, $F'(0)=B_I$ and $\|F'(a)-B_I\|\le C^2 |a|$. Indeed, differentiate the exponential using the integral of
$e^{(1-u)A(a)} A(h)e^{u A(a)}$ over $0\le u\le1$. Subtract $A(h)$ and use unitarity and $\|e^{vA}-1\|\le v\|A\|$ for $v\ge0$.

Round $F(0)$ to the stated grid to obtain $y$. The error is at most $\sqrt{k}/(2Q)\le 1/(4L^2 C^2)$. On the ball $|a|\le R=1/(2LC^2)$, the map
$$
 a\ \mapsto\ a+B_I^{-1}(y-F(a))
$$
has Lipschitz constant at most $1/2$ and moves zero by at most $R/2$. Its fixed point satisfies $F(a)=y$ with $F'(a)$ invertible. Every derivative there is tangent to the local orbit, so the $I$ rows of the orbit derivative at the new tensor have rank $k$. This proves coverage. The rounding chooses a slice. The state itself stays exactly on its orbit.

## 3. Explicit finite substitutions, including exceptional fibres

Given $x$ and a destination $(J,b)$, introduce $m=8d^2$ real variables $z$ for the entries of four complex matrices $U_i$. Write $w=(\bigotimes_i U_i)x$. Take these $m$ polynomials $f_i$ in the order given, using lexicographic indices within blocks.

1. For each $U_i$ take the $d^2$ independent real coordinates of $U_i^* U_i-1$ (diagonal and real and imaginary strictly upper entries).
2. Add $\operatorname{Im}\det U_i$ for $i=2,3,4$.
3. Add the $k$ entries of $w_J-b/Q$.

The first block has surjective derivative at a unitary, by varying $U$ by $UH/2$ for Hermitian $H$. On that kernel the determinant rows remove the three corresponding infinitesimal phases, since each determinant is then $+1$ or $-1$. The remaining variations are a full unitary action on the first site and three special unitary actions. Thus the square derivative is invertible at any real solution with $\det D(w)_J\ne0$. Conversely every labelled equivalent record has such a preimage. Absorb the last three determinant phases in the first unitary by scalar rescaling. This works also if one chooses determinant $+1$ on all three.

Here is an explicit root rule so even a singular continuum elsewhere in these equations does not have to be solved.

* Assign exponents $e_i$ respectively $3,d+1,5$ to rows of the three blocks. Use monomials $z^\alpha$ with $0\le\alpha_i< e_i$ in lexicographic order, a list of size $h=\prod e_i=3^{4d^2}(d+1)^3 5^k$.
* For each $j$ multiply the list by $z_j$. For each resulting monomial repeatedly replace a factor $z_i^{e_i}$ at the smallest overflowing index by $-f_i(z)/t$, expanding linearly, with $t$ an indeterminate. Each step decreases total degree. Take the coefficient rows in the list as an $h$ by $h$ matrix $M_j(t)$.
* From $\det(u1-M_j(t))$ take the coefficient $p_j(u)$ of the lowest power of $t$ having nonzero coefficient as a polynomial in $u$. This Laurent polynomial operation always works since the determinant is monic in $u$. Enumerate products of the real root lists of $p_j$, retaining exactly $f(z)=0$ and $\det D(w)_J\ne0$. Output the corresponding $w$ records without multiplicity.

Indeed a regular root $z_0$ continues locally to a real root $z(t)$ of $f_i(z)+t z_i^{e_i}=0$ for small real $t$. At $t\ne0$ the vector of monomials evaluated there, containing 1, is an eigenvector of each $M_j(t)$ with eigenvalue $z_j(t)$. Divide the determinant identity by its lowest power of $t$ and take the limit. This proves $p_j((z_0)_j)=0$. Filtering is exact. The size of the raw Cartesian product can exceed $h$. To see the sharper bound on survivors, continue any finite set of distinct regular roots simultaneously, taking $t$ small enough that they remain distinct. A linear combination of the matrices with real coefficients separating those continued points has that many distinct eigenvalues. Hence there were at most $h$ regular roots. This argument needs neither genericity of a target nor assumptions on the complex zero set at $t=0$.

It follows that the output before choosing the least record is exactly the finite set of slice hits of the orbit. It is nonempty by §2 and depends only on the orbit. Identical minima force the orbits to intersect. This proves both directions, with labels of parties fixed throughout.

## 4. Nonempty concrete slices

The companion script supplies two explicit lists $I$ with $b=0$. It numbers real slots from zero. The order-four example has entries $1/4$ on $(a,b,a+b,a+\omega b)$ over the field of four elements with $\omega^2=\omega+1$. The order-six example uses the real state of [Pandya, Table I](https://arxiv.org/abs/2610.16673v2). The script checks the exact marginals, finds nonzero minors **entirely on zero slots**, and also tests a signed relabelling within individual sites. Thus these are actual, directly usable parameter slices through the two examples. Nearby orbits also intersect each corresponding zero slice by the same invertible-derivative argument. The tests do not attempt to run the huge global sorting procedure.

The classification uses the canonical-representative option of the question. It gives no short list of connected families, dimension formula for components, or efficient numerical algorithm. See [scope and comparisons](review.md).
