# Uniform finite-period rigidity from zero counts and multiplier products

## 1. Result

Let $d\ge2$ and let $U=\mathrm{Rat}_d(\mathbb C)\setminus\mathrm{FL}_d(\mathbb C)$, excluding the flexible Lattès locus. Write $\Psi$ for the map to the space of Möbius conjugacy classes. For $f\in U$ use the $d^n+1$ fixed points of $f^n$ counted with multiplicity. Let
$$
 z_n(f)=\#\{\text{zero multipliers of } f^n\},\qquad
 A_n(f)=\prod_{\mu\ne0}|\mu|,
$$
where the product uses the same list of multipliers and the empty product is 1.

**Theorem.** There are positive integers $K,B$ depending only on $d$ such that, for every $f\in U$,
$$
 \#\Psi\{g\in U:(z_n(g),A_n(g))=(z_n(f),A_n(f)),\ 1\le n\le K\}\le B.
 \tag{1}
$$
Thus $N=\max(K,B)$ answers [PC-13028](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13028) affirmatively. Equality of the unmarked multisets of lengths through $N$ implies all the equalities used in (1). No labelling of cycles is required.

This is the uniform question of [Ji and Xie, Question 1.6](https://arxiv.org/pdf/2205.13258) and [Xie, Question 4.11](https://arxiv.org/pdf/2511.12111#page=10). Ji and Xie, Theorem 1.5, give finiteness using the full length spectrum. We use an algebraic relation on **pairs** of maps that retains less information. The point of a product is that nonvanishing of the product on an algebraic fiber prevents either factor from acquiring any new zero. The zero counts select the correct coefficient even when critical cycles persist. The argument does not require stabilization of the relations equating entire finite length spectra.

## 2. Algebraic data

All varieties below are of finite type over $\mathbb C$. We use that the flexible locus is Zariski closed and the quotient map is algebraic, as recalled in [Ji and Xie, §1.2](https://arxiv.org/pdf/2205.13258#page=2). Put $D_n=d^n+1$ and write
$$
 \prod_{f^n(p)=p}(X-(f^n)'(p))
 =\sum_{i=0}^{D_n}(-1)^i e_{n,i}(f)X^{D_n-i}.
$$
The coefficients are regular functions, $e_{n,0}=1$, and $e_{n,i}(\bar f)=\overline{e_{n,i}(f)}$ for coefficientwise conjugation. Indeed the fixed divisor on the relative projective line is cut out by the nonzero binary form of degree $D_n$ obtained by taking the determinant of the iterate lift and the coordinate column. Locally on the base choose infinity off the divisor and make this polynomial monic. The resulting algebra is finite free of rank $D_n$. On the divisor the relative derivative acts on the tangent line as a scalar function, regular since the iterate is a morphism and the two tangent fibers there agree. The characteristic polynomial of multiplication by this scalar on the finite algebra is the displayed polynomial, also at multiple points by local algebra length. These constructions glue.

The largest $i$ with $e_{n,i}(f)\ne0$ is $r_n(f)=D_n-z_n(f)$. The unsigned elementary-symmetric expression $e_{n,r_n(f)}(f)$ is the product of all nonzero multipliers. We first work on $X=U\times U$ with independent maps $x=(f_1,f_2)$. Record the data
$$
 I_n(x)=\big(r_n(f_1),r_n(f_2),
          e_{n,r_n(f_1)}(f_1)e_{n,r_n(f_2)}(f_2)\big). \tag{2}
$$
On $(f,\bar f)$ the last coordinate is $A_n(f)^2$. The flexible locus is invariant under conjugation, immediately from its elliptic curve description. Keeping both factors independent permits use of complex algebraic fibers.

## 3. Why constant zero counts force rigidity on an algebraic family

**Lemma.** Let an irreducible complex algebraic variety carry an algebraic family $t\mapsto g_t\in U$. If for each $n\ge1$ the number $z_n(g_t)$ is constant on the variety, the family has constant moduli.

Suppose the moduli map is nonconstant. We can restrict to a nonempty smooth open set and make a dominant generically finite base change to mark the distinct critical points. For example split the critical divisor over the function field, take a model of the finite extension and shrink to a smooth open set where the sections are defined, distinct and exhaust the critical points. The parameter space is still irreducible and the moduli map remains nonconstant. Constancy of every $z_n$ persists.

For a fixed $n$, a fixed point of $g_t^n$ with zero multiplier is simple as a fixed point because the derivative of $g_t^n-\mathrm{id}$ in a local coordinate is $-1$. Its cycle contains a critical point by the chain rule. Conversely each periodic critical point of period dividing $n$ contributes its entire cycle to this set. Let $a_j(t)$ count superattracting cycles of **exact** period $j$, irrespective of the number of critical points on a cycle. Thus
$$
 z_n(g_t)=\sum_{j\mid n} j a_j(t).
$$
Induction on $n$ shows that each $a_j(t)$ is constant. At any one parameter there are at most $2d-2$ superattracting cycles since distinct cycles require distinct critical points. Hence there is a **single finite set** $J$ of possible exact periods of periodic critical points throughout this family. Its elements need not be bounded in terms of $d$.

For each marked critical section $c$ and each $j\in J$ the locus $g_t^j(c(t))=c(t)$ is Zariski closed. Remove those loci that are proper. These are only finitely many proper closed sets. On the remaining nonempty open set each critical section is either persistently periodic or never periodic, simultaneously for all periods. This step allows a new critical section to join an existing critical cycle at a special parameter without increasing the cycle count.

Here is the normality argument on this open set. A section $c$ that is never periodic has infinitely many distinct points in its backward orbit over the algebraic closure of the function field. Indeed, choose successive preimages $b_k$ starting at $b_0=c$. If $b_i=b_j$ with $i<j$, then $g^{j-i}(c)=c$ after applying $g^i$ and following the path. A rational identity of periodicity would persist on the base, which was excluded. Mark three distinct points of such a path by a further finite extension, and shrink once more to keep these sections distinct. This takes only finitely many choices for all critical sections. If any forward iterate $g_t^j(c(t))$ with $j\ge1$ meets one of the three sections, following its prescribed number of steps back to $c(t)$ makes $c(t)$ periodic. Thus the iterates omit three moving targets. Locally normalize the targets by a holomorphically varying Möbius map to $0,1,\infty$. Montel's theorem, followed by undoing the normalization, gives normality. A persistently periodic section already has a finite family of iterates.

Apply [DeMarco, *Bifurcations, intersections, and heights*, Theorem 1.1](https://arxiv.org/pdf/1412.2708#page=1) on the resulting smooth quasi-projective base. For each marked point we have an algebraic stable pair. Isotriviality of a pair would imply constant moduli of the map, impossible under our dominant base changes. Therefore every critical section is persistently preperiodic. All maps on this base are postcritically finite. By Thurston rigidity for algebraic families of postcritically finite maps, in the formulation of [Ji and Xie, Theorem 1.3](https://arxiv.org/pdf/2205.13258#page=3), a family with nonconstant moduli must then be flexible Lattès. This contradicts the image lying in $U$ and proves the lemma.

## 4. Uniformity

We prove the following for every closed subvariety $Z\subset X$ by Noetherian induction. There are integers $K_Z,B_Z\ge1$ such that for each $x\in Z$ the set
$$
 \{y\in X:I_n(y)=I_n(x)\ (1\le n\le K_Z)\}
$$
has at most $B_Z$ images under $\pi=\Psi\times\Psi$. Crucially the comparison variable $y$ always ranges over **all** of $X$. The empty case is immediate and finite unions are handled by taking maxima. Assume $Z$ irreducible and nonempty.

For each $n$ and component $i=1,2$ let $r_{n,i}$ be the generic value of $r_n(x_i)$ on $Z$, equivalently the largest index whose coefficient is not identically zero there. Set
$$
 H_n(x)=e_{n,r_{n,1}}(x_1)e_{n,r_{n,2}}(x_2).
$$
This is regular on $X$ and does not vanish identically on $Z$. In $Z\times X$ impose the following **closed** conditions, successively for $n=1,2,\ldots$:
$$
 e_{n,j}(y_i)=0\quad(j>r_{n,i},\ i=1,2),\qquad
 H_n(y)=H_n(x). \tag{3}
$$
For this fixed $Z$ the cumulative closed sets stabilize, say by $k\ge1$, with final set $V$. No nonvanishing tests were used in this descending chain.

For any $x\in Z$ outside the countable union $\bigcup_n\{H_n=0\}$, equations (3) on $V_x$ force $r_n(y_i)=r_{n,i}$ for each $i$ and every $n$. The product is nonzero and the higher coefficients vanish. On each irreducible component of $V_x$ apply the lemma to the two projections. Thus $\pi(V_x)$ is finite.

We detail the passage to a uniform open set. Consider the constructible image
$$
 W=\{(x,\pi(y)):(x,y)\in V\}\subset Z\times(\mathcal M_d\times\mathcal M_d)
$$
by Chevalley's theorem. Decompose it into finitely many irreducible locally closed pieces. Discard the closures in $Z$ of projections of nondominant pieces. For a dominant piece the generic fiber dimension must be zero. Otherwise the fiber dimension theorem supplies a nonempty open subset of $Z$ on which fibers of that piece are positive-dimensional. Such an open set contains a point avoiding every $H_n=0$, since a nonempty open set of an irreducible complex variety cannot be covered by countably many proper closed subvarieties (apply Baire on a smooth open chart). This contradicts finiteness there.

For clarity, each dominant piece with zero-dimensional generic fiber has uniformly bounded fibers over some nonempty open subset. Take a nonempty affine open of $Z$ and cover its inverse image in the piece by finitely many affine opens. On each nonempty chart the extension of function fields is finite. Make its finitely many coordinate algebra generators integral over the base by inverting a nonzero common denominator of their monic equations over the base function field. The chart algebra then becomes a finite module. Its number of module generators bounds the number of distinct fiber points. Intersect these opens and sum the bounds. Doing this for all pieces gives a nonempty open $O\subset Z$ and a uniform finite bound on $\#W_x$ there.

Finally shrink $O$ to avoid the zeros of **only** $H_1,\ldots,H_k$. This still leaves a nonempty Zariski open set. For $x\in O$, equality of (2) through $k$ places $(x,y)$ in $V$ by stabilization, even if future ranks of $x$ drop below their generic values. We use the uniform bound on $W_x$ directly at these points. On the proper closed remainder $Z\setminus O$ invoke the induction hypothesis, recomputing generic ranks there. Taking maxima completes the induction.

Apply this to $Z=X$. Restriction to $x=(f,\bar f), y=(g,\bar g)$ and projection onto the first moduli factor prove (1).

## 5. Scope

This gives existence of a common finite cutoff and a common bound on the number of conjugacy classes. It gives neither the optimal cutoff nor a practical numerical bound. It does not imply uniqueness, or stabilization of equality of the entire length spectra as a relation on pairs. Parabolic multipliers are allowed throughout. Only fixed points of multiplier zero needed the simple-root observation. All base changes and restrictions in §3 are for testing a hypothetical positive-dimensional family, and discard no reference maps from (1).

## 6. An effective search in principle

For fixed $d$ even a common integer can be found by a terminating, potentially very expensive procedure. For $m=1,2,\ldots$ test whether there exist $m+1$ pairwise nonconjugate maps in $U$ with identical $(z_n,A_n)$ through $n=m$. Stop at the first negative answer. The reference itself belongs to its comparison class. Thus this test is the negation of the desired uniform bound for the compressed data. Termination follows from (1).

For precision, each test is a finite first-order sentence over the reals with rational constants, decidable by Tarski's real closed field decision procedure. Complex variables stand for pairs of real variables. Represent lifts by pairs of binary forms with nonzero resultant and test conjugacy by an invertible two-by-two matrix and a polynomial identity up to scale. Compute the fixed divisor for each of the finitely many iterates as in §2. One may quantify a complete factorization into linear forms with repetitions and nonzero overall scalar. Evaluate derivatives in the two usual affine charts at those points, using the same chart for source and target. Test vanishing and compute products of squared moduli by finite case distinctions. These steps require only polynomial relations after clearing denominators on the relevant charts.

For completeness the exclusion of flexible maps is effective too. By [Milnor, *On Lattès Maps*, Lemma 5.5](https://arxiv.org/pdf/math/0402147#page=18) only $d=a^2$ needs a test. Use a nonsingular complex Weierstrass cubic $E:y^2=x^3+Ax+B$, the quotient $p:E\to\mathbb P^1$ by sign given by the $x$ coordinate with $p(O)=\infty$, and a point $b$ with $[2]b=O$. The order-two quotient requires $b=-b$. Ask for some such cubic, $b$ and Möbius map $M$ with
$$
 f(M(p(P)))=M(p([a]P+b))\quad\text{for every }P\in E.
$$
Either sign of $a$ gives the same quotient here. The group operation is given by the chord and tangent formulas, with identity and opposite-point cases included. For this fixed integer $a$ it is a finite algebraic test. This describes exactly the excluded locus in the question. Negate it for each candidate. The decision procedure is a corollary, and no numerical tractability is assumed in the proof.
