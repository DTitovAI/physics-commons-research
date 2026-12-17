# Explicit real series for globally exposed four-variable inequalities

Denis Titov · Independent researcher

## 1. Formula

Use [coordinates (B)](coordinates.md), with rows $M_0=X,M_i=D_i$. Columns of any row are indexed by masks $1,\ldots,15$ with bits $1,2,4,8$ for $A,B,C,D$, respectively. For instance, $X$ in this order is
$$
(1,1,-1,0,-1,-1,1,0,-1,-1,1,1,0,0,0).
$$
For a single example take **$k=256$**. More generally take any integer $k\ge256$. Set
$$
w=(1/k,1/k,k,2048k,\ldots,2048k),\qquad \lambda=1/64 .
$$
My fifteen coefficients, in the indicated order, are
$$
\boxed{\displaystyle c_s=-M_{0s}+
 \sum_{i=1}^{14}\frac{M_{is}}{w_i}
 \sum_{n=1}^{\infty}(Z_{n,i}-Z_{n-1,i}),\qquad 1\le s\le15 .}\tag{1}
$$
$Z_0=0$. Sections 2 and 3 give the rational terms, including all tie rules. The order of summation is part of the formula.

**Theorem.** The series converge. $c(v)=-1$, $c\in K^*$, and $c$ exposes an extreme direction in the following sense. There is an $h_*\in K$ with
$$
\{b\in K^*:b(h_*)=0\}=\mathbb R_{\ge0}c.
$$
Writing $a_i=c(r_i)$, one has
$$
\frac{k}{144}\le a_2\le4k,\quad
\frac{1}{288k}\le a_3\le\frac4k,\qquad
\sum_{i=4}^{14}a_i\le\frac1{512k}.
\tag{2}
$$
In particular $k=256\cdot1024^m$ gives pairwise distinct rays. With a broader range of rational weights the same formula gives a countable complete system together with Shannon inequalities (§8).

The representation in (1) is an ordinary convergent series of individually computable rational terms. No input such as a sharp constant, a choice of a generic direction, a validity oracle or an unknown optimizer occurs in those terms. There is a computable bound on fluctuations (§4). I have **no effective tail bound in the summation index**, no assertion of absolute convergence and no integer generator. This distinction matters for interpreting the construction question and its stricter integer version.

## 2. Rational cuts

Start with $Q_0=\{z\ge0:\sum z_i\le8\}$. At step $n$ intersect $Q_{n-1}$ with one more half-space. For $n=1,2$ respectively take $p=24/k,1/(24k)$ and use the cut
$$
p^2 z_2/w_2+\sum_{i=3}^{14} z_i/w_i\ge p/3 .\tag{3}
$$
For the remainder enumerate $N=1,2,\ldots$, within each $N$ all $N$-row four-column arrays with entries $1,\ldots,N$ in row-major lexicographic order. One array per step. Regard the rows as equiprobable, repetitions allowed.

Here is a purely integer rule to produce the cut. Enclose $\log_2 m$ for each positive count $m$ by
$$
[\ell/N,(\ell+1)/N],\qquad \ell=\lfloor\log_2(m^N)\rfloor
$$
using the highest bit. For each marginal, enclose its entropy by interval arithmetic in $\log_2 N-\sum_m (m/N)\log_2 m$, with one summand per nonempty bin of size $m$. Use the expanded rows $M_i$ on these intervals. Denote the lower endpoint for $X$ by $X^-$ and the upper endpoints for $D_i$ by $D_i^+$. Use
$$
\sum_i D_i^+ z_i/w_i\ge X^- .
$$

Put $Q=\bigcap_n Q_n$. Then
$$
Q=\{z\in Q_0:-X+\sum_i(z_i/w_i)D_i\in K^*\}.\tag{4}
$$
Indeed, (3) is necessary by §6. Every valid vector survives rounding since $z_i/w_i\ge0$. Conversely a strictly negative value persists at some finite rational law by continuity. Duplicate its sample rows an arbitrary number of times, relabeling as needed. The entropy intervals have length at most $2/N$ and the finitely many coefficients are fixed. A cut eventually excludes that vector. Nonnegativity extends to the closure.

The first Matúš family, as recorded in [Dougherty, Freiling and Zeger, (80)](https://arxiv.org/abs/1104.3602), gives
$$
 X\le ((k+1)/2)(D_1+D_2)+D_3/k .
$$
The associated $z$ has sum $2+1/k\le3$. This proves nonemptiness at every step and in the limit.

## 3. The rational recurrence

A list of anchors begins empty. At stage $n$, examine the retained list in order. At the first $j$ for which
$$
Q_n\cap\{z:\|z-A_j\|_\infty\le t_j\}=\varnothing,\qquad
t_j=\lambda\,2^{-3j-6},
$$
erase this anchor and everything after it. If there is no such $j$, keep them all. Append anchors until the list has length $n$. To append entry $j$, let
$$
d_i=\lambda\,2^{-i-1},\qquad
F_j(z)=\sum_\ell z_\ell-\lambda\|z\|_2^2+
\sum_{i<j}d_i\|z-A_i\|_2^2 .
$$
Use the lexicographically first vertex of $Q_n$ having the smallest $F_j$ value. **Output $Z_n=A_n$**.

Everything here is finite rational arithmetic. For either vertex enumeration or the nonemptiness test one can intersect every fourteen independent active hyperplanes and keep feasible intersections. Even a lower-dimensional nonempty bounded polytope has a vertex with fourteen independent active normals in the ambient space. The remaining negative quadratic coefficient of $F_j$ is at least $\lambda/2$, so the vertex minimum is its global minimum on $Q_n$. Appending several anchors in one stage simply repeats the first appended point, since the new cost adds a nonnegative square vanishing there.

An anchor is allowed to lie outside the later polytope. Requiring exact continued feasibility instead of retention within a positive radius would invalidate the stabilization argument.

## 4. Stabilization and a quantitative oscillation bound

While entries before $j$ are fixed, successive choices at $j$ are pairwise more than $t_j$ apart in the sup norm. Each discarded closed cube is disjoint from all later $Q_n$. Partitioning $[0,8]^{14}$ into cells of diameter at most $t_j$ in that norm bounds the number of choices by
$$
B_j=(1+\lceil8/t_j\rceil)^{14}.
$$
Hence the prefix of length $j$ has at most $\prod_{i\le j} B_i$ successive versions after its creation. Each level stabilizes, without an assumed bound on the last change time.

For a currently retained entry put $b_j=F_j(A_j)$. Its earlier entries have not changed since its creation, so $b_j\le F_j(z)$ for all $z\in Q_n$. On the cube every partial derivative of $F_j$ lies in $[1-16\lambda,1]$, by expanding the squares. The retention test provides a point in $Q_n$ at sup distance at most $t_j$ from $A_j$. At creation of the next retained entry this gives
$$
 b_j\le b_{j+1}\le b_j+14t_j ,
$$
using $F_{j+1}(A_j)=b_j$. For $l>j$, $A_l$ belonged to the polytope at creation of $A_j$. Consequently
$$
d_j\|A_l-A_j\|_2^2\le b_l-b_j\le14\sum_{i\ge j}t_i=16t_j ,
\quad \|A_l-A_j\|_2^2\le 2^{-2j-1}.\tag{5}
$$
These estimates compare entries on the same retained list. For $n\ge j$ all outputs with unchanged prefix of length $j$ are within $2^{1-j}$ of one another. Thus the number of successive disjoint fluctuations larger than $2^{1-j}$ is at most $j+\prod_{i\le j}B_i$. The series (1) converge by the Cauchy criterion. Denote $\lim Z_n$ by $z_*$. Each $Z_n$ is created at stage $n$, so $z_*\in Q$ by nesting and closedness.

## 5. A strict supporting functional on the whole dual cone

Use $A_j^\infty$ for the stable entries. Set
$$
F(z)=\sum z_i-\lambda\|z\|_2^2+\sum_{j\ge1}d_j\|z-A_j^\infty\|_2^2.
$$
This is a quadratic polynomial with quadratic term $-(\lambda/2)\|z\|_2^2$. The stage objectives for the last anchor converge to it uniformly on the cube by stabilization and the geometric tail. Since $F_n(Z_n)\le F_n(z)$ for every $z\in Q$, we have $F(z_*)\le F(z)$ there. For $p_*=\nabla F(z_*)$ this gives
$$
3/4\le p_{*,i}\le1,\qquad
p_*\cdot(z-z_*)\ge(\lambda/2)\|z-z_*\|_2^2\quad(z\in Q).\tag{6}
$$
In particular $\xi=p_*\cdot z_*\le3$ by the Matúš competitor. Every valid nonnegative scaled vector of sum greater than eight has strictly larger price. Thus $z_*$ uniquely minimizes the linear price among **all** valid normalized vectors. Also $\sum z_{*,i}\le4$.

Consider
$$
h_*=\xi v+\sum_i p_{*,i}w_i r_i .
$$
Every $b\in K^*$ has the expansion $b=-sX+\sum b_iD_i$, $b_i=b(r_i)\ge0$ by (B). For $s>0$, $(w_i b_i/s)_i$ is a valid scaled vector, so $b(h_*)\ge0$ with equality precisely for $b=sc$. For $s\le0$, positivity of the fourteen prices makes the value strictly positive for nonzero $b$, since $\xi>0$ by (3). Bipolarity puts $h_*$ in $K$ and proves the asserted exposure. In particular in any decomposition of $c$ into two valid vectors both vanish on $h_*$ and hence are nonnegative multiples of $c$. This includes decompositions involving Shannon terms. Finally $c(v)=-1$ separates it from $P^*$.

## 6. Two independent scale tests

For the standard min/max example take $C$ a fair bit, $D$ independent with $\Pr(D=0)=p$, $A=\max(C,D)$ and $B=\min(C,D)$. Then $D_1=D_4=D_7=0$. With $H_2$ binary entropy, conditioning on $B=0$ gives
$$
X=H_2(p/2)-\tfrac{1+p}2 H_2(p/(1+p)),\qquad
D_2=\tfrac{1+p}2 H_2(p/(1+p))-\tfrac12 H_2(p).
$$
On $0\le p\le1/8$ the derivative of $X$ is $\tfrac12\log_2((2-p)/(1+p))\ge1/3$, since $(5/3)^3>4$. Moreover
$$
D_2=\frac1{\ln 2}\sum_{j\ge1}\frac{p^{2j}}{(2j)(2j-1)}\le p^2,
$$
as the positive coefficients sum to one at $p=1$ by continuity. All other $D_i\le1$ for binary variables. This proves (3). The distribution is also used in [Csirmaz, §3](https://arxiv.org/abs/2612.21228) with a different parameter.

For $a_i=z_{*,i}/w_i$ we have $a_2\le4k$ and $\sum_{i\ge3}a_i\le4/k$. At $p=24/k$ the inequality requires $8/k\le(24/k)^2a_2+4/k$. At $p=1/(24k)$ the contribution from $a_2$ is at most $1/(144k)$, so $\sum_{i\ge3}a_i\ge1/(144k)$. Since $\sum_{i\ge4}a_i\le1/(512k)$ these imply (2).

## 7. What is explicit

For fixed $k$ even a coarse complexity estimate is possible. The terms can be generated in polynomial time in the **index** $n$ (in unary). Array size $N$ is at most $n$, and $m^N$ has $O(n\log(n+1))$ bits. Marginal intervals have denominators dividing $N^2$, with $O(\log(n+1))$-bit numerators after absorbing constants depending on $k$. Determinants of fixed order therefore give vertices of $Q_n$ of $O(\log(n+1))$ bits per entry, also bounding the individual summands. Testing a retention cube adds only $O(n)$-bit data. Enumerating fourteen-row subsets, comparing polynomially many rational costs involving at most $n$ terms, and repeating from stage one all cost polynomial time in $n$. This estimate says nothing about the time to achieve a required accuracy.

For example the first cut makes $Z_1$ the axis point with $Z_{1,2}=1/72$ and all other coordinates zero. Every step of (1) uses integer powers, rational operations and comparisons, with a finite rule independent of $K$. A finite output usually violates later inequalities. Only the infinite series carries the theorem. The estimates on oscillation do not identify a last change. Reading “explicit” as requiring a certified arbitrary-precision evaluation algorithm would impose a further requirement unsatisfied here.

## 8. Completeness extension

Keep the construction but omit both initial cuts, take all positive rational fourteen-tuples of weights with $\sum_{i=1}^3 w_i\le3$, all rational $0<\lambda\le1/64$, and all permutations. The $k=1$ Matúš inequality supplies the competitor, and $\xi>0$ follows from violation of Ingleton by the min/max example. The argument through §5 is unchanged.

Let $h\in P\setminus K$. It violates one Ingleton inequality, since the four-variable cone satisfying all six is generated by representable vectors [Matúš and Csirmaz, §6](https://arxiv.org/abs/1310.5957). Use that orientation, so $X(h)>0$. A strict separator in $K^*$ has negative evaluation on $v$ by (B), hence normalizes to $-X+\sum a_iD_i$ with $a_i\ge0$. Pick positive rationals $q_i>D_i(h)$ so close that $q\cdot a<X(h)$. Set $w=\rho q$ with rational $\rho>0$ small enough that the weight restriction holds and $\rho q\cdot a\le 3$. Choose rational $\lambda$ small enough that $q\cdot a<(1-16\lambda)X(h)$. If $a^*$ is the constructed correction for this choice, then
$$
(1-16\lambda)\rho\, D(h)\cdot a^*
\le p_*\cdot (w_i a_i^*)_i
\le p_*\cdot(w_i a_i)_i
\le\rho q\cdot a .
$$
Thus (1) at these parameters separates $h$. This proves completeness at the level of exact real inequalities. It gives no decision procedure for membership.

A uniform effective error bound for all those series would have a substantial extra consequence. It would allow Hausdorff approximation of the normalized body to any prescribed tolerance. Indeed normalized Shannon profiles have coordinates in $[0,1]$. Approximate each separating row to $\ell^1$ error $\eta$, allow slack $\eta$, and intersect these rational relaxations successively, refining the earlier rows as well. The nested outer polytopes converge to the normalized body by compactness and completeness. For inner information use the dense normalized profiles of nonconstant rational tables by continuity and the definition of the cone closure. Dovetail the search for a finite outer stage and a finite collection of such profiles so each outer vertex has sup distance strictly below the tolerance to some profile. These strict tests can be certified by rational logarithm intervals. The search terminates by compactness. Convexity extends the bound to the entire outer polytope. This explains the distinction between a bound on the number of fluctuations and an effective tail estimate.

## 9. A finite obstruction independent of how the series are interpreted

Consider the explicit rational polymatroid
$$
u_k=3v+\sum_i w_i r_i,\qquad \widehat u_k=u_k/H(u_k),\qquad H(h)=h(ABCD).
$$
Every globally valid row cutting off this point has negative evaluation on $v$. Normalize it to $-1$ there. Its scaled cost is below 3, so the proof of (2) applies verbatim. Thus **no one valid inequality can exclude two of these test profiles with indices separated by a factor of at least 1024**.

More quantitatively $H(u_k)=12+2/k+30721k\le30722k$. The Matúš row used in §2 has $\ell^1$ norm at most $10+4(k+1)+4/k\le5k$ in entropy coordinates. Its value on $u_k$ is $-1+1/k$. By dual norms
$$
 \operatorname{dist}_\infty(\widehat u_k,K)\ge
 \frac{1-1/k}{5k\cdot30722k}>\frac{1}{160000 k^2}.
$$
If a finite catalogue of valid inequalities added to Shannon has every surviving normalized profile at distance at most $\epsilon$ from $K$, its size is at least
$$
 \#\{m\ge0:160000\epsilon(256\cdot1024^m)^2\le1\}.
$$
Indeed every test in that set must be cut off, and each row excludes at most one. This gives a logarithmic lower bound on the number of rows for a prescribed error. No claim of optimality is made.
