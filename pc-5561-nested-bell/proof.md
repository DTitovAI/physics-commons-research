# A five-party Bell facet outside local orthogonality

## Result

The answer to [PC-5561](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5561) is **no**. For each odd $n\ge5$ we give a Bell score $F$ with two binary settings per party. It has the following properties.

* On deterministic strategies $F$ takes both 0 and 1. The upper inequality $F\le1$ is a facet of the full local polytope.
* In quantum theory $0\le F\le1$, for arbitrary dimensions and general binary measurements.
* There are normalized nonsignaling behaviors with scores $4/3$ and $-1/3$. The first shows properness. The second precludes every representation of the upper inequality by a local orthogonality (LO) clique, modulo the affine identities and positive scaling.
* A different nonsignaling behavior satisfies **all** single-copy LO inequalities and violates $F\le1$.

The five-party example alone suffices. The proof uses the three-party Guess Your Neighbor's Input (GYNI) score of [Almeida et al.](https://arxiv.org/abs/1003.3844). The new step is to insert a pair of binary Bell functionals of the same inner parties and prove that this preserves the facet. The inner functionals can be quantum effects without being events of a classical wiring.

## 1. Coordinates and the construction

Write a deterministic response as a pair of bits for each party, one per setting. With bits denoting the indicators of output 1, the real vector space of Bell functionals including constants, restricted to deterministic words, is
$$
 V_n=\bigotimes_{j=1}^n \operatorname{span}\{1,a_{j0},a_{j1}\}.
$$
The $3^n$ monomials are independent as functions on all words. On a normalized nonsignaling table a monomial is the marginal probability of all indicated outcomes being 1. Inclusion-exclusion recovers all joint probabilities. Thus deterministic evaluation determines the functional on the entire nonsignaling affine space. The local affine dimension is $3^n-1$. For a nonconstant Boolean score $X\in V_n$, the upper bound is a facet exactly when all functionals vanishing wherever $X=1$ are multiples of $1-X$.

Start with two scores $X=a_{10}$ and $Y=a_{11}$ on one party. Append two new parties with response bits $(b,d)$ and $(c,e)$ for settings 0 and 1 respectively. Put
$$
 p=(1-b)(1-c),\qquad q=d(1-e),\qquad r=be,\qquad s=(1-d)c.
$$
Use the recursion
$$
 \begin{aligned}
 T(X,Y)&=(1-X)p+Xq+(1-Y)r+Ys,\\
 (X,Y)&\longleftarrow (T(X,Y),T(1-X,1-Y)).
 \end{aligned} \tag{1}
$$
Both right sides use the old pair. Each displayed product couples disjoint groups. It means multiplication of the corresponding formal indicator polynomials and then **linear evaluation** on the joint table, even when the parties are correlated. In particular no term calls for two settings at one party.

The first new $X$ is
$$
 G=P(000|000)+P(110|011)+P(011|101)+P(101|110).
$$
Its companion $G'$ flips the first output in each summand. For five parties take $F=T(G,G')$ with $p,q,r,s$ now on parties four and five. In general take the first score after $(n-1)/2$ steps.

Every one of $p,q$ conflicts with each of $r,s$ at a shared setting with opposite outputs. The possible patterns are none, any singleton, or either double $pq$ or $rs$. For instance in order $(b,d,c,e)$, the words $0000,1100,1001,0010$ isolate $p,q,r,s$ respectively. The double words are $0100,1011$, and $1000,0111$ give none. Both new scores are Boolean whenever the inputs are Boolean. For every inner word the double patterns give two ones and the empty pattern gives two zeros.

## 2. Quantum bound

For projective measurements the four outer events are projections. In (1), if the inner pair consists of projections commuting with the new parties, each summand is a projection. Within each pair of summands orthogonality comes from the complementary inner projections. Across pairs it comes from the outer conflict. Hence the sum is a projection. This works for the companion as well, without assuming that the two inner projections commute. Induction proves the claim.

For binary POVMs one can dilate all settings at each party with a common initial ancillary state. For an effect $E$ the block matrix with diagonal $E,I-E$ and both off-diagonal blocks $\sqrt{E(I-E)}$ is a projection with compression $E$. Use the corresponding matrix for each setting and a separate ancillary qubit per party. Compression preserves each term since it involves at most one effect per party. The same reasoning works for commuting laboratories by functional calculus and separate ancillary factors. Thus both endpoints are quantum bounds, attained by local strategies.

## 3. The facet argument

For a Boolean score $X$ on an inner block, let
$$
 D_i(X)=\{f\in V_n:f=0\text{ on }X=i\},\qquad
 U(X)=D_0(X)+D_1(X).
$$
In particular $1,X\in U(X)$. We use the condition
$$
                   U(X)\cap U(Y)=\mathbb R\,1. \tag{2}
$$
For the initial pair of distinct settings of one party, $U(X)=\operatorname{span}\{1,X\}$ and likewise for $Y$. This follows by varying the other bit on either fiber.

**Lemma.** If $X,Y$ are nonconstant Boolean scores satisfying (2), then $T(X,Y)\le1$ is a facet. The new pair in (1) satisfies (2) again.

**Proof.** Let $f$ be any Bell functional vanishing on all deterministic words where $T=1$. Write $W=\operatorname{span}\{1,b,d\}\otimes\operatorname{span}\{1,c,e\}$ for the nine-dimensional outer space. For a fixed outer word in $p$ or $q$, the inner slice of $f$ belongs to $U(X)$, since it vanishes on one of the two fibers, or on both at the double hit. In $r$ or $s$ it belongs to $U(Y)$.

In $W$, the functions vanishing on the union of the $r,s$ events are exactly $\operatorname{span}\{p,q\}$. Indeed the evaluation vectors on $r$ span a product of two planes, and those on $s$ span another product of two planes. At each site these two planes are distinct since they fix different settings. Their intersections are lines. The two product spaces intersect in the product of the lines, as seen using bases adapted to the plane intersections. Thus the union spans dimension $4+4-1=7$, leaving two dimensions. The independent functions $p,q$ vanish there. Exchanging the roles of the pairs gives the analogous statement for $p,q$. A function vanishing on all four events is zero by the singleton words.

Choose a basis of the inner space starting with $1$, followed by separate complements of the constants in $U(X)$ and $U(Y)$, then complete arbitrarily. This is possible by (2). Expand $f$ in this basis with coefficients in $W$. The remaining basis directions vanish on all four events. Each nonconstant $U(X)$ direction has coefficient in the span of $p,q$ and vanishes on the double $pq$, hence has coefficient proportional to $p-q$. The $U(Y)$ directions have the analogous property. Consequently
$$
           f=w+u(p-q)+v(r-s),\qquad w\in W.
$$
At a fixed $p$-only word, vanishing forces $u$ to be constant on $X=0$. A $q$-only word gives constancy on $X=1$. Likewise $v$ is a function of $Y$ alone. Absorbing constants into $w$ yields
$$
            f=w+\alpha X(p-q)+\beta Y(r-s).
$$
Now $w$ vanishes on all of $p$ and $r$, including the double hits. It equals $\alpha$ on the $q$-only words and $\beta$ on the $s$-only words.

For clarity, setting $b=0$ gives $w=c\,L(d)$ and setting $b=1$ gives $w=(1-e)M(d)$, since $w$ is affine in $(c,e)$ with no $ce$ term. The difference is independent of $d$ because there is no $bd$ term. Taking $c=e=0$ and then $c=e=1$ makes $M$ and $L$ constants. The $q$-only words $1100$ and $0110$ give $M=L=\alpha$, and $0010$ gives $L=\beta$. Hence
$$
           w=\alpha(1-p-r),\qquad f=\alpha(1-T).
$$
This proves the facet assertion. Complementing both inner scores preserves their $U$ spaces, so the same conclusion holds for $T'=T(1-X,1-Y)$.

To close the induction, a function in $U(T)$ is constant on $T=0$ since $D_1(T)$ is spanned by $1-T$. A function in the intersection with $U(T')$ is therefore constant on both zero sets, with the same value because they meet at the empty pattern. Together the zero sets cover all words except the two double patterns. Subtract the constant. For fixed inner word and fixed $(c,e)$, the remaining affine function of $(b,d)$ is supported at most at one corner of the square, because the two double patterns have different $(c,e)$. An affine function zero at three corners vanishes everywhere. This proves (2) for the new pair. $\square$

The resulting facets involve every party. Singletons of the new block recover each previous score or its complement. With the other new party fixed suitably, changing a bit of either new party can switch between a singleton and the empty pattern.

## 4. Nonsignaling witnesses and exclusion of all clique representations

Here is an explicit three-party box. An input and an output triple are each read as a binary integer with the first party most significant. Each row lists the three equally likely outputs, with repetitions counted.
$$
\begin{array}{c|ccc}
 xyz &\multicolumn{3}{c}{\text{outputs}}\\\hline
0&0&3&5\\
1&0&3&4\\
2&1&2&7\\
3&0&3&6\\
4&3&4&5\\
5&3&4&4\\
6&3&5&6\\
7&3&4&6
\end{array}
$$
Deleting any one output leaves the same multiset in the two rows differing only in that party's input. This verifies nonsignaling and can also be checked by the 12 exact comparisons in [check.py](check.py). Each winning GYNI event has probability $1/3$.

Append local deterministic parties with $q$ alone to preserve $X$, or $p$ alone to obtain $1-X$. Thus for five parties we obtain $4/3$ and $-1/3$. For every further pair append a $q$-only word to preserve either value. Both extensions are nonsignaling.

If a clique with event sum $C$ represented the facet, we would have $1-F=\lambda(1-C)$ on the normalized nonsignaling affine space for some $\lambda>0$. At deterministic words a clique has sum either zero or one. At a deterministic zero of $F$ the identity forces $\lambda=1$. Then $F=C$ on the entire affine space, contradicting the negative value on a nonnegative nonsignaling table.

There is also a separation from the simultaneous single-copy requirements. Average all $M$ saturating deterministic words with equal weight to get $L$. Any clique tight at $L$ is tight on the whole facet, so it is an affine identity or defines the same oriented facet. The latter possibility was just excluded. Every other clique has slack at least $1/M$. Mix $L$ with weight $\delta=1/(2M\,4^n)$ of the above high-score table, using weights $1-\delta,\delta$. A clique contains at most $4^n$ events, each of probability at most one, so no clique bound is exceeded. The score is $1+\delta/3$. This argument concerns one copy. It gives no assertion about LO under arbitrary tensor powers or about bipartite facets.

## 5. Checks

For the five-party instance [check.py](check.py) expands all coefficients as elementary joint events. It independently evaluates all 1,024 deterministic strategies, checks the witness marginals, and computes rank over a finite field in homogeneous coordinates. Rank 242 modulo two proves at least that rank over the reals, and the equality gives the matching upper bound. The analytic proof stands independently of these calculations. The [source comparison](review.md) specifies the scope of the claim.
