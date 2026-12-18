# Six sharp cubics for binary triangle locality on every face with a forbidden pair

Denis Titov · Independent researcher · [PC-11107](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11107)

## 1. Result

Write the outputs as bits. Independent sources on the three edges join $A,B,C$. A party may use an arbitrary stochastic response to its two incident sources, with independent private randomness. Consider the five-dimensional face of the probability simplex on which
$$
 d=\Pr(A=B=1)=0.
$$
The two atoms with this pair of bits vanish. Relabeling the pair of parties and the two selected output values gives twelve such faces. No permutation symmetry is imposed. The general explicit seven-dimensional characterization in PC-11107 remains open.

On this face use $a_i=\Pr(A=1,C=i)$, $b_i=\Pr(B=1,C=i)$, $c_i=\Pr(C=i)$, $a=a_0+a_1$, $b=b_0+b_1$. The six atom masses are $a_i,b_i,c_i-a_i-b_i$ for $i=0,1$. Assume they are nonnegative and $c_0+c_1=1$. For $j=1-i$ define the following six polynomials.
$$
\begin{aligned}
D_i&=(c_i-a_i-b_i)^2-4a_i b_i+4c_i ab,\\
P_i&=a_i(c_j-a_j)+a_j b_j-c_j ab,\\
R_i&=a_i b_i+b_j(c_i-b_i)-c_i ab.
\end{aligned} \tag{1}
$$

**Theorem 1.** The law is triangle-local exactly when
$$
\boxed{\quad \bigwedge_{i=0,1}
\left[D_i\ge0\ \land\ \big(P_i\ge0\ \lor\ R_i\ge0\big)\right].\quad} \tag{2}
$$
Thus four basic closed sets suffice on each face. Three independent **binary** sources suffice for every passing point. One party can use a private coin. Rational input admits rational source laws and responses by checking at most nine rational candidates, including all degeneracies.

**Theorem 2.** In the relative interior of the face, the Zariski closure of the boundary between local and nonlocal laws is precisely the union of the six irreducible cubic hypersurfaces in (1), in the five-dimensional affine hull. Every finite Boolean combination of polynomial sign tests deciding membership on that face must use polynomials whose product after omission of identically zero restrictions is divisible by all six cubics. In particular the maximum degree three is optimal and at this degree at least six distinct nonconstant tests are necessary. The same degree lower bound holds for a polynomial sign description of the whole triangle set in the observable coordinates.

Section 6 gives necessary tests off the faces. Section 7 gives an independent algorithmic improvement for the whole simplex. Section 8 constructs sufficient certificates near local laws. Only (1)–(2) give the small necessary and sufficient characterization claimed here.

## 2. An exact selector model

Suppose $a,b>0$. Condition on the source shared by $A$ and $B$. The two outputs are conditionally independent, with success probabilities $f,g$ and joint success probability $fg$. Hence $fg=0$ almost surely. Partition this source into an $A$ sector and a $B$ sector, sending each source value to a party that may fire and assigning ties arbitrarily. The probability $t$ of the $A$ sector lies in $[a,1-b]$.

Average the active party's response within its sector, retaining its other input. The sector is independent of the two remaining sources. This averaging preserves the law with $C$, since the inactive party always outputs zero and $C$ never sees the shared source. The two potential active responses $X,Y$ can be sampled together from disjoint sources and private seeds. Thus $X,Y$ are independent bits. They may both be correlated with $C$. The observed bits are
$$
 A=H X,\qquad B=(1-H)Y,\qquad H\sim\operatorname{Bernoulli}(t),\quad H\perp (X,Y,C). \tag{3}
$$
Conversely, given such a joint law, put independent bits $H,X,Y$ on edges $AB,AC,BC$, respectively. Party $C$ uses its conditional law given $(X,Y)$ with arbitrary values on null cells. This proves equivalence even when the original sources were larger.

Write $x_i=a_i/t$, $y_i=b_i/(1-t)$, $x=\sum x_i$ and $y=\sum y_i$. First require the gate bounds
$$
 x_i\le c_i,\qquad y_i\le c_i. \tag{4}
$$
The mass $z_i$ of $X=Y=1,C=i$ can range through
$$
 \max(0,x_i+y_i-c_i)\le z_i\le \min(x_i,y_i).
$$
Indeed the four masses in order $00,01,10,11$ at $C=i$ are $c_i-x_i-y_i+z_i,y_i-z_i,x_i-z_i,z_i$. Independence is exactly $z_0+z_1=xy$. Therefore the sum of the two lower bounds must be at most $xy$ and the sum of the upper bounds at least $xy$. Expanding the maxima and minima, $0\le xy$, $x+y-1\le xy$ and $xy\le x,y$ follow from (4). The remaining four inequalities, multiplied by $t(1-t)$, are
$$
\begin{aligned}
 Q_i(t)&=a_i(1-t)+b_i t-c_i t(1-t)-ab\le0,\\
 U_i(t)&=a_i(1-t)+b_j t-ab\ge0.
\end{aligned} \tag{5}
$$
All these reductions are equivalences.

## 3. Removing the selector

First assume also that $c_0,c_1>0$. Let $\ell_i=a_i/c_i$, $r_i=1-b_i/c_i$, $I_i=[\ell_i,r_i]$, $I=I_0\cap I_1$. Each $I_i$ is nonempty by the given face probabilities. Condition (4) means $t\in I$, and then $a\le t\le1-b$ by summing (4). The key identities are
$$
 4c_i Q_i(t)=(2c_i t-c_i-a_i+b_i)^2-D_i,\quad
 P_i=c_j U_i(\ell_j),\quad R_i=c_i U_i(r_i). \tag{6}
$$
Thus (2) is necessary. A feasible $t$ belongs to $[\ell_j,r_i]$ and an affine function reaches its maximum at an endpoint.

**The endpoints rule out an empty gate.** Suppose $\ell_j>r_i$. Write $u=a_j/c_j$, $v=b_i/c_i$, $w=a_i/c_i$, $s=b_j/c_j$. Then $u+v>1$, $w\le1-v<u$, $s\le1-u<v$. Expansion using $c_i+c_j=1$ gives
$$
\begin{aligned}
 U_i(\ell_j)&=c_i\big[w(1-u-v)+c_j(u-w)(s-v)\big],\\
 U_i(r_i)&=c_j\big[s(1-u-v)+c_i(u-w)(s-v)\big].
\end{aligned}
$$
Both are strictly negative. This contradicts (2). Thus $I$ is nonempty.

**Each upper bound is attainable on $I$.** The disjunction gives a point with $U_i\ge0$ in $[\ell_j,r_i]$. If intersecting this interval with $[\ell_i,r_j]$ cuts off that point, a new endpoint in $I$ has either $x_i=c_i$ or $y_j=c_j$. There $x_i+y_j\ge y$ or $x_i+y_j\ge x$, respectively, so $U_i\ge0$. This also covers a singleton intersection.

**Each lower bound is attainable on $I$.** Equation (6) gives $Q_i\le0$ at the midpoint of $I_i$. If that point is removed by the other interval, the closer endpoint in $I$ satisfies $x_j=c_j$ or $y_j=c_j$. Then $x_j+y_j-c_j\ge0$ and
$$
 x_i+y_i-c_i=x+y-1-(x_j+y_j-c_j)\le xy.
$$
Thus $Q_i\le0$ there.

**One common point suffices.** On $I$,
$$
 Q_0+Q_1=-(t-a)(1-t-b)-ab\le0,\qquad
 U_0+U_1=a(1-t-b)+b(t-a)\ge0.
$$
The two lower feasible intervals are closed, nonempty and cover $I$, so intersect. The same holds for the two upper intervals. At any point with $U_i=0$, $xy=x_i+y_j$ bounds both $x_i+y_i-c_i$ and $x_j+y_j-c_j$ from above by (4). The other upper bound also holds there. Hence a point satisfying both lower bounds already works or can be moved toward a point satisfying both upper bounds until the violated upper bound reaches equality. At that equality all four tests hold. This proves (2).

**Null strata and inactive parties.** If one $c_i$ vanishes, $C$ is constant. The $AB$ law can be produced by a single shared random variable, or by (3) with $t=a$, $X=1$, $Y$ of mean $b/(1-a)$ when $a,b>0$. Both $P_i,R_i$ for each index vanish and the remaining discriminant is $(1-a-b)^2$. If $a=0$ or $b=0$, the two other parties share their needed bit and one uses a conditional response. Each discriminant is a square, and the two endpoint expressions are nonnegative by the face constraints. These cases include deterministic laws.

## 4. A rational construction

In the nondegenerate case try the four endpoints $\ell_i,r_i$, both midpoints, the root of $Q_0/c_0-Q_1/c_1$ and the two roots of the individual affine functions $U_i$. The difference of normalized quadratics is affine. Ignore constant functions and candidates outside $I$.

Indeed each lower test succeeds at one of the listed endpoints or midpoints. If neither of two such witnesses satisfies the other test, the normalized difference has opposite signs there. At its root the two values have the same sign or are zero and their unnormalized sum is nonpositive. Hence both tests hold. If an upper bound still fails, the last step in Section 3 gives a listed affine root. Once $t$ is known, take $z_0$ to be the larger of its lower bound and $xy$ minus the upper bound for $z_1$. Then $z_1=xy-z_0$. Section 2 gives the response of $C$ by division on positive-mass cells. All operations preserve rationality.

## 5. Why all six cubics are forced

Use independent affine coordinates $(a_0,a_1,b_0,b_1,c_0)$. Each polynomial has degree three and is irreducible over the reals. In the invertible coordinates $(a_i,b_i,c_i,a,b)$, $D_i$ is linear in $b$ with leading coefficient $4c_i a$ coprime to its constant term. For $P_i$, take $c_j$ as the fifth coordinate and view the polynomial as linear in $b_i$. Its leading coefficient is $-c_j(a_i+a_j)$. The constant term specializes at $c_j=0$ to $a_j(b_j-a_i)$ and at $a_i=-a_j$ to $a_j(a_j+b_j-c_j)$, neither identically zero. This proves primitivity and hence irreducibility. Interchanging $A,B$ exchanges $P_i$ and $R_j$.

Two interior examples suffice. The entries in the table are in order $(a_0,a_1,b_0,b_1,c_0-a_0-b_0,c_1-a_1-b_1)$, divided by $N$. The triples are multiplied by $N^3$.

| Numerators | $N$ | $(D_0,P_0,R_0)$ | $(D_1,P_1,R_1)$ |
|---|---:|---:|---:|
| $(1,1,1,1,1,11)$ | 16 | $(0,156,36)$ | $(2080,36,156)$ |
| $(12,28,28,7,30,35)$ | 140 | $(329840,0,-9800)$ | $(453740,176400,176400)$ |

In the first example only $D_0$ is active. Varying $a_i=b_i=s$, $c_0=3s$ gives $D_0=3s^2(16s-1)$, which changes sign at $1/16$. In the second only $P_0$ is active and its alternative $R_0$ is strictly negative. Its derivative in $b_0$ at fixed other affine coordinates is $-c_1 a\ne0$. Thus a relatively open smooth patch of each corresponding hypersurface separates the two regions. Swapping the parties $A,B$ and the labels of $C$ supplies the remaining patches. The nonzero entries also show that the six factors are pairwise nonassociate.

Any finite Boolean sign description must have a vanishing test at every point of each patch, after identically zero restrictions are replaced by their truth values. Otherwise all signs would be locally constant. The product of its nonzero tests therefore vanishes on each patch. For each cubic above one can solve for the variable in which it is linear, with nonvanishing leading coefficient on a smaller patch. Substituting the rational graph into the product and clearing denominators gives a polynomial vanishing on an open subset of four-dimensional space. It vanishes identically. Primitivity implies divisibility by the cubic. This argument also proves the asserted Zariski closure, since (2) puts the interior boundary inside the six zero sets. Restricting a putative lower-degree global formula to this face proves the last claim of Theorem 2. The degree statement concerns tests in the observed probabilities or affinely equivalent correlators, with no auxiliary variables.

## 6. Necessary inequalities for arbitrary observed laws

Allow $d>0$ and keep the definitions of $a_i,b_i,c_i,a,b$ as **marginals**, including joint successes. For any triangle-local law,
$$
 D_i\ge -2\sqrt d,\qquad \max(P_i,R_i)\ge-\sqrt d,\qquad
 a_i c_j+b_j c_i-c_i c_j\le d. \tag{7}
$$
These tests are polynomial sign conditions. For $k>0$, $L\ge-k\sqrt d$ means $L\ge0$ or $L^2\le k^2 d$. They apply after every output relabeling. They suffice at $d=0$ by Theorem 1. No sufficiency is asserted at positive $d$.

For the first two tests, condition on the common source as before and suppress the party with the smaller conditional success probability. This is a local operation using the shared source. Its total decrease in the four coordinates $a_i,b_i$ is
$$
 \delta=\mathbb E\min(f,g)\le\mathbb E\sqrt{fg}\le\sqrt d.
$$
The $c_i$ are unchanged. The resulting law satisfies (2). Along the line back to the original marginals all four changing coordinates increase weakly and $0\le a_i,b_i\le c_i$ throughout. Each partial derivative of $D_i$ in these coordinates is at least $-2$. For instance
$$
 \partial_{a_i}D_i=-2(c_i-a_i+b_i-2c_i b)\ge-2,
$$
since $c_i+(1-2c_i)b_i\le1$, and $\partial_{a_j}D_i=4c_i b$. The derivatives of $P_i$ in order $a_i,a_j,b_i,b_j$ are $c_j-a_j-c_j b$, $b_j-a_i-c_j b$, $-c_j a$, $a_j-c_j a$, each at least $-1$. Relabeling gives the same bound for $R_i$. Integrating proves both estimates.

For the last test let $u,v$ be the conditional probabilities of $(A=1,C=i)$ and $(B=1,C=j)$ respectively given the shared source. Then $u\le c_i$, $v\le c_j$ by its independence of $C$. Hence
$$
 u c_j+v c_i-c_i c_j\le uv\le fg.
$$
Average. For example, mix the uniform law on $100,010,001$ with one percent uniform noise over all eight outcomes. Here $d=1/400$ and $D_0<-1/10$, certifying nonlocality at full support. This example illustrates (7) without claiming a record noise threshold.

## 7. A separate simplification of the global elimination procedure

This section is independent of the face proof. It gives a way to convert an existing finite polynomial sign decision for triangle locality into weak tests. It removes the second determinant from [the earlier procedure, #2817, Sections 3–4](https://github.com/DTitovAI/physics-commons-research/blob/a313c6132ccfc06b5c7e8924785d7b811acd8fbc/pc-11107-binary-triangle/proof.md). It still leaves the huge first sign test in that application. The following lemma requires only the correctness of the sign decision used as input.

Let $u$ be the seven raw sign moments after converting each bit to a sign. Write $m_i$ for the means, $C_{ij}$ for the covariances and $T$ for the centered triple moment. This change of coordinates and its inverse are polynomial. Let $K$ denote the compact local set, using the finite support bound given in the statement and in [Rosset, Gisin and Wolfe](https://arxiv.org/abs/1709.00707). A finite list of nonzero rational polynomials $F_k(u)$ and a Boolean rule on their signs are given. Assume the rule decides $K$ at physical inputs with no zero signs. Remove any identically zero tests by substituting their truth values first.

### A path that preserves locality

There is an open cube of local laws in centered coordinates, with all seven magnitudes less than $1/64$. Use two fresh independent fair signs $U_{ij},V_{ij}$ per edge. In the conditional mean at vertex $i$ put the desired $m_i$, one term for each incident $U_{ij}$ of magnitude $\sqrt{|C_{ij}|}$, and one term of magnitude $\sqrt[3]{|T|}$ multiplying the product of its incident $V$ signs. Choose coefficient signs so the products give the desired signs. The absolute sum is less than one. Matched $U$ terms alone survive in the centered pairs, and the product of all three $V$ terms alone survives in the centered triple. This uses the independent edge correction in [PC-4515, Section 4](https://github.com/DTitovAI/physics-commons-research/blob/d7af33236930333f5ca8d28c3247b012a54d9d7c/pc-4515-triangle-boundary/proof.md).

Choose a fixed rational point $q$ in that cube avoiding every zero of the list, with the $F_k$ expressed in centered coordinates. Such a choice takes a finite search. For the product of the transformed polynomials of total degree $D$, take $D+1$ distinct rational points in the interval per coordinate and use the first nonzero product in lexicographic order. Repeated univariate interpolation proves existence. An empty list needs only a constant decision.

For each $u$ define $\Phi_u(t)$ in raw coordinates by the centered data
$$
 m'_i=(1-t)m_i+t m_i^q,\quad
 C'_{ij}=(1-t)^2 C_{ij}+t^2 C_{ij}^q,\quad
 T'=(1-t)^3 T+t^3 T^q. \tag{8}
$$
Run independent copies of the two models and let each party switch independently to the second with probability $t$. Conditional on the two output triples, the new centered expectations are the corresponding convex combinations of the two centered outputs. Products over distinct parties factor with respect to the switches. Taking expectations eliminates all cross terms through order three. Thus (8) is a polynomial path of physical laws for every physical input, and of local laws whenever $u\in K$. The second assertion follows by combining the two source variables on each edge and using private switches.

### Replacing strict signs

Let $W$ be the union over accepted words $\epsilon$ in $\{-1,1\}^m$ of the conjunctions $\epsilon_k F_k\ge0$. It is closed and agrees with the decision when all signs are strict. Expand
$$
 F_k(\Phi_u(t))=\sum_{r=0}^{d_k} A_{kr}(u)t^r,\quad
 M_k=1+\sum_r\|A_{kr}\|_1,\qquad
 t_{kr}=\frac{A_{kr}(u)^2}{2M_k^2}, \tag{9}
$$
where the norm sums absolute monomial coefficients. Take all coefficients, including zeros. Then on the physical simplex
$$
 u\in K\quad\Longleftrightarrow\quad
 \bigwedge_{k,r}\left[\Phi_u(t_{kr})\in W\right]. \tag{10}
$$
This uses only weak polynomial signs, after positive denominators are cleared. Distributing the Boolean operations gives a union of basic closed sets.

Indeed every polynomial along the path is nonzero at $t=1$, so the exceptional times are finite. If $u$ is local, the whole path belongs to $W$ by density in the time interval and closedness, including samples at zero. Conversely if $u$ is nonlocal, the initial part of the path stays nonlocal by compactness. For each $k$ let $r_k$ be the first index with $A_{k r_k}(u)\ne0$. Put $t_*=\min_k t_{k r_k}>0$. Since $|u_i|\le1$, each sample is below $1/2$. On $0<t\le t_*$ the tail after dividing by $t^{r_k}$ is bounded in absolute value by
$$
 M_k t_*\le |A_{k r_k}(u)|^2/(2M_k)<|A_{k r_k}(u)|.
$$
Hence all signs are strict and fixed throughout this interval. The rule rejects near zero, so it rejects at the sampled time $t_*$ as well. This proves (10), even though blindly weakening an accepted word may introduce spurious points at individual times.

For #2817 take the **union over the response tables first**. Switching preserves the local set and need not preserve any given deterministic table. Section 3 of that construction uses order $13^{18}$ before parity splitting. Formula (10) replaces the degree-dependent determinant of order $d^{19}$ per discarded word there. This is a reduction of one elimination step, with no bound on practical running time claimed.

## 8. Certifying points next to a face

The binary model gives a simple starting point for sufficient tests at full support. Here is a quantitative version of the edge correction. It also works for a model obtained in other ways.

Let $X_i$ be the three **conditional sign means** of a known model given the sources. Fix target means $m_i$, set $Y_i=m_i+\lambda_i(X_i-\mathbb E X_i)$ with $0\le\lambda_i\le1$, and suppose $|Y_i|\le1-B_i$ for fixed $B_i>0$. We want to adjust the pair covariances of $Y$ by $\Delta_{ij}$ and its centered triple by $\Theta$. Form the symmetric nonnegative matrix with
$$
 G_{ii}=0,\qquad G_{ij}=\sqrt{|\Delta_{ij}|/(B_i B_j)}\quad(i\ne j).
$$
Allocate fractions $s_{ij}\ge0$ of $B_i$ to the pair signs in Section 7, leaving $d_i=1-\sum_{j\ne i}s_{ij}\ge0$ for the product of the two incident fresh signs. The exact constraints in this construction are
$$
 s_{ij}s_{ji}=G_{ij}^2,\qquad |\Theta|\le\prod_i B_i d_i. \tag{11}
$$
The pair coefficients have magnitudes $B_i s_{ij}$. Scale the triple coefficients down as needed and choose signs for the required products. All mixed terms with the old centered variables vanish. This proves sufficiency. Necessity here concerns only these independent signs with the stated absolute-sum budgets.

For spectral radius $\rho(G)<1$, solve $y_i((I-G)y)_i=1$ for $y>0$. There is exactly one solution. It minimizes the strictly convex function
$$
 \tfrac12 y^\top(I-G)y-\sum_i\log y_i
$$
which diverges at infinity and at finite boundary points. The largest permitted $|\Theta|$ in (11) is
$$
 \frac{B_1 B_2 B_3}{y_1^2 y_2^2 y_3^2}. \tag{12}
$$
Indeed, for any allocation and any nonnegative $w$ the pairwise arithmetic-geometric mean inequality gives $\sum_i d_i w_i^2\le w^\top(I-G)w$. At $w=y$ the right side is three. Applying the arithmetic-geometric mean inequality again gives the upper bound. Taking $s_{ij}=G_{ij}y_j/y_i$ attains it with $d_i=1/y_i^2$. For $\rho(G)>1$ a nonnegative top eigenvector makes the quadratic bound impossible. At equality the same argument forces a zero remainder at some vertex. Take a positive Perron vector on each connected component, using one on isolated vertices. The same ratio formula allocates row sums equal to the component radii, so exactly $\Theta=0$ is possible.

For an example use the first patch in Section 5, signs $2\,\mathrm{bit}-1$, $m_i=\mathbb E X_i$ and a common $\lambda=99/100$. Take $B_i=(1-\lambda)(1-|m_i|)$, which gives $(1/400,1/400,3/800)$. Prescribe positive $\Delta_{12}=B_1B_2/6$, $\Delta_{13}=B_1B_3/6$, $\Delta_{23}=0$. Equal fractions on each edge admit a triple fraction $(1-2/\sqrt6)(1-1/\sqrt6)^2<1/12$. Instead take $s_{12}=s_{13}=1/3$ and $s_{21}=s_{31}=1/2$, with all other allocations zero. This attains the optimal fraction $1/12$ by $y=(\sqrt3,\sqrt2,\sqrt2)$. The accompanying exact replay computes the resulting eight probabilities. The positivity of all eight masses is checked directly. With strict slack the construction also certifies open neighborhoods. For example near the uncorrected shrunken model, shifts of the means and the three pair and one triple corrections all have arbitrarily small costs by continuity.
