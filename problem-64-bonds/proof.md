# High-temperature invariant rotor correlations and interaction coefficients

Denis Titov · Independent researcher

This file supplies the reference estimates and the complete-graph proof. The [one-cycle theorem](cycle.md) extends Theorem B through order $k+3$. The [arbitrary-network theorem](bonds.md) covers all powers of two individual bonds at small total coupling, with no restrictions on their relative strength. Each supplement uses the reference estimates independently.

## 1. Results

Fix $m\ge2$ sites and spin dimension $n\ge3$. Use independent uniform probability on unit spheres in $\mathbb R^n$ as reference, let $X_{ij}=\sigma_i\cdot\sigma_j$, and give the system density proportional to $\exp(\sum_e K_e X_e)$ over unordered distinct pairs. An observable here is a polynomial in all the $X_e$ with nonnegative coefficients, with no degree restriction. A constant self-pair can be dropped.

**Theorem A.** Given $0<l\le L<\infty$, there is a $\beta_0(m,n,l,L)>0$ such that if $K_e=\beta J_e$, $l\le J_e\le L$ for every pair, and $0<\beta<\beta_0$, any two nonconstant observables have strictly positive covariance. The **same** interval works simultaneously for all such polynomials, including overlapping supports. This covers every fixed complete positive weighting, with no assertion that the interval survives $l\downarrow0$.

**Theorem B.** On arbitrary supports the unnormalized covariance of two monomials has nonnegative multivariate Taylor coefficients for every interaction multigraph consisting of a simple forest with any one edge allowed arbitrary multiplicity. If the product of the monomials has $2k$ odd vertices, this includes every coefficient through order $k+2$. The variables of the two observables themselves may form arbitrary multigraphs.

**Theorem C.** Suppose a connected component of the first monomial and one of the second share at least two vertices. There exists $\epsilon(m,n)>0$ such that for all $K_e\ge0$ with $\sum K_e<\epsilon$, the covariance is nonnegative. It is strictly positive exactly when each positive-coupling component contains an even number of odd vertices of the product, including the condition on isolated vertices. This includes a common edge, and permits arbitrarily different coupling scales and zero interactions.

These are partial results in the positive direction of invariant GKS2. I find no negative example for Problem 64. No temperature threshold is estimated numerically. Throughout, component intersections for a monomial refer to the graph formed by its positive edge multiplicities.

## 2. The reference integral

A multigraph $A$ denotes both its edge multiplicities and the monomial $X^A$. Write $\partial A$ for its odd vertices and $M(A)=\mathbb E_0 X^A$. Call a graph even when this boundary is empty, allowing disconnected graphs. The moment vanishes unless $A$ is even, by individual spin flips. When even, it is positive. Expand in components. Every surviving term is positive, and choosing coordinate one everywhere gives at least $n^{-|A|}$ by Jensen at the vertices. Here $|A|$ counts edges with multiplicity.

With two distinct spins held fixed and all others integrated out, the result is a polynomial in their dot product $t$ with nonnegative coefficients. Indeed integrating $2d$ legs at a spin sums over pairings of its neighboring vectors with common factor
$$
[n(n+2)\cdots(n+2d-2)]^{-1}.
$$
This follows by radial decomposition of a standard Gaussian and the Gaussian pairing identity. An odd number of legs gives zero. A self-pair equals one. It follows that identifying any two vertices can only increase a reference moment. The value at $t=1$ dominates the average. In particular
$$M(G+H)\ge M(G)M(H)$$
by starting with disjoint copies and identifying. This is the independent-spin inequality used below.

For even $G$ the two-spin polynomial is even. Put $\mu=1/n$ and define
$$
d_G(x,y)=M(G+2xy)/M(G)-\mu .
$$
It is zero for distinct components, by rotational invariance, and strictly positive for a connected pair. In the latter case there are two edge-disjoint paths between the vertices, for instance by splitting an Euler tour and shortening walks. Pair along both paths and close the remaining even graph, yielding a positive coefficient of a positive even power of $t$ (other open lines may also reach the endpoints). Thus the covariance of the polynomial with $t^2$ is positive by the independent-copy formula for two increasing functions of $t^2$.

**Uniform version.** There is a number $\delta(m,n)>0$ below all these strictly positive $d_G$. Suppose a sequence contradicts this. Pass to a subsequence fixing the queried vertices and the edge support, and making each multiplicity either constant or divergent with fixed parity. From the divergent edges take their largest even parts $D$. The remaining fixed graph $F$ is even. Normalize by $M(D)$. Under the probability density $X^D/M(D)$, each divergent edge has $|t|\to1$ in probability. Indeed its other-edge conditional polynomial is even with nonnegative coefficients, so reweighting the single-bond density $|t|^{D_e}$ by that polynomial can only increase the expectation of $t^2$. The single-bond expectation is $(D_e+1)/(D_e+n)$ by the sphere moments. This argument permits simultaneous divergence at unrelated rates.

In each component of the divergent graph the spins therefore approach one common unit vector up to individual signs, in probability by the triangle inequality along finite paths. Representatives from different components, including isolated sites, are independent uniform spins at every step. In both $X^F$ and $X^F X_{xy}^2$ the signs cancel because every degree is even. The expectations converge to the corresponding moments with these components contracted, by boundedness and continuity. The contracted denominator is positive and the endpoints are either identified (giving limit $1-\mu$) or remain connected. Both alternatives contradict convergence to zero. If nothing diverges the sequence was already constant.

**Uniform gain for two shared vertices.** Suppose even $G,H$ each connect $x$ to $y$. Then
$$
 M(G+H)\ge(1+c) M(G)M(H),\qquad c=c(m,n)>0.             \tag{1}
$$
First identify only $x,y$ and use the two even conditional polynomials $g,h$ with nonnegative coefficients. Write $Y=t^2$. For integers $p,q\ge1$,
$$
\frac{\mathbb E Y^{p+q}}{\mathbb E Y^p\,\mathbb E Y^q}
\ge\frac{\mathbb E Y^2}{(\mathbb E Y)^2}=\frac{3n}{n+2},
$$
since the adjacent moment ratios of $Y$ are increasing by Cauchy–Schwarz, so the quotient on the left is increasing separately in $p,q$. In each normalized polynomial measure the fraction of integrated mass from positive powers is at least $\delta$, since the increase in the mean of $Y$ is at least $\delta$ and each such power can increase it by at most one. Thus $c=(3n/(n+2)-1)\delta^2$ works. Further identifications preserve the lower bound.

## 3. Interaction coefficients

Write $Z_A(K)=\mathbb E_0[X^A\exp(\sum K_eX_e)]$ and
$$D=Z_{A+B} Z_0-Z_A Z_B.$$
Its sign is the covariance sign. Label the individual copies of interaction edges in $R$. The coefficient of $K^R/\prod_e R_e!$ is
$$
D_R=\sum_{T\subseteq R}\left[M(A+B+T)M(R\setminus T)-M(A+T)M(B+R\setminus T)\right].       \tag{2}
$$
It vanishes unless $\partial R=\partial(A+B)$. On a simple forest there is at most one assignment to the negative term with both factors even, since a forest has no nonempty even subset. The positive term has all edges in $T$ when the boundary is correct. Identification proves the sign, including $R$ empty.

Suppose the simple support is a forest with only $e=xy$ repeated, say $r$ times. Every other edge is a bridge with its assignment forced in each sum by the parity on one side of its cut. In the positive term all bridges go to the first factor. If the negative term has a feasible assignment write $G,H$ for $A,B$ with their assigned bridges. Let $g,h$ be their conditional polynomials given the spins at $x,y$. For $j$ copies of $e$ in the first factor, take separate copies of the vertices shared between $G,H$ except for the two endpoints. The identification inequality gives
$$
 M(G+H+je)\ge \int g(t)h(t)t^j\,d\nu(t),
$$
where $\nu$ is the law of one independent dot product. This comparison is of unconditional moments by identification, so it also holds when $j$ is odd. The negative terms factor exactly. Summing the binomial expansion over all assignments of the copies of $e$, then symmetrizing, gives
$$
 D_R\ge\frac12\int (g(u)-g(v))(h(u)-h(v))(u+v)^r\,d\nu(u)d\nu(v)\ge0.
$$
Indeed each $u^p-v^p$ expands with nonnegative coefficients in $u+v,u-v$, with odd exponents of $u-v$. Their product has even difference powers. Odd sum powers integrate to zero under simultaneous sign reversal. Terms with even sum powers are nonnegative pointwise.

Deleting a cycle of length at least three, or deleting a pair of copies at each of two distinct repeated edges, preserves the boundary and leaves at least $k=|\partial(A+B)|/2$ edges. Thus through degree $k+2$ the cases just proved exhaust all nonzero coefficients. This proves Theorem B.

## 4. A common scale for the Taylor expansion

Drop the parity bits of $A$ and $B$ separately to get even multiplicities $A_0,B_0$. Set $W=M(A_0+B_0)>0$ and $d=\binom m2$. For all $R$,
$$
 |D_R|\le2^{|R|+1}W,\qquad
 M(A+B+R)\ge W n^{-(2d+|R|)}
 \quad\text{if }\partial R=\partial(A+B).                 \tag{3}
$$
For the first bound use absolute values, $|X_e|\le1$ and $M(A_0)M(B_0)\le W$. For the second, the leftover even graph has at most $2d+|R|$ edges, so apply identification and the coordinate-one bound. Importantly, all errors are measured against the same $W$, however small it becomes.

For a forest $R$ of the correct boundary, if there is no feasible negative assignment, then $D_R=M(A+B+R)$. If a feasible assignment gives even graphs $G,H$ sharing a connected pair, (1) gives $D_R\ge c M(A+B+R)/(1+c)$. Both are uniform gains on scale $W$ for bounded $|R|$.

## 5. A strict coefficient for complete positive interactions

Assume each input monomial is nonconstant. We find an order $s\le k+2$ with $D_R\ge c_0(m,n) W$ for at least one $R$ of that order, except for disjoint even inputs treated separately in Section 6. Theorem B controls every term through this order.

* If $\partial A,\partial B$ intersect, take any perfect matching on $\partial(A+B)$, including the empty matching. The negative assignment misses the shared odd vertex, so is impossible.
* If both boundaries are nonempty and disjoint, take a matching on their union with one edge across the two sets, pairing the remaining vertices arbitrarily. Such an edge cannot be assigned to either side of the negative term.
* Otherwise exchange inputs if needed so $A$ is even. Take a matching $R_0$ on $\partial B$, and put $H=B+R_0$. The forced negative assignment puts the matching with $B$. If a component of $A$ shares two vertices with a component of $H$, use (1).
* If two nontrivial components share exactly one vertex $z$, choose $u\ne z$ in that component of $A$ and $v\ne z$ in that of $H$. Then $u,v$ are disconnected in $A$ separately and in $H$ separately. In particular $uv$ is outside the matching, and no path of the matching joins $u,v$. Use $R=R_0+2uv$. Both copies must be assigned together in each feasible split. With $Q=A+H$, (2) becomes
$$
 D_R=M(Q+2uv)+\mu M(Q)-2\mu M(A)M(H)
 \ge \delta M(Q),
$$
since $u,v$ are connected in $Q$. Now apply (3) to $R_0$.
* Finally suppose the sets of incident vertices of $A$ and $H$ are disjoint and $\partial B$ is nonempty. Replace one matching edge $xy$ by a path $x,u,v,y$ through two distinct vertices in one nontrivial component of $A$. This interaction is a forest of size $k+2$. All its edges are forced to $B$, giving a connected pair shared with $A$.

These constructions only need the indicated positive edges. Completeness ensures their availability simultaneously for every choice of observables.

## 6. Disjoint even inputs

Here $k=0$. The first signal has order **four** under the positive complete-graph hypothesis. Any interaction multigraph with nonzero coefficient must be even. If it meets the incident vertices of $A$ in at most one vertex, integration of $A$ gives the constant $M(A)$ by rotational invariance, so the coefficient is zero. This follows also by restricting the interactions to the support of $R$ in the generating function. The same holds for $B$. Thus at order at most four there must be exactly two sites $u,v$ in the first group and two $x,y$ in the second, each of degree two. All earlier orders vanish.

Write $a$ for the normalized expectation of $X_{uv}^2$ under $A$, $b$ for that of $X_{xy}^2$ under $B$. Both are at least $\mu$ by Section 2. These normalized integrals need no probabilistic interpretation on all spins. Their two-spin marginals are nonnegative and rotationally invariant. The table gives $D_R/[M(A)M(B)]$. The independent moments are positive by Section 2. We use (3) to compare this normalization with $W$ at the end.

| Interaction | Normalized coefficient |
|---|---|
| two doubled edges internal to the two groups | $0$ |
| four-cycle with $uv,xy$ internal | $(a-\mu)(b-\mu)/n$ |
| alternating four-cycle | $(n-2)(a-\mu)(b-\mu)/(n(n-1)(n+2))$ |
| two doubled cross edges | $2(a-\mu)(b-\mu)/((n-1)(n+2))$ |

Here is a derivation. In formulas for dot products let the same letters denote the unit vectors. For a simple four-cycle the only even subsets are the full set and the empty set. Thus apply the mixed difference at $a,b$ and $\mu,\mu$ to the normalized expectation of its product. For the internal-edge cycle this expectation is $ab/n$, by averaging the relative orientation of the pairs. For the alternating cycle use the conditional second moment of $y$ at given $x$,
$$
 \mathbb E[yy^\top\mid x]=P(b)xx^\top+\frac{1-b}{n-1}I,
 \qquad P(b)=\frac{nb-1}{n-1}.
$$
This follows by rotations fixing $x$, trace one and the specified second moment. Since $\mathbb E_x (u\cdot x)^2(v\cdot x)^2=(1+2(u\cdot v)^2)/(n(n+2))$, the expression before differencing is
$$
 P(b)\frac{1+2a}{n(n+2)}+\frac{(1-b)a}{n(n-1)} .
$$
For two doubled cross edges the analogous expression has $1-b$ in place of $(1-b)a$ in the last numerator. In (2) the two proper nonempty even subsets give cancelling terms, by uniform one-site marginals. The result is the expression minus $\mu^2$. Internal double edges give independence. This proves the table.

Choose $u,v$ connected within $A$ and $x,y$ connected within $B$. For the internal-edge cycle the coefficient is at least $\delta^2 M(A+B)/n$. The disjointness gives $M(A+B)=M(A)M(B)$, so (3) yields the required uniform strict gain.

## 7. Controlling all higher orders

Take the order $s$ in Sections 5 and 6. Its strict coefficient contributes at least $c_0 W(\beta l)^s/s!$ for a positive constant depending only on $m,n$ (take the minimum over the bounded orders and the displayed gains). All terms through $s$ are nonnegative. For $0<\beta\le1$ the absolute tail is at most
$$
 2W\sum_{j>s}(2dL\beta)^j/j!\le2W e^{2dL}\beta^{s+1}.
$$
There are only finitely many possible $s$, so one positive interval suffices for all input exponents. This proves Theorem A by bilinearity. A polynomial with a nonconstant monomial of positive coefficient is nonconstant because at fully aligned spins every monomial is one and moving an endpoint can decrease a term without increasing any.

## 8. A sparse result without a ratio restriction

Under the hypothesis of Theorem C, **every** compatible forest has the uniform gain in Section 4. Indeed any feasible assignment preserves the two input connections. A compatible interaction exists on the positive support exactly under the parity condition in the theorem, by taking paths joining paired odd vertices within each component. From any compatible $R$ repeatedly remove cycles, including doubled copies, to obtain a compatible simple forest $F\le R$.

Put $z=\sum K_e$ and $K^R/R!=\prod K_e^{R_e}/R_e!$. The total absolute contribution of nonforests reducing to a given $F$ is at most
$$
 2^{|F|+1} W\, (K^F/F!)\,[e^{2z}-1].
$$
Use (3), write $R=F+T$ and sum over all nonempty $T$ with $(F+T)!\ge F!T!$. Assign any one reduction per nonforest to avoid multiple counting. Since $|F|\le m-1$, this is smaller than the forest gain for all sufficiently small $z$ whenever $K^F>0$. Terms with $K^F=0$ vanish. If no compatible interaction exists, every term vanishes. This proves Theorem C.

General temperatures and arbitrary products on sparse supports remain open here. The proofs do not give a sign for every cyclic coefficient. In particular the tail comparison for Theorem A uses a positive lower bound on the relative strengths.
