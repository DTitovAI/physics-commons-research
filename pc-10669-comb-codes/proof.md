# A generator-independent packing obstruction for stabilizer codes

## Result

The answer to [PC-10669](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10669) is **no**. For each fixed integer $k\ge1$ there is a growing CSS family with a connected bounded-weight, bounded-incidence presentation of Assouad dimension $k$. The minimum over presentations is $k$. For *every* generating list the graph on the qubits has
$$
 n\asymp_k (N\log N)^k,\qquad \mathrm{diam}\le C_k N,\qquad N=2^m,\quad m\ge2 .
$$
Thus the distortion into any fixed geodesic Ahlfors $k$-regular space is at least $c\log N$, allowing independent rescalings. For $k\ge2$ the codes encode $k$ qubits and have distance $N$.

The issue is the constant at the endpoint of a covering estimate. The minimizing **presentation** exists in these examples. No presentation has an estimate with the exact **power** $k$ and uniform constant.

## 1. A base graph

Begin with a simple cycle of length $N$, indexed by $i=1,\ldots,N$. Attach to each vertex one disjoint path of length $2^{\nu_2(i)}$ edges at one end. Write $B$ for this cyclic comb. Its diameter is at most $3N$ and its degree at most three. Each tooth length $2^j$ for $0\le j<m$ contributes $N/2$ new vertices in total, and the last tooth contributes $N$. Thus
$$
 V=|V(B)|=|E(B)|=N(2+m/2).
$$

In the vertex metric every $R$-ball is coverable by
$$
 C(R/r)(1+\log(R/r))
 \tag{1}
$$
balls of radius $r$ for $0<r<R$. We use closed balls. Changing the convention only costs a fixed factor by reducing the covering radius. For $R<1$ the ball is a singleton. Otherwise the projection onto the cycle lies in an arc of length at most $2R$ or the entire cycle of length at most $2R$. The number of roots in this arc with tooth length divisible by $2^j\le N$ is at most $1+2R/2^j$ by cyclic spacing.

If $r\ge4$, cover the arc by spine centres spaced at most $\lfloor r/2\rfloor$ apart, including its ends. This uses $O(R/r)$ balls and covers all teeth of length at most $r/4$ there. For each dyadic length $r/4<\ell\le2R$, at most $1+2R/\ell$ teeth need to be covered, at cost $O(\ell/r)$ each. This costs $O(R/r)$ per length. All longer teeth together have at most one root there by spacing at the first dyadic length above $2R$. Their intersection with the ball on that tooth lies in a path segment of length at most $2R$ since the tooth is isometric. This proves (1). For $r<4$ count vertices instead. The spine and each length up to $2R$ cost $O(R)$ vertices, with $O(R)$ more for the long tooth, giving $O(R(1+\log R))$, sufficient for (1) because $r<4$.

## 2. The code and its unavoidable local connections

Take the Cartesian product $P=B^{\square k}$ if $k\ge2$, and $P=B\square K_2$ if $k=1$, where $K_2$ is a single edge. Put a qubit on every edge, an $X$ check on every vertex star, and a $Z$ check on every elementary square (one edge from each of two distinct factors). A star meets a square in zero or two edges. The pure $X$ and pure $Z$ products define a CSS stabilizer without $-I$. Both weights and incidence counts are bounded in terms of $k$. For $k\ge2$ there are $n=kV^k$ qubits. For $k=1$ there are $3V$.

Let $G$ be the graph from **any** list of generators for this same stabilizer, allowing mixed Pauli types, redundancy and large weights. Every elementary square's four edges induce a connected subgraph in $G$. Indeed, otherwise restrict the $Z$ check of that square to one nonempty proper component. Every generator meets the square inside at most one component. It therefore commutes with the restriction, since it commutes with the whole check. The restriction must then commute with every vertex star. But a nonempty proper subset of a simple cycle has a vertex of odd degree. At that vertex the star anticommutes, a contradiction.

Let $L$ be the line graph of $P$. Incident edges in different directions belong to a square, hence have $G$-distance at most three. For two incident edges in the same direction, use an incident edge in another direction, which exists even at leaf vertices. Their distance is at most six. Thus $G$ is connected and
$$
 d_G\le 6d_L,\qquad \mathrm{diam}(G)\le 6(1+\mathrm{diam}(P))=O_k(N).
 \tag{2}
$$
For the displayed star and square presentation $G_*$ we also have $d_L/2\le d_{G_*}\le d_L$, since opposite edges of a square are two line-graph steps apart.

## 3. Exact minimum dimension

Product distances are sums. Projecting a ball in $P$ to the factors and covering at radius $r$ divided by the number of factors gives at most
$$
 C_k (R/r)^k (1+\log(R/r))^k
 \tag{3}
$$
balls of radius $r$, using (1) and at most two points in the extra $K_2$. This estimate transfers to $G_*$. Pick an endpoint $p(e)$ of each edge. Then $d_P(p(e),p(f))\le d_L(e,f)+1$ and $d_L(e,f)\le d_P(p(e),p(f))+1$. For $R\ge1$, the selected endpoints in a $G_*$ ball lie in a $P$ ball of radius $3R$. For $r\ge 2$, cover the latter at radius $r/2$ and use one incident edge at each centre. For $r<2$, cover at radius $1/2$ and count the bounded number of incident edges per vertex. For $R<1$ use a singleton. These changes preserve (3) up to a constant.

Every power $k+\epsilon$ with $\epsilon>0$ absorbs the logarithms. Conversely, for any presentation take $R=C_k N$ from (2) and $r=1/2$. All $n$ singleton balls are needed. No exponent at or below $k$ works with a uniform constant. This gives $\beta_0=k$, attained as a dimension by $G_*$.

## 4. Packing including finite ambient diameter

Suppose an embedding has lower distance multiplier $a>0$ and upper multiplier $b$ on one graph. Its images are $a$-separated. Let $D$ be the maximum image distance from one chosen image point. It satisfies $a\le D\le b C_k N$. Move each other point distance $a/4$ toward the chosen point on a shortest path. The resulting points are at least $a/2$ apart. Balls of radius $a/8$ about them are disjoint and contained in a ball of radius $D-a/8$ about the chosen point, strictly below the ambient diameter. The two regularity estimates give
$$
 n c_0(a/8)^k\le C_0 D^k,
 \qquad b/a\ge c(k,c_0,C_0)\log N .
$$
This rules out uniform distortion even with graph-dependent scales.

## 5. Logical parameters

For completeness, consider binary edge chains. A pure $Z$ operator commuting with all stars is a cycle, considered modulo square boundaries. A pure $X$ operator commuting with all squares is an edge labelling summing to zero around each square, considered modulo vertex cuts. These two quotients pair perfectly by the binary dot product, since stars span the orthogonal complement of cycles and the square constraints are precisely orthogonality to square boundaries.

The cycle quotient has one basis loop per cyclic factor. To see this, decompose any even-degree subgraph into closed walks. Interchanging two consecutive steps in different factors changes a walk by a square boundary. Grouping the steps by direction gives a sum of closed walks within factors, each reducing modulo two to its spine cycle or zero. A loop translates across an edge of another factor by adding the intervening strip of squares. Independence follows by counting, modulo two, crossings of one designated spine edge in each factor across all its translates. Each square has even such count and the basis loops give the identity matrix. Thus there are $k$ encoded qubits (the dimension of the cycle quotient is $n$ minus the two check ranks).

Any nonzero cycle class projects modulo two onto a whole spine in some factor, requiring at least $N$ edges, with equality for a basis loop. Any nonzero dual class pairs oddly with every translate of some basis loop. These are edge-disjoint and number $V^{k-1}$ for $k\ge2$, or two in the cylinder. The designated crossing labelling realizes those weights. A mixed logical has a nontrivial component and support containing that component. The distances are consequently $N$ for $k\ge2$ and two for $k=1$.

## Scope and comparison

[Lu, Fu and Liu](https://arxiv.org/abs/2605.31441) ask about optimal bi-Lipschitz geometric embeddings in their closing questions. [Lu and Ding](https://arxiv.org/abs/2612.02388), Sections 2 and 4, distinguish power bounds from dimension and give families realizing sharp bounds. The construction here forces an endpoint excess under all generator changes by the square restriction argument. It answers the general question as posed. It leaves separate the case where an exact endpoint covering inequality is required in advance, and questions allowing a loss in the embedding exponent.
