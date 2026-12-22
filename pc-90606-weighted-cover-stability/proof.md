# Hard-core pressure and an extensive stability gap at degree two

[Physics Commons PC-90606](https://openrsi.foundation/openrsi-physics/commons/p/PC-090606/) · partial result

## 1. Result and prior work

Let $G$ be a finite simple $r$-uniform hypergraph with $n>0$ sites, each in exactly two edges, $r\ge2$. An allowed set contains no entire edge. Let $Z_G(\lambda)$ be the sum of $\lambda^{|I|}$ over allowed sets. Let $n_*$ count the sites in components that are not copies of the proposed maximizer $H_{r,2}$. For every fixed $\lambda>0$ there is an explicit $0<q=q(r,\lambda)<1$, independent of $G$, such that

$$
 Z_G(\lambda) \le Z_{H_{r,2}}(\lambda)^{n/(2r)}\,q^{2n_*/r}. \tag{1}
$$

In particular the conjectured pressure maximum holds at every activity for $d=2$, with equality at positive activity precisely on unions of the indicated components. Both pressures vanish at zero. No assumption on $n$ modulo $2r$ is needed.

[Sarantis, Tetali and Zheng](https://arxiv.org/abs/2609.17468v1), Conjecture 1.2(ii), Theorems 1.8–1.9 and the paragraph following Theorem 1.9, give the degree-two method and state its extension to all activities for odd $r$ and $r=4$. [Ferudun](https://eulersolve.org/papers/owr-17464-019/paper.pdf?v=8799bd763e2b), Sections 2–4, gives the induced-cycle reduction for every $r$ at unit activity. [Chang, Fang, Gao and Yang](https://arxiv.org/abs/2611.15486), Theorem 1.2, settle unit activity for all degrees with equality cases. We use the earlier duality, pairing, chord reduction and region doubling. The weighted pair calculation and a fourth-moment comparison give the extension including even $r\ge6$. The quantitative part of (1) uses strict loss on many disjoint tensor contractions, including inside the doubled regions.

## 2. Dual and regional norms

Make a dual vertex for each edge of $G$ and a dual edge for each site, joining the two constraints containing that site. This gives a loopless $r$-regular multigraph $F$ on $N=2n/r$ vertices. Multiplicities are at most $r-1$, since two original edges sharing $r$ sites would coincide. Conversely these conditions give such a simple hypergraph. Components correspond under this duality.

Put $w=1/\lambda$, $x=1+w$ and let $C(F)$ be the sum of $w^{|J|}$ over sets of individual dual edges meeting every dual vertex. The complement of an allowed set gives exactly such a cover, hence $Z_G=\lambda^n C(F)$. A nonempty selection within a bundle of $s$ parallel edges has total weight $x^s-1$. Define

$$
 T=x^{2r}-4x^r+2(x+x^{r-1})-1.
$$

The dual of $H_{r,2}$ is the four-cycle of alternating multiplicities $1,r-1$. Its cover sum is $T$, as also follows from the computation below. Thus it suffices to bound each connected component of $F$ by $T^{N/4}$, with an extra factor $q^N$ for every other type of component. Hereafter $N$ may refer to the component being treated.

Partition the vertices into regions. Assign a binary index to each individual edge joining different regions. On a region $B$, let $A_B(s)$ be the sum of weights of internal selections covering all vertices of $B$ left uncovered by the boundary bits $s$, multiplied by $w^{|s|/2}$. Contracting all shared indices gives $C(F)$, since the two half weights give one edge weight. The contraction is bounded by $\prod_B \|A_B\|_2$, the norms being Euclidean over all the boundary bits. Indeed merge two adjacent tensors at a time, summing over **all** their common indices. This is matrix multiplication after reshaping, and $\|UV\|_F\le\|U\|_{\rm op}\|V\|_F\le\|U\|_F\|V\|_F$. There are no self-contractions. Disconnected components multiply.

The square $\|A_B\|_2^2$ equals the cover sum of the graph with two copies of the induced region and one vertical edge between the copies of the incident vertex for every boundary bit. Each shared bit now pays its full weight once, and the internal selections in the two copies are independent given the bits.

For a pair of adjacent vertices with multiplicity $s$ set $y=x^s$, $z=x^{r-s}$. The unweighted-by-boundary part of its tensor is $y-1$ plus the indicator that both endpoints are hit externally. Therefore

$$
 \|A_B\|_2^2=(y-1)^2(2z-1)+y^2(z-1)^2
 =x^{2r}-4x^r+2(x^s+x^{r-s})-1\le T. \tag{2}
$$

The last bound is convexity for $1\le s\le r-1$. At $s=1$ the double gives the claimed four-cycle. A graph with a perfect matching in its support now has $C(F)\le T^{N/4}$ by pairing.

## 3. Strict loss for matched components

Set $\Delta=2(r-1)$, $\eta=w^2/T$ and $\theta=\sqrt{1-\eta^2}$. For any split of the boundary indices of a pair into two nonempty parts, reshape its tensor divided by its norm into a matrix. Its operator norm is at most $\theta<1$.

Indeed each endpoint has at least one external bit. One can choose two bits at opposite endpoints on opposite sides of the split. Otherwise every bit at either endpoint would be on the same side as every bit at the other. Fix all other bits to zero. The resulting unnormalized minor is

$$
 \begin{pmatrix}y-1&\sqrt w(y-1)\\ \sqrt w(y-1)&wy\end{pmatrix}
$$

with determinant $w(y-1)\ge w^2$. The normalized minor has determinant at least $\eta$. Its absolute value is at most the product of the top two singular values (apply the matrix on two-dimensional exterior powers, or use the singular value decomposition of a compression). Their squared sum is at most one. Thus $\eta\le1/2$, the second singular value is at least $\eta$, and the asserted bound follows.

Suppose the connected support admits a perfect matching and $N>4$. In the graph on its $N/2$ matched regions join two regions whenever they have boundary edges in common. This is a connected simple graph with maximum degree at most $\Delta$. On every adjacency at least one region has another neighbor. Contracting the common indices of these two regions therefore gives a factor at most $\theta$ relative to the product of norms, by applying the strict matrix bound on that side. A maximal matching in the region graph contains at least $N/(4\Delta)$ edges, since every node is an endpoint or a neighbor of an endpoint, and two matched endpoints together cover at most $2\Delta$ nodes. Make those contractions first and use the usual norm bound thereafter. We obtain

$$
 C(F)\le T^{N/4}\theta^{N/(4\Delta)}. \tag{3}
$$

For four vertices, regularity forces the multiplicities on opposite pairs to be equal. Let these three values be $a,b,c$ with sum $r$ and each in $[0,r-1]$. Inclusion-exclusion on the four events that a vertex is missed gives

$$
 C_4(a,b,c)=x^{2r}-4x^r+2(x^a+x^b+x^c)-3.
$$

The feasible polygon has vertices the permutations of $(0,1,r-1)$, including the repeated-coordinate case $r=2$. Strict convexity gives $C_4<T$ elsewhere. Let $q_4$ be the maximum of $(C_4/T)^{1/4}$ over the finitely many feasible integer triples other than the maximizing permutations, or zero for an empty list. Fewer than three vertices are impossible by the multiplicity bound.

## 4. Induced odd cycles

The support can be partitioned into adjacent pairs and chordless odd cycles. Here are the details. The nonnegative weights on the simple support with all incident sums one form a nonempty compact polytope, witnessed by multiplicity divided by $r$. At an extreme point the positive columns of the unsigned incidence matrix are linearly independent, since a dependence would permit perturbation in both directions. In the positive support a leaf forces its only edge to have weight one, making that component a pair. A remaining component has minimum degree two and at most as many edges as vertices by independence, hence is a cycle. An even cycle has an alternating dependence. In an odd cycle with a chord, the chord closes the even-length path into a smaller odd cycle. The other path has an even number of interior vertices, which can be paired consecutively. Repeating gives the desired partition in the original support.

For a region consisting of a chordless odd cycle of length $\ell$ with some boundary, its double is connected, $r$-regular and has $2\ell>4$ vertices. Each vertical multiplicity is at most $r-2$, since two internal neighbors are present. Choose one vertical edge. The vertices left over are two even paths, which can be matched internally. Applying (3) to the double gives

$$
 \|A_B\|_2 \le T^{\ell/4}\theta^{\ell/(4\Delta)}. \tag{4}
$$

A closed such cycle is a whole component. Its alternating degree equations force $r$ even and every multiplicity $r/2$. Put $u=x^{r/2}-1$ and
$L=\begin{pmatrix}0&\sqrt u\\ \sqrt u&u\end{pmatrix}$.
Record whether each bundle is hit. Adjacent zeros are forbidden and a hit contributes a half weight at each end, so the sum is $\operatorname{Tr}L^\ell$. The eigenvalues satisfy $\alpha>0>\beta$ and $\alpha>|\beta|$. As $\ell$ is odd, the sum is less than $\alpha^\ell$. The length-four cycle with these multiplicities has a perfect matching, hence $\alpha^4<\operatorname{Tr}L^4\le T$ by (2). Write $q_o=\alpha/T^{1/4}<1$ for even $r$, and $q_o=0$ for odd $r$.

## 5. An extensive loss even without a perfect matching

Take a connected component with $N>4$ in the partition above, excluding a closed odd cycle. Let $O$ count the vertices in odd regions. If $O\ge N/(4r+2)$ then (4) and the non-strict pair bounds yield a factor at most $\theta^{N/[4\Delta(4r+2)]}$.

Otherwise at most $rO$ of the $(N-O)/2$ pairs touch odd regions, leaving more than $N/4$ pairs with neighbors exclusively among pairs. Every such pair has a neighbor, by the multiplicity cap. In the graph induced by the pair nodes there are therefore more than $N/4$ nonisolated nodes. A maximal matching on these nodes has at least $N/(8\Delta)$ edges. In the full region graph each of these adjacencies has at least one endpoint with a different neighbor, since otherwise it would form an entire four-vertex component. Apply the strict pair contractions on this matching first. All odd-region norms can be bounded by (4), discarding their extra loss if desired.

Taking
$$
 q=\max\left\{q_4,\ q_o,\ \theta^{1/[4\Delta(4r+2)]}\right\}
$$
works in every case. Multiplying over components and using $Z_{H_{r,2}}=\lambda^{2r}T$ proves (1). In pressure units the loss is at least $(2/r)(n_*/n)\log(1/q)$.

## 6. Boundary of the argument

For higher degree a site is shared by more than two constraints. A boundary bit may then meet more than two regions. The Euclidean contraction inequality above need not describe a pairing of its occurrences, and the perfect-matching and odd-cycle decomposition is specific to graphs. This does not settle the general positive-activity question for $r,d\ge3$. The [problem proposal by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4473) gives the hypergraph formulation and earlier regimes.
