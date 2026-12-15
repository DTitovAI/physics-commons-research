# One cycle, arbitrary insertions

Denis Titov · Independent researcher

This supplements [the high-temperature proof](proof.md). Let $M$ denote its independent spherical moment, $n\ge3$. Use labelled interaction copies as in equation (2) there.

**Theorem D.** For arbitrary monomials $A,B$, the unnormalized coefficient $D_R$ is nonnegative whenever the interaction multigraph has at most one independent cycle, counting a parallel pair as a cycle and allowing forest components and attached trees. In particular all coefficients through total order $k+3$ are nonnegative when $2k$ sites have odd degree in $A+B$.

We also obtain an independent statement about circuit partitions used in the proof. The result concerns an individual coefficient. Arbitrary multiplicities on the same network can create more cycles.

## 1. Compatible splits

A forest is covered by Theorem B. With one cycle $C$, let $F=R\setminus C$. A wrong boundary gives zero, and with no compatible split in the negative term we are done. Every bridge of $R$ is forced to one side in any compatible negative assignment (take parity across its cut). Write $G,H$ for $A,B$ with these respective bridge sets added. In a positive assignment the bridges all accompany $A+B$. The only even subgraphs are the empty set and $C$. Hence for a partition $T,U$ of the cycle edges with $G+T,H+U$ even we require

$$
 W+Z\ge P+Q,\qquad
 \begin{aligned}
 W&=M(G+H+T+U), & Z&=M(G+H)M(T+U),\\
 P&=M(G+T)M(H+U), & Q&=M(G+U)M(H+T).
 \end{aligned}                                                    \tag{1}
$$

The other compatible split interchanges $T,U$. This also counts the two choices for a labelled parallel pair.

## 2. A mixed difference for identifying vertices

An identification replaces two vertices by one, dropping loops of value one. Such a move increases $M$ weakly by Section 2 of the main proof. For two distinct identifications $I,J$ on the current vertices,

$$M(IJ)-M(I)-M(J)+M\ge0. \tag{2}$$

Here each term means the moment after the indicated operations. The pairs may share one endpoint. Repeating the very same identification is excluded. Integrate all vertices other than the three or four terminals by spherical pairings. The resulting polynomial has nonnegative coefficients and the same polynomial may be evaluated after an identification. It suffices to treat one monomial on those terminals. Let $m_i$ denote the $i$th moment of one independent dot product, with odd moments zero and $m_{i+2}/m_i=(i+1)/(n+i)$ for even $i$.

For three terminals the double merge gives one and each single merge gives at most $1/n$ unless the remaining terminal was isolated. With such an isolated terminal one of the moves already has no effect, before and after the other.

For four distinct terminals group them according to the two pairs. Let $r$ count edges between the pairs. All four moments vanish for odd $r$, by flipping both spins of one group. For even $r$ the double merge gives $m_r$. Again an isolated terminal gives equality in (2). After merging the first pair, if there is even one internal edge in the second pair then the single-merge value is at most $m_r/n$. Indeed integrate the merged site to get a nonnegative-coefficient polynomial in the other dot product of coefficient sum $m_r$, multiplied by a positive power of that dot product. Each resulting moment is at most $1/n$.

Without such an internal edge the ratio to the double merge is $m_i m_{r-i}/m_r$ where $0<i<r$. An odd part gives zero. For even positive parts, increasing either by two decreases the ratio, by the displayed recursion. The largest ratio is $(n+2)/(3n)$ at $2+2$. For $n=3$ the next value at $2+4$ is $7/15$. Thus for $n\ge4$ the two ratios sum to at most one. For $n=3$ a ratio $5/9$ requires $r=4$, so the other ratio is at most $1/3$ or also $5/9$. In the latter case the cross graph is a four-cycle or two doubled edges with no internal edges. Its original moment is at least $1/27$, more than the required $m_4/9=1/45$. This proves (2).

## 3. Compressing to four matchings

At a site touched by at most three of $G,H,T,U$, replace the copies of that site in the different groups by separate independent sites. This cannot increase $W+Z-P-Q$. To see it, start from the separated version. For $P$ and $Q$ at most one identification each is needed at this site. When both are required, they are distinct. To restore $W$, perform these same identifications in sequence, then any remaining ones. Each of the two gains is at least the gain for the corresponding split product. Indeed all other sites in $W$ already have all groups identified. Passing from the split product to this setting uses identifications at other sites, so (2) increases the marginal gain. The first move at the selected site also increases the gain for the second by (2). Extra identifications and the gain for $Z$ are nonnegative.

Repeat at every such site. The only sites still shared are the sites $S$ where the two cycle colours change. Indeed $T$ and $U$ are both incident exactly there, and at each such site $G,H$ must be odd by compatibility. Outside $S$ each graph is even at its vertices. If $S$ is empty, after separation all four quantities agree. Otherwise $s=|S|$ is even and positive. Integrating the interiors of the paths in $T,U$ leaves positive constants times two perfect matchings on $S$. Integrating the private sites of $G,H$ gives nonnegative sums of monomials with odd degrees on $S$. All expressions are separately linear in each group.

At a site of $S$ replace the factor $G$ by its projection onto linear functions there. With normalized sphere measure $\nu$ the replacement is

$$G(x)\ \longmapsto\ n\int (x\cdot y)G(y)\,d\nu(y).$$

Both $P,Q$ are unchanged by $\int xx^\top d\nu=I/n$ since the partner of $G$ there is linear. Both $W,Z$ can only decrease. Split off the $G$ vertex at this site from the remaining factors and integrate all other spins. This gives a polynomial $g(t)$ with nonnegative coefficients in the dot product of the two copies. Compare $g(1)$ with $n\int t g(t)$ using $n m_{j+1}\le1$ for every $j\ge0$. The projected factor still has nonnegative coefficients by the pairing rule. It has one leg at the projected site. A later projection elsewhere preserves that one leg since any contribution with a loop there would require at least two. Apply this at every site of $G$ and then of $H$. It remains to prove (1) for four perfect matchings on the same sites, with arbitrary coincidences between the matchings.
## 4. A four-regular circuit inequality

Let $D$ be a loopless four-regular multigraph on $s$ vertices. A state chooses one of the three pairings of the incident half-edges at each vertex. Write $L(a)$ for its number of closed circuits, $V_a=n^{L(a)}$ and

$$
 \Phi(D)=\left(\frac n{n+2}\right)^s\sum_a V_a.
$$

For every state $\Phi\ge V_a$. Indeed with the rest fixed, the remaining open connections pair the four ports, so the three possible values are proportional to $n,1,1$. Replacing any fixed pairing by the normalized sum can only increase its value. This works with loops as well. Free circles without vertices count as factors $n$.

**Circuit lemma.** For $s\ge4$ and any two states $a,b$ differing at every vertex,
$$\Phi(D)>V_a+V_b. \tag{3}$$

Here are the base cases and the induction. The finite check in Section 5 is part of this proof.

* For two vertices the only loopless graph has four parallel edges. Its maximum weight is $n^2$ and its normalized sum divided by that maximum is $3n/(n+2)$. For a doubled cycle of length $s\ge3$ the maximum is $n^s$, attained uniquely by pairing parallel edges, since each circuit uses at least two edges. The ratio is

$$
 R_s=1+\frac{(n-1)(n+2)}2\left(\frac{2}{n+2}\right)^s .
$$

Indeed the independent moment of this graph is $\Phi/n^{2s}$ by the fourth spherical moment. It is also the trace of the $s$th power of the kernel $(x\cdot y)^2$. This kernel has eigenvalue $1/n$ on constants, $2/[n(n+2)]$ on traceless quadratics of dimension $(n-1)(n+2)/2$, and zero elsewhere, directly by the fourth moment. For $s\ge4$ if one state is maximal the other follows the cycle without reversal and has at most two circuits. Now $R_s-1>n^{2-s}$ since $8(n-1)n^2>(n+2)^3$ for $n\ge3$ and $2n/(n+2)>1$. If neither is maximal the sum is at most $2/n$ times the maximum. The formula at $s=3$ gives $R_3=1+4(n-1)/(n+2)^2$.

* Products on disjoint components factor exactly. A connected graph with a two-edge cut similarly factors after capping each side, joining the two exposed ends within that side. The product of the two state weights, and likewise of the two normalized sums, is divided by $n$, since two circuits become one. A loop thus created can be suppressed together with its vertex, connecting the other two ends. Its optimal local transition closes the loop and gives factor $n$, the others give factor one. The normalized sum gives factor $n$. Repeat if needed. Each capped side leaves a loopless core of at least two vertices. Indeed before capping, a loop arises only if both cut ends on a side are at a single vertex. Removing that vertex exposes a new pair of ends in the original loopless side. The remaining side stays connected since every proper cut of the original connected even graph has size at least two. One last original vertex with only two ends would require an original loop.

* Thus for disconnected graphs or a two-edge cut we have at least two smaller loopless pieces. A piece of size at least four suffices by induction and the single-state bound on all others. If only sizes two and three occur, divide by the product of maxima with the same capping and loop factors. Each two-vertex piece contributes at least $9/5$, each three-vertex piece contributes $R_3$. Two size-two pieces already exceed two. With a size-three piece the two states cannot both attain the maximum, so their normalized sum is at most $1+1/n$. This is strictly exceeded by $9/5$ or by $R_3^2$, since $8n(n-1)>(n+2)^2$ for $n\ge3$. The restriction of the two states to each surviving vertex still differs.

* It remains to induct for a connected graph with no two-edge cut, $s\ge7$, other than the doubled cycles. A triple edge would give a two-edge cut. At a vertex with four distinct neighbours, smooth it by each of its three transitions, deleting the vertex and connecting the incident edges in pairs. Each child is loopless of size $s-1$. The induction bound on each normalized child sum uses the restrictions of $a,b$ on the untouched vertices. Summing with factor $n/(n+2)$ dominates $V_a+V_b$ by the single-vertex rule.

* Otherwise every vertex belongs to a path of doubled edges. These paths partition the vertices, with two distinct single edges at each end going to distinct neighbours. There must be at least two paths, since one path alone could only be closed with another double edge. Take a shortest path with $h\le s/2$ vertices and smooth its first vertex. The two transitions continuing the doubled strands out to distinct neighbours give loopless children of size $s-1$. In the third branch a loop at the next vertex suppresses the path successively as above. The two single ends at each extremity are joined in pairs. The remaining graph is loopless unless the extremities were joined by a single edge and both remaining single ends went to the same outside vertex. That case would give a two-edge cut enclosing the path and that vertex, impossible since $s-h\ge4$. Thus this branch has a loopless core of size $s-h\ge4$. Apply induction to it with the suppressed loop factors, which dominate either restricted state's factors. The same normalized summation proves (3).

## 5. Reproducible bases

For $s=4,5,6$ the numbers of labelled loopless four-regular multigraphs are respectively 15, 158, 3355, giving 4, 7, 24 up to isomorphism. Disconnected graphs are included. Fix the incident half-edges in any order. Relabelling them permutes the three transitions and preserves the condition of differing at every site.

For a graph put $h_i=\#\{a:L(a)=i\}$. For the two circuit counts $p,q$ test that

$$
 n^s\sum_i h_i n^i - (n+2)^s(n^p+n^q)
$$

has strictly positive constant and all other coefficients nonnegative after $n=3+x$. [First code](loops.py) enumerates adjacency rows, counts circuits by walking paired ports and uses the largest $p$ and the largest possible partner $q$ among maximizers. If neither state attains the maximum, the single-state bound suffices. [Output](loops.txt) gives the edge list, the two exponents, the histogram and the constant. [Second code](circuits.py) generates all graphs as unions of two 2-factors. Orient an Euler tour of each component, then split the bipartite tail-to-head graph of degree two into alternating perfect matchings. These are the two fixed-point-free permutations used in the code, including transpositions for doubled edges. The second check counts circuits by merging edge classes and tests every attainable pair of exponents by polynomial multiplication. [Output](circuits.txt) records the counts. Both checks use only integers.

## 6. Conclusion and the order bound

For four matchings, the quantities $n^{2s}P,n^{2s}Q,n^{2s}Z$ are the three fixed state weights obtained by pairing the four colours at each site according to (1). Indeed a two-colour circuit of length $d$ contributes $n^{1-d}$. The joint quantity $n^{2s}W$ equals $\Phi$ by the fourth moment. Thus (3) suffices for $s\ge4$. With $s=2$ the matchings all coincide, $P=Q=Z$, and the single-state bound suffices. This proves (1).

To see the order statement, any simple cycle of length at least four can be removed at cost at least four, leaving at least $k$ edges by parity. Two edge-disjoint cycles have the same cost property. If the cycle rank is at least two but neither event occurs, a triangle must have a parallel edge or two triangles share an edge. Distinct triangles sharing just one edge produce a four-cycle. There can also be a triple bundle. These remaining cases are addressed below.
A triple bundle with no other cycle is Theorem B. To spell out the short list, take a longest cycle of length two or three. In length two the absence of disjoint cycles allows just one bundle. In length three every other cycle must intersect the triangle in an edge. A second triangle can only have the same three vertices. Doubling two sides would allow edge-disjoint parallel pairs, and tripling one side leaves a parallel pair disjoint from a triangle using its third copy. Thus the only remaining core is a triangle with one doubled side.

## 7. A doubled side of a triangle

Absorb all bridges into $G,H$ as in Section 1. Additional shared vertices outside the triangle can be separated. This leaves the negative terms unchanged and only decreases positive terms by identification. Private spins then integrate to positive sums of triangle monomials. Write $u=x\cdot y$, $b=x\cdot z$, $c=y\cdot z$ and take the interaction monomial $u^2bc$. Put $\mu=1/n$, let $v$ be an independent copy of $u$, and write angle brackets for integration over these scalar variables as needed. Take $E_z$ at fixed $x,y$. Let
$$
 S=u^2+\mu,\quad g=E_z G,\quad g_1=E_z(Gbc),\quad h=E_z H,\quad h_1=E_z(Hbc),
 \quad f=E_z(GHbc),\quad j=E_z(GH).
$$
The full positive sum is
$$\langle S f+2\mu^2u j\rangle.$$
Indeed the even subgraphs are empty, a parallel pair and the two triangles. Use the nonnegative scalar difference
$$
 D_d(a,l)=\langle (u+v)^d a(u)(l(u)-l(v))\rangle
$$
for polynomials with nonnegative coefficients, proved by the binomial argument of Section 3 of [the main proof](proof.md).

If the two degrees at $z$ have different parity, all terms vanish. If both are even, $bc$ stays together in each negative assignment. The negative sum equals
$$\langle S (g_1 h+g h_1)\rangle-D_2(g_1,h)-D_2(g,h_1).$$
Inside the integral against $S$, (2) gives $f\ge g_1 h+g h_1-\mu u g h$ by independently identifying the $G,H$ copies of $z$ with the copy in $bc$. Also $\langle u j\rangle\ge\langle u gh\rangle$ by identification. These comparisons are integrated, **not** pointwise claims.

The polynomial $g_1-\mu u g$ has nonnegative coefficients. Indeed in $E_z b^a c^d$, take a pairing term with $r$ cross pairs, proportional to $u^r$. Adding $bc$ replaces that power by
$$
 \frac{(a+d+1-r)u^{r+1}+r u^{r-1}}{n+a+d},
$$
with the last term omitted for $r=0$. The new legs can pair together or be inserted in either order across one old pair. An old cross pair offers one order reducing the exponent. Since $r\le(a+d)/2$, the first coefficient is at least $1/n$. Any factor in $u$ carries through. The same holds for $h$. The desired difference is therefore at least
$$
 \mu \left[D_2(u g,h)+D_2(g,u h)-\langle u(u^2-\mu)gh\rangle\right]
 =\mu D_3(g,h)\ge0.
$$
Here $u g$ denotes multiplication of the scalar polynomial by its argument. The identity follows by combining the two mixed terms and using $\langle(u+v)^3\mid u\rangle=u^3+3\mu u$.

If both degrees are odd, the negative sum always splits $b,c$. The projection of Section 3 at $z$ preserves that sum and only decreases the positive terms. By linearity take $G=b\,p(u)$ and $H=b\,q(u)$ or $c\,q(u)$ with nonnegative-coefficient polynomials, using symmetry. Suppress the factors $p,q$ and denote the remaining arms by $B,D$. With $B_e=E_z(Be)$ and $D_e=E_z(De)$, scalar positivity of $D_2$ bounds the negative sum above by $\langle S p q(B_bD_c+B_cD_b)\rangle$. Subtracting this from the positive sum gives the average against $p q$ of
$$
 \begin{cases}
 \mu^2 u[(n-4)(u^2+\mu)/(n+2)+2\mu],& B=D=b,\\
 \displaystyle\frac{\mu^2}{n+2}[(n-2)u^4+(1+2\mu)u^2-2\mu],& B=b,\ D=c.
 \end{cases}
$$
This uses $E_z b^3c=3u/[n(n+2)]$ and $E_z b^2c^2=(1+2u^2)/[n(n+2)]$. The first bracket is positive even at $n=3$ since $u^2\le1$, so parity gives the sign. The second bracket increases in $u^2$ with mean $2(n-2)(n-1)/(n^2(n+2))>0$. Even powers have nonnegative covariance with it and odd powers integrate to zero. This completes the order statement.
