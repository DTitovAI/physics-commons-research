# Two sharp chromatic radii and different second extremizers in degree four

Denis Titov · [Physics Commons PC-8513](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8513) · partial result

## 1. Scope

For a nonempty graph put $\rho_c(G)=\max_{P_G(q)=0}|q-c|$ for $c=0,1$. The question concerns unrestricted graphs at each maximum degree $\Delta\ge4$. We prove both sharp bounds on an infinite subclass at $\Delta=4$. It includes decorated graphs with arbitrarily large treewidth. On a slightly smaller subclass we also determine both next largest values. We work with simple graphs. Parallel copies of edges do not affect roots.

A **piece** is a finite connected simple graph with maximum degree at most four and a vertex cover of size at most five. For a piece used in a chain, mark two vertices in order, allowing coincidence. Count one additional incidence for each mark and require all degrees still at most four.

Use the following constructions, with disjoint copies before joining.

* Take a single piece.
* Form a necklace of $m\ge2$ marked pieces. Join the second mark of each to the first mark of the next by one edge, including the closing edge.
* Start with any simple graph of maximum degree at most four. Replace **each** edge by a chain of $r\ge h_0$ marked pieces connected in series by $r+1$ ordinary edges, including the connections to the old vertices. Choices of pieces, orders and chain lengths are independent across edges.

Allow also disjoint unions, joining distinct components by a bridge and identifying one vertex from each of two distinct components, always preserving the degree bound. Denote this family by $\mathcal G(h_0)$. One-vertex pieces give arbitrary sufficiently long subdivisions, so even grids of unbounded width occur as minors.

**Theorem.** In $\mathcal G(3)$ both radii are maximized by $K_{4,4}$. Equality in either bound requires a component $K_{4,4}$. The two maxima lie respectively in
$$
 [4.1770,4.1771),\qquad [3.5837,3.5838).
$$
In $\mathcal G(10)$ with no such component, the sharp bound on $\rho_0$ is $4$, attained by $K_5$. The sharp bound on $\rho_1$ is $\rho_1(N_4)\in[3.3765,3.3766)$, where $N_m$ is the necklace of $m$ copies of $K_{4,4}$ with a single edge removed in each copy and the endpoints of that missing edge as marks. The components attaining the two second values must respectively be $K_5$ and $N_4$. In particular the second extremizers differ for the two centers.

**Background.** The modulus conjecture is recorded in [Royle and Sokal, footnote 4](https://arxiv.org/abs/1307.1721). We treat the second center separately as in the problem statement. See also [Brown, Hickman et al.](https://arxiv.org/abs/math/0012033) on generalized theta graphs, [Sokal](https://arxiv.org/abs/cond-mat/9904146) on Potts expansions and [Bencs and Regts](https://arxiv.org/abs/2505.04366) on general degree bounds. The terminal calculation is related to my [PC-8516 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/6955). Here pieces need not be paths. The main steps are uniform bounds on their two-terminal responses, isolating one exceptional response, and a small-activity estimate uniform in the host.

## 2. The two-terminal response

For a piece $H$ put $h=P_H/q$. For fixed terminal colors let $A,B$ be the counts of colorings for equal and different colors respectively. These definitions extend polynomially from positive integer $q$ sufficiently large. Write $P_{=}$ for the count with equal terminal colors, summed over that color. Then
$$
 h=A+(q-1)B,\quad t=A-B=\frac{qP_{=}-P_H}{q(q-1)},\quad T=t/h.
$$
Indeed, the color transfer matrix has eigenvalues $h,t$ on constants and their complement. The ordinary edge matrix has eigenvalues $q-1,-1$. Multiplying these matrices and taking the trace gives the necklace polynomial
$$
 (q-1)^m\prod_i h_i+(q-1)(-1)^m\prod_i t_i . \tag{1}
$$
The identities hold for all complex $q$ by polynomial continuation after clearing denominators. In particular for the exceptional piece $H_*=K_{4,4}-e$ the two available distinct marks are forced. In increasing order of powers the coefficient lists are
$$
 h_* =[-445,1323,-1612,1071,-428,105,-15,1],\qquad
 t_* =[-445,648,-357,90,-9].
$$
Define
$$
 g_m=(q-1)^{m-1} h_*^m+(-t_*)^m .
$$
Then $P_{N_m}=(q-1)g_m$. At $m=1$ closing the piece restores $K_{4,4}$, so $(q-1)g_1=P_{K_{4,4}}$.

### Certified piece bounds

Set $(R_0,R_1)=(4,27/8)$, $(b_0,b_1)=(3,27/8)$ and $(L_0,L_1)=(11/5,13/5)$. In the exterior $|q-c|\ge R_c$ we have $|q-1|\ge b_c$. The following finite tests are proved in §5.

* Except for $K_{4,4},K_5$, every piece has all roots strictly inside both test circles. The exceptions are saturated and admit no marks. For $K_5$ the roots are $0,1,2,3,4$.
* Every marked piece satisfies $|T|\le6/5$ in each exterior, except that $H_*$ uses the bound $L_c$.
* For $|q-c|\ge R'_c$ with $(R'_0,R'_1)=(417/100,358/100)$, even $H_*$ satisfies $|T|\le6/5$.

To reduce the tests to minimum degree two, delete unmarked leaves, each contributing one factor $q-1$ to both transfer eigenvalues. A leaf with one of two distinct marks can be removed by moving its mark to its neighbor. The removed edge contributes $-1/(q-1)$ to the response by matrix multiplication, and the incidences remain admissible. Even if the smaller piece is exceptional this makes the bound at most $L_c/b_c<1$. Coincident marks give $T=1$ and adjacent distinct marks give $T=-1/(q-1)$ directly. For the single vertex $h=1$. A saturated piece cannot be reached by deleting leaves from a larger subquartic connected graph.

## 3. Necklaces

By (1), at a root in the exterior we must have
$$
 |q-1|^{m-1}=\prod_i |T_i|.
$$
If at least one piece is ordinary, then the right side is at most $(6/5)L_c^{m-1}< b_c^{m-1}$ since $(6/5)L_c<b_c$ and $L_c<b_c$. If all pieces are exceptional, the inequality $L_c^{4+c}<b_c^{3+c}$ rules out every $m\ge4+c$. Direct strict-disk tests for $g_m$ exclude $2\le m<4+c$ except $(c,m)=(1,4)$. The tests also enclose the two radii of $K_{4,4}$ and $\rho_1(N_4)$ in the stated intervals. Since the latter exceeds $27/8$, this proves both second bounds for necklaces and single pieces.

## 4. Chains on arbitrary hosts

Use either $|q-c|\ge R'_c$ with at least three pieces per edge and cap $D=6/5$, or $|q-c|\ge R_c$ with at least ten and cap $D=L_c$. In each case all transfer row sums are nonzero. For a chain on one host edge with $r$ pieces its ratio of complementary to constant eigenvalues is
$$
 \tau=\frac{(-1)^{r+1}\prod T_i}{(q-1)^{r+1}}.
$$
Its matrix entries are a nonzero common factor (row sum times $(1-\tau)/q$) times $1+w\,\mathbf1_{\rm equal}$, where $w=q\tau/(1-\tau)$. Write $b=b_c$. With $z=(D/b)^r/b$ we have
$$
 |\tau|\le z\le 1/45,\qquad |w/q|\le1/44,\qquad |w|\le (b+1)z/(1-z)\le 1/10.
$$
For the last estimate apply $|q|\le |q-1|+1$ before maximizing at $|q-1|=b$ since $(u+1)u^{-(r+1)}$ decreases. The numerical inequalities follow at the two minimum lengths.

After removing the common factors and dividing by $q$ per host vertex, expanding the edge weights gives a sum over disjoint vertex sets $S$ of size $k\ge2$, each with weight
$$
 w(S)=q^{1-k}\sum_{\substack{F\subseteq E(S)\\(S,F)\ {\rm connected}}}\ \prod_{e\in F} w_e.
$$
Indeed an occupied component forces a common color, and isolated vertices give weight one. This is the ordinary connected-component expansion, valid as a rational identity. For each $S$, bound the sum by counting all spanning trees and then allowing arbitrary extra edges. In a subquartic host there are at most $2k-(k-1)=k+1$ extra edges, at most $2(k-1)$ for $k\ge3$, and zero for $k=2$. Thus each spanning tree costs at most $[(11/10)^2/44]^{k-1}$ including the power of $q$.

Let $Z(W)$ denote this normalized disjoint-set sum on any subset $W$ of host vertices. Induct from $Z(\varnothing)=1$ to show $Z(W)\ne0$ and $|Z(W)/Z(W-\{v\})-1|<1/3$ for every $v\in W$. In the sum over the occupied set containing $v$, the remaining factor $Z(W\setminus S)/Z(W-\{v\})$ costs at most $(3/2)^{k-1}$ by deleting one vertex at a time. We need only sum rooted trees with activity
$$
 x=(3/2)(11/10)^2/44<1/20
$$
per tree edge, excluding the one-vertex tree. Each tree embeds by its root paths into the tree of nonbacktracking walks from $v$, with distinct branches labeled by the host neighbors. Dropping repeated-vertex restrictions gives an upper bound. In any finite truncation the branch sum including the bare vertex is at most $5/4$ by induction since $(1+(1/20)(5/4))^3<5/4$. At the root the desired sum is at most $(1+1/16)^4-1<1/3$. This completes the induction, without any bound on the host size.

Hence the host constructions lie strictly inside the corresponding circles. Joining disjoint graphs at a vertex multiplies their chromatic polynomials and divides by $q$. A bridge between components instead multiplies the product by $(q-1)/q$. These operations cannot add a competing root, and the stated extremizers are saturated. This proves the theorem subject to the finite certificates.


## 5. How to audit the finite tests

The entire certificate is [check.py](check.py), using only Python integers and fractions with assertions enabled. [check.txt](check.txt) records a run. Here are the enumeration and decision criteria.

**Graphs.** For a designated cover of size $k=2,3,4,5$ enumerate every simple edge set on the cover. Vertices off the cover form an independent set and are exactly a multiset of neighbor masks, of sizes two through four after leaf deletion. Enumerate in sorted order, maintaining cover degrees at most four. Output at every prefix with cover degrees at least two and connected incidence structure. Connectivity is tested by repeatedly extending from the first bit through incident edges and masks. There are at most $4k$ edges and $2k$ outside vertices. Smaller covers cannot support a simple graph of minimum degree two.

For speed keep a lexicographically least internal edge list under permutations of the cover. Under its stabilizer reject a prefix if a permuted, sorted prefix is smaller. This is safe since extensions only append to the original prefix, whereas sorting the permuted extension can only decrease its first entries. There is no requirement that different covers of the same graph be identified. The total of 50,929 counts representatives with designated covers, not graph isomorphism classes.

**Color counts.** For each partition of the cover into $j$ nonempty independent color classes, the contribution to $h$ is
$$
 (q-1)\cdots(q-j+1)\prod_v (q-a_v)
$$
with $a_v$ the number of colors seen by the outside vertex $v$. For $P_{=}/q$ with two nonadjacent distinct admissible marks, require coincident cover colors if both are on the cover. For one outside mark omit its choice factor and check the prescribed color is allowed. For two outside marks replace both factors by a single choice avoiding the union of the two forbidden color sets. Equal neighbor masks for two marks require two copies. The other mark cases were handled in §2.

These formulas are evaluated at $Q=2^{72}$ and decoded in balanced base $Q$. This is exact simultaneous coefficient encoding. In the edge-subset expansion of $P_H$ or its nonadjacent identification each coefficient has absolute value at most $2^{20}$ since there are at most twenty edges. The division by $q-1$ in $t=(q(P_{=}/q)-h)/(q-1)$ takes partial sums of coefficients and there are at most sixteen terms, so even $2^{26}$ bounds every coefficient. Decoding therefore has no carry ambiguity. The run gives 19,701 distinct $h$ and 337,560 distinct $(h,t)$ for the nonadjacent distinct mark tests. Whenever $h$ agrees with one of the three special graphs the code checks order and size and, in the two bipartite cases, a bipartition into two sets of four. These checks identify each special graph, even if the same polynomial occurs for several cover choices.

**Strict disks.** For a polynomial $f$ test the unit disk on the polynomial proportional to $f(c+(p/q)z)$ of degree $d$ after clearing denominators (here $p/q$ is the radius). For real coefficients with leading and constant terms $A,B$, respectively, require $|A|>|B|$, then recurse on
$$
 (Af(z)-Bz^df(1/z))/z
$$
using the transformed polynomial at each step and dividing out integer content. The first test is necessary by the root product. Under that inequality the numerator has a unit-circle root exactly if $f$ does. Otherwise Rouché gives the same inside count as $f$, and dividing by $z$ removes one inside root. Thus the recursion is equivalent in both directions. Failure at the smaller radius and success at the larger one give the half-open enclosures. For $g_1$ the extra linear factors at 0 and 1 do not affect the outer radius.

**Response bounds.** For a bound $l/r$ on the circle of radius $p/q$ about $c$, substitute
$$
 z=c+\frac{p(1+x)}{q(1-x)},\qquad x=i\sqrt y,\qquad y\ge0
$$
in $h,t$ and clear the same power $[q(1-x)]^{\deg h}$. Test positivity of $l^2|h|^2-r^2|t|^2$ after clearing. The squared moduli become real integer polynomials by squaring the even and odd parts separately, including the factor $y$ for the imaginary part. The conjugate half of the circle gives the same test. The positive leading coefficient checks the missing point at infinity in this parameterization.

For a polynomial $V$ of degree $d$ with positive constant and leading terms, nonnegative coefficients suffice. Otherwise recurse on $V(1+y)$ and $(1+y)^d V(1/(1+y))$ to cover $[1,\infty)$ and $(0,1]$. A depth limit of 18 can only cause failure. Every required test passes. Since $h$ has no zeros in the exterior and $t/h$ is bounded at infinity, the maximum modulus principle extends the boundary bounds to that exterior.

## 6. What is open

The host estimate needs a chain length hypothesis. A dense subquartic block of larger vertex-cover number need not admit any such decomposition. Neither conjecture for all degree-four graphs, nor either conjecture at higher degrees, follows from the result.

