# Two arbitrary bond powers on any finite network at high temperature

Denis Titov · Independent researcher

## 1. Statement

Use the [notation and independent-spin lemmas](proof.md) with $m$ sites, $n\ge3$, $X_e=\sigma_i\cdot\sigma_j$ for a pair $e=ij$ of distinct sites, and density proportional to $\exp(\sum_e K_e X_e)$, $K_e\ge0$.

**Theorem E.** There exists $\epsilon(m,n)>0$ such that when $\sum_e K_e<\epsilon$, simultaneously for every two pairs $e,f$ (including coincident, intersecting or absent pairs) and all positive integers $p,q$,
$$
 \operatorname{Cov}_K(X_e^p,X_f^q)\ge0.
$$
There is no lower bound on any positive coupling or ratio of couplings. Thus the same range works for any two sums of individual bond powers with nonnegative coefficients. The theorem does not extend by linearity to products of distinct bonds.

Here is also an exact strictness criterion in this range. Use two distinct **marked copies** of $e,f$. An interaction multigraph $R$ uses the positive bonds, allowing labelled repetitions or the empty choice. Call it admissible when

1. the odd vertices of $R$ are precisely those of $p e+q f$, and
2. $R$ with the two marked copies added has a simple cycle containing both marks. A pair of parallel edges counts as a cycle.

The covariance is strictly positive if and only if some admissible $R$ exists. In particular for two first powers, the cycle condition alone on the available graph with marks is necessary and sufficient. Taking the unmarked part of that cycle gives the required parity.

The main point is a strict inequality for each **inclusion-minimal** admissible multigraph. Different minimal multigraphs can first occur at very different sizes. Sorting by just the total degree of the first contribution would not justify uniformity over arbitrarily unequal couplings.

## 2. Reduction to minimal multigraphs

Let $D_R(A,B)$ denote (2) of the [main proof](proof.md), extended bilinearly to observables. An equivalent formula with two independent reference copies (superscripts) is
$$
 \frac12\,\mathbb E_0\left[(A^1-A^2)(B^1-B^2)
 \prod_{g\in R}(X_g^1+X_g^2)\right].                       \tag{4}
$$
Constant shifts of either insertion have no effect. We may distinguish every copy in this product. An incompatible boundary gives zero by flipping spins in both copies at a site. If the two marked edges share no cycle, the coefficient is also zero. Indeed in the graph with support $R$ and the two marks, edges in distinct blocks have independent dot-product families at the reference measure. Split at a cut vertex and condition on its spin. The conditional laws of the two invariant families do not depend on that spin by rotation invariance. Repeat over blocks and connected components. The graph fact used here is that two distinct edges of a nontrivial biconnected block lie on a common cycle, as seen by subdividing the edges and applying the two-path form of Menger's theorem. Parallel edges are immediate. Exponential tilts on the given support preserve this independence. Hence the covariance numerator vanishes identically in those variables.

Set $r_0=2\lfloor r/2\rfloor$ for an exponent and $W=M(p_0 e+q_0 f)>0$. By the absolute-value estimate (3) in the main proof, $|D_R|\le 2^{|R|+1} W$. For different pairs, $W=m_{p_0}m_{q_0}$, where $m_i$ is the $i$th moment of an independent inner product. This factorization holds with one common site as well.

For a minimal admissible $F$, choose a simple cycle through both marks. Its unmarked edges form a forest (possibly empty). Every remaining edge of $F$ lies in another forest, since otherwise we could delete a cycle while retaining parity and the chosen cycle. In particular $|F|\le2(m-1)$. We prove
$$
 D_F(X_e^p,X_f^q)\ge c(m,n)\, W \qquad(c(m,n)>0).             \tag{5}
$$
Granting (5), assign each nonminimal admissible $R$ to one minimal $F\le R$ and write $R=F+T$. Since $(F+T)!\ge F!T!$ componentwise, the whole absolute remainder assigned to $F$ is bounded by
$$
  2^{|F|+1} W\,\frac{K^F}{F!}\left[\exp\left(2\sum K_e\right)-1\right].
$$
It suffices to choose $2^{2(m-1)+1}(e^{2\epsilon}-1)<c(m,n)$. All sums converge absolutely. This proves the statement and strictness criterion from (5).

## 3. Preliminary rules

First, if $e=f$ and the parities agree, the empty multigraph is minimal. Two odd powers give $m_{p+q}$, and two even powers give $m_{p+q}-m_p m_q$. For opposite parities, take $p$ even. A minimal interaction is a simple path between the two terminals, of length $l$. Parity forces all its edges into the same copy as the odd bond. Integrating the private path spins gives $n^{1-l}(m_{p+q+1}-m_p m_{q+1})$. In all cases (5) follows from $m_{j+2}/m_j=(j+1)/(n+j)\ge1/n$ for even $j$ and
$$
 m_{i+j}/(m_i m_j)\ge 3n/(n+2)
$$
for even $i,j\ge2$ by the increasing adjacent moment ratios.

For distinct marks of odd powers, the unmarked part of a simple cycle through them already has the required boundary, so it is all of $F$. The split negative term is impossible. For disjoint marks each of the two remaining paths joins an endpoint of one mark to one of the other, and for incident marks the common odd site in each insertion is missed. Hence $D_F=M(p e+q f+F)$, which has (5) by (3) of the main proof.

For the remaining cases use the following local rules.

* A private vertex of unmarked degree two, with no marked endpoint there, forces both edges into the same copy. Replacing their path by a single edge supplies a factor $1/n$. A return to the same neighbour is a removable parallel pair and is impossible at such a site under minimality. Whenever paths are suppressed, a smaller admissible subgraph downstairs lifts by taking the entire paths for retained edges. Conversely a simple mixed cycle projects through private degree-two vertices.
* At an endpoint of an even mark $ab$ with no other mark there and exactly two incident interaction edges, one may replace the observable $X_{ab}^p$ by $\lambda_p Y_{ab}$, where
$$
 Y_{ab}=X_{ab}^2-\mu,\qquad \mu=1/n,\qquad
 \lambda_p=\frac{m_{p+2}-\mu m_p}{m_4-\mu^2}.
$$
Indeed centre it at $m_p$ in (4). The two edges have to be of the same colour (reference copy), and they must match the centred term for a nonzero contribution. Only the projection onto traceless quadratics enters, with the stated coefficient by rotational symmetry and testing against $Y_{ab}$. Equivalently the conditional integral against two linear factors is a traceless invariant tensor with axis $\sigma_b$. The ratio $\lambda_p/m_p$ is uniformly positive by the moment recursion.
* Put $L=2/[n(n+2)]$. For a unit vector $x$ let $Q(x)=xx^\top-I/n$, and put $T(x,y)=(xy^\top+yx^\top)/2-(x\cdot y)I/n$. With colon denoting the matrix inner product, $Y_{ab}=Q(a):Q(b)$, using site letters also for their spins. The fourth-moment formula gives
$$
 E_a[Q(a)(a\cdot x)(a\cdot y)]=L T(x,y),\qquad
 \|T(x,y)\|^2=\tfrac12+(\tfrac12-1/n)(x\cdot y)^2.
$$
Two copies of an edge from $a$ to $x$ therefore transfer $Y_{ab}$ to $L Y_{xb}$ after summing colours. If both ends $a,b$ have the same two distinct neighbours $x,y$ using four edges, integration transfers it to $L^2(1/2-1/n)Y_{xy}$. Indeed the centred insertion requires all four edges in its own copy, and the constant from the squared norm cancels in the difference of copies. The factor is strictly positive for $n\ge3$.
* If $a,b$ each have degree two in the interactions and the three edges are $xa,ab,by$, then they transfer $Y_{ab}$ to $(m_4-\mu^2)X_{xy}/n$. All three edges must be in the same copy as the centred insertion. The integral is proportional to $x\cdot y$ by symmetry, with coefficient obtained by taking the trace. Here $a,b$ are private to this mark.

All transfers remove the indicated interaction edges. The first two transfers of the quadratic preserve even parity of the new mark, and the three-edge transfer produces an odd mark. In each application below the neighbours required to be distinct really are distinct by the mixed-cycle condition. A transfer producing coincident marks uses the first case of this section.
## 4. One even power and one odd power

Take $A$ on $ab$ even. Designate the odd bond $B$ by a single distinguished edge $h$ carrying its odd power $q$, and put $X=F+h$ as a graph. This graph is even. The cycle condition says that there is a simple $a$–$b$ path $P$ through $h$. On removing $P$, the odd vertices are $a,b$, so there is a second simple path $J$ joining them. There is no leftover edge since any leftover is even and could be removed. This argument applies to **every** simple $a$–$b$ path through $h$. In particular each such path must visit every degree-four vertex.

Suppress interior vertices private to one of these paths. An unmarked segment contracts by Section 3. For a segment containing $h$, all edges follow the colour of $B$ in (4). Integrating a private endpoint of $h$ against the next linear factor uses
$$
 E_v[(u\cdot v)^q(v\cdot w)]=m_{q+1}(u\cdot w).
$$
Thus a longer distinguished segment becomes a distinguished linear edge with a positive factor $m_{q+1}$ and ordinary path factors for further suppressions. The ratio $m_{q+1}/m_{q-1}\ge1/n$ is uniform. A one-edge distinguished segment retains its original odd power. This contraction preserves minimality since paths through the contracted mark lift through the original mark.

The two paths now visit the same interior sites, in possibly different orders. If there are no such sites, they are parallel, the marked one possibly of higher odd power. The result follows as in the coincident-pair calculation. Otherwise $a,b$ have degree two in $X$. At least one end is away from the distinguished edge and permits the quadratic projection in Section 3.

Number the $k\ge1$ common interior sites in the order of $P$. Place the mark between positions $i$ and $i+1$, with $a$ at position zero and $b$ at $k+1$. If the first site of $J$ is $j\le i$, taking the first edge of $J$ and the suffix of $P$ is a marked path. Thus $j=1$ since it cannot miss any common site. These two initial edges are unmarked and the double-edge transfer applies. The symmetric argument at the final end applies if the last site $l$ of $J$ has $l>i$, forcing $l=k$. In each case the new paths satisfy the same minimality by lifting at that end.

Otherwise $l\le i<j$. Follow the first edge of $J$, then $P$ backwards from $j$ to $l$, then the final edge of $J$. This is a simple marked path, so $j=k,l=1$. The two ends see exactly the same two distinct neighbours by four unmarked edges. Use the two-end transfer of Section 3. The remaining paths run between sites $1,k$ and the recovered marked path can always be extended back through the removed ends. Thus any smaller admissible choice would lift, proving minimality after the transfer. Each step reduces the graph and preserves strict positivity.

## 5. Two even powers

Now $F$ itself is even. Its mixed-cycle condition for the two marked pairs is especially simple.

**One shared terminal.** Write the marks as $ab,ac$. The required path in $F$ joins $b,c$ avoiding $a$. The same removal argument as in Section 4 writes $F$ as that simple path $P$ and a second $b$–$c$ path $J$. Each path avoiding $a$ must visit every degree-four site. Both $b,c$ have degree two, so project both arms. Suppress all private degree-two vertices other than the terminals. If there is a common interior site, at least one end of $J$ goes first to a common site rather than to $a$. Following this first edge, then the remainder of $P$, must visit all common sites, so the first edge is doubled. Transfer that end and repeat. With no common site, $F$ consists of a direct $bc$ and either another $bc$ or the path $bac$. Each gives a positive coefficient. In fact only monochromatic assignments contribute because all vertices on that cycle have degree two and both quadratic marks are centred at the free mean. In the parallel case integrate $a$ to get $L Y_{bc}$ and use $E[Y_{bc}X_{bc}^2]=m_4-\mu^2>0$. In the triangle case integrate $b,c$ at fixed $a$, using
$$ E_b[Y_{ab} X_{ab}\, b]=(m_4-\mu^2)a $$
twice. The common-site condition is preserved at each step since a smaller path would lift.

**Four distinct terminals.** Write the two sides as $\{a,b\}$ and $\{c,d\}$. The condition is two vertex-disjoint paths linking the sides, with either pairing of endpoints. Call such a pair a linkage. Minimality now means that no proper even subgraph retains a linkage. Suppress private degree-two vertices. No three parallel edges can occur since two could be removed leaving the same support. Use the following reductions on either side when available.

1. A terminal of degree two joined twice to the same neighbour transfers to that neighbour. It cannot be the other terminal on its side.
2. Two degree-two terminals on a side having the same two distinct neighbours permit the two-end transfer.
3. Two degree-two terminals on a side joined by an edge permit the three-edge transfer. The two other neighbours are distinct, since a linkage must leave this side at different vertices.

Project the relevant mark once before transferring. For the first reduction a linkage must exit at the double neighbour. For the second it must exit at both neighbours. For the third it must use the two outgoing edges, so replacing this side and its three edges by a single odd mark is precisely the mixed-cycle condition with that new mark. In each case a cycle through the old marks projects to a cycle through the new marks and conversely by expanding the indicated paths. The same assertion holds when a new endpoint coincides with an opposite terminal, with a length-zero arm allowed. Expansion of a smaller admissible interaction contradicts minimality. Removed edges have the required parity by the transfer rules. This gives an induction using the already proved cases when needed.

It remains to bound the size of a reduced graph with no such move.

## 6. Why only three interior vertices need to be checked

Choose a linkage. Its complement must be a forest since any cycle there could be deleted. Its odd vertices are the four terminals. Each terminal has degree one in the linkage and at least one in the forest. Every interior site has even degree at least four before deleting the linkage and hence at least two in the forest.

Consequently the forest consists of two paths with terminal endpoints, or is a tree with four leaves and a single interior branch of degree four, or is a tree with three leaves and a single branch of degree three at a terminal. This follows by summing degree minus two in each tree. In particular at most one terminal can have degree four. An interior vertex missed by the linkage has degree at least four in the forest. Only one such miss is possible, and then it is the unique branch, has degree four and all terminals have degree two in the original graph.

Suppose first that every linkage visits every interior vertex. Pick a side with two degree-two terminals and orient the two paths from there. Consider the other edge from each start. It cannot go to the other start by reduction 3. An edge to its own path must duplicate the first edge since otherwise it would skip an interior vertex. This is reduction 1. If both go across to the opposite path, switch the two initial edges and use the two corresponding suffixes. These paths are disjoint. Neither can skip an interior vertex, so both new edges reach the first site on their respective opposite path. This gives reduction 2.

Otherwise choose a linkage missing one vertex $w$. Its complementary tree has four branches meeting at $w$, with the four terminals as leaves. In particular an unused terminal edge goes to an interior vertex, never another terminal. It cannot meet its own path since a shortcut would miss $w$ and another vertex, or give a doubled terminal edge. If neither terminal on a side meets $w$, both go to the opposite path and switching as above forces reduction 2. Thus **each side has a terminal joined to $w$**.

Write the linkage as $a$ to $c$ and $b$ to $d$. We can bypass all interior vertices of the first path as follows.

* If both $a,c$ meet $w$, use $a,w,c$ and leave the other path intact.
* If only $a$ meets $w$ among these two, $d$ meets $w$ and $c$ has an edge to an interior point of the second path. Use $a,w,d$ and the prefix from $b$ up to that point followed by the edge to $c$. The reversed case is identical.
* If neither meets $w$, both $b,d$ do. The first case applied to the second path shows it has at most one interior vertex, since no linkage can miss two. Both $a,c$ must be joined to that one vertex. Use it between $a,c$ and $w$ between $b,d$.

In every case the first path has at most one interior vertex. The same holds for the second. Together with $w$ this gives at most three interior vertices. All have degree four because the complementary tree has used its unique branch at $w$.
## 7. Finite check of the terminals

The only untreated graphs therefore have four terminals of degree two and zero to three further sites of degree four, with no edge of multiplicity greater than two. At every terminal the even power projects, so it suffices to take $X_{01}^2,X_{23}^2$ by constant cancellation. [The first check](cores.py) generates all such graphs by filling vertex degrees in order. It rejects the three terminal reductions, identifies graphs up to within-side exchanges, side exchange and interior relabelling, enumerates both disjoint paths directly and checks all proper even subgraphs. [Its output](cores.txt) gives the three survivors below. A string $ij$ lists an edge.

| Sites | Interaction edges | Constant after translation |
|---|---|---:|
|5|02 04 13 14 24 34|55080|
|6|02 04 14 15 25 34 35 45|379080|
|7|04 05 14 16 24 25 35 36 46 56|703080|

For $s$ sites the checked polynomial is
$$
 \left.n^{2s}(n+2)^s D_F(X_{01}^2,X_{23}^2)\right|_{n=3+x}.
$$
Its coefficients are all nonnegative with positive constant. In a product of two independent spherical moments the total degree at each site is four. The two-copy denominator there is $n(n+2)$ or $n^2$. Each closed circuit in the contractions gives one factor $n$. This proves the clearing rule. It also bounds the resulting degree by $3s$, since the number of circuits is at most the number of active site-copy pairs (each circuit uses at least two edges, and degrees are at most four).

[The second check](audit.py) chooses terminal neighbours directly, fills only interior edges, tests linkages by the vertex-cut criterion and checks removal of each single cycle. A smaller admissible even subgraph would leave a nonempty even complement, so one such cycle would suffice. It then integrates sites recursively and evaluates the cleared difference at $3s+1$ distinct integers, proving the polynomial identities by interpolation. The [audit output](audit.txt) records all three checks. Neither calculation samples coupling strengths.

## 8. Uniformity and scope

All reductions use only graphs of bounded size, positive factors depending on $m,n$, and the following exponent-dependent comparisons. A projected even mark contributes $\lambda_p$ bounded below by a positive multiple of $m_p$. A suppressed odd power contributes $m_{q+1}\ge m_{q-1}/n$. If it reaches a coincident-pair calculation its contribution is controlled by Section 3, with any already transferred arm of fixed degree. In particular a fixed additional even power changes the normalization by at most a fixed factor in either direction by the same moment recursion. A centred quadratic can be replaced by the uncentred square inside (4). Two distinct original bonds have normalization equal to the product, even at a shared endpoint. Starting with a coincident pair was covered separately. Finally the number of initial minimal multigraphs at fixed $m$ is finite, and every peeling step reduces their size. These facts give the common positive lower bound (5), concluding the proof.

The theorem gives an interval of small total coupling including arbitrary zero patterns and arbitrary relative scales. It does not show positivity at intermediate couplings or for arbitrary products across different bonds on a sparse support. It does not settle the original counterexample search.
