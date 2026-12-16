# Treewidth at the two planar percolation thresholds

Denis Titov · Independent researcher

## 1. Statements

Here and below all logarithms are natural. Use the models of [Li and Müller, Adv. Appl. Probab. 49 (2017), 49–60](https://doi.org/10.1017/apr.2016.78), [published text, §5 p. 59](https://dspace.library.uu.nl/bitstream/handle/1874/359495/on_the_treewidth_of_random_geometric_graphs_and_percolated_grids.pdf?sequence=1).

* $\Gamma(L,p)$ retains the vertices of the $L$ by $L$ square grid and keeps each nearest-neighbor bond independently with probability $p$.
* $G(n,r)$ uses $n$ independent uniform points in $[0,\sqrt n]^2$. Pairs at Euclidean distance at most $r$ are joined. Here $r_c$ is the critical connection distance for the unit-intensity infinite Poisson graph.

**Theorem 1 (grid).** There are constants $K,c>0$ such that for $p\le1/2$ and integers $t\ge1$,
$$
      \Pr(\operatorname{tw}\Gamma(L,p)\ge t)\le K L^2 e^{-c t^2}.       \tag{1}
$$
For each fixed $0<p\le1/2$, with probability tending to one,
$$
            \operatorname{tw}\Gamma(L,p)=\Theta(\sqrt{\log L}).
$$
The order for $p<1/2$ is known from Li and Müller, Theorem 1.2. The point here is the critical endpoint and a tail uniform up to that endpoint.

**Theorem 2 (geometric graph).** For any sequence $r=r(n)$ with $\liminf r>0$ and $r\le r_c$ eventually,
$$
         \operatorname{tw} G(n,r)=(1+o_{\mathbb P}(1))
                  \frac{\log n}{\log\log n}.                         \tag{2}
$$

In particular these estimates contradict the positive powers $L^{91/96+o(1)}$ and $n^{91/192+o(1)}$ proposed in Conjectures 5.3 and 5.2 respectively in the published version. The numbers are 5.5 and 5.4 in the [earlier manuscript](https://www.math.rug.nl/~tobias/Papers/twRGG.pdf). Theorem 2 also gives an affirmative answer to the **first bullet of Question 5.1** of the same paper for the stated subcritical sequences. The leading constant is one. This does not decide their second bullet asking for exact equality with the clique number, or Conjecture 5.1 above criticality. The lower bounds are elementary rare dense regions. The upper bounds use neither conjectural arm exponents nor estimates of the size of the largest cluster.

## 2. A deterministic separator reduction

Embed a finite graph with every edge of sup length at most one. Write $B(x,s)$ for a closed sup ball. Rescale the geometric model by $1/r$, keeping the Euclidean connection rule. A bramble is a family of connected vertex sets pairwise touching, by intersection or an edge. Its order is the minimum cardinality of a vertex set meeting every member. Use Seymour–Thomas duality as stated in [Mazoit, Theorem 1](https://arxiv.org/abs/1309.2266). Treewidth at least $t$ implies a bramble of order greater than $t$.

Choose a member of minimum **geometric** diameter $d$ in sup norm and a vertex $a$ of this member. Every member meets $B(a,d+1)$ by touching. There are two alternatives for any cutoff $D\ge32$.

1. If $d<D$, some ball of radius $D+2$ centered on the integer lattice contains more than $t$ vertices. Indeed all vertices in the original ball form a hitting set, and rounding its center costs at most one.
2. If $d\ge D$, set $R=\lfloor d/8\rfloor$. Cover $B(a,d+1)$ by boxes $B(x,R)$ with $x\in R\mathbb Z^2$, retaining those that intersect it. There are at most $M=625$ such boxes since $d+1<8R+9$ and $R\ge4$. Each bramble member meets one box and also has a vertex outside $B(x,2R)$, as its diameter is at least $8R$. Define $N(x,R)$ as the maximum number of mutually **vertex-disjoint** paths from $B(x,R)$ to the complement of $B(x,2R)$. By vertex Menger, allowing the separators to include terminals, each box has a hitting set for all such paths of size $N(x,R)$. This version follows by giving every split vertex, including terminals, unit capacity, and every other arc capacity larger than the graph order. The union of the hitting sets meets the entire bramble. Thus some box has
$$
                    N(x,R)\ge q=\lceil t/M\rceil .                     \tag{3}
$$

In (3) only centers with an inner box meeting the sample are needed. No independence of different bramble members or of these covering boxes is required. The argument works for the geometric graph even when its edges cross without sharing endpoints.

## 3. Tail of the number of disjoint paths

Work first in the infinite grid at $p=1/2$ and in the infinite Poisson model at criticality, scaled to connection distance one. In the latter the intensity is $r_c^2$, and the occupied Boolean set is the union of closed radius-$1/2$ disks. Its critical threshold agrees with that of the graph, by intersection of the disks. A graph path draws a continuous occupied path by straight interpolation. Constants in this section can differ for the two models.

We prove for integers $R,q$ larger than absolute constants that
$$
              \Pr(N(x,R)\ge q)\le A\exp[-c q\min(q,R)].               \tag{4}
$$
This is a local version of the multiple-crossing method in [Aizenman, Theorem 3 and discussion after (3.10)](https://arxiv.org/abs/cond-mat/9609240). We give details to specify vertex disjointness, localization and the microscopic cutoff in the Poisson case.

### Fixed-ratio boxes

There is $\kappa>0$ such that for all sufficiently large integers $h$ and lattice centers $y$, the probability of a graph connection from $B(y,h/2)$ to outside $B(y,h)$ is at most $1-\kappa$. In the bond model use the critical dual closed circuit in the annulus. The required crossing lower bound follows from planar duality at one half and Russo–Seymour–Welsh, for example [Duminil-Copin, Manolescu and Tassion, Appendix A](https://arxiv.org/abs/2111.14414). In the Boolean model use [Ahlberg, Tassion and Teixeira, Theorem 1.1(ii)](https://arxiv.org/abs/1605.05926) and the occupied/vacant rectangle crossing alternative. Fixed disk radius satisfies their moment hypothesis.

In more detail use four strips, with top strip $[-7h/8,7h/8]\times[5h/8,7h/8]$ relative to $y$, the other three obtained by rotation. A long vacant crossing in each strip blocks all occupied paths out of the annulus. Adjacent crossings intersect in the corner squares by planarity. In the continuum the failure of the short occupied crossing gives the long vacant crossing, with the occupied set a finite union of closed disks locally. For the grid use the corresponding dual strips rounded by at most a bounded distance. The constants are uniform by fixed aspect ratios and the slack at both boundaries. Positive association of the decreasing events gives a positive joint lower bound.

Let $Y(y,h)$ count the maximum disjoint connections for this last graph event, stopped at first exit. They use vertices inside $B(y,h+1)$. Disjoint vertex paths have disjoint bond witnesses in the lattice or disjoint point witnesses in the Poisson graph. Geometric intersections of the occupied disks of different paths do not invalidate disjoint point witnesses. Apply the increasing BK inequality, in the continuum [van den Berg, 1996, §2](https://ir.cwi.nl/pub/2208/2208D.pdf), iteratively in the bounded box. It gives
$$
          \Pr(Y(y,h)\ge j)\le(1-\kappa)^j,\qquad
          \mathbb E e^{\theta Y(y,h)}\le B
$$
for some $\theta>0$ and $1<B<\infty$, uniformly. Paths in a finite sample are bounded by those of the infinite model by restriction whenever the sample comes from that model.

### Thin independent shells

Choose a small constant $\gamma>0$ below and put $s=\lfloor\gamma\min(q,R)\rfloor$, $h=\lfloor R/(5s)\rfloor$. Increase the lower thresholds on $q,R$ so $s\ge1$ and $s\ge\gamma\min(q,R)/2$. Take $\gamma$ small enough for $h\ge32$ and for the fixed-ratio estimates, with $h\ge R/(10s)$.

For $i=0,\ldots,s-1$ put a net of integer centers $y$ along the square perimeter of radius $u_i=R+5ih+h$ about $x$. On each side divide into equal subintervals of length between $h/10$ and $h/5$ before rounding to integer sites, retaining corners once. This is possible by taking $\lceil 10u_i/h\rceil$ intervals. The number of centers is at most $C_1s$ since $u_i\le2R$. The boxes $B(y,h+1)$ can be partitioned into at most $C_2$ disjoint subfamilies within each shell, meaning boxes in one color are disjoint. Indeed along each of four sides only boundedly many centers lie within $2(h+1)$ of one center, so greedy coloring suffices. Between different shells **all** boxes are disjoint because the radii differ by at least $5h$.

Any crossing counted by $N(x,R)$ first reaches sup radius at least $u_i$ at a vertex of radius at most $u_i+1$. Assign it to a nearest net point within $h/2$. The path must subsequently exit $B(y,h)$, since $u_i+h<2R$. Thus $q$ disjoint crossings imply $\sum_y Y(y,h)\ge q$ in each shell. Some color has sum at least $q/C_2$. Independence within that color and the exponential moment bound give a per-shell probability at most
$$
         C_2 \exp[-\theta q/C_2+C_1s\log B].
$$
The covering and coloring constants are independent of $\gamma$. Take $\gamma$ small enough that $C_1\gamma\log B\le\theta/(2C_2)$. For sufficiently large $q$ this gives $\exp(-c_1q)$ per shell. The necessary events across the $s$ shells depend on disjoint regions. Multiplying proves (4). Monotonicity extends the upper bounds to lower densities.

## 4. The lattice

Fix $D$ sufficiently large for (4). The small-diameter alternative costs a bounded number of vertices. For $t$ sufficiently large only (3) remains. A lattice crossing has to touch the integer perimeter at radius $R$, which has $8R$ vertices. Hence $q\le8R$ or the event is impossible. Formula (4) is therefore at most $A e^{-c' q^2}$ after enlarging the fixed cutoffs. At a given integer $R\le L$ there are at most $C(1+L/R)^2$ possible net centers from Section 2. Summing over $R$ gives at most $C'L^2$ centers with scales, and proves (1), adjusting $K,c$ for bounded $t$.

For the reverse estimate pack disjoint $k$ by $k$ squares, $k=\lfloor a\sqrt{\log L}\rfloor$. Each has probability $p^{2k(k-1)}$ of being intact. For $a>0$ sufficiently small the number of trials times this probability tends to infinity. Independence gives an intact grid with high probability. Its treewidth is at least $k-1$ by the bramble of all unions of one row and one column, since fewer than $k$ vertices miss some row and some column simultaneously. This finishes Theorem 1.

## 5. The continuum

For the upper bound it suffices by coupling to take $r=r_c$. Fix $\epsilon>0$, let $t=\lceil(1+\epsilon)\log n/\log\log n\rceil$, and take $D=K_0\log t$, where $K_0$ is large but fixed. The following two probability estimates use different convenient ensembles.

* Small diameter. Directly in the binomial model after rescaling, a box of radius $D+2$ has expected occupancy at most $\mu=C(D+2)^2$. For each fixed lattice center the binomial probability of at least $t$ points is at most $(e\mu/t)^t$. There are $O(n)$ centers of relevance. Since $\log\mu=O(\log\log t)=o(\log t)$, the union probability is at most $n^{-\epsilon+o(1)}$. No conditioning loss is paid here.
* Large diameter. Poissonize at the corresponding critical intensity in the rescaled square, whose expected count is $n$. The total number of centers and integer scales in (3) is $O(n)$ by the same sum as before. For $d\ge D$ we have $R\ge D/16$ eventually and $q\ge t/M$. For each fixed $K_0$, eventually $q\ge D/16$ too. Thus (4) and the union bound give $O(n)\exp[-c_2K_0 t\log t]$, with $c_2>0$ independent of $K_0$. Restriction from the plane only decreases the event. Conditioning on exactly $n$ points costs $O(\sqrt n)$ by Stirling, so choosing $K_0$ large makes the probability vanish.

For the lower bound work in the original square and fix $0<r_0<\liminf r(n)$. Pack $\Theta(n)$ disjoint boxes of side $r_0/3$. The points in each box form a clique. Under Poissonization with intensity one their counts are independent with fixed positive mean. For $k=\lfloor(1-\epsilon)\log n/\log\log n\rfloor$ and $0<\epsilon<1$, the probability of exactly $k$ points in a box is $n^{-1+\epsilon+o(1)}$ by Stirling. The probability that none succeeds is at most $\exp[-n^{\epsilon+o(1)}]$. Conditioning on exactly $n$ points still gives a vanishing failure probability. A clique of size $k$ gives a bramble of $k$ singleton sets. This proves (2).

The difference in orders comes from bounded lattice occupancy versus possible local cliques. A large critical cluster does not force large treewidth. The [circuit implication](circuits.md) uses the lattice tail, including its uniformity at the critical point.
