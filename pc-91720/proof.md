# Triangle closure from the hypercube has threshold of order $1/n$

Denis Titov · [PC-91720](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91720)

## 1. Result

Let $Q_n$ be the graph of Hamming distance one on $\{0,1\}^n$. Start with all its edges. Each other unordered pair is independently permitted with probability $p$. In each round, add every permitted edge whose endpoints already have a common neighbor. Let $s_n(p)$ be the probability of occupying all permitted edges and write

$$
p_c(n)=\inf\{p: s_n(q)\ge 1/2\text{ for all }q\in[p,1]\}.
$$

**Theorem.** For $c=1/100$ and $C=2^{20}$,

$$
s_n(c/n)\longrightarrow 0,\qquad
\inf_{C/n\le p\le1}s_n(p)\longrightarrow 1.
$$

Consequently $p_c(n)=\Theta(1/n)$. The constants are chosen for simplicity. No sharp constant or sharp transition is asserted.

This answers the order question in [Gravner and Kolesnik, Open Problem 6.5](https://arxiv.org/abs/1910.01800v2) as specified in [Xiaotian Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17983). The fixed-degree result in their Theorem 1.1 does not give uniform constants here. A Gray path uses very few of the initial edges. We use the degree in the witness count and the full cube geometry to make simultaneous connections. The problem of finding a saturating tree *inside* a random graph, as in [Cohen Antonir et al.](https://arxiv.org/abs/2507.05697), has a different initial graph and quantifier.

## 2. A short description of a possibly shared witness

Fix one derivation for every occupied noninitial edge. Choose two parents present in a strictly earlier round and sharing a vertex to make its triangle. The parents of an edge $\{u,v\}$ are $\{u,w\},\{w,v\}$ for some $w$. The resulting dependency graph is acyclic. For an occupied edge $e$ write $b(e)$ for the number of **distinct noninitial edges** in its ancestry including itself. For an initial edge set $b=0$. We have

$$
b(e)\le 1+b(e_1)+b(e_2).
$$

We claim that the probability of existence of any such witness of size $b\ge1$, for any choice of root or legal parents, is at most

$$
2^n\,4^b(n+b)^{b+1} p^b. \tag{1}
$$

Orient the root for traversal from one endpoint to the other. Visit a noninitial edge for the first time by recursively traversing the two parents in path order. At a repeated noninitial edge, stop recursion and refer to its first visit. That earlier visit is already complete. Indeed the only pending calls are ancestors on the current recursion stack, and a repeat of one of these would be a cycle. Stop also at every initial edge. This gives a rooted ordered full binary tree with exactly $b$ internal nodes and $b+1$ leaves. Each leaf is either a coordinate flip or a reference to a completed node.

Here is a decoder. Choose the starting vertex, the tree shape and one of $n+b$ labels for each leaf. Number internal nodes by preorder. Keep a current vertex, initially the chosen start. A flip moves the current vertex in the recorded coordinate. A reference moves from the current vertex to the other endpoint of the recorded unordered edge. On entering an internal node save the current vertex. On leaving it, record the edge from the saved vertex to the new current vertex. Thus even a reference traversed in reverse needs no orientation bit. The intermediate vertex of each triangle is the current vertex between its two children.

Discard invalid records, including a reference without a completed edge incident to the current vertex, a loop, or any failure of the $b$ internal edges to be distinct and noninitial. For each remaining record those specific $b$ independent permissions are necessary. There are at most $4^b$ tree shapes by the Catalan count. This proves (1). In particular, the power of $p$ counts distinct permissions even when unfolding the derivation would use an edge many times.

The endpoints of the root are connected by the initial edges recorded as flip leaves. This follows by induction in order of completion, since a reference uses an already established connection. This subgraph has at most $b+1$ distinct initial edges, so the Hamming distance of the root is at most $b+1$.

If any antipodal edge is occupied, some noninitial edge has $b\ge n-1$. Choose one of minimal such size. Each of its parents has smaller size and therefore size at most $n-2$. It follows that $n-1\le b\le 2n-3$. At $p=c/n$, (1) and a union bound give

$$
\Pr(\text{any antipodal edge occupied})
 \le 3n\,2^n\sum_{b=n-1}^{2n-3}(12c)^b=o(1).
$$

On the other hand, all $2^{n-1}$ antipodal pairs are noninitial for $n\ge2$. The probability that none is permitted is at most $\exp(-c2^{n-1}/n)$. This proves the first limit. It only uses failure at one density, as required by the definition of $p_c$.

## 3. A directed shortest path estimate for independent site marks

In a $d$-cube with opposite endpoints usable for free, independently mark every internal vertex with probability $q>0$. Consider paths flipping each coordinate once. Put $R=4e/(dq)$. For $R<1$ we have

$$
\Pr(\text{no path with every internal vertex marked})\le R/(1-R). \tag{2}
$$

Indeed, the count $X$ of such paths has mean $d!q^{d-1}$. For two independent uniform permutations of the flips let $J$ count their common internal vertices. A common vertex requires the same level in both paths. Then

$$
\frac{\mathbb E X^2}{(\mathbb E X)^2}
=\mathbb E q^{-J}
=\sum_{r=0}^{d-1}(q^{-1}-1)^r
\sum_{\substack{a_1+\cdots+a_{r+1}=d\\a_j\ge1}}
\frac{\prod_j a_j!}{d!}.
$$

To see the expansion, select a subset of $r$ common internal levels. Its gaps, including both ends, are the $a_j$. Given the first path, the second may permute the steps within each gap. Other coincidences are allowed.

For $h\ge2$,

$$
\sum_{j=1}^{h-1}j!(h-j)!\le 4(h-1)!.
$$

For $h\ge4$ the two end terms contribute $2(h-1)!$ and each remaining term is at most $2(h-2)!$. The smaller cases are immediate. Inducting on $r$ by summing first over $a_1$ now bounds the inner numerator sum by $4^r(d-r)!$. Also $d!/(d-r)!\ge (d/e)^r$, since the geometric mean of the largest $r$ factors is at least that of all $d$ factors and $\log(d!)\ge d\log d-d$. Thus the relative variance is at most $\sum_{r\ge1}R^r$. Chebyshev gives (2).

## 4. Common neighbors for all pairs

Take $p\ge C/n$ and $n$ sufficiently large. Use independent Bernoulli marks $B_{x,z}$ of probability $q=C/(2n)$ for every **ordered** pair of different vertices. On each noninitial unordered pair, require permission if either direction is marked. The probability of this is $2q-q^2\le p$. When neither is marked, top up independently with probability $(p-2q+q^2)/(1-q)^2$. This constructs exactly the required independent permissions. Marks on initial edges are auxiliary and need no permissions.

For a fixed root $x$, a path of cube steps starting at a neighbor of $x$ can be used to occupy edges from $x$ to successive path vertices provided each subsequent vertex $z$ has $B_{x,z}=1$ and the path avoids $x$. At each step use the preceding occupied edge from $x$ together with the initial cube edge of the step. We call this path a certificate from $x$. Certificates only assert eventual occupation, which follows by induction also in the synchronous process.

Fix $x\ne y$. Partition the coordinates into $A,B,F$ with $|A|=|B|=\ell=\lfloor n/3\rfloor$ and $|F|=f=n-2\ell$. Enumerate $A$ and $B$ separately. For trial $i=1,\dots,\ell$ use the following two subcubes.

* From $x$, start at $u_i$ obtained by flipping the $i$th coordinate of $A$ in $x$. Hold the entire $A$ pattern of $u_i$ fixed.
* From $y$, start at $v_i$ obtained by flipping the $i$th coordinate of $B$ in $y$. Hold the entire $B$ pattern of $v_i$ fixed.

The two subcubes avoid their respective roots. Their intersection allows every pattern on $F$, regardless of the distance between $x$ and $y$. In this intersection keep targets $z$ whose pattern on $F$ is at distance at least $f/4$ from **each** of $x_F,y_F$. Their number $N$ is at least $2^{f-1}$ for all large $n$. Indeed each bad fraction is at most $4/f$ by the binomial variance. The distances from $u_i$ and $v_i$ to each retained target are both at least $n/12$.

Let $Y$ count retained targets with both endpoint marks $B_{x,z}=B_{y,z}=1$. It is binomial with mean $\mu=Nq^2$. Given the two marks for a **single** target, (2) applies to the subcube of shortest paths from either seed to that target, using the corresponding root's row of marks. Each failure probability is at most $\eta=R_*/(1-R_*)$ where

$$
R_*=\frac{96e}{C}<\frac{288}{2^{20}}.
$$

Let $Z$ count doubly marked targets lacking at least one of these two paths. Linearity gives $\mathbb E Z\le 2\eta\mu$. We did not condition on the marks of other targets, which can occur as internal vertices. No independence between their path events is needed. Thus the probability of failure in the trial is bounded by

$$
\Pr(Y<\mu/2)+\Pr(Z\ge\mu/2)\le 4/\mu+4\eta < 2^{-8}
$$

for all sufficiently large $n$, uniformly in the roots, since $\mu\ge 2^{f-1}q^2$.

For a fixed pair of roots the trials are independent. In the $x$ row they use disjoint subcubes because the fixed $A$ patterns differ. In the $y$ row the fixed $B$ patterns differ. The two rows are independent even for the two directions of $\{x,y\}$. The construction of certificates tests only the auxiliary marks and deterministic cube edges.

A successful trial gives a common occupied neighbor $z\ne x,y$. A union bound over fewer than $4^n$ pairs shows that the probability that any pair lacks such a certificate is at most

$$
4^n\,2^{-8\lfloor n/3\rfloor}=o(1).
$$

After all the certified paths have been used, every permitted edge is present or can be added in the next round. In fact all these paths need at most $n-\ell$ steps after the initial edges, so saturation holds by round $n-\ell+1$ on this event. The very same successful certificates work with every enlargement of the permissions. This proves the uniform upper bound without assuming that saturation itself is monotone. Together with Section 2 this proves the theorem.

## 5. Scope of verification

The argument gives an asymptotic order. The finite checks in [check.py](check.py) test the witness encoding, the shortest-path identity and the numerical inequalities. The estimates in Sections 2–4 carry the uniform quantifiers.
