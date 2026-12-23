# A local codegree threshold and a parity law for flat binary graphs

## Result

Use the two tests of [PC-90318](https://openrsi.foundation/openrsi-physics/commons/p/PC-090318/) on a finite connected simple graph of order greater than three. Write $d(u,v)=|N(u)\cap N(v)|$ for codegree. **If the order is odd then**

1. **For every vertex $x$ some $b\ne x$ has $d(x,b)\ge 6$.**
2. Every edge lies on more than $r-1$ simple four-cycles, where $r$ is the degree. Equivalently, in every star, each label sees another label of codegree at least four.
3. At each $x$ draw a graph on $N(x)$ by joining label pairs of codegree two. For each $t\ge1$ the sum over all $x$ of its numbers of $t$-cliques is even. This last conclusion holds also for even orders.

There is no order or degree cutoff. In particular the first condition asks for a large intersection at *each* vertex, even if the others have arbitrarily large codegrees. These are necessary conditions. Existence in the remaining case is open here.

## 1. Local data

The graph tests say that distinct codegrees are even and that for edges $xy,bc$ the bit

$$
[v=y]+(1+[v=c])\big(|N(v)\cap N(y)\cap N(c)|+[x\sim c]\big)
$$

is constant on $S_b=N(x)\cap N(b)$. All bit calculations use $\mathbb F_2$. Below we take $b\ne x$ for the indexed supports $S_b$, and retain all nonempty ones, including those with $b\sim x$.

Recall [Majid, Prop. 4.4](https://arxiv.org/abs/2611.39915v2). Three distinct vertices sharing a neighbour have an odd number of common neighbours. Indeed use $b=x$ and compare the bit at $v=y$ with its value at a third label. At a fixed $x$, set $I=N(x)$. Distinct indexed supports are disjoint or meet oddly by the triple rule on $x,b,b'$. Thus they never coincide. Each pair of labels occurs in an odd number of supports and each triple in an even number, by subtracting the common neighbour $x$.

Call a pair of distinct labels $i,j$ **light** if $d(i,j)=2$, and **heavy** otherwise. A light pair occurs in exactly one support. A third label there would force a second occurrence by triple parity. Conversely a support of size two forbids any further occurrence of its pair by the intersection rule. Thus a light pair is exactly a two-element support.

For completeness, transport from $x$ to a neighbour $i$ sends $e_i$ to $e_x$ and $e_j$ for $j\ne i$ to the indicator of $N(i)\cap N(j)\setminus\{x\}$, in the coordinate space on $N(i)$. Write $P_{xi}$ for this matrix. Its columns are orthonormal by the pair and triple rules. Reversal gives its transpose, so it is invertible and the graph is regular. For $b\ne x$ and $v\in S_b$, the $(c,y)$ entry of $P_{vb}P_{xv}$ is the test bit plus $[b\sim y]$. This follows by summing over $N(v)$, with the special columns $v=y$ and $v=c$ as above. In particular the product is independent of $v$. We will only need this equality on squares. Connectedness and the order assumption give $r\ge2$.

## 2. Cutting two stars

We include details of the cut argument from Majid and [Zhang and Cui, §2](https://github.com/OpenRSI-Foundation/physics-commons/issues/3368). For $x\not\sim c$, allowing $c=x$, let $C$ be the incidence matrix between separate copies of $I$ and $N(c)$. All margins are even. In each component with an edge, the restricted matrix satisfies

$$
CC^T=I_{\rm mat}+J,\qquad C^TC=I_{\rm mat}+J
$$

where $J$ is all ones of the appropriate size. Indeed $I_{\rm mat}+CC^T$ has diagonal one and its rows are identical along any column support by the bit test with terminal vertex $c$. Off the component all entries vanish. Reverse the roles for the second equality. The numbers of rows and columns are both odd by multiplying by ones, and equal since each of the two Gram ranks is the corresponding size minus one and the margins vanish mod two. The only nonzero column dependence is the sum of all columns. Any two rows meet oddly and so do any two columns.

A support $S_z$ with $z\notin N(c)$ meets the row set of each such component in zero or an odd number. In fact for the restriction $u$ of its indicator, $C^Tu$ records exactly which component columns it meets, by the intersection rule. If $u_i=1$, then $(CC^Tu)_i=0$ by even row weight. The formula above gives $1+|u|=0$ modulo two.

## 3. A parity law from transporting only chosen labels

At $x$ select a clique of light pairs. Moving across one of its labels $i$ sends it to $x$ and every other selected $j$ to the unique $w_j$ with $S_{w_j}=\{i,j\}$. These are distinct, and each $w_j$ makes a light pair with $x$ at $i$.

To see that $w_j,w_k$ remain light, take a third selected label $k$ and let $S_b=\{j,k\}$. The vertices $w_j,b$ share $j$ and thus have another common neighbour $c$, necessarily outside $I$. The bit for $xi,bc$ equals one at $j$ because the only common neighbours of $i,j$ are $x,w_j$. Its value at $k$ forces $c\sim w_k$. In the cut for $x,c$, the three columns $w_j,w_k,b$ have supports $\{i,j\},\{i,k\},\{j,k\}$. Their sum is zero and they are connected. By §2 they are the entire component. Hence $N(i)\cap N(c)=\{w_j,w_k\}$, which is a two-element support at $i$. This proves the claim.

Consider states consisting of the vertex and an unordered light clique of fixed size $t>0$. Join two states by such a move. Reversal is exact. Each state has $t$ distinct neighbours since the base endpoints are distinct. Each connected component of states is covered by the $t$-cube. Indeed, temporarily order the selected labels. Moving along a numbered label and transporting the numbering gives an involution. Two different numbered moves in either order end at the unique opposite vertex of their square, and both numberings there are identical by the two-step identity in §1. Thus the moves commute. Apply the moves specified by a binary word to a fixed ordered state and then forget the ordering. This gives a map from the cube, bijective on neighbour sets. It covers the whole component by path lifting, and fibres have equal cardinality by lifting edges in both directions. Its order divides $2^t$ and is at least two. Summing proves assertion 3. This extends the covering argument of Majid, Prop. 4.5, to the selected states even in the presence of heavy pairs.

## 4. A single minimal edge

Say $xi$ is minimal if $i$ is light with every other label at $x$. The number of four-cycles on $xi$ is $\sum_{j\in I-\{i\}}(d(i,j)-1)$, at least $r-1$, with equality precisely here. This is symmetric in the edge ends. The move along a minimal edge permutes the entire star, $j\mapsto w_j$ for $j\ne i$.

Take $y\in I-\{i\}$. We show $yw_y$ is minimal. At $y$, $w_y$ is light with $x$. For any other label $b\ne w_y,x$ there, $S_b$ contains $y$ and omits $i$. The vertices $w_y,b$ share $y$. For any other common neighbour $c$, necessarily outside $I$, the bit for $xi,bc$ is one at $y$ and forces $c\sim w_j$ for every $j\in S_b$. This is the propagation calculation of [Zhang and Cui, §5 of the degree-eight argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/3002).

Now run it backwards. At $i$ the support $N(i)\cap N(c)$ contains $w_y$, omits $x$, and $b$ is outside $N(i)$. The bit for $ix,cb$ forces $b\sim j$ for every $w_j$ of this support. Thus the support is *exactly* the image of $S_b$. It determines $c$ uniquely. Since another common neighbour exists by even codegree, $d(w_y,b)=2$, as required.

It follows that along any edge transport maps minimal labels bijectively to minimal labels, using the reverse inclusion from the other endpoint. Their number is constant. If positive, use precisely those labels in §3. The set is preserved, so one state per vertex gives a union of even components. This proves assertion 2.

## 5. Propagating the cap of four

Suppose that just at $x$ every $S_b$ has size at most four. Each four-set $U$ in this family lies in a unique five-set all of whose four-subsets occur. For each $j\in U$, the triple $U-\{j\}$ must occur a second time, in $(U-\{j\})\cup\{a_j\}$ with $a_j$ outside $U$. Two such extensions for different omissions already meet in two points, so the added labels agree. Comparison with a different omission gives uniqueness even for one fixed omission. This local argument is from the no-six-set case of Zhang and Cui, §3 of the degree-eight paper. Distinct resulting five-sets meet in at most one label. An overlap of four violates uniqueness and overlaps of two or three allow two four-subsets meeting in exactly two. In particular each heavy pair is contained in exactly three supports.

In any cut for $x,c$ in §2 the following alternatives hold for an active component.

* If two columns are four-subsets of one such five-set, its whole five-set is in the row set. All five columns must occur by the odd-intersection rule for an outside support in §2. No other column could meet all five, since a different support uses at most one of their labels. Every component row then has degree four.
* Otherwise distinct component columns meet in exactly one label. Indeed an intersection larger than one would have to be three, from the same five-set. Also each pair of rows is on exactly one column since it meets oddly and two columns cannot share a pair. Any row $z$ has a column avoiding it by even degree and odd component size. Its degree equals the size of **any** column avoiding it. To see this, join $z$ to the points of that column by the unique columns through the respective pairs. These are distinct and exhaust the columns through $z$ since every two columns meet.

In particular every row degree is at most four. For $i\in I$, consider $d(i,c)$ with $c\ne i$. When $c\in I$ it is one plus the local pair count, at most four. Otherwise it is a row degree in the cut just treated, possibly zero. The cap therefore propagates from $x$ to $i$, and by connectedness to all vertices.

## 6. Finishing the parity argument

At any capped star the heavy relation is transitive on distinct labels. Otherwise let $i,k$ be light and both heavy with $j$. Take $S_w=\{i,k\}$ and a four-set $S_b$ through $i,j$ (necessarily missing $k$). Since $w,b$ share $i$, take a second common neighbour $c$, outside $I$. The bit for $xk,bc$ is one at $i$, so at $j$ it supplies a vertex $z$ adjacent to $k,j,c$. Thus in the cut of $x,c$ one component has the size-two column $S_w$ and two different size-four columns $S_b,S_z$ meeting at $j$.

This is impossible in either alternative of §5. The first has only size-four columns. In the second, every row outside $\{i,k\}$ has degree two, so every size-four column has to contain every such row. There are at least three such rows in $S_b$ alone. This contradicts intersection in one point.

Consequently the labels split into heavy cliques, with all cross pairs light. Each clique has size one modulo four, because the other labels of a fixed member in it split into groups of four from the five-sets. At $x$ the number of light cliques, including the empty one, is the product of $1+|B|$ over these heavy cliques $B$, including singleton parts. This product is even. Thus every vertex contributes an odd number of nonempty light cliques. Their global number is even by §3. So the graph has even order. Together with §5 this proves assertion 1.

In particular an odd-order example would require at least $\lceil |V|/2\rceil$ unordered pairs of codegree at least six, since those pairs cover the vertices. The argument neither bounds these higher codegrees by four nor classifies their supports.
