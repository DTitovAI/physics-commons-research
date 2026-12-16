# A shift with reflected heights and a short description of the boundary

This is part of [the proof](proof.md). We work on the full lattice, calling the even-height side $A$ and the odd-height side $B$. The interval $[1-m,m]$ with $m\ge2$ is invariant under $t\mapsto1-t$. We use logarithms to base two for lengths in bits.

## 1. Geometric inputs and the extra location list

A finite nonempty connected set $D$ with connected complement and with inner boundary entirely in $B$ will be called an odd region. Assume it contains an $A$ site. Its cut consists of $L$ edges, its inner and outer boundaries are $E_1,E_0$. The boundary degrees $p(v)$ count crossing edges. Put
$$
 X=\{v\in E_1:p(v)\ge 2d-\sqrt d\},\qquad
 L_r=\sum_{v\in E_1\setminus X}p(v),\qquad
 R=\sum_{v\in E_1}\min(p(v),2d-p(v)).
$$

We use the following geometric statements of Peled and Samotij, [Odd cutsets and the hard-core model on $\mathbb Z^d$](https://arxiv.org/pdf/1106.3594), Propositions 4.3, 4.5 and 4.6, Theorems 4.7 and 4.8. Translate a specified interior $A$ site to the origin, put the region well inside a large box and take the cut separating that site from the box boundary. Both sides are connected there, as exterior paths may be rerouted along the box boundary. It is an odd minimal cutset. The cited bounds are uniform in the box. We use them only for large $d$.

* $L\ge 2d(2d-1)$, $1\le p\le 2d-1$, and $E_1$ is connected at distance two.
* Given $|E_1|,R$ there are at most $2^{C R\log^2(d)/d}$ possible cuts at that anchor.
* At fixed $L$ a list of at most $2^{C L\log^2(d)/d^{3/2}}$ sets contains, for each such cut, some $E$ with $E_1\setminus X\subset E\subset D$. We use non-strict inclusions throughout.

No hard-core probability estimate is being applied to heights. The two coding steps below allow the geometric estimates to work with the extra possible heights.

**Location list.** With $O(\log L+L\log(d)/d^2)$ bits we can give a set $U$ of size at most $C d^{C}L$ containing the distance-five neighbourhood of $E_1$. In particular we need no knowledge of the volume of an interior approximation.

For each cut edge $vu$ with $v$ inside, take an inside neighbour $w$ of $v$ and an outside neighbour $z$ of $u$. These exist by connectedness. Every neighbour of $w$ is inside, every neighbour of $z$ is outside by parity. For each $i<j$ use the positive coordinate shift $s=e_i+e_j$. If $w+s$ is outside, mark the edge from $w+e_i$ to $w+s$. Otherwise, if $z+s$ is inside, use the corresponding edge at $z$. In the remaining case mark a crossing on the translated path $(w,v,u,z)+s$. For each of the five edge types a given edge has at most two preimages, by its endpoints and the fixed unshifted positions. Thus at least $c d^2$ cut edges have both endpoints within distance five of $v$.

Choose a maximal subset of $E_1$ at pairwise distance greater than 10. The disjoint radius-five balls imply at most $C L/d^2$ centres. They cover $E_1$ at radius 10 and form a connected set at radius 22. The first exit of a coordinate ray from the anchor is within $2L+2$ steps since opposite exits are joined in $E_1$ with at most $L$ steps of length two. Record the first exit distance and an offset of length at most 10 to one centre. A depth-first walk of a tree on the centres uses $O(\log d)$ bits per step. Take the radius-15 balls as $U$. This proves the claim and also gives $\operatorname{diam}D\le C L$ using coordinate rays from any point to the boundary and its distance-two connectivity (equivalently use a coordinate line whose two exits bracket that point).

## 2. Transformation

Suppose along the cut the height pair on the inside and outside is always $(1,0)$. For an oriented unit vector $e$ set
$$
             g(v)=1-h(v+e)\quad (v\in D),
             \qquad g=h\ \text{outside}.
$$
On an inside boundary site the shifted value is either $-1$ or $1$. All cut edges stay legal. At sites $v\in E_1$ with $v+e\notin D$ all new neighbours have value 0. Indeed, for an inside neighbour $w$, $w+e$ is inside by parity and adjacent to the outside site $v+e$, hence has old value 1. These sites are free slots for arbitrary independent signs. The transformation also works simultaneously in nonadjacent regions. Given the region and direction one recovers $h(v)$ from $g(v-e)$ whenever $v-e\in D$. That predecessor cannot be a slot. If outside, $v$ was itself on the inner boundary with value 1. No deletion of a moved spin is required.

We specify a mask of $B$ sites inside $D$ covering the inner boundary by forcing their **decoding labels** to vacant, where a negative $B$ is called occupied. This is an auxiliary bit test and never alters an edge of the output height field. It suffices that after masking all of $E_1$ reads vacant. No mask may mark a site outside $D$. Here are codes which do this before the shape itself is reconstructed.

* **Few regular edges**, $L_r<L d^{-1/4}$. Here $R\le L_r+\sqrt d\,L/(2d-\sqrt d)$. Give the cut exactly by Theorem 4.7, including the two integer parameters, and mask $E_1$. Choose a direction with at least $L/(2d)$ slots and use them all.
* **Many regular edges**, $L_r\ge L d^{-1/4}$. Give the interior approximation $E$ from Theorem 4.8. Let $r_e$ count slots of this direction in $E_1\setminus X$ and $x_e$ count $v\in X$ with $v+e\in D$. Then $\sum_e r_e=L_r$ and $\sum_e x_e\le\sqrt d L/(2d-\sqrt d)$. Choose a direction maximizing $r_e-(\log d)^2x_e$. For sufficiently large $d$ it achieves at least $L_r/(4d)$. Use only its $r=r_e$ regular slots. Mask $E\cap B$ and the additional $x_e$ sites recorded as a subset of $U$. Any remaining exposed site reads 1 since its shift samples an exterior zero. A mask of the actual height here, as in a direct erasure of a negative label, might have conflicted with a moved height $-2$. Only the decoder uses this mask.

In both cases give the location list, direction and slot count $r$. At fixed anchor and $L$, the geometric description excluding the extra subset in the second case costs at most
$$
 O(\log(dL)+ L\log(d)/d^2)+
 \begin{cases}
 O(L\log^2(d)/d^{5/4}) &\text{first case},\\
 O(L\log^2(d)/d^{3/2}) &\text{second case}.
 \end{cases}
$$
The extra subset costs $O(\log L)+O(x_e\log(Cd^C L/x_e))$ bits, with zero subset term at zero. This is $O(\log L+r/\log d)$ by $x_e\le r/\log^2 d$, $L/r\le 4d^{5/4}$ and monotonicity of the binomial estimate. The total is $o_d(1)r$ uniformly since $L\ge 2d(2d-1)$. Integer lengths can be made self-delimiting with $O(\log(dL))$ overhead, by writing binary lengths in unary followed by the binary words. In particular
$$
 r\ge L/(4d^{5/4}),\qquad
 \text{description length}\le r/4                              \tag{2}
$$
for large enough $d$, even after adding any fixed constant times $\log(dL)$. To use (2), choose all encodings deterministically, for instance by the first eligible entry on fixed lists.

## 3. Zero-boundary experiments and joint decoding

Use a finite free subset of $A$ as in `3 of [proof.md](proof.md). Start from all pinned $A$ and explore their connected region $K$ in the graph induced by $A$ and the occupied $B$ sites. All the unused $B$ sites have value $-1$. The wiring hypothesis makes $K$ connected. Every $A_+$ lies outside $K$. Every complementary component containing an $A$ is a finite odd region. Its outer boundary consists of $A$ vertices in $K$. These are pinned zeros or are adjacent to a negative $B$. The inner boundary consists of positive $B$ sites since an occupied one would be reachable. The edge rule forces $(1,0)$. The complement of each individual region is connected as every other component touches $K$. All transformed sites lie in the free domain.

Select any distinct such components. After the shift, marking the recorded masks vacant leaves $K$ exactly recoverable by the same exploration. All paths in $K$ are unchanged and there is no first step into a selected region through a negative $B$. Unselected holes are unchanged. Hence the entire list of components can be recovered, and the recorded anchors identify those transformed. The inverse in `2 then reconstructs the original and the free signs. This gives an injection, for each fixed auxiliary description, from inputs with their independent slot bits into outputs. The proof is valid simultaneously for independent samples in different domains, using a separate exploration in each sample.

## 4. Path bounds

For the single-site bound take the component containing the specified occupied site and describe it using this anchor. For the two-sample bound suppose there is a distance-two path of positive $A$ sites in the union from a specified $A$ site to distance at least $R_0$. Cover the path by the corresponding holes, using the sets of $A$ vertices in them. Form a shortest chain of holes from the initial site to a site at distance at least $R_0$, with consecutive sets intersecting or within distance two. It is enough to use holes covering the original path. Consecutive $A$ sets cannot contain one another, since the smaller could be removed. A single hole is allowed. The sum of cut sizes is at least $c R_0$ by the diameter bound.

Encode the chain in order. The initial anchor is fixed. Every next hole has an $A$ site within distance five of the preceding inner boundary. For disjoint $A$ sets this follows by the two-step contact. For overlapping sets, follow a distance-two path in the next $A$ set from the intersection to outside the previous set. Such paths exist by connectedness and bipartiteness. At the first exit one is within the stated distance. We can thus specify the next anchor by an index in the preceding location list. This costs $O(\log(dL))$ charged to the preceding hole of size $L$. Include a sample bit and an end bit. Crucially, the full description including all anchors can be parsed before decoding either field. Within each sample the selected holes are distinct, with no edges between them.

For a chain with total slot count $s$, there are at most $2^{s/4+1}$ descriptions by (2), and at most $2^{-s}$ times the number of all output pairs as many original pairs for each description. Uniform counting therefore gives a bound by
$$
 \sum_{s\ge c\max(d^{3/4},R_0/d^{5/4})}2^{1-3s/4}.
$$
The same estimate with $R_0=0$ works for the one-site event. This proves both bounds used in the main argument.
