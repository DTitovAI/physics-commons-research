# A four-weight obstruction to Klein-bottle holographic facets

Denis Titov · Independent researcher

[Problem 88](https://openrsi.foundation/openrsi-physics/#task-frontier-hec-klein-bottle) · [Reproduction](README.md) · [Enumeration details](enumeration.md)

## 1. Result

Use a terminal set $P$ of size $K=N+1$, including the purifier. Index entropies by nontrivial unordered splits $C$ of $P$. Combine equal splits and remove common terms. Write $c_C=a_f>0$ for a left term and $c_C=-b_r<0$ for a right term. Put

$$
 D=-\sum_C c_C=\sum_r b_r-\sum_f a_f.
$$

A right term is active if it is compatible with at least one left term. Two different splits are compatible if some pair of their shores is disjoint. Otherwise they cross, meaning that all four intersections are nonempty. Use the following hypotheses.

* The inequality $c\cdot S\ge0$ is nonzero, valid on undirected graph entropies, and tight on every unit edge between two terminals. All weights may be positive real numbers.
* Each left split gives one disk face. Each active right split gives one vertex, incident exactly once to every compatible face and to no other face. There is at most one inactive right term. Its weight enters $D$.
* Face boundaries are simple cycles. Each edge has two distinct crossing faces and its endpoints are the two splits given by opposite nonempty quadrants of the faces. Vertex links are single cycles. The surface is connected and closed.

**Theorem.** Assume $5\le N\le 11$ and at most 26 distinct faces. If even one such map is a Klein bottle, its active weights in increasing order satisfy

$$
 0<b_{(1)}\le b_{(2)}\le\cdots\le D,\qquad
 \boxed{\ b_{(1)}+b_{(2)}+b_{(3)}+b_{(4)}\ \le\ 3D\ }.
$$

In particular $b_{(1)}\le 3D/4$. For integral coefficients $D\ge 2$ after primitive normalization. The entire unit-deficit class is therefore excluded, even allowing splitting coefficients into several input bits before normalization. More generally, if the active weights are all equal to $b$, one needs $D\ge4b/3$. If the primitive integral deficit is two, all active coefficients belong to $\{1,2\}$ and at least two must equal one. No sharpness of the constant is asserted.

The elementary-edge hypothesis for non-subadditivity facets follows from [superbalance, Corollary 2](https://arxiv.org/abs/2002.04558). A subadditivity facet has too few active vertices to furnish a face. The benchmark requires a genuine facet and a canonical surface. Our obstruction already applies to a single legal map, needs no distinctness of terminal words, and even allows parallel edges with different face pairs. It gives no existence result in the complementary weight regime. The finite part is a computer-assisted proof.

## 2. An increasing set function

For nonempty $U\subseteq P$ write

$$
 H(U)=-\sum_{C\text{ splitting }U} c_C.
$$

Here both shores must meet $U$. This is a function of the coefficients. Restricting to fewer terminals combines splits and discards constant cuts. All graph tests on that restriction are available by isolating the discarded terminals.

The value on a singleton is zero. Unit-edge tightness gives zero on pairs. On a triple the three restricted singleton coefficients are zero, since every pair of them sums to zero. Thus $H$ is zero on triples too.

For $p\notin U$ and $t=|U|\ge2$ take a star with weight $t-1$ at $p$ and weight one on $U$. If exactly $j$ members of $U$ lie opposite $p$ then its cut value is $j-\mathbf1_{j=t}$. The term $j$ is a sum of elementary edge values. Hence

$$
 H(U\cup\{p\})-H(U)=c\cdot S_{\rm star}\ge0 .
$$

In particular $H(P)=D$ and $0\le H\le D$. If $D=0$ all coefficients vanish. Indeed fix a purifier $o$ and index each split by its side away from $o$. Then $H(U\cup\{o\})-H(U)=-\sum_{B\supseteq U} c_B$ for any nonempty $U$ avoiding $o$, so reverse inclusion determines all coefficients. Thus $D>0$.

On proper subsets $A$ of $P$ use the function

$$
 h(A)=D-H(P\setminus A)
     =-\sum_{C\text{ having a shore in } A} c_C .
$$

Containment includes equality. This function is also increasing, takes values between zero and $D$, and vanishes at the empty set.

## 3. Geometry at arbitrary size

For compatible distinct cuts, exactly one side of the vertex lies properly inside a side of the face. At a shared edge the chosen vertex side must be the quadrant on both incident faces. Following the connected link therefore fixes a single raw label $R_v$ at each vertex $v$. It is contained in one shore of each incident face. No left shore can be contained in $R_v$. Equality was canceled, and strict inclusion would force the opposite orientation at a compulsory incidence.

The two endpoints of each face edge alternate between the face shores. Thus a face of length $2k_f$ has $k_f\ge2$ vertices per shore. In particular there are at least four vertices. The description by raw labels accounts for every right shore inside a face shore, by full incidence and the definition of inactive.

**Coverage.** If $A$ is a face shore and $p\in A$, then $h(A)-h(A\setminus\{p\})\ge0$. The face itself contributes $-a_f$ to that difference. A right raw label in $A$ containing $p$ must occur to compensate. Thus the labels on either side cover that side.

**Crossing of every two faces.** If two left splits were compatible we could write $A\subsetneq B$ for a shore of each. Every raw label on $A$ is on $B$ too. At least one more is needed on $B$ to cover $B\setminus A$, giving $k_A<k_B$. But $B^c\subsetneq A^c$ gives $k_B<k_A$ by the same argument. This contradiction uses no weight threshold or face cap.

It follows that no proper subset of a face shore contains a left shore. In particular, $h(R_v)\ge b_v$ and $b_v\le D$.

## 4. Consequences of violating the proposed bound

Suppose **every four distinct active weights sum to more than $3D$**. Every pair sums to more than $D$ because two other active weights can add at most $2D$.

On any face shore $A$, any two distinct incident raw labels must cover $A$. Otherwise their union $B\subsetneq A$ contains no left shore, so $h(B)$ is at least their weight sum, impossible. This also makes the raw labels an antichain. If one were properly inside another, both would occur on any shore containing the latter and fail to cover it.

No raw singleton $\{p\}$ can occur on a Klein bottle under this hypothesis. It would occur on every face. On the shore $A$ through $p$, each other raw label there would have to equal $A\setminus\{p\}$ by pairwise coverage and proper inclusion. Hence every face would be square. The corresponding other vertices are distinct for distinct faces, since their labels reconstruct $A$ by adjoining $p$. This requires $V\ge F+1$, whereas squares and Euler characteristic zero give $E=2F$ and $V=F$.

For $p\in R_v$ one has $h(R_v\setminus\{p\})=0$. Any right shore therein would be a raw label on a face shore containing $R_v$, contrary to the antichain. No left shore lies there either. Consequently

$$
 H((P\setminus R_v)\cup\{p\})=D .
$$

We next obtain a certificate on just four terminals for each such pair $(v,p)$.

## 5. Four terminals and one replacement

A nonempty $T$ has $H(T)=D$ precisely when every support split splits $T$. In fact if $T$ misses a raw label, $h(P\setminus T)$ is at least that active weight. If $T$ is inside a raw label or a face shore it misses an opposite raw label. If $T$ is inside a shore of an inactive split, the opposite inactive shore contributes its positive weight to $h$, with no left shore inside it by inactivity. The converse follows from the definition of $H$.

Within $(P\setminus R_v)\cup\{p\}$ choose an inclusion-minimal $T$ with $H(T)=D$. It has $T\cap R_v=\{p\}$ and $t=|T|\ge4$. Set $H_i=H(T\setminus\{i\})$, $H_{ij}=H(T\setminus\{i,j\})$ and $d_i=D-H_i$.

At least $t-1$ indices $i$ have a raw label $R(i)$ meeting $T$ only at $i$. Indeed deletion lowers $H$, so some split becomes constant. As above, this entails missing an active raw label unless the inactive split becomes constant. For $t\ge4$ at most one deletion can make that single split constant. The chosen labels are distinct, and $d_i\ge b_{R(i)}$.

**Five points.** On any five-element $W$ one has

$$
 \sum_{i\in W} H(W\setminus\{i\})=2H(W).
$$

In the restriction to $W$ let $s$ and $u$ be the signed sums on singleton and two-against-three splits. Summing the ten elementary pair equalities gives $4s+6u=0$, and $H(W)=-s-u$. The displayed left side is $-4s-5u=2H(W)$. Thus if $t=5$, $\sum d_i=3D$. Four of these deficits already dominate four different active weights, a contradiction.

**Six or more points.** In the restriction to $T$, write $c_i$ and $c_{ij}$ for the singleton and pair split coefficients. From the definitions,

$$
 c_i=-d_i,\qquad c_{ij}=D-H_i-H_j+H_{ij}.
$$

Test a star with weight $t-5$ at $i$ and unit weight on the other $t-1$ terminals of $T$. For $j$ terminals opposite the pivot its value is $\min(j,2t-6-j)$. Relative to the elementary-edge sum $j$, it loses four for the singleton pivot cut and two for each pair cut containing the pivot. Thus $-4c_i-2\sum_{j\ne i} c_{ij}\ge0$, or

$$
 (t-3)d_i\le\sum_{j\ne i}(H_j-H_{ij})\le\sum_{j\ne i} H_j .
$$

Choose a set $I$ of exactly $t-1$ indices with the distinct labels above. For each $i\in I$, $(t-4)d_i+\sum_{j\in I}d_j\le(t-1)D$. Summing gives

$$
 \frac1{t-1}\sum_{i\in I} b_{R(i)}
 \le \frac{t-1}{2t-5}D\le\frac57D.
$$

The four smallest among these labels contradict the hypothesis. Hence $t=4$.

**Replacement.** Write $Q=T$ and take any $x\notin Q$. Apply the five-point identity to $W=Q\cup\{x\}$. The four values obtained by deleting a point of $Q$ sum to $D$, since $H(Q)=H(W)=D$. If each replacement missed a raw label, these would be four distinct labels, one meeting $Q$ only at each respective deleted terminal. Their weights would sum to at most $4D-D=3D$. This is impossible.

We have proved the following necessary combinatorial condition without any bound on $N$ or $F$.

> For each raw label $R$ and each $p\in R$ there is a four-set $Q$ hitting every raw label and meeting $R$ only at $p$. For every $x$ outside $Q$ one can replace some member of $Q$ by $x$ and still hit every raw label.

The replacement may depend on $x$. The new four-set has no further replacement requirement. The inactive split is excluded from the test. No step asserts that a four-set merely hitting the active labels has $H=D$.

### Separate consequence for arbitrary weights and terminal counts

For any nonzero, graph-valid, elementary-edge-tight inequality, a subset $U$ has $H(U)>0$ if and only if some four-subset $Q$ of it has $H(Q)>0$. For the forward direction choose an inclusion-minimal positive subset $T$ and restrict to it. Its new deficit is $H(T)>0$, with all proper values zero. Sizes at most three are excluded by the pair equalities, size five by the five-point identity and sizes at least six by the pivot inequality, now with all $H_i=0$. The reverse direction is monotonicity. This assertion alone does not give the stronger property of hitting every raw label, which used the weight hypothesis.

## 6. Finite conclusion

[The enumeration](enumeration.md) tests these purely combinatorial requirements for $6\le K\le12$ and $F\le26$. Of 58,448,181 visited partial states, 256 complete records survive. All are orientable, as checked both by face directions and by the triangles of the barycentric subdivision. Repetitions under relabeling are harmless. A Klein bottle would have to give a nonorientable survivor. This finishes the proof of the inequality in Section 1.

The result allows arbitrary positive weights on the isolated term if present. Neither the exclusion nor the count asserts that every survivor gives a facet. In particular the case of smaller active weights relative to $D$ remains open here. No construction with a contraction and a full saturation rank is supplied.
