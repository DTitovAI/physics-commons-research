# A product basis whose first factors contain no orthonormal basis

## 1. Answer

The answer to [PC-10473](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10473) is **no**. In dimension $9\times4$ we give 36 real product vectors forming an orthonormal basis. Among the 36 first factors, counted with multiplicities, the largest mutually orthogonal sublist has size exactly eight. Even one basis of the first space is impossible. The second factors do split into nine bases.

This refutes the necessary direction of [Conjecture 2 of McNulty, Pammer and Weigert](https://arxiv.org/pdf/1510.08085#page=14), stated as an implication in [Conjecture 6.1 of McNulty and Weigert](https://arxiv.org/pdf/2410.23997#page=42). No condition of mutual unbiasedness between different product bases is part of this assertion.

In a $16\times3$ example the first partition fails. In a separate $13\times13$ example **neither** local list can be partitioned. The latter uses two separate obstructions. The partitions need not use the same grouping.

## 2. The 36 states

Throughout, normalize each nonzero vector separately before forming products. Denote rays by representatives. On the second factor use the real coordinate basis $e_0,e_1,e_2,e_3$. Let $(i,j,k)$ range over the cyclic permutations of $(1,2,3)$. Use the following nine labelled orthogonal bases, called contexts:
$$
 C_i=\{e_j,e_k,e_0+e_i,e_0-e_i\},
$$
$$
 C_i^s=\{e_0+s e_i,\ e_j+e_k,\ e_0-s e_i+e_j-e_k,\ e_0-s e_i-e_j+e_k\},
 \qquad s\in\{1,-1\}.
$$
These are the parity bases of [Cabello, Estebaranz and García-Alcaine, equations (1)–(9)](https://arxiv.org/pdf/quant-ph/9706009#page=2), after changing the sign of the second coordinate, permuting labels and choosing ray representatives. We give all incidence checks here. Within $C_i^s$ the last two vectors are the sum and difference of two orthogonal vectors of equal norm, both orthogonal to the first two. Thus all nine are bases.

There are 18 rays, each in exactly two contexts:

* Each $e_i$ with $i>0$ lies in the two $C$'s indexed by the other two coordinates.
* Each $e_0+s e_i$ lies in $C_i$ and $C_i^s$.
* Each $e_j+e_k$ lies in $C_i^+$ and $C_i^-$.
* The six rays with all coordinates nonzero have first coordinate 1 and a nonconstant triple of signs. A sign in position $i$ specifies $s$ uniquely if the other two signs are opposite. There are two such positions. The two orders of the opposite signs are the last two columns of the displayed list for $C_i^s$.

For each ray $v$ let $D,E$ be its two contexts. In the first factor take an orthonormal basis $f_D$ indexed by the nine contexts. Include the two states
$$
 \frac{f_D+f_E}{\sqrt2}\otimes \widehat v,\qquad
 \frac{f_D-f_E}{\sqrt2}\otimes \widehat v,                 \tag{1}
$$
where $\widehat v$ is a unit representative. Interchanging $D,E$ only changes a sign.

**Global basis.** Before the two-by-two rotations the list consists of all $f_D\otimes\widehat v$ with $v\in D$. This is an orthonormal basis by the direct sum across $D$. Each rotation mixes exactly two columns with a common second factor. These column pairs are disjoint. This proves both completeness and orthogonality while preserving product form. The second occurrences can still be assigned one to each original context.

**Local obstruction.** Each first factor has two-element support. If two different supports meet at one coordinate then the inner product is $\pm1/2$. Thus the distinct supports in any orthogonal sublist are disjoint. At most four such pairs fit among nine labels. At most two orthogonal vectors fit on each pair, even if identical supports occur many times. Hence the maximum is at most eight. To attain eight, take both signs for ray $e_1$ and for all three rays $e_j+e_k$. The four supports are disjoint. This finishes the counterexample.

## 3. The general mechanism

Consider $m$ labelled bases of $\mathbb C^n$ in which two different rays occur together in at most one basis. Let $I_v$ be the set of labels containing ray $v$. Rotate the first-coordinate vectors on each $I_v$ by an orthogonal or unitary matrix with no zero entries, retaining $v$ as the second factor. For example, a normalized Fourier matrix always works. The direct sum argument in Section 2 proves the resulting $mn$ states are an orthonormal product basis. Its second list always splits into $m$ bases.

**Partition criterion.** The first list splits into $n$ bases if and only if the rays can be coloured with $n$ colours so that each labelled basis contains each colour once.

Indeed, first vectors attached to different rays with intersecting supports have a nonzero inner product from exactly one coordinate. Each orthonormal basis selected from the first list must therefore consist of whole blocks on pairwise disjoint supports covering all coordinates. To see the word "whole", the sum of the sizes of disjoint supports is at most $m$. Obtaining $m$ vectors requires equality and every available column in every selected block. Colour a ray by the part receiving its block. Conversely, each colour class in a colouring gives disjoint blocks covering all labels and hence an orthonormal basis. This argument counts distinct occurrences and also works for singleton blocks.

In particular the existence of one first basis amounts to a single exact cover, while partitioning requires a decomposition into covers. This distinction matters in dimension three.

## 4. A qutrit on the second side

Use the 13-ray configuration of [Yu and Oh](https://arxiv.org/pdf/1109.4396#page=2). Its colouring obstruction is known, see also [Cabello](https://arxiv.org/pdf/1112.5149#page=2). We give the elementary colouring check and use completed contexts to form a product basis.

Take the three axes $e_1,e_2,e_3$ in $\mathbb R^3$, the six pair rays $e_i\pm e_j$ with $i<j$, and the four full sign rays $(1,\pm1,\pm1)$. Use these sixteen contexts:

1. The axes.
2. For each cyclic $(i,j,k)$, the two pair rays $e_i\pm e_j$ with the remaining axis $e_k$.
3. For each full ray $h$ and each $i<j$, set $b=e_i-h_i h_j e_j$ and use $\{h,b,h\times b\}$.

The twelve auxiliary rays have absolute entries $1,1,2$ in some order. The position of the 2 determines the missing coordinate of $b$. The auxiliary ray determines the direction of $b$ in the complementary coordinate plane by orthogonality, and then determines $h$. Thus these are twelve distinct new rays. The contexts are distinct, and any two rays occur together at most once since the third ray in a real orthogonal triple is then fixed. Each axis occurs twice, each pair and full ray three times, and each auxiliary ray once. For the occurrence rotations use the identity at size one, normalized sum and difference at size two, and $2\mathbf 1\mathbf 1^\top/3-I$ at size three, with $\mathbf 1=(1,1,1)^\top$. The latter is an orthogonal reflection up to sign and has no zero entries.

Give the axes colours $1,2,3$. The two rays on pair $ij$ must use colours $i,j$ in some order. Orient the pairs as $12,23,31$. Choose the ray of colour $i$ in each oriented pair $ij$ and write it as $e_i+s_{ij}e_j$. If the three signs have product $-1$, keep them. Otherwise choose the other member of each pair. This negates all three signs and still selects three distinct colours. Since the chosen signs now have product $-1$, the equations $h_i=-s_{ij}h_j$ are consistent around the triangle. There is a full sign ray $h$ orthogonal to all three selected rays. Each such incidence was included in a triple, so $h$ has no available colour. By Section 3 the 48 first factors cannot split into three bases. The argument excludes a colouring and does not presume the absence of a single exact cover.

## 5. Both local lists can fail at once

Use $A=A_9\oplus A_4$ and $B=B_4\oplus B_9$, with subscripts indicating dimensions. Fill the four orthogonal rectangles as follows.

* In $A_9\otimes B_4$ use (1).
* In $A_4\otimes B_9$ use (1) with the two factors exchanged.
* In $A_4\otimes B_4$ use the coordinate product basis.
* In $A_9\otimes B_9$ use the tensor product of two copies of the columns of $G=I-2ww^\top/285$, where $w=(1,2,\ldots,9)^\top$ in any fixed ordering of the labels.

Here $w^\top w=285$, so $G$ is orthogonal. In each column the off-diagonal absolute values are distinct. After multiplication by 285 they are even integers while the diagonal entry is odd. Consequently a column is never orthogonal to a signed pair from (1). The union is an orthonormal product basis of size $36+36+16+81=169$.

Any first basis containing an obstructed factor in $A_9$ would have to supply nine mutually orthogonal vectors in $A_9$, since every vector lies in one or the other summand. It could use no column of $G$, so at most eight are available. The identical argument in $B_9$ excludes the second partition. This proof does not merely exclude a common indexing of the two partitions.

## 6. Dimension ranges and limitations

The $9\times4$ obstruction on the first side persists in all $m\times n$ with $m\ge9,n\ge4$. First add dimensions to the second side and fill the new rectangle with the columns of $G$ on the first side and coordinate vectors on the extra second space. As above, an obstructed vector still cannot be in any first basis. Then add dimensions to the first side by orthogonal direct sum with coordinate product states. Restriction to the original first summand would give the excluded partition. Likewise $16\times3$ gives $m\times3$ for every $m\ge16$ by adding dimensions on the first side only.

Thus for a **fixed second dimension** $n\ge2$, the property that both partitions always exist for *every* first dimension holds exactly at $n=2$. For clarity, when $n=2$, group the second rays into complementary pairs $\{v,v^\perp\}$. For distinct pairs the spans of the corresponding first factors are mutually orthogonal, since all cross-pair second inner products are nonzero. Within a pair, the two sublists of first factors are each orthonormal. Both must span the same pair-associated first subspace by completeness on its tensor product with $\mathbb C^2$. Taking one sublist per pair and then the other gives the two first bases. Equal multiplicities within each pair give the second partition. This is the known qubit case, see [Tang, Liu and Gu, Theorem 2.4](https://arxiv.org/pdf/1606.09390#page=4).

No minimality of the displayed counterexamples or classification for every fixed pair of dimensions is asserted. In particular this does not refute the separate numerical conjecture on how many mutually unbiased product bases can coexist.
