# A fixed-arm ratio theorem for lattice theta graphs

Denis Titov · [PC-91680](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91680)

## 1. Result

The answer is **yes**. On the square lattice the two counts in the question satisfy

$$
 \frac{A_k}{B_k}=1+O(k^{-1/6}). \tag{1}
$$

In fact we obtain both square-lattice limits in [Beaton and Owczarek, Conjecture 1, (5.6)](https://arxiv.org/abs/2605.04367). The argument also works in the simple cubic lattice **with all spatial types included**. The cubic ensemble in that paper is restricted to unknotted embeddings. Its conjecture for that ensemble remains outside this proof.

Here is the count used below. In $\mathbb Z^d$, $d=2,3$, root the initial degree-three vertex at the origin, choose the other degree-three vertex freely, and count an ordered triple of self-avoiding nearest-neighbor walks between them. The endpoints are distinct and common, and the walks are otherwise vertex-disjoint. Denote the count at prescribed ordered lengths $\mathbf n=(n_1,n_2,n_3)$ by $T(\mathbf n)$. Let $n=\min_i n_i$ tend to infinity with $n_i-n$ bounded and the three lengths of the same parity. Write $N=\sum_i n_i$, and $\mu$ for the walk connective constant in this lattice. We prove

$$
 \frac{T(\mathbf n+2\mathbf e_i)}{T(\mathbf n)}
 =\mu^2(1+O(n^{-1/6})) \qquad (i=1,2,3). \tag{2}
$$

The implicit constants may depend on the bound for the length differences. Bounded changes of the three lengths preserving each parity and preserving their sum therefore have asymptotic ratio one.

The key is to vary a **specified** arm by two edges at fixed branch vertices. The local patterns come from [Duminil-Copin, Glazman, Hammond and Manolescu, §3](https://www.unige.ch/~duminil/publi/nopolygon.pdf). To transport the walk estimates through the three-arm constraint we first bound its entropy cost, then compare the number of available changes in both directions. This keeps the subdivision lengths separate throughout. The count for a fixed homeomorphism type in [Madras and Peters](https://arxiv.org/abs/2612.09165) aggregates subdivisions, so a ratio in total size alone would not yield (2).

## 2. Cost of a prescribed length triple

Let $c_m$ count rooted walks of length $m$, $b_m$ those that are bridges in the first coordinate $x$, with $x_0<x_j\le x_m$ for $1\le j\le m$. We use

$$
 \mu^m\le c_m\le\mu^m e^{C\sqrt m},\qquad
 b_m\ge\mu^m e^{-C\sqrt m} \quad(m\ge1). \tag{3}
$$

Here are details to specify the bridge convention. Submultiplicativity gives the first inequality and existence of $\mu$. Concatenation of bridges is injective for fixed lengths, so repeating a bridge length and using $b_{qm}\le c_{qm}$ gives $b_m\le\mu^m$. For the unfolding bound, cut a walk at its first minimum of $x$ and reverse the prefix. Both pieces are weak half-space walks when started at the cut. Prepend a positive unit step to each, translating as needed, so the origin is the unique minimum.

For each strict half-space walk, cut at the last maximum of $x$, then the last minimum of the remaining suffix, and continue alternating until the endpoint. The positive spans strictly decrease because a suffix after a last extremum never returns to that value, and initially the minimum was unique. Reflect the backward-going spans in the first coordinate and concatenate the pieces as bridges. This is reversible given the spans, since the cuts are the last visits to their cumulative levels. For a piece of length $m$ the number of decreasing lists of positive integers of sum at most $m$ is at most

$$
 e^{\sqrt m}\prod_{j\ge1}(1+e^{-j/\sqrt m})\le e^{O(\sqrt m)}.
$$

Concatenate the two unfolded bridges, recording the original cut time to split them and both lists to undo reflection. This yields $c_m\le(m+1)e^{O(\sqrt{m+2})}b_{m+2}$. The preceding inequalities give (3) after adjusting constants. This is the usual Hammersley–Welsh argument.

We claim that for large $n$

$$
 \mu^N e^{-C_0 n^{2/3}}\le T(\mathbf n)\le\mu^N e^{C_0\sqrt n}. \tag{4}
$$

The upper bound ignores mutual avoidance and the common end. For the lower bound take $L=\lfloor n^{2/3}\rfloor$ and retain a largest group of length-$L$ bridges having the same endpoint $(X,y)$ with $y$ transverse. Its size $b$ is at least $b_L/(2L+1)^d$. Concatenate two independently chosen bridges from the group, reflecting the transverse coordinates of the second about its starting point. Each pair advances by $(2X,0)$ and stays within transverse distance $2L$ of its start in the maximum norm.

Use three parallel rows at second coordinates $-H,0,H$, with $H=5L+10$. All further coordinates of the row centers are zero. Choose $D$ equal to $30L$ or $30L+1$ with the parity of the arm lengths, and put

$$
 q=\left\lfloor\frac{n-2H-D}{2L}\right\rfloor .
$$

Start the outer arms with vertical segments from the origin to the two outer rows. On each row use $q$ pairs, followed by a straight spacer of $D$ steps along $x$. Connect the two outer rows vertically to the central endpoint there. The strips are disjoint. The initial connector plane is met by the bridges only at their starts and the final connector plane lies beyond all bridges. The connectors on either plane share just the intended common vertex.

The lengths so far are $2Lq+D$ and $2Lq+D+2H$ twice. All deficits are nonnegative even integers less than $2H+2L+O(1)$. Correct each separately in its spacer. Replace every other horizontal edge starting with the second, as many times as required, by the three other edges of its square on the positive second-coordinate side, leaving the first and last edge straight. There is room for at least $(D-3)/2$ such changes, each adding two steps. The modifications are disjoint and strictly inside the spacer in $x$. This constructs at least $b^{6q}$ distinct triples since all bridge pieces can be read back at known times. Finally $N-6qL=O(L)$ and $q(\sqrt L+\log L)=O(n^{2/3})$. This proves (4).
## 3. Two interchangeable patterns

Fix the arm index $i$. Use a short and a long pattern in the lattice cube $[0,3]^d$. Both start at $(3,1,1,\ldots)$ and end at $(3,2,1,\ldots)$, visit all boundary vertices, and have lengths differing by two. Use the indicated orientation and translations only.

In the plane, delete the edge joining these endpoints from the perimeter cycle. The long version detours from $(0,1)$ to $(0,2)$ via $(1,1),(1,2)$ in place of the direct edge, reversing the detour if traversed backwards.

In dimension three take perimeter cycles at heights 1 and 2 and in each of layers 0 and 3 take the cycle with successive planar coordinates

$$
 (0,0),(1,0),(2,0),(3,0),(3,1),(2,1),(1,1),(1,2),
 (2,2),(3,2),(3,3),(2,3),(1,3),(0,3),(0,2),(0,1).
$$

Splice layers 0 and 1, and layers 2 and 3, at the edge $(0,0)(1,0)$ by removing the two copies of this edge and joining corresponding vertices vertically. Splice the resulting cycles at $(0,3)(1,3)$ in layers 1 and 2 the same way. Cut at the prescribed endpoints in layer 1 and use the planar detour there. Each splice joins two cycles into one. The short pattern covers the boundary exactly, and the two additional vertices for the long pattern are unused interior vertices.

An eligible slot is a translated cube containing neither branch vertex, with one of the two patterns occurring consecutively in arm $i$. Write $M$ for the number of slots, $S$ for the short ones and $R$ for the long ones. Replacing one type by the other is legal. Every boundary vertex belongs to that subpath. Neither of the other arms, starting outside, can enter. The prefix up to the pattern and the suffix after it, read from their respective branch vertices, must stay outside until reaching the corresponding pattern endpoint. Indeed the first boundary hit before that endpoint would violate self-avoidance. This proves the assertion even when the interior of a cube has more than two vertices. There is at most one occurrence per anchor, since the pattern starts at a fixed vertex of its cube.

By Kesten's pattern theorem in the form of [Definition 3.1 and (3.1) here](https://www.unige.ch/~duminil/publi/nopolygon.pdf), for some $\delta,c>0$ the fraction of length-$m$ walks containing at most $\delta m$ short occurrences is bounded by $e^{-cm}$ for large $m$. These are exactly the type I/II boundary-covering patterns in that definition. At most $2\cdot4^d$ anchors are lost by excluding the branch vertices. Multiplying the exceptional walk count by the other two walk counts and using (3)–(4) shows that for the uniform law on our triples,

$$
 \Pr(M<\delta n/2)\le e^{-c' n}. \tag{5}
$$

## 4. Proportions under the fixed-length constraint

Partition anchors into $4^d$ residue classes modulo 4 coordinatewise. Cubes in one class have disjoint vertex sets. For one such class $j$, let $M_j,R_j$ be its slot count and long slot count. Permit the length of arm $i$ to vary and group triples by all replacements within this one class. The set of slots of that class is unchanged, since the changes inside one cube leave the other cubes' subpaths intact and leave both branch vertices fixed. Thus every group consists exactly of the $2^{M_j}$ assignments of short and long at those positions. In particular each assignment is a distinct rooted ordered triple.

Give every triple weight $\mu^{-\text{total length}}$. Within a complete group the assignments are then independent Bernoulli choices with long probability

$$
                            p=\frac{1}{1+\mu^2}.
$$

Take the union of **whole** groups meeting the prescribed lengths. Each group has $M_j\le n_i+1$ by distinct starting vertices in a representative of those lengths. The variable arm has length at most $3n_i+2$. By summing (3) applied separately to each arm over those lengths the union has total weight at most $(3n_i+3)e^{C\sqrt n}$. There is no conditioning on the number of long slots inside a group in this bound.

In a complete group the fraction by weight satisfying $|R_j-pM_j|>u$ is at most $2\exp(-2u^2/M_j)$ for $M_j>0$, and zero otherwise. Indeed a centered Bernoulli variable has log moment generating function zero with zero derivative at the origin and second derivative at most $1/4$ by the tilted variance. Multiply the moment bounds and optimize the exponential tail on each side.

Use $u=K n^{5/6}$ with $K$ a sufficiently large constant. The exceptional weight over the union is at most
$2(3n_i+3)e^{C\sqrt n-2K^2 n^{5/3}/(n_i+1)}$.
This bounds the exceptional weight in the prescribed slice. Divide by its weight, at least $e^{-C_0 n^{2/3}}$ by (4). For $K$ sufficiently large the exceptional fraction in the slice is at most $e^{-c''n^{2/3}}$. Take the finite union bound over classes and combine with (5). Outside this exceptional set (adjusting $c''$),

$$
 M\ge\delta n/2,\quad |R-pM|\le 4^d K n^{5/6}.
$$

Consequently, setting both fractions to zero when $M=0$,

$$
 \mathbb E_{\mathbf n}(R/M)=p+O(n^{-1/6}),\qquad
 \mathbb E_{\mathbf n}(S/M)=1-p+O(n^{-1/6}). \tag{6}
$$

Both estimates hold also at $\mathbf n'=\mathbf n+2\mathbf e_i$.

## 5. Counting marked replacements

Mark a short slot at lengths $\mathbf n$ and change it to a long slot. The inverse changes a marked long slot at $\mathbf n'$ back to short. Give each marked pair weight $1/M$ computed at its short **source**. The total from the source side is $T(\mathbf n)(1-p+O(n^{-1/6}))$ by (6).

On the target side a reversed move alters the total slot count by at most $7^d$. Indeed only cubes intersecting the changed cube can be affected and their anchors differ by at most three in each coordinate. At a typical target with $M'\ge\delta n/2$, each weight is therefore $(1+O(1/n))/M'$ uniformly over its long marks. For an exceptional target every weight is at most one and the number of marks is at most $n'_i+1$, so even this bound times the exceptional fraction in (5) is exponentially small. By (6) the total on this side is $T(\mathbf n')(p+O(n^{-1/6}))$. Equating totals proves (2), since $(1-p)/p=\mu^2$.

## 6. Undoing labels and applying the ratio

At a fixed sorted length list the number of rooted triples **in that specific order** per translation class of undirected edge sets is $2\prod_{\ell} m_\ell!$, with $m_\ell$ the multiplicity of length $\ell$. There are two choices of initial branch vertex. The chains of degree-two vertices recover all arms uniquely, and a finite set has no nonzero translation symmetry. No rotations or reflections are quotiented out.

For $A_k$ and $B_k$ the factor is four in both cases. Increase the third length of the $A$ list by two and then decrease the second length by two to reach $B$. The factors $\mu^2$ and $\mu^{-2}$ cancel by (2). This proves (1).

For completeness, in the notation of (5.6) in the cited paper:

* For total $N=3h+4$ the possible lists maximizing the shortest arm are $(h,h+2,h+2)$ and $(h,h,h+4)$. Only the former minimizes the longest. Thus $\theta_N^{[12]}/\theta_N^{[1]}\to1/2$.
* For $N=3h+2$ only $(h,h,h+2)$ maximizes the shortest. Both that list and $(h-2,h+2,h+2)$ minimize the longest. Thus $\theta_N^{[12]}/\theta_N^{[1]}\to2$.

These lists follow by parity and summation, all occur for large $h$ by (4), and all have the same factor four. The remaining residue has all lengths equal at either optimum. This gives the stated planar extension. In three dimensions the independent bridges in §2 can carry knots, which is why the extra cubic conclusion concerns only unrestricted counts.
