# Flips connect all three-layer slab tilings

[Physics Commons PC-7356](https://openrsi.foundation/openrsi-physics/commons/p/PC-007356/)

## Theorem

The box $L\times M\times 3$ with positive integer side lengths and open boundaries admits a tiling by axis-parallel $2\times2\times1$ slabs exactly when $L$ and $M$ are even. In that case any two tilings are connected by at most $12K^2$ elementary flips, where $K=LM/4$. A flip replaces the two parallel slabs occupying a $2\times2\times2$ cube by a parallel pair in either other direction. The box stays fixed throughout.

Alencar, Saldanha and Vieira, [Slab tilings, flips and the triple twist](https://arxiv.org/abs/2407.08684), §8, ask about height three. Their Lemma 6.1 uses paired squares and planar domino flips for two floors over a disk. Proposition 6.2 covers $4\times4\times N$. The additional steps here are a signed correspondence of square anchors across three floors and a way to handle holes of arbitrary nesting depth.

## 1. The middle floor

Number floors $1,2,3$ from below. A horizontal slab is a square on one floor. A vertical slab projects to a domino in the base and meets floors $1,2$ or $2,3$. For each $j$ put $H_j=\sum X^aY^b$ over lower-left cell coordinates of horizontal squares on floor $j$, starting at $(0,0)$. Write $P_s(X)=1+\cdots+X^{s-1}$. Counting each column with signs $+,-,+$ cancels every vertical slab. Consequently

$$(1+X)(1+Y)(H_1+H_3-H_2)=P_L(X)P_M(Y).$$

Setting one variable at a time to $-1$ forces both lengths even. Conversely, when both are even, the standard grid of $K$ blocks of size $2\times2$ with both anchor coordinates even tiles each floor. Write $B$ for the sum of its anchor monomials. Cancellation in the polynomial ring now gives

$$ H_1+H_3=B+H_2. \tag{1} $$

In particular each middle square has a square at the identical anchor on at least one adjacent floor, even when its anchor is off the grid. Flip the pair to vertical slabs. This deletes one middle square and creates none. Apply (1) again until $H_2=0$, in at most $K$ flips.

## 2. Two colours and the possible holes

Now each standard block has exactly one outer square, either above or below, by (1). Colour it according to which two floors are left for vertical slabs. The vertical projections give a domino tiling $T$ of the entire base. Every domino joins cells of the same colour since it uses the same two floors at both ends.

* A planar domino flip within one colour is a legal flip of the two vertical slabs in those floors.
* If a block is internally tiled by two dominoes, we can change its colour without changing the projection. Flip the corresponding slabs to squares, giving three stacked squares. Flip the middle square with the other outer square to make the two vertical slabs in the original planar direction. This costs two flips.

Components of blocks use side adjacency. Consider their complements in the whole infinite square grid of blocks, including the exterior of the box. At least one component $C$ has connected complement. To see this, choose a component minimising the size of its fill, the union of the component and every finite component of its complement. If $D$ were a finite complementary component, it would lie inside the board. A colour component $C'$ meeting $D$ lies entirely in $D$. Every block outside $D$ can reach infinity avoiding $D$ since $C$ is connected and has a side facing the infinite exterior component, and each other finite hole touches $C$. Hence the fill of $C'$ is contained in $D$, strictly smaller. This proves the assertion. A finite set of grid blocks has only one infinite complementary component, since the outside of a large rectangle is connected.

## 3. Straightening the selected component

Fix a reference domino tiling $T_0$ consisting of two horizontal dominoes inside each standard block. We prove we can change $T$ to $T_0$ on $C$ alone. This step needs care if pieces of its boundary touch at a vertex.

Use heights on the corners of **the entire base rectangle**. Checkerboard-colour the unit cells, extending the colouring outside. Orient every unit grid edge with black on the left. Heights increase by $1$ along this orientation if the edge is not crossed by a domino and by $-3$ if it is. Crossing means that the two cells separated by the edge are paired. Reverse the increment for reverse travel. Each unit cell has one crossed edge, so its height increments sum to zero. Thus the heights $h,h_0$ for $T,T_0$ exist, normalised to zero at the same exterior corner. They agree around the boundary of the rectangle.

Write $D=(h-h_0)/4$. This is integral and changes by at most one per edge. It is constant along each unit edge of the boundary of $C$. Indeed, no domino of either tiling crosses that boundary. Its unit edges form a connected network, as can also be seen by the following argument. Consider the boundary in the block grid before subdividing its edges into unit edges. Every boundary vertex has even degree by counting transitions between membership and nonmembership in cyclic order, and any nonempty boundary contains a simple cycle of boundary edges. This cycle separates the block centres on its two sides. A side-adjacent path of centres within either class (inside $C$ or outside it) cannot cross it. Hence all of $C$ is on one side and its entire complement on the other. Every boundary edge must therefore belong to this cycle, since the segment joining its incident centres must cross the cycle and can do so only at that edge.

**Boundary normalisation.** The preceding argument shows $D$ is constant, say $c$, on that circuit. When $C$ is surrounded by other coloured blocks the constant may be nonzero. We therefore use $D-c$ within $C$.

If $D>c$ somewhere in $C$, select a vertex of maximum $h$ among those in $C$ with $D>c$. It is interior. A neighbour of greater height would still satisfy $D>c$, since a positive step of $h$ is the larger of the two possible steps in that direction. Thus this vertex is a strict local maximum. At a local maximum both outward-oriented edges are crossed and both inward-oriented ones uncrossed, so the four incident cells contain a flippable pair. The flip lowers $h$ only at this vertex, by four. If $D<c$ somewhere, use a minimum among those vertices and raise its height by four. Each flip reduces $\sum_{v\in C}|D(v)-c|$ by one, summed over grid vertices of $C$. Once it vanishes all edge crossing decisions in the component agree with $T_0$.

## 4. Merging and termination

While more than one colour component remains, straighten a component with connected complement, then recolour every one of its blocks to the opposite colour. Each recolouring uses only that block. At the end of this batch the whole component has merged with at least one neighbour, and no other component has split. Recompute components after the batch. At most $K-1$ batches suffice. Straighten the final single component, now the whole rectangle, and flip its $K$ vertical pairs to squares. This gives the same three horizontal grid tilings from every starting point.

For the flip count, observe that the block partitions at the starts of successive batches only coarsen. Recolourings leave the projected matching unchanged. Every boundary vertex of a component when selected still has its **initial** value of $D$ (initial here means immediately after Section 1). Indeed a previous height change there would have required all four surrounding unit cells to be in a single earlier component. They would still be together. Outer boundary heights never change.

Fix an interior vertex $v$ of the rectangle and draw a shortest axial ray segment from it to the outer boundary. The selected components containing $v$ in their interiors are nested in chronological order. Along the segment their first boundary vertices $v_1,\ldots,v_j$ occur at nondecreasing distances, with ties allowed. Set $v_0=v$ and write $D_*$ for the initial difference. In step $a$ the number of flips centred at $v$ is exactly
$$|D_*(v_{a-1})-D_*(v_a)|,$$
because the new target is the boundary constant and the change towards it is monotone. All other steps leave $D(v)$ untouched. The sum is bounded by the segment length by the unit Lipschitz property of $D_*$. This length is at most $\min(L,M)/2\le K$. There are fewer than $4K$ interior vertices. Hence fewer than $4K^2$ planar flips suffice, plus at most $2K(K-1)$ recolouring flips and at most $2K$ initial and final flips. Reversing the second path proves the stated $12K^2$ bound.

No claim is made about the mixing time, optimal diameter, or boxes of unrestricted height.
