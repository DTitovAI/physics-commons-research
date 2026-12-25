# Sparse strictly jammed periodic packings by a curved strip and simplex construction

## 1. Claim and test for strict jamming

**Theorem.** For each fixed $d\ge4$ there are periodic packings of hard balls of positive, possibly unequal radii, strictly jammed in their specified cells, with packing fractions tending to zero. In fact the construction below gives $O_d(1/N)$ with all radii bounded above and away from zero for fixed $d$.

The question is [PC-9752](https://openrsi.foundation/openrsi-physics/commons/p/PC-009752/). [Dennis and Corwin](https://arxiv.org/abs/2006.11415) developed low-density jammed bridges in dimensions two and three. They explain in their supplement, Section III, why their direct higher-dimensional bridge extension leads to overlaps. Here a planar network stays in the plane. We put separate columns in the normal directions and lock them using auxiliary balls above **one orientation** of planar triangles.

For a center $x$ use velocities $u(x)$ satisfying
$$
 u(x+a)=u(x)+Ea
$$
for period vectors $a$, where $E$ is the cell velocity times the inverse cell matrix. For each selected touching pair require
$$
 (y-x)\cdot(u(y)-u(x))\ge0,\qquad \operatorname{tr}E\le0. \tag{1}
$$
The trace condition is imposed once on the whole cell. A rigid rotation removes the skew part of $E$, and a translation fixes one center. If the only normalized solution is zero, the packing is strictly jammed. Indeed, otherwise take distinct nearby feasible arrangements modulo rigid motions, align their cells by polar decomposition so the new cell times the old inverse is symmetric positive definite, and fix the marked center. Divide all changes by their joint norm and pass to a subsequence. The contact inequalities and determinant inequality give a nonzero normalized solution of (1). Representatives of finitely many centers can be chosen locally, with all periodic image labels continued. Isolation implies the required obstruction to continuous motions.

## 2. The planar network before bending

Take an integer $N\ge12$. Use coordinates $(i,j)$ for $i e+j e'$, where $e=(1,0)$, $e'=(1/2,h)$ and $h=\sqrt3/2$. Periods are initially $Ne,Ne'$. Keep exactly the vertices for which at least one of $i,j,i+j$ is within one of a multiple of $N$ (including distance zero). Give them all radius $1/2$. These are three families of strips, each three rows wide. There are at most $9N$ vertices per cell.

Preserve every unit edge contained in a common strip. In a horizontal strip the rows have labels
$$
 B_i=(i,0),\quad A_i=(i+1/2,h),\quad D_i=(i+1/2,-h)
$$
in Cartesian coordinates. Selected contacts are successive neighbors along each row and both spokes from each of $A_i,D_i$ to $B_i,B_{i+1}$. Use the rotated copies in the other strips.

Here are details about the joins. Two nonparallel strips intersect only near a node of the period lattice. For instance, after translating the node to zero the intersection of $|i|\le1$ and $|j|\le1$ has nine sites. Taking all pairwise intersections gives the origin, its six unit neighbors, and the six rotations of the site with lattice coordinates $(1,1)$. The latter six are at distance $\sqrt3$. The only unit edges between occupied sites not contained in a common strip are rotations, reflections and translates of
$$
 (2,1)\longleftrightarrow(1,2) \quad\text{in lattice coordinates}. \tag{2}
$$
Indeed, choose a strip at each end. If no strip is shared, the chosen strips cannot be parallel. Rotate or reflect and translate so their tests are $|j|\le1$ and $|i|\le1$. Crossing both tests in one step requires the step $(-1,1)$ or its negative, and forces the displayed endpoints up to symmetry.

## 3. Bending with exact tangencies

The period length $L$ may change from $N$ during construction. The directions $e,e'$ stay fixed. We impose mirror symmetry across the central row and across its perpendicular bisector between neighboring nodes. All strips are congruent. The following construction is local in a small parameter $\epsilon$ for each fixed $N$.

In a horizontal strip give $B_i$ radius $r_i$, with $r_0=r_1=r_{N-1}=r_N=1/2$. Set $x_0=0$ and $x_{i+1}-x_i=r_i+r_{i+1}$, so $B_i=(x_i,0)$ and $L=x_N$. Set $A_0=(1/2,h)$ and $A_{N-1}=(L-1/2,h)$ with radius $1/2$. Reflect the upper row to get the lower one.

For $2\le i\le N-3$ prescribe
$$
 H_i=h+\epsilon f_i,\qquad f_i=-(i-1)(N-2-i).
$$
The center $A_i=(X_i,H_i)$ and radius $s_i$ are determined locally by tangency to $B_i,B_{i+1}$. The derivatives of the two distance residuals with respect to $(X_i,s_i)$ at the flat configuration are $(1/2,-1),(-1/2,-1)$, so this is smooth by the implicit function theorem.

At the left join let $A_1=(\sqrt3 H_1,H_1)$ and impose the same two tangencies to determine $(H_1,s_1)$. The corresponding two rows are $(\sqrt3,-1),(0,-1)$. Use the reflected prescription at $A_{N-2}$ with the local radii there. The ray of $A_1$ bisects the angle between the two incident strip axes. It makes this common vertex and its radius agree in both strips as soon as the left and right data are symmetric. It also ensures that $A_1$ touches $A_0$, by reflection of $B_1$. The unit neighbors of the node stay fixed relative to it. The two unit neighbors just across the node in the upper row touch as well.

It remains to impose
$$
 |A_i-A_{i-1}|=s_i+s_{i-1},\qquad 2\le i\le N-2. \tag{3}
$$
There are $N-3$ equations for $r_2,\ldots,r_{N-2}$. To justify solvability, denote variations at the flat strip by $b_i=\delta r_i$, $a_i=\delta s_i$, $F_i=\delta H_i$. The two spoke equations give
$$
 \delta X_i-\delta x_i=(3b_i-b_{i+1})/2,\qquad
 a_i=hF_i-(b_i+b_{i+1})/4.
$$
Thus $F_1=-b_2/(2\sqrt3)$ and $F_{N-2}=-b_{N-2}/(2\sqrt3)$. Four times the derivative of the left minus right side of (3) is
$$
 14 b_i-b_{i-1}-b_{i+1}-2\sqrt3(F_i+F_{i-1}). \tag{4}
$$
With the prescribed heights fixed, the Jacobian multiplied by four is tridiagonal, with diagonal $14$ ($15$ at the two ends) and neighboring entries $-1$. It is invertible by strict diagonal dominance. Hence there is a unique nearby smooth solution for all sufficiently small $\epsilon$. Reversing the strip gives another such solution, so the required reflection symmetry holds. The joins identified in Section 2 therefore agree exactly. All these tangencies concern actual distances, not merely first variations.

## 4. The extra joint contacts open

Now take derivatives with respect to $\epsilon$ at zero. Write $g_i=(i-1)(N-2-i)$ for $1\le i\le N-2$. Thus $g_1=g_{N-2}=0$. Let $T$ denote the tridiagonal matrix just obtained. For $u_i=-b_i$, $2\le i\le N-2$, (4) gives
$$
 (Tu)_i=2\sqrt3(g_i+g_{i-1}).
$$
An interior or endpoint negative minimum is impossible if $Tu\ge0$, by the strict diagonal dominance with negative off-diagonal entries. Here the right side is strictly positive, so $u_i>0$. Consequently $F_1,F_{N-2}>0$.

We need a little control on $a_2$. The vector $v_i=(\sqrt3/3)(g_i+g_{i-1})$ satisfies $Tv\ge12v$ because $g_i+g_{i-1}$ is concave in $i$. At the ends use $g_3\le2g_2$ and reflection. Thus $0<u_i\le v_i$. This bound gives $u_2+u_3\le (4\sqrt3/3)g_2$, and therefore
$$
 a_2=-h g_2+(u_2+u_3)/4<0,\qquad a_1=\sqrt3 F_1>0.
$$

For (2) the two sites are $A_2$ and its reflection in the line of angle $30^\circ$. Their distance is $X_2-\sqrt3 H_2$ near the flat strip. Since $X_1=\sqrt3 H_1$ and $\delta(X_2-X_1)=a_1+a_2$ by (3), the derivative of their distance minus their radii sum is
$$
 a_1-a_2+\sqrt3(F_1-F_2)>0.
$$
Hence these extra contacts open for small positive $\epsilon$. Every other originally slack inequality remains slack by continuity. For fixed $N$ only finitely many relative period labels need checking locally because the cell stays nonsingular and the representatives and radii stay bounded. This proves nonoverlap.

## 5. Strict jamming of the planar network

Suppose nonzero normalized solutions of (1) for the selected contacts exist along a sequence $\epsilon\downarrow0$. Fix the node velocity at zero and use symmetric $E$. Normalize the finite list of representative velocities and $E$ jointly to norm one. A subsequence converges to a unit solution on the flat network. We first describe the limit.

For every axial row of direction $a$, summing its contact inequalities around one period gives $N a^tEa\ge0$. The three unit axes satisfy $\sum aa^t=(3/2)I_2$. Thus the trace constraint forces equality on each axis, and $E=0$ since those three evaluations determine a symmetric planar matrix. Each axial edge is tight in velocity, so the longitudinal velocity is constant on each row.

The six triangles around the node are rigid in the limit. Indeed each spoke lies on a central row and each rim edge on an outer row of another strip. Thus all their velocity constraints are equalities. The six triangles share edges cyclically, so their velocities are one rotation with angular velocity $\omega$ about the fixed node. On a horizontal strip the longitudinal velocities on the top, central and bottom rows must consequently be $-\omega h,0,\omega h$, respectively. At each of the six sites of radius $\sqrt3$ two nonparallel strips prescribe both longitudinal components, fixing the velocity to the same rotation about the node. These statements apply at every node by periodicity of the limit.

In coordinates along and normal to a strip, let $w_i^+, w_i^-,w_i^0$ be the limiting normal velocities of $A_i,D_i,B_i$. Put $G_i=w_i^+-w_i^-$. For each central neighbor $B_j$, $j=i,i+1$, the bottom-to-center and center-to-top contact inequalities read
$$
 w_i^-\le w_j^0-\omega(j-i-1/2)\le w_i^+. \tag{5}
$$
In particular $G_i\ge0$. Also $G_i=0$ for $i=0,1,N-2,N-1$ by the node and join velocities. The same reasoning holds in positively oriented frames of all three strip directions.

The flat framework alone would allow row separation. We now use the first-order change in *directions* of the two outer chains. At positive $\epsilon$, divide each outer edge inequality by its positive longitudinal increment $X_{i+1}-X_i$ (use the continued labels at the period). Add the top and bottom chains, and sum over the three strip axes. With $\Delta$ denoting the forward difference and $G_i(\epsilon)$ the corresponding difference of normal velocities before taking the limit, this gives
$$
 0\le 3L\operatorname{tr} E(\epsilon)
 +\sum_{\rm strips}\sum_{i=0}^{N-1}
 \frac{\Delta H_i}{\Delta X_i}\,\Delta G_i(\epsilon).
$$
Indeed the longitudinal terms telescope to $2L a^t E(\epsilon)a$ per strip and the two slopes have opposite signs. The differences $G_i(\epsilon)$ are periodic even for an affine cell velocity. The first term is nonpositive. Divide the sum of slope terms by $\epsilon$ and take the limit, using $\Delta X_i\to1$. Periodic summation by parts yields
$$
 0\le-\sum_{\rm strips}\sum_i (F_{i+1}-2F_i+F_{i-1}) G_i .
$$
Here $F_i=f_i$ for $2\le i\le N-3$, and $F_0=F_{N-1}=0$. The second difference is $2$ in the interior of the prescribed chain and even larger at its ends because $F_1,F_{N-2}>0$. All other terms vanish by the join conditions. Thus every $G_i$ is zero.

Both inequalities (5) are now equalities. Comparing the two choices of $j$ gives $w_{i+1}^0-w_i^0=\omega$. Periodicity gives $\omega=0$. The center row contains a fixed node, so all three rows have zero normal velocities and zero longitudinal velocities. This applies to each strip and contradicts the unit normalization. Consequently for each fixed $N$ all sufficiently small positive bends have the required infinitesimal rigidity.

This proof needs no uniform lower bound on the permissible bend, or on stiffness, as $N$ increases.

## 6. Columns and satellites in dimension $d=2+k$

Fix $k\ge2$. Work in the orthogonal direct sum of the plane and $W=\{z\in\mathbb R^{k+1}:\sum z_j=0\}$. Let $R$ be the largest planar radius. The normal period lattice is
$$
 \Lambda=\sqrt2 R\,\{n\in\mathbb Z^{k+1}:\sum n_j=0\}.
$$
Its minimum distance is $2R$. Replace each planar disk $(p_i,r_i)$ (now indexing all planar sites) by balls of the same radius at $(p_i,\ell)$ for $\ell\in\Lambda$. Use the product of the planar and normal period lattices. These columns do not overlap.

Select every initially upward unit triangle made of the preserved edges in a single strip. Keep its labels after bending. These triangles connect the entire infinite planar vertex set by shared vertices. In a horizontal strip, they include $B_i B_{i+1} A_i$ and $D_i D_{i+1} B_{i+1}$ for all $i$. Rotations by $120^\circ$ and $240^\circ$ preserve the upward orientation and give the other two strip families. Strips meet at nodes.

Put $\bar e=(1,\ldots,1)/(k+1)$ and $t_j=\sqrt2 R(e_j-\bar e)$ in the normal space, with $j=1,\ldots,k+1$. The $t_j$ form a regular simplex centered at zero, with
$$
 \rho^2=\|t_j\|^2=2R^2 k/(k+1).
$$
The coset $t_1+\Lambda$ has precisely the $t_j$ as its nearest vectors to zero. Indeed its scaled vectors are $n-\bar e$ for integer $n$ of sum one, whose squared norms are $\sum n_i^2-1/(k+1)$.

For each selected planar triangle, add a column of auxiliary balls, called satellites, with centers $(z,t_1+\ell)$ and radius $s$ determined by
$$
 \|z-p_i\|^2+\rho^2=(r_i+s)^2 \quad (i\text{ one of the three vertices}). \tag{6}
$$
At the flat limit $z$ is the triangle centroid and
$$
 s_0=\sqrt{1/3+k/(2(k+1))}-1/2,\qquad 0<s_0<1/2.
$$
The three equations have invertible derivative in $(z,s)$ since subtracting rows leaves two independent planar differences and the last column is nonzero and constant at the flat limit. Thus the solution persists continuously, with $z$ strictly inside its triangle and $0<s<R$ for small bends. Here $R$ itself need only vary continuously.

Each satellite touches the $k+1$ nearest normal images of each of its three vertices. All other base-ball comparisons are strict at the flat limit. In fact the nearest planar lattice sites to the centroid of an elementary triangle are exactly its vertices. For the standard upward triangle the squared distance to $(i,j)$ in lattice coordinates is
$$
 (i+j/2-1/2)^2+3(j-1/3)^2/4,
$$
which gives this assertion directly. Distinct upward centroids are at least one apart, including across planar periods. Thus satellites over distinct triangles do not overlap since $2s_0<1$. Satellites in the same column also have strict separation. These strict comparisons persist for small bends by local finiteness as in Section 4. This is why only one orientation of triangles is used.

## 7. Ruling out cell shear and sliding

Consider (1) for this product cell. Make the cell velocity symmetric and write it in blocks
$$
 E=\begin{pmatrix}A&M^t\\M&C\end{pmatrix}.
$$
Contacts between copies of one largest base ball in its column give $v^t C v\ge0$ for every $v=e_i-e_j$ in $W$. The sum of $vv^t$ over $i<j$ is $(k+1)I$ on $W$, so $\operatorname{tr}C\ge0$. Thus $\operatorname{tr}A\le0$. The base balls at normal coordinate zero, projected onto the plane, satisfy the planar tests of Section 5 with cell velocity $A$. Therefore $A=0$ and, after translation, all these planar velocities vanish. It follows that $\operatorname{tr}C=0$, so each root evaluation is zero. The roots $e_i-e_{k+1}$ form a basis and their pairwise differences are roots. Polarization gives $C=0$.

Let $v_i$ be the normal velocity of the base ball at $(p_i,0)$, using the full planar cover. For one satellite at $(z,t_1)$ write its velocity as $(w,u)$. For each vertex $i$ the contacting copies have normal coordinates $t_1-t_j\in\Lambda$. Their velocities are $(M^t(t_1-t_j),v_i)$. Hence for every $j$,
$$
 (z-p_i)\cdot(w-M^t t_1)+
 t_j\cdot\left(u-v_i+M(z-p_i)\right)\ge0. \tag{7}
$$
Average over $j$. The first term is nonnegative for all three vertices. A strictly positive barycentric combination of the vectors $z-p_i$ vanishes since $z$ is interior. They span the plane. Hence $w=M^t t_1$. The remaining terms in (7) have zero sum and must all vanish. The simplex spans $W$, so
$$
 v_i+M p_i=u+M z
$$
on every such triangle. Connectivity on the infinite planar cover forces $v_i+M p_i$ to be constant everywhere. Translation by either planar period $a$ adds $M a$ to $v_i$ and $M a$ to $M p_i$. Thus $2M a=0$ for two independent periods, forcing $M=0$. All normal velocities are now equal, including those of the satellites. This leaves only a translation, proving strict jamming by Section 1.

## 8. Density and scope

For each $N$ choose a sufficiently small positive bend so that all the preceding conclusions hold, $L\ge N/2$, the base radii are in $[1/3,2/3]$ and each satellite radius is between $s_0/2$ and $1/2$. Existence follows from the fixed-$N$ arguments. One may use successively smaller positive bends. The proof does not exchange the limits in $\epsilon$ and $N$.

There are at most $9N$ base orbits. Each site belongs to at most three initially upward triangles, so there are at most $9N$ satellite orbits as well. The cell volume is
$$
 h L^2 (\sqrt2 R)^k\sqrt{k+1},
$$
as follows from the Gram matrix of $e_i-e_{k+1}$ in $W$. It is bounded below by a positive $d$-dependent constant times $N^2$. Total ball volume per cell is $O_d(N)$. This proves the claimed zero infimum in every requested dimension.

The result concerns fixed radii during each motion, with different radii allowed within a packing. Strict jamming here includes shear and volume-decreasing motions of the specified cell. No assertion is made about all finite covers of each cell, equal radii, saturation, or an elastic modulus uniform along the sequence.

## Appendix. A second verification of the bent network

Here is a direct positive equilibrium stress argument for the planar step, independent of the limiting flex argument. On a bar $xy$ give $x$ a force $c_{xy}(y-x)$ and $y$ the opposite force, with $c_{xy}>0$. Work periodically and symmetrically. All angles and slope signs below hold for fixed $N$ and sufficiently small $\epsilon>0$.

1. On the top chain from $A_1$ to $A_{N-2}$ give each edge unit horizontal force component in magnitude. At each $A_i$, $2\le i\le N-3$, the two forces sum vertically upwards, since the outgoing right slope minus the incoming slope is positive by the strict second difference in Section 5. The vertical ray down lies strictly between the two directions toward $B_i,B_{i+1}$. There is a unique balancing pair of positive loads on these spokes. Reflect for the bottom chain and replicate in all strips.
2. Apply a common small positive coefficient on $A_1 B_2$ and its symmetry copies. At $A_1$ the two outward chain forces sum along the outward bisector with strictly positive magnitude, since their directions tend to the two outgoing strip directions. The added two spoke forces preserve the symmetry and, for small coefficient, the positive sign. Balance by equal positive coefficients on $A_1 B_1$ and $A_1 A_0$, whose resultant points inward by reflection and by the flat geometry. Here edges shared between strips are assigned just once.
3. At $B_i$, $2\le i\le N-2$, the loads already applied sum to a horizontal force $q_i$ by top-bottom reflection. Give the edge $B_j B_{j+1}$ horizontal force magnitude $p_j$, $1\le j\le N-2$. The equations $p_i=p_{i-1}-q_i$ have a positive solution on taking $p_1$ sufficiently large. Since $q_{N-i}=-q_i$, the solution has $p_{N-1-j}=p_j$. This makes all joins congruent.
4. At each of the six nearest neighbors of a node, symmetry leaves a radial outward force of the same magnitude $b>0$, because $p_1$ can be arbitrarily large. The remaining edges are the unit hexagon and its six radii. Give them all coefficient $b/2$. Each of the two rim edges at a unit neighbor has inward radial projection $1/2$, and the radius has projection one. This balances the neighbor, and the center balances by symmetry.

For a sum over one period of undirected edges with displacements $a$, the tensor $\sum c_{xy}aa^t$ is a positive multiple of the identity by the rotational symmetry. In the weighted sum of the contact inequalities, the periodic part of $u(x)-Ex$ contributes zero by force balance. The affine contribution is a positive multiple of $\operatorname{tr}E\le0$. Every selected inequality is therefore tight. Each strip is made of nondegenerate triangles sharing edges, and distinct incident strips share a triangle at the node. The velocity is one infinitesimal rigid motion on the entire cover. This gives the same planar conclusion as Section 5.
